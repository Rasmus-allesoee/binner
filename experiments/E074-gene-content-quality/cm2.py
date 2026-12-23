"""E074: CheckM2 1.1.0's quality prediction for any set of contigs, from per-contig counts.

Purpose: CheckM2 predicts a bin's completeness and contamination from features that are sums
over the bin's proteins: 20 amino-acid counts, total protein length and gene count (`metadata`),
19,999 KO counts, and pathway, module and category completeness derived from those counts. With
the per-contig counts of `annot74.py`, any contig set's feature vector is a sparse sum, so
thousands of candidate subsets can be scored without rerunning gene calling or DIAMOND (Binette's
design, bioRxiv 2024.04.20.585171).

Inputs:
- the model folder: CheckM2 1.1.0's `models/` and `data/` files (feature_ordering.json,
  kegg_path_category_mapping.json, module_definitions.json, general_model_COMP.gbm,
  model_CONT.gbm, specific_model_COMP.keras, scaler.sav, min_ref_rsdata_v1.npz);
- an `Annotation` (per-contig counts) and a bins x contigs 0/1 membership matrix.

Method, as CheckM2's `predictQuality.py`, `keggData.py`, `modelProcessing.py` and
`modelPostprocessing.py`:
- pathways and categories: the share of their KOs present (count > 0); modules: the sum of the
  raw counts of their KOs (repeats in a definition count twice) over the definition's length;
- contamination: the gradient-boosting model; completeness: the gradient-boosting (general) and
  the convolutional network (specific, ported to PyTorch from the Keras weights) on min-max scaled
  features, chosen by CheckM2's rule on the cosine similarity to its reference set and the ratio
  of protein length to completeness.

Output: per bin, completeness, contamination (percent) and the model used.

Differences from CheckM2 itself: genes are called once per contig in metagenomic mode, where
CheckM2 calls them per bin (single mode above 100 kb, translation table 4 or 11). The fidelity
check in E074's note measures the effect.
"""

from __future__ import annotations

import json
import pickle
import warnings
import zipfile
from dataclasses import dataclass
from io import BytesIO
from pathlib import Path

import h5py
import lightgbm as lgb
import numpy as np
import scipy.sparse as sp
import torch
from torch import nn

AA_RATIO_COMPLETENESS_CUTOFF = 1500


@dataclass
class Annotation:
    """Per-contig gene content (annot74.py's npz)."""

    ids: np.ndarray
    lengths: np.ndarray
    meta: np.ndarray  # contigs x 22: 20 amino-acid counts, protein length, gene count
    ko: sp.csr_matrix  # contigs x 19,999 KO counts

    @classmethod
    def load(cls, path: str | Path) -> Annotation:
        z = np.load(path)
        meta = np.column_stack([z["aa"], z["aa_len"], z["cds"]]).astype(np.float64)
        ko = sp.csr_matrix(
            (z["ko_data"], z["ko_indices"], z["ko_indptr"]),
            shape=(len(z["ids"]), int(z["n_kos"])),
        ).astype(np.float64)
        return cls(z["ids"], z["lengths"], meta, ko)


class _SpecificNet(nn.Module):
    """CheckM2's specific completeness network: four strided 1D convolutions, two dense layers."""

    def __init__(self) -> None:
        super().__init__()
        self.convs = nn.ModuleList(
            [nn.Conv1d(1, 180, 10, 10), nn.Conv1d(180, 180, 10, 10)]
            + [nn.Conv1d(180, 180, 10, 10), nn.Conv1d(180, 100, 10, 10)]
        )
        self.norms = nn.ModuleList([nn.BatchNorm1d(c, eps=1e-3) for c in (180, 180, 180, 100)])
        self.fc1 = nn.Linear(200, 100)
        self.fc2 = nn.Linear(100, 1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = x[:, None, :]
        for k, (conv, norm) in enumerate(zip(self.convs, self.norms, strict=True)):
            x = conv(x)
            if k > 0:  # the first convolution is linear, the others ReLU, each before its norm
                x = torch.relu(x)
            x = norm(x)
        x = x.permute(0, 2, 1).flatten(1)  # Keras flattens channels-last
        return torch.sigmoid(self.fc2(torch.relu(self.fc1(x))))[:, 0]


def _load_specific(path: Path) -> _SpecificNet:
    with zipfile.ZipFile(path) as z:
        weights = h5py.File(BytesIO(z.read("model.weights.h5")), "r")
    net = _SpecificNet()
    v = lambda name, i: torch.from_numpy(np.asarray(weights[f"layers/{name}/vars/{i}"]))  # noqa: E731
    suffix = ["", "_1", "_2", "_3"]
    with torch.no_grad():
        for k, s in enumerate(suffix):
            net.convs[k].weight.copy_(v(f"conv1d{s}", 0).permute(2, 1, 0))
            net.convs[k].bias.copy_(v(f"conv1d{s}", 1))
            norm = net.norms[k]
            norm.weight.copy_(v(f"batch_normalization{s}", 0))
            norm.bias.copy_(v(f"batch_normalization{s}", 1))
            norm.running_mean.copy_(v(f"batch_normalization{s}", 2))
            norm.running_var.copy_(v(f"batch_normalization{s}", 3))
        net.fc1.weight.copy_(v("dense", 0).T)
        net.fc1.bias.copy_(v("dense", 1))
        net.fc2.weight.copy_(v("dense_1", 0).T)
        net.fc2.bias.copy_(v("dense_1", 1))
    return net.eval()


class CheckM2:
    """CheckM2 1.1.0's models over summed per-contig counts."""

    def __init__(self, model_dir: str | Path, threads: int = 1) -> None:
        d = Path(model_dir)
        order = json.loads((d / "feature_ordering.json").read_text())
        mapping = json.loads((d / "kegg_path_category_mapping.json").read_text())
        modules = json.loads((d / "module_definitions.json").read_text())
        kos = order["KO_Genes"]
        col = {k: j for j, k in enumerate(kos)}
        self.n_kos = len(kos)
        self.n_meta = len(order["Metadata"])
        self.specific_len = self.n_meta + self.n_kos
        keys = list(mapping["Kegg_ID"])  # the mapping's rows (a pandas frame saved as JSON)

        def group(name: str) -> sp.csr_matrix:
            vectors = order[name]
            index = {v: j for j, v in enumerate(vectors)}
            rows = [col[mapping["Kegg_ID"][r]] for r in keys]
            cols = [index[mapping[name][r]] for r in keys]
            m = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(self.n_kos, len(vectors)))
            m = m.tocsr()
            sizes = np.asarray(m.sum(axis=0)).ravel()
            return m @ sp.diags(1.0 / sizes)

        self.pathways = group("KO_Pathways")
        self.categories = group("KO_Categories")
        rows, cols, vals = [], [], []
        for j, name in enumerate(order["KO_Modules"]):
            definition = modules[name]
            for k in definition:
                if k in col:
                    rows.append(col[k])
                    cols.append(j)
                    vals.append(1.0 / len(definition))
        self.modules = sp.coo_matrix(
            (vals, (rows, cols)), shape=(self.n_kos, len(order["KO_Modules"]))
        ).tocsr()
        self.n_features = (
            self.n_meta + self.n_kos + self.pathways.shape[1] + self.modules.shape[1]
            + self.categories.shape[1]
        )  # fmt: skip
        self.general_comp = lgb.Booster(model_file=str(d / "general_model_COMP.gbm"))
        self.cont = lgb.Booster(model_file=str(d / "model_CONT.gbm"))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            scaler = pickle.load(open(d / "scaler.sav", "rb"))
        self.scale = np.asarray(scaler.scale_, dtype=np.float64)
        self.offset = np.asarray(scaler.min_, dtype=np.float64)
        self.net = _load_specific(d / "specific_model_COMP.keras")
        ref = sp.load_npz(d / "min_ref_rsdata_v1.npz").tocsr()[:, : self.specific_len]
        self.ref = ref
        self.ref_norm = np.sqrt(np.asarray(ref.multiply(ref).sum(axis=1)).ravel())
        self.ref_norm[self.ref_norm == 0] = 1
        self.threads = threads
        torch.set_num_threads(threads)

    def features(self, member: sp.csr_matrix, ann: Annotation) -> np.ndarray:
        """The feature vectors (bins x 21,241) of the bins in `member` (bins x contigs, 0/1)."""
        meta = np.asarray((member @ ann.meta))
        ko = member @ ann.ko
        present = ko.copy()
        present.data = (present.data > 0).astype(np.float64)
        parts = [
            meta,
            ko.toarray(),
            (present @ self.pathways).toarray(),
            (ko @ self.modules).toarray(),
            (present @ self.categories).toarray(),
        ]
        x = np.hstack(parts)
        assert x.shape[1] == self.n_features
        return x

    def predict(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Completeness, contamination (percent) and the completeness model, per row of `x`."""
        general = self.general_comp.predict(x, num_threads=self.threads)
        general = np.clip(general, 0, 100)
        cont = np.clip(self.cont.predict(x, num_threads=self.threads), 0, None)
        scaled = x * self.scale + self.offset
        spec_in = scaled[:, : self.specific_len]
        with torch.no_grad():
            specific = self.net(torch.from_numpy(spec_in.astype(np.float32))).numpy() * 100.0
        specific = np.clip(specific.astype(np.float64), 0, None)
        num = (self.ref @ spec_in.T).T  # bins x refs
        norm = np.sqrt((spec_in**2).sum(axis=1))
        norm[norm == 0] = 1
        cosine = (num / (norm[:, None] * self.ref_norm[None, :])).max(axis=1)
        comp, used = self._decide(general, specific, cosine, x[:, 20])
        return comp, cont, used

    @staticmethod
    def _decide(general, specific, cosine, aa_len):
        """CheckM2's `cosine_decider`: the specific network unless the genome looks novel."""
        mean = (general + specific) / 2
        with np.errstate(divide="ignore", invalid="ignore"):
            aa_ratio = aa_len / mean
            novelty = general / cosine**2
        comp = np.empty_like(general)
        used = np.empty(len(general), dtype=object)
        for i in range(len(general)):
            m, nov = mean[i], novelty[i]
            if m < 55 and aa_ratio[i] < AA_RATIO_COMPLETENESS_CUTOFF:
                use_specific = False
            elif m > 90:
                use_specific = nov < 160
            elif m > 70:
                use_specific = nov < 165
            elif m > 60:
                use_specific = nov < 170
            elif m > 40:
                use_specific = nov < 175
            else:
                use_specific = True
            comp[i] = specific[i] if use_specific else general[i]
            used[i] = "specific" if use_specific else "general"
        return comp, used

    def score(self, member: sp.csr_matrix, ann: Annotation, chunk: int = 250):
        """Completeness, contamination and model for every bin in `member`, in chunks."""
        comps, conts, useds = [], [], []
        for s in range(0, member.shape[0], chunk):
            x = self.features(member[s : s + chunk], ann)
            c, k, u = self.predict(x)
            comps.append(c)
            conts.append(k)
            useds.append(u)
        return np.concatenate(comps), np.concatenate(conts), np.concatenate(useds)


def membership(bins: list[np.ndarray], n_contigs: int) -> sp.csr_matrix:
    """A bins x contigs 0/1 matrix from lists of contig indices."""
    rows = np.concatenate([np.full(len(b), i) for i, b in enumerate(bins)]) if bins else []
    cols = np.concatenate(bins) if bins else []
    return sp.csr_matrix(
        (np.ones(len(cols)), (rows, cols)), shape=(len(bins), n_contigs)
    )
