"""The binning pipeline: config -> contigs -> method -> bins.

Two methods:
- `baseline-hdbscan`, the floor: standardized log TNF and log1p depth clustered
  with HDBSCAN. A transparent reference, not the product.
- `v0` (E049), M2's first binner:
  1. contigs of at least `min_contig_length` bp;
  2. marker genes (`binner.markers`, a declared reference panel, cached);
  3. features: log TNF and log(1 + depth), each z-scored and divided by the
     square root of its width, the depth block times `depth_weight`;
  4. an exact kNN graph and a grid of Leiden runs (`binner.graph`), every
     cluster with a marker gene being a candidate bin, plus every contig of at
     least `singleton_min_bp` as a candidate on its own;
  5. optionally (`long_groups_min_bp`, E050), groups of long contigs joined
     along the kNN graph with marker cannot-links (`binner.groups`), which the
     Leiden runs cannot form; one set of groups per tolerance in
     `long_groups_tolerances` (E053: families allowed on two contigs of a
     group; 0 is E050's strict rule);
  6. DAS Tool selection over that pool (`binner.select`), with its N50
     tie-break, or optionally size first or misfit in the kNN graph first
     (`dastool_tie_break`; E061's S4).

  7. optionally (`recruit`, E062), recruitment after selection (`binner.recruit`):
     non-selected candidates that are split-off pieces of a selected bin's genome join
     it (fusion), and unbinned contigs from `recruit_min_contig_length` (below
     `min_contig_length` too) join a bin when a likelihood test with calibrated
     rejection prefers it to every other bin and to the background. E063 adds
     strain-aware fusion ("union"), a 4-mer typicality gate and, as `recruit: learned`,
     a softmax regression of the run's own bins (`binner.learned`) with the likelihood
     test as its gate.

  8. optionally (`pooled`, E065; multi-split inputs), the pooled pass: the contigs of all
     samples are merged into pieces along unambiguous exact overlaps (`binner.link`), and
     steps 1-7 run once more on the pieces, as one virtual co-assembly. A genome too
     shallow in every single sample can be whole across them. A pooled bin holds the
     contigs of its pieces, of any length and any sample. `binner.pooled` then decides per
     sample whether a genome keeps its per-sample bin or takes its pooled one. With
     `pooled_tolerance` A > 0 (E066), overlaps may differ at up to A times the run's own
     calibrated divergence between samples (`binner.link.tolerance`): real assemblies'
     contigs carry errors, so exact overlaps rarely join them.

  Optionally (`features: file`, E071), step 3 reads each contig's feature vector from a
  file (`.npz` with `ids` and `x`) instead of computing log TNF and depth: an external
  encoder's embedding (SemiBin2's, or a learned one) then drives the graph, the Leiden grid
  and the misfit tie-break. Recruitment still uses 4-mers and depth. The pooled pass's
  pieces have no rows in such a file: its own v0 run uses v0's features.

  Optionally (`taxonomy_candidates`, E055), a reference-assisted mode: step 5
  also adds one candidate per species and sample, from a taxa file
  (`binner.taxonomy`); `taxonomy_ranks` (E069) may add genus candidates, and the
  pooled pass labels each piece with its contigs' majority label. `taxonomy_split`
  (E069) divides each finished bin by label (`binner.taxonomy.split_bins`), and
  `taxonomy_recruit` (E076) then adds unbinned contigs whose species, markers, depth,
  neighbours and alignment agree with their nearest bin (`binner.taxrecruit`). Off by
  default; its results are reported apart from v0's reference-free ones.

  Multi-split inputs (E051): with a sample separator and `multisplit` on,
  candidates never mix samples and each sample is selected on its own
  (`binner.multisplit`). `split-and-cluster` builds steps 4-5 per sample;
  with one sample it is the steps above.

A config is a small YAML file (see configs/). Unknown keys are an error, and so
is a key the chosen method does not use, so a typo or a stray setting can never
silently fall back to a default.

Inputs: an assembly FASTA, a depth TSV (required by `v0`), a config, for `v0`
the reference directory holding the marker panel, for multi-split inputs the
separator between sample and contig name in the ids, and for the taxonomy mode
a taxa file, and with `features: file` the features file. Outputs in the run
folder: `bins.tsv` and `run.json` (config,
version, input checksums, counts, stage timings and peak memory, and whether the
run was reference-assisted); `v0` also writes `candidates.npz` (every
Leiden labelling, each contig's sample and the extra candidates, from which
`load_pool` rebuilds the pool for diagnostics), `selection.tsv` (each
selected bin's source and marker quality) and, with recruitment on, `recruits.tsv`
(each added contig, its bin and whether it was fused or recruited). With the pooled pass,
`selection.tsv` and `recruits.tsv` still describe the per-sample bins before joining, and
two files more describe the rest: `pooled-selection.tsv` (the pooled bins' marker quality,
over pieces) and `pooled.tsv` (each pooled bin's contigs and bp per sample, and the
per-sample bins it replaced there).
"""

from __future__ import annotations

import hashlib
import json
import resource
import shutil
import sys
import time
from dataclasses import dataclass, field, fields, replace
from pathlib import Path

import numpy as np
import yaml

from binner import __version__
from binner.cluster import hdbscan_bins, standardize
from binner.features import abundance_features, kmer_frequencies
from binner.io import DepthTable, read_depth, read_fasta, write_bins

COMMON_KEYS = ("method", "min_contig_length", "kmer_k", "kmer_pseudocount", "min_bin_bp")
RECRUIT_KEYS = (
    "recruit",
    "recruit_min_contig_length",
    "recruit_alpha",
    "recruit_tau",
    "recruit_depth_columns",
    "recruit_fusion",
    "recruit_fusion_max_shape",
    "recruit_fusion_max_jsd",
    "recruit_fusion_min_share",
    "recruit_fusion_max_shared_families",
    "recruit_fusion_max_shape_asm",
    "recruit_composition_alpha",
    "recruit_learned_alpha",
)
RECRUIT_MODES = ("off", "likelihood", "learned")
POOLED_KEYS = ("pooled", "pooled_min_overlap", "pooled_single_min_bp", "pooled_tolerance")
REASSEMBLE_KEYS = ("reassemble", "reassemble_min_completeness", "reassemble_max_coverage")
REASSEMBLE_MODES = ("off", "own")  # E077: own = each bin rebuilt from its own sample's reads
POOLED_MODES = ("off", "joint")
FEATURE_MODES = ("v0", "file", "encoder")  # E071: v0's own, a file's; E072: binner.encoder
ENCODER_KEYS = (
    "encoder_epochs",
    "encoder_max_negatives",
    "encoder_joint",
    "encoder_train_min_length",
    "encoder_batch_size",
    "encoder_members",
    "encoder_loss",
    "encoder_temperature",
    "encoder_augment",
    "encoder_fragments",
)
ENSEMBLE_MODES = ("concat", "pool")  # E073: how v0 uses a multi-member embedding
METHOD_KEYS = {
    "baseline-hdbscan": (
        *COMMON_KEYS,
        "abundance_transform",
        "abundance_weight",
        "min_cluster_size",
    ),
    "v0": (
        *COMMON_KEYS,
        "depth_weight",
        "features",
        *ENCODER_KEYS,
        "ensemble",
        "markers",
        "marker_min_hmm_coverage",
        "knn_k",
        "leiden_percentiles",
        "leiden_bandwidths",
        "leiden_resolutions",
        "leiden_fix_seeds",
        "seed",
        "singleton_min_bp",
        "dastool_score_threshold",
        "dastool_duplicate_penalty",
        "dastool_megabin_penalty",
        "dastool_max_iter_post_threshold",
        "dastool_tie_break",
        "long_groups_min_bp",
        "long_groups_tolerances",
        "multisplit",
        "taxonomy_candidates",
        "taxonomy_ranks",
        "taxonomy_split",
        "taxonomy_recruit",
        *RECRUIT_KEYS,
        *POOLED_KEYS,
        *REASSEMBLE_KEYS,
    ),
}
METHODS = tuple(METHOD_KEYS)
# Keys added after a method's first logged runs. Their defaults keep the old
# behaviour and never change, so at the default they are left out of the digest:
# older runs keep the digest they were logged with.
ADDED_KEYS = {
    "baseline-hdbscan": (),
    "v0": (
        "features",
        *ENCODER_KEYS,
        "ensemble",
        "dastool_tie_break",
        "long_groups_min_bp",
        "multisplit",
        "long_groups_tolerances",
        "taxonomy_candidates",
        "taxonomy_ranks",
        "taxonomy_split",
        "taxonomy_recruit",
        *RECRUIT_KEYS,
        *POOLED_KEYS,
        *REASSEMBLE_KEYS,
    ),
}
TUPLE_KEYS = ("leiden_percentiles", "leiden_bandwidths", "leiden_resolutions")


@dataclass(frozen=True)
class Config:
    """All settings of one binning run.

    Defaults are the `baseline-hdbscan` floor for its keys and E049's v0 values
    for the v0 keys. Only the keys of the chosen method are part of the config's
    identity (`as_dict`, `digest`).
    """

    method: str = "baseline-hdbscan"
    min_contig_length: int = 1500
    kmer_k: int = 4
    kmer_pseudocount: float = 1.0
    min_bin_bp: int = 200_000
    # baseline-hdbscan
    abundance_transform: str = "log1p"
    abundance_weight: float = 1.0
    min_cluster_size: int = 10
    # v0
    depth_weight: float = 4.0
    markers: str = "semibin2-107"
    marker_min_hmm_coverage: float = 0.5
    knn_k: int = 100
    leiden_percentiles: tuple[float, ...] = (50.0, 80.0, 100.0)
    leiden_bandwidths: tuple[float, ...] = (0.25, 0.5, 1.0, 2.0)
    leiden_resolutions: tuple[float, ...] = (1.0, 5.0, 10.0, 30.0, 50.0, 70.0, 90.0, 110.0)
    leiden_fix_seeds: bool = True
    seed: int = 0
    singleton_min_bp: int = 200_000
    long_groups_min_bp: int = 0  # 0: off
    long_groups_tolerances: tuple[int, ...] = (0,)  # one group set per tolerance (E053)
    dastool_score_threshold: float = 0.5
    dastool_duplicate_penalty: float = 0.6
    dastool_megabin_penalty: float = 0.5
    dastool_max_iter_post_threshold: int = 10
    dastool_tie_break: str = "n50"
    multisplit: str = "off"  # off: the input is one sample, even with a separator
    taxonomy_candidates: bool = False  # E055: species candidates from a taxa file; off: no refs
    taxonomy_ranks: tuple[str, ...] = ("species",)  # E069: ranks that give candidates
    taxonomy_split: str = "off"  # E069: off | species | genus: split finished bins by label
    taxonomy_recruit: bool = False  # E076: T-rec, label recruitment after the split
    reassemble: str = "off"  # E077: off | own (each bin rebuilt from its sample's reads; --reads)
    reassemble_min_completeness: float = 50.0  # our markers' completeness of bins to rebuild
    reassemble_max_coverage: float = 100.0  # a bin's pairs thinned to this many times its length
    recruit: str = "off"  # E062: off | likelihood | learned (E063; fusion, then recruitment)
    recruit_min_contig_length: int = 500
    recruit_alpha: float = 0.02  # leave-one-bin-out false-accept rate per length band
    recruit_tau: float = 0.25  # weight of 4-mer composition against depth
    recruit_depth_columns: str = "both"  # both | plain | asm (the `sam` layout's halves)
    recruit_fusion: str = "d0"  # off | d0 | d1 | das | d1das: the marker test; union (E063)
    recruit_fusion_max_shape: float = 0.5
    recruit_fusion_max_jsd: float = 0.002
    recruit_fusion_min_share: float = 0.7  # union: share of a component's bp the bin explains
    recruit_fusion_max_shared_families: int = 2  # union: marker families it may share
    recruit_fusion_max_shape_asm: float = 0.3  # union: EM-depth shape limit for d0 pairs
    recruit_composition_alpha: float = 0.0  # E063: 4-mer typicality gate; 0 is off
    recruit_learned_alpha: float = 0.02  # E063: the learned recruiter's false-accept rate
    pooled: str = "off"  # E065: off | joint (a pass over cross-sample pieces, multi-split)
    pooled_min_overlap: int = 31  # bp of exact overlap that can link two contigs
    pooled_single_min_bp: int = 0  # a piece of one contig enters the graph from this length
    pooled_tolerance: float = 0.0  # E066: link up to this x the calibrated divergence; 0 exact
    features: str = "v0"  # E071: v0 (log TNF and depth) | file (a features file); E072: encoder
    encoder_epochs: int = 15  # E072: binner.encoder's training (SemiBin2 2.6.1's defaults)
    encoder_max_negatives: int = 4_000_000  # random negative pairs per epoch, at most
    encoder_joint: bool = False  # one model for all samples instead of one per sample
    encoder_train_min_length: int = 2500  # contigs that train the encoder (all are embedded)
    encoder_batch_size: int = 2048  # pairs (hinge) or contigs (ntxent) per optimizer step
    encoder_members: int = 1  # E073: models per sample (seeds seed, seed + 1, ...), side by side
    encoder_loss: str = "hinge"  # E073: hinge (SemiBin2's pairs) | ntxent (in-batch, as COMEBin)
    encoder_temperature: float = 0.1  # ntxent: the softmax temperature
    encoder_augment: bool = False  # ntxent: E071's depth augmentation on one view of each pair
    encoder_fragments: int = 0  # ntxent (E076): short-fragment views (1-2.5 kb) per training contig
    ensemble: str = "concat"  # E073: a multi-member embedding as one graph or one per member (pool)

    def __post_init__(self) -> None:
        if self.method not in METHODS:
            raise ValueError(f"unknown method {self.method!r}; available: {METHODS}")
        for key in TUPLE_KEYS:
            object.__setattr__(self, key, tuple(float(x) for x in getattr(self, key)))
        object.__setattr__(self, "long_groups_tolerances", tuple(self.long_groups_tolerances))
        object.__setattr__(self, "taxonomy_ranks", tuple(self.taxonomy_ranks))
        if self.min_contig_length < 1 or self.min_bin_bp < 0 or self.min_cluster_size < 2:
            raise ValueError("min_contig_length >= 1, min_bin_bp >= 0 and min_cluster_size >= 2")
        foreign = [
            f.name
            for f in fields(self)
            if f.name not in METHOD_KEYS[self.method] and getattr(self, f.name) != f.default
        ]
        if foreign:
            raise ValueError(f"settings {foreign} do not apply to method {self.method!r}")
        if self.method == "v0":
            self._check_v0()

    def _check_v0(self) -> None:
        if self.depth_weight < 0 or self.knn_k < 1 or self.singleton_min_bp < 0:
            raise ValueError("depth_weight >= 0, knn_k >= 1 and singleton_min_bp >= 0")
        if not 0 < self.marker_min_hmm_coverage <= 1:
            raise ValueError("marker_min_hmm_coverage must be in (0, 1]")
        if not (self.leiden_percentiles and self.leiden_bandwidths and self.leiden_resolutions):
            raise ValueError("the Leiden grid needs at least one value per axis")
        if self.long_groups_min_bp < 0:
            raise ValueError("long_groups_min_bp must be >= 0 (0 turns long-contig groups off)")
        tolerances = self.long_groups_tolerances
        if (
            not tolerances
            or any(not isinstance(t, int) or isinstance(t, bool) or t < 0 for t in tolerances)
            or len(set(tolerances)) != len(tolerances)
        ):
            raise ValueError("long_groups_tolerances must be distinct integers >= 0, at least one")
        if not isinstance(self.encoder_joint, bool):
            raise ValueError("encoder_joint must be true or false")
        if not isinstance(self.encoder_augment, bool):
            raise ValueError("encoder_augment must be true or false")
        if self.ensemble not in ENSEMBLE_MODES:
            raise ValueError(f"ensemble must be one of {ENSEMBLE_MODES}, not {self.ensemble!r}")
        if not isinstance(self.taxonomy_candidates, bool):
            raise ValueError("taxonomy_candidates must be true or false")
        from binner.taxonomy import CANDIDATE_RANKS

        ranks = self.taxonomy_ranks
        if not ranks or len(set(ranks)) != len(ranks) or set(ranks) - set(CANDIDATE_RANKS):
            raise ValueError(f"taxonomy_ranks must be distinct ranks of {CANDIDATE_RANKS}")
        if self.taxonomy_split not in ("off", *CANDIDATE_RANKS):
            raise ValueError(f"taxonomy_split must be off or one of {CANDIDATE_RANKS}")
        if not isinstance(self.taxonomy_recruit, bool):
            raise ValueError("taxonomy_recruit must be true or false")
        if self.taxonomy_recruit and (self.features not in ("encoder", "file")
                                      or self.multisplit == "off"):  # fmt: skip
            raise ValueError("taxonomy_recruit needs features: encoder or file and multisplit")
        from binner.multisplit import MODES

        if self.multisplit not in MODES:
            raise ValueError(f"multisplit must be one of {MODES}, not {self.multisplit!r}")
        if self.recruit not in RECRUIT_MODES:
            raise ValueError(f"recruit must be one of {RECRUIT_MODES}, not {self.recruit!r}")
        if self.recruit_min_contig_length > self.min_contig_length:
            raise ValueError("recruit_min_contig_length must be at most min_contig_length")
        if self.pooled not in POOLED_MODES:
            raise ValueError(f"pooled must be one of {POOLED_MODES}, not {self.pooled!r}")
        if self.pooled != "off" and self.multisplit == "off":
            raise ValueError("pooled links the samples of a multi-split input; set multisplit")
        if self.pooled_min_overlap < 31 or self.pooled_single_min_bp < 0:
            raise ValueError("pooled_min_overlap >= 31 and pooled_single_min_bp >= 0")
        if not 0 <= self.pooled_tolerance <= 50:
            raise ValueError("pooled_tolerance must be in [0, 50]")
        if self.features not in FEATURE_MODES:
            raise ValueError(f"features must be one of {FEATURE_MODES}, not {self.features!r}")
        if self.reassemble not in REASSEMBLE_MODES:
            raise ValueError(f"reassemble must be one of {REASSEMBLE_MODES}")
        self.reassemble_params()
        self.encoder_params()
        self.leiden_runs()  # LeidenRun, DasToolParams and RecruitParams validate their values
        self.dastool_params()
        self.recruit_params()

    def reassemble_params(self):
        from binner.reassemble import ReassembleParams

        return ReassembleParams(
            min_completeness=float(self.reassemble_min_completeness),
            max_coverage=float(self.reassemble_max_coverage),
            min_bin_bp=self.min_bin_bp,
            seed=self.seed,
        )

    def uses_taxonomy(self) -> bool:
        """Whether the config reads a taxa file (candidates, split or recruit; E055, E069, E076)."""
        return self.method == "v0" and (
            self.taxonomy_candidates or self.taxonomy_split != "off" or self.taxonomy_recruit
        )

    def leiden_runs(self):
        from binner.graph import LeidenRun

        return [
            LeidenRun(p, b, r)
            for p in self.leiden_percentiles
            for b in self.leiden_bandwidths
            for r in self.leiden_resolutions
        ]

    def dastool_params(self):
        from binner.select import DasToolParams

        return DasToolParams(
            score_threshold=self.dastool_score_threshold,
            duplicate_penalty=self.dastool_duplicate_penalty,
            megabin_penalty=self.dastool_megabin_penalty,
            max_iter_post_threshold=self.dastool_max_iter_post_threshold,
            tie_break=self.dastool_tie_break,
        )

    def encoder_params(self):
        from binner.encoder import EncoderParams

        return EncoderParams(
            epochs=self.encoder_epochs,
            max_negatives=self.encoder_max_negatives,
            train_min_length=self.encoder_train_min_length,
            batch_size=self.encoder_batch_size,
            joint=bool(self.encoder_joint),
            seed=self.seed,
            members=self.encoder_members,
            loss=self.encoder_loss,
            temperature=self.encoder_temperature,
            augment=bool(self.encoder_augment),
            fragments=self.encoder_fragments,
        )

    def recruit_params(self):
        from binner.recruit import RecruitParams

        return RecruitParams(
            min_length=self.recruit_min_contig_length,
            alpha=self.recruit_alpha,
            tau=self.recruit_tau,
            depth_columns=self.recruit_depth_columns,
            fusion=self.recruit_fusion,
            fusion_max_shape=self.recruit_fusion_max_shape,
            fusion_max_jsd=self.recruit_fusion_max_jsd,
            fusion_min_share=self.recruit_fusion_min_share,
            fusion_max_shared=self.recruit_fusion_max_shared_families,
            fusion_max_shape_asm=self.recruit_fusion_max_shape_asm,
            alpha_composition=self.recruit_composition_alpha,
            recruiter="learned" if self.recruit == "learned" else "likelihood",
            learned_alpha=self.recruit_learned_alpha,
            seed=self.seed,
        )

    def read_floor(self) -> int:
        """The shortest contig the method reads (below `min_contig_length` only to recruit)."""
        if self.method == "v0" and self.recruit != "off":
            return min(self.min_contig_length, self.recruit_min_contig_length)
        return self.min_contig_length

    @classmethod
    def from_yaml(cls, path: str | Path) -> Config:
        data = yaml.safe_load(Path(path).read_text()) or {}
        known = {f.name for f in fields(cls)}
        unknown = sorted(set(data) - known)
        if unknown:
            raise ValueError(f"{path}: unknown config keys {unknown}")
        method = data.get("method", cls.method)
        if method in METHOD_KEYS:
            unused = sorted(set(data) - set(METHOD_KEYS[method]))
            if unused:
                raise ValueError(f"{path}: keys {unused} do not apply to method {method!r}")
        return cls(**data)

    def as_dict(self) -> dict:
        """The chosen method's settings (lists for tuples), as recorded in run.json."""
        out = {}
        for key in METHOD_KEYS[self.method]:
            value = getattr(self, key)
            out[key] = list(value) if isinstance(value, tuple) else value
        return out

    def digest(self) -> str:
        """Short stable hash of the method's settings, for logs and caches.

        Keys in `ADDED_KEYS` count only when they differ from their default.
        """
        defaults = {f.name: f.default for f in fields(self)}
        settings = {
            k: v
            for k, v in self.as_dict().items()
            if not (k in ADDED_KEYS[self.method] and getattr(self, k) == defaults[k])
        }
        payload = json.dumps(settings, sort_keys=True).encode()
        return hashlib.sha256(payload).hexdigest()[:12]


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


@dataclass
class RunResult:
    binning: dict[str, str]
    stats: dict
    artifacts: dict = field(default_factory=dict)


def _read_contigs(contigs_path, min_length: int):
    ids, seqs, total, total_bp = [], [], 0, 0
    for name, seq in read_fasta(contigs_path):
        total += 1
        total_bp += len(seq)
        if len(seq) >= min_length:
            ids.append(name)
            seqs.append(seq)
    return ids, seqs, total, total_bp


def _floor(ids, seqs, lengths, depth_path, config: Config, timings: dict):
    t0 = time.perf_counter()
    comp = np.log(kmer_frequencies(seqs, config.kmer_k, config.kmer_pseudocount))
    blocks = [standardize(comp)]
    n_samples = 0
    if depth_path is not None and ids:
        depth = read_depth(depth_path)
        n_samples = len(depth.samples)
        abun = abundance_features(depth.rows(ids), config.abundance_transform)
        blocks.append(standardize(abun) * config.abundance_weight)
    features = np.hstack(blocks) if ids else np.zeros((0, 1))
    timings["features"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    labels = hdbscan_bins(features, config.min_cluster_size)
    timings["cluster"] = time.perf_counter() - t0

    binning: dict[str, str] = {}
    kept = [
        lab
        for lab in np.unique(labels)
        if lab >= 0 and lengths[labels == lab].sum() >= config.min_bin_bp
    ]
    for new, lab in enumerate(sorted(kept, key=lambda lab: -lengths[labels == lab].sum()), start=1):
        for i in np.flatnonzero(labels == lab):
            binning[ids[i]] = f"bin_{new:05d}"
    return binning, {"samples": n_samples, "bins": len(kept)}, {}


def _depth_table(source) -> DepthTable:
    """The depth table itself, or the one at a path (read when a stage needs it)."""
    return source if isinstance(source, DepthTable) else read_depth(source)


def v0_features(seqs, depth: np.ndarray, config: Config) -> np.ndarray:
    """Log TNF and log(1 + depth), z-scored, block-scaled, depth weighted (float32)."""
    tnf = standardize(np.log(kmer_frequencies(seqs, config.kmer_k, config.kmer_pseudocount)))
    dep = standardize(np.log1p(depth))
    return np.hstack(
        [tnf / np.sqrt(tnf.shape[1]), config.depth_weight * dep / np.sqrt(dep.shape[1])]
    ).astype(np.float32)


def feature_members(path: str | Path) -> int:
    """The number of members a features file's columns hold side by side (`members`; 1)."""
    with np.load(path, allow_pickle=False) as npz:
        members = int(npz["members"]) if "members" in npz.files else 1
    if members < 1:
        raise ValueError(f"{path}: members must be >= 1")
    return members


def member_blocks(x: np.ndarray, members: int) -> list[np.ndarray]:
    """An ensemble embedding's members: `members` equal blocks of columns (E073)."""
    if members < 1 or x.shape[1] % members:
        raise ValueError(f"{x.shape[1]} feature columns do not split into {members} members")
    width = x.shape[1] // members
    return [x[:, m * width : (m + 1) * width] for m in range(members)]


def read_features(path: str | Path, ids) -> np.ndarray:
    """The rows of a features file (`.npz`: `ids`, strings; `x`, n x d) for `ids`, in order.

    Every id must have a row, and every value must be finite. An ensemble's file also
    holds `members`, the number of equal column blocks in `x` (`feature_members`).
    """
    with np.load(path, allow_pickle=False) as npz:
        names = [str(c) for c in npz["ids"]]
        x = np.asarray(npz["x"], dtype=np.float32)
    if x.ndim != 2 or len(x) != len(names):
        raise ValueError(f"{path}: x must be a matrix with one row per id")
    if len(set(names)) != len(names):
        raise ValueError(f"{path}: duplicate ids")
    index = {c: i for i, c in enumerate(names)}
    missing = [c for c in ids if c not in index]
    if missing:
        raise KeyError(f"{len(missing)} contigs have no row in {path}, e.g. {missing[0]!r}")
    rows = x[[index[c] for c in ids]]
    if not np.all(np.isfinite(rows)):
        raise ValueError(f"{path}: features must be finite")
    return rows


def candidate_pool(
    labels: np.ndarray, has_marker: np.ndarray, lengths: np.ndarray, singleton_min_bp: int
) -> list[tuple[str, np.ndarray]]:
    """Every cluster with a marker gene from each Leiden run, then the long contigs alone.

    Names: `L<run>.<cluster>` and `S.<contig index>`. Earlier candidates win ties
    of identical contig sets in selection.
    """
    pool: list[tuple[str, np.ndarray]] = []
    for r, row in enumerate(labels):
        if not len(row):
            continue
        marked = np.bincount(row, weights=has_marker.astype(np.float64)) > 0
        order = np.argsort(row, kind="stable")
        bounds = np.flatnonzero(np.diff(row[order])) + 1
        for members in np.split(order, bounds):
            label = row[members[0]]
            if marked[label]:
                pool.append((f"L{r}.{label}", members))
    for i in np.flatnonzero(lengths >= singleton_min_bp):
        pool.append((f"S.{i}", np.array([i])))
    return pool


def load_pool(path: str | Path, singleton_min_bp: int) -> list[tuple[str, np.ndarray]]:
    """A v0 run's candidate pool, in pipeline order, rebuilt from its `candidates.npz`."""
    npz = np.load(path)
    pool = candidate_pool(npz["labels"], npz["has_marker"], npz["lengths"], singleton_min_bp)
    offsets, members = npz["extra_offsets"], npz["extra_members"]
    for k, name in enumerate(npz["extra_names"]):
        pool.append((str(name), members[offsets[k] : offsets[k + 1]].astype(np.int64)))
    return pool


def _peak_mb() -> dict[str, float]:
    """Peak resident memory so far (MB): this process, and its largest finished child."""
    unit = 1 if sys.platform == "darwin" else 1024  # ru_maxrss: bytes on macOS, KiB on Linux
    own = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit / 1e6
    child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * unit / 1e6
    return {"self": round(own, 1), "children": round(child, 1)}


def _v0(
    ids,
    seqs,
    lengths,
    depth_path,
    config: Config,
    timings: dict,
    *,
    refs_dir,
    cache_dir,
    threads,
    separator,
    taxonomy_path=None,
    short_ids=(),
    short_seqs=(),
    taxa=None,
    features_path=None,
    split_depth_path=None,
):
    from binner.graph import knn, knn_edges, leiden_grid, leiden_workers
    from binner.groups import long_contig_groups
    from binner.markers import PANELS, find_markers, reference_path
    from binner.multisplit import (
        pool_by_sample,
        same_sample_edges,
        sample_index,
        stack_labels,
    )
    from binner.select import Misfit, dastool

    if depth_path is None:
        raise ValueError("method v0 needs a depth table")
    if config.markers not in PANELS:
        raise ValueError(f"unknown marker panel {config.markers!r}; available: {sorted(PANELS)}")
    n = len(ids)
    stats: dict = {}
    memory: dict = {}
    samples, sample_names = sample_index(ids, None if config.multisplit == "off" else separator)
    # The taxonomy mode's labels per contig and rank (E055, E069), read before any slow stage;
    # the pooled pass gives its pieces' labels as `taxa`.
    if config.taxonomy_candidates:
        from binner.taxonomy import read_taxa, taxon_candidates

        if taxa is None:
            if taxonomy_path is None:
                raise ValueError(
                    "the config sets taxonomy_candidates; give a taxa file (--taxonomy)"
                )
            taxa = {rank: read_taxa(taxonomy_path, ids, rank) for rank in config.taxonomy_ranks}

    t0 = time.perf_counter()
    panel = PANELS[config.markers]
    table, stats["markers"] = find_markers(
        ids,
        seqs,
        panel,
        reference_path(panel, refs_dir),
        min_hmm_coverage=config.marker_min_hmm_coverage,
        threads=threads,
        cache_dir=cache_dir,
    )
    counts = table.counts(n)
    has_marker = np.asarray(counts.sum(axis=1)).ravel() > 0
    timings["markers"] = time.perf_counter() - t0
    memory["markers"] = _peak_mb()

    t0 = time.perf_counter()
    depth = _depth_table(depth_path)
    stats["samples"] = len(depth.samples)
    embedding = None
    n_members = 1
    if config.features == "file":
        x = read_features(features_path, ids)
        n_members = feature_members(features_path)
        stats["features"] = {"source": "file", "dimensions": int(x.shape[1]),
                             "members": n_members}  # fmt: skip
    elif config.features == "encoder":
        from binner.encoder import embed, read_split_depth

        h1, h2, read_samples = read_split_depth(split_depth_path, ids)
        x, enc_stats = embed(
            seqs, h1, h2, samples, sample_names, config.encoder_params(), threads=threads,
            cache_dir=cache_dir, depth_names=read_samples,
        )
        del h1, h2
        embedding = x
        n_members = config.encoder_members
        stats["features"] = {"source": "encoder", "read_samples": read_samples, **enc_stats}
    else:
        x = v0_features(seqs, depth.rows(ids), config)
    del depth
    timings["features"] = time.perf_counter() - t0
    memory["features"] = _peak_mb()

    # Graphs: one per sample (split-and-cluster, and `off` with its single sample). An
    # ensemble embedding (E073) is one graph on all its columns (`concat`) or one graph and
    # Leiden grid per member (`pool`), whose clusters all enter one candidate pool; the
    # misfit tie-break then sees every member's edges, each distance over its member's
    # sample median.
    grid = config.leiden_runs()
    blocks = member_blocks(x, n_members) if config.ensemble == "pool" else [x]
    runs = grid * len(blocks)
    stats["ensemble"] = {"members": n_members, "mode": config.ensemble, "graphs": len(blocks)}
    graph_sets = [np.flatnonzero(samples == s) for s in range(len(sample_names))]
    timings["knn"] = timings["leiden"] = 0.0
    parts, edges, seed_sets, graphs = [], [], [], []
    scale = np.zeros(n)  # each contig's sample median kNN distance (the misfit tie-break)
    for idx in graph_sets:
        m = len(idx)
        seeds = table.seed_contigs(within=idx)
        seed_sets.append(seeds)
        entry = {"contigs": int(m), "edges": 0}
        member_labels = []
        for xb in blocks:
            if m < 2:
                member_labels.append(np.zeros((len(grid), m), dtype=np.int32))
                continue
            t0 = time.perf_counter()
            xs = xb if m == n else xb[idx]
            lu, lv, ld = knn_edges(*knn(xs, min(config.knn_k, m - 1), threads=threads))
            del xs
            entry["knn_seconds"] = round(entry.get("knn_seconds", 0) + time.perf_counter() - t0, 3)
            timings["knn"] += time.perf_counter() - t0
            t0 = time.perf_counter()
            fixed = None
            if config.leiden_fix_seeds and len(seeds):
                fixed = np.zeros(m, dtype=bool)
                fixed[np.searchsorted(idx, seeds)] = True
            member_labels.append(
                leiden_grid(
                    m, lu, lv, ld, lengths[idx], grid, seed=config.seed, fixed=fixed,
                    threads=threads,
                )  # fmt: skip
            )
            seconds = time.perf_counter() - t0
            entry["leiden_seconds"] = round(entry.get("leiden_seconds", 0) + seconds, 3)
            entry["leiden_workers"] = leiden_workers(len(lu), len(grid), threads)
            timings["leiden"] += seconds
            entry["edges"] += int(len(lu))
            if len(blocks) > 1 and len(ld):  # pool: distances in units of the member's median
                ld = ld / max(float(np.median(ld)), 1e-12)
            edges.append((lu, lv, ld) if m == n else (idx[lu], idx[lv], ld))
            if len(ld):
                scale[idx] = 1.0 if len(blocks) > 1 else np.median(ld)
        parts.append((idx, np.vstack(member_labels)))
        graphs.append(entry)
    kept_x = x if config.taxonomy_recruit else None  # E076: T-rec reads them after the split
    del x, blocks
    memory["graph"] = _peak_mb()
    labels = stack_labels(parts, len(runs), n)
    del parts
    if edges:
        u, v, d = (np.concatenate(e) for e in zip(*edges, strict=True))
    else:
        u, v, d = np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64)
    del edges
    if n >= 2:
        stats["graph_edges"] = int(len(u))

    pool = candidate_pool(labels, has_marker, lengths, config.singleton_min_bp)
    extra: list[tuple[str, np.ndarray]] = []
    if config.long_groups_min_bp and n >= 2:
        gu, gv, gd = same_sample_edges(u, v, d, samples)
        for tolerance in config.long_groups_tolerances:
            extra += long_contig_groups(
                lengths, counts, gu, gv, gd, config.long_groups_min_bp,
                max_duplicated=tolerance, prefix="G" if tolerance == 0 else f"G{tolerance}",
            )  # fmt: skip
        stats["long_groups"] = len(extra)
    if taxa is not None:
        stats["taxonomy"] = {}
        for rank, of_contig in taxa.items():
            taxon = taxon_candidates(of_contig, samples, has_marker, rank)
            extra += taxon
            stats["taxonomy"][rank] = {
                "contigs": int((of_contig >= 0).sum()),
                "bp": int(lengths[of_contig >= 0].sum()),
                "taxa": len(np.unique(of_contig[of_contig >= 0])),
                "candidates": len(taxon),
            }
    pool += extra
    misfit = Misfit(u, v, d, scale, lengths) if config.dastool_tie_break == "misfit" else None
    del u, v, d

    # Selection, one sample at a time: candidates of different samples share no
    # contig, and each sample gets DAS Tool's full stopping rule.
    t0 = time.perf_counter()
    selected = []
    stats["selection"] = {}
    per_sample = []
    for s, part in enumerate(pool_by_sample(pool, samples, len(sample_names))):
        chosen, part_stats = dastool(part, counts, lengths, config.dastool_params(), tie=misfit)
        selected += chosen
        for key, value in part_stats.items():
            stats["selection"][key] = stats["selection"].get(key, 0) + value
        members = samples == s
        per_sample.append(
            {
                "name": sample_names[s],
                "contigs": int(members.sum()),
                "bp": int(lengths[members].sum()),
                "candidates": len(part),
                "selected": len(chosen),
            }
        )
    timings["select"] = time.perf_counter() - t0
    memory["select"] = _peak_mb()

    binning: dict[str, str] = {}
    rows = []
    kept = [s for s in selected if s.size >= config.min_bin_bp]
    for number, s in enumerate(kept, start=1):
        bin_id = f"bin_{number:05d}"
        for i in s.contigs:
            binning[ids[i]] = bin_id
        rows.append((bin_id, s))
    recruits = []
    if config.recruit != "off":
        from scipy import sparse

        from binner.recruit import recruit

        t0 = time.perf_counter()
        all_ids = list(ids) + list(short_ids)
        table = _depth_table(depth_path)
        depth_all = table.rows(all_ids)
        del table
        samples_all, _ = sample_index(all_ids, None if config.multisplit == "off" else separator)
        lengths_all = np.concatenate(
            [lengths, np.array([len(x) for x in short_seqs], dtype=np.int64)]
        )
        result = recruit(
            list(seqs) + list(short_seqs), lengths_all, samples_all, depth_all, n,
            [s.contigs for s in kept], pool, sparse.csr_matrix(counts), config.recruit_params(),
        )  # fmt: skip
        for row, b in sorted(result.bin_of.items()):
            binning[all_ids[row]] = rows[b][0]
            recruits.append((all_ids[row], rows[b][0], result.kind[row]))
        stats["recruit"] = result.stats
        timings["recruit"] = time.perf_counter() - t0
        memory["recruit"] = _peak_mb()
    seeds = np.sort(np.concatenate(seed_sets)) if seed_sets else np.zeros(0, dtype=np.int64)
    stats.update(
        seeds=int(len(seeds)),
        leiden_runs=len(runs),
        clusters_per_run=[int(len(np.unique(r))) for r in labels],
        bins=len(kept),
        multisplit={
            "mode": config.multisplit,
            "samples": list(sample_names),
            "per_sample": per_sample,
            "graphs": graphs,
        },
        peak_memory_mb=memory,
    )
    artifacts = {
        "labels": labels,
        "runs": runs,
        "seeds": seeds,
        "has_marker": has_marker,
        "extra": extra,
        "selection": rows,
        "samples": samples,
        "sample_names": sample_names,
        "recruits": recruits,
    }
    if embedding is not None:
        artifacts["embedding"] = embedding
        artifacts["members"] = n_members
    if config.taxonomy_recruit:  # E076: T-rec reads the features and markers after the split
        artifacts.update(features=kept_x, members=n_members, marker_counts=counts)
    return binning, stats, artifacts


def _pooled(contigs_path, depth_path, binning, selection, config: Config, timings: dict, *,
            refs_dir, cache_dir, threads, separator, taxonomy_path=None):  # fmt: skip
    """The pooled pass (E065): v0 on the cross-sample pieces, joined with the per-sample bins.

    `binning` and `selection` are the per-sample result: {contig: bin} and the selected bins
    with their marker quality. Returns the joined {contig: bin}, the lengths of its contigs,
    statistics and artifacts.
    """
    from binner import link
    from binner.pooled import join

    t0 = time.perf_counter()
    contigs = link.read_contigs(contigs_path, separator)
    eps, calibration = link.tolerance(contigs, config.pooled_tolerance, threads=threads)
    pieces = link.link(contigs, config.pooled_min_overlap, threads=threads, eps=eps)
    chosen = np.flatnonzero(pieces.span >= config.read_floor())
    stats = {"link": pieces.stats, "pieces_read": len(chosen)}
    if calibration:
        stats["calibration"] = calibration
    timings["pooled_link"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    table = read_depth(depth_path)
    plain = [c for c, name in enumerate(table.samples) if not name.endswith("_asm_em")]
    values = link.depth(contigs, pieces, table.rows(contigs.names), plain)[chosen]
    names = [f"P{p}" for p in chosen]
    depth = DepthTable(names, table.samples, values)
    del table
    seqs = link.sequences(contigs, pieces, chosen)
    contigs.seq = np.zeros(0, dtype=np.uint8)  # the largest array, not needed any more
    # A piece of one contig carries no evidence from other samples, only its length.
    span = pieces.span[chosen]
    linked = np.bincount(pieces.piece)[chosen] > 1
    long_ = (span >= config.min_contig_length) & (linked | (span >= config.pooled_single_min_bp))
    split = {k: ([names[i] for i in np.flatnonzero(m)], [seqs[i] for i in np.flatnonzero(m)])
             for k, m in (("long", long_), ("short", ~long_))}  # fmt: skip
    del seqs
    taxa = None  # E069: a piece takes the label that holds most of its labelled bp
    if config.taxonomy_candidates:
        from binner.taxonomy import piece_labels, read_taxa

        if taxonomy_path is None:
            raise ValueError("the config sets taxonomy_candidates; give a taxa file (--taxonomy)")
        taxa = {}
        for rank in config.taxonomy_ranks:
            of_contig = read_taxa(taxonomy_path, contigs.names, rank)
            of_piece = piece_labels(of_contig, pieces.piece, contigs.length, len(pieces.span))
            taxa[rank] = of_piece[chosen][long_]
    timings["pooled_inputs"] = time.perf_counter() - t0

    inner: dict[str, float] = {}
    found, inner_stats, artifacts = _v0(
        *split["long"],
        span[long_],
        depth,
        replace(config, pooled="off", multisplit="off", features="v0", taxonomy_recruit=False),
        inner,
        refs_dir=refs_dir,
        cache_dir=cache_dir,
        threads=threads,
        separator=None,
        short_ids=split["short"][0],
        short_seqs=split["short"][1],
        taxa=taxa,
    )
    timings.update((f"pooled_{k}", v) for k, v in inner.items())

    t0 = time.perf_counter()

    def index(rows):  # bin name -> number, and each bin's completeness - 5 x contamination
        quality = [s.quality.completeness - 5 * s.quality.contamination for _, s in rows]
        return {name: i for i, (name, _) in enumerate(rows)}, np.array(quality)

    own_index, own_quality = index(selection)
    pooled_index, pooled_quality = index(artifacts["selection"])
    of_piece = np.full(len(pieces.span), -1, dtype=np.int64)
    for piece, b in found.items():
        of_piece[int(piece[1:])] = pooled_index[b]
    own = np.array([own_index[binning[c]] if c in binning else -1 for c in contigs.names])
    length = contigs.length
    kept, taken, added = join(own, of_piece[pieces.piece], contigs.sample, length, own_quality,
                              pooled_quality, config.min_bin_bp)  # fmt: skip
    own_names = [name for name, _ in selection]
    pooled_names = [b.replace("bin_", "pooled_") for b, _ in artifacts["selection"]]
    joined = {}
    for i in np.flatnonzero((kept >= 0) | (taken >= 0)):
        joined[contigs.names[i]] = (
            own_names[kept[i]] if kept[i] >= 0 else pooled_names[taken[i]]
        )  # fmt: skip
    replaced = {b for a in added for b in a.replaced}
    sample_names = list(dict.fromkeys(c.split(separator, 1)[0] for c in contigs.names))
    stats |= {
        "bins": len(pooled_names),
        "versions_new": sum(not a.replaced for a in added),
        "versions_replacing": sum(bool(a.replaced) for a in added),
        "bins_replaced": len(replaced),
        "bp_new": sum(a.bp for a in added if not a.replaced),
        "pass": inner_stats,
    }
    timings["pooled_join"] = time.perf_counter() - t0
    used = {contigs.names[i]: int(length[i]) for i in np.flatnonzero((kept >= 0) | (taken >= 0))}
    rows = [(pooled_names[a.pooled], sample_names[a.sample], a.contigs, a.bp,
             ",".join(own_names[b] for b in a.replaced)) for a in added]  # fmt: skip
    named = [(pooled_names[i], s) for i, (_, s) in enumerate(artifacts["selection"])]
    return joined, used, stats, {"pooled": rows, "pooled_selection": named}


def bin_contigs(
    contigs_path: str | Path,
    depth_path: str | Path | None,
    config: Config,
    *,
    refs_dir: str | Path | None = None,
    cache_dir: str | Path | None = None,
    threads: int = 1,
    separator: str | None = None,
    taxonomy_path: str | Path | None = None,
    features_path: str | Path | None = None,
    split_depth_path: str | Path | None = None,
) -> RunResult:
    """Run the configured method; return the binning and run statistics (no files written).

    `separator` marks a multi-split input (contig ids `<sample><separator><name>`);
    v0 uses it when `config.multisplit` is on, and the floor ignores it.
    `taxonomy_path` is the taxa file of v0's taxonomy mode (`taxonomy_candidates`,
    `taxonomy_split`): required when the config uses it, refused when it does not.
    `features_path` is the features file of `features: file`, likewise, and
    `split_depth_path` the split depth table of `features: encoder` (`binner.encoder`).
    """
    uses_file = config.method == "v0" and config.features == "file"
    if uses_file and features_path is None:
        raise ValueError("the config sets features: file; give a features file (--features)")
    if features_path is not None and not uses_file:
        raise ValueError("a features file was given, but the config does not set features: file")
    uses_encoder = config.method == "v0" and config.features == "encoder"
    if uses_encoder and split_depth_path is None:
        raise ValueError("the config sets features: encoder; give a split depth table "
                         "(--split-depth, from binner depth sample --halves)")  # fmt: skip
    if split_depth_path is not None and not uses_encoder:
        raise ValueError("a split depth table was given, but the config does not set "
                         "features: encoder")  # fmt: skip
    if config.uses_taxonomy() and taxonomy_path is None:
        raise ValueError("the config uses taxonomy; give a taxa file (--taxonomy)")
    if taxonomy_path is not None and not config.uses_taxonomy():
        raise ValueError(
            "a taxa file was given, but the config uses no taxonomy"
            " (configs/taxonomy.yaml is the default with the taxonomy split)"
        )
    timings: dict[str, float] = {}
    t0 = time.perf_counter()
    ids, seqs, total, total_bp = _read_contigs(contigs_path, config.read_floor())
    short_ids, short_seqs = [], []
    if config.read_floor() < config.min_contig_length:  # contigs read only to recruit them
        keep = [len(x) >= config.min_contig_length for x in seqs]
        short_ids = [c for c, k in zip(ids, keep, strict=True) if not k]
        short_seqs = [x for x, k in zip(seqs, keep, strict=True) if not k]
        ids = [c for c, k in zip(ids, keep, strict=True) if k]
        seqs = [x for x, k in zip(seqs, keep, strict=True) if k]
    lengths = np.array([len(s) for s in seqs], dtype=np.int64)
    timings["read"] = time.perf_counter() - t0
    if config.method == "baseline-hdbscan":
        if taxonomy_path is not None:
            raise ValueError("method baseline-hdbscan takes no taxa file")
        binning, method_stats, artifacts = _floor(ids, seqs, lengths, depth_path, config, timings)
    else:
        binning, method_stats, artifacts = _v0(
            ids,
            seqs,
            lengths,
            depth_path,
            config,
            timings,
            refs_dir=refs_dir,
            cache_dir=cache_dir,
            threads=threads,
            separator=separator,
            taxonomy_path=taxonomy_path,
            short_ids=short_ids,
            short_seqs=short_seqs,
            features_path=features_path,
            split_depth_path=split_depth_path,
        )
    length_of = dict(zip(ids, lengths.tolist(), strict=True))
    length_of.update((c, len(x)) for c, x in zip(short_ids, short_seqs, strict=True))
    if config.method == "v0" and config.pooled != "off" and separator:
        del seqs, short_seqs
        binning, length_of, method_stats["pooled"], pooled_artifacts = _pooled(
            contigs_path, depth_path, binning, artifacts["selection"], config, timings,
            refs_dir=refs_dir, cache_dir=cache_dir, threads=threads, separator=separator,
            taxonomy_path=taxonomy_path,
        )  # fmt: skip
        artifacts.update(pooled_artifacts)
    if config.method == "v0" and config.taxonomy_split != "off":
        from binner.taxonomy import read_taxa, split_bins

        t0 = time.perf_counter()
        names = list(binning)
        by_sample = separator is not None and config.multisplit != "off"
        binning, method_stats["taxonomy_split"] = split_bins(
            names,
            [binning[c] for c in names],
            read_taxa(taxonomy_path, names, config.taxonomy_split),
            np.array([length_of[c] for c in names], dtype=np.int64),
            [c.split(separator, 1)[0] for c in names] if by_sample else None,
            config.min_bin_bp,
            tag=config.taxonomy_split[0],
        )
        timings["taxonomy_split"] = time.perf_counter() - t0
    if config.method == "v0" and config.taxonomy_recruit:
        from binner.taxonomy import read_taxa
        from binner.taxrecruit import own_sample_depth, recruit_by_label

        t0 = time.perf_counter()
        table = _depth_table(depth_path)
        own = own_sample_depth(
            table.samples, table.rows(ids), artifacts["samples"], artifacts["sample_names"]
        )
        del table
        binning, method_stats["taxonomy_recruit"], artifacts["taxonomy_recruits"] = (
            recruit_by_label(
                binning, list(ids), lengths, artifacts["samples"], artifacts.pop("features"),
                artifacts["members"], read_taxa(taxonomy_path, ids, "species"),
                artifacts.pop("marker_counts"), own, contigs_path, threads=threads,
            )
        )  # fmt: skip
        # The pooled pass's length map covers only the contigs it joined; add the recruits.
        added = {c for c, _ in artifacts["taxonomy_recruits"]}
        length_of.update((c, n) for c, n in zip(ids, lengths.tolist(), strict=True) if c in added)
        timings["taxonomy_recruit"] = time.perf_counter() - t0
    artifacts.update(ids=ids, lengths=lengths)
    stats = {
        "contigs_total": total,
        "bp_total": total_bp,
        "contigs_eligible": len(ids),
        "bp_eligible": int(lengths.sum()),
        **method_stats,
        "contigs_binned": len(binning),
        "bp_binned": int(sum(length_of[c] for c in binning)),
        "threads": threads,
        "seconds": {k: round(v, 3) for k, v in timings.items()},
    }
    return RunResult(binning, stats, artifacts)


def _write_selection(path: Path, selection) -> None:
    with open(path, "w") as fh:
        fh.write(
            "bin_id\tsource\ttrimmed\tcontigs\tsize\tn50\tcompleteness\tcontamination\tscore\n"
        )
        for bin_id, s in selection:
            fh.write(
                f"{bin_id}\t{s.name}\t{int(s.trimmed)}\t{len(s.contigs)}\t{s.size}\t{s.n50}\t"
                f"{s.quality.completeness:.2f}\t{s.quality.contamination:.2f}\t{s.score:.4f}\n"
            )


def _write_v0_artifacts(out: Path, artifacts: dict) -> None:
    if "pooled" in artifacts:
        with open(out / "pooled.tsv", "w") as fh:
            fh.write("bin_id\tsample\tcontigs\tbp\treplaces\n")
            for row in artifacts["pooled"]:
                fh.write("\t".join(str(x) for x in row) + "\n")
        _write_selection(out / "pooled-selection.tsv", artifacts["pooled_selection"])
    if artifacts.get("recruits"):
        with open(out / "recruits.tsv", "w") as fh:
            fh.write("contig_id\tbin_id\thow\n")
            for contig, bin_id, how in artifacts["recruits"]:
                fh.write(f"{contig}\t{bin_id}\t{how}\n")
    if artifacts.get("taxonomy_recruits"):  # E076: the contigs T-rec added, and their bins
        with open(out / "taxonomy-recruits.tsv", "w") as fh:
            fh.write("contig_id\tbin_id\n")
            for contig, bin_id in artifacts["taxonomy_recruits"]:
                fh.write(f"{contig}\t{bin_id}\n")
    if artifacts.get("embedding") is not None:  # E072: the encoder's vectors, for features: file
        np.savez(out / "embedding.npz", ids=np.array(artifacts["ids"]), x=artifacts["embedding"],
                 members=artifacts.get("members", 1))  # fmt: skip
    runs = artifacts["runs"]
    extra = artifacts["extra"]
    sizes = [len(m) for _, m in extra]
    np.savez_compressed(
        out / "candidates.npz",
        ids=np.array(artifacts["ids"]),
        lengths=artifacts["lengths"],
        labels=artifacts["labels"],
        runs=np.array([[r.percentile, r.bandwidth, r.resolution] for r in runs]).reshape(-1, 3),
        seeds=artifacts["seeds"],
        has_marker=artifacts["has_marker"],
        samples=artifacts["samples"].astype(np.int32),
        sample_names=np.array(artifacts["sample_names"], dtype=str),
        extra_names=np.array([name for name, _ in extra], dtype=str),
        extra_offsets=np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64),
        extra_members=(
            np.concatenate([m for _, m in extra]).astype(np.int32)
            if extra
            else np.zeros(0, dtype=np.int32)
        ),
    )
    _write_selection(out / "selection.tsv", artifacts["selection"])


def run(
    contigs_path: str | Path,
    depth_path: str | Path | None,
    config: Config,
    out_dir: str | Path,
    *,
    refs_dir: str | Path | None = None,
    cache_dir: str | Path | None = None,
    threads: int = 1,
    separator: str | None = None,
    taxonomy_path: str | Path | None = None,
    features_path: str | Path | None = None,
    split_depth_path: str | Path | None = None,
    reads_path: str | Path | None = None,
) -> RunResult:
    """Bin contigs and write `bins.tsv`, `run.json` and the method's extra files into `out_dir`.

    With `reassemble: own` (E077) the finished bins are rebuilt from the reads in `reads_path`
    (`binner.reassemble`): `bins.tsv` then names the rebuilt contigs, whose sequences are in
    `reassembled.fna`; `bins-assembled.tsv` keeps the binning before, and `reassemble.json`
    each bin's choice.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    reassembling = config.method == "v0" and config.reassemble != "off"
    if reassembling and reads_path is None:
        raise ValueError("reassemble needs a reads table (--reads)")
    if reads_path is not None and not reassembling:
        raise ValueError("--reads needs a v0 config with reassemble on")
    result = bin_contigs(
        contigs_path, depth_path, config,
        refs_dir=refs_dir, cache_dir=cache_dir, threads=threads, separator=separator,
        taxonomy_path=taxonomy_path, features_path=features_path,
        split_depth_path=split_depth_path,
    )  # fmt: skip
    if reassembling:
        from binner.markers import PANELS, reference_path
        from binner.reassemble import read_reads_table, reassemble_bins

        write_bins(out / "bins-assembled.tsv", result.binning)
        binning, new_seqs, rstats = reassemble_bins(
            contigs_path, result.binning, read_reads_table(reads_path),
            PANELS[config.markers], reference_path(PANELS[config.markers], refs_dir),
            out / "reassemble-work", separator=separator, params=config.reassemble_params(),
            threads=threads, cache_dir=cache_dir,
        )  # fmt: skip
        shutil.rmtree(out / "reassemble-work", ignore_errors=True)
        with open(out / "reassembled.fna", "w") as fh:
            for name, seq in new_seqs.items():
                fh.write(f">{name}\n{seq}\n")
        (out / "reassemble.json").write_text(json.dumps(rstats, indent=1) + "\n")
        summary = {k: v for k, v in rstats.items() if k != "bins"}
        stats = {**result.stats, "reassemble": summary}
        stats.setdefault("seconds", {})["reassemble"] = rstats["seconds"]["total"]
        result = replace(result, binning=binning, stats=stats)
    write_bins(out / "bins.tsv", result.binning)
    if config.method == "v0":
        _write_v0_artifacts(out, result.artifacts)
    record = {
        "binner_version": __version__,
        "config": config.as_dict(),
        "config_digest": config.digest(),
        "inputs": {
            "contigs": {"path": str(contigs_path), "sha256": sha256_file(contigs_path)},
            "depth": None
            if depth_path is None
            else {"path": str(depth_path), "sha256": sha256_file(depth_path)},
            "separator": separator,
            "taxonomy": None
            if taxonomy_path is None
            else {"path": str(taxonomy_path), "sha256": sha256_file(taxonomy_path)},
            "features": None
            if features_path is None
            else {"path": str(features_path), "sha256": sha256_file(features_path)},
            "split_depth": None
            if split_depth_path is None
            else {"path": str(split_depth_path), "sha256": sha256_file(split_depth_path)},
            "reads": None
            if reads_path is None
            else {"path": str(reads_path), "sha256": sha256_file(reads_path)},
        },
        "reference_assisted": taxonomy_path is not None,
        "stats": result.stats,
    }
    (out / "run.json").write_text(json.dumps(record, indent=1) + "\n")
    return result
