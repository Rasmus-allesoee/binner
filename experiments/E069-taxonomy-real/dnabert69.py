"""E069: DNABERT-S embeddings of contigs, with a minimal re-implementation of its encoder.

DNABERT-S (Zhou et al., Bioinformatics 2025) is DNABERT-2's architecture (a BERT with ALiBi
attention and gated-GELU feed-forward blocks, 12 layers, 768 dimensions, a BPE vocabulary of
4,096) trained contrastively so that sequences of one species embed close together. Its
published repository ships the model as remote Python code for `transformers`; this file
instead implements the same forward pass in plain PyTorch and loads the weights with
`torch.load(weights_only=True)`, so no downloaded code runs. It is checked by behaviour:
padding and batching do not change an embedding, and windows of one genome embed closer
than windows of two (`probe69.py`).

The embedding of a sequence is the mean of the last layer's token states, [CLS] and [SEP]
included (the repository's README). A contig longer than `window` bp is embedded as the
length-weighted mean of its windows (at most `max_windows`, evenly spread).

Usage: python dnabert69.py MODEL_DIR CONTIGS OUT.npz (--ids IDS.txt | --samples S6,S16)
       [--min-length 1000] [--window 2000] [--max-windows 4] [--threads 4] [--batch-tokens 16000]
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from tokenizers import Tokenizer

HIDDEN, HEADS, LAYERS, INTER = 768, 12, 12, 3072


def alibi_slopes(n: int) -> torch.Tensor:
    start = 2 ** (-(2 ** -(math.log2(n) - 3)))
    if math.log2(n).is_integer():
        return torch.tensor([start * start**i for i in range(n)])
    p = 2 ** math.floor(math.log2(n))
    a = alibi_slopes(p).tolist()
    b = alibi_slopes(2 * p).tolist()[0::2][: n - p]
    return torch.tensor(a + b)


class Encoder(torch.nn.Module):
    def __init__(self, state: dict[str, torch.Tensor]):
        super().__init__()
        self.w = {k: v.float() for k, v in state.items()}
        self.slopes = alibi_slopes(HEADS)

    def forward(self, ids: torch.Tensor, mask: torch.Tensor) -> torch.Tensor:
        """Token ids and a 0/1 mask (batch, length) -> mean-pooled embeddings (batch, 768)."""
        w = self.w
        b, n = ids.shape
        h = (
            w["embeddings.word_embeddings.weight"][ids]
            + w["embeddings.token_type_embeddings.weight"][0]
        )
        h = F.layer_norm(
            h, (HIDDEN,), w["embeddings.LayerNorm.weight"], w["embeddings.LayerNorm.bias"], 1e-12
        )
        pos = torch.arange(n)
        bias = (
            -self.slopes[:, None, None] * (pos[None, :] - pos[:, None]).abs()[None]
        )  # heads, n, n
        bias = bias[None] + (1.0 - mask[:, None, None, :].float()) * -10000.0  # b, heads, n, n
        for i in range(LAYERS):
            p = f"encoder.layer.{i}."
            qkv = F.linear(
                h, w[p + "attention.self.Wqkv.weight"], w[p + "attention.self.Wqkv.bias"]
            )
            q, k, v = qkv.view(b, n, 3, HEADS, HIDDEN // HEADS).permute(2, 0, 3, 1, 4)
            a = F.scaled_dot_product_attention(q, k, v, attn_mask=bias)
            a = a.transpose(1, 2).reshape(b, n, HIDDEN)
            a = F.linear(
                a, w[p + "attention.output.dense.weight"], w[p + "attention.output.dense.bias"]
            )
            h = F.layer_norm(a + h, (HIDDEN,), w[p + "attention.output.LayerNorm.weight"],
                             w[p + "attention.output.LayerNorm.bias"], 1e-12)  # fmt: skip
            g = F.linear(h, w[p + "mlp.gated_layers.weight"])
            g = F.gelu(g[..., :INTER]) * g[..., INTER:]
            g = F.linear(g, w[p + "mlp.wo.weight"], w[p + "mlp.wo.bias"])
            h = F.layer_norm(
                g + h, (HIDDEN,), w[p + "mlp.layernorm.weight"], w[p + "mlp.layernorm.bias"], 1e-12
            )
        m = mask[..., None].float()
        return (h * m).sum(1) / m.sum(1)


def load(model_dir: str) -> tuple[Tokenizer, Encoder]:
    state = torch.load(f"{model_dir}/pytorch_model.bin", map_location="cpu", weights_only=True)
    tok = Tokenizer.from_file(f"{model_dir}/tokenizer.json")
    tok.no_padding()  # the file pads to a fixed length; `transformers` turns that off per call
    tok.no_truncation()
    return tok, Encoder(state)


def windows(seq: str, window: int, max_windows: int) -> list[str]:
    if len(seq) <= window:
        return [seq]
    k = min(max_windows, math.ceil(len(seq) / window))
    starts = np.linspace(0, len(seq) - window, k).round().astype(int)
    return [seq[s : s + window] for s in starts]


@torch.inference_mode()
def embed(tok: Tokenizer, enc: Encoder, seqs: list[str], window: int = 2000, max_windows: int = 4,
          batch_tokens: int = 16000) -> np.ndarray:  # fmt: skip
    """One embedding per sequence (rows in input order)."""
    pieces, owner, weight = [], [], []
    for i, s in enumerate(seqs):
        for x in windows(s.upper(), window, max_windows):
            pieces.append(x)
            owner.append(i)
            weight.append(len(x))
    encoded = tok.encode_batch(pieces)
    lengths = np.array([len(e.ids) for e in encoded])
    order = np.argsort(lengths)
    out = np.zeros((len(pieces), HIDDEN), dtype=np.float32)
    start = 0
    while start < len(order):
        n = lengths[order[start]]
        stop = start
        while stop < len(order) and (stop - start + 1) * lengths[order[stop]] <= batch_tokens:
            stop += 1
        stop = max(stop, start + 1)
        rows = order[start:stop]
        n = int(lengths[rows].max())
        ids = torch.zeros((len(rows), n), dtype=torch.long)
        mask = torch.zeros((len(rows), n), dtype=torch.long)
        for j, r in enumerate(rows):
            e = encoded[r].ids
            ids[j, : len(e)] = torch.tensor(e)
            mask[j, : len(e)] = 1
        out[rows] = enc(ids, mask).numpy()
        start = stop
    result = np.zeros((len(seqs), HIDDEN), dtype=np.float64)
    total = np.zeros(len(seqs))
    for r, (i, wt) in enumerate(zip(owner, weight, strict=True)):
        result[i] += wt * out[r]
        total[i] += wt
    return (result / total[:, None]).astype(np.float32)


def main() -> None:
    from binner.io import read_fasta

    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("model_dir")
    p.add_argument("contigs")
    p.add_argument("out")
    p.add_argument("--ids", help="file with the contig ids to embed, one per line")
    p.add_argument("--samples", help="or: every contig of these samples (ids <sample>C<n>)")
    p.add_argument("--min-length", type=int, default=1000, help="with --samples")
    p.add_argument("--window", type=int, default=2000)
    p.add_argument("--max-windows", type=int, default=4)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--batch-tokens", type=int, default=16000)
    p.add_argument("--chunk", type=int, default=2000, help="contigs per chunk")
    p.add_argument("--parts", help="folder for one file per chunk; a rerun skips finished ones")
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    if a.ids:
        wanted = Path(a.ids).read_text().split()
        keep = set(wanted)
        seq_of = {n: s for n, s in read_fasta(a.contigs) if n in keep}
    else:
        samples = set(a.samples.split(","))
        seq_of = {n: s for n, s in read_fasta(a.contigs)
                  if len(s) >= a.min_length and n.split("C", 1)[0] in samples}  # fmt: skip
        wanted = list(seq_of)
    print(f"{len(wanted)} contigs to embed", flush=True)
    tok, enc = load(a.model_dir)
    vecs = np.zeros((len(wanted), HIDDEN), dtype=np.float32)
    t0 = time.time()
    parts = Path(a.parts) if a.parts else None
    if parts:
        parts.mkdir(parents=True, exist_ok=True)
    for lo in range(0, len(wanted), a.chunk):
        part = wanted[lo : lo + a.chunk]
        f = parts / f"part-{lo // a.chunk:05d}.npz" if parts else None
        if f is not None and f.exists():
            z = np.load(f)
            if [str(x) for x in z["ids"]] != part:
                raise SystemExit(f"{f} holds other contigs than this chunk")
            vecs[lo : lo + len(part)] = z["emb"]
            continue
        vecs[lo : lo + len(part)] = embed(tok, enc, [seq_of[c] for c in part], a.window,
                                          a.max_windows, a.batch_tokens)  # fmt: skip
        if f is not None:
            np.savez(f.with_suffix(".tmp.npz"), ids=np.array(part), emb=vecs[lo : lo + len(part)])
            f.with_suffix(".tmp.npz").rename(f)  # whole files only
        print(f"{lo + len(part)} / {len(wanted)} contigs, {time.time() - t0:.0f} s", flush=True)
    np.savez(a.out, ids=np.array(wanted), emb=vecs, window=a.window, max_windows=a.max_windows)


if __name__ == "__main__":
    main()
