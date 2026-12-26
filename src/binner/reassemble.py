"""Per-bin reassembly from each sample's own reads (E077).

Purpose: rebuild each finished bin's contigs from the read pairs that map to it, with SPAdes,
and keep the rebuilt version when our marker panel scores it at least as well. On a real gut
cohort the rebuilt bins carry longer contigs (genes rejoined across the assembler's breaks)
and lower CheckM2 contamination at the same size; near-miss bins become NC (E077).

Inputs:
- the finished binning (contig -> bin) and the assembly FASTA; contig ids are
  `<sample><separator><name>` for a multi-split input, or any id for one sample;
- a reads table (TSV, no header): `sample<TAB>reads_1[<TAB>reads_2]`, one row per sample;
  one file means interleaved pairs;
- the marker panel and its HMM file (`binner.markers`);
- the tools strobealign and SPAdes (`spades.py`) on the PATH (the default environment
  holds both).

Method, per sample:
1. strobealign maps the sample's reads to the sample's own contigs; only primary
   alignments are used, and pairs with both mates unmapped are not written (`-U`).
2. The noise floor m is the median NM over primary alignments with MAPQ >= 20.
3. A pair belongs to a bin if a mate's primary alignment lies on one of the bin's contigs
   with NM <= m + 5 (MetaWRAP's permissive cut-off, above the run's own noise floor: on
   clean reads m = 0).
4. Bins of at least `min_bin_bp` whose marker completeness is at least `min_completeness`
   and that hold at least 2,000 such pairs are rebuilt: their pairs, thinned at random
   (seeded) to at most `max_coverage` times the bin's length in read bases, go to SPAdes
   `--only-assembler` (MetaWRAP's `--careful` read correction took over 12 minutes a bin),
   one thread per job and as many jobs at once as threads, every sample's bins in one pool,
   largest read set first; contigs of at least 1 kb are kept.
5. The rebuilt version also keeps the original's contigs shorter than 1 kb that its contigs do
   not cover (under half their length aligned at 95% identity, minimap2): the rebuild drops
   what it cannot extend past 1 kb, which on noisy reads costs true coverage (E077 iteration 4).
6. Our markers score the original and the rebuilt bin; the rebuilt one replaces it if its
   DAS Tool score is higher, or equal with a higher N50.

Outputs: the new binning (a rebuilt bin's contigs are `<sample><separator>R<k>.<n>`, or
`R<k>.<n>` for one sample, plus the short contigs it kept), the rebuilt contigs' sequences, and
per-bin statistics.
"""

from __future__ import annotations

import random
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Mapping
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path

NM_ABOVE_FLOOR = 5
NM_KEEP = 15  # pairs are written up to this NM; the floor's cut-off is applied after
MIN_PAIRS = 2000
MIN_CONTIG = 1000
READ_BASES_PER_PAIR = 300
REVCOMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class ReassembleParams:
    min_completeness: float = 50.0
    max_coverage: float = 100.0
    min_bin_bp: int = 200_000
    seed: int = 0

    def __post_init__(self) -> None:
        if not 0 <= self.min_completeness <= 100:
            raise ValueError("reassemble_min_completeness must be in [0, 100]")
        if self.max_coverage <= 0:
            raise ValueError("reassemble_max_coverage must be positive")


def read_reads_table(path: str | Path) -> dict[str, tuple[str, ...]]:
    """sample -> (reads_1, reads_2) or (interleaved,), from a TSV without header."""
    table: dict[str, tuple[str, ...]] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) not in (2, 3) or fields[0] in table:
            raise ValueError(f"{path}: each line is sample, reads_1[, reads_2], once per sample")
        table[fields[0]] = tuple(fields[1:])
    if not table:
        raise ValueError(f"{path}: no samples")
    return table


def sam_pairs(lines: Iterable[str]):
    """Primary records of each pair, mate 1 first: (qname, flag, rname, mapq, nm, seq, qual)."""
    pending: dict[str, tuple] = {}
    for line in lines:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t", 11)
        flag = int(f[1])
        if flag & 0x900 or not flag & 1:
            continue
        rname = f[2] if not flag & 4 else "*"
        nm = NM_KEEP + 1
        if rname != "*" and len(f) > 11:
            i = f[11].find("NM:i:")
            if i >= 0:
                j = f[11].find("\t", i)
                nm = int(f[11][i + 5 : j if j >= 0 else len(f[11])])
        rec = (f[0], flag, rname, int(f[4]), nm, f[9], f[10])
        mate = pending.pop(f[0], None)
        if mate is None:
            pending[f[0]] = rec
        elif flag & 0x40:
            yield rec, mate
        else:
            yield mate, rec


def _as_read(rec) -> tuple[str, str]:
    """The read as sequenced: SAM holds reverse-strand alignments reverse-complemented."""
    if rec[1] & 16:
        return rec[5].translate(REVCOMP)[::-1], rec[6][::-1]
    return rec[5], rec[6]


def split_pairs(lines: Iterable[str], bin_of: Mapping[str, str], folder: Path):
    """Write each bin's pairs (NM in the header) to `folder/<k>.fq`; return files and floor.

    Returns ({bin: path}, {bin: pairs}, median NM over primary alignments with MAPQ >= 20).
    """
    folder.mkdir(parents=True, exist_ok=True)
    names = {b: f"{k}" for k, b in enumerate(sorted(set(bin_of.values())))}
    counts: Counter = Counter()
    hist: Counter = Counter()
    with ExitStack() as stack:
        handles: dict = {}
        for r1, r2 in sam_pairs(lines):
            best: dict[str, int] = {}
            for rec in (r1, r2):
                if rec[2] != "*" and rec[3] >= 20:
                    hist[min(rec[4], 50)] += 1
                b = bin_of.get(rec[2])
                if b is not None and rec[4] <= NM_KEEP:
                    best[b] = min(best.get(b, NM_KEEP + 1), rec[4])
            if not best:
                continue
            (s1, q1), (s2, q2) = _as_read(r1), _as_read(r2)
            for b, nm in best.items():
                fh = handles.get(b)
                if fh is None:
                    path = folder / f"{names[b]}.fq"
                    fh = handles[b] = stack.enter_context(open(path, "w", buffering=1 << 20))
                fh.write(f"@{r1[0]}/1 nm={nm}\n{s1}\n+\n{q1}\n@{r1[0]}/2\n{s2}\n+\n{q2}\n")
                counts[b] += 1
    total, acc, floor = sum(hist.values()), 0, 0
    for k in sorted(hist):
        acc += hist[k]
        if acc >= total / 2:
            floor = k
            break
    files = {b: folder / f"{names[b]}.fq" for b in handles}
    return files, dict(counts), floor


def select_pairs(path: Path, max_nm: int, max_pairs: int, seed: int, out: Path) -> int:
    """Pairs of `path` with NM <= max_nm, thinned at random to at most max_pairs; returns count."""
    records = []
    with open(path) as fh:
        while True:
            lines = [fh.readline() for _ in range(8)]
            if not lines[0]:
                break
            if int(lines[0].split()[1][3:]) <= max_nm:
                records.append("".join(lines))
    if len(records) > max_pairs:
        records = random.Random(seed).sample(records, max_pairs)
    with open(out, "w") as fh:
        fh.writelines(records)
    return len(records)


def spades(reads: Path, work: Path, threads: int) -> list[str]:
    """SPAdes --only-assembler on interleaved pairs; contigs of at least 1 kb."""
    shutil.rmtree(work, ignore_errors=True)
    command = ["spades.py", "--only-assembler", "-t", str(threads), "-m", "32",
               "--12", str(reads), "-o", str(work)]  # fmt: skip
    with open(str(work) + ".log", "w") as log:
        code = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
    contigs: list[str] = []
    result = work / "contigs.fasta"
    if code == 0 and result.exists():
        from binner.io import read_fasta

        contigs = [s for _, s in read_fasta(result) if len(s) >= MIN_CONTIG]
    shutil.rmtree(work, ignore_errors=True)
    return contigs


def uncovered(short: Mapping[str, str], rebuilt: list[str], work: Path) -> list[str]:
    """Short contigs the rebuilt ones do not cover: under half their length aligned at 95%.

    minimap2 `-x asm10` aligns each short contig to the rebuilt contigs; blocks of at least
    95% identity count, and a contig is covered when they span at least half its length.
    """
    if not short:
        return []
    work.mkdir(parents=True, exist_ok=True)
    target, query = work / "rebuilt.fa", work / "short.fa"
    target.write_text("".join(f">r{i}\n{s}\n" for i, s in enumerate(rebuilt)))
    query.write_text("".join(f">{c}\n{s}\n" for c, s in short.items()))
    result = subprocess.run(["minimap2", "-x", "asm10", "-t", "1", str(target), str(query)],
                            capture_output=True, text=True, check=True)  # fmt: skip
    shutil.rmtree(work, ignore_errors=True)
    blocks: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for line in result.stdout.splitlines():
        f = line.split("\t")
        if int(f[10]) and int(f[9]) / int(f[10]) >= 0.95:
            blocks[f[0]].append((int(f[2]), int(f[3])))
    out = []
    for c, seq in short.items():
        total, end = 0, -1
        for a, b in sorted(blocks.get(c, [])):
            if b > end:
                total += b - max(a, end)
                end = b
        if total < 0.5 * len(seq):
            out.append(c)
    return out


def _n50(lengths: list[int]) -> int:
    acc, half = 0, sum(lengths) / 2
    for n in sorted(lengths, reverse=True):
        acc += n
        if acc >= half:
            return n
    return 0


def reassemble_bins(
    contigs_path: str | Path,
    binning: Mapping[str, str],
    reads: Mapping[str, tuple[str, ...]],
    panel,
    hmm_path: str | Path,
    work_dir: str | Path,
    *,
    separator: str | None,
    params: ReassembleParams = ReassembleParams(),
    threads: int = 1,
    cache_dir: str | Path | None = None,
    mapper: Callable[[Path, tuple[str, ...], int], Iterable[str]] | None = None,
    assembler: Callable[[Path, Path, int], list[str]] | None = None,
) -> tuple[dict[str, str], dict[str, str], dict]:
    """Rebuild bins from their reads; returns (binning, new contig -> sequence, statistics).

    The unit is a bin's part in one sample (a pooled bin may span samples). `mapper(reference,
    reads, threads)` yields SAM lines and `assembler(reads, work, threads)` returns contig
    sequences; they default to strobealign and SPAdes and are replaceable for tests.
    """
    from binner.io import read_fasta
    from binner.markers import find_markers
    from binner.select import DasToolParams, dastool_score, quality

    t_start = time.perf_counter()
    mapper = mapper or strobealign
    assembler = assembler or spades
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    only = next(iter(reads)) if len(reads) == 1 else None

    def sample_of(contig: str) -> str:
        if separator is None:
            if only is None:
                raise ValueError("a reads table with several samples needs a sample separator")
            return only
        return contig.split(separator, 1)[0]

    units: dict[tuple[str, str], list[str]] = defaultdict(list)
    for contig, b in binning.items():
        units[(b, sample_of(contig))].append(contig)
    needed = {s for _, s in units}
    missing = needed - set(reads)
    if missing:
        raise ValueError(f"no reads for samples {sorted(missing)[:5]} (reads table)")

    # One pass over the assembly: binned sequences, and each sample's contigs to map to.
    seqs: dict[str, str] = {}
    refs = {s: work / f"ref{k}.fa" for k, s in enumerate(sorted(needed))}
    with ExitStack() as stack:
        handles = {s: stack.enter_context(open(path, "w")) for s, path in refs.items()}
        for name, seq in read_fasta(contigs_path):
            s = sample_of(name)
            if s in handles:
                handles[s].write(f">{name}\n{seq}\n")
            if name in binning:
                seqs[name] = seq
    size = {u: sum(len(seqs[c]) for c in cs) for u, cs in units.items()}
    eligible = sorted(u for u in units if size[u] >= params.min_bin_bp)
    dparams = DasToolParams()

    def score(groups: Mapping, sequences: Mapping[str, str]) -> dict:
        ids = sorted({c for cs in groups.values() for c in cs})
        if not ids:
            return {}
        index = {c: i for i, c in enumerate(ids)}
        table, _ = find_markers(ids, [sequences[c] for c in ids], panel, hmm_path,
                                threads=threads, cache_dir=cache_dir)  # fmt: skip
        counts = table.counts(len(ids)).toarray()
        out = {}
        for g, cs in groups.items():
            q = quality(counts[[index[c] for c in cs]].sum(axis=0), panel.n_families)
            s = dastool_score(q, dparams) if q.unique else -1.0
            out[g] = (q.completeness, q.contamination, s, _n50([len(sequences[c]) for c in cs]))
        return out

    t0 = time.perf_counter()
    before = score({u: units[u] for u in eligible}, seqs)
    targets = [u for u in eligible if before[u][0] >= params.min_completeness]
    seconds_markers = time.perf_counter() - t0

    stats: dict = {"units": len(units), "eligible": len(eligible), "targets": len(targets),
                   "samples": {}, "bins": {}}  # fmt: skip
    rebuilt: dict[tuple[str, str], list[str]] = {}
    by_sample: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for u in targets:
        by_sample[u[1]].append(u)
    seconds_map = seconds_asm = 0.0
    workers = max(1, threads)  # one thread per SPAdes job: small read sets scale poorly
    jobs = []
    for si, sample in enumerate(sorted(by_sample)):  # map and thin each sample's reads first
        sample_units = by_sample[sample]
        sample_work = work / f"s{si}"
        unit_of = {c: u for u in sample_units for c in units[u]}
        t0 = time.perf_counter()
        files, pairs, floor = split_pairs(mapper(refs[sample], reads[sample], threads), unit_of,
                                          sample_work / "pairs")  # fmt: skip
        assembled = 0
        for k, u in enumerate(sample_units):
            key = f"{u[0]}|{u[1]}"
            if pairs.get(u, 0) < MIN_PAIRS:
                stats["bins"][key] = {"pairs": pairs.get(u, 0)}
                continue
            cap = int(params.max_coverage * size[u] / READ_BASES_PER_PAIR)
            chosen = sample_work / f"{k}.reads.fq"
            n = select_pairs(files[u], floor + NM_ABOVE_FLOOR, cap, params.seed + k, chosen)
            stats["bins"][key] = {"pairs": n}
            if n >= MIN_PAIRS:
                jobs.append((u, chosen, sample_work / f"{k}.spades"))
                assembled += 1
            else:
                chosen.unlink(missing_ok=True)
        shutil.rmtree(sample_work / "pairs", ignore_errors=True)
        refs[sample].unlink(missing_ok=True)
        seconds_map += time.perf_counter() - t0
        stats["samples"][sample] = {"noise_floor_nm": floor, "units": len(sample_units),
                                    "assembled": assembled}  # fmt: skip
    # One pool over every sample's bins, largest read set first: a single tail, not one per sample.
    jobs.sort(key=lambda job: -job[1].stat().st_size)
    t0 = time.perf_counter()

    def timed(r: Path, w: Path) -> tuple[list[str], float]:
        t = time.perf_counter()
        return assembler(r, w, 1), time.perf_counter() - t

    with ThreadPoolExecutor(workers) as pool:
        futures = {pool.submit(timed, r, w): (u, r) for u, r, w in jobs}
        for future in as_completed(futures):
            u, r = futures[future]
            rebuilt[u], seconds = future.result()
            stats["bins"][f"{u[0]}|{u[1]}"]["seconds"] = round(seconds, 1)  # per-bin cost
            r.unlink(missing_ok=True)
    seconds_asm += time.perf_counter() - t0
    for si in range(len(by_sample)):
        shutil.rmtree(work / f"s{si}", ignore_errors=True)
    for path in refs.values():
        path.unlink(missing_ok=True)

    new_seqs: dict[str, str] = {}
    new_members: dict[tuple[str, str], list[str]] = {}
    carried: dict[tuple[str, str], list[str]] = {}
    for k, u in enumerate(sorted(rebuilt)):
        prefix = f"{u[1]}{separator}R{k}" if separator is not None else f"R{k}"
        ids = [f"{prefix}.{i}" for i in range(len(rebuilt[u]))]
        new_members[u] = ids
        new_seqs.update(zip(ids, rebuilt[u], strict=True))
        if rebuilt[u]:  # E077 iteration 4: the original's short contigs the rebuild misses
            short = {c: seqs[c] for c in units[u] if len(seqs[c]) < MIN_CONTIG}
            carried[u] = uncovered(short, rebuilt[u], work / f"carry{k}")
    t0 = time.perf_counter()
    candidates = {u: ids + carried.get(u, []) for u, ids in new_members.items() if ids}
    after = score(candidates, {**new_seqs, **seqs})
    seconds_markers += time.perf_counter() - t0
    result = dict(binning)
    kept: dict[str, str] = {}
    for u, ids in new_members.items():
        old, new = before[u], after.get(u)
        take = new is not None and (new[2], new[3]) > (old[2], old[3])
        stats["bins"][f"{u[0]}|{u[1]}"].update(
            before=[round(old[0], 2), round(old[1], 2), round(old[2], 4), old[3]],
            after=None if new is None else [round(new[0], 2), round(new[1], 2),
                                            round(new[2], 4), new[3]],
            replaced=take,
        )  # fmt: skip
        if take:
            for c in units[u]:
                if c not in carried.get(u, ()):
                    del result[c]
            for c in ids:
                result[c] = u[0]
                kept[c] = new_seqs[c]
            stats["bins"][f"{u[0]}|{u[1]}"]["carried"] = len(carried.get(u, ()))
    stats["replaced"] = sum(1 for v in stats["bins"].values() if v.get("replaced"))
    stats["seconds"] = {"markers": round(seconds_markers, 1), "map": round(seconds_map, 1),
                        "assemble": round(seconds_asm, 1),
                        "total": round(time.perf_counter() - t_start, 1)}  # fmt: skip
    return result, kept, stats


def strobealign(reference: Path, reads: tuple[str, ...], threads: int) -> Iterable[str]:
    """SAM lines of strobealign mapping `reads` (two files, or one interleaved) to `reference`."""
    command = ["strobealign", "-t", str(threads), "-U"]
    command += ["-p", str(reference), reads[0]] if len(reads) == 1 else [str(reference), *reads]
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                            bufsize=1 << 20)  # fmt: skip
    assert proc.stdout is not None
    yield from proc.stdout
    if proc.wait() != 0:
        raise RuntimeError(f"strobealign failed ({proc.returncode}) on {reads}")
