"""E077: reassemble a run's near-miss bins from their own sample's reads, and with bait.

Experiment code: nothing here feeds `src/binner`. Truth (Oral real) only scores.

A bin is one per-sample bin of a run (`bin_00012|D10`, as binbench splits bins by sample). Its
versions:
- O: the original contigs;
- RS / RP: MetaWRAP's read sets. The pairs with a mate whose primary alignment lies on the bin's
  contigs, with NM <= m + 2 (strict) or m + 5 (permissive), assembled by MEGAHIT (default
  settings). m is the sample's median NM over primary alignments with MAPQ >= 20, so on clean
  reads (m = 0) the cut-offs are MetaWRAP's 2 and 5. RS is counted, not assembled (time: on clean
  reads the two sets nearly coincide);
- RPs: RP's pairs assembled by SPAdes without read correction (`--only-assembler`; near-miss
  bins only). MetaWRAP's SPAdes `--careful` took more than 12 minutes per bin with two threads
  (job 20261225t211646z-e077-probe2), about five hours for one sample;
- RB: RP's pairs plus bait pairs, assembled by MEGAHIT. Bait pairs are those with a mate on the
  bin's reference, NM <= m + 5: the same-species bin of another sample (skani ANI >= 95, the bin's
  aligned fraction >= 50%; the highest ANI among our-marker NC bins). A bait pair is dropped when
  the sample's own mapping puts one of its mates on another bin's contig with NM no higher than its
  NM on the reference: the sample already places those reads elsewhere;
- RBc: RB's contigs, keeping those anchored to the original bin (aligned >= 50% at >= 95%
  identity, minimap2 asm5) and the others whose coverage (MEGAHIT's multi) lies within
  max(3 x 1.4826 x MAD, ln 2) of the anchored contigs' median log coverage.
Every version keeps contigs of at least 1 kb.

Layout: a site folder SITEDIR holds bins.tsv, targets.tsv, refs.tsv, quality.tsv, fa/ and
refs-<sample>.fna; each sample's work is in SITEDIR/<sample>/.

Subcommands (paths are arguments; the VM script vm-e077.sh supplies them):
  targets SITE METRICS OUT            the probe bins (near-miss and NC controls) of a run
  refs BINS CONTIGS TARGETS HMM OUTDIR SKANI THREADS  (OUTDIR is the site folder SITEDIR)
                                      our marker quality of every per-sample bin, FASTA of the
                                      targets and of candidate references, skani, refs.tsv, and
                                      per sample the reference contigs to map to
  bait SAMPLE OUTDIR                  SAM of the sample's reads against its references on stdin
                                      -> OUTDIR/bait/<bin>.fq, OUTDIR/bait-names.txt
  split SAMPLE OUTDIR                 SAM of the sample's reads against its own contigs on stdin
                                      -> OUTDIR/own/<bin>.fq, nm.json, place.tsv (bait pairs)
  asm SAMPLE OUTDIR ENVBIN THREADS WORKERS
                                      read sets, assemblies and filters -> OUTDIR/versions/*.fna
  score SITE OUTDIRS HMM CHECKM2 OUT [GSA_FASTA SITE_TRUTH]
                                      our markers, CheckM2's report and (Oral) truth per version
"""

from __future__ import annotations

import gzip
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

SEP = "C"
NM_CAP = 15
MIN_CONTIG = 1000
MIN_PAIRS = 2000
STRICT, PERMISSIVE = 2, 5
REVCOMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def sample_of(contig: str) -> str:
    return contig.split(SEP, 1)[0]


def safe(label: str) -> str:
    return label.replace("|", "_")


def _open(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def fasta(path):
    name, chunks = None, []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(path, items) -> None:
    with open(path, "w") as out:
        for name, seq in items:
            out.write(f">{name}\n{seq}\n")


def read_bins(path) -> dict[str, str]:
    """contig -> per-sample bin label (`bin_00001|D7`)."""
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            c, b = line.rstrip("\n").split("\t")
            out[c] = f"{b}|{sample_of(c)}"
    return out


def read_targets(path) -> list[dict]:
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh]


# --- targets ------------------------------------------------------------------------------


def cmd_targets(site: str, metrics: str, out: str, seed: int = 77) -> None:
    m = json.load(open(metrics))
    rng = random.Random(seed)
    rows = []
    if site == "cohort":
        samples, per = ["D10", "D20", "D24"], m["rows"]
        for s in samples:
            b = sorted((r for r in per if r["sample"] == s), key=lambda r: r["bin"])
            near = [r for r in b if r["completeness"] > 70 and r["contamination"] < 10 and not r["nc"]]
            nc = [r for r in b if r["nc"]]
            rows += [(r["bin"], s, "near", r["completeness"], r["contamination"]) for r in near]
            rows += [(r["bin"], s, "control", r["completeness"], r["contamination"])
                     for r in rng.sample(nc, min(8, len(nc)))]  # fmt: skip
    else:
        samples, per = ["S6", "S16"], m["per_bin"]
        for s in samples:
            b = sorted((r for r in per if r["sample"] == s), key=lambda r: r["bin"])
            is_nc = [r["completeness"] > 0.9 and r["purity"] > 0.95 for r in b]
            near = [r for r, n in zip(b, is_nc) if r["completeness"] > 0.7 and r["purity"] > 0.9 and not n]
            nc = [r for r, n in zip(b, is_nc) if n]
            pick = rng.sample(nc, min(6, len(nc)))
            for cls, group in (("near", near), ("control", pick)):
                rows += [(r["bin"], s, cls, round(100 * r["completeness"], 2), round(100 * (1 - r["purity"]), 2))
                         for r in group]  # fmt: skip
    with open(out, "w") as fh:
        fh.write("bin\tsample\tclass\tcompleteness\tcontamination\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(json.dumps({"site": site, "targets": len(rows), "by_class": Counter(r[2] for r in rows)}))


# --- refs ---------------------------------------------------------------------------------


def marker_quality(groups: dict[str, list[str]], seqs: dict[str, str], hmm: str, threads: int):
    """Our 107-marker quality per group of contigs: {group: (completeness, contamination, score)}."""
    from binner.markers import SEMIBIN2_107, find_markers
    from binner.select import DasToolParams, dastool_score, quality

    ids = sorted({c for cs in groups.values() for c in cs})
    index = {c: i for i, c in enumerate(ids)}
    table, _ = find_markers(ids, [seqs[c] for c in ids], SEMIBIN2_107, hmm, threads=threads)
    counts = table.counts(len(ids)).toarray()
    params = DasToolParams()
    out = {}
    for g, cs in groups.items():
        fc = counts[[index[c] for c in cs]].sum(axis=0)
        q = quality(fc, SEMIBIN2_107.n_families)
        score = dastool_score(q, params) if q.unique else -1.0
        out[g] = (q.completeness, q.contamination, score)
    return out


def cmd_refs(bins_tsv, contigs, targets_tsv, hmm, outdir, skani, threads) -> None:
    threads = int(threads)
    out = Path(outdir)
    (out / "fa" / "targets").mkdir(parents=True, exist_ok=True)
    (out / "fa" / "cands").mkdir(parents=True, exist_ok=True)
    label_of = read_bins(bins_tsv)
    targets = read_targets(targets_tsv)
    seqs = {c: s for c, s in fasta(contigs) if c in label_of}
    members: dict[str, list[str]] = defaultdict(list)
    for c, label in label_of.items():
        members[label].append(c)
    size = {g: sum(len(seqs[c]) for c in cs) for g, cs in members.items()}
    groups = {g: sorted(cs) for g, cs in members.items() if size[g] >= 200_000}
    t0 = time.time()
    q = marker_quality(groups, seqs, hmm, threads)
    with open(out / "quality.tsv", "w") as fh:
        fh.write("bin\tsample\tbp\tcompleteness\tcontamination\tscore\n")
        for g in sorted(q):
            fh.write(f"{g}\t{g.split('|')[1]}\t{size[g]}\t{q[g][0]:.2f}\t{q[g][1]:.2f}\t{q[g][2]:.4f}\n")
    cands = [g for g in groups if q[g][0] >= 90 and q[g][1] <= 5]
    for g in [t["bin"] for t in targets]:
        write_fasta(out / "fa" / "targets" / f"{safe(g)}.fna", ((c, seqs[c]) for c in groups[g]))
    for g in cands:
        write_fasta(out / "fa" / "cands" / f"{safe(g)}.fna", ((c, seqs[c]) for c in groups[g]))
    ql, rl = out / "qlist.txt", out / "rlist.txt"
    ql.write_text("".join(f"{out}/fa/targets/{safe(t['bin'])}.fna\n" for t in targets))
    rl.write_text("".join(f"{out}/fa/cands/{safe(g)}.fna\n" for g in cands))
    t1 = time.time()
    subprocess.run([skani, "dist", "--ql", str(ql), "--rl", str(rl), "-t", str(threads),
                    "-o", str(out / "skani.tsv")], check=True)  # fmt: skip
    by_file = {f"{out}/fa/cands/{safe(g)}.fna": g for g in cands}
    by_file.update({f"{out}/fa/targets/{safe(t['bin'])}.fna": t["bin"] for t in targets})
    best: dict[str, tuple] = {}
    with open(out / "skani.tsv") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        col = {h: i for i, h in enumerate(head)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            r, t = by_file[f[col["Ref_file"]]], by_file[f[col["Query_file"]]]
            ani, afr, afq = float(f[col["ANI"]]), float(f[col["Align_fraction_ref"]]), float(f[col["Align_fraction_query"]])
            if r.split("|")[1] == t.split("|")[1] or ani < 95 or afq < 50:
                continue
            key = (ani, afq)
            if t not in best or key > best[t][:2]:
                best[t] = (ani, afq, afr, r)
    refs_of_sample: dict[str, set[str]] = defaultdict(set)
    with open(out / "refs.tsv", "w") as fh:
        fh.write("bin\tref\tani\taf_query\taf_ref\n")
        for t in targets:
            g = t["bin"]
            if g in best:
                ani, afq, afr, r = best[g]
                fh.write(f"{g}\t{r}\t{ani}\t{afq}\t{afr}\n")
                refs_of_sample[t["sample"]].add(r)
    for s, refs in refs_of_sample.items():
        write_fasta(out / f"refs-{s}.fna", ((c, seqs[c]) for r in sorted(refs) for c in groups[r]))
    print(json.dumps({"bins": len(groups), "our_nc": len(cands), "targets": len(targets),
                      "with_ref": len(best), "markers_s": round(t1 - t0), "skani_s": round(time.time() - t1)}))  # fmt: skip


# --- SAM streams --------------------------------------------------------------------------


def sam_pairs(stream):
    """(r1, r2) primary records of each pair: (qname, flag, rname, mapq, nm, seq, qual)."""
    pending: dict[str, tuple] = {}
    for line in stream:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t", 11)
        flag = int(f[1])
        if flag & 0x900 or not flag & 1:
            continue
        rname = f[2] if not flag & 4 else "*"
        nm = NM_CAP + 1
        if rname != "*" and len(f) > 11:
            i = f[11].find("NM:i:")
            if i >= 0:
                j = f[11].find("\t", i)
                nm = int(f[11][i + 5 : j if j >= 0 else len(f[11])].strip())
        rec = (f[0], flag, rname, int(f[4]), nm, f[9], f[10])
        mate = pending.pop(f[0], None)
        if mate is None:
            pending[f[0]] = rec
        elif flag & 0x40:
            yield rec, mate
        else:
            yield mate, rec


def _as_read(rec) -> tuple[str, str]:
    """The read as sequenced: SAM stores reverse-strand alignments reverse-complemented."""
    if rec[1] & 16:
        return rec[5].translate(REVCOMP)[::-1], rec[6][::-1]
    return rec[5], rec[6]


def fq_pair(r1, r2, nm: int) -> str:
    (s1, q1), (s2, q2) = _as_read(r1), _as_read(r2)
    return f"@{r1[0]}/1 nm={nm}\n{s1}\n+\n{q1}\n@{r1[0]}/2\n{s2}\n+\n{q2}\n"


class Writers:
    def __init__(self, folder: Path):
        folder.mkdir(parents=True, exist_ok=True)
        self.folder, self.fh = folder, {}

    def write(self, label: str, text: str) -> None:
        fh = self.fh.get(label)
        if fh is None:
            fh = self.fh[label] = open(self.folder / f"{safe(label)}.fq", "w", buffering=1 << 20)
        fh.write(text)

    def close(self) -> None:
        for fh in self.fh.values():
            fh.close()


def cmd_bait(sample, outdir, stream=None) -> None:
    out = Path(outdir)
    refs_dir = out.parent
    ref_of: dict[str, str] = {}
    label_of = read_bins(refs_dir / "bins.tsv")
    targets_of: dict[str, list[str]] = defaultdict(list)
    with open(refs_dir / "refs.tsv") as fh:
        next(fh)
        for line in fh:
            t, r = line.split("\t")[:2]
            if t.split("|")[1] == sample:
                targets_of[r].append(t)
    for c, label in label_of.items():
        if label in targets_of:
            ref_of[c] = label
    w = Writers(out / "bait")
    n = kept = 0
    with open(out / "bait-names.txt", "w") as names:
        for r1, r2 in sam_pairs(stream or sys.stdin):
            n += 1
            best: dict[str, int] = {}
            for rec in (r1, r2):
                ref = ref_of.get(rec[2])
                if ref is not None and rec[4] <= NM_CAP:
                    for t in targets_of[ref]:
                        best[t] = min(best.get(t, NM_CAP + 1), rec[4])
            if best:
                kept += 1
                names.write(r1[0] + "\n")
                for t, nm in best.items():
                    w.write(t, fq_pair(r1, r2, nm))
    w.close()
    print(json.dumps({"sample": sample, "pairs": n, "bait_pairs": kept}))


def cmd_split(sample, outdir, stream=None) -> None:
    out = Path(outdir)
    label_of = {c: g for c, g in read_bins(out.parent / "bins.tsv").items() if sample_of(c) == sample}
    targets = {t["bin"] for t in read_targets(out.parent / "targets.tsv") if t["sample"] == sample}
    target_of = {c: g for c, g in label_of.items() if g in targets}
    names_path = out / "bait-names.txt"
    names = set(open(names_path).read().split()) if names_path.exists() else set()
    hist: Counter = Counter()
    w = Writers(out / "own")
    n = own = placed = 0
    with open(out / "place.tsv", "w") as place:
        for r1, r2 in sam_pairs(stream or sys.stdin):
            n += 1
            best: dict[str, int] = {}
            for rec in (r1, r2):
                if rec[2] != "*" and rec[3] >= 20:
                    hist[min(rec[4], 50)] += 1
                t = target_of.get(rec[2])
                if t is not None and rec[4] <= NM_CAP:
                    best[t] = min(best.get(t, NM_CAP + 1), rec[4])
            if best:
                own += 1
                for t, nm in best.items():
                    w.write(t, fq_pair(r1, r2, nm))
            if r1[0] in names:
                placed += 1
                place.write(f"{r1[0]}\t{label_of.get(r1[2], '*')}\t{r1[4]}\t{label_of.get(r2[2], '*')}\t{r2[4]}\n")
    w.close()
    total = sum(hist.values())
    acc, median = 0, 0
    for k in sorted(hist):
        acc += hist[k]
        if acc >= total / 2:
            median = k
            break
    record = {"sample": sample, "pairs": n, "own_pairs": own, "bait_placed": placed,
              "median_nm": median, "hist": {str(k): v for k, v in sorted(hist.items())}}  # fmt: skip
    json.dump(record, open(out / "nm.json", "w"))
    print(json.dumps({k: v for k, v in record.items() if k != "hist"}))


# --- read sets and assemblies -------------------------------------------------------------


def fq_records(path):
    """(name, nm, text) of each pair in one of our interleaved files."""
    with open(path) as fh:
        while True:
            lines = [fh.readline() for _ in range(8)]
            if not lines[0]:
                return
            head = lines[0].split()
            yield head[0][1:-2], int(head[1][3:]), "".join(lines)


def build_sets(sample_dir: Path, target: str, cls: str, has_ref: bool, m: int, place: dict) -> dict[str, list]:
    """Read sets (lists of pair texts) per version for one target."""
    rs, rp, own_names = [], [], set()
    own = sample_dir / "own" / f"{safe(target)}.fq"
    if own.exists():
        for name, nm, text in fq_records(own):
            if nm <= m + PERMISSIVE:
                rp.append(text)
                own_names.add(name)
                if nm <= m + STRICT:
                    rs.append(text)
    sets = {"RP": rp}
    if cls == "near":
        sets["RS"] = rs
    bait = sample_dir / "bait" / f"{safe(target)}.fq"
    if has_ref and bait.exists():
        extra = []
        for name, nm, text in fq_records(bait):
            if nm > m + PERMISSIVE or name in own_names:
                continue
            p = place.get(name)
            if p and any(lab not in ("*", target) and anm <= nm for lab, anm in p):
                continue
            extra.append(text)
        sets["RB"] = rp + extra
    return sets


def spades_cov(header: str) -> float:
    m = re.search(r"_cov_([0-9.]+)", header)
    if m:
        return float(m.group(1))
    m = re.search(r"multi=([0-9.]+)", header)
    return float(m.group(1)) if m else 0.0


def assemble(job: dict) -> dict:
    """One assembly: SPAdes (or MEGAHIT for RPM) on a read set; contigs >= 1 kb with coverage."""
    envbin, reads, work, threads = job["envbin"], job["reads"], Path(job["work"]), job["threads"]
    shutil.rmtree(work, ignore_errors=True)
    t0 = time.time()
    if job["tool"] == "megahit":
        cmd = [f"{envbin}/megahit", "--12", reads, "-t", str(threads), "-o", str(work),
               "--min-contig-len", str(MIN_CONTIG)]  # fmt: skip
        result_file = work / "final.contigs.fa"
    else:
        cmd = [f"{envbin}/spades.py", "--only-assembler", "-t", str(threads), "-m", "28", "--12", reads,
               "-o", str(work)]  # fmt: skip
        result_file = work / "contigs.fasta"
    log = Path(str(work) + ".log")
    with open(log, "w") as fh:
        code = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT).returncode
    contigs = []
    if code == 0 and result_file.exists():
        with open(result_file) as fh:
            name, chunks = None, []
            for line in list(fh) + [">"]:
                if line.startswith(">"):
                    if name is not None:
                        s = "".join(chunks)
                        if len(s) >= MIN_CONTIG:
                            contigs.append((spades_cov(name), s))
                    name, chunks = line[1:].strip(), []
                else:
                    chunks.append(line.strip())
    shutil.rmtree(work, ignore_errors=True)
    return {**job, "code": code, "seconds": round(time.time() - t0, 1), "contigs": contigs}


def anchored(envbin: str, original: Path, contigs: list[tuple[float, str]], tmp: Path, threads: int) -> list[bool]:
    q = tmp.with_suffix(".q.fna")
    write_fasta(q, ((str(i), s) for i, (_, s) in enumerate(contigs)))
    res = subprocess.run([f"{envbin}/minimap2", "-x", "asm5", "-t", str(threads), str(original), str(q)],
                         capture_output=True, text=True, check=True)  # fmt: skip
    best = [0.0] * len(contigs)
    for line in res.stdout.splitlines():
        f = line.split("\t")
        i, qlen, qs, qe, match, alen = int(f[0]), int(f[1]), int(f[2]), int(f[3]), int(f[9]), int(f[10])
        if alen and match / alen >= 0.95:
            best[i] = max(best[i], (qe - qs) / qlen)
    q.unlink()
    return [b >= 0.5 for b in best]


def cov_filter(contigs, is_anchored) -> list[tuple[float, str]]:
    logs = np.log([max(c, 1e-3) for c, _ in contigs])
    a = logs[np.array(is_anchored, dtype=bool)] if any(is_anchored) else np.array([])
    if len(a) == 0:
        return list(contigs)
    med = float(np.median(a))
    band = max(3 * 1.4826 * float(np.median(np.abs(a - med))), math.log(2))
    return [c for c, k, x in zip(contigs, is_anchored, logs) if k or abs(x - med) <= band]


def cmd_asm(sample, outdir, envbin, threads, workers) -> None:
    threads, workers = int(threads), int(workers)
    d = Path(outdir)
    refs_dir = d.parent
    targets = [t for t in read_targets(refs_dir / "targets.tsv") if t["sample"] == sample]
    has_ref = {line.split("\t")[0] for line in open(refs_dir / "refs.tsv").read().splitlines()[1:]}
    m = json.load(open(d / "nm.json"))["median_nm"]
    place: dict[str, list] = {}
    if (d / "place.tsv").exists():
        for line in open(d / "place.tsv"):
            q, l1, n1, l2, n2 = line.rstrip("\n").split("\t")
            place[q] = [(l1, int(n1)), (l2, int(n2))]
    (d / "reads").mkdir(exist_ok=True)
    (d / "versions").mkdir(exist_ok=True)
    jobs, stats = [], {}
    for t in targets:
        sets = build_sets(d, t["bin"], t["class"], t["bin"] in has_ref, m, place)
        for ver, texts in sets.items():
            stats[f"{safe(t['bin'])}__{ver}"] = {"pairs": len(texts)}
            if ver == "RS" or len(texts) < MIN_PAIRS:  # RS: its pair count only (time)
                continue
            path = d / "reads" / f"{safe(t['bin'])}__{ver}.fq"
            with open(path, "w") as fh:
                fh.writelines(texts)
            jobs.append({"bin": t["bin"], "ver": ver, "tool": "megahit", "reads": str(path)})
            if ver == "RP" and t["class"] == "near":
                jobs.append({"bin": t["bin"], "ver": "RPs", "tool": "spades", "reads": str(path)})
                stats[f"{safe(t['bin'])}__RPs"] = {"pairs": len(texts)}
        write_fasta(d / "versions" / f"{safe(t['bin'])}__O.fna", fasta(refs_dir / "fa" / "targets" / f"{safe(t['bin'])}.fna"))
    del place
    for j in jobs:
        j.update(envbin=envbin, threads=threads, work=str(d / "asm" / f"{safe(j['bin'])}__{j['ver']}"))
    (d / "asm").mkdir(exist_ok=True)
    jobs.sort(key=lambda j: -os.path.getsize(j["reads"]))  # longest first
    print(json.dumps({"sample": sample, "median_nm": m, "targets": len(targets), "assemblies": len(jobs)}), flush=True)
    with ThreadPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(assemble, j) for j in jobs]):
            r = future.result()
            key = f"{safe(r['bin'])}__{r['ver']}"
            stats[key].update(code=r["code"], seconds=r["seconds"], contigs=len(r["contigs"]),
                              bp=sum(len(s) for _, s in r["contigs"]))  # fmt: skip
            versions = {r["ver"]: r["contigs"]}
            if r["ver"] == "RB" and r["contigs"]:
                original = refs_dir / "fa" / "targets" / f"{safe(r['bin'])}.fna"
                keep = cov_filter(r["contigs"], anchored(envbin, original, r["contigs"], d / "asm" / key, threads))
                versions["RBc"] = keep
                stats[f"{safe(r['bin'])}__RBc"] = {"contigs": len(keep), "bp": sum(len(s) for _, s in keep)}
            for ver, contigs in versions.items():
                if contigs:
                    v = f"{safe(r['bin'])}__{ver}"
                    write_fasta(d / "versions" / f"{v}.fna",
                                ((f"{v}__{i}_cov{c:.1f}", s) for i, (c, s) in enumerate(contigs)))  # fmt: skip
            print(key, json.dumps(stats[key]), flush=True)
    json.dump(stats, open(d / "asm-stats.json", "w"), indent=1)
    shutil.rmtree(d / "reads", ignore_errors=True)


# --- scoring ------------------------------------------------------------------------------


def truth_scores(versions: dict[str, list[tuple[str, str]]], gsa_fasta: str, site_truth: str,
                 sample: str, envbin: str, threads: int, tmp: Path) -> dict[str, dict]:  # fmt: skip
    """Per version: majority genome, bp purity and covered fraction of its gold-standard contigs."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "E066-real-assemblies"))
    from label import COVER, decide, gsa_genomes, union

    genome_of = gsa_genomes(site_truth, sample)
    gsa_len: dict[str, int] = {}
    size: Counter = Counter()
    with open(site_truth) as fh:
        next(fh)
        for line in fh:
            c, g, n = line.rstrip("\n").split("\t")
            if c in genome_of:
                gsa_len[c] = int(n)
                size[g] += int(n)
    q = tmp / f"truth-{sample}.fna"
    length = {}
    with open(q, "w") as out:
        for v, contigs in versions.items():
            for i, (_, s) in enumerate(contigs):
                out.write(f">{v}@@{i}\n{s}\n")
                length[f"{v}@@{i}"] = len(s)
    paf = tmp / f"truth-{sample}.paf"
    with open(paf, "w") as fh:
        subprocess.run([f"{envbin}/minimap2", "-t", str(threads), "-c", "-x", "asm20", "-s", "100",
                        "--secondary=yes", "-N", "10", gsa_fasta, str(q)], stdout=fh, check=True)  # fmt: skip
    by_q: dict[str, list] = defaultdict(list)
    with open(paf) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            nm = next(int(t[5:]) for t in f[12:] if t.startswith("NM:i:"))
            primary = "tp:A:P" in f[12:]
            by_q[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[2]), int(f[3]), int(f[9]), nm, primary))
    lab_bp: dict[str, Counter] = defaultdict(Counter)
    cover: dict[str, dict] = defaultdict(lambda: defaultdict(list))
    total_bp: Counter = Counter()
    for name, n in length.items():
        v = name.split("@@")[0]
        total_bp[v] += n
        als = by_q.get(name, [])
        group = defaultdict(list)
        for t, ts, te, qs, qe, match, nm, _ in als:
            group[genome_of[t]].append((qs, qe, match, nm))
        status, g = decide(n, group)[:2]
        if status != "labelled":
            continue
        lab_bp[v][g] += n
        for t, ts, te, *_rest, primary in als:
            if primary and genome_of[t] == g:
                cover[v][t].append((ts, te))
    out = {}
    for v in versions:
        if not lab_bp[v]:
            out[v] = {"genome": "", "purity": 0.0, "completeness": 0.0}
            continue
        g, bp = lab_bp[v].most_common(1)[0]
        covered = sum(union(iv) for t, iv in cover[v].items() if genome_of[t] == g)
        out[v] = {"genome": g, "purity": round(bp / total_bp[v], 5), "completeness": round(covered / size[g], 5),
                  "genome_gsa_bp": size[g]}  # fmt: skip
    q.unlink()
    assert COVER == 0.9
    return out


def cmd_score(site, outdirs, hmm, checkm2_report, out, gsa_fasta=None, site_truth=None,
              envbin=None, threads="16") -> None:  # fmt: skip
    threads = int(threads)
    cm2 = {}
    with open(checkm2_report) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(head, line.rstrip("\n").split("\t")))
            cm2[r["Name"]] = (float(r["Completeness"]), float(r["Contamination"]))
    result = {}
    for sample_dir in outdirs.split(","):
        d = Path(sample_dir)
        sample = d.name
        versions = {p.stem: list(fasta(p)) for p in sorted((d / "versions").glob("*.fna"))}
        seqs = {c: s for v in versions.values() for c, s in v}
        q = marker_quality({v: [c for c, _ in cs] for v, cs in versions.items()}, seqs, hmm, threads)
        truth = {}
        if gsa_fasta:
            truth = truth_scores(versions, gsa_fasta.replace("SAMPLE", sample), site_truth, sample,
                                 envbin, threads, d)  # fmt: skip
        stats = json.load(open(d / "asm-stats.json"))
        for v, cs in versions.items():
            lengths = sorted((len(s) for _, s in cs), reverse=True)
            acc, n50 = 0, 0
            for n in lengths:
                acc += n
                if acc >= sum(lengths) / 2:
                    n50 = n
                    break
            b, ver = v.rsplit("__", 1)
            result[v] = {"bin": b, "sample": sample, "version": ver, "contigs": len(cs), "bp": sum(lengths),
                         "n50": n50, "checkm2": cm2.get(v), "ours": [round(x, 4) for x in q[v]],
                         "truth": truth.get(v), "asm": stats.get(v)}  # fmt: skip
    json.dump(result, open(out, "w"), indent=1)
    print(json.dumps({"site": site, "versions": len(result), "checkm2_missing": sum(r["checkm2"] is None for r in result.values())}))


def main(argv: list[str]) -> None:
    cmd, args = argv[0], argv[1:]
    {"targets": cmd_targets, "refs": cmd_refs, "bait": cmd_bait, "split": cmd_split,
     "asm": cmd_asm, "score": cmd_score}[cmd](*args)  # fmt: skip


if __name__ == "__main__":
    main(sys.argv[1:])
