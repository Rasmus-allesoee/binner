"""E077: the read splitters and read sets of reasm77.py on a synthetic SAM (no assembler).

Run: pixi run -e default python -m pytest -q experiments/E077-reassembly/test_reasm77.py
"""

import io
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import reasm77 as r  # noqa: E402

SEQ = "ACGTTGCA" * 4
QUAL = "I" * len(SEQ)


def sam(q, flag, rname, nm, seq=SEQ):
    tags = f"NM:i:{nm}\tAS:i:10" if rname != "*" else ""
    fields = [q, str(flag), rname, "1", "60" if rname != "*" else "0", "32M", "=", "1", "0", seq, QUAL]
    return "\t".join(fields) + ("\t" + tags if tags else "") + "\n"


def pair(q, rn1, nm1, rn2, nm2):
    # mate 1 forward, mate 2 reverse (flag 16 means SAM holds the reverse complement)
    f1 = 1 | 0x40 | (4 if rn1 == "*" else 0)
    f2 = 1 | 0x80 | 16 | (4 if rn2 == "*" else 0)
    return sam(q, f1, rn1, nm1) + sam(q, f2, rn2, nm2)


def site(tmp: Path) -> Path:
    sd = tmp / "site"
    (sd / "A1").mkdir(parents=True)
    (sd / "bins.tsv").write_text(
        "contig_id\tbin_id\nA1C1\tbin_1\nA1C2\tbin_1\nA1C3\tbin_2\nB1C9\tbin_9\nB1C8\tbin_9\n"
    )
    (sd / "targets.tsv").write_text(
        "bin\tsample\tclass\tcompleteness\tcontamination\nbin_1|A1\tA1\tnear\t85\t1\n"
    )
    (sd / "refs.tsv").write_text("bin\tref\tani\taf_query\taf_ref\nbin_1|A1\tbin_9|B1\t98\t80\t70\n")
    return sd


def test_sam_pairs_restores_read_orientation():
    text = pair("p", "A1C1", 0, "A1C1", 0)
    (r1, r2), = list(r.sam_pairs(io.StringIO("@HD\tVN:1.6\n" + text)))
    assert r1[1] & 0x40 and r2[1] & 0x80
    fq = r.fq_pair(r1, r2, 0).splitlines()
    assert fq[0] == "@p/1 nm=0" and fq[1] == SEQ
    assert fq[5] == SEQ.translate(r.REVCOMP)[::-1]


def test_read_sets_follow_the_rules(tmp_path):
    sd = site(tmp_path)
    bait_sam = (
        pair("b_unplaced", "B1C9", 1, "*", 0)  # unmapped in A1: kept
        + pair("b_otherbin", "B1C9", 3, "*", 0)  # on bin_2 in A1 with NM 1 <= 3: dropped
        + pair("b_far", "B1C8", 9, "B1C8", 8)  # NM 8 > m + 5: dropped
        + pair("own_tie", "B1C9", 0, "*", 0)  # also an own pair: counted once
    )
    r.cmd_bait("A1", str(sd / "A1"), stream=io.StringIO(bait_sam))
    own_sam = (
        pair("s0", "A1C1", 0, "A1C2", 1)  # strict
        + pair("s4", "A1C1", 4, "*", 0)  # permissive only
        + pair("s9", "A1C2", 9, "A1C2", 9)  # beyond permissive
        + pair("b_otherbin", "A1C3", 1, "*", 0)
        + pair("own_tie", "A1C1", 0, "*", 0)
        + pair("x", "A1C3", 0, "A1C3", 0)  # other bin, not a bait name
    )
    r.cmd_split("A1", str(sd / "A1"), stream=io.StringIO(own_sam))
    nm = json.load(open(sd / "A1" / "nm.json"))
    assert nm["median_nm"] == 1 and nm["own_pairs"] == 4  # NMs 0,0,0,0,1,1,4,9,9
    place = {}
    for line in open(sd / "A1" / "place.tsv"):
        q, l1, n1, l2, n2 = line.rstrip("\n").split("\t")
        place[q] = [(l1, int(n1)), (l2, int(n2))]
    assert place["b_otherbin"][0] == ("bin_2|A1", 1)
    sets = r.build_sets(sd / "A1", "bin_1|A1", "near", True, 0, place)
    names = {k: sorted(t.split("\n")[0].split()[0][1:-2] for t in v) for k, v in sets.items()}
    assert names["RS"] == ["own_tie", "s0"]
    assert names["RP"] == ["own_tie", "s0", "s4"]
    assert names["RB"] == ["own_tie", "s0", "s4", "b_unplaced"] or sorted(names["RB"]) == sorted(
        ["own_tie", "s0", "s4", "b_unplaced"]
    )


def test_coverage_filter_keeps_anchored_and_typical_contigs():
    contigs = [(30.0, "A"), (32.0, "B"), (28.0, "C"), (31.0, "D"), (300.0, "E"), (5.0, "F")]
    keep = r.cov_filter(contigs, [True, True, True, False, False, True])
    assert [s for _, s in keep] == ["A", "B", "C", "D", "F"]
