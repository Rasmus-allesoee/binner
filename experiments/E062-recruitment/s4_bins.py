"""E062: the `sam` runs' bins under E061's S4 selection (DAS Tool with exact marker ties
broken by misfit in v0's kNN graph), written for `final.py` (truth-free).

Runs E061's own replay in E061's folder (its `common` module), so that the S4 binning is
exactly E061's. Writes scratch/E062/<site>/bins-S4-<run id>.tsv and prints the replayed NC.

With `--check-src`, also selects with `src`'s DAS Tool and its `misfit` tie-break
(`binner.select.Misfit` on the same graph) and checks that the two binnings are the same
partition.

Usage: pixi run python experiments/E062-recruitment/s4_bins.py SITE [--check-src]
"""

from __future__ import annotations

import sys
from pathlib import Path

E061 = Path(__file__).resolve().parents[1] / "E061-selection-surgery"
sys.path.insert(0, str(E061))

import common as C  # noqa: E402  (E061's)
import variants as V  # noqa: E402

from binner.io import write_bins  # noqa: E402
from binner.select import Misfit, dastool  # noqa: E402


def main(site_name: str) -> None:
    site = C.load(site_name, "sam")
    binning, _ = C.replay(site, site.pool, V.selectors(site)["S4-misfit-ties"])
    numbers, _ = C.score(site, binning)
    out = C.ROOT / "scratch" / "E062" / site_name / f"bins-S4-{site.run.record['run_id']}.tsv"
    write_bins(out, binning)
    print(site_name, "S4", {k: numbers[k] for k in ("nc", "nc_2kb", "mq", "purity")}, out)
    if "--check-src" in sys.argv:
        import numpy as np

        z = np.load(C.SCRATCH / site_name / f"knn-{site.run.record['run_id']}.npz")
        misfit = Misfit(z["u"], z["v"], z["d"], z["scale"], site.lengths)
        params = site.run.params(tie_break="misfit")
        src, _ = C.replay(site, site.pool, lambda *a, **k: dastool(*a, **k, tie=misfit), params)
        same = C._partition(src) == C._partition(binning)
        print(site_name, "src misfit tie-break equals E061's S4:", same)


if __name__ == "__main__":
    main(sys.argv[1])
