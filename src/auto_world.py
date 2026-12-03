"""Generate two modes at two widths and choose a checked world for the viewer."""
import argparse
import json
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from world import generate

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "validation"))
from score_v22 import P, quality


def select(seed, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    resolutions = []
    for width in P["widths"]:
        old = out / f"old-{seed}-{width}.npz"
        candidate = out / f"rifted-{seed}-{width}.npz"
        baseline_metrics = generate(seed, width, "old", out)
        metrics = generate(seed, width, "rifted", out)
        result = quality(baseline_metrics, metrics, candidate, old)
        result["width"] = width
        resolutions.append(result)

    promotion = P["promotion"]
    dominant = all(r["largest_land_old_pct"] >= promotion["dominant_continent_threshold_pct"] for r in resolutions)
    reduces = not dominant or all(r["largest_land_delta_pct_points"] <=
                                  -promotion["min_largest_land_reduction_pct_points"] for r in resolutions)
    retain = reduces and all(r["macro_check"] and all(r["checks"].values()) for r in resolutions)
    selection = {"seed": seed, "auto": "rifted" if retain else "old", "resolutions": resolutions,
                 "dominant_reduction_pass": reduces}
    gate = out / f"gate-{seed}.json"
    with NamedTemporaryFile(mode="w", dir=out, delete=False) as file:
        json.dump(selection, file, indent=2)
        temp = Path(file.name)
    temp.replace(gate)
    return selection


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(select(args.seed, args.out), indent=2))
