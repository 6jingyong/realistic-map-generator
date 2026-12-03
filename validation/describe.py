"""Measure morphology, coastal topology and the release gate on existing NPZ files."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from features import features

PROTOCOL = json.loads((ROOT / "validation/protocol.json").read_text())


def describe(path):
    with np.load(path) as data:
        tracks = json.loads(path.with_suffix(".tracks.json").read_text())
        summary = features(data, tracks)
    path.with_suffix(".forms.json").write_text(json.dumps(summary, indent=2))
    print(path.stem, "coasts", len(summary["peninsulas"]), len(summary["straits"]), flush=True)
    return True


def compare(old, new, guard):
    checks = {
        "land_area": abs(new["land_pct"] - old["land_pct"]) <= guard["max_land_area_change_percentage_points"],
        "largest_land": new["largest_land_share_pct"] - old["largest_land_share_pct"] <= guard["max_largest_land_share_increase_percentage_points"],
        "large_components": old["large_land_components"] - new["large_land_components"] <= guard["max_loss_of_land_components_ge_1m_km2"],
        "continental_shelf_islands": old["connected_islands"] - new["connected_islands"] <= guard["max_loss_of_shelf_connected_islands"],
        "oceanic_islands": old["oceanic_islands_10k_500k"] - new["oceanic_islands_10k_500k"] <= guard["max_loss_of_oceanic_islands_10k_to_500k_km2"],
        "shelf_area": abs(new["shelf_pct"] - old["shelf_pct"]) <= guard["max_shelf_area_change_percentage_points"],
        "high_landforms": sum(old["terrain_pct"][t] - new["terrain_pct"][t] for t in ("mountain", "highland")) <= guard["max_high_landform_loss_percentage_points"],
        "same_modern_plate_topology": (old["plate_count"], old["plate_pair_count"]) == (new["plate_count"], new["plate_pair_count"]),
        "split_and_accretion": [e["kind"] for e in new["events"]] == ["split", "accretion"],
    }
    return checks


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--jobs", type=int, default=5)
    p.add_argument("--skip-features", action="store_true")
    args = p.parse_args()
    rows = json.loads((args.directory / "matrix.json").read_text())
    pairs = []
    for seed in sorted(set(r["seed"] for r in rows)):
        by_width = []
        for width in PROTOCOL["world_widths"]:
            both = {r["mode"]: r for r in rows if (r["seed"], r["width"]) == (seed, width)}
            checks = compare(both["old"], both["drift"], PROTOCOL["guard"])
            by_width.append({"width": width, "checks": checks, "pass": all(checks.values())})
        pairs.append({"seed": seed, "auto": "drift" if all(r["pass"] for r in by_width) else "old",
                      "resolutions": by_width})
    (args.directory / "gate.json").write_text(json.dumps(pairs, indent=2))
    if not args.skip_features:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            list(pool.map(describe, sorted(args.directory.glob("*.npz"))))


if __name__ == "__main__":
    main()
