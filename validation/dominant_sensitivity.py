"""Quantify height-threshold and grid sensitivity within the dominant-world stratum."""
import argparse
import json
from pathlib import Path

import numpy as np

from diagnose_v21 import metrics, raster


def run(folder, report):
    rows = []
    for group in json.loads(report.read_text())["rifted"].values():
        for record in group["seeds"]:
            if not record["dominant"]:
                continue
            seed = record["seed"]
            entries = {}
            for mode in ["old", "rifted"]:
                with np.load(folder / f"{mode}-{seed}-1024.npz") as src:
                    z, c = src["z"], src["cont"]
                    entries[mode] = {
                        "native_1024_sea_level_m": [-30, 0, 30],
                        "native_1024_largest_land_share_pct": [
                            metrics(z - level, c)["largest_land_share_pct"] for level in [-30, 0, 30]
                        ],
                        "area_weighted_resample_512_largest_land_share_pct": metrics(*raster(z, c))["largest_land_share_pct"],
                    }
            rows.append({"seed": seed, **entries})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("certification", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.directory, args.certification), indent=2))
