"""Separate mechanism, raster sensitivity and shape-detector measurements."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import audit
import shelf
from describe import compare, PROTOCOL


def metrics(z, cont):
    points, area = shelf.grid(z.shape)
    row = audit.audit(z, cont, points, area)
    row["largest_land_share_pct"] = 100 * row["largest_land_km2"] / area[z > 0].sum()
    return row


def raster(z, cont):
    _, area = shelf.grid(z.shape)
    h, w = z.shape
    def sum_blocks(x):
        return x.reshape(h//2, 2, w//2, 2).sum((1, 3))
    weight = sum_blocks(area)
    return sum_blocks(z*area)/weight, sum_blocks(cont*area) >= .5*weight


def independent_islands(z, cont, lowstand):
    # Sweep depth and measure change in connected, predominantly continental islands.
    _, area = shelf.grid(z.shape)
    now = shelf.components(z > 0)
    lower = shelf.components(z > lowstand)
    masses = shelf.areas(now, area)
    continent = shelf.areas(now, area*cont)
    masses[0] = 0
    major = (masses >= 1e6)[now]
    linked = set(np.unique(lower[major]))
    return sum(bool(set(np.unique(lower[now == k])) & linked)
               for k in np.flatnonzero((masses >= 10000) & (masses <= 500000) &
                                       (continent >= .8*masses)) if k != 0)


def run(folder):
    rows = json.loads((folder / "matrix.json").read_text())
    by = {(r["seed"], r["mode"], r["width"]): r for r in rows}
    gate = json.loads((folder / "gate.json").read_text())
    failed = Counter()
    rec = []
    for entry in gate:
        seed = entry["seed"]
        sampled = {}
        sweeps = {}
        far = []
        for mode in ("old", "drift"):
            with np.load(folder / f"{mode}-{seed}-1024.npz") as data:
                z, c = data["z"], data["cont"]
                sampled[mode] = dict(by[seed, mode, 512], **metrics(*raster(z, c)))
                sweeps[mode] = [independent_islands(z, c, d) for d in [-90, -120, -150, -200]]
        for width in (512, 1024):
            with (np.load(folder / f"old-{seed}-{width}.npz") as old,
                  np.load(folder / f"drift-{seed}-{width}.npz") as new):
                _, a = shelf.grid(old["z"].shape)
                dry = (old["z"] > 0) & (new["z"] > 0)
                far.append(float(100*a[dry & (np.abs(old["z"]-new["z"]) > 300)].sum()/a[dry].sum()))
        checks = {
            s["width"]: sorted(k for k, v in s["checks"].items() if not v)
            for s in entry["resolutions"]
        }
        for items in checks.values():
            failed.update(items)
        regrid_failed = sorted(k for k, v in compare(sampled["old"], sampled["drift"], PROTOCOL["guard"]).items() if not v)
        rec.append({
            "seed": seed, "original_failures": checks, "same_1024_field_regridded_to_512_failures": regrid_failed,
            "field_vs_grid_512": sorted(set(checks[512]) ^ set(regrid_failed)),
            "shelf_islands_depth_sweep": sweeps, "depths_m": [-90, -120, -150, -200],
            "shared_dry_land_elevation_change_over_300m_pct_by_width": far,
            "moved_graph_sites": [e["sites"] for e in by[seed, "drift", 512]["events"]],
            "largest_dry_land_delta_pct": [by[seed, "drift", w]["largest_land_share_pct"]-
                                           by[seed, "old", w]["largest_land_share_pct"] for w in (512, 1024)]
        })
    return {"failures_across_24_pairs": dict(failed), "seeds": rec}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    print(json.dumps(run(args.directory), indent=2))
