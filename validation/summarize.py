"""Summarize the fixed experiment and cross-resolution case agreement."""
import argparse
import json
from pathlib import Path
from statistics import mean

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads(path.read_text())


def match(a, b, key, tolerance):
    if not a or not b:
        return 0

    def cartesian(rows):
        lon, lat = np.radians([x[key] for x in rows]).T
        return np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))

    edges = []
    for i, x in enumerate(cartesian(a)):
        for j, y in enumerate(cartesian(b)):
            d = 6371 * np.arccos(np.clip(x @ y, -1, 1))
            if d <= tolerance:
                edges.append((d, i, j))
    first, second = set(), set()
    for _, i, j in sorted(edges):
        if i not in first and j not in second:
            first.add(i)
            second.add(j)
    return len(first)


def summarize(directory):
    protocol = read(ROOT / "validation/protocol.json")
    history, extra = protocol["historical_seeds"], protocol["additional_seeds"]
    seeds = history + extra
    matrix = read(directory / "matrix.json")
    rows = {(r["mode"], r["seed"], r["width"]): r for r in matrix}
    forms = {key: read(directory / ("%s-%d-%d.forms.json" % key)) for key in rows}
    widths = protocol["world_widths"]
    assert len(rows) == 48 and all(r["finite"] for r in rows.values())
    assert all(rows[mode, s, 512]["events"] == rows[mode, s, 1024]["events"]
               and rows[mode, s, 512]["hotspot_cones"] == rows[mode, s, 1024]["hotspot_cones"]
               for mode in ("old", "drift") for s in seeds)
    by_group = {}
    for name, group in [("historical", history), ("extra", extra)]:
        by_group[name] = {}
        for width in widths:
            comparison = [(rows["old", s, width], rows["drift", s, width]) for s in group]
            key = "largest_land_share_pct"
            by_group[name][width] = {
                "old_mean_largest_land_share_pct": mean(a[key] for a, b in comparison),
                "drift_mean_largest_land_share_pct": mean(b[key] for a, b in comparison),
                "strict_reductions": sum(b[key] < a[key] for a, b in comparison),
                "seed_count": len(group),
            }
    resolution = {}
    for mode in ["old", "drift"]:
        resolution[mode] = {}
        kinds = {
            "broad_peninsula": ("tip", 350, lambda f: [r for r in f["peninsulas"] if r["kind"] == "broad"]),
            "narrow_peninsula": ("tip", 350, lambda f: [r for r in f["peninsulas"] if r["kind"] == "narrow"]),
            "strait": ("center", 350, lambda f: f["straits"]),
            "volcanic_arc_cluster": ("center", 350, lambda f: f["arc_clusters"]),
            "uplift_belt": ("center", 350, lambda f: f["landforms"]["uplift_belt"]),
            "plateau": ("center", 350, lambda f: f["landforms"]["plateau"]),
            "basin": ("center", 350, lambda f: f["landforms"]["basin"]),
        }
        for name, (coord, tolerance, get) in kinds.items():
            pairs = [(get(forms[mode, s, 512]), get(forms[mode, s, 1024])) for s in seeds]
            resolution[mode][name] = {
                "cases_at_512": sum(len(a) for a, _ in pairs),
                "cases_at_1024": sum(len(b) for _, b in pairs),
                "matched_centers_within_350_km": sum(match(a, b, coord, tolerance) for a,b in pairs),
            }
    splits = {}
    for width in widths:
        splits[width] = sum(any(e["fragment"] == 1 and not e["shares_mainland"]
                                 for e in forms["drift", s, width]["emergent_fragments"]) for s in seeds)
    gate = read(directory / "gate.json")
    return {
        "worlds": len(rows), "solid_globe_seed_pair_statistics": by_group,
        "continental_crust_split_events": sum(any(e["kind"] == "split" for e in rows["drift", s, 512]["events"])
                                              for s in seeds),
        "continental_crust_accretion_events": sum(any(e["kind"] == "accretion" for e in rows["drift", s, 512]["events"])
                                                  for s in seeds),
        "split_emergence_separate_from_mainland": splits,
        "geometric_cases_cross_resolution": resolution,
        "modern_plates_range": [min(r["plate_count"] for r in rows.values()),
                                max(r["plate_count"] for r in rows.values())],
        "modern_plate_pairs_range": [min(r["plate_pair_count"] for r in rows.values()),
                                     max(r["plate_pair_count"] for r in rows.values())],
        "auto_uses_drift": [g["seed"] for g in gate if g["auto"] == "drift"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(summarize(args.directory), indent=2))
