"""Apply unchanged V0.21 per-world gates and the frozen macro promotion rule."""
import argparse
from collections import Counter
import json
from pathlib import Path
import statistics
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import shelf
from describe import compare, PROTOCOL as V21

P = json.loads((ROOT / "validation/protocol-v22.json").read_text())


def quality(old, new, candidate, baseline):
    with np.load(candidate) as world, np.load(baseline) as fresh:
        z = world["z"]
        _, area = shelf.grid(z.shape)
        land = z > 0
        labels = shelf.components(land)
        largest = shelf.areas(labels, area)
        largest[0] = 0
        tracer = world["fragments"] == 1
        macro_area = shelf.areas(labels, area * tracer)
        macro_area[0] = 0
        daughter = int(macro_area.argmax())
        daughter_mass = float(macro_area[daughter])
        share = daughter_mass / largest[daughter] if daughter_mass > 0 else 0
        nonmacro_land = area[land & ~tracer].sum()
        distance_free_change = area[
            land & (fresh["z"] > 0) & ~tracer & (abs(z-fresh["z"]) > 300)
        ].sum() / nonmacro_land
        strong_macro = bool(new["events"] and new["events"][0].get("macro") and
                            new["events"][0]["sites"] >= P["promotion"]["min_macro_fragment_sites"]
                            and daughter_mass >= P["promotion"]["min_macro_daughter_land_km2"]
                            and share >= .80)
        return {
            "checks": {key: bool(value) for key, value in compare(old, new, V21["guard"]).items()},
            "macro_check": strong_macro,
            "daughter_land_million_km2": daughter_mass / 1e6,
            "daughter_component_tracer_fraction": share,
            "largest_land_delta_pct_points": new["largest_land_share_pct"] - old["largest_land_share_pct"],
            "largest_land_old_pct": old["largest_land_share_pct"],
            "land_area_delta_pct_points": new["land_pct"] - old["land_pct"],
            "large_components_delta": new["large_land_components"] - old["large_land_components"],
            "non_daughter_dry_land_over_300m_change_pct": float(100 * distance_free_change),
            "events": new["events"],
        }


def evaluate(directory, modes, partitions):
    p = P["promotion"]
    result = {}
    for mode in modes:
        result[mode] = {}
        for partition in partitions:
            seeds = P[partition] if partition != "train" else P["development"] + P["regression"]
            rows = []
            for seed in seeds:
                scores = {}
                for width in P["widths"]:
                    base = directory / f"old-{seed}-{width}"
                    new = directory / f"{mode}-{seed}-{width}"
                    oldrow = json.loads(base.with_suffix(".json").read_text())
                    newrow = json.loads(new.with_suffix(".json").read_text())
                    scores[width] = quality(oldrow, newrow, new.with_suffix(".npz"), base.with_suffix(".npz"))
                both_macro = all(s["macro_check"] for s in scores.values())
                passes = all(all(s["checks"].values()) for s in scores.values())
                dominant = all(s["largest_land_old_pct"] >= p["dominant_continent_threshold_pct"] for s in scores.values())
                improved = dominant and both_macro and all(s["largest_land_delta_pct_points"] <=
                                                           -p["min_largest_land_reduction_pct_points"] for s in scores.values())
                rows.append(dict(seed=seed, both_guard=passes, both_macro=both_macro,
                                 success=passes and both_macro, dominant=dominant,
                                 dominant_improved=improved, resolutions=scores))
            fails = Counter(k for r in rows for s in r["resolutions"].values() for k, ok in s["checks"].items() if not ok)
            successes = sum(r["success"] for r in rows)
            dominant = sum(r["dominant"] for r in rows)
            dominant_improved = sum(r["dominant_improved"] for r in rows)
            result[mode][partition] = dict(
                seed_count=len(rows), both_macro_count=sum(r["both_macro"] for r in rows),
                both_guard_count=sum(r["both_guard"] for r in rows), promoted_count=successes,
                dominant_count=dominant, dominant_macro_improved_count=dominant_improved,
                failures_by_resolution=dict(fails), passes_seed_fraction=successes/len(rows) >=
                p[("held_out" if partition == "held_out" else "development_and_regression")+"_both_widths_fraction_min"],
                passes_dominant_fraction=dominant > 0 and dominant_improved/dominant >=
                p["dominant_worlds_macro_improvement_fraction_min"],
                median_non_daughter_height_change_pct=statistics.median(
                    s["non_daughter_dry_land_over_300m_change_pct"]
                    for r in rows for s in r["resolutions"].values()),
                seeds=rows
            )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--modes", nargs="+", choices=["macro", "advect", "rifted"], required=True)
    p.add_argument("--partitions", nargs="+", choices=["train", "held_out", "development", "regression"], required=True)
    args = p.parse_args()
    print(json.dumps(evaluate(args.directory, args.modes, args.partitions), indent=2))
