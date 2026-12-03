"""Build a portable HTML viewer from one or more generated worlds."""
import argparse
import base64
import json
from pathlib import Path
import shutil

import numpy as np

from features import features

SOURCE = Path(__file__).resolve().parents[1] / "viewer"


def binary(array):
    return base64.b64encode(array.tobytes()).decode("ascii")


def cases(forms, metrics):
    out = []

    def add(name, coordinates, details):
        out.append({"label": f"{name} · {len(out) + 1}", "kind": name,
                    "coordinates": coordinates, "details": details})

    for kind, name in [("broad", "宽根半岛"), ("narrow", "窄颈半岛")]:
        for form in [f for f in forms["peninsulas"] if f["kind"] == kind][:2]:
            add(name, form["tip"], f"面积 {form['area_km2']:,.0f} km² · 根宽 {form['root_km']:.0f} km · 突出 {form['protrusion_km']:.0f} km")
    for form in forms["straits"][:2]:
        add("海峡候选", form["center"], f"局部喉道 {form['width_km']:.0f} km，两端与外海相通。")
    for kind, name in [("uplift_belt", "造山带"), ("plateau", "高原"), ("basin", "盆地")]:
        for form in forms["landforms"][kind][:2]:
            add(name, form["center"], f"面积 {form['area_km2']:,.0f} km² · 主轴长宽比 {form['elongation']:.1f}")
    for kind, name in [("continental", "独立大陆地壳岛"), ("arc", "火山弧岛"), ("hotspot", "热点岛")]:
        for form in sorted(forms["islands"][kind], key=lambda item: item["area_km2"], reverse=True)[:2]:
            add(name, form["center"], f"面积 {form['area_km2']:,.0f} km²")
    for form in forms["arc_clusters"][:2]:
        add("火山弧岛簇候选", form["center"], f"650 km 内有 {form['arc_islands_within_650_km']} 个弧岛。")
    for event in metrics["events"]:
        x, y, z = event["destination_xyz"]
        if event.get("macro"):
            name = "宏观大陆分裂"
        else:
            name = "迁移后分离" if event["kind"] == "split" else "迁移后接合"
        add(name, [float(np.degrees(np.arctan2(y, x))), float(np.degrees(np.arcsin(z)))],
            f"迁移 {event['displacement_km']:.0f} km · 球面转角 {event['rotation_deg']:.0f}° · 接触边 {event['contact_edges']}")
    return out


def world(path):
    metrics = json.loads(path.with_suffix(".json").read_text())
    form_file = path.with_suffix(".forms.json")
    with np.load(path) as d:
        forms = (json.loads(form_file.read_text()) if form_file.exists() else
                 features(d, json.loads(path.with_suffix(".tracks.json").read_text())))
        z = np.rint(d["z"]).astype("<i2")
        # Keep the land/water decision unchanged when an elevation rounds to zero.
        z[(z == 0) & (d["z"] > 0)] = 1
        fragment_codes = np.zeros(z.shape, dtype=np.uint8)
        for i, event in enumerate(metrics["events"], 1):
            fragment_codes[d["fragments"] == i] = 2 if event["kind"] == "split" else 3
        mask = d["cont"].astype("u1") | (d["boundary"] << 1) | (fragment_codes << 3)
        landform = np.select([
            (d["hot"] >= 1600) & (d["hot"] > d["arc"]) & ~d["cont"],
            (d["arc"] >= 1200) & ~d["cont"],
            np.maximum.reduce([d["uplift"], d["belt"], d["suture"]]) > 1000,
            (z > 1050) & (np.maximum(d["highland"], d["collision_plateau"]) > 420),
            (z < 1350) & (d["basin"] + d["foreland"] > 220),
        ], [6, 5, 2, 3, 4], default=1)
        data = np.stack((d["plate"], mask, landform), axis=-1).astype("u1")
    return {"elevation": binary(z), "cells": binary(data), "cases": cases(forms, metrics),
            "metrics": {"land": metrics["land_pct"], "largest": metrics["largest_land_share_pct"],
                        "shelf": metrics["shelf_pct"], "plates": metrics["plate_count"],
                        "components": metrics["large_land_components"], "events": len(metrics["events"])}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("seeds", nargs="+", type=int)
    parser.add_argument("--dest", type=Path, required=True)
    parser.add_argument("--modes", nargs="+", choices=["old", "drift", "macro", "advect", "rifted"])
    args = parser.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    gate = args.directory / "gate.json"
    choices = {r["seed"]: r["auto"] for r in json.loads(gate.read_text())} if gate.exists() else {}
    worlds = {}
    for seed in args.seeds:
        decision = args.directory / f"gate-{seed}.json"
        if decision.exists():
            choices[seed] = json.loads(decision.read_text())["auto"]
        variants = {}
        for path in sorted(args.directory.glob(f"*-{seed}-*.npz")):
            mode, _, width = path.stem.split("-")
            if args.modes is not None and mode not in args.modes:
                continue
            variants.setdefault(mode, {})[width] = world(path)
        if not variants:
            parser.error(f"No generated world for seed {seed}")
        default = choices.get(seed, "old" if "old" in variants else next(iter(variants)))
        if default not in variants:
            default = next(iter(variants))
        worlds[seed] = {"auto": default, "validated": seed in choices, "variants": variants}
    for name in ("index.html", "viewer.css", "viewer.js"):
        source, target = SOURCE / name, args.dest / name
        if source.resolve() != target.resolve():
            shutil.copyfile(source, target)
    (args.dest / "worlds.js").write_text("globalThis.TERRAIN_WORLDS = "
        + json.dumps(worlds, ensure_ascii=False, separators=(",", ":")) + ";\n")


if __name__ == "__main__":
    main()
