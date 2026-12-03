"""Run the reproducible dry-terrain pipeline and preserve its provenance."""
import argparse
from pathlib import Path
import json
import os
import tempfile

import numpy as np
from scipy.spatial import cKDTree

import audit
from axes import axes
import contact
import generate as g
import land
import ocean
import rift
import shelf
import terrain_transport

MODES = ("old", "drift", "macro", "advect", "rifted")
WIDTHS = (512, 1024)


def pipeline(seed, width, mode, scratch, tracks=None, old_world=None):
    os.environ["CRUST_MODE"] = mode
    g.W, g.H, g.P = width, width // 2, scratch
    _, data = g.run(seed)
    xyz, area = shelf.grid(data["z"].shape)
    geo = axes(seed)
    z, _ = shelf.modify(data, seed, xyz)
    z, beta, _, _ = rift.modify(data, z, xyz, seed)
    delta, inherited, _, _ = land.inherited(data, z, seed, xyz, area)
    suture, plateau, foreland = contact.fields(geo, xyz, data["cont"], seed, accept_all_recipients=mode == "rifted")
    edge_bonus = np.maximum(suture, plateau) - foreland
    dry = scratch / f"dry-{seed}-{width}.npz"
    np.savez_compressed(dry, z=z + delta + edge_bonus, cont=data["cont"], plate=data["plate"])
    ocean.P = scratch
    ocean.run(dry, frozen_tracks=tracks, diagnostics=False)
    tracks = json.loads((scratch / f"tracks-{seed}-{width}.json").read_text())
    with np.load(scratch / f"world-{seed}-{width}.npz") as archive:
        thermal, hot = archive["thermal"], archive["hot"]
        arc_delta, _, arc, _, _ = audit.arc_fields(seed, xyz, data["plate"], data["cont"])
        z = archive["z"] + arc_delta
    if not np.isfinite(z).all():
        raise ValueError("Elevation contains non-finite values")
    index = cKDTree(geo["fine"]).query(xyz.reshape(-1, 3))[1]
    fragments = geo["provenance"][index].reshape(z.shape)
    boundary = np.zeros(z.shape, dtype=np.uint8)
    # Classes refer to the nearest differing conceptual boundary, up to 180 km.
    ds, nearest = cKDTree(geo["boundary"]).query(xyz.reshape(-1, 3))
    motion = geo["conv"][nearest]
    boundary.flat[:] = np.where(ds <= 2 * np.sin(180 / (2 * g.R)),
                                np.select([motion > .22, motion < -.22], [1, 2], default=3), 0)
    result = {
        "z": z, "cont": data["cont"], "plate": data["plate"], "arc": arc,
        "uplift": data["uplift"], "boundary": boundary, "fragments": fragments,
        "suture": suture, "foreland": foreland, "collision_plateau": plateau,
        "rift_beta": beta, "hot": hot, "thermal": thermal, **inherited
    }
    if mode in ("advect", "rifted"):
        if old_world is None:
            raise ValueError("Advected terrain requires its baseline fields")
        old_data, old_tracks = old_world
        result = terrain_transport.reconcile(old_data, result, geo, xyz)
        tracks = old_tracks
        z = result["z"]
    metrics = audit.audit(z, data["cont"], xyz, area)
    metrics.update({
        "seed": seed, "width": width, "mode": mode,
        "largest_land_share_pct": metrics["largest_land_km2"] / area[z > 0].sum() * 100,
        "crust_pct": float(100 * area[data["cont"]].sum() / area.sum()),
        "events": [e.describe(geo["fine"]) for e in geo["events"]],
        "hotspot_cones": sum(len(t["cones"]) for t in tracks),
        "plate_count": int(np.unique(data["plate"]).size),
        "plate_pair_count": int(np.unique(
            np.sort(np.c_[geo["fl"][geo["a"]], geo["fl"][geo["b"]]], axis=1), axis=0).shape[0]),
    })
    return result, metrics, tracks


def generate(seed, width, mode, out):
    if not 0 <= seed <= 2**32 - 1 or width not in WIDTHS or mode not in MODES:
        raise ValueError("Choose a 32-bit unsigned seed, width 512 or 1024, and a supported mode")
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as temporary:
        scratch = Path(temporary)
        def saved(run_mode, run_width):
            return out / f"{run_mode}-{seed}-{run_width}"

        def read_tracks(run_mode):
            manifest = saved(run_mode, 512).with_suffix(".tracks.json")
            if manifest.exists():
                return json.loads(manifest.read_text())
            return None

        tracks = read_tracks(mode) if width != 512 else None
        old_world = None
        if mode in ("advect", "rifted"):
            old = saved("old", width)
            if old.with_suffix(".npz").exists() and old.with_suffix(".tracks.json").exists():
                with np.load(old.with_suffix(".npz")) as source:
                    old_world = ({name: source[name] for name in source.files},
                                 json.loads(old.with_suffix(".tracks.json").read_text()))
            else:
                baseline_tracks = read_tracks("old")
                if width != 512 and baseline_tracks is None:
                    _, _, baseline_tracks = pipeline(seed, 512, "old", scratch)
                old_data, _, old_tracks = pipeline(seed, width, "old", scratch, baseline_tracks)
                old_world = old_data, old_tracks
            # Near-field marine relief is reconstructed on the same hotspot catalogue.
            tracks = old_world[1]
        elif width != 512 and tracks is None:
            _, _, tracks = pipeline(seed, 512, mode, scratch)
        data, metrics, tracks = pipeline(seed, width, mode, scratch, tracks, old_world)
        base = f"{mode}-{seed}-{width}"
        np.savez_compressed(scratch / (base + ".npz"), **data)
        (scratch / (base + ".json")).write_text(json.dumps(metrics, indent=2))
        (scratch / (base + ".tracks.json")).write_text(json.dumps(tracks, indent=2))
        for suffix in (".npz", ".json", ".tracks.json"):
            (scratch / (base + suffix)).replace(out / (base + suffix))
    return metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int)
    parser.add_argument("--width", type=int, choices=WIDTHS, default=512)
    parser.add_argument("--mode", choices=MODES, default="old")
    parser.add_argument("--out", type=Path, default=Path("output"))
    args = parser.parse_args()
    m = generate(args.seed, args.width, args.mode, args.out)
    print(json.dumps(m, ensure_ascii=False))


if __name__ == "__main__":
    main()
