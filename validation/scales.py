"""Measure major plate visibility and boundary coverage at the three viewer scales."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from shelf import grid

SCALES = {"medium": (60, 40), "large": (150, 100), "huge": (360, 180)}


def scale_metrics(data, center, spans):
    points, area = grid(data["z"].shape)
    lon = np.degrees(np.arctan2(points[..., 1], points[..., 0]))
    lat = np.degrees(np.arcsin(points[..., 2]))
    span, height = spans
    target_lat = np.clip(center[1], -90 + height / 2, 90 - height / 2)
    mask = (np.abs((lon - center[0] + 180) % 360 - 180) < span / 2) & (abs(lat - target_lat) < height / 2)
    land = data["z"] > 0
    weight = area[mask]
    total = weight.sum()
    shares = np.bincount(data["plate"][mask], weights=weight) / total
    return {
        "land_pct": float(100 * area[mask & land].sum() / total),
        "plates_ge_2_pct_of_view": int((shares >= .02).sum()),
        "boundary_band_pct_of_view": float(100 * area[mask & (data["boundary"] != 0)].sum() / total),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    result = []
    choices = json.loads((args.directory / "gate.json").read_text())
    for seed in [42, 157, 124609, 524287]:
        choice = next(r["auto"] for r in choices if r["seed"] == seed)
        for width in [512, 1024]:
            base = args.directory / f"{choice}-{seed}-{width}.npz"
            forms = json.loads(base.with_suffix(".forms.json").read_text())
            broad = next((r for r in forms["peninsulas"] if r["kind"] == "broad"), None)
            center = broad["tip"] if broad else [0, 0]
            with np.load(base) as data:
                stats = {name: scale_metrics(data, center, span) for name, span in SCALES.items()}
            result.append(dict(seed=seed, mode=choice, width=width, center=center, scales=stats))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
