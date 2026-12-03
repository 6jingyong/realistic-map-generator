"""Positive and negative geometry controls, independent of generated worlds."""
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from features import channel_section, neighbors, peninsulas
import shelf


def peninsula_fixture(width, broad):
    xyz, area = shelf.grid((width // 2, width))
    x = shelf.R * np.arctan2(xyz[..., 1], xyz[..., 0])
    y = shelf.R * np.arcsin(xyz[..., 2])
    trunk = (x > -3800) & (x < 0) & (np.abs(y) < 2000)
    if broad:
        tip = (x > -100) & (x < 2400) & (np.abs(y) < 650 - .16 * x)
    else:
        stem = (x > -100) & (x < 1550) & (np.abs(y) < 160)
        bulb = ((x - 1800) / 650)**2 + (y / 480)**2 < 1
        tip = stem | bulb
    land = trunk | tip
    z = np.where(land, 1., -1.)
    labs = shelf.components(land)
    areas = shelf.areas(labs, area)
    areas[0] = 0
    rows = peninsulas(z, xyz.reshape(-1, 3), area.ravel(), land.ravel(), ~land.ravel(),
                      neighbors(z.shape), labs.ravel(), areas)
    selected = [r for r in rows if 15 < r["tip"][0] < 25 and abs(r["tip"][1]) < 6]
    return selected


def run():
    controls = {}
    for width in (512, 1024):
        for broad in (True, False):
            name = "broad" if broad else "narrow"
            cases = peninsula_fixture(width, broad)
            controls[f"{name}_{width}"] = [r["kind"] for r in cases]
            assert any(r["kind"] == name for r in cases), (width, name, cases)

    along, across = np.meshgrid(np.arange(-500, 501, 25), np.arange(-550, 551, 25), indexing="ij")
    genuine = np.abs(across) < (140 + 400*(np.abs(along)/500)**1.6)
    one_mouth = genuine.copy()
    one_mouth[along < -250] = False
    long_channel = np.abs(across) < 140
    bypass = genuine | (across > 475)
    open_sea = np.ones(along.shape, dtype=bool)
    for name, wet in [("two_mouths", genuine), ("dead_end", one_mouth), ("constant_width", long_channel),
                      ("open_sea", open_sea), ("parallel_bypass", bypass)]:
        result = channel_section(wet, 25, 78)
        controls[name] = result
        assert (result is not None) == (name == "two_mouths"), (name, result)
    dateline = np.zeros((8, 16), dtype=bool)
    dateline[3:5, [0, -1]] = True
    assert len(np.unique(shelf.components(dateline)[dateline])) == 1
    controls["east_west_wrap"] = True
    print(json.dumps(controls, indent=2))


if __name__ == "__main__":
    run()
