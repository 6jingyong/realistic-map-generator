"""Export compact values for the portable environment viewer."""
import argparse
from base64 import b64encode
import json
from pathlib import Path
import re
import shutil

import numpy as np

from environment_cli import digest
from environment_strategy import freshwater_access

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "environment-viewer"


def pack(v, dtype, factor=1):
    target = np.dtype(dtype)
    limits = np.iinfo(target)
    data = np.clip(np.rint(v*factor), limits.min, limits.max).astype(target)
    return b64encode(data.tobytes()).decode("ascii")


def world(env_path, terrain_path):
    report = json.loads(env_path.with_suffix(".json").read_text())
    if digest(terrain_path) != report["terrain_sha256"]:
        raise ValueError(f"Terrain mismatch for {env_path.name}")
    with np.load(env_path) as a, np.load(terrain_path) as terrain:
        z = np.rint(terrain["z"])
        z[(z == 0) & (terrain["z"] > 0)] = 1
        layers = {"z": pack(z, "<i2")}
        for n in ("temperature","sea_temperature"):
            layers[n] = pack(a[n], "<i2", 10)
        for n in ("rain","runoff","insolation","snowfall","snowmelt"):
            layers[n] = pack(a[n], "<u2")
        for n in ("wind_east","wind_north"):
            layers[n] = pack(a[n], "i1", 4)
        for n in ("current_east","current_north"):
            layers[n] = pack(a[n], "<i2", 100)
        for n in ("lake","sea","vegetation","channel","strahler","outlet"):
            layers[n] = pack(a[n].astype("u1"), "u1")
        layers["freshwater"] = pack(freshwater_access(a["channel"],a["lake"],a["sea"]), "u1")
        for n in ("basin","receiver"):
            layers[n] = pack(a[n], "<i4")
        layers["catchment"] = pack(a["catchment"], "<u4")
        layers["slope"] = pack(a["slope"], "<u2", 100)
        layers["discharge"] = pack(np.log1p(a["discharge"]), "<u2", 2048)
        delta_cells = np.flatnonzero(a["channel"].ravel() & 8).tolist()

    h = report["hydrology"]
    cases = []
    def mouth(m, label):
        return {"cell": m["cell"], "label": label,
                "details": (f"年均流量 {m['mean_m3_s']:,.0f} m³/s · 枯半年 {m['dry_m3_s']:,.0f} m³/s"
                            f" · 集水面积 {m['area_km2']:,.0f} km²")}

    if h["mouths"]:
        cases.append(mouth(h["mouths"][0], "最大流量入海口"))
    for i,m in enumerate([m for m in h["mouths"] if m["navigable"]][:3],1):
        cases.append(mouth(m,f"通航入海候选 {i}"))
    for i,m in enumerate([m for m in h["mouths"] if m["delta_potential"]][:3],1):
        cases.append(mouth(m,f"三角洲潜势 {i}"))
    for kind,name in [("terminal","终端湖"),("overflow","溢流湖")]:
        picks = [m for m in h["lakes"] if m["type"]==kind][:2]
        for i,m in enumerate(picks,1):
            cases.append({"cell":m["root"],"label":f"{name} {i}",
                          "details": f"估算湖面 {m['surface_km2']:,.0f} km² · 溢出 {m['overflow_m3_s']:,.1f} m³/s"})
    return dict(mode=terrain_path.stem.split("-")[0], layers=layers, cases=cases,
                counts=h["counts"], delta=delta_cells)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("environment", type=Path)
    p.add_argument("terrain", nargs="+", type=Path)
    p.add_argument("--seeds", nargs="+", type=int, required=True)
    p.add_argument("--dest", type=Path, required=True)
    args = p.parse_args()
    args.dest.mkdir(parents=True, exist_ok=True)
    data = {}
    for path in sorted(args.environment.glob("*.environment.npz")):
        match = re.fullmatch(r"(old|drift|macro|advect|rifted)-(\d+)-(512|1024)\.environment\.npz", path.name)
        if not match:
            continue
        _, seed, width = match.groups()
        if int(seed) not in args.seeds:
            continue
        original = path.name.replace(".environment.npz", ".npz")
        terrain = next((d / original for d in args.terrain if (d / original).is_file()), None)
        if terrain is None:
            p.error(f"No terrain for {path.name}")
        widths = data.setdefault(seed, {})
        if width in widths:
            p.error("Supply a single derivation per seed and width")
        model = world(path, terrain)
        key = f"{seed}-{width}"
        asset = f"world-{key}.js"
        (args.dest / asset).write_text(
            "globalThis.ENVIRONMENT_DATA ??= {};\n"
            + "globalThis.ENVIRONMENT_DATA[" + json.dumps(key) + "] = "
            + json.dumps(model,ensure_ascii=False,separators=(",",":")) + ";\n")
        widths[width] = asset
    if set(map(int,data)) != set(args.seeds):
        p.error("Missing requested seed")
    for name in ("index.html","map.css","map.js"):
        dest = args.dest/name
        if dest.resolve() != (SOURCE/name).resolve():
            shutil.copyfile(SOURCE/name, dest)
    (args.dest/"worlds.js").write_text("globalThis.ENVIRONMENT_WORLDS = "
        + json.dumps(data,ensure_ascii=False,separators=(",",":")) + ";\n")


if __name__ == "__main__":
    main()
