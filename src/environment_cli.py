"""Derive climate and water from a V0.22 world without updating any terrain field."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tempfile
from time import perf_counter

import numpy as np

from environment.climate import model, SEASONS
from environment.grid import Grid
from environment.hydrology import routing


def accepted(directory, seed):
    decision = directory / f"gate-{seed}.json"
    if decision.exists():
        mode = json.loads(decision.read_text())["auto"]
    elif (directory / "gate.json").exists():
        decisions = json.loads((directory / "gate.json").read_text())
        mode = next((r["auto"] for r in decisions if r["seed"] == seed), "old")
    else:
        mode = "old"
    if mode not in ("old", "drift", "macro", "advect", "rifted"):
        raise ValueError(f"Invalid chosen terrain mode {mode}")
    return mode


def mean_area(data, area, use):
    return float(np.sum(data[use] * area[use]) / np.sum(area[use])) if use.any() else 0.


def digest(path):
    with path.open("rb") as f:
        from hashlib import file_digest
        return file_digest(f, "sha256").hexdigest()


def derive(input_path, output):
    start = perf_counter()
    signature = digest(input_path)
    with np.load(input_path, allow_pickle=False) as terrain:
        z = terrain["z"]
        tracked = {k: sha256(np.ascontiguousarray(terrain[k]).tobytes()).hexdigest()
                   for k in ("z", "cont", "plate")}
    if z.ndim != 2 or z.shape[1] != 2 * z.shape[0] or z.shape[1] < 64 or not np.isfinite(z).all():
        raise ValueError("Expected a finite 2:1 world raster, at least 64 cells wide")
    grid = Grid(z.shape)
    climate, atmospheric = model(z, grid)
    t_climate = perf_counter()
    rivers, river_report = routing(z, climate, grid)
    t_hydro = perf_counter()
    sea = climate["sea"]
    area = grid.area
    years_rain = climate["rain"].mean(axis=0)
    years_aet = climate["aet"].mean(axis=0)
    years_runoff = climate["runoff"].mean(axis=0)
    means = {
        "land_temperature_c": mean_area(climate["temperature"].mean(axis=0), area, ~sea),
        "land_rain_mm_yr": mean_area(years_rain, area, ~sea),
        "land_runoff_mm_yr": mean_area(years_runoff, area, ~sea),
        "sea_surface_temperature_c": mean_area(climate["sea_temperature"].mean(axis=0), area, sea),
        "land_actual_et_mm_yr": mean_area(years_aet, area, ~sea),
    }
    phase_balance = climate["snow_balance"]
    means["land_snow_retention_mm_yr"] = mean_area(phase_balance.mean(axis=0), area, ~sea)
    land_water_error = np.max(abs(climate["rain"][:, ~sea] - climate["aet"][:, ~sea] -
                                  climate["runoff"][:, ~sea] - phase_balance[:, ~sea]), initial=0.)
    if digest(input_path) != signature or sha256(np.ascontiguousarray(z).tobytes()).hexdigest() != tracked["z"]:
        raise ValueError("The terrain changed during derivation")
    for key, value in dict(climate, **rivers).items():
        if not np.isfinite(value).all():
            raise ValueError(f"Non-finite field {key}")

    folder = Path(output)
    folder.mkdir(parents=True, exist_ok=True)
    stem = input_path.stem
    output_file = folder / f"{stem}.environment.npz"
    if output_file.resolve() == input_path.resolve():
        raise ValueError("The environment output must differ from terrain input")
    data = {key: value.astype("f4") if value.dtype.kind == "f" else value for key, value in dict(climate, **rivers).items()}
    report = dict(
        schema="terrain-environment-v23", terrain=input_path.name, terrain_sha256=signature,
        terrain_array_sha256=tracked, width=int(z.shape[1]), seasons=list(SEASONS),
        climate=means, moisture=atmospheric, hydrology=river_report,
        local_land_water_error_mm_yr=float(land_water_error),
        wall_seconds=dict(climate=t_climate-start, hydrology=t_hydro-t_climate))
    with tempfile.TemporaryDirectory(dir=folder) as scratch:
        temp = Path(scratch)/output_file.name
        np.savez_compressed(temp, **data)
        temp.replace(output_file)
        meta = Path(scratch)/f"{stem}.environment.json"
        meta.write_text(json.dumps(report, indent=2))
        meta.replace(folder / meta.name)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="V0.22 terrain output directory")
    p.add_argument("seed", type=int)
    p.add_argument("--width", type=int, choices=[512, 1024], default=512)
    p.add_argument("--mode", choices=["auto", "old", "drift", "macro", "advect", "rifted"], default="auto")
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    mode = accepted(args.directory, args.seed) if args.mode == "auto" else args.mode
    path = args.directory / f"{mode}-{args.seed}-{args.width}.npz"
    result = derive(path, args.out)
    print(json.dumps(dict(terrain=result["terrain"], climate=result["climate"],
                          hydrology=result["hydrology"]["counts"], wall_seconds=result["wall_seconds"])), flush=True)


if __name__ == "__main__":
    main()
