"""Run fixed V0.22 experiments with shared baseline and explicit partition."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from world import generate

PROTOCOL = json.loads((ROOT/"validation/protocol-v22.json").read_text())


def run(item):
    seed, mode, directory = item
    for width in PROTOCOL["widths"]:
        base = directory / f"{mode}-{seed}-{width}"
        if not (base.with_suffix(".npz").exists() and base.with_suffix(".json").exists()):
            generate(seed, width, mode, directory)
        print("FINISHED", seed, mode, width, flush=True)
    return seed, mode


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--partition", choices=["development", "regression", "held_out", "train"], required=True)
    parser.add_argument("--modes", nargs="+", choices=["old", "macro", "advect", "rifted"], required=True)
    parser.add_argument("--jobs", type=int, default=6)
    args = parser.parse_args()
    seeds = PROTOCOL[args.partition] if args.partition != "train" else PROTOCOL["development"] + PROTOCOL["regression"]
    tasks = [(seed, mode, args.directory) for seed in seeds for mode in args.modes]
    with ProcessPoolExecutor(args.jobs) as pool:
        list(pool.map(run, tasks))
