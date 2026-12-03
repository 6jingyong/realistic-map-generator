"""Reproduce the frozen two-width environment experiment."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"src"))
from environment_cli import derive, accepted

P = json.loads((ROOT/"validation/protocol-v23.json").read_text())


def run(item):
    p, output, seed, width = item
    mode = accepted(p, seed)
    source = p / f"{mode}-{seed}-{width}.npz"
    d = derive(source, output)
    print(seed, mode, width, d["climate"], d["hydrology"]["counts"], flush=True)
    return seed, width, mode


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("terrain", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--pick", nargs="+", choices=["development", "regression", "held_out"], required=True)
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    tasks = [(args.terrain,args.out,seed,w) for group in args.pick for seed in P[group] for w in P["widths"]]
    with ProcessPoolExecutor(args.jobs) as pool:
        list(pool.map(run, tasks))
