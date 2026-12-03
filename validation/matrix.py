"""Generate old and drift results for the frozen experiment matrix."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import os
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from world import WIDTHS, MODES, generate


def run(args):
    seed, mode, out = args
    return [generate(seed, width, mode, out) for width in WIDTHS]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "output")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    protocol = json.loads((ROOT / "validation/protocol.json").read_text())
    seeds = protocol["historical_seeds"] + protocol["additional_seeds"]
    rows = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run, (seed, mode, args.out)) for seed in seeds for mode in MODES]
        for future in as_completed(futures):
            batch = future.result()
            rows.extend(batch)
            for row in batch:
                print("WORLD", row["mode"], row["seed"], row["width"],
                      round(row["largest_land_share_pct"], 2), len(row["events"]), flush=True)
    rows.sort(key=lambda row: (row["seed"], row["width"], row["mode"]))
    (args.out / "matrix.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
