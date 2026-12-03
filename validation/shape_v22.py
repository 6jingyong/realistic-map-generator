"""Compare large landforms, peninsulas, straits, and island types at equal widths."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from statistics import mean

from describe import describe
from summarize import match

ROOT = Path(__file__).resolve().parents[1]
P = json.loads((ROOT/"validation/protocol-v22.json").read_text())


def measures(row):
    values = {name: len(v) for name, v in row["landforms"].items()}
    values.update({name + "_islands": len(v) for name, v in row["islands"].items()})
    values.update(Counter(r["kind"]+"_peninsula" for r in row["peninsulas"]))
    values["strait"] = len(row["straits"])
    return values


def run(directory, certification, jobs):
    raw = json.loads(certification.read_text())["rifted"]
    gate = {}
    for groups in raw.values():
        for r in groups["seeds"]:
            gate[r["seed"]] = "rifted" if r["success"] and (not r["dominant"] or r["dominant_improved"]) else "old"
    needed = [directory/f"{mode}-{seed}-{width}.npz" for seed in gate for mode in ("old", "rifted") for width in P["widths"]]
    with ProcessPoolExecutor(jobs) as pool:
        list(pool.map(describe, [n for n in needed if not n.with_suffix(".forms.json").exists()]))
    results = {}
    for selection in ("all", "adopted"):
        results[selection] = {}
        seeds = [k for k, v in gate.items() if selection == "all" or v == "rifted"]
        for kind in ("old", "rifted"):
            table = {512: Counter(), 1024: Counter(), "matched_within_350_km": Counter()}
            for seed in seeds:
                a, b = [json.loads((directory/f"{kind}-{seed}-{w}.forms.json").read_text()) for w in [512, 1024]]
                table[512].update(measures(a))
                table[1024].update(measures(b))
                for form in ["uplift_belt", "plateau", "basin"]:
                    table["matched_within_350_km"][form] += match(a["landforms"][form], b["landforms"][form], "center", 350)
                for form in ["broad", "narrow"]:
                    aa, bb = [[r for r in row["peninsulas"] if r["kind"] == form] for row in [a,b]]
                    table["matched_within_350_km"][form+"_peninsula"] += match(aa, bb, "tip", 350)
                table["matched_within_350_km"]["strait"] += match(a["straits"], b["straits"], "center", 350)
            results[selection][kind] = table
    return {"gate": gate, "shapes": results}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("certification", type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=6)
    args = p.parse_args()
    result = run(args.directory, args.certification, args.jobs)
    args.out.write_text(json.dumps(result, indent=2))
    gate = [{"seed": k, "auto": v} for k,v in result["gate"].items()]
    (args.directory/"gate.json").write_text(json.dumps(gate, indent=2))
