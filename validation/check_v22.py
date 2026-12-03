"""Verify the frozen mechanics and legacy geometry invariants from the saved fields."""
import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from axes import axes

P = json.loads((ROOT/"validation/protocol-v22.json").read_text())


def check(directory):
    rows = []
    for seed in P["development"] + P["regression"] + P["held_out"]:
        os.environ["CRUST_MODE"] = "old"
        old = axes(seed)
        os.environ["CRUST_MODE"] = "rifted"
        candidate = axes(seed)
        invariant = np.array_equal(old["fl"], candidate["fl"])
        assert invariant and np.array_equal(old["omega"], candidate["omega"])
        assert np.count_nonzero(old["cont"]) == np.count_nonzero(candidate["cont"])
        events = candidate["events"]
        for e in events:
            assert len(e.source) == len(np.unique(e.destination)) and e.assignment_error_km < 245.01
        previous = None
        for width in [512, 1024]:
            original = directory/f"old-{seed}-{width}.npz"
            revised = directory/f"rifted-{seed}-{width}.npz"
            with np.load(original) as base, np.load(revised) as test:
                assert np.array_equal(base["plate"], test["plate"])
                assert np.array_equal(base["boundary"], test["boundary"])
                assert np.isfinite(test["z"]).all()
            result = json.loads(revised.with_suffix(".json").read_text())
            track_path = revised.with_suffix(".tracks.json")
            assert track_path.read_bytes() == original.with_suffix(".tracks.json").read_bytes()
            if previous is not None:
                assert previous == result["events"]
            previous = result["events"]
        rows.append({"seed": seed, "conserved_crust_sites": int(old["cont"].sum()),
                     "events": len(events), "modern_plate_field_identical": invariant})
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.directory), indent=2))
