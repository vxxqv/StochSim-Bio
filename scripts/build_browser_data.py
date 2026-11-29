"""Export the browser's reversible two-state example with the Python engine."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from Simulation import GillespieEngine, ModelParser, SimulationAnalyzer


DESTINATION = ROOT / "site" / "examples" / "trajectories.json"
DURATION = 16
FORWARD = 0.55
REVERSE = 0.35
POPULATIONS = (24, 96)
SEEDS = (7, 23, 51)
NUMPY_VERSION = "2.5.0"


def series(total, seed):
    parser = ModelParser()
    reactions = [parser.parse_equation("A -> B", FORWARD), parser.parse_equation("B -> A", REVERSE)]
    engine = GillespieEngine(parser, reactions, {"A": total, "B": 0}, rng=np.random.default_rng(seed))
    times, history = engine.simulate(DURATION)
    analyzer = SimulationAnalyzer(parser, times, history)
    mean = analyzer.calculate_time_weighted_statistics("B", DURATION)["mean"]
    events = [
        [round(float(time), 9), int(state[parser.species_indices["B"]])]
        for time, state in zip(times, history, strict=True)
    ]
    return {"population": total, "seed": seed, "timeWeightedMeanB": round(float(mean), 6), "events": events}


def render():
    report = {
        "schemaVersion": 1,
        "numpyVersion": NUMPY_VERSION,
        "duration": DURATION,
        "rates": {"forward": FORWARD, "reverse": REVERSE},
        "trajectories": [series(total, seed) for total in POPULATIONS for seed in SEEDS],
    }
    return (json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check the committed data instead of replacing it")
    options = parser.parse_args()
    if np.__version__ != NUMPY_VERSION:
        parser.error(f"install NumPy {NUMPY_VERSION} to rebuild the exact browser traces")
    data = render()
    if options.check:
        if DESTINATION.read_bytes() != data:
            parser.error("the stored browser trajectories differ from the Python engine")
        print("All six seeded trajectories match the Python engine.")
    else:
        DESTINATION.parent.mkdir(parents=True, exist_ok=True)
        DESTINATION.write_bytes(data)


if __name__ == "__main__":
    main()
