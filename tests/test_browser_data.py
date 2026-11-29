"""Independent checks on the representation used by the trajectory viewer."""

import json
import math
from pathlib import Path
import unittest


DATA = Path(__file__).resolve().parents[1] / "site" / "examples" / "trajectories.json"


class BrowserFixtureTests(unittest.TestCase):
    def test_seeded_reversible_model_respects_population_and_time_invariants(self):
        fixture = json.loads(DATA.read_bytes())
        self.assertEqual(fixture["schemaVersion"], 1)
        self.assertEqual(fixture["duration"], 16)
        self.assertEqual(fixture["rates"], {"forward": 0.55, "reverse": 0.35})
        identifiers = {(trace["population"], trace["seed"]) for trace in fixture["trajectories"]}
        self.assertEqual(identifiers, {(total, seed) for total in (24, 96) for seed in (7, 23, 51)})
        self.assertEqual(len(fixture["trajectories"]), len(identifiers))
        for trace in fixture["trajectories"]:
            total = trace["population"]
            events = trace["events"]
            self.assertEqual(events[0], [0, 0])
            self.assertGreater(len(events), 8)
            elapsed = []
            for (time, count), (next_time, next_count) in zip(events, events[1:]):
                self.assertGreater(next_time, time)
                self.assertTrue(0 <= next_count <= total)
                self.assertEqual(abs(next_count - count), 1)
                elapsed.append((next_time - time) * count)
            last_time, last_count = events[-1]
            self.assertLessEqual(last_time, fixture["duration"])
            elapsed.append((fixture["duration"] - last_time) * last_count)
            mean = math.fsum(elapsed) / fixture["duration"]
            self.assertAlmostEqual(trace["timeWeightedMeanB"], mean, places=5)
