import math
import unittest
from collections import Counter
from math import comb

from orbitalsimulator.constellation import (
    ConstellationConfig, batch_failure_scenario, build_constellation,
    random_failure_scenario, total_satellites,
)


class ConstellationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.config = ConstellationConfig()
        cls.planes = build_constellation(cls.config)

    def test_representative_constellation_has_expected_population(self):
        self.assertEqual(len(self.planes), 1544)
        self.assertEqual(total_satellites(self.planes), 998240)
        self.assertEqual(Counter(p.group for p in self.planes),
                         {"G1": 750, "G3": 22, "G2": 750, "G4": 22})
        satellite_counts = Counter()
        for plane in self.planes:
            satellite_counts[plane.group] += plane.satellite_count
        self.assertEqual(satellite_counts, {
            "G1": 249750, "G3": 244882, "G2": 249750, "G4": 253858,
        })

    def test_random_failures_are_unique_and_reproducible(self):
        first = random_failure_scenario(self.planes, 5000, 42, self.config)
        second = random_failure_scenario(self.planes, 5000, 42, self.config)
        ids = [sat.satellite_id for sat in first.failures]
        self.assertEqual(len(ids), 5000)
        self.assertEqual(len(set(ids)), 5000)
        self.assertEqual(first.failures, second.failures)

    def test_batch_failures_reproduce_766_batches_and_exact_total(self):
        scenario = batch_failure_scenario(self.planes, 5000, 42, self.config)
        self.assertEqual(scenario.failed_count, 5000)
        self.assertEqual(len(scenario.batches), 766)
        self.assertLess(len({batch.plane_id for batch in scenario.batches}), 766)
        self.assertTrue(all(batch.deployed_slots == 15 for batch in scenario.batches))
        windows = {}
        for batch in scenario.batches:
            windows.setdefault(batch.plane_id, []).append(
                (batch.first_slot, batch.first_slot + batch.deployed_slots)
            )
        for plane_windows in windows.values():
            ordered = sorted(plane_windows)
            self.assertTrue(all(
                previous[1] <= current[0]
                for previous, current in zip(ordered, ordered[1:])
            ))
        self.assertTrue(all(3 <= len(batch.failed_slots) <= 10 for batch in scenario.batches))
        self.assertEqual(sum(comb(len(batch.failed_slots), 2)
                             for batch in scenario.batches), 15794)
        self.assertEqual(len({sat.satellite_id for sat in scenario.failures}), 5000)
        for batch in scenario.batches:
            self.assertTrue(all(batch.first_slot <= slot < batch.first_slot+15
                                for slot in batch.failed_slots))

    def test_slot_phasing_is_regular_with_plane_specific_offset(self):
        scenario = random_failure_scenario(self.planes, 100, 42, self.config)
        by_id = {plane.plane_id: plane for plane in self.planes}
        for satellite in scenario.failures:
            plane = by_id[satellite.plane_id]
            expected = plane.mean_anomaly_offset_rad + math.tau*satellite.slot_index/plane.satellite_count
            self.assertAlmostEqual(satellite.orbit.mean_anomaly_at_epoch_rad, expected)
            self.assertLessEqual(abs(satellite.orbit.semi_major_axis_m-plane.semi_major_axis_m), 1000.0)


if __name__ == "__main__":
    unittest.main()
