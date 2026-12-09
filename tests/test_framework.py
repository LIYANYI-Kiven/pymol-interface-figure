"""Unit tests for the data/config layer (no PyMOL rendering required)."""
import json
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from pymol_if.config import StyleConfig, Region, FigureConfig
from pymol_if.data import Contact, ContactTable, cluster_region_ids
from pymol_if.geometry import segment_box, dashed_line, projector


class TestConfig(unittest.TestCase):
    def test_style_roundtrip(self):
        s = StyleConfig(name="x", bait="#112233")
        d = s.to_dict()
        s2 = StyleConfig.from_dict(d)
        self.assertEqual(s2.name, "x")
        self.assertEqual(s2.bait, "#112233")
        self.assertEqual(len(s2.pymol_colours()), 11)

    def test_all_presets_parse(self):
        styles = os.path.join(ROOT, "styles")
        for fn in os.listdir(styles):
            if fn.endswith(".json"):
                data = json.load(open(os.path.join(styles, fn), encoding="utf-8"))
                s = StyleConfig.from_dict(data)
                self.assertTrue(s.name)

    def test_demo_config(self):
        cfg = FigureConfig.from_json(os.path.join(ROOT, "examples", "demo_config.json"))
        self.assertTrue(os.path.exists(cfg.structure))
        self.assertTrue(os.path.exists(cfg.contacts))
        self.assertEqual(len(cfg.regions), 2)


class TestContacts(unittest.TestCase):
    def test_best_per_pair(self):
        rows = [
            Contact(10, "CA", 100, "CA", 4.2, "hydrophobic"),
            Contact(10, "NZ", 100, "OD1", 2.8, "salt"),
            Contact(11, "CA", 101, "CA", 3.1, "other"),
        ]
        best = ContactTable(rows).best_per_pair()
        self.assertEqual(len(best), 2)
        self.assertEqual(best[0].kind, "salt")
        self.assertEqual(best[0].bait_resi, 10)

    def test_within(self):
        rows = [Contact(5, "CA", 1, "CA", 3.0, "other"),
                Contact(50, "CA", 2, "CA", 3.0, "other")]
        self.assertEqual(len(ContactTable(rows).within(1, 10)), 1)

    def test_cluster(self):
        self.assertEqual(cluster_region_ids([1, 2, 3, 8, 9]),
                         [[1, 2, 3], [8, 9]])


class TestGeometry(unittest.TestCase):
    def test_segment_box(self):
        b = segment_box([(100, 100), (200, 300)], 10, (1000, 800))
        self.assertEqual(b, (90, 90, 210, 310))

    def test_projector(self):
        view = (1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 10, 100, 100)
        project = projector(view, (1000, 1000))
        self.assertAlmostEqual(project((0, 0, 0))[0], 500.0)
        self.assertAlmostEqual(project((0, 0, 0))[1], 500.0)


if __name__ == "__main__":
    unittest.main()
