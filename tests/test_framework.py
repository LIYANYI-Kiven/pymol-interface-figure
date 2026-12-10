"""Unit tests for the data/config layer (no PyMOL rendering required)."""
import json
import os
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from pymol_if.config import StyleConfig, Region, MetaConfig, FigureConfig
from pymol_if.data import Contact, ContactTable, cluster_region_ids
from pymol_if.geometry import segment_box, dashed_line, projector, auto_crop_box, remap_box
from pymol_if.audit import audit_config
from pymol_if.pipeline import legend_items, caption_lines, expand_meta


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


class TestMetadataAndCaption(unittest.TestCase):
    def test_meta_roundtrip_and_putative(self):
        m = MetaConfig(bait_name="Protein B", partner_name="Protein A",
                       confidence={"iptm": 0.25, "ptm": 0.68})
        m2 = MetaConfig.from_dict(m.to_dict())
        self.assertEqual(m2.bait_name, "Protein B")
        self.assertTrue(m2.is_putative())          # iptm below default cutoff
        m2.confidence["iptm"] = 0.91
        self.assertFalse(m2.is_putative())

    def test_figure_config_reads_meta(self):
        cfg = FigureConfig.from_json(os.path.join(ROOT, "examples", "demo_config.json"))
        self.assertEqual(cfg.meta.bait_name, "Synthetic protein B")
        self.assertEqual(cfg.meta.region_annotations["R1"], "Demo domain 1")
        self.assertEqual(cfg.style.label_style, "stroked")
        self.assertTrue(cfg.style.overview_auto_crop)

    def test_expand_meta_placeholders(self):
        meta = MetaConfig(complex_name="A-B", bait_name="A", partner_name="B")
        self.assertEqual(expand_meta("{bait_name}/{partner_name} of {complex_name}", meta),
                         "A/B of A-B")

    def test_legend_swatch_matches_bond_colour(self):
        s = StyleConfig(polar="#FF0000",
                        legend_bonds=["salt", "polar", "hydrophobic"])
        items = legend_items(s)
        self.assertEqual(len(items), 3)
        by_kind = {kind: col for _label, col, kind in items}
        self.assertEqual(by_kind["polar"], s.bond_colour("polar"))
        self.assertEqual(by_kind["polar"], (255, 0, 0))

    def test_caption_contains_names_and_putative(self):
        cfg = FigureConfig.from_json(os.path.join(ROOT, "examples", "demo_config.json"))
        cfg.meta.bait_name = "Protein B"
        cfg.meta.confidence["iptm"] = 0.25
        text = " ".join(caption_lines(cfg))
        self.assertIn("Protein B", text)
        self.assertIn("Demo domain 1", text)
        self.assertIn("putative", text)


class TestAudit(unittest.TestCase):
    def _config(self, lo, hi, gap_ids):
        cfg = FigureConfig(
            structure="x.pdb", contacts="x.tsv",
            regions=[Region("R1", "Region 1", lo, hi)],
        )
        rows = [Contact(v, "CA", 100 + v, "CA", 4.0,
                        "salt" if i % 3 == 0 else "other")
                for i, v in enumerate(gap_ids)]
        cfg._contact_cache = rows
        # audit_config reads from disk; patch the reader for this unit test
        import pymol_if.audit as audit_mod
        original = audit_mod.ContactTable.read if hasattr(audit_mod, "ContactTable") else None
        return cfg, rows, original

    def test_native_cluster_warning(self):
        from unittest.mock import patch
        from pymol_if.data import ContactTable
        cfg, rows, _ = self._config(1, 20, [1, 2, 8, 9])
        with patch.object(ContactTable, "read", return_value=ContactTable(rows)):
            report = audit_config(cfg, gap=2)
        self.assertEqual(len(report.clusters), 2)
        self.assertTrue(any("presentation merge" in w for w in report.warnings))
        self.assertIn("R1", report.text())

    def test_uncovered_residues_warning(self):
        from unittest.mock import patch
        from pymol_if.data import ContactTable
        cfg, rows, _ = self._config(1, 2, [1, 2, 8, 9])
        with patch.object(ContactTable, "read", return_value=ContactTable(rows)):
            report = audit_config(cfg, gap=2)
        self.assertTrue(any("outside every declared" in w for w in report.warnings))

    def test_strict_report_flags_missing_metadata(self):
        from unittest.mock import patch
        from pymol_if.data import ContactTable
        cfg, rows, _ = self._config(1, 20, [1, 2])
        with patch.object(ContactTable, "read", return_value=ContactTable(rows)):
            report = audit_config(cfg, gap=2)
        self.assertTrue(any("display names" in w for w in report.warnings))


class TestCrop(unittest.TestCase):
    def test_remap_box(self):
        box = (110, 210, 310, 410)
        crop = (100, 200, 600, 700)
        self.assertEqual(remap_box(box, crop, (1000, 1000)),
                         (20, 20, 420, 420))

    def test_auto_crop_box_finds_foreground(self):
        from PIL import Image
        img = Image.new("RGB", (100, 100), "white")
        for x in range(20, 60):
            for y in range(30, 70):
                img.putpixel((x, y), (200, 100, 150))
        box = auto_crop_box(img, 0.0)
        self.assertEqual(box, (20, 30, 60, 70))


if __name__ == "__main__":
    unittest.main()
