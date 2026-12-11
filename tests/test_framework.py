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
        self.assertEqual(len(s2.pymol_colours()), 14)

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


class TestRefinedClassification(unittest.TestCase):
    def test_salt_beats_hbond(self):
        from pymol_if.classify import classify_atom_pair
        k = classify_atom_pair({"resn": "LYS", "name": "NZ", "element": "N"},
                               {"resn": "ASP", "name": "OD1", "element": "O"},
                               2.8)
        self.assertEqual(k, "salt")

    def test_hydrogen_bond_proxy(self):
        from pymol_if.classify import classify_atom_pair
        k = classify_atom_pair({"resn": "SER", "name": "OG", "element": "O"},
                               {"resn": "GLN", "name": "OE1", "element": "O"},
                               3.1)
        self.assertEqual(k, "hbond")

    def test_hydrophobic_precedes_vdw(self):
        from pymol_if.classify import classify_atom_pair
        k = classify_atom_pair({"resn": "LEU", "name": "CD1", "element": "C"},
                               {"resn": "VAL", "name": "CG1", "element": "C"},
                               4.2)
        self.assertEqual(k, "hydrophobic")

    def test_vdw_and_other_polar(self):
        from pymol_if.classify import classify_atom_pair
        # C-O is not an apolar pair, so it falls through to van der Waals.
        self.assertEqual(
            classify_atom_pair({"resn": "ALA", "name": "CB", "element": "C"},
                               {"resn": "ALA", "name": "O", "element": "O"},
                               3.5), "vdw")
        self.assertEqual(
            classify_atom_pair({"resn": "ALA", "name": "N", "element": "N"},
                               {"resn": "ALA", "name": "O", "element": "O"},
                               3.9), "polar_o")

    def test_clash_and_custom_thresholds(self):
        from pymol_if.classify import classify_atom_pair
        a, b = {"resn": "ALA", "name": "CA", "element": "C"}, \
               {"resn": "ALA", "name": "CA", "element": "C"}
        self.assertEqual(classify_atom_pair(a, b, 1.5), "clash")
        # C-C at 4.7 A is beyond both hydrophobic (4.5) and vdW (+0.4).
        self.assertEqual(classify_atom_pair(a, b, 4.7), "other")
        self.assertEqual(classify_atom_pair(a, b, 4.7,
                                            {"vdw_tolerance": 1.4}), "vdw")

    def test_classify_rows_from_generic_columns(self):
        from pymol_if.classify import classify_rows
        rows = [{"br": "10", "bresn": "LYS", "ba": "NZ", "be": "N",
                 "pr": "20", "presn": "ASP", "pa": "OD1", "pe": "O", "d": "2.9"}]
        cols = {"bait_resn": "bresn", "bait_atom": "ba", "bait_element": "be",
                "partner_resn": "presn", "partner_atom": "pa",
                "partner_element": "pe", "distance": "d"}
        self.assertEqual(classify_rows(rows, cols), ["salt"])

    def test_contact_table_reads_geometry_when_enabled(self):
        import tempfile
        from pymol_if.config import AnalysisConfig
        from pymol_if.data import ContactTable
        header = ("bait_resi\tbait_resn\tbait_atom\tbait_element\t"
                  "partner_resi\tpartner_resn\tpartner_atom\tpartner_element\t"
                  "distance\tkind\n")
        line = "10\tLYS\tNZ\tN\t20\tASP\tOD1\tO\t2.9\tother\n"
        with tempfile.NamedTemporaryFile("w", delete=False, encoding="utf-8",
                                         suffix=".tsv") as fh:
            fh.write(header + line)
            path = fh.name
        try:
            cols = {"bait_chain": "bait_chain", "bait_resi": "bait_resi",
                    "bait_atom": "bait_atom", "partner_chain": "partner_chain",
                    "partner_resi": "partner_resi", "partner_atom": "partner_atom",
                    "distance": "distance", "kind": "kind"}
            table = ContactTable.read(path, cols, {},
                                      analysis=AnalysisConfig(classify_from_atoms=True))
            self.assertEqual(table.contacts[0].kind, "salt")
        finally:
            os.unlink(path)

    def test_typed_excludes_clash_and_other(self):
        rows = [Contact(1, "CA", 2, "CA", 3.0, "clash"),
                Contact(1, "NZ", 2, "OD1", 3.0, "salt"),
                Contact(3, "CA", 4, "CA", 4.0, "other")]
        self.assertEqual(len(ContactTable(rows).typed()), 1)


class TestRefinedLayout(unittest.TestCase):
    def test_wrap_words(self):
        from pymol_if.pipeline import wrap_words
        lines = wrap_words("Partner residues (3): 10-12 20 30-35 40-44 50",
                           lambda s: len(s) * 8, 150)
        self.assertGreater(len(lines), 1)
        self.assertTrue(all(len(line) <= 150 // 8 + 4 for line in lines))

    def test_analysis_config_roundtrip(self):
        from pymol_if.config import AnalysisConfig
        a = AnalysisConfig.from_dict({
            "classify_from_atoms": True,
            "partner_annotation": True,
            "pair_table_columns": 3,
            "hydrogen_proxy_note": "Heavy-atom proxy only.",
        })
        self.assertEqual(a.to_dict()["pair_table_columns"], 3)
        self.assertTrue(a.partner_annotation)
        self.assertIn("proxy", a.hydrogen_proxy_note)

    def test_refined_legend_is_self_consistent(self):
        s = StyleConfig(name="refined", hbond="#FF0000", vdw="#00FF00",
                        legend_bonds=["salt", "hbond", "vdw",
                                      "polar_o", "hydrophobic"])
        items = legend_items(s)
        self.assertEqual(len(items), 5)
        by_kind = {kind: col for _label, col, kind in items}
        self.assertEqual(by_kind["hbond"], s.bond_colour("hbond"))
        self.assertNotEqual(by_kind["hbond"], by_kind["vdw"])
        self.assertEqual(s.bond_width("salt"), 7)

    def test_caption_documents_refined_rules_and_missing_confidence(self):
        cfg = FigureConfig.from_json(os.path.join(ROOT, "examples", "demo_config.json"))
        cfg.analysis.classify_from_atoms = True
        cfg.analysis.hydrogen_proxy_note = "H-bonds are heavy-atom proxies."
        cfg.analysis.region_partition_note = "Panels describe the bait side only."
        cfg.meta.confidence = {}
        cfg.meta.caveat = ""
        text = " ".join(caption_lines(cfg))
        self.assertIn("mutually exclusive classes", text)
        self.assertIn("heavy-atom proxies", text)
        self.assertIn("bait side only", text)
        self.assertIn("not supplied", text)

    def test_audit_reports_partner_clusters(self):
        from unittest.mock import patch
        from pymol_if.data import ContactTable
        rows = [Contact(1, "CA", 10, "CA", 4.0, "salt"),
                Contact(2, "CA", 11, "CA", 4.0, "other"),
                Contact(3, "CA", 90, "CA", 4.0, "salt")]
        cfg = FigureConfig(structure="x.pdb", contacts="x.tsv",
                           regions=[Region("R1", "Region 1", 1, 3)])
        with patch.object(ContactTable, "read", return_value=ContactTable(rows)):
            report = audit_config(cfg, gap=1)
        self.assertEqual(len(report.partner_clusters), 2)
        self.assertTrue(any("Partner side has" in w for w in report.warnings))
        self.assertIn("partner clusters", report.text())


class TestBondCheck(unittest.TestCase):
    """Backbone-aware chemical-bond label audit (v0.3.1)."""

    def _cols(self):
        return {k: k for k in (
            "bait_chain", "bait_resi", "bait_atom", "bait_resn",
            "partner_chain", "partner_resi", "partner_atom", "partner_resn",
            "distance", "kind")}

    def _aliases(self):
        from pymol_if.config import FigureConfig as FC
        return dict(FC.__dataclass_fields__["kind_aliases"].default_factory())

    def test_backbone_donor_and_acceptor(self):
        from pymol_if.classify import is_donor, is_acceptor
        self.assertTrue(is_donor({"resn": "GLY", "name": "N"}))
        self.assertFalse(is_donor({"resn": "PRO", "name": "N"}))
        self.assertTrue(is_acceptor({"resn": "ALA", "name": "O"}))
        self.assertFalse(is_acceptor({"resn": "ALA", "name": "CA"}))
        # legacy mode drops backbone
        self.assertFalse(is_donor({"resn": "GLY", "name": "N"}, include_backbone=False))
        self.assertFalse(is_acceptor({"resn": "ALA", "name": "O"}, include_backbone=False))

    def test_backbone_hbond_reclassified(self):
        from pymol_if.classify import classify_atom_pair
        a, b = {"resn": "GLU", "name": "OE1"}, {"resn": "LYS", "name": "N"}
        self.assertEqual(classify_atom_pair(a, b, 2.72), "hbond")
        self.assertEqual(classify_atom_pair(a, b, 2.72, include_backbone=False), "vdw")

    def test_check_flags_backbone_mislabel(self):
        from pymol_if.check import check_contacts
        rows = [
            {"bait_chain": "B", "bait_resi": "10", "bait_resn": "GLU", "bait_atom": "OE1",
             "partner_chain": "A", "partner_resi": "100", "partner_resn": "LYS", "partner_atom": "N",
             "distance": "2.72", "kind": "vdw"},
            {"bait_chain": "B", "bait_resi": "11", "bait_resn": "LYS", "bait_atom": "NZ",
             "partner_chain": "A", "partner_resi": "101", "partner_resn": "ASP", "partner_atom": "OD1",
             "distance": "2.90", "kind": "salt"},
        ]
        report = check_contacts(rows, self._cols(), self._aliases())
        self.assertFalse(report.ok)
        self.assertEqual(len(report.errors), 1)
        self.assertEqual(report.issues[0].category, "backbone_hbond_mislabelled")
        self.assertEqual(report.issues[0].expected, "hbond")
        self.assertEqual(report.counts()["backbone_hbond_mislabelled"], 1)

    def test_check_legacy_mode_hides_backbone(self):
        from pymol_if.check import check_contacts
        rows = [
            {"bait_chain": "B", "bait_resi": "10", "bait_resn": "GLU", "bait_atom": "OE1",
             "partner_chain": "A", "partner_resi": "100", "partner_resn": "LYS", "partner_atom": "N",
             "distance": "2.72", "kind": "vdw"},
        ]
        report = check_contacts(rows, self._cols(), self._aliases(),
                                include_backbone=False)
        self.assertTrue(report.ok)

    def test_check_all_correct_labels_pass(self):
        from pymol_if.check import check_contacts
        rows = [
            {"bait_chain": "B", "bait_resi": "11", "bait_resn": "LYS", "bait_atom": "NZ",
             "partner_chain": "A", "partner_resi": "101", "partner_resn": "ASP", "partner_atom": "OD1",
             "distance": "2.90", "kind": "salt"},
            {"bait_chain": "B", "bait_resi": "12", "bait_resn": "SER", "bait_atom": "OG",
             "partner_chain": "A", "partner_resi": "102", "partner_resn": "GLN", "partner_atom": "OE1",
             "distance": "3.10", "kind": "hbond"},
            {"bait_chain": "B", "bait_resi": "13", "bait_resn": "LEU", "bait_atom": "CD1",
             "partner_chain": "A", "partner_resi": "103", "partner_resn": "VAL", "partner_atom": "CG1",
             "distance": "4.20", "kind": "hydrophobic"},
        ]
        report = check_contacts(rows, self._cols(), self._aliases())
        self.assertTrue(report.ok)
        self.assertEqual(report.n_checked, 3)

    def test_boundary_tolerance_downgrades_to_warning(self):
        from pymol_if.check import check_contacts
        # 3.500 A on the hbond cutoff: with tolerance this is a warning, not error.
        rows = [
            {"bait_chain": "B", "bait_resi": "9", "bait_resn": "GLY", "bait_atom": "O",
             "partner_chain": "A", "partner_resi": "99", "partner_resn": "ASN", "partner_atom": "ND2",
             "distance": "3.500", "kind": "hbond"},
        ]
        report = check_contacts(rows, self._cols(), self._aliases(),
                                boundary_tolerance=0.01)
        self.assertTrue(report.ok)
        self.assertTrue(all(i.severity == "warning" for i in report.issues))

    def test_raw_coordinates_override_rounded_distance(self):
        from pymol_if.check import check_contacts
        # TSV says 3.500 but raw coordinates give 3.5003 -> polar_o, not hbond.
        lookup = {("B", 9, "O"): [0.0, 0.0, 0.0],
                  ("A", 99, "ND2"): [0.0, 0.0, 3.5003]}
        rows = [
            {"bait_chain": "B", "bait_resi": "9", "bait_resn": "GLY", "bait_atom": "O",
             "partner_chain": "A", "partner_resi": "99", "partner_resn": "ASN", "partner_atom": "ND2",
             "distance": "3.500", "kind": "polar_o"},
        ]
        report = check_contacts(rows, self._cols(), self._aliases(),
                                coordinate_lookup=lookup)
        self.assertTrue(report.used_raw_coordinates)
        self.assertTrue(report.ok)   # raw 3.5003 keeps polar_o correct

    def test_check_from_config_demo(self):
        from pymol_if.check import check_from_config
        cfg = FigureConfig.from_json(os.path.join(ROOT, "examples", "demo_audit_config.json"))
        report = check_from_config(cfg)
        self.assertFalse(report.ok)
        self.assertIn("backbone_hbond_mislabelled", report.counts())

    def test_report_serialisation(self):
        from pymol_if.check import BondCheckReport, BondIssue
        r = BondCheckReport(n_checked=1)
        r.issues.append(BondIssue(2, "GLU10:OE1", "LYS100:N", 2.72,
                                  "vdw", "hbond", "backbone_hbond_mislabelled",
                                  "backbone", "error"))
        d = r.to_dict()
        self.assertFalse(d["pass"])
        self.assertEqual(d["n_errors"], 1)
        self.assertIn("FAIL", r.text())


if __name__ == "__main__":
    unittest.main()
