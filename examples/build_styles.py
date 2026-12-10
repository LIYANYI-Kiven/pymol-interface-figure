#!/usr/bin/env python
"""Generate bundled style JSON presets from a small set of overrides.

All presets are written to ``styles/``. A style is data-free: it stores only
colours, geometry and text settings.
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
from pymol_if.config import StyleConfig

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "styles")
os.makedirs(OUT, exist_ok=True)

PRESETS = {
    "fig8b_pastel": dict(
        name="fig8b_pastel", prefix="Figure_Fig8b_Pastel",
        title="Predicted protein-protein interface - pastel (Fig. 8b layout)",
    ),
    "typed_bonds": dict(
        name="typed_bonds", prefix="Figure_Typed_Bonds", typed_only=True,
        title="Predicted protein-protein interface - typed interactions",
        show_bonds=True,
    ),
    "all_contacts": dict(
        name="all_contacts", prefix="Figure_All_Contacts",
        title="Predicted protein-protein interface - all contacts",
        show_bonds=False, label_all_in_regions=True,
    ),
    "journal_classic": dict(
        name="journal_classic", prefix="Figure_Journal_Classic",
        title="Predicted protein-protein interface - classic journal style",
        bait="#C44E6B", partner="#3D6E96", bait_pale="#F0D9E0",
        partner_pale="#D9E6F0", bait_ghost="#E4BFCB", partner_ghost="#BFD3E4",
        bait_ink="#8F2F4A", partner_ink="#264F70",
        context_opacity=0.20, show_bonds=True, show_labels=True,
    ),
    "clean_white": dict(
        name="clean_white", prefix="Figure_Clean_White",
        title="Predicted protein-protein interface - clean minimal style",
        bait="#E8A0B6", partner="#8FB6D2", bait_pale="#F7E8EE",
        partner_pale="#E7F0F7", bait_ghost="#F0D7E2", partner_ghost="#D8E8F3",
        context_opacity=0.12, show_bonds=True, stick_radius=0.20,
        show_pair_table=False, font_pair=18,
    ),
    "dark_slides": dict(
        name="dark_slides", prefix="Figure_Dark_Slides",
        title="Predicted protein-protein interface - dark presentation style",
        background="#12151A", text="#F2F4F7", muted="#B7BFCA",
        bait="#E58BA9", partner="#79B3D9", bait_pale="#C47090",
        partner_pale="#5D90B2", bait_ghost="#72465A", partner_ghost="#3F6379",
        bait_ink="#F2A9C2", partner_ink="#A6D3F0",
        context_opacity=0.42, ambient=0.72, direct=0.22,
        show_pair_table=False, font_pair=18,
    ),
    "gray_print": dict(
        name="gray_print", prefix="Figure_Gray_Print",
        title="Predicted protein-protein interface - grayscale print style",
        bait="#8C8C8C", partner="#5A5A5A", bait_pale="#E2E2E2",
        partner_pale="#CFCFCF", bait_ghost="#D0D0D0", partner_ghost="#BDBDBD",
        bait_ink="#555555", partner_ink="#333333",
        salt="#111111", polar="#444444", hydrophobic="#777777",
        hbond="#444444", polar_o="#666666", vdw="#888888",
        clash="#999999", other="#BBBBBB",
        context_opacity=0.22, show_bonds=True, font_pair=18,
    ),
    "domain_annotated": dict(
        name="domain_annotated", prefix="Figure_Domain_Annotated",
        title="{complex_name} interface - {bait_name} / {partner_name}",
        typed_only=True, label_style="stroked", label_stroke_width=2,
        overview_auto_crop=True, show_bonds=True,
        legend_bonds=["salt", "polar", "hydrophobic"],
        region_colors={"R1": "#B06A88", "R2": "#7B5EA7",
                       "R3": "#3D8C8C", "R4": "#C08A2E"},
    ),
    "plain_labels": dict(
        name="plain_labels", prefix="Figure_Plain_Labels",
        title="Predicted interface - all contact residues, plain labels",
        show_bonds=False, label_style="stroked", label_stroke_width=2,
        font_label=17, overview_auto_crop=True,
    ),
    "enlarged_overview": dict(
        name="enlarged_overview", prefix="Figure_Enlarged_Overview",
        title="Predicted interface - enlarged overview",
        overview_auto_crop=True, overview_crop_margin=0.03,
        overview_wh=[2800, 2800], typed_only=True,
    ),
    # Refined five-class taxonomy. Pair these with an `analysis` block that
    # enables classify_from_atoms and states the H-bond proxy limitation.
    "refined_contacts": dict(
        name="refined_contacts", prefix="Figure_Refined_Contacts",
        title="Predicted interface - refined interaction classes",
        typed_only=True, label_style="stroked", label_stroke_width=2,
        font_label=17, overview_auto_crop=True, overview_crop_margin=0.03,
        legend_bonds=["salt", "hbond", "vdw", "polar_o", "hydrophobic"],
        legend_labels={"polar_o": "Polar (other)", "vdw": "van der Waals"},
        core_kinds=["salt", "hbond", "polar_o"],
        bond_widths={"salt": 7, "hbond": 7, "vdw": 5,
                     "polar_o": 5, "hydrophobic": 4, "other": 3},
    ),
    "partner_annotated": dict(
        name="partner_annotated", prefix="Figure_Partner_Annotated",
        title="{complex_name} interface - {bait_name} / {partner_name}",
        typed_only=True, label_style="stroked", label_stroke_width=2,
        font_label=17, list_width=900, overview_auto_crop=True,
        legend_bonds=["salt", "hbond", "vdw", "polar_o", "hydrophobic"],
        legend_labels={"polar_o": "Polar (other)", "vdw": "van der Waals"},
        core_kinds=["salt", "hbond", "polar_o"],
        region_colors={"R1": "#B06A88", "R2": "#7B5EA7",
                       "R3": "#3D8C8C", "R4": "#C08A2E"},
    ),
}

for name, overrides in PRESETS.items():
    style = StyleConfig()
    for key, value in overrides.items():
        if hasattr(style, key):
            setattr(style, key, value)
    with open(os.path.join(OUT, name + ".json"), "w", encoding="utf-8") as fh:
        json.dump(style.to_dict(), fh, indent=2, ensure_ascii=False)
    print("wrote", name + ".json")
