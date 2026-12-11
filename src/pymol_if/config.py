"""Configuration objects. Every project-specific value lives here, never in the
rendering code. A style preset is just a serialised :class:`StyleConfig` plus a
list of :class:`Region` objects.
"""
from __future__ import annotations
from dataclasses import dataclass, field, asdict
from typing import Dict, List, Optional, Tuple
import json
import os


def _hx(s: str) -> Tuple[float, float, float]:
    s = s.lstrip("#")
    return tuple(int(s[i:i + 2], 16) / 255.0 for i in (0, 2, 4))


@dataclass
class Region:
    """One magnified panel of the figure."""
    id: str
    label: str
    lo: int
    hi: int
    chain_b: str = "B"          # partner shown in the "bait" colour
    chain_a: str = "A"          # partner shown in the "partner" colour
    # If true, only typed pairs are drawn; else every contact up to cutoff.
    typed_only: bool = False


@dataclass
class StyleConfig:
    """Visual style. Colours are hex strings; tuples are converted on use."""
    name: str = "default"
    # chain colours
    bait: str = "#DB8FAC"
    partner: str = "#7FA9C9"
    bait_pale: str = "#EFD0DD"
    partner_pale: str = "#CFE0EC"
    bait_ghost: str = "#E9C4D2"
    partner_ghost: str = "#C8DCEA"
    bait_ink: str = "#B06A88"
    partner_ink: str = "#4A7EA0"
    # Interaction bond colours. `polar` is retained for legacy three-class
    # configs; refined figures use hbond / polar_o / vdw with a distinct hue.
    salt: str = "#E69B00"
    polar: str = "#C2185B"
    hbond: str = "#C2185B"        # crimson - heavy-atom H-bond proxy
    polar_o: str = "#7A4FA8"      # purple - other polar contact
    hydrophobic: str = "#D97310"  # orange
    vdw: str = "#2A8FA8"          # teal - van der Waals
    clash: str = "#B71C1C"
    other: str = "#9E9E9E"
    bond_widths: Dict[str, int] = field(default_factory=lambda: {
        "salt": 7, "polar": 6, "hbond": 7, "polar_o": 5,
        "hydrophobic": 4, "vdw": 5, "clash": 5, "other": 3,
    })
    # Classes whose residue pair is drawn with a core stick in the inset.
    core_kinds: List[str] = field(default_factory=lambda: [
        "salt", "polar", "hbond", "polar_o",
    ])
    # background and text
    background: str = "#FFFFFF"
    text: str = "#28282C"
    muted: str = "#606068"
    # geometry / rendering
    context_opacity: float = 0.34
    distance_cutoff: float = 5.0
    cartoon_transparency: float = 0.0
    stick_radius: float = 0.22
    core_stick_radius: float = 0.34
    ambient: float = 0.60
    direct: float = 0.28
    specular: float = 0.10
    reflect: float = 0.08
    ray_shadow: bool = False
    depth_cue: bool = False
    antialias: int = 4
    overview_rotation_y: float = 20.0
    zoom_margin: float = 1.35
    box_padding: int = 58
    # panel sizes
    overview_wh: Tuple[int, int] = (2400, 2400)
    inset_wh: Tuple[int, int] = (1900, 1100)
    list_width: int = 760
    dpi: int = 600
    # layout
    show_bonds: bool = True
    show_labels: bool = True
    label_all_in_regions: bool = False
    show_overview: bool = True
    show_pair_table: bool = True
    show_legend: bool = True
    per_chain_label_cap: int = 0          # 0 = no cap
    # labels: "boxed" draws an opaque rounded box; "stroked" draws text with a
    # thin background-coloured outline and no box (better on dense structures)
    label_style: str = "boxed"
    label_stroke_width: int = 2
    # headless PyMOL can lock the PSE camera so cmd.zoom() is a no-op. When set,
    # the overview render is cropped to the molecule's real pixel extent and
    # rescaled; dashed box coordinates are remapped by the same transform.
    overview_auto_crop: bool = False
    overview_crop_margin: float = 0.04      # fraction of image kept around the bbox
    overview_crop: Optional[List[float]] = None  # explicit [x0,y0,x1,y1], normalised
    # legend entries are generated from these kinds and the style's own bond
    # colours, so the swatch can never disagree with the dashed bond
    legend_bonds: List[str] = field(default_factory=lambda: ["salt", "polar", "hydrophobic"])
    legend_labels: Dict[str, str] = field(default_factory=dict)
    # fonts (pixel sizes at the declared dpi)
    font_title: int = 52
    font_caption: int = 34
    font_label: int = 22
    font_legend: int = 32
    font_key: int = 38
    font_pair: int = 17
    # file naming
    prefix: str = "Figure"
    title: str = "Predicted protein-protein interface"
    # per-region accent colours, keyed by Region.id; empty means use bait ink
    region_colors: Dict[str, str] = field(default_factory=dict)
    # global default: restrict regions to typed interaction pairs
    typed_only: bool = False

    def pymol_colours(self) -> Dict[str, Tuple[float, float, float]]:
        keys = ("bait", "partner", "bait_pale", "partner_pale",
                "bait_ghost", "partner_ghost", "salt", "polar",
                "hbond", "polar_o", "hydrophobic", "vdw", "clash", "other")
        return {k.upper(): _hx(getattr(self, k)) for k in keys}

    def ink(self, key: str) -> Tuple[int, int, int]:
        return tuple(int(v * 255) for v in _hx(getattr(self, key)))

    def rgb(self, key: str) -> Tuple[int, int, int]:
        return self.ink(key)

    def bond_colour(self, kind: str) -> Tuple[int, int, int]:
        from .classify import KINDS
        allowed = set(KINDS) | {"polar"}
        return self.ink(kind if kind in allowed else "other")

    def bond_width(self, kind: str) -> int:
        return int(self.bond_widths.get(kind, self.bond_widths.get("other", 3)))

    def to_dict(self) -> dict:
        d = asdict(self)
        for k in ("overview_wh", "inset_wh"):
            d[k] = list(d[k])
        return d

    @classmethod
    def from_dict(cls, data: dict) -> "StyleConfig":
        data = dict(data)
        for k in ("overview_wh", "inset_wh"):
            if k in data:
                data[k] = tuple(data[k])
        known = {f for f in cls.__dataclass_fields__}
        return cls(**{k: v for k, v in data.items() if k in known})


@dataclass
class MetaConfig:
    """Display metadata and provenance notes. Never inferred from biology.

    The framework does not know what a protein is. Names, domain annotations,
    confidence values and caveats must be supplied by the user; the renderer
    only makes sure they are carried consistently into every caption.
    """
    complex_name: str = ""              # e.g. "Protein A - Protein B"
    bait_name: str = ""                 # display name of the bait chain
    partner_name: str = ""              # display name of the partner chain
    bait_description: str = ""          # e.g. "SBP-domain transcription factor"
    partner_description: str = ""
    confidence: Dict[str, float] = field(default_factory=dict)  # iptm/ptm/ranking_score/pae
    confidence_cutoff: float = 0.75     # below this, 'putative' is added automatically
    caveat: str = ""
    notes: List[str] = field(default_factory=list)              # extra caption lines
    region_annotations: Dict[str, str] = field(default_factory=dict)  # R2 -> domain label
    contact_cutoff_note: str = ""       # overrides the generic cutoff caption

    def is_putative(self) -> bool:
        iptm = self.confidence.get("iptm")
        return bool(self.caveat) or (iptm is not None and iptm < self.confidence_cutoff)

    def display_name(self, role: str, chain: str) -> str:
        value = getattr(self, f"{role}_name", "") if role in ("bait", "partner") else ""
        return value or f"{role.capitalize()} (chain {chain})"

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "MetaConfig":
        known = {f for f in cls.__dataclass_fields__}
        return cls(**{k: v for k, v in dict(data).items() if k in known})


@dataclass
class AnalysisConfig:
    """Optional geometry classification and partner-side annotation rules.

    All fields are inert by default, so existing three-class configurations
    render exactly as before. Enabling ``classify_from_atoms`` requires a
    contact table with residue-name / atom-name (and optionally element)
    columns for both chains.
    """
    classify_from_atoms: bool = False
    atom_columns: Dict[str, str] = field(default_factory=lambda: {
        "bait_resn": "bait_resn", "bait_atom": "bait_atom",
        "bait_element": "bait_element",
        "partner_resn": "partner_resn", "partner_atom": "partner_atom",
        "partner_element": "partner_element",
    })
    thresholds: Dict[str, float] = field(default_factory=dict)
    positive_atoms: Dict[str, List[str]] = field(default_factory=dict)
    negative_atoms: Dict[str, List[str]] = field(default_factory=dict)
    # Optional overrides for the hydrogen-bond donor / acceptor lists. Each is
    # a mapping residue-name -> [atom names]; an empty mapping uses the built-in
    # side-chain set. Backbone N/O are added unless include_backbone is False.
    donor_atoms: Dict[str, List[str]] = field(default_factory=dict)
    acceptor_atoms: Dict[str, List[str]] = field(default_factory=dict)
    include_backbone_hbond: bool = True
    # Optional atom coordinate JSON (list of {chain,resi,resn,name,xyz}) used by
    # `pymol-if check` to recompute distances from XYZ and avoid TSV rounding.
    atoms_json: str = ""
    hydrogen_proxy_note: str = ""
    partner_annotation: bool = False
    partner_annotation_label: str = "Partner residues"
    partner_annotation_font: int = 19
    pair_table_columns: int = 2
    region_partition_note: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict) -> "AnalysisConfig":
        known = {f for f in cls.__dataclass_fields__}
        return cls(**{k: v for k, v in dict(data or {}).items() if k in known})


@dataclass
class FigureConfig:
    structure: str
    contacts: str
    style: StyleConfig = field(default_factory=StyleConfig)
    meta: MetaConfig = field(default_factory=MetaConfig)
    regions: List[Region] = field(default_factory=list)
    # contact table column mapping; keys are canonical roles
    columns: Dict[str, str] = field(default_factory=lambda: {
        "bait_chain": "bait_chain",
        "bait_resi": "bait_resi",
        "bait_atom": "bait_atom",
        "partner_chain": "partner_chain",
        "partner_resi": "partner_resi",
        "partner_atom": "partner_atom",
        "distance": "distance",
        "kind": "kind",
    })
    kind_aliases: Dict[str, str] = field(default_factory=lambda: {
        "salt": "salt",
        "putative_salt_bridge": "salt",
        "salt_bridge": "salt",
        "polar": "polar",
        "putative_polar_contact": "polar",
        "polar_contact": "polar",
        "hydrophobic": "hydrophobic",
        "clash": "clash",
        "clash_only": "clash",
        "other": "other",
        "other_heavy_contact": "other",
        # refined taxonomy aliases
        "hydrogen_bond": "hbond",
        "hbond": "hbond",
        "polar_other": "polar_o",
        "polar_o": "polar_o",
        "van_der_waals": "vdw",
        "vdw": "vdw",
    })
    analysis: AnalysisConfig = field(default_factory=AnalysisConfig)

    @classmethod
    def from_json(cls, path: str) -> "FigureConfig":
        with open(path, encoding="utf-8") as fh:
            raw = json.load(fh)
        base = os.path.dirname(os.path.abspath(path))

        def resolve(p):
            return p if os.path.isabs(p) else os.path.join(base, p)

        style = StyleConfig.from_dict(raw.get("style", {}))
        meta = MetaConfig.from_dict(raw.get("meta", {}))
        analysis = AnalysisConfig.from_dict(raw.get("analysis", {}))
        regions = [Region(**r) for r in raw.get("regions", [])]
        cols = dict(cls.__dataclass_fields__["columns"].default_factory())
        cols.update(raw.get("columns", {}))
        aliases = dict(cls.__dataclass_fields__["kind_aliases"].default_factory())
        aliases.update(raw.get("kind_aliases", {}))
        return cls(structure=resolve(raw["structure"]),
                   contacts=resolve(raw["contacts"]),
                   style=style, meta=meta, regions=regions, columns=cols,
                   kind_aliases=aliases, analysis=analysis)
