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
    # interaction bond colours
    salt: str = "#E69B00"
    polar: str = "#C2185B"
    hydrophobic: str = "#D97310"
    clash: str = "#B71C1C"
    other: str = "#9E9E9E"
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
                "hydrophobic", "clash", "other")
        return {k.upper(): _hx(getattr(self, k)) for k in keys}

    def ink(self, key: str) -> Tuple[int, int, int]:
        return tuple(int(v * 255) for v in _hx(getattr(self, key)))

    def rgb(self, key: str) -> Tuple[int, int, int]:
        return self.ink(key)

    def bond_colour(self, kind: str) -> Tuple[int, int, int]:
        return self.ink(kind if kind in ("salt", "polar", "hydrophobic",
                                         "clash", "other") else "other")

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
class FigureConfig:
    structure: str
    contacts: str
    style: StyleConfig = field(default_factory=StyleConfig)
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
    })

    @classmethod
    def from_json(cls, path: str) -> "FigureConfig":
        with open(path, encoding="utf-8") as fh:
            raw = json.load(fh)
        base = os.path.dirname(os.path.abspath(path))

        def resolve(p):
            return p if os.path.isabs(p) else os.path.join(base, p)

        style = StyleConfig.from_dict(raw.get("style", {}))
        regions = [Region(**r) for r in raw.get("regions", [])]
        cols = dict(cls.__dataclass_fields__["columns"].default_factory())
        cols.update(raw.get("columns", {}))
        aliases = dict(cls.__dataclass_fields__["kind_aliases"].default_factory())
        aliases.update(raw.get("kind_aliases", {}))
        return cls(structure=resolve(raw["structure"]),
                   contacts=resolve(raw["contacts"]),
                   style=style, regions=regions, columns=cols,
                   kind_aliases=aliases)
