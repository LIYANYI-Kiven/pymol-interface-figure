"""pymol-if: configurable PyMOL + PIL protein-interface figure framework.

The package turns a PyMOL session/PDB and a generic atomic-contact table into
publication figures. It contains no hardcoded protein, residue or project data.
"""
from .config import StyleConfig, Region, MetaConfig, FigureConfig
from .data import Contact, ContactTable, AtomIndex, cluster_region_ids
from .audit import AuditReport, audit_config
from .pipeline import render_figure, render_all

__all__ = [
    "StyleConfig", "Region", "MetaConfig", "FigureConfig",
    "Contact", "ContactTable", "AtomIndex", "cluster_region_ids",
    "AuditReport", "audit_config",
    "render_figure", "render_all",
]
__version__ = "0.2.0"
