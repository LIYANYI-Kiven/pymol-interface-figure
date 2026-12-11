"""pymol-if: configurable PyMOL + PIL protein-interface figure framework.

The package turns a PyMOL session/PDB and a generic atomic-contact table into
publication figures. It contains no hardcoded protein, residue or project data.
"""
from .config import StyleConfig, Region, MetaConfig, FigureConfig, AnalysisConfig
from .classify import (KIND_RANK, KINDS, TYPED_KINDS,
                       classify_atom_pair, classify_rows,
                       is_donor, is_acceptor)
from .data import Contact, ContactTable, AtomIndex, cluster_region_ids
from .audit import AuditReport, audit_config
from .check import BondIssue, BondCheckReport, check_contacts, check_from_config
from .pipeline import (render_figure, render_all, legend_items,
                       caption_lines, wrap_words)

__all__ = [
    "StyleConfig", "Region", "MetaConfig", "FigureConfig", "AnalysisConfig",
    "KIND_RANK", "KINDS", "TYPED_KINDS",
    "classify_atom_pair", "classify_rows", "is_donor", "is_acceptor",
    "Contact", "ContactTable", "AtomIndex", "cluster_region_ids",
    "AuditReport", "audit_config",
    "BondIssue", "BondCheckReport", "check_contacts", "check_from_config",
    "render_figure", "render_all", "legend_items", "caption_lines",
    "wrap_words",
]
__version__ = "0.3.1"
