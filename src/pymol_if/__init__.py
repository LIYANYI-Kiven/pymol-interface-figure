"""pymol-if: configurable PyMOL + PIL protein-interface figure framework.

The package turns a PyMOL session/PDB and a generic atomic-contact table into
publication figures. It contains no hardcoded protein, residue or project data.
"""
from .config import StyleConfig, Region, FigureConfig
from .data import Contact, ContactTable, AtomIndex
from .pipeline import render_figure, render_all

__all__ = [
    "StyleConfig", "Region", "FigureConfig",
    "Contact", "ContactTable", "AtomIndex",
    "render_figure", "render_all",
]
__version__ = "0.1.0"
