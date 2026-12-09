# pymol-if

A configurable, data-free framework for producing publication-quality
protein–protein interface figures from a PyMOL structure and a generic atomic
contact table.

It grew out of a repeated figure-making workflow: overview cartoon → magnified
interface panels → sticks for contacting residues → dashed interaction bonds →
colour-coded residue list → assembly at 600 dpi. In this repository that
workflow is expressed as configuration and reusable modules; **no protein,
residue, chain or project-specific data is bundled**.

## Features

- Data-agnostic: chain IDs, residue ranges, contact-file columns, colours and
  titles all come from a JSON config.
- Seven bundled style presets, from pastel journal layouts to grey-scale print
  and dark-slide themes.
- PyMOL ray-traced structures with a translucent context cartoon; PIL-based
  vector overlays for dashed bonds, collision-aware labels and pair tables.
- PNG / TIFF / PDF / SVG export at configurable DPI.
- Unit tests for the config and data layer; a fully synthetic demo that runs
  end-to-end without any external data.

## Install

```bash
pip install pymol-open-source numpy scipy pillow matplotlib
pip install -e .
```

The open-source PyMOL build is required for the headless renderer:

```python
pymol.finish_launching(["pymol", "-cq"])
```

## Quick start

```bash
# 1. generate a fully synthetic demo structure + contact table
python examples/make_demo.py

# 2. render it
pymol-if render --config examples/demo_config.json --out examples/demo_output
```

Available CLI commands:

```bash
pymol-if render --config CONFIG.json --out DIR [--export png tiff pdf svg]
pymol-if styles
pymol-if scaffold --out DIR
```

## Configuration

A config JSON has four top-level keys:

```json
{
  "structure": "relative/or/absolute/path.pdb",
  "contacts":  "relative/or/absolute/path.tsv",
  "style":     { "... StyleConfig fields ..." },
  "regions":   [ { "id": "R1", "label": "Region 1", "lo": 10, "hi": 30,
                   "chain_b": "B", "chain_a": "A", "typed_only": false } ],
  "columns":   { "bait_chain": "bait_chain", "bait_resi": "bait_resi", "...": "..." },
  "kind_aliases": { "salt_bridge": "salt", "...": "..." }
}
```

Relative paths are resolved against the config file directory. `columns` maps
the roles the framework needs to whatever column names your contact table
uses. `kind_aliases` maps your interaction-type strings to the canonical
classes `salt`, `polar`, `hydrophobic`, `clash`, `other`.

See `docs/DATA_FORMAT.md` and `docs/STYLES.md` for details.

## Style presets

| Preset | Purpose |
|---|---|
| `fig8b_pastel` | Pastel pink/blue overview-plus-inset journal layout |
| `typed_bonds` | Show only residue pairs with an assigned interaction type |
| `all_contacts` | Show every contact residue; no type annotation |
| `journal_classic` | Higher-contrast classic journal palette |
| `clean_white` | Minimal, airy style with a light context cartoon |
| `dark_slides` | Dark background for presentations |
| `gray_print` | Greyscale-friendly palette for print |

Regenerate them with `python examples/build_styles.py`. Presets are ordinary
JSON; edit them directly or override their fields in your own config.

## Important: what is deliberately not included

- No real protein structures, sessions, coordinates or contact measurements.
- No biological residue lists, chain annotations or manuscript data.
- The demo PDB is a mathematically generated toy helix bundle and the demo
  contact table is synthetic.

The framework only knows how to *draw*; the data you supply stays in your own
repository.

## Testing

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
PYTHONPATH=src python examples/make_demo.py
PYTHONPATH=src python -m pymol_if.cli render \
  --config examples/demo_config.json --out /tmp/pymol-if-demo --export png
```

## License

MIT — see `LICENSE`.
