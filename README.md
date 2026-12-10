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
- Twelve bundled style presets, from pastel journal layouts to grey-scale print,
  dark slides and annotation-heavy figures.
- A `meta` block for protein display names, domain annotations, model
  confidence and caption notes. Captions and legends are generated from it and
  from the style colours, so they cannot disagree with the drawing.
- `pymol-if audit`: compares declared panels with contact-derived native
  clusters and flags merges, uncovered residues and missing metadata.
- Crop-to-content overview for saved PSE sessions whose camera is locked in
  headless PyMOL; dashed region boxes are remapped with the crop.
- Optional geometry-based classification into seven mutually exclusive classes
  (salt bridge, heavy-atom H-bond proxy, other polar, hydrophobic, van der
  Waals, clash, other) with user-defined thresholds and chemistry groups.
- Per-panel partner-side residue annotation with automatic wrapping, so a bait
  partition is never mistaken for a partner partition. Pair tables accept a
  configurable column count to prevent overflow on dense panels.
- Label styles `boxed` and `stroked` (no opaque boxes) with configurable size
  and stroke width.
- PyMOL ray-traced structures with a translucent context cartoon; PIL-based
  vector overlays for dashed bonds, collision-aware labels and pair tables.
- PNG / TIFF / PDF / SVG export at configurable DPI.
- 31 unit tests plus a fully synthetic demo that runs end-to-end without any
  external data.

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
pymol-if audit --config CONFIG.json [--gap 8] [--out qc.json] [--strict]
pymol-if styles
pymol-if scaffold --out DIR
```

`audit` is a pre-flight QC step: it reports native contact clusters on **both**
chains, how the bait clusters relate to the declared regions, and missing names,
domain annotations or confidence values. It warns when the partner side has
more clusters than there are panels, so a bait-side display partition is never
silently read as a partner-side partition. `--strict` exits non-zero on warnings.

## Configuration

A config JSON has five top-level keys (`analysis` is optional):

```json
{
  "structure": "relative/or/absolute/path.pdb",
  "contacts":  "relative/or/absolute/path.tsv",
  "meta":      { "complex_name": "Protein A - Protein B",
                 "bait_name": "Protein A", "partner_name": "Protein B",
                 "confidence": {"iptm": 0.82},
                 "region_annotations": {"R1": "DNA-binding domain"} },
  "style":     { "... StyleConfig fields ..." },
  "analysis":  { "classify_from_atoms": true,
                 "hydrogen_proxy_note": "H-bonds are heavy-atom proxies.",
                 "partner_annotation": true, "pair_table_columns": 3 },
  "regions":   [ { "id": "R1", "label": "Region 1", "lo": 10, "hi": 30,
                   "chain_b": "B", "chain_a": "A", "typed_only": false } ],
  "columns":   { "bait_chain": "bait_chain", "bait_resi": "bait_resi", "...": "..." },
  "kind_aliases": { "salt_bridge": "salt", "...": "..." }
}
```

Relative paths are resolved against the config file directory. `columns` maps
the roles the framework needs to whatever column names your contact table
uses. `kind_aliases` maps your interaction-type strings to the canonical
classes `salt`, `hbond`, `polar_o`, `hydrophobic`, `vdw`, `clash`, `other`
(`polar` is kept as a legacy alias). When `analysis.classify_from_atoms` is
enabled, the class is computed from residue names, atom names and distance
instead of the `kind` column; see `docs/DATA_FORMAT.md`.

See `docs/DATA_FORMAT.md`, `docs/STYLES.md` and, before any manuscript export,
`docs/QC_AND_ANNOTATION.md` — the last one documents the naming, domain,
legend, region-partition and headless-camera pitfalls this release guards
against.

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
| `domain_annotated` | Typed bonds, per-region domain labels, cropped overview |
| `plain_labels` | All contact residues, thin-stroke labels, no bond dashes |
| `enlarged_overview` | Larger overview with automatic crop-to-content |
| `refined_contacts` | Five-class refined bond key, thin labels, cropped overview |
| `partner_annotated` | Refined key plus partner-side residue annotation layout |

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
PYTHONPATH=src python -m pymol_if.cli audit \
  --config examples/demo_config.json --gap 2
PYTHONPATH=src python -m pymol_if.cli render \
  --config examples/demo_config.json --out /tmp/pymol-if-demo --export png
```

## License

MIT — see `LICENSE`.
