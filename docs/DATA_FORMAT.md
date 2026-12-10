# Data format

`pymol-if` accepts any structure format PyMOL can open (`.pdb`, `.cif`, `.pse`,
...) and any delimited contact table. Column roles are mapped in the config, so
your input files do not need to match a fixed schema.

## Contact table

One row per atom pair. The default delimiter is a tab. Required roles:

| Role | Meaning | Example |
|---|---|---|
| `bait_chain` | chain of the residue shown in the primary colour | `B` |
| `bait_resi` | residue number in that chain | `181` |
| `bait_atom` | atom name | `NZ` |
| `partner_chain` | chain of the partner | `A` |
| `partner_resi` | partner residue number | `714` |
| `partner_atom` | partner atom name | `OD1` |
| `distance` | interatomic distance | `2.76` |
| `kind` | interaction type string | `putative_salt_bridge` |

If your columns are named differently, override `columns`, e.g.:

```json
"columns": {
  "bait_chain": "chain_b",
  "bait_resi": "resi_b",
  "bait_atom": "atom_b",
  "partner_chain": "chain_a",
  "partner_resi": "resi_a",
  "partner_atom": "atom_a",
  "distance": "dist",
  "kind": "type"
}
```

## Interaction types

`kind_aliases` maps your strings onto five canonical classes. A row with a
compound annotation such as `putative_polar_contact;putative_salt_bridge` is
assigned the strongest class present.

| Canonical class | Default aliases | Rendered as |
|---|---|---|
| `salt` | `salt`, `salt_bridge`, `putative_salt_bridge` | dashed line |
| `polar` | `polar`, `polar_contact`, `putative_polar_contact` | dashed line |
| `hydrophobic` | `hydrophobic` | dashed line |
| `clash` | `clash`, `clash_only` | dashed line |
| `other` | `other`, `other_heavy_contact` | omitted in typed modes |

Each class takes its colour **only** from `style.<kind>`; the legend swatch is
generated from the same value, so the caption cannot disagree with the drawn
bonds. See `docs/STYLES.md`.

## Regions

Each region selects a residue range on `chain_b`:

```json
{ "id": "R1", "label": "N-terminal region", "lo": 178, "hi": 204,
  "chain_b": "B", "chain_a": "A", "typed_only": false }
```

Set `typed_only: true` (or set the global style field `typed_only: true`) to
restrict a region to pairs with a non-`other` interaction type.

## Metadata

`meta` carries everything the renderer cannot infer: display names, domain
annotations, model confidence and interpretation notes. **Nothing biological is
guessed from the structure** — a wrong domain assignment in the source
annotation will be reproduced faithfully, so supply it explicitly.

```json
"meta": {
  "complex_name": "Protein A - Protein B",
  "bait_name": "Protein B",
  "partner_name": "Protein A",
  "bait_description": "DNA-binding transcription factor",
  "partner_description": "glycosyltransferase",
  "confidence": {"iptm": 0.25, "ptm": 0.68, "ranking_score": 0.45, "pae": 13.0},
  "confidence_cutoff": 0.75,
  "caveat": "",
  "region_annotations": {"R2": "DNA-binding domain / zinc finger 1"},
  "contact_cutoff_note": "",
  "notes": ["Clash and other heavy contacts are excluded from typed panels."]
}
```

- If `confidence.iptm` is below `confidence_cutoff`, the caption automatically
  states that the interface is **putative**.
- `style.title` may contain `{complex_name}`, `{bait_name}` and
  `{partner_name}` placeholders; they are expanded from `meta`.
- `meta.region_annotations` keys are region IDs; values replace the generic
  region label in the magnified-panel caption and are listed in the footer.

## Coordinates

Atom coordinates are read from the loaded PyMOL object. Residue names for
labels come from the same object. No external atom JSON is required.
