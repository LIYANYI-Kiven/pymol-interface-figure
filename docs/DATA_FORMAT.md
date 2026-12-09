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
| `salt` | `salt`, `salt_bridge`, `putative_salt_bridge` | gold dashed line |
| `polar` | `polar`, `polar_contact`, `putative_polar_contact` | magenta dashed line |
| `hydrophobic` | `hydrophobic` | orange dashed line |
| `clash` | `clash`, `clash_only` | red dashed line |
| `other` | `other`, `other_heavy_contact` | grey / omitted in typed modes |

## Regions

Each region selects a residue range on `chain_b`:

```json
{ "id": "R1", "label": "N-terminal region", "lo": 178, "hi": 204,
  "chain_b": "B", "chain_a": "A", "typed_only": false }
```

Set `typed_only: true` (or set the global style field `typed_only: true`) to
restrict a region to pairs with a non-`other` interaction type.

## Coordinates

Atom coordinates are read from the loaded PyMOL object. Residue names for
labels come from the same object. No external atom JSON is required.
