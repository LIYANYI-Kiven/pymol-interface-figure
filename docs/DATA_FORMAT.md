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

For the chemical-bond audit (`pymol-if check`) the table also needs residue-name
columns `bait_resn` / `partner_resn` (mapped via `analysis.atom_columns`) so the
checker can reconstruct donor/acceptor chemistry. If an atom coordinate JSON is
supplied, distances are recomputed from XYZ rather than trusting `distance`.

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

A class can be assigned in two ways:

1. **From the `kind` column** (default). `kind_aliases` maps your strings onto
   the canonical classes. A compound annotation such as
   `putative_polar_contact;putative_salt_bridge` receives the strongest class
   present.
2. **From geometry** (`analysis.classify_from_atoms: true`). The class is
   computed per atom pair from residue name, atom name, element and distance;
   the `kind` column is then ignored. This is the mode used for refined
   five-class figures.

| Canonical class | Default aliases | Geometry when computed | Rendered as |
|---|---|---|---|
| `salt` | `salt`, `salt_bridge`, `putative_salt_bridge` | opposite-charge side chains ≤4.0 Å | dashed line |
| `hbond` | `hydrogen_bond`, `hbond` | donor–acceptor heavy atoms ≤3.5 Å (proxy), including backbone N/O | dashed line |
| `polar_o` | `polar_other`, `polar_o` | N/O involved ≤4.0 Å, no donor geometry | dashed line |
| `hydrophobic` | `hydrophobic` | apolar C/C or C/S ≤4.5 Å | dashed line |
| `vdw` | `van_der_waals`, `vdw` | d ≤ Σ(vdW radii)+0.4 Å | dashed line |
| `clash` | `clash`, `clash_only` | d<2.0 Å or d<Σr−0.4 Å | excluded from typed panels |
| `other` | `other`, `other_heavy_contact` | remaining ≤5 Å contacts | omitted in typed modes |

`polar` is retained as a legacy alias but should not be used in new configs:
it collapses the chemically distinct hydrogen-bond, other-polar and van der
Waals classes into one ambiguous label.

Single-label assignment follows `clash > salt > hbond > hydrophobic > vdw >
polar_o > other`; when several atom pairs collapse to one residue pair, the
display priority is `salt > hbond > polar_o > hydrophobic > vdw > clash >
other`. A "typed" panel contains `salt`, `hbond`, `polar_o`, `hydrophobic` and
`vdw`; `clash` and `other` are excluded.

Each class takes its colour **only** from `style.<kind>`; the legend swatch is
generated from the same value, so the caption cannot disagree with the drawn
bonds. See `docs/STYLES.md`. Hydrogen bonds are *heavy-atom proxies*: if the
model contains no hydrogens, state this via `analysis.hydrogen_proxy_note`.

**Backbone donors / acceptors.** The default hydrogen-bond donor set contains
the side-chain donors plus the backbone amide `N` of every residue except
`PRO` (proline has no amide proton); the acceptor set contains the side-chain
acceptors plus the backbone carbonyl `O`. Omitting these is the single most
common cause of backbone hydrogen bonds being mislabelled as `vdw` or
`polar_o`. Set `analysis.include_backbone_hbond: false` only to reproduce a
legacy side-chain-only comparison. Residue-specific donors/acceptors can be
added with `analysis.donor_atoms` / `analysis.acceptor_atoms`
(`{"TRP": ["NE1"]}`).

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

## Analysis block

`analysis` is optional; all its fields are inert by default, so existing
three-class configurations render unchanged.

```json
"analysis": {
  "classify_from_atoms": true,
  "atom_columns": {
    "bait_resn": "bait_resn", "bait_atom": "bait_atom",
    "bait_element": "bait_element", "partner_resn": "partner_resn",
    "partner_atom": "partner_atom", "partner_element": "partner_element"
  },
  "thresholds": {
    "salt": 4.0, "hbond": 3.5, "polar_o": 4.0,
    "hydrophobic": 4.5, "vdw_tolerance": 0.4, "clash": 2.0
  },
  "hydrogen_proxy_note": "No hydrogens in the model; hydrogen bonds are heavy-atom proxies.",
  "include_backbone_hbond": true,
  "donor_atoms": {"TRP": ["NE1"]},
  "acceptor_atoms": {},
  "atoms_json": "atoms.json",
  "partner_annotation": true,
  "partner_annotation_label": "Partner residues",
  "partner_annotation_font": 19,
  "pair_table_columns": 3,
  "region_partition_note": "Panels describe the bait chain only; partner residues are listed per panel."
}
```

- `atom_columns` maps the extra residue-name / atom-name / element columns
  needed by the classifier. Element columns are optional; elements are inferred
  from atom names when absent. Charge groups may be overridden with
  `positive_atoms` / `negative_atoms` (e.g. `{"LYS": ["NZ"]}`).
- `thresholds` overrides only the keys supplied; all others keep their
  defaults.
- `partner_annotation` adds a wrapped `Partner residues (n): ...` line beneath
  each panel heading. The partner side is *not* forced into the bait regions.
- `pair_table_columns` (1–4) splits a dense pair list across columns so it does
  not run into the bond key at the bottom of the panel.
- `hydrogen_proxy_note` and `region_partition_note` are emitted verbatim into
  the footer caption; `audit` warns when geometry classification is enabled
  without the former.
- `include_backbone_hbond` (default `true`) controls the backbone N/O donation
  described above; `donor_atoms` / `acceptor_atoms` add or override
  residue-specific entries.
- `atoms_json` is used **only** by `pymol-if check`: it points to a JSON list of
  atoms (`chain`, `resi`, `resn`, `name`, `xyz`) so the checker can recompute a
  distance from coordinates. It is not needed for rendering.

## Coordinates

Atom coordinates are read from the loaded PyMOL object. Residue names for
labels come from the same object. No external atom JSON is required for drawing.

## Chemical-bond audit (`pymol-if check`)

`check` is a post-hoc, independent label audit. It re-derives the class of each
contact row from residue/atom names plus distance and compares it with the
supplied `kind` label, reporting:

| Category | Meaning |
|---|---|
| `backbone_hbond_mislabelled` | backbone N/O hydrogen bond labelled `vdw`/`polar_o`/`other` |
| `hbond_missing` | other donor–acceptor pair not labelled `hbond` |
| `hbond_invalid` | labelled `hbond` but no valid donor–acceptor geometry |
| `salt_invalid` | labelled `salt` but charges or distance do not support it |
| `hydrophobic_invalid` | labelled `hydrophobic` but atoms are not apolar |
| `label_mismatch` | any other disagreement |

```bash
pymol-if check --config CONFIG.json [--atoms ATOMS.json]
               [--boundary-tolerance 0.01] [--out qc.json] [--strict]
```

- Without `--atoms`, the audit uses the rounded `distance` column. A contact
  within `--boundary-tolerance` of a cutoff is downgraded to a **warning** so
  three-decimal rounding (e.g. 3.5003 → 3.500 Å) is not reported as an error.
- With `--atoms` (or `analysis.atoms_json`), distances come from XYZ. Use this
  for the authoritative audit.
- `--strict` exits with status 1 if any error is present, suitable for CI.
- `examples/demo_audit_config.json` + `examples/demo_data/demo_audit_contacts.tsv`
  form a synthetic demo with one deliberate backbone mislabel; `check` flags
  exactly that row.
