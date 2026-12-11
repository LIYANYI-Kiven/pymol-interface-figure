# QC and annotation guide

This document records the failure modes found while applying the framework to
an AlphaFold complex with a saved PyMOL session, and the guardrails added in
v0.2.0 and v0.3.0. They are **workflow** problems, not rendering-parameter
problems: the
figure can look perfect while being scientifically mislabelled.

## Failure modes and countermeasures

| Failure observed | Consequence | Framework guardrail |
|---|---|---|
| An internal project codename was used as the protein name on the figure | Unusable in a manuscript | `meta.bait_name` / `meta.partner_name`, expanded into panel captions, legends, pair tables, title and SVG metadata |
| A DNA-binding domain was labelled with the wrong transcription-factor family | Incorrect biology in the caption | `meta.region_annotations` must be supplied per region; `audit` warns when absent. The framework never infers domains |
| The caption described a bond colour that differed from the drawn dashes | Legend did not match figure | `legend_items()` derives swatches from `style.bond_colour(kind)`; no colour word is hardcoded in the caption |
| The red/polar bond class was drawn but never explained in the legend | Reader cannot interpret the figure | `style.legend_bonds` controls which classes are documented; `legend_labels` supplies their names |
| Several native contact clusters were merged into fewer display panels without saying so | Presentation choice mistaken for biology | `pymol-if audit` compares declared regions with clusters detected from the contact table and reports merges |
| Interface residues outside all declared panels were silently dropped | Incomplete interface | `audit` reports residues outside every declared region |
| `cmd.zoom()` had no effect on a saved PSE in headless `-cq` mode | Overview too small; camera appeared locked | `overview_auto_crop` / `overview_crop` crop the render and remap dashed-box coordinates |
| Opaque white label boxes hid a dense interface | Sticks obscured | `label_style: stroked`, `label_stroke_width`, smaller `font_label` |
| Low model confidence (e.g. ipTM 0.25) not stated | Putative model presented as fact | `meta.confidence` + `confidence_cutoff` automatically append "putative" to the caption; `audit` warns when confidence is missing |
| A generic "polar contact" label lumped together salt bridges, H-bonds and apolar contacts | Chemically distinct interactions conflated | Seven mutually exclusive geometry classes with configurable thresholds; `analysis.hydrogen_proxy_note` states the heavy-atom limitation |
| Backbone amide N / carbonyl O omitted from the donor–acceptor set | Backbone hydrogen bonds silently labelled `vdw` or `polar_o` | Backbone N/O included by default (`include_backbone_hbond`); `pymol-if check` audits labels and reports `backbone_hbond_mislabelled` |
| A TSV distance rounded to three decimals crossed a 3.5 Å cutoff | False pass/fail at the hydrogen-bond boundary | `pymol-if check --atoms` recomputes distance from XYZ; `--boundary-tolerance` downgrades cutoff-adjacent rounding to a warning |
| Bait-side panels were read as if the partner also had exactly four regions | False biological claim | `audit` reports partner-side native clusters and warns when they outnumber the panels; `analysis.partner_annotation` lists the partner residues per panel |
| A dense pair list ran into the fixed bottom legend | Unreadable panel | `analysis.pair_table_columns` splits the list; the in-panel key wraps and the list stops above it |

## Pre-flight audit

```bash
pymol-if audit --config config.json --gap 8 --out qc/audit.json
pymol-if audit --config config.json --gap 8 --strict   # CI: fail on warnings
```

`--gap` is the maximum residue-number spacing allowed inside one native
cluster. Use the same criterion you used to define the contact table (8 was
appropriate for the case that motivated this check; 2 is a stricter default).

The report contains:

- contact-row count, typed count and kind distribution;
- all interface residue IDs on both chains;
- native clusters on both chains as `[first, last, n]`;
- for each declared region: contact rows, typed rows, partner-residue count
  and how many bait-side native clusters it covers;
- warnings.

Interpreting the warnings:

- `spans N native clusters` — the panel is a deliberate merge. This is acceptable
  if documented in `meta.notes` / the figure caption, but it must not be
  described as one continuous interface segment.
- `outside every declared region` — those residues will not be shown. Either
  add a panel or state explicitly that they are treated as minor contacts.
- `no meta.region_annotations entry` — the domain identity is not recorded.
- `Partner side has N native clusters but only M panel(s)` — the panels are a
  **bait-side** presentation choice. Do not describe the partner as having the
  same number of segments; enable `analysis.partner_annotation` instead.
- `classify_from_atoms is enabled but analysis.atom_columns lacks ...` — the
  affected rows fall back to `other`; check your column mapping.
- `Low model confidence ...` — supply `meta.caveat` or accept the automatic
  "putative" wording.

## Naming and domain annotation

Never put an internal codename or an inferred domain family into a style
preset. Put it in `meta` next to the data it describes:

```json
"meta": {
  "complex_name": "Protein X - Protein Y",
  "bait_name": "Protein X",
  "partner_name": "Protein Y",
  "bait_description": "SBP-domain transcription factor",
  "region_annotations": {
    "R2": "DNA-binding domain / zinc finger 1",
    "R3": "DNA-binding domain / zinc finger 2"
  }
}
```

If a domain call is based on sequence motifs, record the motifs and residue
numbers in `meta.notes` so the reader can verify it. The framework will render
the text you give it; it cannot detect a biologically wrong label.

## Hydrogen-bond proxies and the refined taxonomy

Most predicted and many experimental models contain no hydrogens. A hydrogen
bond can then only be reported as a **heavy-atom donor–acceptor proximity**
(≤3.5 Å by default), never as a D–H···A geometry. When
`analysis.classify_from_atoms` is enabled:

- one mutually exclusive label is assigned per atom pair;
- assignment order: clash → salt → H-bond → hydrophobic → van der Waals →
  other polar → other;
- display order (which colour wins for a residue pair): salt → H-bond → other
  polar → hydrophobic → van der Waals → clash → other;
- `clash` and `other` are excluded from typed panels;
- `analysis.hydrogen_proxy_note` must state the limitation in the caption, and
  `analysis.region_partition_note` should describe any display merge.

Do not write "D–H···A" or "hydrogen bond confirmed" in a caption derived from a
hydrogen-less model.

### Backbone donors and the independent bond check

The donor/acceptor sets include the **backbone amide N of every residue except
PRO** and the **backbone carbonyl O**, in addition to the side-chain atoms.
A side-chain-only classifier misses backbone hydrogen bonds and relegates them
to `vdw` or `polar_o` — a systematic error that is invisible when the same
classifier audits its own output.

`pymol-if check` is deliberately independent: it re-derives each class from
residue/atom names and distance and reports disagreements. It catches:

- `backbone_hbond_mislabelled` — a backbone N/O hydrogen bond sitting in
  `vdw`/`polar_o`/`other`;
- `hbond_invalid`, `salt_invalid`, `hydrophobic_invalid` — a label whose
  chemistry or distance does not support it;
- `hbond_missing`, `label_mismatch` — other inconsistencies.

```bash
pymol-if check --config config.json --strict                 # table distances
pymol-if check --config config.json --atoms atoms.json --strict  # raw XYZ distances
pymol-if check --config config.json --boundary-tolerance 0.01     # rounding-tolerant
```

For the authoritative audit supply `--atoms` (or `analysis.atoms_json`) so
distances come from coordinates. The rounded TSV value is a known trap:
3.5003 Å becomes 3.500 Å at three decimals and appears to cross the 3.5 Å
cutoff. If you must use the rounded table, set `--boundary-tolerance` so a
cutoff-adjacent disagreement is a warning instead of a hard error. Set
`analysis.include_backbone_hbond: false` only when reproducing a legacy
side-chain-only result.

The synthetic demo `examples/demo_audit_config.json` contains one deliberate
backbone mislabel; `check --strict` exits non-zero and names that row.

## Legend and caption consistency

The bond legend is generated from `style.legend_bonds`. Each entry's label
comes from `style.legend_labels` (or a neutral default) and its swatch from
`style.bond_colour(kind)`, the same function used for the dashed bonds. If you
recolor `polar` to red, set:

```json
"style": {
  "polar": "#D32F2F",
  "legend_labels": {"polar": "Polar contact (red)"}
}
```

There is no separate "caption colour" field by design.

## Region partition vs native clusters

A display region is a **presentation unit**; a native cluster is what the
contact data supports. When one panel covers several clusters, say so in the
caption, e.g.:

```json
"notes": [
  "R2 and R3 are display merges of adjacent contact clusters; they are not
   continuous segments."
]
```

Use `audit` before every re-render to keep this distinction visible.

## Headless camera lock

A `.pse` can store a camera view. In headless PyMOL (`pymol -cq`),
`cmd.zoom()` may then be a no-op: the view matrix does not change and the
overview stays small. Two reliable options:

1. `overview_auto_crop: true` — detect the non-background pixel extent after
   rendering, crop with `overview_crop_margin`, then Lanczos-resample to the
   original size.
2. `overview_crop: [x0, y0, x1, y1]` — explicit normalised crop when you need
   exact control.

Both apply the same affine transform to the dashed region boxes, so leader
lines remain attached. Increasing `overview_wh` is complementary: it improves
resolution but does not change how much of the canvas the molecule fills.

## Release checklist

Before exporting a figure intended for a manuscript:

1. `pymol-if audit --config ... --gap ...` — read every warning.
2. `pymol-if check --config ... --atoms atoms.json --strict` — zero label errors;
   if no coordinate dump exists, use `--boundary-tolerance` and read warnings.
3. Confirm both chain display names are the real protein names.
4. Confirm each region's domain annotation against sequence/motif evidence.
5. Confirm every drawn bond class appears in the legend with the right colour.
6. Confirm low-confidence models are labelled putative.
7. If geometry classification is on, confirm the caption states that H-bonds
   are heavy-atom proxies and that thresholds match the intended analysis.
8. Confirm the partner-side cluster count is reported and that the panels are
   not described as partner-side segments.
9. Inspect the footer and every panel at full resolution; captions grow with
   the number of metadata lines and dense pair lists may need
   `pair_table_columns: 3`.
