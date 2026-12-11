# Changelog

All notable changes to `pymol-interface-figure` are documented here. The format
follows Keep a Changelog; versions follow semantic versioning. Dates use
ISO 8601.

## [0.3.1] — 2026-12-11

### Added — chemical-bond check

- **`pymol-if check` command** (`src/pymol_if/check.py`): an independent,
  post-hoc audit of interaction labels. It re-derives every contact class from
  residue/atom names plus distance and compares it with the assigned `kind`,
  so a classifier cannot audit its own blind spot.
  - Detects `backbone_hbond_mislabelled`, `hbond_missing`, `hbond_invalid`,
    `salt_invalid`, `hydrophobic_invalid` and `label_mismatch`.
  - `--strict` exits non-zero on any error (CI-ready); `--out` writes a JSON
    report with per-row issues and category counts.
  - `--atoms ATOMS.json` (or `analysis.atoms_json`) recomputes distances from
    original XYZ, eliminating three-decimal TSV rounding artifacts at cutoffs
    (e.g. 3.5003 Å → 3.500 Å falsely crossing the 3.5 Å hydrogen-bond limit).
  - `--boundary-tolerance` downgrades cutoff-adjacent disagreements to warnings
    when only rounded distances are available.
- `BondIssue`, `BondCheckReport`, `check_contacts`, `check_from_config`
  exported from the package root.
- Synthetic audit demo (`examples/demo_audit_config.json`,
  `examples/demo_data/demo_audit_contacts.tsv`) with one deliberate backbone
  mislabel, so `check --strict` demonstrably fails and names the row.
- `docs/DATA_FORMAT.md`: chemical-bond audit section with the issue-category
  table and the check CLI.
- `docs/QC_AND_ANNOTATION.md`: backbone-donor failure mode, the independent
  check workflow, and a new step 2 in the release checklist.

### Fixed — backbone hydrogen bonds

- `src/pymol_if/classify.py`: hydrogen-bond donors now include the **backbone
  amide N of every residue except PRO**, and acceptors include the **backbone
  carbonyl O**, in addition to the side-chain atoms. Previously a side-chain-
  only set systematically labelled backbone hydrogen bonds as `vdw` or
  `polar_o`; real-case audits of two complexes found dozens of such pairs in
  each. (No project data is bundled — that analysis stayed in the private
  working repositories.)
- New helpers `is_donor()` / `is_acceptor()` with an `include_backbone` switch;
  `classify_atom_pair()` / `classify_rows()` accept optional `donor_atoms`,
  `acceptor_atoms` and `include_backbone` parameters.
- `AnalysisConfig` gains `include_backbone_hbond` (default `true`),
  `donor_atoms`, `acceptor_atoms` and `atoms_json`; all are inert for existing
  configs. `data.py` passes the new chemistry groups into the classifier.

### Tests

- 40 unit tests (up from 31): 9 new tests cover backbone donor/acceptor logic,
  reclassification, mislabel detection, legacy (`include_backbone=False`)
  behaviour, correct-label pass, boundary tolerance, raw-coordinate override,
  config-driven demo and report serialisation. All pass.

## [0.3.0] — 2026-12-10

### Added

- `src/pymol_if/classify.py`: seven mutually exclusive geometry classes with
  configurable thresholds and chemistry groups; `AnalysisConfig` with
  `classify_from_atoms`, `region_partition_note`, partner annotation and
  configurable pair-table columns.
- `audit` reports partner-side native clusters and warns when bait panels are
  mistaken for partner partitions; captions/legends generated from style
  colours; two new style presets (`refined_contacts`, `partner_annotated`).

## [0.2.0] — 2026-12-10

### Added

- `MetaConfig` for display names, domain annotations and confidence;
  `legend_items()` for self-consistent legends; `pymol-if audit`;
  headless-safe crop-to-content overview; `label_style=stroked`. Three new
  style presets (10 total) and `docs/QC_AND_ANNOTATION.md`.

## [0.1.0] — 2026-12-09

### Added

- Initial data-free framework: generic config/data/geometry/pipeline modules,
  `render` / `styles` / `scaffold` CLI, seven style presets, synthetic demo and
  documentation.
