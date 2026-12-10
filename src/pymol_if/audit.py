"""Pre-flight audit of a figure configuration and its contact table.

The renderer will happily draw whatever ranges a config declares. This module
reports what the data actually supports, so that presentation choices (e.g.
merging several native contact clusters into one panel) are explicit rather
than silently mistaken for biological segments.

No protein-specific data is embedded here; everything is read from the user's
config and contact table.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Sequence
from collections import Counter


@dataclass
class AuditReport:
    gap: int
    n_contacts: int
    n_typed: int
    kind_counts: Dict[str, int]
    interface_residues: List[int]
    clusters: List[List[int]]
    partner_residues: List[int] = field(default_factory=list)
    partner_clusters: List[List[int]] = field(default_factory=list)
    regions: List[dict] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "gap": self.gap,
            "contacts": self.n_contacts,
            "typed_contacts": self.n_typed,
            "kinds": dict(self.kind_counts),
            "interface_residues": self.interface_residues,
            "native_clusters": [[c[0], c[-1], len(c)] for c in self.clusters],
            "partner_residues": self.partner_residues,
            "partner_clusters": [[c[0], c[-1], len(c)]
                                 for c in self.partner_clusters],
            "regions": self.regions,
            "warnings": self.warnings,
        }

    def text(self) -> str:
        out = [
            f"Contact rows: {self.n_contacts} ({self.n_typed} typed)",
            "Kinds: " + ", ".join(f"{k}={v}" for k, v in sorted(self.kind_counts.items())),
            f"Interface residues: {len(self.interface_residues)}",
            f"Native clusters (max sequence gap {self.gap}): {len(self.clusters)}",
            (f"Partner-side interface residues: {len(self.partner_residues)}, "
             f"native clusters: {len(self.partner_clusters)}"),
        ]
        if self.partner_clusters:
            preview = ", ".join(f"{c[0]}-{c[-1]}"
                                for c in self.partner_clusters[:8])
            out.append(f"  partner clusters: {preview}"
                       + (" ..." if len(self.partner_clusters) > 8 else ""))
        for i, c in enumerate(self.clusters, 1):
            out.append(f"  C{i}: {c[0]}-{c[-1]} ({len(c)} residues)")
        if self.regions:
            out.append("Declared regions:")
            for r in self.regions:
                out.append(f"  {r['id']} {r['lo']}-{r['hi']}: "
                           f"{r['n_contacts']} rows, {r['n_typed']} typed, "
                           f"{len(r['native_clusters'])} native cluster(s)")
        if self.warnings:
            out.append("Warnings:")
            out.extend(f"  - {w}" for w in self.warnings)
        else:
            out.append("Warnings: none")
        return "\n".join(out)


def audit_config(config, gap: int = 8) -> AuditReport:
    """Analyse the contact table and compare declared regions to native clusters."""
    from .data import ContactTable, cluster_region_ids
    analysis = getattr(config, "analysis", None)
    table = ContactTable.read(config.contacts, config.columns, config.kind_aliases,
                              analysis=analysis)
    contacts = table.contacts
    ids = sorted({c.bait_resi for c in contacts})
    clusters = cluster_region_ids(ids, gap)
    pids = sorted({c.partner_resi for c in contacts})
    pclusters = cluster_region_ids(pids, gap)
    kinds = Counter(c.kind for c in contacts)
    report = AuditReport(
        gap=gap,
        n_contacts=len(contacts),
        n_typed=len(table.typed()),
        kind_counts=dict(kinds),
        interface_residues=ids,
        clusters=clusters,
        partner_residues=pids,
        partner_clusters=pclusters,
    )

    for region in config.regions:
        subset = [c for c in contacts if region.lo <= c.bait_resi <= region.hi]
        covered = [c for c in clusters
                   if any(region.lo <= v <= region.hi for v in c)]
        report.regions.append({
            "id": region.id,
            "label": region.label,
            "lo": region.lo,
            "hi": region.hi,
            "n_contacts": len(subset),
            "n_typed": len(table.typed(subset)),
            "n_partner_residues": len({c.partner_resi for c in subset}),
            "native_clusters": [[c[0], c[-1]] for c in covered],
        })
        if len(covered) > 1:
            spans = ", ".join(f"{c[0]}-{c[-1]}" for c in covered)
            report.warnings.append(
                f"{region.id} ({region.lo}-{region.hi}) spans {len(covered)} native "
                f"clusters [{spans}]: this is a presentation merge, not one "
                f"continuous interface segment."
            )
    declared = set()
    for region in config.regions:
        declared.update(v for c in clusters
                        for v in c if region.lo <= v <= region.hi)
    uncovered = [v for v in ids if v not in declared]
    if uncovered:
        report.warnings.append(
            f"{len(uncovered)} interface residue(s) are outside every declared "
            f"region (e.g. {uncovered[:8]}); they will not appear in any panel."
        )

    if config.regions and len(pclusters) > len(config.regions):
        report.warnings.append(
            f"Partner side has {len(pclusters)} native clusters but only "
            f"{len(config.regions)} panel(s) are declared. The panels describe "
            f"the bait chain; do not read them as partner-side segments. Enable "
            f"analysis.partner_annotation to report the partner residues "
            f"engaged in each panel."
        )
    if analysis is not None and analysis.classify_from_atoms:
        missing = ({"bait_resn", "bait_atom", "partner_resn", "partner_atom"}
                   - set(analysis.atom_columns))
        if missing:
            report.warnings.append(
                "classify_from_atoms is enabled but analysis.atom_columns lacks "
                f"{sorted(missing)}; affected rows fall back to 'other'."
            )
        if not analysis.hydrogen_proxy_note:
            report.warnings.append(
                "Geometry classification assigns hydrogen bonds from heavy-atom "
                "proxies; supply analysis.hydrogen_proxy_note so the caption "
                "states this limitation explicitly."
            )

    meta = config.meta
    if not meta.bait_name or not meta.partner_name:
        report.warnings.append(
            "Chain display names (meta.bait_name / meta.partner_name) are not set; "
            "the figure will fall back to generic 'Bait (chain X)' labels."
        )
    if meta.confidence:
        if meta.is_putative() and not meta.caveat:
            report.warnings.append(
                "Low model confidence detected but no explicit caveat was supplied; "
                "the renderer adds 'putative' automatically."
            )
    else:
        report.warnings.append(
            "No model confidence in meta.confidence; low-confidence interfaces "
            "must be labelled explicitly."
        )
    for region in config.regions:
        if region.id not in meta.region_annotations:
            report.warnings.append(
                f"{region.id} has no meta.region_annotations entry; its domain "
                "identity will not be documented in the caption."
            )
    if not contacts:
        report.warnings.append("Contact table is empty.")
    return report


def audit_all(configs: Sequence, gap: int = 8) -> List[AuditReport]:
    return [audit_config(c, gap) for c in configs]
