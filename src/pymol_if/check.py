"""Independent chemical-bond label audit.

This module re-derives the interaction class of every atom pair from residue /
atom names and a **distance measured from original coordinates**, then compares
it against the label supplied in a contact table. It is a post-hoc QC gate,
not a renderer: it never modifies the input table.

Why a separate checker is needed
--------------------------------
A classifier and its audit must not share the same blind spot. Two failure
modes motivated this module:

1. **Omitted backbone donors/acceptors.** A side-chain-only hydrogen-bond set
   labels backbone amide N / carbonyl O contacts as ``vdw`` or ``polar_o``.
   The reference classifier here always includes backbone N/O (Pro excluded),
   so these are reported as ``backbone_hbond_mislabelled``.
2. **Distance rounding.** A TSV rounded to three decimals turns 3.5003 A into
   3.500 A and can flip a label at a 3.5 A cutoff. When an atom coordinate
   table is supplied, distances are recomputed from XYZ; otherwise a
   ``boundary_tolerance`` downgrades threshold-adjacent disagreements to
   warnings instead of errors.

No protein names, residue numbers or chain identities are embedded here; all
column roles and chemistry groups are supplied by the caller / config.
"""
from __future__ import annotations
from dataclasses import dataclass, field
from typing import Dict, List, Mapping, Optional, Sequence, Tuple
import json
import os

from .classify import (
    ACCEPTOR_ATOMS, DONOR_ATOMS, NEGATIVE_ATOMS, POSITIVE_ATOMS,
    classify_atom_pair, thresholds_from, is_donor, is_acceptor,
)

#: Issue categories that make the audit fail (``--strict``).
ERROR_CATEGORIES = frozenset({
    "backbone_hbond_mislabelled", "hbond_missing", "hbond_invalid",
    "salt_invalid", "hydrophobic_invalid", "label_mismatch",
})


@dataclass
class BondIssue:
    """A single disagreement between a supplied label and the audit result."""
    row: int
    bait: str
    partner: str
    distance: float            # distance used for the audit (raw if available)
    assigned: str
    expected: str
    category: str
    reason: str
    severity: str = "error"    # 'error' | 'warning'

    def to_dict(self) -> dict:
        return {
            "row": self.row, "bait": self.bait, "partner": self.partner,
            "distance": round(self.distance, 4),
            "assigned": self.assigned, "expected": self.expected,
            "category": self.category, "reason": self.reason,
            "severity": self.severity,
        }


@dataclass
class BondCheckReport:
    n_checked: int = 0
    issues: List[BondIssue] = field(default_factory=list)
    categories_checked: List[str] = field(default_factory=list)
    used_raw_coordinates: bool = False
    boundary_tolerance: float = 0.0

    @property
    def errors(self) -> List[BondIssue]:
        return [i for i in self.issues if i.severity == "error"]

    @property
    def warnings(self) -> List[BondIssue]:
        return [i for i in self.issues if i.severity == "warning"]

    @property
    def ok(self) -> bool:
        return not self.errors

    def counts(self) -> Dict[str, int]:
        out: Dict[str, int] = {}
        for i in self.issues:
            out[i.category] = out.get(i.category, 0) + 1
        return dict(sorted(out.items()))

    def to_dict(self) -> dict:
        return {
            "pass": self.ok,
            "n_checked": self.n_checked,
            "n_errors": len(self.errors),
            "n_warnings": len(self.warnings),
            "used_raw_coordinates": self.used_raw_coordinates,
            "boundary_tolerance": self.boundary_tolerance,
            "categories_checked": self.categories_checked,
            "issue_counts": self.counts(),
            "issues": [i.to_dict() for i in self.issues],
        }

    def text(self) -> str:
        lines = [
            "Chemical-bond label audit",
            f"  pairs checked     : {self.n_checked}",
            f"  distance source   : {'original XYZ (raw)' if self.used_raw_coordinates else 'table (rounded)'}",
            f"  boundary tolerance: +/- {self.boundary_tolerance:.4f} A",
            f"  errors / warnings : {len(self.errors)} / {len(self.warnings)}",
            f"  result            : {'PASS' if self.ok else 'FAIL'}",
        ]
        if self.issues:
            lines.append("  issues by category:")
            for cat, n in self.counts().items():
                lines.append(f"    {cat}: {n}")
            lines.append("  first issues:")
            for i in self.issues[:12]:
                lines.append(
                    f"    [{i.severity}] row {i.row} {i.bait} - {i.partner} "
                    f"{i.distance:.3f} A : {i.assigned} -> {i.expected} "
                    f"({i.category})"
                )
            if len(self.issues) > 12:
                lines.append(f"    ... and {len(self.issues) - 12} more")
        return "\n".join(lines)


def load_atom_coordinates(path: str,
                          key: str = "chain|resi|name") -> Dict[Tuple[str, int, str], List[float]]:
    """Load an atom JSON dump into a (chain, resi, atom_name) -> xyz lookup.

    The JSON may be a bare list of atom dicts or a dict with an ``atoms`` key.
    Residue numbers are parsed from strings such as ``'123A'`` by dropping the
    trailing insertion code.
    """
    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    atoms = data.get("atoms", data) if isinstance(data, dict) else data
    out: Dict[Tuple[str, int, str], List[float]] = {}
    for a in atoms:
        try:
            resi = int(str(a["resi"]).rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ"))
            key_t = (str(a.get("chain", "")), resi, str(a["name"]).upper())
            out[key_t] = [float(v) for v in a["xyz"]]
        except (KeyError, TypeError, ValueError):
            continue
    return out


def _dist_from_coords(lookup, bait_chain, bait_resi, bait_atom,
                      partner_chain, partner_resi, partner_atom):
    a = lookup.get((bait_chain, int(bait_resi), str(bait_atom).upper()))
    b = lookup.get((partner_chain, int(partner_resi), str(partner_atom).upper()))
    if a is None or b is None or len(a) != 3 or len(b) != 3:
        return None
    return sum((x - y) ** 2 for x, y in zip(a, b)) ** 0.5


def _atom(resn, name):
    return {"resn": str(resn), "name": str(name)}


def _reason(category: str, assigned: str, expected: str,
            a: Mapping[str, object], b: Mapping[str, object]) -> str:
    if category == "backbone_hbond_mislabelled":
        who = []
        if is_donor(a) and _atom_key_name(a) == "N":
            who.append("bait backbone N donor")
        if is_acceptor(a) and _atom_key_name(a) == "O":
            who.append("bait backbone O acceptor")
        if is_donor(b) and _atom_key_name(b) == "N":
            who.append("partner backbone N donor")
        if is_acceptor(b) and _atom_key_name(b) == "O":
            who.append("partner backbone O acceptor")
        return "backbone hydrogen bond omitted: " + " + ".join(who or ["backbone N/O"])
    return f"assigned '{assigned}' but geometry/chemistry requires '{expected}'"


def _atom_key_name(atom: Mapping[str, object]) -> str:
    return str(atom.get("name") or atom.get("atom") or "").strip().upper()


def _categorise(assigned: str, expected: str,
                a: Mapping[str, object], b: Mapping[str, object]) -> str:
    if expected == "hbond" and assigned in ("vdw", "polar_o", "other", "polar"):
        if ((_atom_key_name(a) in ("N", "O") or _atom_key_name(b) in ("N", "O"))):
            return "backbone_hbond_mislabelled"
        return "hbond_missing"
    if assigned == "hbond" and expected != "hbond":
        return "hbond_invalid"
    if assigned == "salt" and expected != "salt":
        return "salt_invalid"
    if assigned == "hydrophobic" and expected != "hydrophobic":
        return "hydrophobic_invalid"
    return "label_mismatch"


def check_contacts(atom_rows: Sequence[Mapping[str, object]],
                   columns: Mapping[str, str],
                   aliases: Mapping[str, str],
                   thresholds: Optional[Mapping[str, float]] = None,
                   include_backbone: bool = True,
                   coordinate_lookup: Optional[Mapping[Tuple[str, int, str], List[float]]] = None,
                   boundary_tolerance: float = 0.0,
                   positive: Optional[Mapping[str, Sequence[str]]] = None,
                   negative: Optional[Mapping[str, Sequence[str]]] = None,
                   donor_atoms: Optional[Sequence[Tuple[str, str]]] = None,
                   acceptor_atoms: Optional[Sequence[Tuple[str, str]]] = None
                   ) -> BondCheckReport:
    """Audit every row of ``atom_rows`` and return a :class:`BondCheckReport`.

    ``columns`` maps canonical roles (``bait_resi``, ``bait_atom``,
    ``bait_resn``, ``kind`` ...) to actual TSV column names; ``aliases`` maps
    supplied label strings to canonical classes. ``atom_rows`` is the raw row
    list so residue / atom names remain available. When ``coordinate_lookup``
    is given, distances are recomputed from XYZ and rounding cannot cause a
    false positive.
    """
    th = thresholds_from(thresholds)
    report = BondCheckReport(
        used_raw_coordinates=coordinate_lookup is not None,
        boundary_tolerance=float(boundary_tolerance),
        categories_checked=["salt", "hbond", "hydrophobic", "vdw", "polar_o", "clash"],
    )

    def normalise(raw: str) -> str:
        best = aliases.get(str(raw).strip(), "other")
        for tok in str(raw).split(";"):
            tok = tok.strip()
            cand = aliases.get(tok)
            if cand is None:
                continue
            rank = {"salt": 0, "hbond": 1, "polar_o": 2,
                    "hydrophobic": 3, "vdw": 4, "clash": 5, "other": 6}
            if rank.get(cand, 9) < rank.get(best, 9):
                best = cand
        return best

    for idx, row in enumerate(atom_rows, start=2):  # 1-based + header
        try:
            bait_resi = row[columns["bait_resi"]]
            partner_resi = row[columns["partner_resi"]]
            d_table = float(row[columns["distance"]])
        except (KeyError, TypeError, ValueError):
            continue
        bait_chain = str(row.get(columns.get("bait_chain", "bait_chain"), "") or "")
        partner_chain = str(row.get(columns.get("partner_chain", "partner_chain"), "") or "")
        bait_atom = str(row.get(columns.get("bait_atom", "bait_atom"), "") or "")
        partner_atom = str(row.get(columns.get("partner_atom", "partner_atom"), "") or "")
        bait_resn = str(row.get(columns.get("bait_resn", "bait_resn"), "") or "")
        partner_resn = str(row.get(columns.get("partner_resn", "partner_resn"), "") or "")

        # Distance: prefer original coordinates.
        d = d_table
        if coordinate_lookup is not None:
            raw = _dist_from_coords(coordinate_lookup, bait_chain, bait_resi, bait_atom,
                                    partner_chain, partner_resi, partner_atom)
            if raw is not None:
                d = raw

        a = _atom(bait_resn, bait_atom)
        b = _atom(partner_resn, partner_atom)
        expected = classify_atom_pair(
            a, b, d, th,
            positive, negative, donor_atoms, acceptor_atoms, include_backbone,
        )
        assigned = normalise(row.get(columns.get("kind", "kind"), ""))
        report.n_checked += 1
        if assigned == expected:
            continue

        cat = _categorise(assigned, expected, a, b)
        severity = "error"
        # A disagreement that sits within tolerance of a cutoff on every
        # relevant boundary is only a rounding warning, not a hard error.
        if coordinate_lookup is None and boundary_tolerance > 0:
            cutoffs = (th["salt"], th["hbond"], th["hydrophobic"],
                       th["polar_o"], th["clash"])
            if any(abs(d - c) <= boundary_tolerance for c in cutoffs):
                severity = "warning"
        report.issues.append(BondIssue(
            row=idx,
            bait=f"{bait_resn}{bait_resi}:{bait_atom}",
            partner=f"{partner_resn}{partner_resi}:{partner_atom}",
            distance=d, assigned=assigned, expected=expected,
            category=cat, reason=_reason(cat, assigned, expected, a, b),
            severity=severity,
        ))
    return report


def check_from_config(config, atoms_json: Optional[str] = None,
                      boundary_tolerance: float = 0.0) -> BondCheckReport:
    """Convenience wrapper: build an audit from a :class:`FigureConfig`.

    ``atoms_json`` may be given in ``analysis.atoms_json`` instead. The contact
    table must carry residue-name / atom-name columns for both chains (see
    ``analysis.atom_columns``); the ``kind`` column holds the assigned label.
    """
    import csv
    with open(config.contacts, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    analysis = config.analysis
    acols = dict(analysis.atom_columns)
    # Map atom-name columns onto the canonical bait_atom / partner_atom roles
    # expected by the checker; residue-name columns use the '*_resn' key.
    colmap = dict(config.columns)
    colmap["bait_atom"] = acols["bait_atom"]
    colmap["partner_atom"] = acols["partner_atom"]
    colmap["bait_resn"] = acols["bait_resn"]
    colmap["partner_resn"] = acols["partner_resn"]

    lookup = None
    atoms_path = atoms_json or getattr(analysis, "atoms_json", "")
    if atoms_path:
        lookup = load_atom_coordinates(atoms_path)

    def pairs(mapping):
        return [(resn, atom) for resn, atoms in (mapping or {}).items()
                for atom in atoms]

    return check_contacts(
        rows, colmap, config.kind_aliases,
        analysis.thresholds, getattr(analysis, "include_backbone_hbond", True),
        lookup, boundary_tolerance,
        analysis.positive_atoms or None, analysis.negative_atoms or None,
        pairs(analysis.donor_atoms) or None,
        pairs(analysis.acceptor_atoms) or None,
    )
