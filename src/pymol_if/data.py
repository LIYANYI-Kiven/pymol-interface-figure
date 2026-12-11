"""Generic contact-table and atom-index readers.

No column names, residue numbers or chain identities are hardcoded: all column
roles are supplied through :class:`~pymol_if.config.FigureConfig.columns`.
"""
from __future__ import annotations
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Tuple
import csv
import json
import os

import numpy as np
from scipy.spatial import cKDTree

from .classify import KIND_RANK, TYPED_KINDS


@dataclass(frozen=True)
class Contact:
    bait_resi: int
    bait_atom: str
    partner_resi: int
    partner_atom: str
    distance: float
    # one of salt/hbond/polar_o/hydrophobic/vdw/clash/other (or legacy 'polar')
    kind: str

    @property
    def pair(self) -> Tuple[int, int]:
        return (self.bait_resi, self.partner_resi)


class ContactTable:
    def __init__(self, contacts: Sequence[Contact]):
        self.contacts = list(contacts)

    @classmethod
    def read(cls, path: str, columns: Dict[str, str],
             aliases: Dict[str, str], delimiter: str = "\t",
             analysis=None) -> "ContactTable":
        """Read a contact table.

        With ``analysis.classify_from_atoms`` enabled, the interaction class is
        derived from residue/atom names and distance instead of the ``kind``
        column; the class column is then ignored. Without it, behaviour is the
        original five-class alias mapping.
        """
        out: List[Contact] = []
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh, delimiter=delimiter))
        classified = None
        if analysis is not None and getattr(analysis, "classify_from_atoms", False):
            from .classify import classify_rows
            acols = dict(analysis.atom_columns)
            acols.setdefault("distance", columns["distance"])

            def pairs(mapping):
                return [(resn, atom) for resn, atoms in (mapping or {}).items()
                        for atom in atoms]

            classified = classify_rows(
                rows, acols, analysis.thresholds,
                analysis.positive_atoms or None,
                analysis.negative_atoms or None,
                pairs(analysis.donor_atoms) or None,
                pairs(analysis.acceptor_atoms) or None,
                getattr(analysis, "include_backbone_hbond", True),
            )
        for i, row in enumerate(rows):
            try:
                raw_kind = row[columns["kind"]]
                if classified is not None:
                    kind = classified[i]
                else:
                    kind = aliases.get(raw_kind, "other")
                    # A row may carry several ';' separated annotations; give
                    # the strongest canonical type precedence.
                    for token in raw_kind.split(";"):
                        token = token.strip()
                        if token in aliases:
                            cand = aliases[token]
                            if _rank(cand) < _rank(kind):
                                kind = cand
                out.append(Contact(
                    bait_resi=int(row[columns["bait_resi"]]),
                    bait_atom=row[columns["bait_atom"]],
                    partner_resi=int(row[columns["partner_resi"]]),
                    partner_atom=row[columns["partner_atom"]],
                    distance=float(row[columns["distance"]]),
                    kind=kind,
                ))
            except (KeyError, ValueError):
                continue
        return cls(out)

    def within(self, lo: int, hi: int) -> List[Contact]:
        return [c for c in self.contacts if lo <= c.bait_resi <= hi]

    def typed(self, contacts: Optional[Iterable[Contact]] = None) -> List[Contact]:
        src = self.contacts if contacts is None else contacts
        return [c for c in src if c.kind in TYPED_KINDS or c.kind == "polar"]

    def best_per_pair(self, contacts: Optional[Iterable[Contact]] = None,
                      rank: Optional[Dict[str, int]] = None) -> List[Contact]:
        """Collapse atom rows to one representative per residue pair."""
        rank = rank or dict(KIND_RANK, polar=1)
        src = self.contacts if contacts is None else contacts
        best: Dict[Tuple[int, int], Tuple[Tuple[int, float], Contact]] = {}
        for c in src:
            key = c.pair
            score = (rank.get(c.kind, 9), c.distance)
            if key not in best or score < best[key][0]:
                best[key] = (score, c)
        return sorted((v[1] for v in best.values()),
                      key=lambda c: (rank.get(c.kind, 9), c.distance))

    def __len__(self) -> int:
        return len(self.contacts)


def _rank(kind: str) -> int:
    if kind == "polar":          # legacy alias, ranked like hbond
        return 1
    return KIND_RANK.get(kind, 9)


class AtomIndex:
    """Minimal atom store, normally built from PyMOL's model or a JSON dump."""

    def __init__(self, atoms: Sequence[dict]):
        self.atoms = list(atoms)
        self.names: Dict[str, Dict[int, str]] = {}
        for a in self.atoms:
            ch = str(a.get("chain", ""))
            self.names.setdefault(ch, {})[int(a["resi"])] = str(a.get("resn", ""))

    @classmethod
    def read_json(cls, path: str) -> "AtomIndex":
        with open(path, encoding="utf-8") as fh:
            return cls(json.load(fh))

    @classmethod
    def from_pymol(cls, cmd, selection: str = "not elem H") -> "AtomIndex":
        model = cmd.get_model(selection)
        atoms = []
        for a in model.atom:
            atoms.append({
                "chain": a.chain,
                "resi": int(str(a.resi).split("A")[0]),
                "resn": a.resn,
                "name": a.name,
                "element": getattr(a, "elem", getattr(a, "element", "")),
                "xyz": list(a.coord),
            })
        return cls(atoms)

    def resname(self, chain: str, resi: int) -> str:
        return self.names.get(chain, {}).get(resi, "")

    def contacts_by_distance(self, bait_chain: str, partner_chain: str,
                             cutoff: float = 5.0,
                             include_hydrogen: bool = False) -> List[Contact]:
        """Compute generic interchain heavy-atom contacts from coordinates."""
        bait = [a for a in self.atoms
                if a["chain"] == bait_chain
                and (include_hydrogen or a.get("element") not in ("H", "D"))]
        partner = [a for a in self.atoms
                   if a["chain"] == partner_chain
                   and (include_hydrogen or a.get("element") not in ("H", "D"))]
        if not bait or not partner:
            return []
        xyz = np.array([a["xyz"] for a in partner], dtype=float)
        tree = cKDTree(xyz)
        seen: Dict[Tuple[int, int], float] = {}
        for a in bait:
            for j in tree.query_ball_point(a["xyz"], cutoff):
                d = float(np.linalg.norm(np.array(a["xyz"]) - xyz[j]))
                if d <= cutoff:
                    b = partner[j]
                    key = (int(a["resi"]), int(b["resi"]))
                    if key not in seen or d < seen[key]:
                        seen[key] = d
        return [Contact(br, "", pr, "", d, "other")
                for (br, pr), d in seen.items()]


def cluster_region_ids(ids: Sequence[int], max_gap: int = 2) -> List[List[int]]:
    """Group sorted residue IDs into contiguous runs allowing small gaps."""
    if not ids:
        return []
    ordered = sorted(set(int(v) for v in ids))
    groups = [[ordered[0]]]
    for v in ordered[1:]:
        if v - groups[-1][-1] <= max_gap:
            groups[-1].append(v)
        else:
            groups.append([v])
    return groups
