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


@dataclass(frozen=True)
class Contact:
    bait_resi: int
    bait_atom: str
    partner_resi: int
    partner_atom: str
    distance: float
    kind: str                      # one of salt/polar/hydrophobic/clash/other

    @property
    def pair(self) -> Tuple[int, int]:
        return (self.bait_resi, self.partner_resi)


class ContactTable:
    def __init__(self, contacts: Sequence[Contact]):
        self.contacts = list(contacts)

    @classmethod
    def read(cls, path: str, columns: Dict[str, str],
             aliases: Dict[str, str], delimiter: str = "\t") -> "ContactTable":
        out: List[Contact] = []
        with open(path, newline="", encoding="utf-8-sig") as fh:
            reader = csv.DictReader(fh, delimiter=delimiter)
            for row in reader:
                try:
                    raw_kind = row[columns["kind"]]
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
        return [c for c in src if c.kind != "other"]

    def best_per_pair(self, contacts: Optional[Iterable[Contact]] = None,
                      rank: Optional[Dict[str, int]] = None) -> List[Contact]:
        """Collapse atom rows to one representative per residue pair."""
        rank = rank or {"salt": 0, "polar": 1, "hydrophobic": 2,
                        "clash": 3, "other": 4}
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
    return {"salt": 0, "polar": 1, "hydrophobic": 2, "clash": 3,
            "other": 4}.get(kind, 9)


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
