#!/usr/bin/env python
"""Create a fully synthetic demo structure and contact table.

The generated data contains NO real protein, residue numbering or interaction
measurement. It is a toy two-chain alpha-helical bundle used only to exercise
the rendering pipeline.
"""
import csv
import json
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "examples", "demo_data")
os.makedirs(OUT, exist_ok=True)

RESN = ["ALA", "LEU", "GLU", "LYS", "SER", "VAL", "THR", "GLY", "ASP",
        "ASN", "GLN", "ARG", "TYR", "PHE", "ILE", "MET"]


def helix(chain, start, count, origin, axis=(0, 0, 1), radius=2.3, rise=1.5):
    """Return a list of (chain, resi, resn, [(atom, x, y, z), ...])."""
    ax = [float(v) for v in axis]
    norm = math.sqrt(sum(v * v for v in ax))
    ax = [v / norm for v in ax]
    # build a perpendicular basis
    ref = (0, 1, 0) if abs(ax[1]) < 0.9 else (1, 0, 0)
    u = [ax[1] * ref[2] - ax[2] * ref[1],
         ax[2] * ref[0] - ax[0] * ref[2],
         ax[0] * ref[1] - ax[1] * ref[0]]
    un = math.sqrt(sum(v * v for v in u))
    u = [v / un for v in u]
    v = [ax[1] * u[2] - ax[2] * u[1],
         ax[2] * u[0] - ax[0] * u[2],
         ax[0] * u[1] - ax[1] * u[0]]

    residues = []
    for i in range(count):
        t = i * math.radians(100.0)
        c, s = math.cos(t), math.sin(t)
        cx = origin[0] + ax[0] * i * rise + radius * (c * u[0] + s * v[0])
        cy = origin[1] + ax[1] * i * rise + radius * (c * u[1] + s * v[1])
        cz = origin[2] + ax[2] * i * rise + radius * (c * u[2] + s * v[2])
        atoms = [
            ("N", cx - 0.4 * u[0], cy - 0.4 * u[1], cz - 0.4 * u[2]),
            ("CA", cx, cy, cz),
            ("C", cx + 0.5 * u[0], cy + 0.5 * u[1], cz + 0.5 * u[2]),
            ("O", cx + 1.2 * u[0], cy + 1.2 * u[1], cz + 1.2 * u[2]),
        ]
        residues.append((chain, start + i, RESN[(start + i) % len(RESN)], atoms))
    return residues


def write_pdb(residues, path):
    with open(path, "w", encoding="ascii") as fh:
        serial = 1
        for chain, resi, resn, atoms in residues:
            for atom, x, y, z in atoms:
                fh.write(
                    f"ATOM  {serial:5d} {atom:<4s} {resn:3s} {chain:1s}{resi:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {atom[0]:>2s}\n"
                )
                serial += 1
        fh.write("TER\nEND\n")


def build_contacts(res_b, res_a, path):
    """Generate a synthetic typed-contact table between two helices."""
    rows = []
    kinds = ["salt", "polar", "hydrophobic", "other"]
    for i, (rb, ra) in enumerate(zip(res_b[:18], res_a[:18])):
        kind = kinds[i % len(kinds)]
        rows.append({
            "bait_chain": "B", "bait_resi": rb[1], "bait_atom": "CA",
            "partner_chain": "A", "partner_resi": ra[1], "partner_atom": "CA",
            "distance": f"{2.6 + (i % 7) * 0.22:.2f}",
            "kind": kind,
        })
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    # chain A = partner (blue), chain B = bait (pink); two near-parallel helices
    a = helix("A", 100, 26, (0.0, 0.0, 0.0))
    b = helix("B", 10, 26, (7.0, 1.0, 0.0), axis=(0, 0, 1))
    pdb = os.path.join(OUT, "demo.pdb")
    write_pdb(a + b, pdb)

    tsv = os.path.join(OUT, "demo_contacts.tsv")
    build_contacts(b, a, tsv)

    config = {
        "structure": "demo_data/demo.pdb",
        "contacts": "demo_data/demo_contacts.tsv",
        "style": json.load(open(os.path.join(ROOT, "styles", "typed_bonds.json"),
                                encoding="utf-8")),
        "regions": [
            {"id": "R1", "label": "Synthetic region 1", "lo": 10, "hi": 18,
             "chain_b": "B", "chain_a": "A"},
            {"id": "R2", "label": "Synthetic region 2", "lo": 19, "hi": 27,
             "chain_b": "B", "chain_a": "A"},
        ],
    }
    # Use a lightweight config for the demo to keep runtime short.
    config["style"].update({
        "overview_wh": [900, 900],
        "inset_wh": [900, 520],
        "list_width": 460,
        "prefix": "Demo_Typed_Bonds",
        "title": "Synthetic demo - typed interactions",
    })
    with open(os.path.join(ROOT, "examples", "demo_config.json"), "w",
              encoding="utf-8") as fh:
        json.dump(config, fh, indent=2)
    print("wrote", pdb)
    print("wrote", tsv)
    print("wrote", os.path.join(ROOT, "examples", "demo_config.json"))


if __name__ == "__main__":
    main()
