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
    # Synthetic chemistry annotations, chosen so the demo exercises all five
    # typed classes. They are independent of the toy PDB residue names.
    templates = [
        ("LYS", "NZ", "ASP", "OD1", 2.8, "salt"),
        ("SER", "OG", "GLN", "OE1", 3.1, "hbond"),
        ("LEU", "CD1", "VAL", "CG1", 4.2, "hydrophobic"),
        ("ALA", "CB", "ALA", "O", 3.5, "vdw"),
        ("ALA", "N", "ALA", "O", 3.9, "polar_o"),
    ]
    for i, (rb, ra) in enumerate(zip(res_b[:18], res_a[:18])):
        bresn, ba, presn, pa, dist, kind = templates[i % len(templates)]
        rows.append({
            "bait_chain": "B", "bait_resi": rb[1], "bait_atom": ba,
            "bait_resn": bresn, "bait_element": ba[0],
            "partner_chain": "A", "partner_resi": ra[1], "partner_atom": pa,
            "partner_resn": presn, "partner_element": pa[0],
            "distance": f"{dist:.2f}",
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
        "meta": {
            "complex_name": "Synthetic complex",
            "bait_name": "Synthetic protein B",
            "partner_name": "Synthetic protein A",
            "confidence": {"iptm": 0.82, "ptm": 0.86},
            "confidence_cutoff": 0.75,
            "region_annotations": {"R1": "Demo domain 1",
                                   "R2": "Demo domain 2"},
            "notes": ["All names and coordinates in this demo are synthetic."],
        },
        "style": json.load(open(os.path.join(ROOT, "styles", "refined_contacts.json"),
                                encoding="utf-8")),
        "analysis": {
            "classify_from_atoms": True,
            "hydrogen_proxy_note": (
                "This model has no hydrogens; hydrogen bonds are heavy-atom "
                "donor-acceptor proxies, not D-H...A geometries."
            ),
            "partner_annotation": True,
            "partner_annotation_label": "Partner residues",
            "pair_table_columns": 3,
            "region_partition_note": (
                "The panels describe the bait chain only; partner residues "
                "engaged in each panel are listed beneath its heading."
            ),
        },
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
        "title": "Synthetic demo - refined interaction classes",
    })
    with open(os.path.join(ROOT, "examples", "demo_config.json"), "w",
              encoding="utf-8") as fh:
        json.dump(config, fh, indent=2)

    # --- Audit demo: a small synthetic contact table whose labels are almost
    # all correct, EXCEPT one backbone hydrogen bond deliberately labelled
    # 'vdw'. `pymol-if check` should flag exactly that row so users can see the
    # checker catches the classic side-chain-only blind spot. No real data.
    audit_rows = [
        {"bait_chain": "B", "bait_resi": 10, "bait_resn": "GLU", "bait_atom": "OE1",
         "partner_chain": "A", "partner_resi": 100, "partner_resn": "LYS", "partner_atom": "N",
         "distance": "2.72", "kind": "vdw"},  # intentional mislabel -> hbond
        {"bait_chain": "B", "bait_resi": 11, "bait_resn": "LYS", "bait_atom": "NZ",
         "partner_chain": "A", "partner_resi": 101, "partner_resn": "ASP", "partner_atom": "OD1",
         "distance": "2.90", "kind": "salt"},
        {"bait_chain": "B", "bait_resi": 12, "bait_resn": "SER", "bait_atom": "OG",
         "partner_chain": "A", "partner_resi": 102, "partner_resn": "GLN", "partner_atom": "OE1",
         "distance": "3.10", "kind": "hbond"},
        {"bait_chain": "B", "bait_resi": 13, "bait_resn": "LEU", "bait_atom": "CD1",
         "partner_chain": "A", "partner_resi": 103, "partner_resn": "VAL", "partner_atom": "CG1",
         "distance": "4.20", "kind": "hydrophobic"},
    ]
    audit_tsv = os.path.join(OUT, "demo_audit_contacts.tsv")
    with open(audit_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(audit_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)
    audit_config = {
        "structure": "demo_data/demo.pdb",
        "contacts": "demo_data/demo_audit_contacts.tsv",
        "analysis": {"include_backbone_hbond": True},
    }
    audit_cfg_path = os.path.join(ROOT, "examples", "demo_audit_config.json")
    with open(audit_cfg_path, "w", encoding="utf-8") as fh:
        json.dump(audit_config, fh, indent=2)

    print("wrote", pdb)
    print("wrote", tsv)
    print("wrote", os.path.join(ROOT, "examples", "demo_config.json"))
    print("wrote", audit_tsv)
    print("wrote", audit_cfg_path)


if __name__ == "__main__":
    main()
