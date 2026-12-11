"""
Convert peptide MOL2 to PDB while preserving residue identities
from the original MOL2 atom records.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from modules.mol2_utils import normalize_resname

try:
    import pymol
except Exception:
    pymol = None


def read_mol2_atoms(path):
    atoms = {}
    section = None

    for line in path.read_text().splitlines():

        if line.startswith("@<TRIPOS>"):
            section = line.strip()
            continue

        if section != "@<TRIPOS>ATOM":
            continue

        fields = line.split()

        if len(fields) < 8:
            continue

        atom_id = int(fields[0])
        atom_name = fields[1]
        subst_id = int(fields[6])
        subst_name = fields[7]

        resname = normalize_resname(subst_name)

        suffix = subst_name[len(resname):]
        suffix = suffix.lstrip("_.")

        resi = suffix if re.fullmatch(r"-?\d+[A-Za-z]?", suffix) else None

        if atom_id in atoms:
            raise ValueError(f"Duplicate MOL2 atom ID: {atom_id}")

        atoms[atom_id] = {
            "name": atom_name,
            "coords": tuple(map(float, fields[2:5])),
            "subst_id": subst_id,
            "subst_name": subst_name,
            "resname": resname,
            "resi": resi,
        }

    if not atoms:
        raise ValueError("No MOL2 atoms found.")

    return atoms


def main():

    if pymol is None:
        print("ERROR: PyMOL is not available.")
        return 2

    if len(sys.argv) != 3:
        print("Usage: python mol2_to_pdb.py input.mol2 output.pdb")
        return 1

    input_mol2 = Path(sys.argv[1]).resolve()
    output_pdb = Path(sys.argv[2]).resolve()

    if not input_mol2.is_file():
        print(f"ERROR: {input_mol2} not found.")
        return 1

    original = read_mol2_atoms(input_mol2)

    pymol.finish_launching(["pymol", "-cq"])
    pymol.cmd.reinitialize()
    pymol.cmd.load(str(input_mol2), "pep")

    model = pymol.cmd.get_model("pep")

    # Verify atom mapping before changing residue identities.
    if len(model.atom) != len(original):
        raise RuntimeError("MOL2/PyMOL atom count mismatch.")

    ids = [atom.id for atom in model.atom]

    if len(set(ids)) != len(ids) or set(ids) != set(original):
        raise RuntimeError("MOL2/PyMOL atom ID mismatch.")

    corrections = {}
    residue_labels = {}

    for atom in model.atom:

        record = original[atom.id]

        if atom.name != record["name"]:
            raise RuntimeError(
                f"Atom name mismatch for ID {atom.id}: "
                f"{atom.name} != {record['name']}"
            )

        if any(
            abs(a - b) > 0.001
            for a, b in zip(atom.coord, record["coords"])
        ):
            raise RuntimeError(
                f"Coordinate mismatch for atom {atom.id}"
            )

        new_resn = record["resname"]
        new_resi = record["resi"] or atom.resi

        label = (atom.chain, new_resi, new_resn)

        if label in residue_labels:
            if residue_labels[label] != record["subst_id"]:
                raise RuntimeError(
                    f"Conflicting residue identifiers: {label}"
                )

        residue_labels[label] = record["subst_id"]

        if atom.resn != new_resn or atom.resi != new_resi:

            corrections[atom.index] = (new_resn, new_resi)

            print(
                f"Correcting atom {atom.id}: "
                f"{atom.resn} {atom.resi} -> "
                f"{new_resn} {new_resi}"
            )

    # Apply corrections without modifying atom coordinates.
    for index, (resn, resi) in corrections.items():

        pymol.cmd.alter(
            f"pep and index {index}",
            f"resn = {resn!r}; resi = {resi!r}"
        )

    # Preserve chlorine atom-name consistency.
    pymol.cmd.alter(
        "pep and elem Cl",
        "name = 'Cl' + name[2:] if name[:2].upper() == 'CL' else name"
    )

    pymol.cmd.save(str(output_pdb), "pep")

    if not output_pdb.is_file() or output_pdb.stat().st_size == 0:
        raise RuntimeError("PDB output was not generated.")

    print(f"Corrected atoms: {len(corrections)}")
    print(f"Conversion successful: {output_pdb}")

    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
