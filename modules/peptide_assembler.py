"""
modules.peptide_assembler
=========================

Build full-peptide AMBER (and optionally GROMACS) topology/coordinate
files AFTER the per-residue pipeline has produced .prepin + .frcmod for
every non-standard residue.

Pipeline:
    1. Convert the original peptide MOL2 -> PDB (PyMOL subprocess).
    2. Build a tleap script that:
         * sources leaprc.protein.<forcefield1> and leaprc.<forcefield2>,
         * loadamberparams every NSAA frcmod,
         * loadamberprep every NSAA .prepin    <-- intentional, NOT loadoff
                                                  on the .lib (those carry
                                                  ACE/NME caps embedded in
                                                  the residue unit and
                                                  cannot be polymerised).
         * loadpdb the converted peptide PDB,
         * saveamberparm -> peptide.prmtop / peptide.inpcrd.
    3. If generate_gmx: convert prmtop/inpcrd -> top/gro via ParmEd.

Caveats
-------
* The peptide PDB residue names must match the resnames used during
  single-residue parametrization. Since the splitter reads resnames
  straight from the input MOL2, this normally just works.
* tleap is sensitive to atom-name conventions. If a peptide atom name
  differs from the prep template, inspect the assembly log.
* This module assumes the input peptide does NOT already carry ACE/NME
  caps; tleap will leave both termini as charged amine / carboxylate
  (AMBER's standard treatment). If your peptide has explicit caps,
  rename them to ACE / NME and they will be picked up from the
  force field.
"""
from __future__ import annotations
import re
import shutil
import subprocess
from pathlib import Path
from typing import Iterable
from modules.antechamber_runner import validate_amber_topology


def _run(cmd: list[str], cwd: Path, log_file: Path) -> bool:
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(cwd))
    with log_file.open("a", encoding="utf-8") as f:
        f.write("\n\n=== CMD ===\n")
        f.write(" ".join(cmd))
        f.write("\n=== STDOUT ===\n")
        f.write(result.stdout or "")
        f.write("\n=== STDERR ===\n")
        f.write(result.stderr or "")
        f.write(f"\n=== RETURN CODE === {result.returncode}\n")
    return result.returncode == 0


def _mol2_to_pdb(mol2_path: Path, pdb_path: Path, log_file: Path) -> bool:
    script = Path(__file__).parent / "mol2_to_pdb.py"
    if not script.exists():
        raise FileNotFoundError(f"PyMOL converter script missing: {script}")
    return _run(
        ["python", str(script), str(mol2_path), str(pdb_path)],
        cwd=pdb_path.parent,
        log_file=log_file,
    )

def _detect_head_to_tail_cyclization(mol2_path: Path) -> dict:
    """
    Detect head-to-tail cyclization from original MOL2 connectivity.

    Returns:
        {
            "cyclic": bool,
            "residue_names": list[str],
            "reason": str,
        }

    Only recognizes a C(last residue)-N(first residue) bond.
    """

    lines = mol2_path.read_text().splitlines()

    atoms = {}
    bonds = []
    residue_order = []
    residue_names = {}

    section = None

    for line in lines:
        if line.startswith("@<TRIPOS>"):
            section = line.strip()
            continue

        if not line.strip():
            continue

        parts = line.split()

        if section == "@<TRIPOS>ATOM":
            if len(parts) < 8:
                continue

            atom_id = int(parts[0])
            atom_name = parts[1]
            residue_id = int(parts[6])
            residue_name = parts[7]

            atoms[atom_id] = (atom_name, residue_id)

            if residue_id not in residue_names:
                residue_order.append(residue_id)
                residue_names[residue_id] = residue_name

        elif section == "@<TRIPOS>BOND":
            if len(parts) < 4:
                continue

            bonds.append((int(parts[1]), int(parts[2])))

    if len(residue_order) < 3:
        return {
            "cyclic": False,
            "residue_names": [
                residue_names[r] for r in residue_order
            ],
            "reason": "Fewer than three residues",
        }

    first_residue = residue_order[0]
    last_residue = residue_order[-1]

    cyclic = False

    for atom1, atom2 in bonds:
        name1, res1 = atoms[atom1]
        name2, res2 = atoms[atom2]

        if (
            res1 == last_residue
            and name1 == "C"
            and res2 == first_residue
            and name2 == "N"
        ) or (
            res2 == last_residue
            and name2 == "C"
            and res1 == first_residue
            and name1 == "N"
        ):
            cyclic = True
            break

    return {
        "cyclic": cyclic,
        "residue_names": [
            residue_names[r] for r in residue_order
        ],
        "reason": (
            "Head-to-tail cyclization detected"
            if cyclic else
            "No head-to-tail cyclization detected"
        ),
    }

def _collect_residue_artifacts(
    out_base: Path,
    resnames: Iterable[str],
    forcefield1: str,
    forcefield2: str,
) -> dict:
    """Locate each residue's PREPIN and final hybrid FRCMOD."""
    prepins: list[Path] = []
    frcmods: list[Path] = []
    missing: list[str] = []
    for resname in resnames:
        residue_dir = out_base / resname
        if not residue_dir.is_dir():
            missing.append(resname)
            continue

        prepin = residue_dir / f"{resname}.prepin"
        protein_ff_frcmod = residue_dir / f"{resname}_{forcefield1}.frcmod"

        # Both production files must be present.
        if (
            not prepin.is_file()
            or not protein_ff_frcmod.is_file()
            or prepin.stat().st_size == 0
            or protein_ff_frcmod.stat().st_size == 0
        ):
            missing.append(resname)
            continue

        prepins.append(prepin)

        # Load only the final protected hybrid FRCMOD.
        # Raw protein and GAFF files are diagnostic outputs.
        frcmods.append(protein_ff_frcmod)

    return {"prepins": prepins, "frcmods": frcmods, "missing": missing}


def assemble_peptide(
    peptide_input: str,
    successful_resnames: Iterable[str],
    out_base: str,
    *,
    forcefield1: str = "ff19SB",
    forcefield2: str = "gaff2",
    charge_model: str = None,
    generate_gmx: bool = False,
) -> dict:
    """
    Generate prmtop / inpcrd (and optionally .top / .gro) for the
    full peptide.

    Outputs land in <out_base>/peptide_amber_compatibility/.

    Returns
    -------
    dict with keys: status ("ok"|"failed"), prmtop, inpcrd, top, gro,
    log, and reason (when failed).
    """
    peptide_path = Path(peptide_input).resolve()
    out_base_p = Path(out_base).resolve()
    asm_dir = out_base_p / "peptide_amber_compatibility"
    asm_dir.mkdir(parents=True, exist_ok=True)

    log_file = asm_dir / "peptide_compatibility.log"
    log_file.write_text("", encoding="utf-8")

    failed_payload = {
        "status": "failed",
        "prmtop": None,
        "inpcrd": None,
        "top": None,
        "gro": None,
        "log": str(log_file),
    }

    # ---- 1) PDB feed for tleap ----
    suffix = peptide_path.suffix.lower()
    peptide_pdb = asm_dir / "peptide_input.pdb"

    if suffix == ".pdb":
        shutil.copyfile(peptide_path, peptide_pdb)
    elif suffix == ".mol2":
        if not _mol2_to_pdb(peptide_path, peptide_pdb, log_file):
            return {**failed_payload, "reason": "MOL2 -> PDB conversion failed"}
    else:
        return {**failed_payload,
                "reason": f"Unsupported peptide input suffix: {suffix}"}

    # ---- 2) Locate per-residue artifacts ----
    artifacts = _collect_residue_artifacts(
        out_base_p, successful_resnames, forcefield1, forcefield2,
    )

    if artifacts["missing"]:
        return {
            **failed_payload,
            "reason": "Missing production PREPIN or hybrid FRCMOD",
            "missing_residues": artifacts["missing"],
        }

    # ---- 3) Build & run tleap ----
    prmtop_out = asm_dir / "peptide_test.prmtop"
    inpcrd_out = asm_dir / "peptide_test.inpcrd"
    leap_script = asm_dir / "peptide_leap.in"

    leaprc_map = {
        "ff14SB": "leaprc.protein.ff14SB",
        "ff19SB": "leaprc.protein.ff19SB",
    }

    lines: list[str] = []
    lines.append(f"source {leaprc_map[forcefield1]}")
    lines.append(f"source leaprc.{forcefield2}")

    # Load all ncAA residue templates first
    for prepin in artifacts["prepins"]:
        lines.append(f"loadamberprep {prepin.resolve()}")

    # Load final protected hybrid FRCMOD files afterward
    for frcmod in artifacts["frcmods"]:
        lines.append(f"loadamberparams {frcmod.resolve()}")
    if suffix == ".mol2":
        cyclization = _detect_head_to_tail_cyclization(peptide_path)
    else:
        cyclization = {
            "cyclic": False,
            "residue_names": [],
            "reason": "PDB input: cyclization not assessed",
        }

    if cyclization["cyclic"]:

        residue_names = [
            re.sub(r"\d+$", "", name)
            for name in cyclization["residue_names"]
        ]

        sequence = " ".join(residue_names)

        lines.append(f"seq = {{ {sequence} }}")

        lines.append(
            f"peptide = loadPDBusingSeq {peptide_pdb.resolve()} seq"
        )

        lines.append(
            f"bond peptide.1.N peptide.{len(residue_names)}.C"
        )

    else:
        lines.append(f"peptide = loadpdb {peptide_pdb.resolve()}")

    lines.append("check peptide")
    lines.append(f"saveamberparm peptide {prmtop_out.name} {inpcrd_out.name}")
    lines.append("quit")
    leap_script.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Prevent stale topology files from masking LEaP failures.
    prmtop_out.unlink(missing_ok=True)
    inpcrd_out.unlink(missing_ok=True)

    if not _run(["tleap", "-f", leap_script.name], asm_dir, log_file):
        return {**failed_payload, "reason": "tleap failed during peptide assembly"}

    if not prmtop_out.exists() or not inpcrd_out.exists():
        return {**failed_payload,
                "reason": "tleap finished but prmtop/inpcrd were not produced"}
    # ---- 3b) Validate generated peptide topology ----
    validation_report = asm_dir / "peptide_validation.txt"

    # Read the polymer connection names used during parameterization.
    residue_connections = {}

    for prepin in artifacts["prepins"]:
        mc_file = prepin.with_suffix(".mc")

        if not mc_file.is_file():
            raise FileNotFoundError(
                f"Missing main-chain file: {mc_file}"
            )

        connection = {"head": None, "tail": None}

        for line in mc_file.read_text().splitlines():
            fields = line.split()

            if len(fields) != 2:
                continue

            if fields[0] == "HEAD_NAME":
                connection["head"] = fields[1]

            elif fields[0] == "TAIL_NAME":
                connection["tail"] = fields[1]

        residue_connections[prepin.stem] = connection

    validation_ok = validate_amber_topology(
        prmtop_path=prmtop_out,
        inpcrd_path=inpcrd_out,
        report_path=validation_report,
        mode="peptide",
        forcefield1=forcefield1,
        forcefield2=forcefield2,
        charge_model=charge_model,
        custom_resnames=successful_resnames,
        cyclic=cyclization["cyclic"],
        residue_connections=residue_connections,
    )

    print(
        f"[Peptide] topology validation: "
        f"{'PASS' if validation_ok else 'FAIL'}"
    )
    print(f"[Peptide] validation report: {validation_report}")

    if not validation_ok:
        return {
            **failed_payload,
            "reason": "Peptide topology validation failed",
            "validation_report": str(validation_report),
        }

    result: dict = {
        "status": "ok",
        "prmtop": str(prmtop_out),
        "inpcrd": str(inpcrd_out),
        "top": None,
        "gro": None,
        "log": str(log_file),
        "missing_residues": artifacts["missing"],
        "validation_report": str(validation_report),
    }

    # ---- 4) Optional GROMACS conversion ----
    if generate_gmx:
        try:
            from modules.gromacs_converter import amber_to_gromacs

            top_out = asm_dir / "peptide.top"
            gro_out = asm_dir / "peptide.gro"
            amber_to_gromacs(
                str(prmtop_out), str(inpcrd_out),
                str(top_out), str(gro_out),
            )
            result["top"] = str(top_out)
            result["gro"] = str(gro_out)
        except Exception as exc:
            with log_file.open("a", encoding="utf-8") as f:
                f.write(f"\n=== GROMACS CONVERSION FAILED ===\n{exc}\n")
            result["gmx_error"] = str(exc)

    return result
