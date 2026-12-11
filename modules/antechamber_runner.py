"""
modules.antechamber_runner
==========================

Stage-2 of the NSAA workflow. For every charged single-residue MOL2 produced
by :mod:`modules.residue_processor`, run the canonical AMBER toolchain::

    antechamber     -> .ac     (atom typing under the requested force field)
    prepgen_writer  -> .mc     (main-chain control file for prepgen)
    prepgen         -> .prepin
    parmchk2 (x2)   -> .frcmod (one per force field family)
    tleap           -> .lib + .prmtop + .inpcrd

When ``generate_gmx=True`` the prmtop/inpcrd pair for each residue is
additionally converted to GROMACS ``.top`` and ``.gro`` via ParmEd
(see :mod:`modules.gromacs_converter`).

Returns
-------
dict
    ``{"successful": [resname, ...], "failed": [(resname, reason), ...]}``
"""
from __future__ import annotations

import json
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

from modules.prepgen_writer import write_prepgen_mc_file
from modules.mol2_utils import (
    classify_residue_net_charge,
    normalize_resname,
    fix_backbone_atom_types_in_ac,
    fix_backbone_atom_types_in_prepin,
)


# ----------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------
def _run(cmd, cwd: Path, log_file: Path) -> bool:
    result = subprocess.run(cmd, capture_output=True, text=True, cwd=str(cwd))
    with log_file.open("a", encoding="utf-8") as f:
        f.write("\n\n=== CMD ===\n")
        f.write(" ".join(cmd) if isinstance(cmd, list) else str(cmd))
        f.write("\n=== STDOUT ===\n")
        f.write(result.stdout)
        f.write("\n=== STDERR ===\n")
        f.write(result.stderr)
        f.write("\n=== RETURN CODE ===\n")
        f.write(str(result.returncode) + "\n")
    return result.returncode == 0


def _read_json_if_exists(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _read_residue_meta(residue_dir: Path) -> dict:
    residue_meta = _read_json_if_exists(residue_dir / "residue_meta.json")
    if residue_meta:
        return residue_meta

    capping_meta = _read_json_if_exists(residue_dir / "residue_capping_meta.json")
    if capping_meta:
        return {
            "head_name": capping_meta.get("requested_head_name"),
            "tail_name": capping_meta.get("requested_tail_name"),
            "main_chain": None,
            "pre_head_type": "C",
            "post_tail_type": "N",
            "applied_caps": capping_meta.get("applied_caps", []),
        }
    return {}


def _read_net_charge_for_residue(residue_dir: Path, mol2_path: Path) -> Tuple[int, str]:
    data = _read_residue_meta(residue_dir)
    if "net_charge" in data:
        return int(data["net_charge"]), "meta"

    classified, source = classify_residue_net_charge(
        str(mol2_path),
        resname=normalize_resname(mol2_path.stem),
    )
    if classified is not None:
        return int(classified), source

    return 0, "fallback_0"

def validate_amber_topology(
    prmtop_path,
    inpcrd_path,
    report_path,
    mode="single",
    forcefield1="ff19SB",
    forcefield2="gaff2",
    charge_model=None,
    custom_resnames=None,
    cyclic=False,
    residue_connections=None,
):
    """
    Validate an AMBER topology and generate a TopFor validation report.

    Modes
    -----
    single:
        Validate the topology generated for an individual ncAA.
        Does not assume a particular peptide sequence.

    peptide:
        Validate peptide connectivity, including explicitly defined polymer connections.

    Note
    ----
    Head-to-tail cyclic peptide connectivity is checked when explicitly specified.
    Nonstandard inter-residue linkages require separate validation.
    """

    from pathlib import Path
    from bisect import bisect_right

    prmtop_path = Path(prmtop_path)
    inpcrd_path = Path(inpcrd_path)
    report_path = Path(report_path)

    def write_report(content):
        report_path.write_text(
            "\n".join(content) + "\n",
            encoding="utf-8",
        )

    if not prmtop_path.is_file() or not inpcrd_path.is_file():
        write_report([
            "TopFor AMBER Topology Validation",
            "Status: FAIL",
            "Reason: Missing PRMTOP or INPCRD file",
        ])
        return False

    try:
        topology_lines = prmtop_path.read_text().splitlines()

        def section(name):
            reading = False
            result = []

            for line in topology_lines:
                if line.startswith("%FLAG "):
                    if reading:
                        break
                    reading = line.strip() == f"%FLAG {name}"
                    continue

                if reading and not line.startswith("%FORMAT"):
                    result.append(line)

            if not result:
                raise ValueError(f"Missing or empty section: {name}")

            return result

        def get_strings(name):
            return [
                line[i:i + 4].strip()
                for line in section(name)
                for i in range(0, len(line), 4)
            ]

        def get_integers(name):
            return [
                int(value)
                for line in section(name)
                for value in line.split()
            ]

        def get_floats(name):
            return [
                float(value.replace("D", "E"))
                for line in section(name)
                for value in line.split()
            ]

        residue_names = get_strings("RESIDUE_LABEL")
        atom_names = get_strings("ATOM_NAME")
        residue_pointers = get_integers("RESIDUE_POINTER")
        charges = get_floats("CHARGE")

        bonds = (
            get_integers("BONDS_INC_HYDROGEN")
            + get_integers("BONDS_WITHOUT_HYDROGEN")
        )

        # ------------------------------------------------------------
        # Basic topology consistency checks
        # ------------------------------------------------------------

        if len(residue_names) != len(residue_pointers):
            raise ValueError("Residue labels/pointers mismatch")

        if len(atom_names) != len(charges):
            raise ValueError("Atom names/charges mismatch")

        if len(bonds) % 3 != 0:
            raise ValueError("Invalid AMBER bond array")

        if not residue_pointers or residue_pointers[0] != 1:
            raise ValueError("Invalid residue pointers")

        if any(
            a >= b
            for a, b in zip(residue_pointers, residue_pointers[1:])
        ):
            raise ValueError("Residue pointers are not increasing")

        if residue_pointers[-1] > len(atom_names):
            raise ValueError("Residue pointer exceeds atom count")

        # ------------------------------------------------------------
        # Identify residue belonging to each atom
        # ------------------------------------------------------------

        def residue_index(atom_index):
            if not 1 <= atom_index <= len(atom_names):
                raise ValueError(
                    f"Invalid atom index: {atom_index}"
                )

            return bisect_right(
                residue_pointers,
                atom_index,
            ) - 1

        # ------------------------------------------------------------
        # Extract inter-residue bonds
        # ------------------------------------------------------------

        connections = set()

        for i in range(0, len(bonds), 3):

            atom1 = bonds[i] // 3 + 1
            atom2 = bonds[i + 1] // 3 + 1

            res1 = residue_index(atom1)
            res2 = residue_index(atom2)

            if res1 != res2:

                if res1 > res2:
                    res1, res2 = res2, res1
                    atom1, atom2 = atom2, atom1

                connections.add((
                    res1,
                    res2,
                    atom_names[atom1 - 1],
                    atom_names[atom2 - 1],
                ))

        # AMBER charge conversion
        total_charge = sum(charges) / 18.2223

        custom_resnames = set(custom_resnames or [])

        nonstandard_count = sum(
            name in custom_resnames
            for name in residue_names
        )

        standard_count = (
            len(residue_names) - nonstandard_count
        )

        # ------------------------------------------------------------
        # Generate report
        # ------------------------------------------------------------

        report = [
            "=" * 60,
            "TopFor AMBER Topology Validation",
            "=" * 60,
            "",
            f"Mode                      : {mode}",
            f"Protein force field       : {forcefield1}",
            f"General force field       : {forcefield2}",
            f"Charge model              : {charge_model or 'N/A'}",
            "",
            f"Total residues            : {len(residue_names)}",
            f"Standard residues         : {standard_count}",
            f"Nonstandard residues      : {nonstandard_count}",
            f"Total atoms               : {len(atom_names)}",
            f"Total charge              : {total_charge:.4f}",
            "",
            "Residue composition:",
        ]

        for i, name in enumerate(residue_names, 1):
            report.append(f"  {i:3d}  {name}")

        report.append("")

        # ------------------------------------------------------------
        # Peptide-mode connectivity validation
        # ------------------------------------------------------------
        if mode == "peptide":

            n_residues = len(residue_names)

            if cyclic and n_residues < 3:
                raise ValueError(
                    "Head-to-tail cyclic validation requires at least 3 residues"
                )

            # Expected consecutive peptide bonds.
            # Each entry includes residue indices and atom names.
            residue_connections = residue_connections or {}

            def head_atom(index):
                return residue_connections.get(
                    residue_names[index], {}
                ).get("head", "N")

            def tail_atom(index):
                return residue_connections.get(
                    residue_names[index], {}
                ).get("tail", "C")

            expected = {
                (i, i + 1, tail_atom(i), head_atom(i + 1))
                for i in range(n_residues - 1)
            }

            if any(
                a1 is None or a2 is None
                for _, _, a1, a2 in expected
            ):
                raise ValueError(
                    "Missing polymer connection atom in residue template"
                )

            # For cyclic peptides, require the closure bond:
            # last residue C -> first residue N.
            #
            # Connections are stored in ascending residue order,
            # so the atom order is first.N -> last.C.
            if cyclic:
                expected.add(
                    (
                        0, n_residues - 1,
                        head_atom(0),
                        tail_atom(n_residues - 1)
                    )
                )

            observed = set(connections)

            missing = expected - observed
            extra = observed - expected

            closure = (
                0, n_residues - 1,
                head_atom(0),
                tail_atom(n_residues - 1)
            )

            closure_present = closure in observed

            # Identify incorrect atom pairs for residue pairs
            # that should be connected.
            expected_pairs = {
                (r1, r2)
                for r1, r2, _, _ in expected
            }

            incorrect = {
                (r1, r2, a1, a2)
                for r1, r2, a1, a2 in observed
                if (r1, r2) in expected_pairs
                and (r1, r2, a1, a2) not in expected
            }

            report.extend([
                f"Peptide topology          : {'cyclic' if cyclic else 'linear'}",
                f"Expected peptide bonds    : {len(expected)}",
                f"Observed correct bonds    : {len(expected & observed)}",
                f"Missing peptide bonds     : {len(missing)}",
                f"Additional/incorrect bonds: {len(extra)}",
                f"Head-to-tail closure      : "
                f"{'PRESENT' if closure_present else 'MISSING' if cyclic else 'NOT EXPECTED'}",
                "",
                "Inter-residue connections:",
            ])

            for r1, r2, a1, a2 in sorted(observed):
                report.append(
                    f"  {r1 + 1:3d} {residue_names[r1]} ({a1})"
                    f" -- "
                    f"{r2 + 1:3d} {residue_names[r2]} ({a2})"
                )

            for r1, r2, a1, a2 in sorted(missing):
                report.append(
                    f"MISSING: {r1 + 1} {residue_names[r1]} ({a1})"
                    f" -- {r2 + 1} {residue_names[r2]} ({a2})"
                )

            for r1, r2, a1, a2 in sorted(extra):
                report.append(
                    f"ADDITIONAL: {r1 + 1} {residue_names[r1]} ({a1})"
                    f" -- {r2 + 1} {residue_names[r2]} ({a2})"
                )

            passed = (
                not missing
                and not extra
            )

        # ------------------------------------------------------------
        # Single-residue topology validation
        # ------------------------------------------------------------

        elif mode == "single":

            report.extend([
                f"Inter-residue bonds       : {len(connections)}",
                "",
                "Inter-residue connections:",
            ])

            for r1, r2, a1, a2 in sorted(connections):
                report.append(
                    f"  {r1 + 1:3d} {residue_names[r1]} ({a1})"
                    f" -- {r2 + 1:3d} {residue_names[r2]} ({a2})"
                )

            # Basic topology consistency passed.
            # This does not validate chemical accuracy.
            passed = True

        else:
            raise ValueError(f"Unsupported validation mode: {mode}")

        report.extend([
            "",
            f"Topology validation       : {'PASS' if passed else 'FAIL'}",
            "=" * 60,
        ])

        write_report(report)

        return passed

    except Exception as exc:

        write_report([
            "=" * 60,
            "TopFor AMBER Topology Validation",
            "=" * 60,
            "",
            "Topology validation       : FAIL",
            f"Reason                    : {exc}",
            "=" * 60,
        ])

        return False


# ----------------------------------------------------------------------------
# Public API
# ----------------------------------------------------------------------------
def _timed_command(cmd, cwd, log_file, timing_data, step_name):
    """Run an external command and record execution time and status."""

    start = time.perf_counter()

    try:
        success = _run(cmd, cwd, log_file)
    except Exception as exc:
        elapsed = time.perf_counter() - start

        timing_data[step_name] = {
            "status": "FAILED",
            "time_seconds": round(elapsed, 3),
            "error": str(exc),
        }
        raise

    elapsed = time.perf_counter() - start

    timing_data[step_name] = {
        "status": "SUCCESS" if success else "FAILED",
        "time_seconds": round(elapsed, 3),
    }

    return success

def _save_residue_timing(residue_dir, timing_data):
    """Merge AMBER timing measurements with existing residue timings."""

    timing_file = residue_dir / "residue_timing.json"

    if timing_file.exists():
        try:
            existing = json.loads(timing_file.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            existing = {}
    else:
        existing = {}

    existing.update(timing_data)

    timing_file.write_text(
        json.dumps(existing, indent=4),
        encoding="utf-8",
    )
def _save_failed_amber_timing(residue_dir, timing_data, amber_start):
    """Save total AMBER execution time when parameterization fails."""

    amber_elapsed = time.perf_counter() - amber_start

    timing_data["amber_total"] = {
        "status": "FAILED",
        "time_seconds": round(amber_elapsed, 4),
    }

    _save_residue_timing(residue_dir, timing_data)

def run_antechamber_for_all(
    mol2_files: List[str],
    forcefield1: str = "ff19SB",
    forcefield2: str = "gaff2",
    charge: str = "bcc",
    generate_gmx: bool = False,
) -> Dict[str, List]:
    """
    Run the AMBER toolchain for every charged residue MOL2.

    If ``generate_gmx`` is True, also produce GROMACS .top / .gro per
    residue via ParmEd.
    """
    successful: List[str] = []
    failed: List[Tuple[str, str]] = []

    amberhome = os.environ.get("AMBERHOME")
    if not amberhome:
        print("AMBERHOME not set. Cannot run AMBER toolchain.")
        for input_mol2 in mol2_files:
            resname = normalize_resname(Path(input_mol2).stem)
            failed.append((resname, "AMBERHOME not set"))
        return {"successful": successful, "failed": failed}

    forcefield1_map = {
        "ff19SB": "parm19.dat",
        "ff14SB": "parm10.dat",
    }

    forcefield1_frcmod_map = {
        "ff19SB": "frcmod.ff19SB",
        "ff14SB": "frcmod.ff14SB",
    }
    forcefield2_map = {
        "gaff": "gaff.dat",
        "gaff2": "gaff2.dat",
    }

    if forcefield1 not in forcefield1_map:
        raise ValueError(f"Unsupported forcefield1: {forcefield1}")
    if forcefield2 not in forcefield2_map:
        raise ValueError(f"Unsupported forcefield2: {forcefield2}")

    ff_parm_path = os.path.join(amberhome, "dat", "leap", "parm", forcefield1_map[forcefield1])
    ff_frcmod_path = os.path.join(amberhome, "dat", "leap", "parm", forcefield1_frcmod_map[forcefield1])
    gaff_parm_path = os.path.join(amberhome, "dat", "leap", "parm", forcefield2_map[forcefield2])

    # Lazy-import so the AMBER stage still runs if parmed is missing and
    # the user did not actually request --gmx.
    if generate_gmx:
        try:
            from modules.gromacs_converter import amber_to_gromacs  # noqa: F401
        except Exception as exc:
            print(f"[WARN] GROMACS conversion requested but ParmEd not "
                  f"available: {exc}. Skipping GROMACS output.")
            generate_gmx = False

    for input_mol2 in mol2_files:
        mol2_path = Path(input_mol2).resolve()
        residue_dir = mol2_path.parent
        resname = normalize_resname(
            mol2_path.stem.removesuffix("_capped")
        )
        timing_data = {}
        amber_start = time.perf_counter()
        meta = _read_residue_meta(residue_dir)

        log_file = residue_dir / f"{resname}.log"
        log_file.write_text("", encoding="utf-8")

        ac_output = residue_dir / f"{resname}.ac"
        mc_file = residue_dir / f"{resname}.mc"
        prepin_file = residue_dir / f"{resname}.prepin"
        lib_file = residue_dir / f"{resname}_capped.lib"
        prmtop_file = residue_dir / f"{resname}_test_{forcefield1}.prmtop"
        inpcrd_file = residue_dir / f"{resname}_test_{forcefield1}.inpcrd"

        ff_frcmod_output = residue_dir / f"{resname}_{forcefield1}.frcmod"
        gaff_frcmod_output = residue_dir / f"{resname}_{forcefield2}.frcmod"

        net_charge, _ = _read_net_charge_for_residue(residue_dir, mol2_path)
        print(f"[{resname}] using net charge = {net_charge}")

        # 1) antechamber: MOL2 -> AC
        antechamber_cmd = [
            "antechamber",
            "-i", mol2_path.name,
            "-fi", "mol2",
            "-o", ac_output.name,
            "-fo", "ac",
            "-at", "amber",
            "-nc", str(net_charge),
        ]
        if not _timed_command(
            antechamber_cmd,
            residue_dir,
            log_file,
            timing_data,
            "ac_generation",
        ):
            _save_failed_amber_timing(residue_dir, timing_data, amber_start)
            print(f"[{resname}] FAILED at AC generation")
            failed.append((resname, "AC generation"))
            continue

        fix_backbone_atom_types_in_ac(str(ac_output))
        _save_residue_timing(residue_dir, timing_data)

        # 2) write the prepgen main-chain (.mc) control file
        applied_caps = tuple(str(x).upper() for x in meta.get("applied_caps", []))
        mc_start = time.perf_counter()

        try:
            write_prepgen_mc_file(
                str(mol2_path),
                str(mc_file),
                head_name=meta.get("head_name", "N"),
                tail_name=meta.get("tail_name", "C"),
                main_chain=meta.get("main_chain"),
                charge=float(net_charge),
                central_resname=resname,
                cap_resnames=applied_caps if applied_caps else ("ACE", "NME"),
                pre_head_type=str(meta.get("pre_head_type", "C")),
                post_tail_type=str(meta.get("post_tail_type", "N")),
                infer_mainchain_from_connectivity=True,
            )

            timing_data["mc_generation"] = {
                "status": "SUCCESS",
                "time_seconds": round(time.perf_counter() - mc_start, 3),
            }
        except Exception as exc:
            timing_data["mc_generation"] = {
                "status": "FAILED",
                "time_seconds": round(time.perf_counter() - mc_start, 3),
                "error": str(exc),
            }
            _save_residue_timing(residue_dir, timing_data)

            print(f"[{resname}] FAILED at MC file generation: {exc}")
            failed.append((resname, f"MC file generation: {exc}"))
            continue

        _save_residue_timing(residue_dir, timing_data)

        # 3) prepgen: AC + MC -> PREPIN
        prepgen_cmd = [
            "prepgen",
            "-i", ac_output.name,
            "-o", prepin_file.name,
            "-m", mc_file.name,
            "-rn", resname,
        ]
        if not _timed_command(
            prepgen_cmd, residue_dir, log_file, timing_data, "prepin_generation"
        ):
            _save_residue_timing(residue_dir, timing_data)
            print(f"[{resname}] FAILED at prepgen")
            failed.append((resname, "prepgen"))
            continue

        _save_residue_timing(residue_dir, timing_data)

        if fix_backbone_atom_types_in_prepin(str(prepin_file)):
            print(f"[{resname}] corrected backbone atom types in PREPIN file")

        # 4) parmchk2 (forcefield1 + forcefield2 frcmods)
        parmchk_forcefield1_cmd = [
            "parmchk2",
            "-i", ac_output.name,
            "-f", "ac",
            "-o", ff_frcmod_output.name,
            "-a", "N",
            "-p", ff_parm_path,
            "-afrc", ff_frcmod_path,
        ]
        parmchk_forcefield2_cmd = [
            "parmchk2", "-i", ac_output.name, "-f", "ac",
            "-o", gaff_frcmod_output.name, "-a", "Y",
            "-p", gaff_parm_path,
        ]

        if not _timed_command(
            parmchk_forcefield1_cmd,
            residue_dir,
            log_file,
            timing_data,
            "frcmod_protein",
        ):
            _save_residue_timing(residue_dir, timing_data)
            print(f"[{resname}] FAILED at parmchk2 (forcefield1)")
            failed.append((resname, "parmchk2 forcefield1"))
            continue

        _save_residue_timing(residue_dir, timing_data)
        if not _timed_command(
            parmchk_forcefield2_cmd,
            residue_dir,
            log_file,
            timing_data,
            "frcmod_gaff",
        ):
            _save_residue_timing(residue_dir, timing_data)
            print(f"[{resname}] FAILED at parmchk2 (forcefield2)")
            failed.append((resname, "parmchk2 forcefield2"))
            continue

        _save_residue_timing(residue_dir, timing_data)

        # 4b) Selective hybrid parameter generation
        hybrid_start = time.perf_counter()

        raw_ff_frcmod = residue_dir / (
            f"{resname}_{forcefield1}_raw.frcmod"
        )

        try:
            from modules.hybrid_parameters import generate_hybrid_frcmod

            # Preserve the original protein-derived parameters.
            raw_ff_frcmod.write_text(
                ff_frcmod_output.read_text()
            )

            # Remove the raw file from the production filename.
            ff_frcmod_output.unlink()

            hybrid_summary = generate_hybrid_frcmod(
                protein_frcmod=raw_ff_frcmod,
                gaff_frcmod=gaff_frcmod_output,
                output_frcmod=ff_frcmod_output,
                native_parm=ff_parm_path,
                native_frcmod=ff_frcmod_path,
                report_path=residue_dir / (
                    f"{resname}_hybrid_report.json"
                ),
            )

            timing_data["hybrid_generation"] = {
                "status": "SUCCESS",
                "time_seconds": round(
                    time.perf_counter() - hybrid_start, 4
                ),
                **hybrid_summary,
            }

            print(f"[{resname}] Hybrid: {hybrid_summary}")

            _save_residue_timing(residue_dir, timing_data)

        except Exception as exc:

            timing_data["hybrid_generation"] = {
                "status": "FAILED",
                "time_seconds": round(
                    time.perf_counter() - hybrid_start, 4
                ),
                "error": str(exc),
            }

            print(f"[{resname}] FAILED at hybrid generation: {exc}")

            failed.append(
                (resname, f"Hybrid generation: {exc}")
            )

            _save_failed_amber_timing(
                residue_dir, timing_data, amber_start
            )

            continue

        # 5) Independent LEaP compatibility checks
        # 5) Independent LEaP compatibility checks
        # Use the capped, charged MOL2 as the topology test system.

        leap_tests = [
            ("protein", forcefield1, ff_frcmod_output),
            ("gaff", forcefield2, gaff_frcmod_output),
        ]

        leaprc_map = {
            "ff14SB": "leaprc.protein.ff14SB",
            "ff19SB": "leaprc.protein.ff19SB",
        }

        for test_name, test_forcefield, frcmod_file in leap_tests:

            test_prefix = f"{resname}_test_{test_forcefield}"

            leap_script = residue_dir / f"{test_prefix}.leap.in"
            test_prmtop = residue_dir / f"{test_prefix}.prmtop"
            test_inpcrd = residue_dir / f"{test_prefix}.inpcrd"
            test_log = residue_dir / f"{test_prefix}.log"

            test_log.write_text("", encoding="utf-8")

            # Save the capped residue library only once.
            save_lib_command = (
                f"saveOff {resname} {lib_file.name}\n"
                if test_name == "protein"
                else ""
            )

            leap_script.write_text(
                (
                    f"source {leaprc_map[forcefield1]}\n"
                    f"source leaprc.{forcefield2}\n"
                    f"loadamberprep {prepin_file.name}\n"
                    f"loadamberparams {frcmod_file.name}\n"
                    f"{resname} = loadmol2 {mol2_path.name}\n"
                    f"check {resname}\n"
                    f"{save_lib_command}"
                    f"saveamberparm {resname} "
                    f"{test_prmtop.name} {test_inpcrd.name}\n"
                    f"quit\n"
                ),
                encoding="utf-8",
            )

            # Remove stale topology files from previous runs.
            test_prmtop.unlink(missing_ok=True)
            test_inpcrd.unlink(missing_ok=True)

            success = _timed_command(
                ["tleap", "-f", leap_script.name],
                residue_dir,
                test_log,
                timing_data,
                f"topology_generation_{test_name}",
            )

            # Verify that LEaP actually generated both files.
            success = (
                success
                and test_prmtop.is_file()
                and test_inpcrd.is_file()
                and test_prmtop.stat().st_size > 0
                and test_inpcrd.stat().st_size > 0
            )

            if not success:
                timing_data[
                    f"topology_generation_{test_name}"
                ]["status"] = "FAILED"

                print(
                    f"[{resname}] FAILED at LEaP "
                    f"({test_forcefield} compatibility test)"
                )

                failed.append(
                    (resname, f"tleap {test_forcefield}")
                )

                _save_residue_timing(
                    residue_dir, timing_data
                )

                break

            _save_residue_timing(
                residue_dir, timing_data
            )

        else:
            # Both LEaP tests succeeded.
            timing_data["topology_generation"] = {
                "status": "SUCCESS",
                "time_seconds": round(
                    sum(
                        timing_data[
                            f"topology_generation_{name}"
                        ]["time_seconds"]
                        for name in ("protein", "gaff")
                    ),
                    3,
                ),
            }

            _save_residue_timing(
                residue_dir, timing_data
            )

        if any(
            name == resname and stage.startswith("tleap")
            for name, stage in failed
        ):
            _save_failed_amber_timing(
                residue_dir, timing_data, amber_start
            )
            continue

            # Continue with optional GROMACS conversion.
            pass

        if any(
            name == resname and stage.startswith("tleap")
            for name, stage in failed
        ):
            _save_failed_amber_timing(
                residue_dir, timing_data, amber_start
            )
            continue




        # 6) optional GROMACS conversion (per-residue capped system)
        if generate_gmx:
            try:
                from modules.gromacs_converter import amber_to_gromacs
                top_out = residue_dir / f"{resname}.top"
                gro_out = residue_dir / f"{resname}.gro"
                amber_to_gromacs(
                    str(prmtop_file), str(inpcrd_file),
                    str(top_out), str(gro_out),
                )
                print(f"[{resname}] GROMACS .top / .gro written")
            except Exception as exc:
                # GROMACS conversion failure does NOT fail the residue —
                # AMBER outputs are still valid. We just log and warn.
                with log_file.open("a", encoding="utf-8") as f:
                    f.write(f"\n=== GROMACS CONVERSION FAILED ===\n{exc}\n")
                print(f"[{resname}] WARN: GROMACS conversion failed: {exc}")

        # Record total AMBER parameterization time
        amber_elapsed = time.perf_counter() - amber_start
        timing_data["amber_total"] = {
            "status": "SUCCESS",
            "time_seconds": round(amber_elapsed, 4),
        }

        # Retrieve the preparation-stage timing
        timing_file = residue_dir / "residue_timing.json"

        if timing_file.exists():
            existing_timing = json.loads(
                timing_file.read_text(encoding="utf-8")
            )
        else:
            existing_timing = {}

        preparation_time = existing_timing.get(
            "preparation_total", {}
        ).get("time_seconds")

        # Calculate the combined residue processing time
        if preparation_time is not None:
            residue_elapsed = preparation_time + amber_elapsed

            timing_data["residue_total"] = {
                "status": "SUCCESS",
                "time_seconds": round(residue_elapsed, 4),
            }

        _save_residue_timing(residue_dir, timing_data)

        print(f"\033[1m[{resname}] parametrization complete\033[0m")
        successful.append(resname)
    return {"successful": successful, "failed": failed}
