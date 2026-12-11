"""
Selective hybrid AMBER parameter generation.

Protein force-field parameters are prioritized.
GAFF/GAFF2 parameters are used selectively as fallback.
Native Lennard-Jones equivalences are resolved before fallback.
Conflicting default improper parameters are removed when
an unambiguous native protein parameter is identified.
"""

import re
import json
import math

from pathlib import Path
from collections import defaultdict
from itertools import permutations
from functools import lru_cache


SECTIONS = {
    "MASS": 1,
    "BOND": 2,
    "ANGLE": 3,
    "DIHE": 4,
    "IMPROPER": 4,
    "NONBON": 1,
}


def parameter_key(section, line):

    n = SECTIONS[section]

    pattern = (
        r"^\s*([A-Za-z0-9*+]+"
        + r"\s*-\s*[A-Za-z0-9*+]+" * (n - 1)
        + r")\s+"
    )

    match = re.match(pattern, line)

    if not match:
        raise ValueError(
            f"Cannot parse {section}: {line}"
        )

    atoms = tuple(
        x.strip() for x in match.group(1).split("-")
    )

    if section in ("BOND", "ANGLE", "DIHE"):
        atoms = min(atoms, atoms[::-1])

    return (section, atoms), match.end()


def read_frcmod(path):

    groups = defaultdict(list)
    section = None

    for line in Path(path).read_text().splitlines()[1:]:

        stripped = line.strip()

        if stripped in SECTIONS:
            section = stripped
            continue

        if not stripped:
            continue

        if section is None:
            raise ValueError(
                f"Unexpected FRCMOD content: {line}"
            )

        key, _ = parameter_key(section, line)
        groups[key].append(line)

    return groups


def numeric_values(section, line, count):

    _, offset = parameter_key(section, line)

    tokens = line[offset:].split()[:count]

    if len(tokens) != count:
        raise ValueError(
            f"Incomplete parameter: {line}"
        )

    values = tuple(
        float(x.replace("D", "E").replace("d", "e"))
        for x in tokens
    )

    if not all(math.isfinite(x) for x in values):
        raise ValueError(
            f"Nonfinite parameter: {line}"
        )

    return values


def valid_fallback(section, lines):

    if not lines:
        return False

    if any("ATTN" in line.upper() for line in lines):
        return False

    if section in ("BOND", "ANGLE", "NONBON"):

        for line in lines:

            values = numeric_values(section, line, 2)

            if values[0] <= 0 or values[1] <= 0:
                return False

    return True


@lru_cache(maxsize=4)
def load_native_impropers(parm_path, frcmod_path):

    from parmed.amber import AmberParameterSet

    supplementary = Path(frcmod_path).read_text()

    if re.search(
        r"^\s*IMPROPER\s*$",
        supplementary,
        flags=re.M | re.I,
    ):
        raise RuntimeError(
            "Supplementary improper definitions detected. "
            "Native parameter matching requires review."
        )

    parameters = AmberParameterSet(str(parm_path))

    return parameters.improper_periodic_types



@lru_cache(maxsize=4)
def load_native_nonbon(parm_path, frcmod_path):
    """
    Load native Lennard-Jones parameters, including atom-type
    equivalences resolved by ParmEd.

    Supplementary NONBON definitions take precedence over
    the base parameter database.
    """

    from parmed.amber import AmberParameterSet

    parameters = AmberParameterSet(str(parm_path))

    native = {}

    for name, atom in parameters.atom_types.items():

        rmin = getattr(atom, "rmin", None)
        epsilon = getattr(atom, "epsilon", None)

        if rmin is None or epsilon is None:
            continue

        rmin = float(rmin)
        epsilon = float(epsilon)

        if not (
            math.isfinite(rmin)
            and math.isfinite(epsilon)
        ):
            continue

        if rmin < 0 or epsilon < 0:
            continue

        native[name] = {
            "rmin": rmin,
            "epsilon": epsilon,
            "source": str(parm_path),
            "atomic_number": getattr(
                atom, "atomic_number", None
            ),
        }

    # Read only supplementary NONBON definitions.
    # This avoids parsing unrelated sections such as CMAP.

    in_nonbon = False

    for line in Path(frcmod_path).read_text().splitlines():

        stripped = line.strip()

        if not stripped:
            continue

        if stripped.upper() in {"NONBON", "NONB"}:
            in_nonbon = True
            continue

        if stripped.upper() in {
            "MASS", "BOND", "ANGLE", "ANGL",
            "DIHE", "IMPROPER", "IMPR",
            "CMAP", "LJEDIT", "HBOND"
        }:
            in_nonbon = False
            continue

        if not in_nonbon:
            continue

        (_, atoms), _ = parameter_key(
            "NONBON", line
        )

        rmin, epsilon = numeric_values(
            "NONBON", line, 2
        )

        name = atoms[0]

        native[name] = {
            "rmin": rmin,
            "epsilon": epsilon,
            "source": str(frcmod_path),
            "atomic_number": native.get(
                name, {}
            ).get("atomic_number"),
        }

    return native


def inherit_native_nonbon(key, original, native_nonbon):
    """
    Identify a native LJ parameter for a NONBON group
    incorrectly flagged as missing by parmchk2.

    Return an audit record when native inheritance
    is appropriate; otherwise return None.
    """

    if key[0] != "NONBON":
        return None

    atom_type = key[1][0]

    native = native_nonbon.get(atom_type)

    if native is None:
        return None

    rmin = native["rmin"]
    epsilon = native["epsilon"]

    if not (
        math.isfinite(rmin)
        and math.isfinite(epsilon)
    ):
        return None

    if rmin < 0 or epsilon < 0:
        return None

    # Positive native LJ parameters are valid.
    valid = rmin > 0 and epsilon > 0

    # Some native hydrogen types intentionally have
    # zero LJ parameters. Preserve these definitions.
    if native["atomic_number"] == 1:
        valid = True

    if not valid:
        return None

    return {
        "section": "NONBON",
        "atom_types": atom_type,
        "action": "INHERIT_NATIVE_NONBON",
        "original": original,
        "native_rmin": rmin,
        "native_epsilon": epsilon,
        "native_source": native["source"],
    }


def improper_matches(native, target):

    if native[2] != target[2]:
        return False

    outer = (
        target[0],
        target[1],
        target[3],
    )

    for a, b, d in set(permutations(outer)):

        candidate = (
            a, b, target[2], d
        )

        if all(
            n == "X" or n == t
            for n, t in zip(native, candidate)
        ):
            return True

    return False


def native_candidates(impropers, target):

    candidates = [
        (key, value)
        for key, value in impropers.items()
        if improper_matches(key, target)
    ]

    if not candidates:
        return []

    specificity = min(
        key.count("X")
        for key, _ in candidates
    )

    return [
        (key, value)
        for key, value in candidates
        if key.count("X") == specificity
    ]


def protect_native_improper(line, impropers):

    if "using the default value" not in line.lower():
        return line, None

    (_, atoms), _ = parameter_key(
        "IMPROPER", line
    )

    generated = numeric_values(
        "IMPROPER", line, 3
    )

    candidates = native_candidates(
        impropers, atoms
    )

    report = {
        "atom_types": "-".join(atoms),
        "generated": generated,
    }

    if len(candidates) != 1:

        report["action"] = (
            "RETAIN_NO_NATIVE"
            if not candidates
            else "RETAIN_AMBIGUOUS"
        )

        return line, report

    key, value = candidates[0]

    native = (
        value.phi_k,
        value.phase,
        value.per,
    )

    report["native_types"] = "-".join(key)
    report["native"] = native

    conflict = any(
        abs(a - b) > 1e-5
        for a, b in zip(generated, native)
    )

    if conflict:

        report["action"] = "REMOVE_NATIVE_CONFLICT"

        return None, report

    report["action"] = "RETAIN_NATIVE_EQUIVALENT"

    return line, report


def generate_hybrid_frcmod(
    protein_frcmod,
    gaff_frcmod,
    output_frcmod,
    native_parm,
    native_frcmod,
    report_path,
):

    protein = read_frcmod(protein_frcmod)
    gaff = read_frcmod(gaff_frcmod)

    impropers = load_native_impropers(
        str(native_parm),
        str(native_frcmod),
    )

    native_nonbon = load_native_nonbon(
        str(native_parm),
        str(native_frcmod),
    )

    replacements = []
    unresolved = []
    protection = []
    nonbon_inheritance = []

    output = [
        "TopFor selective hybrid parameters"
    ]

    for section in SECTIONS:

        output.extend(["", section])

        for key, original in protein.items():

            if key[0] != section:
                continue

            selected = original

            # Protein-first selection with GAFF fallback.
            if any(
                "ATTN" in line.upper()
                for line in original
            ):

                # Resolve native LJ parameters before
                # importing GAFF/GAFF2 fallback values.
                if section == "NONBON":

                    record = inherit_native_nonbon(
                        key,
                        original,
                        native_nonbon,
                    )

                    if record is not None:

                        nonbon_inheritance.append(record)

                        # Omit the redundant FRCMOD entry.
                        # LEaP inherits the native definition.
                        continue

                fallback = gaff.get(key, [])

                if valid_fallback(section, fallback):

                    selected = fallback

                    replacements.append({
                        "section": section,
                        "atom_types": "-".join(key[1]),
                        "original": original,
                        "replacement": fallback,
                    })

                else:

                    unresolved.append({
                        "section": section,
                        "atom_types": "-".join(key[1]),
                        "parameters": original,
                    })

            # Conservative native improper protection.
            for line in selected:

                if section == "IMPROPER":

                    line, record = protect_native_improper(
                        line, impropers
                    )

                    if record is not None:
                        protection.append(record)

                if line is not None:
                    output.append(line)

    summary = {
        "replaced_groups": len(replacements),
        "inherited_native_nonbon": len(
            nonbon_inheritance
        ),
        "unresolved_groups": len(unresolved),
        "removed_native_conflicts": sum(
            x["action"] == "REMOVE_NATIVE_CONFLICT"
            for x in protection
        ),
        "retained_native_equivalent": sum(
            x["action"] == "RETAIN_NATIVE_EQUIVALENT"
            for x in protection
        ),
        "retained_no_native": sum(
            x["action"] == "RETAIN_NO_NATIVE"
            for x in protection
        ),
        "retained_ambiguous": sum(
            x["action"] == "RETAIN_AMBIGUOUS"
            for x in protection
        ),
    }

    report = {
        "protein_source": str(protein_frcmod),
        "gaff_source": str(gaff_frcmod),
        "native_parameter_database": str(native_parm),
        "native_supplementary_database": str(native_frcmod),
        "summary": summary,
        "replacements": replacements,
        "unresolved": unresolved,
        "native_improper_protection": protection,
        "native_nonbon_inheritance": nonbon_inheritance,
    }

    Path(report_path).write_text(
        json.dumps(report, indent=2) + "\n"
    )

    if unresolved:
        raise RuntimeError(
            f"{len(unresolved)} unresolved parameter groups. "
            f"See {report_path}"
        )

    Path(output_frcmod).write_text(
        "\n".join(output) + "\n\n"
    )

    return summary
