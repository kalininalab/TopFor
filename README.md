# TopFor

Automated AMBER force-field parameter generation for **noncanonical amino acids (ncAAs)**.

TopFor is a Python-based workflow for generating reusable residue templates and force-field parameters for noncanonical amino acids in peptide molecular modeling and molecular dynamics (MD) simulations.

TopFor supports three operating modes:

- **Single mode:** Parameterization of individual noncanonical amino acids.
- **Batch mode:** Parameterization of multiple noncanonical amino acids or residue libraries.
- **Peptide mode:** Automatic identification, extraction, and parameterization of noncanonical amino acids from peptide structures.

TopFor prioritizes parameters from the selected protein force field and uses GAFF or GAFF2 to resolve missing or flagged parameters. The hybrid parameter generation step also checks native Lennard–Jones and improper torsion parameters to reduce unintended changes to the protein force field.

---

## 1. Workflow

```text
Input residue or peptide
          |
          v
Residue identification and extraction
          |
          v
Connectivity and terminal detection
          |
          v
Residue preparation and capping
          |
          v
Partial-charge assignment
          |
          v
AMBER atom typing
          |
          v
PREPIN and separate FRCMOD generation
          |
          v
Selective hybrid FRCMOD generation
          |
          v
AMBER compatibility testing
```

The primary outputs are reusable AMBER PREPIN and hybrid FRCMOD files. Additional outputs include charged molecular structures, capped-residue libraries, compatibility-test topologies, metadata, execution logs, and timing reports.

---

## 2. Installation

Detailed installation and environment configuration instructions are provided in:

[Installation and environment setup guide](Installation/environment_setup.md)

### Software requirements

| Software | Purpose | Requirement |
|---|---|---|
| Python 3.10 or 3.11 | Main workflow | Required |
| AmberTools 24 | Charge assignment, atom typing, parameter generation, and topology preparation | Required |
| PyMOL | Molecular preparation, capping, and structure conversion | Required |
| ParmEd | Native AMBER parameter database parsing and hybrid parameter generation | Required |
| xTB | Geometry preparation for RESP calculations | RESP only |
| ORCA | Quantum-chemical calculations | RESP only |
| Multiwfn | RESP charge fitting | RESP only |
| pexpect | Multiwfn automation | RESP only |

The supplied environment definition uses Python 3.10 and AmberTools 24. The current examples were tested on Linux with Python 3.11.18, PyMOL 3.1.0, ParmEd and an external AMBER 24 installation. A fresh installation using the updated Conda environment has not been retested.

The required AmberTools executables include:

- `antechamber`
- `prepgen`
- `parmchk2`
- `tleap`
- `sqm`

The `AMBERHOME` environment variable must point to the AMBER or AmberTools installation directory. For Conda-installed AmberTools, use:

```bash
export AMBERHOME="$CONDA_PREFIX"
```

For an existing AMBER installation, use:

```bash
export AMBERHOME="/path/to/amber24"
export PATH="$AMBERHOME/bin:$PATH"
```

Replace `/path/to/amber24` with your installation path. The supplied `setup_env.sh` is intended for Conda-installed AmberTools; do not run it unchanged when using an external AMBER installation. PyMOL and ParmEd must be available to the active Python interpreter.

The parameter directory `$AMBERHOME/dat/leap/parm/` must contain `parm10.dat`, `parm19.dat`, `frcmod.ff14SB`, `frcmod.ff19SB`, `gaff.dat` and `gaff2.dat`.

Activate the configured TopFor environment before running the workflow:

```bash
conda activate topfor
```

From the TopFor repository root, make the launcher executable and add the repository to PATH using `chmod +x topfor` and `export PATH="$(pwd):$PATH"`.

Check the command-line interface:

```bash
topfor -h
```

---

## 3. Quick start

Unless otherwise specified, execute the following commands from the TopFor repository root.

### 3.1. Single mode

Single mode accepts individual residue structures in MOL2 or PDB format.

Example using N-methylleucine (MLE):

```bash
topfor \
    -i examples/single_mode/MLE.mol2 \
    -fa ff14SB \
    -fb gaff \
    -c bcc \
    -o output_MLE
```

Example using ALC:

```bash
topfor \
    -i examples/single_mode/ALC.mol2 \
    -fa ff14SB \
    -fb gaff \
    -c bcc \
    -o output_ALC
```

Multiple individual residue files can also be supplied:

```bash
topfor \
    -i examples/single_mode/*.mol2 \
    -o output_single
```

### 3.2. Batch mode

Batch mode is intended for parameterizing multiple residues and larger ncAA libraries.

The supplied batch example contains eight residues extracted from experimentally determined peptide structures:

```text
ABA  ALC  BMT  DAL  MLE  MVA  OIC  SAR
```

Run the complete example:

```bash
topfor \
    -b "examples/batch_mode/*.mol2" \
    -fa ff14SB \
    -fb gaff \
    -c bcc \
    -o output_batch
```

Batch mode accepts individual structure files, directories, glob patterns, and plain-text input lists.

```bash
topfor -b residues/
topfor -b "residues/*.mol2"
topfor -b residue1.mol2 residue2.mol2
topfor -b mol2_files.txt
```

A plain-text input list should contain one structure path per line. Lines beginning with `#` are treated as comments.

### 3.3. Peptide mode

Peptide mode automatically identifies and extracts noncanonical residues from a peptide MOL2 structure and generates the corresponding residue-level parameters.

Example using the linear peptide from PDB 3Q4L:

```bash
topfor \
    -p examples/peptide_mode/3q4l_peptide.mol2 \
    -fa ff14SB \
    -fb gaff \
    -c bcc \
    -o output_3q4l
```

Example using the cyclic peptide from PDB 1XQ7:

```bash
topfor \
    -p examples/peptide_mode/1xq7_peptide.mol2 \
    -fa ff14SB \
    -fb gaff \
    -c bcc \
    -o output_1xq7
```

Peptide mode uses residue connectivity to infer internal and terminal residue environments. Internal residues are generally capped with ACE and NME for charge derivation, whereas terminal residues are treated according to their detected chemical environments.

Peptide inputs should be provided in MOL2 format with consistent residue identifiers, atom names, and bond connectivity.

---

## 4. Command-line options

| Argument | Description | Default |
|---|---|---|
| `-i`, `--input` | Individual residue input file(s) | — |
| `-b`, `--batch` | Batch input files, directories, lists, or glob patterns | — |
| `-p`, `--peptide` | Peptide MOL2 input | — |
| `-t`, `--terminal` | Terminal treatment: `none`, `n`, `c`, `both` | `none` |
| `-fa`, `--forcefield1` | Protein force field: `ff14SB`, `ff19SB` | `ff14SB` |
| `-fb`, `--forcefield2` | General force field: `gaff`, `gaff2` | `gaff` |
| `-c`, `--charge` | Charge model: `bcc`, `abcg2`, `gas`, `resp` | `bcc` |
| `-nc`, `--net-charge` | Explicit integer net charge | Automatic assignment |
| `--default-net-charge` | Fallback net charge | `0` |
| `--map` | JSON file containing residue-specific overrides | None |
| `-o`, `--out` | Output directory | Current directory |
| `-h`, `--help` | Display command-line help | — |

The three input modes (`-i`, `-b`, and `-p`) are mutually exclusive.

---

## 5. Force-field selection

TopFor supports the following protein force-field options:

- AMBER ff14SB
- AMBER ff19SB

The general force-field parameter databases available for supplementary parameter assignment are:

- GAFF
- GAFF2

The default combination is ff14SB and GAFF.

```bash
topfor -i examples/single_mode/MLE.mol2 \
    -fa ff14SB -fb gaff
```

To select ff19SB and GAFF2:

```bash
topfor -i examples/single_mode/MLE.mol2 \
    -fa ff19SB -fb gaff2
```

### Hybrid parameter generation

TopFor runs `parmchk2` with the selected protein and general force-field databases using the same AMBER-typed residue. The protein-derived FRCMOD is used as the starting point for the hybrid file.

- Flagged parameter groups are replaced with valid corresponding GAFF or GAFF2 parameters when available.
- For flagged Lennard–Jones parameters, native protein parameters are considered before general force-field alternatives.
- Default improper torsion entries are checked against native protein parameters. Unambiguous conflicts are removed; equivalent entries and entries without an unambiguous native match are retained.
- Parameter groups that cannot be resolved are reported.

The final hybrid file is named `RES_ff14SB.frcmod` or `RES_ff19SB.frcmod`, depending on the selected protein force field. The original protein-derived and general force-field files are retained for inspection, together with a JSON report of the hybrid generation step.

Use the final hybrid FRCMOD for system assembly. Do not load the raw protein-derived or general force-field FRCMOD alongside it. Inspect the generated parameters before production MD, since supplementary parameters can affect other atoms sharing the same atom types.

For ff19SB, TopFor uses conventional non-CMAP parameters for ncAAs; standard residues retain their native ff19SB treatment.

---

## 6. Partial-charge assignment

Four partial-charge assignment methods are available.

| Option | Charge model |
|---|---|
| `bcc` | AM1-BCC |
| `abcg2` | ABCG2 |
| `gas` | Gasteiger |
| `resp` | Restrained electrostatic potential (RESP) |

AM1-BCC is the default charge model.

```bash
topfor -i examples/single_mode/MLE.mol2 -c bcc
```

Alternative charge models:

```bash
topfor -i examples/single_mode/MLE.mol2 -c abcg2

topfor -i examples/single_mode/MLE.mol2 -c gas

topfor -i examples/single_mode/MLE.mol2 -c resp
```

The RESP workflow requires xTB, ORCA, and Multiwfn. Their installation and executable configuration are described in the installation guide.

### RESP executable configuration

For RESP calculations, users can specify the executable paths
according to their local installations:

```bash
export NSAA_XTB_EXE="/path/to/xtb"
export NSAA_ORCA_EXE="/path/to/orca"
export NSAA_ORCA_2MKL_EXE="/path/to/orca_2mkl"
export NSAA_MULTIWFN_EXE="/path/to/Multiwfn_noGUI"
export Multiwfnpath="/path/to/multiwfn"
```

Replace the example paths with your own installation paths.
Explicit executable paths are needed when the programs cannot
be located automatically.

The number of ORCA processes can be set using
`NSAA_RESP_NPROCS` (default: 4). The automatically assigned
spin multiplicity can be overridden using
`NSAA_RESP_MULTIPLICITY`.

See the installation guide for further RESP configuration.

### Explicit net charge

TopFor attempts to determine the appropriate residue net charge automatically. Users can override this assignment when the desired protonation state is known.

```bash
topfor \
    -i examples/single_mode/MLE.mol2 \
    -nc 0
```

For a positively charged residue:

```bash
topfor -i residue.mol2 -nc 1
```

For a negatively charged residue:

```bash
topfor -i residue.mol2 -nc -1
```

Automatic charge assignment does not replace chemical inspection of the intended protonation state.

---

## 7. Terminal residue treatment

TopFor supports different residue environments through the `-t` or `--terminal` argument.

| Terminal option | Intended residue environment |
|---|---|
| `none` | Internal peptide residue |
| `n` | N-terminal residue |
| `c` | C-terminal residue |
| `both` | Free amino acid |

### Internal residue

```bash
topfor -i residue.mol2 -t none
```

### N-terminal residue

```bash
topfor -i residue.mol2 -t n
```

ACE capping is omitted to preserve the N-terminal chemical environment.

### C-terminal residue

```bash
topfor -i residue.mol2 -t c
```

The terminal OXT atom is preserved when present, and NME capping is omitted.

### Free amino acid

```bash
topfor -i residue.mol2 -t both
```

The input structure must represent the intended chemical environment. Terminal options should not be interpreted as a general procedure for reconstructing missing terminal atoms or determining protonation states.

In peptide mode, terminal environments are inferred automatically from the input connectivity. In single and batch modes, users should explicitly specify the intended terminal treatment when necessary.

---

## 8. Input preparation

Correct input chemistry is essential for reliable parameter generation.

Before running TopFor, inspect:

- Bond connectivity and bond orders.
- Atom names and residue identifiers.
- Stereochemistry.
- Protonation state and formal charge.
- Backbone and terminal atom assignments.
- Missing or incorrectly assigned atoms.

For conventional amino acid backbones, the standard atom names `N`, `CA`, `C`, `O`, and `OXT`, where applicable, are recommended.

Unique three-letter alphabetic residue identifiers are recommended for noncanonical amino acids. Numeric or alphanumeric residue identifiers may introduce ambiguities during residue parsing, template generation, or AMBER LEaP processing.

Atom names must be unique within each residue. Unusual atom names may require correction before parameterization.

Residue identifiers must remain consistent between input structures, generated templates, and subsequent AMBER system preparation.

---

## 9. Residue-specific overrides

For residues requiring manual treatment, TopFor accepts a JSON mapping file through `--map`.

Example `residue_map.json`:

```json
{
  "MLE": {
    "head": "N",
    "tail": "C",
    "mainchain": ["CA"],
    "net_charge": 0,
    "pre_head_type": "C",
    "post_tail_type": "N"
  },
  "PCA": {
    "head": "NONE",
    "tail": "C",
    "net_charge": 0
  }
}
```

The supported fields are:

| Field | Description |
|---|---|
| `head` | Upstream connection atom; `NONE` suppresses ACE capping |
| `tail` | Downstream connection atom; `NONE` suppresses NME capping |
| `mainchain` | Ordered list of atoms between the head and tail |
| `net_charge` | Explicit residue net charge |
| `pre_head_type` | Expected upstream AMBER atom type |
| `post_tail_type` | Expected downstream AMBER atom type |

Only the fields requiring manual overrides need to be specified.

Run TopFor using the mapping file:

```bash
topfor \
    -i examples/single_mode/MLE.mol2 \
    --map residue_map.json
```

---

## 10. Output files

TopFor creates an individual output directory for each processed residue.

A representative output structure is:

```text
output_MLE/
├── MLE/
│   ├── residue.mol2
│   ├── residue_capped.mol2
│   ├── MLE_capped.mol2
│   ├── MLE.ac
│   ├── MLE.mc
│   ├── MLE.prepin
│   ├── MLE_ff14SB.frcmod
│   ├── MLE_ff14SB_raw.frcmod
│   ├── MLE_gaff.frcmod
│   ├── MLE_hybrid_report.json
│   ├── MLE_capped.lib
│   ├── MLE_test_ff14SB.leap.in
│   ├── MLE_test_ff14SB.prmtop
│   ├── MLE_test_ff14SB.inpcrd
│   ├── MLE_test_ff14SB.log
│   ├── MLE_test_gaff.leap.in
│   ├── MLE_test_gaff.prmtop
│   ├── MLE_test_gaff.inpcrd
│   ├── MLE_test_gaff.log
│   ├── MLE.log
│   ├── residue_meta.json
│   └── residue_timing.json
├── successful_residues.txt
├── failed_residues.txt
└── topfor_timing.json
```

Additional intermediate files may be generated depending on the selected charge model and parameterization workflow.

### Primary parameter files

| File | Description |
|---|---|
| `RES.prepin` | Reusable AMBER residue template |
| `RES_ff14SB.frcmod` | Final hybrid parameters for system assembly |
| `RES_ff14SB_raw.frcmod` | Original protein-derived parameters |
| `RES_gaff.frcmod` | Original general force-field parameters |
| `RES_hybrid_report.json` | Parameter replacements, native parameter checks and unresolved groups |
| `RES_capped.mol2` | Charged capped-residue structure |
| `RES_capped.lib` | AMBER library of the capped residue |

The FRCMOD filenames depend on the selected force fields.

### Compatibility-test files

Two residue-level compatibility tests are performed with the selected protein and general force fields loaded: one using the final hybrid FRCMOD and one using the original general force-field FRCMOD. Both tests must succeed for residue-level parameterization to be reported as successful.

They are not intended to replace independent preparation of complete peptide or protein–peptide systems for production MD simulations.

### Metadata and execution reports

The `residue_meta.json` file records information associated with residue preparation, including:

- Head and tail atom assignments.
- Main-chain connectivity.
- Net charge and charge-assignment method.
- Terminal classification.
- Applied molecular caps.
- OXT preservation.
- Charge-backend information.
- Validation warnings.

The `successful_residues.txt` and `failed_residues.txt` files summarize residue-level processing outcomes.

Failed residue working directories are retained under `failed/` to facilitate troubleshooting.

The `topfor_timing.json` file records the operating mode, charge method, successful and failed residues, and total execution time.

---

## 11. Whole-peptide AMBER compatibility testing

In peptide mode, TopFor performs an additional whole-peptide AMBER compatibility test following residue-level parameterization.

When successful, the following files are generated:

```text
output_peptide/
├── peptide_amber_compatibility/
│   ├── peptide_input.pdb
│   ├── peptide_leap.in
│   ├── peptide_test.prmtop
│   ├── peptide_test.inpcrd
│   ├── peptide_compatibility.log
│   ├── peptide_validation.txt
│   └── leap.log
└── peptide_compatibility_timing.json
```

This test uses the generated PREPIN files and final hybrid FRCMOD files to assemble an AMBER peptide topology. It checks inter-residue connectivity against the input MOL2 structure, including ring closure for conventional head-to-tail cyclic peptides.

Peptides containing ester linkages, unconventional cyclization patterns, or other nonstandard inter-residue connections may require manual intervention.

Failure of the whole-peptide compatibility test does not necessarily indicate failure of individual residue parameterization.

The compatibility-test topologies are not production-ready MD systems. Inspect the coordinates and resolve any steric clashes before MD.

---

## 12. Preparation of production MD systems

For production molecular dynamics simulations, users should independently prepare their peptide or protein–peptide systems using AMBER LEaP.

Load the generated PREPIN files and final hybrid FRCMOD files with the corresponding protein and general force fields. The raw FRCMOD files are not needed for this assembly.

An illustrative LEaP input is:

```text
source leaprc.protein.ff14SB
source leaprc.gaff

loadamberprep MLE.prepin
loadamberparams MLE_ff14SB.frcmod

peptide = loadPdb peptide.pdb

check peptide
charge peptide

saveamberparm peptide peptide.prmtop peptide.inpcrd
quit
```

The required residue templates, parameter files, force fields, and covalent connections depend on the specific system.

Before production MD simulations, inspect:

- Parameter completeness.
- Residue and atom identities.
- Covalent connectivity.
- Net charge.
- Bonded and nonbonded parameters.
- Nonstandard inter-residue linkages.
- Consistency with the selected force fields.

Solvation, ion addition, energy minimization, equilibration, and production MD simulations should be performed separately.

---

## 13. Examples

The repository contains input structures and reference outputs for all three operating modes.

```text
examples/
├── single_mode/
│   ├── ALC.mol2
│   ├── MLE.mol2
│   ├── results_ALC/
│   └── results_MLE/
├── batch_mode/
│   ├── ABA.mol2
│   ├── ALC.mol2
│   ├── BMT.mol2
│   ├── DAL.mol2
│   ├── MLE.mol2
│   ├── MVA.mol2
│   ├── OIC.mol2
│   ├── SAR.mol2
│   └── results/
└── peptide_mode/
    ├── 3q4l_peptide.mol2
    ├── 1xq7_peptide.mol2
    ├── results_3q4l/
    └── results_1xq7/
```

### Functional tests

The supplied examples were run with ff14SB, GAFF and AM1-BCC using AMBER 24.

| Example | Residue parameterizations | Successful | Failed |
|---|---:|---:|---:|
| Single mode (ALC and MLE) | 2 | 2 | 0 |
| Batch mode | 8 | 8 | 0 |
| 3Q4L | 2 | 2 | 0 |
| 1XQ7 | 6 | 6 | 0 |
| Total | 18 | 18 | 0 |

The counts include repeated residues across separate runs. Both peptide assemblies passed the connectivity checks.

| PDB | Peptide type | Expected inter-residue bonds | Bonds present | LEaP errors |
|---|---|---:|---:|---:|
| 3Q4L | Linear | 5 | 5 | 0 |
| 1XQ7 | Head-to-tail cyclic | 11 | 11 | 0 |

The 3Q4L peptide has a net charge of −2. LEaP reported close contacts involving hydrogen atoms in 1XQ7. These structures require the usual coordinate inspection and preparation before MD.

### Repeating the peptide assembly tests

The supplied `peptide_leap.in` scripts use relative paths. Run them from their respective `peptide_amber_compatibility` directories. For example, from the repository root:

```bash
cd examples/peptide_mode/results_3q4l/peptide_amber_compatibility
tleap -f peptide_leap.in
```

This command overwrites the corresponding test topology and coordinate files. Copy the example directory first if you want to retain the distributed outputs.

Absolute paths in the distributed logs and JSON reports have been anonymized. These files record the original runs and may refer to the original output directory names. To generate reports for your own installation, repeat the commands in Section 3.

The examples test software execution and topology assembly. The broader scientific validation is described in the associated manuscript and supplementary data.

---

### Automated regression tests

The tests/ directory contains nine regression tests for hybrid
parameter selection and one test covering 15 MOL2 element-recognition
cases in the RESP workflow.

Run the tests from the TopFor repository root:

    python -m unittest discover -s tests -p 'test_*.py' -v

All ten tests passed during development of v1.1.0.
These targeted tests complement the functional examples and
scientific validation.

---

## 14. Limitations

TopFor relies on the atom-typing, charge-assignment, and parameter-assignment algorithms implemented in AmberTools and the selected force-field databases.

Consequently, its applicability depends on the chemical coverage of these underlying methods.

Certain noncanonical amino acids containing uncommon chemical functionalities may produce missing or poorly estimated parameters. Generated FRCMOD files should therefore be inspected for missing parameters, zero-valued force constants, and parameter revision warnings such as:

```text
ATTN, need revision
```

Known limitations include:

- Uncommon chemical functionalities may cause charge-assignment or atom-typing failures.
- Certain atom types may lack appropriate bonded or Lennard-Jones parameters.
- Automatically assigned protonation states may require manual correction.
- Incorrect input bond orders or atom names can affect parameter generation.
- Nonstandard inter-residue linkages may require manual topology preparation.
- Successful topology generation does not establish the physical accuracy of every assigned parameter.

In the broader validation dataset, the nitro-containing residue NIY required manual assistance. The additional side-chain-to-backbone crosslink in rufomycin (6CN8) requires joint parameterization beyond the automated residue-level workflow. Inter-residue ester linkages in depsipeptides also require manual treatment. Automatic charge assignment is not a pKa prediction method.

The AMBER compatibility tests provide numerical and structural consistency checks but do not replace dedicated force-field validation or comparison against experimental or quantum-chemical reference data.

The documented and validated scope of this release is AMBER parameter generation using ff14SB or ff19SB together with GAFF or GAFF2. GROMACS export is not supported by the current command-line interface.

---

## 15. Repository organization

```text
TopFor/
├── examples/
│   ├── single_mode/
│   ├── batch_mode/
│   └── peptide_mode/
├── Installation/
│   ├── environment.yml
│   ├── environment_setup.md
│   └── setup_env.sh
├── modules/
│   ├── __init__.py
│   ├── residue_processor.py
│   ├── peptide_splitter.py
│   ├── capping.py
│   ├── pdb_to_mol2.py
│   ├── mol2_to_pdb.py
│   ├── mol2_utils.py
│   ├── prepgen_writer.py
│   ├── antechamber_runner.py
│   ├── hybrid_parameters.py
│   ├── peptide_assembler.py
│   ├── gromacs_converter.py
│   └── resp_workflow.py
├── tests/
│   ├── test_hybrid_parameters.py
│   └── test_resp_elements.py
├── main.py
├── topfor
├── CHANGELOG.md
└── README.md
```

### Module descriptions

| Module | Function |
|---|---|
| `main.py` | Command-line interface and workflow coordination |
| `residue_processor.py` | Residue preparation and charge assignment |
| `peptide_splitter.py` | Noncanonical residue identification and extraction |
| `capping.py` | Molecular capping and terminal treatment |
| `pdb_to_mol2.py` | PDB-to-MOL2 conversion |
| `mol2_to_pdb.py` | MOL2-to-PDB conversion |
| `mol2_utils.py` | Molecular structure parsing and utility functions |
| `prepgen_writer.py` | Main-chain definition and PREPIN preparation |
| `antechamber_runner.py` | AMBER atom typing, parameter generation, and residue compatibility testing |
| `hybrid_parameters.py` | Selective hybrid parameter generation and native parameter checks |
| `peptide_assembler.py` | Whole-peptide AMBER compatibility testing |
| `resp_workflow.py` | RESP charge-assignment workflow |
| `gromacs_converter.py` | Retained internal conversion module; not part of the supported command-line workflow |

---

## 16. Citation

If you use TopFor in your research, please cite the associated publication.

TopFor is currently available as a bioRxiv preprint.

DOI: 10.64898/2026.10.05.756260

The final journal publication reference will be added upon publication.

---

## 17. Feedback and contributions

Bug reports, feature requests, and reproducible examples of unsuccessful parameterization are welcome through the GitHub Issues section.

When reporting an issue, please provide the input structure, command-line arguments, software versions, and relevant execution logs.
