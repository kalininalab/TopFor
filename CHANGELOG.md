# Changelog

## v1.1.0

### Force-field parameter generation
- Unified MOL2 element recognition across residue preparation and RESP workflows to prevent incorrect interpretation of Tripos atom subtypes during quantum-chemical input generation.
- Introduced protein-first hybrid FRCMOD generation, replacing flagged parameter groups selectively with valid GAFF/GAFF2 alternatives rather than loading both generated FRCMOD files sequentially.
- Added native Lennard–Jones parameter inheritance, including atom-type equivalences and intentional zero-LJ hydrogen definitions.
- Added conservative protection against conflicting default improper torsions. Entries conflicting with an unambiguous native match are omitted; equivalent, unmatched and ambiguous entries are retained.
- Added JSON parameter-selection reports and explicit failure when unresolved flagged groups remain.
- Clarified ff19SB treatment: newly parameterized ncAAs use conventional CX backbone torsions without residue-specific CMAP corrections; standard residues retain native ff19SB treatment.

### Workflow and documentation
- Added execution-time tracking for individual parameterization stages and overall workflow runtime, with structured JSON timing reports to facilitate performance analysis and high-throughput benchmarking.
- Revised residue preparation, capping, atom naming and typing, template generation, peptide extraction and assembly workflows.
- Distinguished auxiliary capped-molecule compatibility-test topologies from reusable PREPIN/hybrid FRCMOD files and assembled peptide topologies.
- Updated installation instructions, environment configuration and command-line documentation.
- Replaced legacy MVA example outputs with examples for Single, Batch and Peptide modes.
- Clarified that GROMACS conversion is outside the supported workflow.

### Validation and regression checks
- Added regression testing for RESP element recognition across 15 representative MOL2 atom types.
- Added executable regression checks for hybrid parameter priority, fallback, unresolved parameters, native LJ inheritance and improper torsion conflict handling.
- Expanded manuscript validation to include native parameter preservation, standard amino acid reference comparisons, diverse peptide assembly, representative MD simulations and high-throughput benchmarking. Associated validation data are supplied separately with the manuscript.
- Documented AMBER/AmberTools versions and retained LEaP numerical conventions in the Supporting Information.

### Known limitations
- Automated parameterization of nonstandard inter-residue linkages, including ester bonds and additional covalent crosslinks, is not supported.
- Input atom naming, protonation states and unusual functional groups may require manual inspection.
- The hybrid parameter regression tests use synthetic fixtures and mocked native parameter loaders. The RESP regression test evaluates element recognition. These tests do not establish energy/force equivalence or replace full AMBER topology validation.

## v1.0.0

- Previous archived release; retained for reproducibility.
