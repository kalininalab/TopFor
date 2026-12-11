# Hybrid parameter regression tests

From the TopFor repository root, in the configured TopFor Python environment, run:

```bash
python -m unittest discover -s tests -p 'test_*.py' -v
```

Nine tests exercise the actual hybrid FRCMOD generator using temporary synthetic input files and mocked native parameter loaders. No AMBER executables, MD simulations or quantum calculations are invoked by the tests. The configured environment may still be needed for package imports.

The checks assert protein-first selection, GAFF fallback, failure on unresolved parameters, native LJ inheritance (including zero-LJ hydrogen), and conflicting, equivalent, unmatched and ambiguous improper handling. They also check consistency of the JSON summary and the absence of an output FRCMOD on failure in a fresh directory.

These are algorithm-level regression checks, not tests of ParmEd database parsing, LEaP assembly, CMAP preservation or energy/force equivalence. The broader validation datasets accompanying the manuscript provide separate topology-level and application evidence.
