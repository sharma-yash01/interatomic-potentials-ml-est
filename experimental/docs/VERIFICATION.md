# Software verification

Date: 2026-11-29.

- 27 unit tests pass. Source: `runs/synthetic-001/unit-tests.log`.
- The synthetic objective decreases from 0.38 to 0.000147340391605304. Source: `runs/synthetic-001/metrics.json`.
- The synthetic run uses zero GPU-hours. Source: `runs/registry/synthetic-001.json`.
- Both original checkpoint hashes match `../materials/models/manifest.json`.
- The Slurm script passes `bash -n`.
- The source passes Python compilation and `git diff --check`.

The local tests use native ARM Python, NumPy 2.2.3, PyYAML 6.0.2 and Torch 2.10.0.
ASE and MACE are absent locally. Their adapters have not passed an integration test.
The optional physics dependency pins describe the target environment, not the local test environment.
Run artifacts are local and ignored by Git. They contain no scientific benchmark results.
No test structures, published prediction tables or held-out properties were evaluated.
No GPU job was submitted. No baseline model was changed.

The implementation adds the development pipeline. No parent MLIP comparison is available.
Recover the development inputs before the first scientific run.
