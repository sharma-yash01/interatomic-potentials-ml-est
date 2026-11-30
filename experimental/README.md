# Physics-reward post-training for interatomic potentials

**CSCI 596 · SiC pilot · Implementation status: November 29, 2026**

This package adds the development foundation for physics-reward post-training of MACE interatomic potentials.
It implements parts of phases P0–P2 in the [v1 plan](../../plans/v1-plan.md).
**The current result is a tested software foundation. No improvement in a real interatomic potential has been demonstrated.**

## Research question

Can evolution strategies (ES) improve a pretrained potential through physical objectives while preserving its energy, force and stress accuracy?

An interatomic potential predicts atomic energies and the forces that drive molecular dynamics (MD).
Low prediction error alone does not establish reliable behavior during a simulation.
ES can optimize an objective without derivatives through its evaluation procedure, including relaxation and MD.

Silicon carbide (SiC), with PBEsol density-functional-theory references, is the initial pilot.
The longer-term target is broad evaluation through Matbench Discovery. Success on SiC alone cannot establish universal performance.
ES does not inherently make model inference faster; accuracy, physical reliability and compute cost require separate measurements.

## What changed

The existing `materials/` directory supplies two baseline checkpoints, their identity manifest, documentation and historical results.
It does not contain the development structures or executable baseline pipeline needed for reproduction.
The new `experimental/` package adds the infrastructure below. The original checkpoints and materials artifacts remain unchanged.

| Plan area | Implementation | Current limit |
| --- | --- | --- |
| Data separation (§4) | Explicit train, fitness and validation roles; unit, shape, PBC and reference checks; parent and periodic geometry overlap checks | No development data recovered; geometry checks do not cover atom permutations or cell-basis equivalence |
| Evaluation (§5) | Energy/force/stress (E/F/S) errors, group metrics, complete attempt records, failure status and runtime | Baseline inference reproduction remains pending |
| Physics (§5) | ASE relaxation, elasticity, short MD, diatomic scans, force derivative and invariance checks | Adapters exist but lack ASE/MACE integration tests |
| Fitness and ES (§6A) | Normalized objective, hard E/F/S bounds, antithetic perturbations, fixed parameter subspace and restart state | Full physics protocols and baseline-derived thresholds remain unavailable |
| Optional controller (§6B) | Typed fidelity decisions, resource checks, fallback and shadow traces | No learned controller was trained or evaluated online |
| Comparisons (§7) | Random search, a generic supervised gradient step and paired bootstrap intervals | Full gradient/replay integration and matched-budget experiments remain pending |
| Reproducibility (§5, §9) | Immutable JSON artifacts, version registry, identity hashes and a CARC seed-array template | Population members run sequentially within each seed job |
| Official benchmark (§3, §10) | Manifest template, contract checks and an export interface requiring upstream validation | Revision, eligibility and official task adapters remain incomplete |

## How the development loop works

```mermaid
flowchart LR
    A[Original checkpoint] --> B[Fixed parameter subspace]
    B --> C[Paired positive and negative perturbations]
    C --> D[Fitness structures: E/F/S and optional physics]
    D --> E[Regression bounds and scalar score]
    E --> F[ES center proposal]
    F --> G{Feasible and improved?}
    G -- Yes --> H[Accept center]
    G -- No --> I[Retain center]
    H --> B
    I --> B
    H --> J[Independent validation after optimization]
    I --> J
    J --> K[Artifacts and version registry]
```

For each generation, ES samples Gaussian directions and evaluates both signs with a common evaluation seed.
Only the configured parameter coordinates change. The model retains its energy-based force and stress interface.
A proposal replaces the current center only when it satisfies the constraints and improves the fitness score.
The optimizer saves its random state, coordinates and evaluation records for restart with `--restart_latest`.

The score has the form

\[
J = \sum_k w_k\,\frac{m_k}{s_k}, \qquad \text{lower is better}.
\]

Here, \(m_k\) is a metric, \(s_k\) is its frozen normalization scale, and \(w_k\) is its weight.
E/F/S anchors are mandatory. Eligible optional terms include elastic discrepancy, short-MD drift and MD failure.
A failed evaluation or violated bound makes a candidate ineligible and assigns a finite penalty.
The draft pilot config contains E/F/S terms only; the complete physics reward still requires recovered protocols and references.

## Scientific safeguards

- **Fitness and validation are separate.** The ES reward accepts only the fitness partition. Independent validation records the final development outcome.
- **Test access is rejected.** The development interface provides no official test reader.
- **Score is separate from report.** Fitness properties cannot serve as headline evidence of generalization.
- **Failures remain visible.** Every attempted structure retains a record. Incomplete E/F/S coverage produces no aggregate metric.
- **References remain explicit.** PBEsol and PBE(+U) data require separate reference treatments; units and stress conventions are checked.
- **Artifacts preserve lineage.** Run records include configuration, model/data/environment hashes, seeds, metrics and selected output hashes.

Defects, thermal expansion, phonons and long MD remain outside the pilot reward.
Final claims require independent evaluation, equal method budgets and 3–5 paired optimization seeds.
The existing single-seed baselines do not establish a matched causal comparison.

## What has been verified

The [verification record](docs/VERIFICATION.md) documents these checks:

| Check | Observation | Interpretation |
| --- | --- | --- |
| Unit tests | **27 pass** | Covers data checks, metric weights, fitness bounds, immutable files, restart recovery, controls and parameter masks |
| Synthetic ES example | Objective decreases from **0.38 to 0.00014734** over 20 generations | Demonstrates optimization on a quadratic objective; no MLIP accuracy claim |
| Baseline identity | Both checkpoint hashes match the [original manifest](../materials/models/manifest.json) | Confirms artifact identity; does not reproduce predictions |
| Static checks | Python compilation, Slurm shell syntax and whitespace checks pass | Checks basic code and script validity |

Synthetic metrics reside in `runs/synthetic-001/metrics.json`; its registry record resides in `runs/registry/synthetic-001.json`.
The test log resides in `runs/synthetic-001/unit-tests.log`. These local artifacts are ignored by Git.
No GPU job was submitted. No test structures, historical prediction tables or held-out properties were evaluated.

## Class demonstration

Prerequisite: Python 3.11 or later with a native interpreter for the host architecture.
The commands below start from the directory that contains `interatomic-potentials-ml-est`.

1. Create a virtual environment.
2. Install the package.
3. Run the unit tests.
4. Verify the original model hashes.
5. Run the synthetic example in a new output directory.

```sh
cd interatomic-potentials-ml-est/experimental
python -m venv .venv
. .venv/bin/activate
python -m pip install -e .
python -m unittest discover -s tests -v
physics-es verify-models --materials ../materials
physics-es smoke --config configs/smoke.yaml --output runs/class-demo-001
```

The CLI prints the final objective, coordinates, generation and random state.
The synthetic example requires no MACE checkpoint, materials dataset or GPU.
If the output directory exists, choose a new directory or resume with the same config and `--restart_latest`.
The original local verification used `/usr/bin/arch -arm64 python3` with `PYTHONPATH=src`.

## Repository guide

| Path | Purpose |
| --- | --- |
| [src/physics_es/](src/physics_es/) | Evaluation, physics adapters, fitness, ES, controls, statistics and registry |
| [tests/](tests/) | Core and control unit tests |
| [configs/smoke.yaml](configs/smoke.yaml) | Reproducible synthetic CPU example |
| [configs/pilot.yaml](configs/pilot.yaml) | Draft SiC development run; intentionally blocked |
| [configs/benchmark.yaml](configs/benchmark.yaml) | Incomplete official benchmark contract |
| [slurm/pilot.sbatch](slurm/pilot.sbatch) | Three independent seed jobs with GPU utilization logs |
| [docs/IMPLEMENTATION.md](docs/IMPLEMENTATION.md) | Detailed scope, data schema, physics protocol fields and unresolved gates |
| [docs/VERIFICATION.md](docs/VERIFICATION.md) | Verification evidence and environment limitations |

## Next scientific run

**Research runs remain blocked** by missing development structures, baseline provenance and frozen physics references.
P1 is incomplete: no real candidate cost, registered scientific iteration or parallel-efficiency measurement is available.
Official phonon/thermal-conductivity workflows and complete benchmark coverage also remain unimplemented.

Goal: Validate the pilot pipeline with independent development data.
Inputs: Original checkpoints, recovered data, baseline logs and reference protocols.
Steps:
1. Recover the original data, provenance and protocol files.
2. Audit the partitions and reference conventions.
3. Test the ASE/MACE adapters and reproduce both baselines through the common harness.
4. Freeze the parameter mask, physics protocols, fitness scales and regression bounds.
5. Measure one candidate cost within a Slurm allocation.
6. Compare the methods with equal budgets and paired seeds.
Verification: Save the configuration, logs, metrics, hashes and registry records.
Stop condition: Stop if an audit gate fails or the compute budget expires.
Cost: Real-model GPU cost remains unmeasured.

Warning: Obtain approval before any job exceeds four GPU-hours.

After the gates pass, install the physics dependencies with `python -m pip install -e '.[physics]'`.
Copy `configs/pilot.yaml` to a new version config.
Replace its draft values and set `status: frozen` only after the audit.
Run the CLI within a Slurm allocation:

```sh
physics-es run --config configs/my-version.yaml --output /scratch/USER/runs/my-version
# Resume with the same configuration, inputs and environment.
physics-es run --config configs/my-version.yaml --output /scratch/USER/runs/my-version --restart_latest
```

Relative input paths refer to the current directory.
Each run preserves its resolved config, environment, split audit, evaluations and optimizer state.
Selected artifacts contain coordinates relative to the original checkpoint and independent validation metrics.

For the CARC array, provide `seed-0.yaml` through `seed-2.yaml` with unique version IDs.
Supply `EXPERIMENT_ROOT`, `RUN_ROOT` and `CONFIG_ROOT` through the submission environment.
The template requests one L40S per seed job. Slurm supplies the hard time limit; an individual evaluation can exceed the software budget.

## Environment and reproducibility limits

[pyproject.toml](pyproject.toml) pins NumPy 2.2.3 and PyYAML 6.0.2.
The optional physics dependencies pin ASE 3.29.0, MACE 0.3.16 and Torch 2.8.0, following the recorded baseline versions.
The local tests used Torch 2.10.0; ASE and MACE were absent. The target physics environment has not been validated.

CUDA, the driver and LAMMPS require a separate CARC environment record.
No verified container or transitive dependency lock is available.
The ASE adapters do not require LAMMPS; runtime records include its version when installed.
