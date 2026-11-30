# Implementation status

The code implements a development foundation for phases P0–P2. It does not establish a scientific result or complete P1.

| Plan requirement | Implementation | Remaining gate |
| --- | --- | --- |
| Artifact recovery | Model hash verifier; original artifacts remain intact | Recover raw data, seeds, logs, EMA identity and source protocols |
| Four partitions | Three development roles; test access is rejected | Obtain independent fitness and validation structures |
| Leakage audit | Parent overlap and periodic geometry checks | Audit permutations, lattice equivalence and official overlap using approved provenance |
| E/F/S harness | Per-structure errors, group metrics, failures and runtime | Reproduce both baselines on permitted development data |
| Physics | ASE relaxation, elastic tensor fits, NVT/NVE, diatomics, force/invariance checks | Recover references; test adapters with ASE/MACE; verify stress derivatives and accelerated execution |
| Fitness | Frozen scales, weights, E/F/S anchors and hard bounds | Derive scales and thresholds from baseline development observations |
| ES | Antithetic Gaussian coordinate subspace, shared seeds, constrained center updates, immutable restart state | Measure signal, cost and population parallel efficiency |
| Controls | Random search and a generic supervised gradient step | Integrate architecture-specific replay loss and full optimizer checkpoints |
| Controller | Typed fidelity decisions, deterministic validation, fallback and shadow traces | Obtain disjoint traces and paired online evidence |
| Statistics | Paired run bootstrap and strong-scaling calculation | Measure 3–5 independent optimization seeds |
| Registry | Immutable records, identity hashes and selected coordinate artifacts | Import baseline lineage after recovery |
| CARC | Array of three independent seed runs; utilization logs | Validate site allocation and stage recovered data on scratch |
| Benchmark | Contract validator and upstream export validation boundary | Pin revision; review eligibility; implement task-specific upstream adapters |
| Phonons / conductivity / thermal expansion / defects | Reserved; no implementation or data access | Freeze independent protocols and reference sources |
| Release | Package, CLI, tests and documented commands | Complete official coverage, model card and publication review |

The current optimizer evaluates population members sequentially inside each seed job. Population-level Slurm/MPI execution remains necessary before scale studies.
The GPU budget stops new evaluations. A calculator or physics call can exceed that budget; Slurm supplies the hard job limit.
The registry records development validation metrics. These metrics are not headline results.
Model coordinate artifacts reconstruct a candidate from its original checkpoint, parameter names and coordinate indices.
No checkpoint serialization replaces the original model.

## Protocol contract

Development JSON contains `split`, `reference`, `units`, `duplicate_tolerance_angstrom` and `structures`.
Each structure contains `id`, `parent`, `group`, `numbers`, `positions`, `cell`, `pbc`, `energy`, `forces` and `stress`.
Arrays use Cartesian coordinates. Reference stress is a symmetric 3×3 tensor with tension-positive ASE convention.
`physics_es.data.UNITS` defines the exact unit labels. PBEsol and PBE(+U) references require separate runs.
Isolated E0 references do not enter the multiatom evaluator.

Elasticity requires `strain_amplitudes`, `relax_internal`, `fmax_eV_A`, `max_steps` and `reference_eV_A3`.
The reference tensor has six rows and columns in ASE Voigt order.
Use an equilibrium reference structure before elastic evaluation.
Short MD requires `ensemble: NVT_then_NVE`, `temperature_K`, `timestep_fs`, `friction_per_fs`, `equilibration_steps` and `production_steps`.
Also supply `minimum_distance_A`, `coordination_cutoff_A` and `coordination_range`.
The drift estimator fits total energy per atom against production time in ps.
The trace records each step. A survivor has a right-censored observation time.
A structure criterion can indicate a physical transition; it does not prove a potential failure.

## Audit constraints

The root `PLAN.md` and `EVALUATION.md` were absent at implementation time.
The supplied `plans/v1-plan.md`, `AGENTS.md` and `AUDIT_REPORT.md` supplied the available scope and audit constraints.
The official contribution page was inaccessible during this implementation.
The [upstream README](https://raw.githubusercontent.com/janosh/matbench-discovery/main/readme.md) confirms the broad task scope and official DFT hull requirement.
The benchmark template remains blocked; it does not claim eligibility or schema compliance.

## Next execution plan

Goal: Validate the pilot pipeline with independent development data.
Inputs: Original models, recovered data, baseline logs and reference protocols.
Steps:
1. Recover the original data and protocol files.
2. Audit the development partitions and provenance.
3. Reproduce both baselines through the common harness.
4. Freeze the physics protocols and fitness specification.
5. Measure one candidate cost within a Slurm allocation.
6. Compare the methods with equal budgets and paired seeds.
Verification: Save the metrics, logs, config, hashes and registry records.
Stop condition: Stop if an audit gate fails or a compute budget expires.
Cost: No GPU cost has been measured.
