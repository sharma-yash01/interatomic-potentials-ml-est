# Run the materials module

All commands below run from `materials/`. The full simulation workflow targets Linux with a CUDA GPU; CPU prediction and plotting can run separately. Python 3.12 was used for the recorded evaluations. The software versions are pinned in requirements.txt; install a PyTorch 2.8 build suitable for your CPU/CUDA environment before the remaining dependencies.

```bash
python -m pip install -r requirements.txt
python scripts/validate_package.py
python scripts/plot_results.py
```

## Restore the dataset

```bash
python scripts/fetch_data.py --download
python scripts/validate_package.py --with-data
```

The download script also accepts `--archive PATH` for an existing original archive. Output hashes must match the committed split manifest. The large prepared XYZ files are reconstructed locally rather than included in the archive.

## Prediction evaluation

```bash
python scripts/score_predictions.py --route scratch --device cuda
python scripts/score_predictions.py --route fine_tuning --device cuda
```

CPU inference is supported with `--device cpu`. Use `--limit 2 --output outputs/smoke/predictions.json` for a short loading/inference check. Such output is labelled a smoke subset rather than a full benchmark. Full inference writes overall/group metrics and a per-configuration CSV under outputs/. Existing result files are preserved; choose a new output path for another run.

## Training recipes

```bash
python scripts/train.py --config configs/mace/scratch-ground-zero-v2.yaml
python scripts/fetch_data.py --foundation-only
python scripts/train.py --config configs/mace/finetuning-ground-zero-v1.yaml
```

These start new baseline-style fits using the initial 300-epoch configurations. Historical continuation YAML files are included alongside them. The supplied model exports, rather than a fresh run, are the exact models behind the committed result tables. The training launcher uses the source-pinned MACE 0.3.16 single-process early-stopping correction.

## Elasticity and thermal expansion

```bash
python scripts/run_physics.py --route scratch --mode elastic
python scripts/run_physics.py --route scratch --mode thermal --case-index 0
python scripts/run_physics.py --route scratch --mode summarize-thermal
```

Thermal case indices 0–7 correspond to four temperatures and two seeds. Run all eight before collecting the full expansion curve. Repeat with `--route fine_tuning`. Elasticity can also run on CPU using `--device cpu`. A `--dry-run` prints the resolved command without launching the calculation.

## Defects

```bash
python scripts/run_physics.py --route scratch --mode defects --size-index 0
python scripts/run_physics.py --route scratch --mode defects --size-index 1
python scripts/run_physics.py --route scratch --mode defects --size-index 2
python scripts/run_physics.py --route scratch --mode summarize-defects
```

Indices 0, 1 and 2 select pristine host sizes of 216, 512 and 1,000 atoms. The routines require CUDA and produce individual relaxations, final structures, cell-size comparisons and balanced-defect results. Repeat for fine_tuning. A missing individual formation energy remains explicit when its elemental reference fails convergence.

## LAMMPS MD

Install the optional requirements and ensure the LAMMPS Python library and its MPI/runtime dependencies are available:

```bash
python -m pip install -r requirements-lammps.txt
python scripts/run_physics.py --route scratch --mode short-md
python scripts/run_physics.py --route scratch --mode md-checks --case-index 0
python scripts/run_physics.py --route scratch --mode md-checks --case-index 1
```

The wrapper locates LAMMPS in the active Python environment; `--lammps-site PATH` and `--video-site PATH` support separate runtime environments. These preserved MD routines use CUDA and a single LAMMPS rank. The short run must finish before the longer checks because their starting geometries and velocities are hash-pinned from that output. Repeat for fine_tuning.

## Outputs and runtime

New calculations write only to outputs/ or the training recipes' runs/ directories; committed results/ contains the recorded baseline tables. Simulation folders contain thermodynamic histories, final structures, OVITO-readable trajectories and preview metadata. Full simulation protocols are intentionally retained: a 100 ps MD case plus timestep check took roughly 4.6–4.8 hours on the baseline L40S setup, and each 50 ps thermal case took about two hours. A small inference check is the practical first validation on a new machine.
