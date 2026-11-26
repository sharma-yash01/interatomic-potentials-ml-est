#!/usr/bin/env python3
"""Relax a periodic SiC structure with an explicit MACE model and save provenance."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import csv
import hashlib
import importlib.metadata
import json
import time
import traceback

import numpy as np
from ase import units
from ase.filters import FrechetCellFilter
from ase.io import read, write
from ase.io.trajectory import Trajectory
from ase.optimize import FIRE

ROOT = Path(__file__).resolve().parents[1]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def observations(atoms):
    energy = float(atoms.get_potential_energy())
    forces = atoms.get_forces()
    stress = atoms.get_stress(voigt=True)
    if not (np.isfinite(energy) and np.all(np.isfinite(forces)) and np.all(np.isfinite(stress))):
        raise ValueError('Non-finite energy, forces or stress returned by the model')
    return {
        'energy_eV': energy,
        'energy_per_atom_eV': energy/len(atoms),
        'max_atomic_force_eV_per_A': float(np.linalg.norm(forces, axis=1).max()),
        'stress_voigt_eV_per_A3': stress.tolist(),
        'stress_voigt_GPa': (stress/units.GPa).tolist(),
        'pressure_GPa': float(-np.mean(stress[:3])/units.GPa),
        'cell_A': atoms.cell.array.tolist(),
        'cell_lengths_A': atoms.cell.lengths().tolist(),
        'volume_A3': float(atoms.get_volume()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path,
                        default=ROOT/'simulations/sic-defects-v1/structures/paper-3c-pristine-216/pristine.xyz')
    parser.add_argument('--model', type=Path, required=True,
                        help='Explicit standard MACE .model checkpoint; no implicit foundation download')
    parser.add_argument('--output-dir', type=Path, required=True,
                        help='New output directory; use a separate one for each model/settings combination')
    parser.add_argument('--device', choices=['cpu', 'cuda'], default='cpu')
    parser.add_argument('--dtype', choices=['float32', 'float64'], default='float64')
    parser.add_argument('--cell-mode', choices=['fixed', 'isotropic', 'full'], default='isotropic',
                        help='fixed: positions only; isotropic: positions + uniform cell scaling; full: positions + cell shape/volume')
    parser.add_argument('--pressure-gpa', type=float, default=0.0,
                        help='Target hydrostatic pressure for variable-cell optimization')
    parser.add_argument('--fmax', type=float, default=1e-3,
                        help='Maximum optimizer force norm in eV/angstrom (default: 0.001)')
    parser.add_argument('--stress-tolerance-gpa', type=float, default=0.05,
                        help='Additional pressure/full-stress residual threshold for variable-cell convergence')
    parser.add_argument('--max-steps', type=int, default=1000)
    args = parser.parse_args()
    if args.max_steps < 1 or not np.isfinite(args.fmax) or args.fmax <= 0:
        parser.error('--max-steps and --fmax must be positive')
    if not np.isfinite(args.pressure_gpa) or not np.isfinite(args.stress_tolerance_gpa) or args.stress_tolerance_gpa <= 0:
        parser.error('Pressure must be finite; stress tolerance must be finite and positive')
    if args.cell_mode == 'fixed' and args.pressure_gpa != 0.0:
        parser.error('A nonzero target pressure requires variable-cell relaxation')
    input_path = args.input.expanduser().resolve()
    model_path = args.model.expanduser().resolve()
    for path in [input_path, model_path]:
        if not path.is_file():
            parser.error(f'File does not exist: {path}')
    atoms = read(input_path, index=0)
    if len(atoms) == 0 or not np.all(atoms.pbc):
        parser.error('Input must be nonempty and periodic in all three directions')
    if set(atoms.get_chemical_symbols()) != {'Si', 'C'}:
        parser.error('Input must contain silicon and carbon only')
    if not np.isfinite(atoms.get_volume()) or atoms.get_volume() <= 0:
        parser.error('Input must have a finite, positive cell volume')
    # Preserve model-independent site identifiers supplied by the input structure.
    output = args.output_dir.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=False)
    summary_path = output/'relaxation.json'
    started = time.monotonic()
    report = {
        'state': 'running', 'started_at_utc': datetime.now(timezone.utc).isoformat(),
        'input_file': str(input_path), 'input_sha256': sha256(input_path),
        'model_file': str(model_path), 'model_sha256': sha256(model_path),
        'script_sha256': sha256(Path(__file__)), 'atoms': len(atoms),
        'settings': {'optimizer': 'FIRE', 'device': args.device, 'dtype': args.dtype,
                     'cell_mode': args.cell_mode, 'target_pressure_GPa': args.pressure_gpa,
                     'fmax_eV_per_A': args.fmax, 'stress_tolerance_GPa': args.stress_tolerance_gpa,
                     'max_steps': args.max_steps, 'optimizer_max_step_A': 0.1},
        'versions': {name: importlib.metadata.version(name) for name in ['ase', 'mace-torch', 'torch', 'numpy']},
        'notes': 'Static relaxation. Total energies are not defect formation energies. Tolerances and cell-size convergence remain to be established for the final evaluation protocol.',
    }
    def save_report():
        summary_path.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    save_report()
    try:
        from mace.calculators import MACECalculator
        atoms.calc = MACECalculator(model_paths=str(model_path), device=args.device,
                                    default_dtype=args.dtype)
        report['initial'] = observations(atoms)
        save_report()
        if args.cell_mode == 'fixed':
            target = atoms
        else:
            target = FrechetCellFilter(atoms, hydrostatic_strain=args.cell_mode == 'isotropic',
                                       scalar_pressure=args.pressure_gpa*units.GPa)
        optimizer = FIRE(target, logfile=str(output/'optimizer.log'), maxstep=0.1)
        with Trajectory(str(output/'relaxation.traj'), mode='w', atoms=atoms) as trajectory, \
                (output/'history.csv').open('w', newline='') as history:
            writer = csv.writer(history)
            writer.writerow(['step', 'energy_eV', 'energy_per_atom_eV', 'max_atomic_force_eV_per_A',
                             'pressure_GPa', 'volume_A3'])
            def save_frame():
                values = observations(atoms)
                trajectory.write(atoms)
                write(output/'relaxation.xyz', atoms, format='extxyz', append=True)
                writer.writerow([optimizer.nsteps, values['energy_eV'], values['energy_per_atom_eV'],
                                 values['max_atomic_force_eV_per_A'], values['pressure_GPa'], values['volume_A3']])
                history.flush()
            optimizer.attach(save_frame, interval=1)
            optimizer_converged = bool(optimizer.run(fmax=args.fmax, steps=args.max_steps))
        final = observations(atoms)
        force_ok = final['max_atomic_force_eV_per_A'] <= args.fmax
        if args.cell_mode == 'isotropic':
            residual = abs(final['pressure_GPa']-args.pressure_gpa)
        elif args.cell_mode == 'full':
            stress = np.array(final['stress_voigt_GPa'])
            stress[:3] += args.pressure_gpa
            residual = float(np.abs(stress).max())
        else:
            residual = None
        stress_ok = residual is None or residual <= args.stress_tolerance_gpa
        converged = optimizer_converged and force_ok and stress_ok
        atoms.info['relaxation_converged'] = bool(converged)
        atoms.info['relaxation_cell_mode'] = args.cell_mode
        write(output/'relaxed.xyz', atoms, format='extxyz')
        write(output/'relaxed.lammps.data', atoms, format='lammps-data', atom_style='atomic',
              specorder=['Si', 'C'], masses=True, units='metal')
        report.update(state='completed' if converged else 'not_converged', converged=bool(converged),
                      optimizer_converged=optimizer_converged, atomic_force_converged=bool(force_ok),
                      stress_converged=bool(stress_ok), stress_residual_GPa=residual,
                      steps=int(optimizer.nsteps), final=final,
                      energy_change_eV=final['energy_eV']-report['initial']['energy_eV'],
                      ended_at_utc=datetime.now(timezone.utc).isoformat(), elapsed_seconds=time.monotonic()-started,
                      lammps_atom_types={'1': 'Si', '2': 'C'})
        report['outputs'] = {path.name: {'sha256': sha256(path)}
                             for path in [output/'relaxed.xyz', output/'relaxed.lammps.data',
                                          output/'relaxation.traj', output/'relaxation.xyz', output/'history.csv']}
        save_report()
        print(json.dumps({'state': report['state'], 'output_directory': str(output),
                          'steps': report['steps'], 'final': final}, indent=2))
        return 0 if converged else 2
    except Exception as error:
        report.update(state='failed', error=str(error), traceback=traceback.format_exc(),
                      ended_at_utc=datetime.now(timezone.utc).isoformat(), elapsed_seconds=time.monotonic()-started)
        save_report()
        raise


if __name__ == '__main__':
    raise SystemExit(main())
