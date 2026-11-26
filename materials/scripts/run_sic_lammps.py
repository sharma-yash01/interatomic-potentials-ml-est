#!/usr/bin/env python3
"""Relax SiC, check the MACE/LAMMPS interface, and run fixed-cell NVT/NVE."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import csv
import hashlib
import importlib.metadata
import json
import os
import subprocess
import sys
import time
import traceback

import numpy as np
import torch
from ase import units
from ase.calculators.singlepoint import SinglePointCalculator
from ase.calculators.lammps.coordinatetransform import Prism
from ase.calculators.lammps.unitconvert import convert
from ase.geometry import find_mic
from ase.io import read, write
from ase.md.verlet import VelocityVerlet

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def save(path, data):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def velocities(atoms, temperature, seed):
    rng = np.random.default_rng(seed)
    mass = atoms.get_masses()[:, None]
    velocity = rng.normal(size=(len(atoms), 3)) * np.sqrt(units.kB * temperature / mass)
    velocity -= (mass * velocity).sum(axis=0) / mass.sum()
    atoms.set_velocities(velocity)
    target_kinetic = 0.5 * (3 * len(atoms) - 3) * units.kB * temperature
    atoms.set_velocities(atoms.get_velocities() * np.sqrt(target_kinetic / atoms.get_kinetic_energy()))
    return atoms


class MaceLammps:
    """One MPI rank. LAMMPS integrates; the fixed MACE calculator supplies E/F/virial."""
    def __init__(self, atoms, calculator, destination, timestep_fs):
        from lammps import lammps
        self.atoms = atoms.copy()
        self.atoms.calc = calculator
        self.output = Path(destination)
        self.output.mkdir(parents=True, exist_ok=False)
        self.prism = Prism(self.atoms.cell.array, pbc=self.atoms.pbc, reduce_cell=False)
        self.rotation = self.prism.vector_to_lammps(np.eye(3), wrap=False)
        self.failure = None
        self.last_stress = None
        self.calls = 0
        self.timestep_fs = timestep_fs
        self.command_log = (self.output / 'input.lammps').open('w')
        self.command_log.write('# Run through run_sic_lammps.py: fix external requires its Python MACE callback.\n')
        write(self.output / 'initial.data', self.atoms, format='lammps-data',
              specorder=['Si', 'C'], atom_style='atomic', units='metal',
              masses=True, velocities=True, prismobj=self.prism, force_skew=True)
        self.lmp = lammps(cmdargs=['-log', str(self.output / 'log.lammps'), '-screen', 'none'])
        try:
            self.commands(['units metal', 'atom_style atomic', 'atom_modify map array sort 0 0.0',
                           'boundary p p p', f'read_data {self.output / "initial.data"}',
                           'pair_style zero 5.0', 'pair_coeff * *', 'neighbor 0.3 bin',
                           'neigh_modify every 1 delay 0 check yes',
                           'fix ml all external pf/callback 1 1'])
            self.lmp.set_fix_external_callback('ml', self.callback)
            self.commands(['fix_modify ml energy yes virial yes',
                           f'timestep {timestep_fs / 1000:.16g}', 'thermo 100',
                           'thermo_style custom step time temp pe ke etotal press vol',
                           'thermo_modify lost error flush yes norm no'])
        except BaseException:
            self.close()
            raise

    def command(self, command):
        self.command_log.write(command + '\n')
        self.command_log.flush()
        self.lmp.command(command)
        if self.failure:
            raise RuntimeError('MACE force callback failed: ' + self.failure)

    def commands(self, commands):
        for command in commands:
            self.command(command)

    def callback(self, _caller, _step, nlocal, tags, positions, force_array):
        try:
            if nlocal != len(self.atoms):
                raise RuntimeError('This force interface requires one MPI rank containing all atoms')
            indices = np.asarray(tags, dtype=np.int64) - 1
            if not np.array_equal(np.sort(indices), np.arange(len(self.atoms))):
                raise RuntimeError('Atom IDs changed or atoms were lost')
            ordered = np.empty_like(self.atoms.positions)
            ordered[indices] = self.prism.vector_to_ase(positions)
            self.atoms.set_positions(ordered)
            forces = self.atoms.get_forces()
            energy = float(self.atoms.get_potential_energy())
            stress = self.atoms.get_stress(voigt=False)
            if not (np.isfinite(energy) and np.isfinite(forces).all() and np.isfinite(stress).all()):
                raise ValueError('Non-finite MACE energy, forces, or stress')
            force_array[:] = self.prism.vector_to_lammps(forces)[indices]
            self.lmp.fix_external_set_energy_global('ml', energy)
            tensor = -self.atoms.get_volume() * (self.rotation.T @ stress @ self.rotation)
            virial = [tensor[0, 0], tensor[1, 1], tensor[2, 2], tensor[0, 1], tensor[0, 2], tensor[1, 2]]
            self.lmp.fix_external_set_virial_global('ml', [float(v) for v in virial])
            self.last_stress = stress.copy()
            self.calls += 1
        except BaseException:
            self.failure = traceback.format_exc()
            force_array[:] = 0

    def gather(self, name):
        values = self.lmp.gather_atoms(name, 1, 3)
        return np.array(values[:3 * len(self.atoms)], dtype=float).reshape(-1, 3)

    def snapshot(self):
        atoms = self.atoms.copy()
        atoms.set_positions(self.prism.vector_to_ase(self.gather('x')))
        atoms.set_velocities(self.prism.vector_to_ase(convert(self.gather('v'), 'velocity', 'metal', 'ASE')))
        forces = self.prism.vector_to_ase(self.gather('f'))
        energy = float(self.lmp.get_thermo('pe'))
        atoms.calc = SinglePointCalculator(atoms, energy=energy, forces=forces, stress=self.last_stress)
        return atoms

    def close(self):
        if hasattr(self, 'lmp'):
            self.lmp.close()
        self.command_log.close()


def engine_agreement(initial, calculator, output, protocol):
    """Compare short NVE trajectories before measuring physical-model behavior."""
    check = protocol['engine_agreement']
    atoms = initial.copy()
    atoms.calc = calculator
    ase_initial_energy = float(atoms.get_potential_energy())
    ase_initial_force = atoms.get_forces().copy()
    ase_initial_kinetic = float(atoms.get_kinetic_energy())
    ase_initial_stress = atoms.get_stress()
    dyn = VelocityVerlet(atoms, timestep=protocol['timestep_fs'] * units.fs)
    started = time.monotonic()
    dyn.run(check['steps'])
    ase_final_force = atoms.get_forces().copy()
    ase_final_total = float(atoms.get_total_energy())
    bridge = MaceLammps(initial, calculator, output, protocol['timestep_fs'])
    try:
        bridge.commands(['fix integrator all nve', 'run 0'])
        initial_snapshot = bridge.snapshot()
        initial_energy_error = abs(float(bridge.lmp.get_thermo('pe')) - ase_initial_energy) / len(atoms) * 1000
        initial_force_error = float(np.sqrt(np.mean((initial_snapshot.get_forces() - ase_initial_force)**2)))
        initial_kinetic_error = abs(float(bridge.lmp.get_thermo('ke')) - ase_initial_kinetic)
        expected_pressure = (-np.mean(ase_initial_stress[:3]) + 2 * ase_initial_kinetic / (3 * initial.get_volume())) / units.bar
        pressure_error = abs(float(bridge.lmp.get_thermo('press')) - expected_pressure)
        bridge.command(f'run {check["steps"]} pre no post no')
        final = bridge.snapshot()
        _, delta = find_mic(final.positions - atoms.positions, atoms.cell, atoms.pbc)
        values = {
            'initial_energy_difference_meV_per_atom': initial_energy_error,
            'initial_force_rmse_eV_per_A': initial_force_error,
            'initial_kinetic_energy_difference_eV': initial_kinetic_error,
            'initial_pressure_difference_bar': pressure_error,
            'final_position_rms_A': float(np.sqrt(np.mean(delta**2))),
            'final_force_rmse_eV_per_A': float(np.sqrt(np.mean((final.get_forces() - ase_final_force)**2))),
            'final_total_energy_difference_meV_per_atom': abs(float(bridge.lmp.get_thermo('etotal')) - ase_final_total) / len(atoms) * 1000,
        }
        passed = all(values[key] <= limit for key, limit in check['tolerances'].items())
        result = {'state': 'passed' if passed else 'failed', 'steps': check['steps'],
                  'timestep_fs': protocol['timestep_fs'], 'values': values,
                  'tolerances': check['tolerances'], 'wall_seconds': time.monotonic() - started,
                  'scope': 'Single-rank LAMMPS external-callback integration and energy/force/virial mapping; same MACE calculator, not a native pair_style mace comparison.'}
        save(Path(output) / 'agreement.json', result)
        if not passed:
            raise RuntimeError('ASE/LAMMPS interface agreement exceeded the recorded tolerances')
        return result
    finally:
        bridge.close()


def run_stage(bridge, stage, steps, sample_every, collision_abort_A, target_temperature):
    output = bridge.output / stage
    output.mkdir(exist_ok=False)
    bridge.commands(['reset_timestep 0',
        f'dump trajectory all custom {sample_every} {output / "trajectory.lammpstrj"} id type element x y z vx vy vz',
        'dump_modify trajectory sort id element Si C', 'run 0'])
    records = []
    started = time.monotonic()
    with (output / 'thermodynamics.csv').open('w', newline='') as stream:
        fields = ['step', 'time_ps', 'temperature_K', 'potential_eV', 'kinetic_eV', 'total_eV',
                  'pressure_bar', 'volume_A3', 'minimum_separation_A', 'maximum_force_eV_per_A',
                  'mean_Si_C_coordination_2p3A']
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        def observe(step):
            atoms = bridge.snapshot()
            distances = atoms.get_all_distances(mic=True)
            np.fill_diagonal(distances, np.inf)
            minimum = float(distances.min())
            symbols = np.array(atoms.get_chemical_symbols())
            coordination = (distances[np.ix_(symbols == 'Si', symbols == 'C')] < 2.3).sum(axis=1)
            record = {'step': step, 'time_ps': step * bridge.timestep_fs / 1000,
                'temperature_K': float(bridge.lmp.get_thermo('temp')),
                'potential_eV': float(bridge.lmp.get_thermo('pe')),
                'kinetic_eV': float(bridge.lmp.get_thermo('ke')),
                'total_eV': float(bridge.lmp.get_thermo('etotal')),
                'pressure_bar': float(bridge.lmp.get_thermo('press')),
                'volume_A3': atoms.get_volume(), 'minimum_separation_A': minimum,
                'maximum_force_eV_per_A': float(np.linalg.norm(atoms.get_forces(), axis=1).max()),
                'mean_Si_C_coordination_2p3A': float(coordination.mean())}
            if not all(np.isfinite(value) for value in record.values()):
                raise ValueError('Non-finite LAMMPS trajectory state')
            if minimum < collision_abort_A:
                raise ValueError(f'Interatomic separation {minimum} A below numerical abort threshold')
            atoms.info.update(step=step, time_ps=record['time_ps'], temperature_K=record['temperature_K'])
            write(output / 'trajectory.xyz', atoms, format='extxyz', append=True)
            records.append(record)
            writer.writerow(record)
            stream.flush()
            save(output / 'progress.json', {'state': 'running', 'completed_steps': step,
                'requested_steps': steps, 'wall_seconds': time.monotonic() - started})
        observe(0)
        completed = 0
        while completed < steps:
            count = min(sample_every, steps - completed)
            bridge.command(f'run {count} pre no post no')
            completed += count
            observe(completed)
    bridge.command('undump trajectory')
    energies = np.array([row['total_eV'] for row in records])
    times = np.array([row['time_ps'] for row in records])
    result = {'state': 'completed', 'ensemble': stage.upper(), 'steps': steps,
        'duration_ps': steps * bridge.timestep_fs / 1000, 'timestep_fs': bridge.timestep_fs,
        'wall_seconds': time.monotonic() - started,
        'temperature_mean_K': float(np.mean([row['temperature_K'] for row in records])),
        'temperature_max_K': max(row['temperature_K'] for row in records),
        'minimum_separation_A': min(row['minimum_separation_A'] for row in records),
        'mean_Si_C_coordination_2p3A': float(np.mean([row['mean_Si_C_coordination_2p3A'] for row in records])),
        'temperature_above_5x_target': any(row['temperature_K'] > 5 * target_temperature for row in records)}
    if stage == 'nve':
        normalized = energies / len(bridge.atoms) * 1000
        slope = float(np.polyfit(times, normalized, 1)[0])
        result.update(signed_energy_drift_meV_per_atom_per_ps=slope,
            absolute_energy_drift_meV_per_atom_per_ps=abs(slope),
            maximum_energy_departure_meV_per_atom=float(np.abs(normalized - normalized[0]).max()),
            energy_span_meV_per_atom=float(np.ptp(normalized)))
    write(output / 'final.xyz', bridge.snapshot(), format='extxyz')
    save(output / 'outcome.json', result)
    save(output / 'progress.json', {**result, 'completed_steps': steps, 'requested_steps': steps})
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', type=Path, required=True)
    parser.add_argument('--lammps-site', type=Path, required=True)
    args = parser.parse_args()
    sys.path.append(str(args.lammps_site.resolve()))
    protocol_path = (ROOT / args.protocol).resolve()
    protocol = json.loads(protocol_path.read_text())
    for relative, expected in protocol['implementation_sha256'].items():
        if sha(ROOT / relative) != expected:
            raise SystemExit('Pinned simulation implementation changed: ' + relative)
    model = ROOT / protocol['model']['path']
    initial = ROOT / protocol['structure']['path']
    if sha(model) != protocol['model']['sha256'] or sha(initial) != protocol['structure']['sha256']:
        raise SystemExit('Pinned model or starting structure differs from the recorded hash')
    output = ROOT / protocol['run_directory']
    output.mkdir(parents=True, exist_ok=False)
    (output / 'protocol.json').write_bytes(protocol_path.read_bytes())
    (output / 'runner.py').write_bytes(Path(__file__).read_bytes())
    summary = {'state': 'running', 'started_at_utc': datetime.now(timezone.utc).isoformat(),
        'job_id': os.environ.get('SLURM_JOB_ID'), 'protocol_sha256': sha(protocol_path),
        'runner_sha256': sha(Path(__file__)), 'model': protocol['model'],
        'versions': {name: importlib.metadata.version(name) for name in ['mace-torch', 'torch', 'ase', 'numpy', 'lammps']},
        'engine': 'LAMMPS integration with a MACE ASE-calculator external force/energy/virial callback',
        'final_prediction_test_evaluated': False, 'cases': [],
        'scope': 'Initial 10 ps stability/energy-conservation screening, not timestep/duration convergence or DFT physical-property accuracy.'}
    save(output / 'summary.json', summary)
    stage = 'relaxation'
    try:
        torch.set_num_threads(2)
        (output / 'gpu.txt').write_text(subprocess.check_output(['nvidia-smi', '--query-gpu=name,memory.total', '--format=csv'], text=True))
        relax = protocol['relaxation']
        command = [sys.executable, str(ROOT / 'scripts/relax_sic_crystal.py'), '--input', str(initial),
                   '--model', str(model), '--device', 'cuda', '--dtype', protocol['dtype'],
                   '--cell-mode', relax['cell_mode'], '--fmax', str(relax['fmax_eV_per_A']),
                   '--stress-tolerance-gpa', str(relax['stress_tolerance_GPa']),
                   '--max-steps', str(relax['max_steps']), '--output-dir', str(output / 'relaxation')]
        with (output / 'relaxation.stdout.log').open('w') as log:
            subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        summary['relaxation'] = json.loads((output / 'relaxation/relaxation.json').read_text())
        if not summary['relaxation'].get('converged'):
            raise RuntimeError('Bulk relaxation did not converge; MD will not start')
        from mace.calculators import MACECalculator
        calculator = MACECalculator(model_paths=str(model), device='cuda', default_dtype=protocol['dtype'])
        relaxed = read(output / 'relaxation/relaxed.xyz')
        stage = 'engine_agreement'
        agreement_atoms = velocities(relaxed.copy(), protocol['cases'][0]['temperature_K'], protocol['cases'][0]['seed'])
        summary['engine_agreement'] = engine_agreement(agreement_atoms, calculator, output / 'engine-agreement', protocol)
        save(output / 'summary.json', summary)
        for case in protocol['cases']:
            stage = case['id']
            atoms = velocities(relaxed.copy(), case['temperature_K'], case['seed'])
            bridge = MaceLammps(atoms, calculator, output / case['id'], protocol['timestep_fs'])
            np.save(bridge.output / 'initial-velocities-ase.npy', atoms.get_velocities())
            try:
                bridge.command(f'fix integrator all nvt temp {case["temperature_K"]} {case["temperature_K"]} {protocol["thermostat_damping_ps"]}')
                nvt = run_stage(bridge, 'nvt', protocol['nvt_steps'], protocol['sample_every'], protocol['collision_abort_A'], case['temperature_K'])
                bridge.commands(['unfix integrator', 'fix integrator all nve'])
                nve = run_stage(bridge, 'nve', protocol['nve_steps'], protocol['sample_every'], protocol['collision_abort_A'], case['temperature_K'])
                result = {'id': case['id'], 'state': 'completed', 'temperature_K': case['temperature_K'], 'nvt': nvt, 'nve': nve, 'force_calls': bridge.calls}
                save(bridge.output / 'outcome.json', result)
                summary['cases'].append(result)
                save(output / 'summary.json', summary)
            finally:
                bridge.close()
        if sha(model) != protocol['model']['sha256'] or sha(initial) != protocol['structure']['sha256']:
            raise RuntimeError('Pinned model or structure changed during simulation')
        summary.update(state='completed', ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output / 'summary.json', summary)
        print(json.dumps(summary, indent=2), flush=True)
    except BaseException as error:
        summary.update(state='failed', failed_stage=stage, error=str(error), traceback=traceback.format_exc(),
                       ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output / 'summary.json', summary)
        raise


if __name__ == '__main__':
    main()
