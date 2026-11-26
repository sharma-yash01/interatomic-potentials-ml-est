#!/usr/bin/env python3
"""Frozen-model, relaxed-ion cubic elasticity and pressure-controlled expansion."""
from pathlib import Path
from datetime import datetime, timezone
import argparse, csv, importlib.metadata, json, os, time, traceback
import numpy as np
from ase import units
from ase.io import read, write
from ase.eos import EquationOfState
from ase.optimize import FIRE
from ase.md.nose_hoover_chain import IsotropicMTKNPT
from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
from ase.neighborlist import neighbor_list
from sic_physical_common import ROOT, resolve_model, digest
from run_sic_defects import relax
from run_sic_lammps import save


def strain_matrix(mode, amplitude):
    """Voigt order xx yy zz yz xz xy; shear amplitudes are engineering strains."""
    e = np.zeros((3, 3))
    if mode < 3:
        e[mode, mode] = amplitude
    else:
        i, j = [(1, 2), (0, 2), (0, 1)][mode - 3]
        e[i, j] = e[j, i] = amplitude / 2
    return np.eye(3) + e


def fixed_relax(atoms, calculator, folder, fmax, steps):
    final, record = relax(atoms, calculator, folder, fmax, steps)
    if not record.get('converged'):
        raise RuntimeError('Atomic relaxation did not converge: ' + str(folder))
    return final, record


def cubic_properties(c):
    c = (c + c.T) / 2
    c11 = float(np.diag(c)[:3].mean())
    c12 = float(np.array([c[i, j] for i in range(3) for j in range(3) if i != j]).mean())
    c44 = float(np.diag(c)[3:].mean())
    b = (c11 + 2 * c12) / 3
    gv = (c11 - c12 + 3 * c44) / 5
    denominator = 4 * c44 + 3 * (c11 - c12)
    gr = 5 * (c11 - c12) * c44 / denominator if denominator != 0 else None
    return {'C11': c11, 'C12': c12, 'C44': c44, 'B': b,
            'G_Voigt': gv, 'G_Reuss': gr, 'G_Hill': (gv + gr) / 2 if gr is not None else None,
            'mechanically_stable_cubic': bool(c11 - c12 > 0 and c11 + 2 * c12 > 0 and c44 > 0)}


def elastic(p, model, calculator, output):
    unit = read(ROOT / p['unit_cell']['path'], format='lammps-data', atom_style='atomic', Z_of_type={1: 14, 2: 6})
    initial = unit.repeat((p['repeat'],) * 3)
    base, relaxation = relax(initial, calculator, output / 'equilibrium', p['bulk_fmax_eV_A'], p['max_relax_steps'], cell=True)
    if not relaxation.get('converged'):
        raise RuntimeError('Equilibrium bulk relaxation did not converge')
    base.calc = calculator
    reference_stress = base.get_stress() / units.GPa
    if np.max(np.abs(reference_stress)) > p['max_initial_stress_GPa']:
        raise RuntimeError('Residual equilibrium stress exceeds elastic protocol tolerance')
    a = float((base.get_volume() * (8 / len(base))) ** (1 / 3))
    matrices, records = [], []
    for h in p['strain_amplitudes']:
        matrix = np.zeros((6, 6))
        for mode in range(6):
            stresses = []
            for sign in [-1, 1]:
                atoms = base.copy()
                atoms.set_cell(base.cell.array @ strain_matrix(mode, sign * h).T, scale_atoms=True)
                folder = output / 'strains' / f'h{h:g}-mode{mode}-sign{sign:+d}'
                atoms, result = fixed_relax(atoms, calculator, folder, p['atomic_fmax_eV_A'], p['max_relax_steps'])
                stress = atoms.get_stress() / units.GPa
                if not np.isfinite(stress).all():
                    raise RuntimeError('Nonfinite stress')
                stresses.append(stress)
                records.append({'amplitude': h, 'mode': mode, 'sign': sign, 'stress_GPa': stress.tolist(),
                                'energy_eV': result['energy_eV'], 'max_force_eV_A': result['maximum_force_eV_per_A']})
                save(output / 'progress.json', {'phase': 'elastic_strains', 'completed_strain_relaxations': len(records)})
            matrix[:, mode] = (stresses[1] - stresses[0]) / (2 * h)
        matrices.append(matrix)
    volumes, energies = [], []
    for volume_factor in p['eos_volume_factors']:
        atoms = base.copy()
        atoms.set_cell(base.cell.array * volume_factor ** (1 / 3), scale_atoms=True)
        atoms, result = fixed_relax(atoms, calculator, output / 'eos' / f'v{volume_factor:.4f}', p['atomic_fmax_eV_A'], p['max_relax_steps'])
        volumes.append(float(atoms.get_volume())); energies.append(float(result['energy_eV']))
    eos = EquationOfState(volumes, energies, eos='birchmurnaghan')
    v0, e0, b0 = eos.fit()
    # Extrapolate centered stress derivatives linearly in h^2 to infinitesimal strain.
    x = np.array(p['strain_amplitudes']) ** 2
    projected = np.polyfit(x, np.array(matrices).reshape(len(x), -1), 1)[1].reshape(6, 6)
    props = cubic_properties(projected)
    reference = p['references']
    comparisons = {}
    for name, item in reference.items():
        residuals = {}
        values = {'a_A': a, **props}
        for quantity, value in item['targets'].items():
            if quantity in values and values[quantity] is not None:
                prediction = float(values[quantity]); residuals[quantity] = {
                    'prediction': prediction, 'reference': value, 'difference': prediction - value,
                    'relative_percent': 100 * (prediction - value) / value}
        comparisons[name] = {'source': item['source'], 'scope': item['scope'], 'residuals': residuals}
    spread = {key: float(np.ptp([cubic_properties(m)[key] for m in matrices])) for key in ['C11', 'C12', 'C44', 'B']}
    report = {'state': 'completed', 'atoms': len(base), 'lattice_constant_A': a,
              'C_GPa': projected.tolist(), 'C_symmetric_GPa': ((projected + projected.T) / 2).tolist(),
              'cubic_properties_GPa': props, 'by_strain_amplitude': [
                  {'amplitude': h, 'C_GPa': m.tolist(), 'cubic_properties_GPa': cubic_properties(m)}
                  for h, m in zip(p['strain_amplitudes'], matrices)],
              'strain_amplitude_spread_GPa': spread,
              'max_C_asymmetry_GPa': float(np.max(np.abs(projected - projected.T))),
              'equilibrium_stress_GPa': reference_stress.tolist(),
              'eos': {'volume_A3': volumes, 'energy_eV': energies, 'fit_v0_A3': float(v0),
                      'fit_e0_eV': float(e0), 'B_GPa': float(b0 / units.GPa),
                      'B_stress_minus_eos_GPa': float(props['B'] - b0 / units.GPa)},
              'reference_comparisons': comparisons, 'strain_records': records,
              'interpretation': 'Static relaxed-ion cubic elastic constants. Experimental comparisons include temperature and sample differences. Pizzagalli uses the same functional but independent DFT settings. Shear averages are labeled; the training-paper G is not scored until its averaging convention is verified.',
              'final_prediction_test_evaluated': False}
    save(output / 'elastic-results.json', report)
    return report


def thermal(p, model, calculator, output, case_index):
    case = p['thermal']['cases'][case_index]
    reference_dir = ROOT / p['run_directory'] / 'elastic'
    elastic_result = json.loads((reference_dir / 'elastic-results.json').read_text())
    frozen = json.loads((reference_dir / 'resolved-model.json').read_text())
    if elastic_result['state'] != 'completed' or frozen['sha256'] != model['sha256']:
        raise RuntimeError('Thermal case requires successful elastic reference from the identical model')
    atoms = read(reference_dir / 'equilibrium/relaxed.xyz')
    atoms.calc = calculator
    settings = p['thermal']; temp = case['temperature_K']
    rng = np.random.default_rng(case['seed'])
    MaxwellBoltzmannDistribution(atoms, temperature_K=temp, rng=rng)
    Stationary(atoms, preserve_temperature=True)
    write(output / 'initial.xyz', atoms, format='extxyz')
    dyn = IsotropicMTKNPT(atoms, timestep=settings['timestep_fs'] * units.fs,
                          temperature_K=temp, pressure_au=settings['pressure_GPa'] * units.GPa,
                          tdamp=settings['thermostat_fs'] * units.fs, pdamp=settings['barostat_fs'] * units.fs)
    dt = settings['timestep_fs']; initial_volume = atoms.get_volume()
    equil_steps = round(settings['equilibration_ps'] * 1000 / dt)
    total_steps = equil_steps + round(settings['production_ps'] * 1000 / dt)
    samples = []
    with (output / 'thermo.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['step', 'time_ps', 'phase', 'temperature_K', 'pressure_GPa', 'volume_A3', 'a_A', 'potential_energy_eV'])
        def observe():
            step = dyn.nsteps
            volume = float(atoms.get_volume()); temperature = float(atoms.get_temperature())
            pressure = float(-np.trace(atoms.get_stress(voigt=False, include_ideal_gas=True)) / (3 * units.GPa))
            energy = float(atoms.get_potential_energy())
            if not np.isfinite([volume, temperature, pressure, energy]).all() or not 0.7 < volume / initial_volume < 1.5:
                raise RuntimeError('NPT trajectory left finite, near-crystal volume domain')
            # Store instantaneous a; analysis uses average a and average volume independently.
            lattice = float((volume * 8 / len(atoms)) ** (1 / 3))
            production = step > equil_steps
            row = [step, step * dt / 1000, 'production' if production else 'equilibration', temperature, pressure, volume, lattice, energy]
            writer.writerow(row); stream.flush()
            if production: samples.append(row)
            atoms.info.update(time_ps=step * dt / 1000, temperature_K=temperature, phase=row[2])
            write(output / 'trajectory.xyz', atoms, format='extxyz', append=True)
            save(output / 'progress.json', {'step': step, 'total_steps': total_steps, 'time_ps': row[1], 'target_temperature_K': temp,
                                          'temperature_K': temperature, 'pressure_GPa': pressure, 'volume_A3': volume})
        dyn.attach(observe, interval=settings['sample_steps'])
        dyn.run(total_steps)
    values = np.array([[r[3], r[4], r[5], r[6]] for r in samples])
    nblocks = settings['blocks']
    blocks = [b for b in np.array_split(values, nblocks) if len(b)]
    block_means = np.array([b.mean(axis=0) for b in blocks])
    means = values.mean(axis=0)
    sem = block_means.std(axis=0, ddof=1) / np.sqrt(len(block_means))
    half = len(values) // 2
    first, last = values[:half, 3].mean(), values[half:, 3].mean()
    neighbors_i, neighbors_j = neighbor_list('ij', atoms, 2.35)
    symbols = np.array(atoms.get_chemical_symbols())
    unlike = symbols[neighbors_i] != symbols[neighbors_j]
    coord = np.bincount(neighbors_i[unlike], minlength=len(atoms))
    write(output / 'final.xyz', atoms, format='extxyz')
    report = {'state': 'completed', 'case': case, 'samples': len(samples), 'blocks': nblocks,
              'mean_temperature_K': float(means[0]), 'mean_pressure_GPa': float(means[1]),
              'mean_volume_A3': float(means[2]), 'mean_lattice_A': float(means[3]),
              'block_sem': dict(zip(['temperature_K', 'pressure_GPa', 'volume_A3', 'lattice_A'], map(float, sem))),
              'block_lattice_means_A': block_means[:, 3].tolist(),
              'first_half_lattice_A': float(first), 'second_half_lattice_A': float(last),
              'half_difference_A': float(last - first), 'final_mean_SiC_coordination': float(coord.mean()),
              'final_fraction_fourfold_SiC': float(np.mean(coord == 4)),
              'sampling_status': 'Initial sampling; block length, equilibration, independent seeds, size and timestep convergence must be assessed before a final reward.',
              'interpretation': 'Classical-nuclei, isotropic constant-pressure ASE/MTK NPT. Experimental agreement is separate from PBEsol fitting accuracy. Not an NVE energy-conservation test.',
              'final_prediction_test_evaluated': False}
    save(output / 'thermal-results.json', report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', type=Path, required=True)
    parser.add_argument('--mode', choices=['elastic', 'thermal'], required=True)
    parser.add_argument('--case-index', type=int)
    parser.add_argument('--device', choices=['cpu', 'cuda'], default='cuda')
    args = parser.parse_args()
    pp = ROOT / args.protocol; p = json.loads(pp.read_text())
    for path, expected in p['implementation_sha256'].items():
        if digest(ROOT / path) != expected: raise RuntimeError('Pinned implementation changed: ' + path)
    if digest(ROOT / p['unit_cell']['path']) != p['unit_cell']['sha256']:
        raise RuntimeError('Author unit cell identity changed')
    if args.mode == 'thermal' and args.case_index is None: parser.error('--case-index required for thermal mode')
    model = resolve_model(p['model_selector'])
    suffix = 'elastic' if args.mode == 'elastic' else f'thermal/case-{args.case_index:02d}'
    output = ROOT / p['run_directory'] / suffix; output.mkdir(parents=True, exist_ok=False)
    (output / 'protocol.json').write_bytes(pp.read_bytes())
    (output / 'runner.py').write_bytes(Path(__file__).read_bytes())
    save(output / 'resolved-model.json', model)
    started = time.monotonic()
    summary = {'state': 'running', 'mode': args.mode, 'model': model, 'job_id': os.environ.get('SLURM_JOB_ID'),
               'started_at_utc': datetime.now(timezone.utc).isoformat(), 'protocol_sha256': digest(pp),
               'versions': {name: importlib.metadata.version(name) for name in ['ase', 'mace-torch', 'torch', 'numpy']}}
    save(output / 'summary.json', summary)
    try:
        import torch
        torch.set_num_threads(2)
        from mace.calculators import MACECalculator
        calculator = MACECalculator(model_paths=str(ROOT / model['path']), device=args.device, default_dtype='float64')
        result = elastic(p, model, calculator, output) if args.mode == 'elastic' else thermal(p, model, calculator, output, args.case_index)
        summary.update(state=result['state'], wall_seconds=time.monotonic() - started, ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output / 'summary.json', summary)
        print(json.dumps({'state': summary['state'], 'output': str(output), 'wall_seconds': summary['wall_seconds']}), flush=True)
    except BaseException as error:
        summary.update(state='failed', error=str(error), traceback=traceback.format_exc(), wall_seconds=time.monotonic() - started)
        save(output / 'summary.json', summary)
        raise


if __name__ == '__main__': main()
