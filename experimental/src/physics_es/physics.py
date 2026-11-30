"""ASE adapters. Protocol values are explicit; no reference constants are inferred."""
from __future__ import annotations

from copy import deepcopy
from typing import Callable
import numpy as np
from .data import Structure


class MACEPotential:
    def __init__(self, path: str, device: str = "cpu", dtype: str = "float64"):
        from mace.calculators import MACECalculator
        self.calculator = MACECalculator(model_paths=path, device=device, default_dtype=dtype)

    def predict(self, structure: Structure) -> tuple[float, np.ndarray, np.ndarray]:
        atoms = to_atoms(structure, self.calculator)
        return float(atoms.get_potential_energy()), atoms.get_forces(), atoms.get_stress(voigt=False)


def to_atoms(s: Structure, calculator: object) -> object:
    from ase import Atoms
    s.validate()
    atoms = Atoms(numbers=s.numbers, positions=s.positions, cell=s.cell, pbc=s.pbc)
    atoms.calc = calculator
    return atoms


def relax(atoms: object, protocol: dict, directory: str) -> dict:
    from pathlib import Path
    from ase.optimize import FIRE
    from ase.filters import FrechetCellFilter
    target = Path(directory)
    target.mkdir(parents=True, exist_ok=False)
    a = atoms.copy()
    a.calc = atoms.calc
    subject = FrechetCellFilter(a) if protocol["relax_cell"] else a
    optimizer = FIRE(subject, logfile=str(target / "relax.log"), trajectory=str(target / "relax.traj"))
    converged = optimizer.run(fmax=protocol["fmax_eV_A"], steps=protocol["max_steps"])
    a.write(target / "final.extxyz")
    return {"converged": bool(converged), "steps": optimizer.nsteps,
            "energy_eV": float(a.get_potential_energy()), "artifact": str(target / "final.extxyz")}


def elasticity(atoms: object, protocol: dict) -> dict:
    """Fit all six stress components against symmetric engineering strains."""
    from ase.optimize import FIRE
    amplitudes = np.asarray(protocol["strain_amplitudes"], dtype=float)
    if len(amplitudes) < 2 or np.any(amplitudes <= 0) or np.any(amplitudes >= .1):
        raise ValueError("At least two small positive strains are required")
    pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    matrix = np.zeros((6, 6))
    samples = []
    for j, (u, v) in enumerate(pairs):
        strains, stresses = [], []
        for strain in sorted([sign * x for x in amplitudes for sign in (-1, 1)]):
            deformation = np.eye(3)
            deformation[u, v] += strain if u == v else strain / 2
            if u != v:
                deformation[v, u] += strain / 2
            a = atoms.copy()
            a.calc = atoms.calc
            a.set_cell(np.asarray(atoms.cell) @ deformation.T, scale_atoms=True)
            if protocol["relax_internal"]:
                if not FIRE(a, logfile=None).run(fmax=protocol["fmax_eV_A"], steps=protocol["max_steps"]):
                    raise RuntimeError("Internal elastic relaxation did not converge")
            value = a.get_stress()
            if not np.isfinite(value).all():
                raise ValueError("Nonfinite elastic stress")
            strains.append(strain)
            stresses.append(value)
            samples.append({"component": j, "strain": float(strain), "stress": value.tolist()})
        matrix[:, j] = np.linalg.lstsq(np.column_stack([strains, np.ones(len(strains))]), stresses, rcond=None)[0][0]
    reference = np.asarray(protocol["reference_eV_A3"])
    if reference.shape != (6, 6) or not np.isfinite(reference).all():
        raise ValueError("A finite 6x6 reference tensor is required")
    return {"elastic_rmse": float(np.sqrt(np.mean((matrix - reference)**2))),
            "elastic_tensor_eV_A3": matrix.tolist(), "samples": samples}


def short_md(atoms: object, protocol: dict, seed: int) -> dict:
    from ase import units
    from ase.md.langevin import Langevin
    from ase.md.verlet import VelocityVerlet
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    if protocol["ensemble"] != "NVT_then_NVE":
        raise ValueError("Only explicit NVT equilibration followed by NVE is supported")
    for key in ("timestep_fs", "temperature_K", "friction_per_fs", "production_steps", "minimum_distance_A"):
        if protocol[key] <= 0:
            raise ValueError(f"Invalid MD setting: {key}")
    a = atoms.copy()
    a.calc = atoms.calc
    rng = np.random.default_rng(seed)
    MaxwellBoltzmannDistribution(a, temperature_K=protocol["temperature_K"], rng=rng)
    Stationary(a)
    warm = Langevin(a, protocol["timestep_fs"] * units.fs, temperature_K=protocol["temperature_K"],
                    friction=protocol["friction_per_fs"] / units.fs, rng=rng)
    dynamics = VelocityVerlet(a, protocol["timestep_fs"] * units.fs)
    energies, trace = [], []
    reason = None
    phase, step = "equilibration", 0
    try:
        for phase, integrator, count in (("equilibration", warm, protocol["equilibration_steps"]),
                                          ("production", dynamics, protocol["production_steps"])):
            for step in range(count + 1):
                if step:
                    integrator.run(1)
                distances = a.get_all_distances(mic=True)
                np.fill_diagonal(distances, np.inf)
                minimum = float(distances.min())
                energy = float(a.get_total_energy() / len(a))
                if not np.isfinite(energy) or not np.isfinite(a.positions).all():
                    raise ValueError("Nonfinite MD state")
                if minimum < protocol["minimum_distance_A"]:
                    raise ValueError("Atomic collision")
                coordination = ((distances < protocol["coordination_cutoff_A"]).sum(axis=1)).mean()
                if not protocol["coordination_range"][0] <= coordination <= protocol["coordination_range"][1]:
                    raise ValueError("Structure criterion exceeded; inspect possible physical transition")
                trace.append({"phase": phase, "step": step, "energy_eV_atom": energy,
                              "minimum_distance_A": minimum, "mean_coordination": float(coordination)})
                if phase == "production":
                    energies.append(energy)
    except Exception as exc:
        reason = f"{type(exc).__name__}: {exc}"
    drift = None
    if len(energies) > 1:
        times = np.arange(len(energies)) * protocol["timestep_fs"] / 1000
        drift = float(abs(np.polyfit(times, energies, 1)[0]))
    duration = (step if phase == "production" else 0) * protocol["timestep_fs"] / 1000
    return {"md_drift": drift, "md_failure": float(reason is not None), "reason": reason,
            "time_to_failure_ps": duration, "right_censored": reason is None, "seed": seed, "trace": trace}


def diatomic(calculator: object, elements: tuple[str, str], distances: list[float]) -> list[dict]:
    from ase import Atoms
    if not distances or any(d <= 0 or not np.isfinite(d) for d in distances):
        raise ValueError("Finite positive distances are required")
    rows = []
    for distance in distances:
        a = Atoms(elements, positions=[[0, 0, 0], [distance, 0, 0]], pbc=False)
        a.calc = calculator
        rows.append({"distance_A": distance, "energy_eV": float(a.get_potential_energy()),
                     "forces_eV_A": a.get_forces().tolist()})
    return rows


def consistency(model: Callable, structure: Structure, displacement: float) -> dict:
    """Check force derivatives, translation and rotation on development structures."""
    if displacement <= 0:
        raise ValueError("Positive finite-difference displacement is required")
    energy, force, stress = model(structure)
    numerical = np.zeros_like(structure.positions, dtype=float)
    for i in range(len(structure.numbers)):
        for j in range(3):
            plus, minus = deepcopy(structure), deepcopy(structure)
            plus.positions[i, j] += displacement
            minus.positions[i, j] -= displacement
            numerical[i, j] = -(model(plus)[0] - model(minus)[0]) / (2 * displacement)
    moved = deepcopy(structure)
    moved.positions += np.array([.31, -.17, .23])
    translated = model(moved)
    rotated = deepcopy(structure)
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    rotated.positions = structure.positions @ rotation.T
    rotated.cell = structure.cell @ rotation.T
    re, rf, rs = model(rotated)
    return {"force_derivative_max": float(np.max(np.abs(force - numerical))),
            "translation_energy_error": float(abs(energy - translated[0])),
            "rotation_energy_error": float(abs(energy - re)),
            "rotation_force_max": float(np.max(np.abs(rf - force @ rotation.T))),
            "rotation_stress_max": float(np.max(np.abs(rs - rotation @ stress @ rotation.T)))}
