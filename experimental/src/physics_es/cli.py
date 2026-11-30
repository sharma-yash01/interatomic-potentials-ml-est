"""Explicit development workflows; no implicit downloads or test execution."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import time
import numpy as np
import yaml
from .artifacts import Registry, digest, environment, file_hash, git_revision, write_json
from .data import audit, load_development
from .es import Subspace, TorchParameters, optimize
from .evaluation import evaluate
from .fitness import Score, fitness


def load_config(path: Path) -> dict:
    config = yaml.safe_load(path.read_text())
    if not isinstance(config, dict):
        raise ValueError("Configuration must be a mapping")
    return config


def run(config: dict, directory: Path, restart: bool) -> dict:
    from .physics import MACEPotential, elasticity, short_md, to_atoms
    if config["status"] != "frozen":
        raise ValueError("Freeze the audit, reference protocols and fitness specification before a run")
    if config["budget"]["gpus"] and not __import__("os").environ.get("SLURM_JOB_ID"):
        raise ValueError("GPU execution requires a Slurm allocation")
    suites = {split: load_development(config["data"][split], split, config["protocol"]["reference"])
              for split in ("train", "fitness", "validation")}
    audit_result = audit(sum(suites.values(), []), config["duplicate_tolerance_angstrom"])
    model_path = Path(config["model"]["path"])
    if file_hash(model_path) != config["model"]["sha256"]:
        raise ValueError("Model hash differs from frozen configuration")
    identity = {"config_hash": digest(config), "model_hash": file_hash(model_path),
                "data_hash": digest({split: file_hash(path) for split, path in config["data"].items()}),
                "environment_hash": digest(environment()), "git_hash": git_revision(Path.cwd())}
    if restart:
        if json.loads((directory / "identity.json").read_text()) != identity:
            raise ValueError("Run identity differs from restart state")
    else:
        directory.mkdir(parents=True, exist_ok=False)
        write_json(directory / "identity.json", identity)
        write_json(directory / "resolved_config.json", config)
        write_json(directory / "environment.json", environment())
        write_json(directory / "split_audit.json", audit_result)
    potential = MACEPotential(str(model_path), config["model"]["device"], config["model"]["dtype"])
    parameters = TorchParameters(potential.calculator.models[0], config["parameters"]["names"])
    subspace = Subspace(len(parameters.base), config["parameters"]["indices"])
    def objective(coordinates: np.ndarray, seed: int) -> Score:
        parameters.assign(subspace.apply(parameters.base, coordinates))
        key = digest({"coordinates": coordinates.tolist(), "seed": seed})
        path = directory / "evaluations" / f"{key}.json"
        if path.exists():
            return fitness(json.loads(path.read_text()), config["fitness"])
        result = evaluate(potential, suites["fitness"], "fitness", config["protocol"], [seed], config["budget"])
        if "physics" in config:
            structure = next(s for s in suites["fitness"] if s.id == config["physics"]["structure_id"])
            atoms = to_atoms(structure, potential.calculator)
            started = time.monotonic()
            try:
                elastic = elasticity(atoms, config["physics"]["elasticity"])
                md = short_md(atoms, config["physics"]["md"], seed)
                result["physics"] = {"elasticity": elastic, "md": md}
                result["metrics"].update(elastic_rmse=elastic["elastic_rmse"], md_drift=md["md_drift"], md_failure=md["md_failure"])
            except Exception as exc:
                result["records"].append({"id": structure.id, "status": "failed", "error": str(exc)})
            extra = time.monotonic() - started
            result["elapsed_seconds"] += extra
            result["gpu_hours"] += config["budget"]["gpus"] * extra / 3600
        write_json(path, result)
        return fitness(result, config["fitness"])
    state = optimize(objective, len(subspace.indices), config["es"], directory / "optimizer", restart)
    parameters.assign(subspace.apply(parameters.base, np.asarray(state["center"])))
    # Store coordinate state against the immutable original checkpoint; never overwrite it.
    selected_path = directory / f'selected-{state["generation"]:06d}.json'
    if selected_path.exists():
        validation = json.loads(selected_path.read_text())["validation"]
    else:
        validation = evaluate(potential, suites["validation"], "validation", config["protocol"],
                              [config["es"]["seed"]], config["budget"])
        write_json(selected_path, {"state": state, "validation": validation, "base_model": str(model_path),
                                   "parameter_mask": config["parameters"]})
    record = {**identity, "version": config["version"] + f'-g{state["generation"]}', "parent": config["parent"],
              "benchmark_revision": config.get("benchmark_revision"), "seeds": [config["es"]["seed"]],
              "metrics": validation, "compute": {"allocated": config["budget"], "optimizer_seconds": state["elapsed_seconds"]},
              "outputs": {str(selected_path): file_hash(selected_path)}, "hypothesis": config["hypothesis"],
              "refutation": config["refutation"], "status": "development_only"}
    registry = Registry(Path(config["registry"]))
    registry_path = registry.root / f'{record["version"]}.json'
    if registry_path.exists():
        if json.loads(registry_path.read_text()) != record:
            raise ValueError("Existing registry record differs")
    else:
        registry.register(record)
    return state


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    smoke = sub.add_parser("smoke", help="Run a synthetic CPU objective; no materials data")
    smoke.add_argument("--config", type=Path, required=True)
    smoke.add_argument("--output", type=Path, required=True)
    smoke.add_argument("--restart_latest", action="store_true")
    run_parser = sub.add_parser("run")
    run_parser.add_argument("--config", type=Path, required=True)
    run_parser.add_argument("--output", type=Path, required=True)
    run_parser.add_argument("--restart_latest", action="store_true")
    verify = sub.add_parser("verify-models")
    verify.add_argument("--materials", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "verify-models":
        manifest = json.loads((args.materials / "models/manifest.json").read_text())
        for name, entry in manifest["models"].items():
            actual = file_hash(args.materials / entry["path"])
            if actual != entry["sha256"]:
                raise ValueError(f"Model hash mismatch: {name}")
            print(f"{name}: SHA-256 verified")
    elif args.command == "smoke":
        config = load_config(args.config)
        target = np.asarray(config["target"])
        state = optimize(lambda x, seed: Score(float(np.sum((x - target)**2)), True),
                         len(target), config["es"], args.output, args.restart_latest)
        print(json.dumps(state, indent=2))
    else:
        print(json.dumps(run(load_config(args.config), args.output, args.restart_latest), indent=2))


if __name__ == "__main__":
    main()
