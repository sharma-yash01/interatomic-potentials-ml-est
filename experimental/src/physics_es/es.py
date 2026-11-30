"""Antithetic subspace ES with immutable generation state and hard feasibility gates."""
from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
from typing import Callable
import json
import time
import numpy as np
from .artifacts import digest, write_json
from .fitness import Score


class Subspace:
    """Fixed coordinate mask: no dense parameter-by-dimension basis allocation."""
    def __init__(self, size: int, indices: list[int]):
        self.indices = np.asarray(indices, dtype=int)
        if size < 1 or not indices or len(set(indices)) != len(indices) or min(indices) < 0 or max(indices) >= size:
            raise ValueError("Invalid coordinate mask")
        self.size = size

    def apply(self, base: np.ndarray, coordinates: np.ndarray) -> np.ndarray:
        if base.shape != (self.size,) or coordinates.shape != self.indices.shape:
            raise ValueError("Subspace shape mismatch")
        value = base.copy()
        value[self.indices] += coordinates
        return value


def optimize(objective: Callable[[np.ndarray, int], Score], dimension: int, config: dict,
             directory: Path, restart_latest: bool = False) -> dict:
    """Minimize scores; accept only feasible center proposals. Save every evaluation.

    The objective seed is identical within each generation, including both signs.
    The elapsed budget includes evaluations, rejected proposals and failed attempts.
    A single objective call must enforce its own per-candidate time limit.
    """
    for key in ("pairs", "generations", "sigma", "learning_rate", "wall_seconds"):
        if config[key] <= 0 or not np.isfinite(config[key]):
            raise ValueError(f"Invalid ES setting: {key}")
    if dimension < 1 or config["normalization"] not in ("none", "standard_deviation"):
        raise ValueError("Invalid dimension or score normalization")
    if config["failure_penalty"] <= 0 or not np.isfinite(config["failure_penalty"]):
        raise ValueError("Positive finite failure penalty is required")
    fingerprint = digest({"config": config, "dimension": dimension})
    rng = np.random.default_rng(config["seed"])
    center = np.zeros(dimension)
    first, spent = 0, 0.0
    if restart_latest:
        snapshots = sorted(directory.glob("state-*.json"))
        if not snapshots:
            raise ValueError("No restart state exists")
        state = json.loads(snapshots[-1].read_text())
        if state["fingerprint"] != fingerprint:
            raise ValueError("Restart configuration differs")
        center = np.asarray(state["center"])
        rng.bit_generator.state = state["rng"]
        first, spent = state["generation"], state["elapsed_seconds"]
        # Charge completed work from an interrupted generation before any new call.
        for partial in directory.glob(f"generation-{first:06d}-*.json"):
            spent += json.loads(partial.read_text())["elapsed_seconds"]
    else:
        directory.mkdir(parents=True, exist_ok=False)
        write_json(directory / "config.json", config)
        write_json(directory / "state-000000.json", {"fingerprint": fingerprint, "center": center.tolist(),
                   "rng": rng.bit_generator.state, "generation": 0, "elapsed_seconds": 0.0})
    start = time.monotonic()
    for generation in range(first, config["generations"]):
        if spent + time.monotonic() - start >= config["wall_seconds"]:
            break
        noise = rng.normal(size=(config["pairs"], dimension))
        seed = int(rng.integers(0, 2**31))
        scores = []
        # A partial generation resumes from its saved evaluations without overwrite.
        def call(label: str, vector: np.ndarray) -> Score:
            path = directory / f"generation-{generation:06d}-{label}.json"
            if path.exists():
                saved = json.loads(path.read_text())
                if saved["coordinates"] != vector.tolist() or saved["seed"] != seed:
                    raise ValueError("Candidate restart identity mismatch")
                return Score(**saved["score"])
            if spent + time.monotonic() - start >= config["wall_seconds"]:
                raise TimeoutError("ES wall budget exhausted")
            before = time.monotonic()
            score = objective(vector, seed)
            if not np.isfinite(score.value):
                raise ValueError("Objective returned nonfinite score")
            write_json(path, {"coordinates": vector.tolist(), "seed": seed, "score": asdict(score),
                              "elapsed_seconds": time.monotonic() - before})
            return score
        try:
            base = call("center", center)
            for pair, perturbation in enumerate(noise):
                plus = call(f"{pair:04d}-plus", center + config["sigma"] * perturbation)
                minus = call(f"{pair:04d}-minus", center - config["sigma"] * perturbation)
                # Infeasible scores are always worse than any feasible paired score.
                bad = max(config["failure_penalty"], plus.value, minus.value) + config["failure_penalty"]
                scores.append([plus.value if plus.eligible else bad, minus.value if minus.eligible else bad])
            values = np.asarray(scores)
            differences = values[:, 0] - values[:, 1]
            if config["normalization"] == "standard_deviation":
                differences /= max(float(values.std()), np.finfo(float).eps)
            gradient = noise.T @ differences / (2 * config["pairs"] * config["sigma"])
            proposal = center - config["learning_rate"] * gradient
            proposed = call("proposal", proposal)
        except TimeoutError:
            break
        accepted = proposed.eligible and (not base.eligible or proposed.value < base.value)
        if accepted:
            center = proposal
        state = {"fingerprint": fingerprint, "generation": generation + 1, "center": center.tolist(),
                 "rng": rng.bit_generator.state, "elapsed_seconds": spent + time.monotonic() - start,
                 "accepted": accepted, "score": asdict(proposed if accepted else base)}
        write_json(directory / f"state-{generation + 1:06d}.json", state)
    # Always return a committed state; a partial generation is not a new center.
    return json.loads(sorted(directory.glob("state-*.json"))[-1].read_text())


class TorchParameters:
    """Perturb named parameters only; retain the model's conservative energy interface."""
    def __init__(self, model: object, names: list[str]):
        import torch
        named = dict(model.named_parameters())
        if not names or len(set(names)) != len(names) or set(names) - named.keys():
            raise ValueError("Parameter mask must name existing parameters exactly once")
        self.parameters = [named[name] for name in names]
        self.base = torch.cat([p.detach().reshape(-1).cpu() for p in self.parameters]).numpy().copy()

    def assign(self, vector: np.ndarray) -> None:
        import torch
        if vector.shape != self.base.shape or not np.isfinite(vector).all():
            raise ValueError("Invalid parameter vector")
        offset = 0
        with torch.no_grad():
            for p in self.parameters:
                count = p.numel()
                p.copy_(torch.as_tensor(vector[offset:offset + count], dtype=p.dtype, device=p.device).reshape(p.shape))
                offset += count
