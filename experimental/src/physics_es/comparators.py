"""Numerical controls with the same constrained Score interface as ES."""
from __future__ import annotations
from pathlib import Path
from typing import Callable
import time
import numpy as np
from .fitness import Score
from .artifacts import write_json


def random_search(objective: Callable[[np.ndarray, int], Score], dimension: int,
                  config: dict, directory: Path) -> dict:
    if dimension < 1 or config["candidates"] < 1 or config["scale"] <= 0 or config["wall_seconds"] <= 0:
        raise ValueError("Invalid random-search specification")
    directory.mkdir(parents=True, exist_ok=False)
    write_json(directory / "config.json", config)
    rng = np.random.default_rng(config["seed"])
    center = np.zeros(dimension)
    best = None
    start = time.monotonic()
    for index in range(config["candidates"]):
        if time.monotonic() - start >= config["wall_seconds"]:
            break
        candidate = center.copy() if index == 0 else rng.normal(0, config["scale"], dimension)
        score = objective(candidate, config["evaluation_seed"])
        if not np.isfinite(score.value):
            raise ValueError("Nonfinite random-search score")
        if score.eligible and (best is None or score.value < best):
            center, best = candidate, score.value
        write_json(directory / f"candidate-{index:06d}.json",
                   {"coordinates": candidate.tolist(), "value": score.value, "eligible": score.eligible,
                    "reasons": score.reasons, "elapsed_seconds": time.monotonic() - start})
    result = {"center": center.tolist(), "score": best, "elapsed_seconds": time.monotonic() - start}
    write_json(directory / "result.json", result)
    return result


def supervised_step(model: object, optimizer: object, batch: object,
                    loss_function: Callable, maximum_gradient_norm: float) -> float:
    """Gradient control; caller supplies architecture-specific E/F/S replay loss.

    Force supervision requires create_graph=True in the architecture adapter.
    The caller owns the optimizer and must save its state at each checkpoint.
    """
    import torch
    if maximum_gradient_norm <= 0:
        raise ValueError("Positive gradient norm bound is required")
    optimizer.zero_grad(set_to_none=True)
    loss = loss_function(model, batch)
    if loss.ndim != 0 or not torch.isfinite(loss):
        raise ValueError("Nonfinite or nonscalar supervision loss")
    loss.backward()
    torch.nn.utils.clip_grad_norm_(model.parameters(), maximum_gradient_norm, error_if_nonfinite=True)
    optimizer.step()
    return float(loss.detach())
