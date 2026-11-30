"""Frozen minimization objective; independent validation never supplies rewards."""
from __future__ import annotations
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class Score:
    value: float
    eligible: bool
    reasons: tuple[str, ...] = ()


def fitness(result: dict, frozen_spec: dict) -> Score:
    if result["split"] != "fitness":
        raise ValueError("Only the fitness partition can supply ES rewards")
    allowed = {"energy_rmse", "force_rmse", "stress_rmse", "elastic_rmse", "md_drift", "md_failure"}
    terms = frozen_spec["terms"]
    if not terms or set(terms) - allowed:
        raise ValueError("Unsupported fitness property; held-out properties cannot supply rewards")
    if not {"energy_rmse", "force_rmse", "stress_rmse"} <= terms.keys():
        raise ValueError("All E/F/S anchors are required")
    penalty = frozen_spec["failure_penalty"]
    if not math.isfinite(penalty) or penalty <= 0:
        raise ValueError("Failure penalty must be finite and positive")
    for key, term in terms.items():
        if not all(math.isfinite(term[k]) for k in ("scale", "weight", "maximum")):
            raise ValueError(f"Nonfinite specification: {key}")
        if term["scale"] <= 0 or term["weight"] < 0 or term["maximum"] < 0:
            raise ValueError(f"Invalid specification: {key}")
    reasons = []
    total = 0.0
    if any(row["status"] != "ok" for row in result["records"]):
        reasons.append("evaluation failure")
    for name, term in terms.items():
        value = result["metrics"].get(name)
        if value is None or not math.isfinite(value) or value < 0 or value > term["maximum"]:
            reasons.append(name)
        else:
            total += term["weight"] * value / term["scale"]
    return Score(penalty if reasons else total, not reasons, tuple(reasons))
