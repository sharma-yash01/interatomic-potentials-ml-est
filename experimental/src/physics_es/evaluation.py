"""Shared evaluation harness with complete attempt records and cost accounting."""
from __future__ import annotations

import time
from typing import Protocol, Sequence
import numpy as np
from .data import Structure, SPLITS


class Potential(Protocol):
    def predict(self, structure: Structure) -> tuple[float, np.ndarray, np.ndarray]: ...


def evaluate(model: Potential, suite: Sequence[Structure], split: str, protocol: dict,
             seeds: Sequence[int], budget: dict) -> dict:
    if split not in SPLITS or split == "train":
        raise ValueError("Evaluation requires fitness or validation structures")
    if not suite or not seeds or len(set(seeds)) != len(seeds):
        raise ValueError("Nonempty suite and unique seeds are required")
    if protocol["task"] != "efs":
        raise ValueError("Use the physics adapter for non-E/F/S protocols")
    if budget["wall_seconds"] <= 0 or budget["gpus"] < 0:
        raise ValueError("Invalid compute budget")
    ids = set()
    for s in suite:
        s.validate()
        if s.split != split or s.reference != protocol["reference"] or s.id in ids:
            raise ValueError("Mixed split/reference or duplicate structure ID")
        ids.add(s.id)
    start = time.monotonic()
    records = []
    for s in suite:
        row = {"id": s.id, "group": s.group, "parent": s.parent, "atoms": len(s.numbers)}
        if time.monotonic() - start >= budget["wall_seconds"]:
            row.update(status="budget_exhausted", error="Wall-time limit reached")
        else:
            before = time.monotonic()
            try:
                e, f, stress = model.predict(s)
                f, stress = np.asarray(f), np.asarray(stress)
                if np.shape(e) != () or f.shape != s.forces.shape or stress.shape != (3, 3):
                    raise ValueError("Prediction shape mismatch")
                if not np.isfinite(e) or not np.isfinite(f).all() or not np.isfinite(stress).all():
                    raise ValueError("Nonfinite prediction")
                row.update(status="ok", energy_error=float((e - s.energy) / len(s.numbers)),
                           force_squared_error=float(np.sum((f - s.forces)**2)),
                           stress_squared_error=float(np.sum((stress - s.stress)**2)))
            except Exception as exc:
                row.update(status="failed", error=f"{type(exc).__name__}: {exc}")
            row["elapsed_seconds"] = time.monotonic() - before
        records.append(row)
    def aggregate(rows: list[dict]) -> dict:
        # Incomplete coverage has no aggregate. No survivor-only improvement claims.
        if not rows or any(r["status"] != "ok" for r in rows):
            return {}
        return {"energy_rmse": float(np.sqrt(np.mean([r["energy_error"]**2 for r in rows]))),
                "force_rmse": float(np.sqrt(sum(r["force_squared_error"] for r in rows) /
                                            (3 * sum(r["atoms"] for r in rows)))),
                "stress_rmse": float(np.sqrt(sum(r["stress_squared_error"] for r in rows) / (9 * len(rows))))}
    elapsed = time.monotonic() - start
    return {"split": split, "protocol": protocol, "seeds": list(seeds), "records": records,
            "metrics": aggregate(records), "by_group": {g: aggregate([r for r in records if r["group"] == g])
                                                         for g in sorted({s.group for s in suite})},
            "uncertainty": None, "uncertainty_reason": "Deterministic inference; use independent paired runs for intervals",
            "elapsed_seconds": elapsed, "gpu_hours": budget["gpus"] * elapsed / 3600,
            "artifacts": []}
