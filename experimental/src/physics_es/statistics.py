"""Paired independent-run uncertainty and explicit compute comparisons."""
from __future__ import annotations
import numpy as np


def paired_interval(baseline: list[float], candidate: list[float], seed: int,
                    resamples: int = 10000) -> dict:
    a, b = np.asarray(baseline), np.asarray(candidate)
    if a.shape != b.shape or a.ndim != 1 or not 3 <= len(a) <= 5:
        raise ValueError("Use three to five paired independent optimization seeds")
    if not np.isfinite(a).all() or not np.isfinite(b).all() or resamples < 100:
        raise ValueError("Invalid statistics inputs")
    d = b - a
    samples = np.random.default_rng(seed).choice(d, size=(resamples, len(d))).mean(axis=1)
    return {"baseline_mean": float(a.mean()), "candidate_mean": float(b.mean()),
            "paired_difference": float(d.mean()), "ci95": np.quantile(samples, [.025, .975]).tolist(),
            "unit": "independent optimization run", "method": "paired percentile bootstrap",
            "caution": "Intervals with 3–5 runs have limited precision"}


def scaling(serial_seconds: float, parallel_seconds: float, workers: int) -> dict:
    if min(serial_seconds, parallel_seconds, workers) <= 0:
        raise ValueError("Positive times and worker count are required")
    return {"speedup": serial_seconds / parallel_seconds,
            "efficiency": serial_seconds / (parallel_seconds * workers)}
