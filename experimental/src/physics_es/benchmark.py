"""Fail-closed benchmark contract and complete-coverage adapter boundary."""
from __future__ import annotations
import re
from typing import Callable
from .artifacts import digest

TASKS = {"discovery", "geometry", "phonons_thermal_conductivity", "md", "diatomic"}


def validate_contract(manifest: dict) -> str:
    if manifest["status"] != "frozen" or not re.fullmatch(r"[a-f0-9]{40}", manifest.get("revision") or ""):
        raise ValueError("Freeze an exact upstream commit")
    for key in ("eligible_track", "required_elements", "datasets", "units", "reference_conventions", "submission_checklist"):
        if not manifest.get(key):
            raise ValueError(f"Incomplete benchmark contract: {key}")
    if manifest["contribution_review"] != "complete" or set(manifest["tasks"]) != TASKS:
        raise ValueError("Review the contribution guide and all applicable tasks")
    for name, task in manifest["tasks"].items():
        if not all(task.get(k) for k in ("schema", "metrics", "protocol", "tolerances", "missing_policy")):
            raise ValueError(f"Incomplete task: {name}")
    for dataset in manifest["datasets"]:
        if not all(dataset.get(k) for k in ("version", "sha256", "license", "provenance")):
            raise ValueError("Incomplete dataset lineage")
    if manifest["tasks"]["discovery"].get("reference_hull") != "official_DFT":
        raise ValueError("Discovery requires the official DFT reference hull")
    return digest(manifest)


def export_predictions(manifest: dict, task: str, expected_ids: list[str], rows: list[dict],
                       upstream_validator: Callable[[list[dict], dict], None]) -> list[dict]:
    """Delegate the official schema to the pinned upstream validator; invent no schema."""
    validate_contract(manifest)
    if task not in manifest["tasks"] or not expected_ids or len(set(expected_ids)) != len(expected_ids):
        raise ValueError("Invalid task or expected IDs")
    ids = [row["id"] for row in rows]
    if len(set(ids)) != len(ids) or set(ids) != set(expected_ids):
        raise ValueError("Incomplete or duplicate prediction coverage")
    upstream_validator(rows, manifest["tasks"][task])
    return sorted(rows, key=lambda row: row["id"])
