"""Immutable, content-addressed experiment artifacts."""
from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import platform
import re
import subprocess
import tempfile
from pathlib import Path
from typing import Any


def digest(value: Any) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, allow_nan=False).encode()).hexdigest()


def file_hash(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, value: Any) -> None:
    """Publish a complete file atomically; never replace an existing artifact."""
    payload = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(dir=path.parent, prefix=".partial-")
    try:
        with os.fdopen(fd, "w") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
    finally:
        os.unlink(temporary)


def environment() -> dict:
    versions = {}
    for package in ("numpy", "PyYAML", "mace-torch", "torch", "ase", "lammps"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    cuda = None
    if versions["torch"]:
        import torch
        cuda = torch.version.cuda
    return {"python": platform.python_version(), "platform": platform.platform(),
            "packages": versions, "cuda": cuda}


class Registry:
    """One immutable record per version; concurrent creators cannot overwrite."""
    def __init__(self, root: Path):
        self.root = root

    def register(self, record: dict) -> Path:
        required = {"version", "parent", "git_hash", "config_hash", "model_hash", "data_hash",
                    "environment_hash", "benchmark_revision", "seeds", "metrics", "compute",
                    "outputs", "hypothesis", "refutation", "status"}
        if required - record.keys():
            raise ValueError(f"Missing registry fields: {sorted(required - record.keys())}")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", record["version"]):
            raise ValueError("Unsafe version ID")
        for key in ("config_hash", "model_hash", "data_hash", "environment_hash"):
            if not isinstance(record[key], str) or not re.fullmatch(r"[a-f0-9]{64}", record[key]):
                raise ValueError(f"Invalid SHA-256: {key}")
        if not isinstance(record["git_hash"], str) or not re.fullmatch(r"[a-f0-9]{40}", record["git_hash"]):
            raise ValueError("Invalid git commit hash")
        if any(not isinstance(seed, int) or seed < 0 for seed in record["seeds"]):
            raise ValueError("Seeds must be nonnegative integers")
        if record["parent"] is not None and not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", record["parent"]):
            raise ValueError("Unsafe parent version ID")
        if not record["seeds"] or not record["hypothesis"] or not record["refutation"]:
            raise ValueError("Seeds, hypothesis and refutation are required")
        if record["parent"] is not None and not (self.root / f'{record["parent"]}.json').is_file():
            raise ValueError("Parent version is not registered")
        path = self.root / f'{record["version"]}.json'
        write_json(path, record)
        return path


def git_revision(root: Path) -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()
