"""Development-only data contract. No official test reader is provided."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence
import numpy as np

UNITS = {"energy": "eV", "forces": "eV/angstrom", "stress": "eV/angstrom^3",
         "length": "angstrom", "stress_sign": "tension-positive",
         "voigt_order": "xx yy zz yz xz xy"}
SPLITS = {"train", "fitness", "validation"}


@dataclass
class Structure:
    id: str
    parent: str
    group: str
    split: str
    reference: str
    numbers: np.ndarray
    positions: np.ndarray
    cell: np.ndarray
    pbc: np.ndarray
    energy: float
    forces: np.ndarray
    stress: np.ndarray

    def validate(self) -> None:
        if self.split not in SPLITS:
            raise ValueError("Only train, fitness and validation data are permitted")
        if not all((self.id, self.parent, self.group, self.reference)):
            raise ValueError("Structure identity, parent, group and reference are required")
        n = len(self.numbers)
        if n < 2 or np.asarray(self.numbers).shape != (n,):
            raise ValueError("Use multiatom structures; keep isolated E0 references separate")
        if np.any(np.asarray(self.numbers) != np.asarray(self.numbers, dtype=int)) or np.any(self.numbers < 1):
            raise ValueError("Invalid atomic numbers")
        for value, shape in ((self.positions, (n, 3)), (self.forces, (n, 3)),
                             (self.cell, (3, 3)), (self.stress, (3, 3)), (self.pbc, (3,))):
            if np.shape(value) != shape or not np.isfinite(value).all():
                raise ValueError(f"Invalid shape or values; expected {shape}")
        if not np.isfinite(self.energy) or not np.all(self.pbc == True):
            raise ValueError("Periodic finite references are required")
        if np.linalg.det(self.cell) <= 0 or not np.allclose(self.stress, self.stress.T):
            raise ValueError("Invalid cell or asymmetric reference stress")


def audit(structures: Sequence[Structure], tolerance: float) -> dict:
    """Check parent overlap and aligned periodic geometries across development splits.

    The geometric check allows translation and periodic wrapping, but not atom
    permutations or cell-basis changes. Provenance parent IDs remain mandatory.
    """
    if not structures or tolerance <= 0:
        raise ValueError("Nonempty structures and positive tolerance are required")
    ids: set[str] = set()
    parents: dict[str, str] = {}
    for s in structures:
        s.validate()
        if s.id in ids:
            raise ValueError(f"Duplicate ID: {s.id}")
        ids.add(s.id)
        if s.parent in parents and parents[s.parent] != s.split:
            raise ValueError(f"Parent leakage: {s.parent}")
        parents[s.parent] = s.split
    for i, a in enumerate(structures):
        for b in structures[i + 1:]:
            if a.split == b.split or not np.array_equal(a.numbers, b.numbers):
                continue
            if not np.allclose(a.cell, b.cell, atol=tolerance, rtol=0):
                continue
            delta = (a.positions - b.positions) @ np.linalg.inv(a.cell)
            delta -= delta[0]
            delta -= np.rint(delta)
            if np.max(np.linalg.norm(delta @ a.cell, axis=1)) <= tolerance:
                raise ValueError(f"Geometry leakage: {a.id}, {b.id}")
    return {"structures": len(ids), "parents": len(parents), "tolerance_angstrom": tolerance,
            "limitation": "No atom-permutation or lattice-basis equivalence search"}


def load_development(path: str, split: str, reference: str) -> list[Structure]:
    """Read only explicit development JSON; validate metadata before array access."""
    import json
    from pathlib import Path
    if split not in SPLITS:
        raise ValueError("Test access is forbidden")
    document = json.loads(Path(path).read_text())
    if document["split"] != split or document["reference"] != reference or document["units"] != UNITS:
        raise ValueError("Dataset split, reference or units mismatch")
    result = []
    for row in document["structures"]:
        row = dict(row)
        for key in ("numbers", "positions", "cell", "pbc", "forces", "stress"):
            row[key] = np.asarray(row[key])
        s = Structure(**row, split=split, reference=reference)
        s.validate()
        result.append(s)
    audit(result, document["duplicate_tolerance_angstrom"])
    return result
