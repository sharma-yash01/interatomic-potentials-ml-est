"""Optional shadow controller for one action family: development fidelity."""
from __future__ import annotations
from dataclasses import dataclass, asdict
from typing import Callable
from pathlib import Path
from .artifacts import write_json


@dataclass(frozen=True)
class Decision:
    action: str
    confidence: float


def decide(state: dict, policy: Callable[[dict], Decision], specification: dict,
           trace: Path) -> str:
    if state["split"] not in {"fitness", "validation"}:
        raise ValueError("Controller state must contain development metrics only")
    actions = specification["actions"]
    fallback = specification["fallback"]
    if fallback not in actions or state["remaining_gpu_hours"] < 0:
        raise ValueError("Invalid fallback or remaining budget")
    def admissible(action: str) -> bool:
        return action in actions and 0 <= actions[action]["gpu_hours"] <= state["remaining_gpu_hours"]
    if not admissible(fallback):
        raise ValueError("The fixed fallback exceeds the remaining budget")
    reason = None
    proposed = None
    try:
        proposed = policy(dict(state))
        if not 0 <= proposed.confidence <= 1 or proposed.confidence < specification["minimum_confidence"]:
            raise ValueError("Low or invalid confidence")
        if not admissible(proposed.action):
            raise ValueError("Unknown or unaffordable action")
        action = proposed.action
    except Exception as exc:
        action, reason = fallback, f"{type(exc).__name__}: {exc}"
    executed = fallback if specification["shadow"] else action
    write_json(trace, {"state": state, "specification": specification,
                       "proposal": asdict(proposed) if isinstance(proposed, Decision) else None,
                       "validated": action, "executed": executed, "fallback_reason": reason})
    return executed
