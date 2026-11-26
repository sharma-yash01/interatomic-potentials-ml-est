#!/usr/bin/env python3
"""Run pinned MACE with the single-process early-stopping correction."""
from pathlib import Path
import hashlib
import importlib
import importlib.metadata
import json
import runpy

ROOT = Path(__file__).resolve().parents[1]
PATCH = ROOT / "patches/mace-0.3.16-early-stopping/manifest.json"

def main():
    patch = json.loads(PATCH.read_text())
    if importlib.metadata.version("mace-torch") != patch["version"]:
        raise SystemExit("Early-stopping correction is pinned to MACE 0.3.16")
    module = importlib.import_module("mace.tools.train")
    source = Path(module.__file__).read_text()
    if hashlib.sha256(source.encode()).hexdigest() != patch["original_sha256"]:
        raise SystemExit("Installed MACE training source differs from the reviewed source")
    for replacement in patch["replacements"]:
        if source.count(replacement["old"]) != 1:
            raise SystemExit("Early-stopping correction does not match MACE source")
        source = source.replace(replacement["old"], replacement["new"])
    if hashlib.sha256(source.encode()).hexdigest() != patch["patched_sha256"]:
        raise SystemExit("Corrected MACE source differs from the pinned correction")
    exec(compile(source, module.__file__, "exec"), module.__dict__)
    package = importlib.import_module("mace.tools")
    # The CLI calls this re-export, which otherwise retains the original function.
    package.train = module.train
    package.evaluate = module.evaluate
    package.SWAContainer = module.SWAContainer
    print("MACE single-process early-stopping fix active; source SHA256="
          + patch["patched_sha256"], flush=True)
    runpy.run_module("mace.cli.run_train", run_name="__main__")

if __name__ == "__main__":
    main()
