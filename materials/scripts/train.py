#!/usr/bin/env python3
"""Run a saved baseline recipe with the source-pinned MACE stopping correction."""
import argparse, os, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',type=Path,required=True);a=p.parse_args()
    config=(ROOT/a.config).resolve()
    if not config.is_file():p.error('Configuration does not exist: '+str(config))
    env=dict(os.environ);env.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1')
    raise SystemExit(subprocess.call([sys.executable,str(ROOT/'scripts/run_mace_with_early_stopping_fix.py'),'--config',str(config)],cwd=ROOT,env=env))
if __name__=='__main__':main()
