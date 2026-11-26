#!/usr/bin/env python3
"""Portable entry point for the copied, hash-pinned SiC scientific routines."""
import argparse, hashlib, importlib.util, json, os, subprocess, sys, sysconfig
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--route',choices=['scratch','fine_tuning'],required=True)
    p.add_argument('--mode',choices=['short-md','md-checks','elastic','thermal','defects','summarize-thermal','summarize-defects'],required=True)
    p.add_argument('--device',choices=['cpu','cuda'],default='cuda');p.add_argument('--case-index',type=int);p.add_argument('--size-index',type=int)
    p.add_argument('--lammps-site',type=Path);p.add_argument('--video-site',type=Path);p.add_argument('--dry-run',action='store_true');a=p.parse_args()
    mode=a.mode;folder=Path('protocols')/a.route
    if mode in ['short-md','md-checks','defects'] and a.device!='cuda':p.error('This preserved routine requires CUDA; CPU is supported for elasticity and prediction scoring')
    if mode=='thermal' and a.case_index not in range(8):p.error('Thermal --case-index must be 0 through 7')
    if mode=='md-checks' and a.case_index not in range(2):p.error('MD --case-index must be 0 or 1')
    if mode=='defects' and a.size_index not in range(3):p.error('Defect --size-index must be 0, 1 or 2')
    if mode in ['short-md','md-checks']:
        lammps=a.lammps_site
        if lammps is None:
            spec=importlib.util.find_spec('lammps')
            if spec is None:p.error('Install the LAMMPS Python interface, or provide --lammps-site')
            lammps=Path(spec.origin).parent.parent
        video=a.video_site or Path(sysconfig.get_paths()['purelib'])
    if mode=='short-md':commands=[['run_sic_lammps.py','--protocol',str(folder/'md.json'),'--lammps-site',str(lammps)]]
    elif mode=='md-checks':
        base=json.loads((ROOT/folder/'md.json').read_text());q=json.loads((ROOT/'protocols/md-convergence-template.json').read_text())
        q.update(model=base['model'],name=a.route,run_directory='outputs/'+a.route+'/md-checks')
        for c in q['cases']:
            rel=str(Path(base['run_directory'])/c['id']/'nve/trajectory.xyz');source=ROOT/rel
            if not source.is_file():p.error('Run short-md first; missing '+rel)
            c.update(initial_trajectory=rel,initial_trajectory_sha256=sha(source))
        rel=Path('outputs')/a.route/'md-checks-execution.json';dest=ROOT/rel;text=json.dumps(q,indent=2)+'\n'
        if not a.dry_run:
            dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists() and dest.read_text()!=text:raise RuntimeError('Saved MD execution protocol changed')
            if not dest.exists():dest.write_text(text)
        commands=[['run_sic_md_convergence_generic.py','--protocol',str(rel),'--case-index',str(a.case_index),'--lammps-site',str(lammps),'--video-site',str(video)]]
    elif mode in ['elastic','thermal']:
        command=['run_sic_bulk_properties.py','--protocol',str(folder/'bulk.json'),'--mode',mode,'--device',a.device]
        if mode=='thermal':command+=['--case-index',str(a.case_index)]
        commands=[command]
    elif mode=='defects':commands=[['run_sic_defects.py','--protocol',str(folder/'defects.json'),'--size-index',str(a.size_index)]]
    elif mode=='summarize-thermal':commands=[['summarize_sic_bulk_properties.py','--protocol',str(folder/'bulk.json')]]
    else:commands=[[n,'--protocol',str(folder/'defects.json')] for n in ['summarize_sic_defects.py','compare_sic_defect_reactions.py']]
    env=dict(os.environ);env.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1');env.setdefault('OMP_NUM_THREADS','2');env.setdefault('MPLBACKEND','Agg')
    for command in commands:
        argv=[sys.executable,str(ROOT/'scripts'/command[0]),*command[1:]]
        if a.dry_run:print(json.dumps({'command':argv,'working_directory':str(ROOT)}))
        else:subprocess.run(argv,cwd=ROOT,env=env,check=True)
if __name__=='__main__':main()
