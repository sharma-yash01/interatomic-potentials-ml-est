#!/usr/bin/env python3
"""Evaluate a supplied baseline using the recorded energy/force/stress conventions."""
import argparse, csv, hashlib, json, math, os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def empty():return dict(n=0,e2=0.,ea=0.,f2=0.,fa=0.,nf=0,s2=0.,ns=0)
def metrics(a):
    return {'energy_RMSE_meV_atom':1000*math.sqrt(a['e2']/a['n']),'energy_MAE_meV_atom':1000*a['ea']/a['n'],
            'force_RMSE_eV_A':math.sqrt(a['f2']/a['nf']),'force_MAE_eV_A':a['fa']/a['nf'],
            'stress_RMSE_meV_A3':1000*math.sqrt(a['s2']/a['ns']),'configurations':a['n']}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--route',choices=['scratch','fine_tuning'],required=True)
    p.add_argument('--device',choices=['cpu','cuda'],default='cpu');p.add_argument('--data',type=Path);p.add_argument('--membership',type=Path)
    p.add_argument('--limit',type=int);p.add_argument('--output',type=Path);a=p.parse_args()
    if a.limit is not None and a.limit<1:p.error('--limit must be positive')
    manifest=json.loads((ROOT/'data/partitions/sic-stratified-v1/manifest.json').read_text())
    data=a.data.resolve() if a.data else ROOT/manifest['partitions']['test']['path']
    if not data.is_file():p.error('Prepare the data first with scripts/fetch_data.py')
    if a.data is None and sha(data)!=manifest['partitions']['test']['sha256']:raise RuntimeError('Fixed benchmark changed')
    member_path=a.membership.resolve() if a.membership else (ROOT/manifest['membership']['test']['path'] if a.data is None else None)
    if a.membership is None and a.data is None and sha(member_path)!=manifest['membership']['test']['sha256']:raise RuntimeError('Benchmark membership changed')
    members=json.loads(member_path.read_text()) if member_path else None
    info=json.loads((ROOT/'models/manifest.json').read_text())['models'][a.route];model=ROOT/info['path']
    if sha(model)!=info['sha256']:raise RuntimeError('Baseline model checksum differs')
    out=a.output.resolve() if a.output else ROOT/'outputs'/a.route/'predictions.json';csv_path=out.with_suffix('.csv')
    if out.exists() or csv_path.exists():raise FileExistsError('Choose new output paths; existing results are preserved')
    out.parent.mkdir(parents=True,exist_ok=True)
    os.environ.setdefault('TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD','1')
    import numpy as np
    import torch
    from ase.io import iread
    from mace.calculators import MACECalculator
    torch.set_num_threads(2);calc=MACECalculator(model_paths=str(model),device=a.device,default_dtype='float64')
    groups={'all':empty()};count=0
    with csv_path.open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(['index','group','atoms','energy_error_meV_atom','force_RMSE_eV_A','stress_RMSE_meV_A3'])
        for i,atoms in enumerate(iread(data,format='extxyz')):
            if a.limit is not None and i>=a.limit:break
            e0=float(atoms.get_potential_energy());f0=atoms.get_forces();s0=atoms.get_stress(voigt=False);atoms.calc=calc
            e=(float(atoms.get_potential_energy())-e0)/len(atoms);df=atoms.get_forces()-f0;ds=atoms.get_stress(voigt=False)-s0
            if not np.isfinite([e,np.square(df).sum(),np.square(ds).sum()]).all():raise RuntimeError('Nonfinite prediction')
            group=members[i]['group'] if members is not None else 'custom_input';groups.setdefault(group,empty())
            for key in ['all',group]:
                acc=groups[key];acc['n']+=1;acc['e2']+=e*e;acc['ea']+=abs(e);acc['f2']+=float(np.square(df).sum());acc['fa']+=float(np.abs(df).sum());acc['nf']+=df.size;acc['s2']+=float(np.square(ds).sum());acc['ns']+=ds.size
            writer.writerow([i,group,len(atoms),1000*e,float(np.sqrt(np.square(df).mean())),1000*float(np.sqrt(np.square(ds).mean()))]);count+=1
    if not count:raise RuntimeError('No configurations scored')
    if a.limit is None and members is not None and count!=len(members):raise RuntimeError('Membership count differs')
    role='smoke_subset' if a.limit is not None else ('fixed_benchmark' if a.data is None else 'custom_input')
    result={'state':'completed','route':a.route,'role':role,'model_sha256':info['sha256'],'data_sha256':sha(data),'inference_dtype':'float64','metrics':{k:metrics(v) for k,v in groups.items()},
            'definition':'Energy errors per configuration per atom; pooled Cartesian force components; full 3x3 stress components.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'output':str(out),'role':role,'metrics':result['metrics']['all']}))
if __name__=='__main__':main()
