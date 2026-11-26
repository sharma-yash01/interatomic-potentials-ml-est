#!/usr/bin/env python3
"""Collect the separately scheduled defect-size calculations without filling missing data."""
from pathlib import Path
import argparse,json
ROOT=Path(__file__).resolve().parents[1]

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',type=Path,required=True)
    args=parser.parse_args();p=json.loads((ROOT/args.protocol).read_text());suite=ROOT/p['run_directory']
    results={};missing=[]
    for nr in p['repeats']:
        path=suite/f'n{8*nr**3}'/'summary.json'
        if not path.exists():missing.append(8*nr**3);continue
        r=json.loads(path.read_text())
        if r['state']=='running':missing.append(8*nr**3);continue
        results[8*nr**3]=r
    if missing:
        print('Waiting for defect-size cases:',missing,flush=True);return
    sizes=sorted(results);table=[]
    for template in p['template_ids']:
        row={'id':template,'by_pristine_size':{}}
        for size in sizes:
            found=next((x for x in results[size].get('cases',[]) if x['id']==template),None)
            row['by_pristine_size'][str(size)]=found
        available=[(s,row['by_pristine_size'][str(s)]) for s in sizes if row['by_pristine_size'][str(s)] and row['by_pristine_size'][str(s)].get('state')=='completed']
        if len(available)>=2:
            (sa,a),(sb,b)=available[-2:]
            key='formation_energy_eV' if a.get('formation_energy_eV') is not None and b.get('formation_energy_eV') is not None else 'energy_excess_eV'
            delta=b[key]-a[key]
            row['largest_two_sizes']={'sizes':[sa,sb],'quantity':key,'change_eV':delta,'within_declared_0p02_eV_tolerance':abs(delta)<=p['size_energy_tolerance_eV']}
        table.append(row)
    failed=sum(r.get('state') not in ['completed','completed_with_failures'] for r in results.values())
    unsuccessful=sum(x.get('failed_or_unconverged_cases',0) for x in results.values())
    report={'state':'completed_with_failures' if failed or unsuccessful else 'completed','route':p['model_selector']['training_route'],
            'sizes':sizes,'case_results':table,'failed_size_jobs':failed,'failed_or_unconverged_cases':unsuccessful,
            'size_energy_tolerance_eV':p['size_energy_tolerance_eV'],'force_energy_tolerance_eV':p['force_energy_tolerance_eV'],
            'interpretation':'Finite-size and tighter-force comparisons are reported, not assumed converged. Inspect relaxation failures, final defect identity, and reference levels before treating differences as accuracy scores.',
            'final_prediction_test_evaluated':False}
    path=suite/'comparison.json';temporary=path.with_suffix('.tmp');temporary.write_text(json.dumps(report,indent=2)+'\n');temporary.replace(path)
    print('Saved defect size/force comparison:',path,flush=True)

if __name__=='__main__':main()
