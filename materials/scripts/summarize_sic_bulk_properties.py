#!/usr/bin/env python3
"""Collect repeat-seed expansion curves with explicit incomplete-sampling status."""
from pathlib import Path
import argparse, fcntl, json
import numpy as np
from sic_physical_common import ROOT, digest
from run_sic_lammps import save


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',type=Path,required=True)
    args=parser.parse_args(); p=json.loads((ROOT/args.protocol).read_text())
    suite=ROOT/p['run_directory']; suite.mkdir(parents=True,exist_ok=True)
    with (suite/'summary.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        found=[]; missing=[]; failed=[]; hashes=set()
        for i,case in enumerate(p['thermal']['cases']):
            folder=suite/f'thermal/case-{i:02d}'
            status_path=folder/'summary.json'; result_path=folder/'thermal-results.json'
            status=json.loads(status_path.read_text()) if status_path.exists() else {}
            if status.get('state')=='failed': failed.append({'case_index':i,'case':case,'error':status.get('error')})
            if status.get('state')!='completed' or not result_path.exists():missing.append(i);continue
            hashes.add(json.loads((folder/'resolved-model.json').read_text())['sha256'])
            found.append(json.loads(result_path.read_text()))
        if len(hashes)>1:raise RuntimeError('Cannot combine different model checkpoints')
        means=[]
        for temp in sorted({x['temperature_K'] for x in p['thermal']['cases']}):
            rs=[r for r in found if r['case']['temperature_K']==temp]
            if not rs:continue
            vals=np.array([r['mean_lattice_A'] for r in rs]); block_vars=np.array([r['block_sem']['lattice_A']**2 for r in rs])
            internal_sem=float(np.sqrt(block_vars.sum())/len(rs))
            seed_sem=float(vals.std(ddof=1)/np.sqrt(len(rs))) if len(rs)>1 else None
            combined=max(internal_sem,seed_sem or 0)
            means.append({'temperature_K':temp,'temperature_C':temp-273.15,'seeds_completed':len(rs),
                          'mean_lattice_A':float(vals.mean()),'block_propagated_sem_A':internal_sem,'between_seed_sem_A':seed_sem,
                          'conservative_sem_A':combined,'individual_results':rs})
        intervals=[]
        for left,right in zip(means[:-1],means[1:]):
            dt=right['temperature_K']-left['temperature_K']
            alpha=float(np.log(right['mean_lattice_A']/left['mean_lattice_A'])/dt)
            sem=float(np.hypot(left['conservative_sem_A']/left['mean_lattice_A'],right['conservative_sem_A']/right['mean_lattice_A'])/dt)
            intervals.append({'temperature_interval_K':[left['temperature_K'],right['temperature_K']],
                              'logarithmic_mean_linear_alpha_per_K':alpha,'sampling_sem_per_K':sem})
        overall=None
        if len(means)>1 and means[0]['temperature_K']==293.15 and means[-1]['temperature_K']==1273.15:
            a,b=means[0],means[-1];delta=b['temperature_K']-a['temperature_K']
            # Match the conventional finite-interval mean expansion definition Delta L/(L0 Delta T).
            mean=(b['mean_lattice_A']/a['mean_lattice_A']-1)/delta
            sigma=np.hypot(b['conservative_sem_A']/a['mean_lattice_A'],b['mean_lattice_A']*a['conservative_sem_A']/a['mean_lattice_A']**2)/delta
            overall={'range_C':[20,1000],'mean_linear_expansion_per_K':float(mean),'sampling_sem_per_K':float(sigma),
                     'experimental_mean_per_K':4.45e-6,'difference_per_K':float(mean-4.45e-6),
                     'source':'https://ntrs.nasa.gov/citations/19870041465',
                     'scope':'Li/Bradt published approximate interval mean; experimental uncertainty not supplied by the accessible abstract. Classical MD and XRD include different nuclear/finite-size effects.'}
        result={'state':'completed' if not missing else 'incomplete','route':p['route'],'model_sha256':next(iter(hashes),None),
                'missing_case_indices':missing,'failed_cases':failed,'temperatures':means,'intervals':intervals,'full_range_comparison':overall,
                'final_reward_ready':False,'status_note':'Initial measurement. Inspect pressure/temperature statistics, independent seeds, drift, block-length convergence and size/timestep sensitivity before freezing a reward. Thermal sampling uncertainty is not total model/experimental uncertainty.',
                'final_prediction_test_evaluated':False}
        save(suite/'thermal-comparison.json',result)
        print(json.dumps({'state':result['state'],'completed_cases':len(found),'missing_cases':len(missing),'failed_cases':len(failed)}))

if __name__=='__main__':main()
