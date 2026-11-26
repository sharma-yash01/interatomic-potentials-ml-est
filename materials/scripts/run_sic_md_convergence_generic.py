#!/usr/bin/env python3
"""Repeat SiC NVE from the exact saved state for timestep and duration checks."""
from pathlib import Path
from datetime import datetime, timezone
import argparse,csv,importlib.metadata,json,os,sys,time,traceback
import numpy as np
from ase.io import read,write
from run_sic_lammps import MaceLammps, run_stage, sha, save
ROOT=Path(__file__).resolve().parents[1]

def window_metrics(path,stop,atoms):
    with path.open() as stream:rows=[r for r in csv.DictReader(stream) if float(r['time_ps'])<=stop+1e-10]
    t=np.array([float(r['time_ps']) for r in rows]); e=np.array([float(r['total_eV']) for r in rows])*1000/atoms
    drift=float(np.polyfit(t,e,1)[0])
    return {'duration_ps':float(t[-1]),'samples':len(rows),'signed_energy_drift_meV_per_atom_per_ps':drift,
            'absolute_energy_drift_meV_per_atom_per_ps':abs(drift),'energy_span_meV_per_atom':float(np.ptp(e)),
            'maximum_energy_departure_meV_per_atom':float(np.abs(e-e[0]).max()),
            'temperature_mean_K':float(np.mean([float(r['temperature_K']) for r in rows])),
            'minimum_separation_A':min(float(r['minimum_separation_A']) for r in rows)}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',type=Path,required=True)
    parser.add_argument('--case-index',type=int,required=True)
    parser.add_argument('--lammps-site',type=Path,required=True)
    parser.add_argument('--video-site',type=Path,required=True)
    args=parser.parse_args(); sys.path.append(str(args.lammps_site.resolve()))
    protocol_path=(ROOT/args.protocol).resolve(); p=json.loads(protocol_path.read_text()); case=p['cases'][args.case_index]
    for relative,expected in p['implementation_sha256'].items():
        if sha(ROOT/relative)!=expected:raise SystemExit('Frozen implementation changed: '+relative)
    model=ROOT/p['model']['path']; source=ROOT/case['initial_trajectory']
    if sha(model)!=p['model']['sha256'] or sha(source)!=case['initial_trajectory_sha256']:raise SystemExit('Pinned model/start trajectory changed')
    output=ROOT/p['run_directory']/case['id'];output.mkdir(parents=True,exist_ok=False)
    (output/'protocol.json').write_bytes(protocol_path.read_bytes())
    initial=read(source,index=0)
    write(output/'initial.xyz',initial,format='extxyz');np.save(output/'initial-velocities-ase.npy',initial.get_velocities())
    report={'state':'running','case':case['id'],'job_id':os.environ.get('SLURM_JOB_ID'),
            'started_at_utc':datetime.now(timezone.utc).isoformat(),'model':p['model'],
            'initial_xyz_sha256':sha(output/'initial.xyz'),'initial_velocities_sha256':sha(output/'initial-velocities-ase.npy'),
            'protocol_sha256':sha(protocol_path),'final_prediction_test_evaluated':False,'checks':{}}
    save(output/'summary.json',report)
    try:
        import torch
        torch.set_num_threads(2)
        from mace.calculators import MACECalculator
        calc=MACECalculator(model_paths=str(model),device='cuda',default_dtype='float64')
        for name,dt,duration in [('half-timestep',0.25,10.0),('long-duration',0.5,100.0)]:
            bridge=MaceLammps(initial,calc,output/name,dt)
            try:
                bridge.command('fix integrator all nve')
                result=run_stage(bridge,'nve',round(duration*1000/dt),round(p['sample_interval_fs']/dt),p['collision_abort_A'],case['temperature_K'])
                result['windows']={str(stop):window_metrics(bridge.output/'nve/thermodynamics.csv',stop,len(initial)) for stop in ([10] if duration==10 else [10,50,100])}
                report['checks'][name]=result
                save(output/'summary.json',report)
            finally:bridge.close()
        half=report['checks']['half-timestep']['windows']['10']; base=report['checks']['long-duration']['windows']['10']
        report['timestep_comparison']={'same_geometry_and_velocities':True,'dt_0p5_fs':base,'dt_0p25_fs':half,
            'energy_span_ratio_half_over_base':half['energy_span_meV_per_atom']/base['energy_span_meV_per_atom'] if base['energy_span_meV_per_atom'] else None,
            'interpretation':'Compare bounded energy variation and thermal/structural observations; long chaotic trajectories need not match atom-by-atom. No hard pass threshold imposed.'}
        report.update(state='completed',ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output/'summary.json',report)
        sys.path.append(str(args.video_site.resolve()))
        try:
            from render_sic_md import render_case
            report['long_duration_preview']=render_case(output/'long-duration/nve',p['model']['training_route']+' MACE | '+case['id']+' | 100 ps')
        except Exception as error:report['long_duration_preview']={'state':'failed','error':str(error)}
        save(output/'summary.json',report)
        print(json.dumps(report,indent=2),flush=True)
    except BaseException as error:
        report.update(state='failed',error=str(error),traceback=traceback.format_exc(),ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output/'summary.json',report);raise

if __name__=='__main__':main()
