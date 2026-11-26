#!/usr/bin/env python3
"""Relax author-derived neutral SiC defects and evaluate formation energies/order."""
from pathlib import Path
from datetime import datetime,timezone
from collections import Counter
import argparse,csv,json,os,time,traceback
import numpy as np
from scipy.optimize import linear_sum_assignment
from ase import Atoms,units
from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.io import read,write
from ase.optimize import FIRE
from sic_physical_common import ROOT,resolve_model,digest
from run_sic_lammps import save


def differences(positions,sites,lengths):
    delta=positions[:,None,:]-sites[None,:,:]
    return delta-np.rint(delta/lengths)*lengths


def embed_template(template,record,unit,nrepeat):
    """Embed one author's defect plus its local displacement field, not repeated defects."""
    ns=record['source_repeat'];original_cell=template.cell.array.copy()
    source_a=float(template.get_volume()**(1/3)/ns)
    template=template.copy()
    template.set_cell(np.eye(3)*source_a*ns,scale_atoms=True)
    source_unit=unit.copy();source_unit.set_cell(np.eye(3)*source_a,scale_atoms=True)
    sites=source_unit.repeat((ns,ns,ns));big=unit.repeat((nrepeat,nrepeat,nrepeat))
    delta=differences(template.positions,sites.positions,sites.cell.lengths())
    cost=np.sum(delta**2,axis=2);source_rows,site_columns=linear_sum_assignment(cost)
    missing=sorted(set(range(len(sites)))-set(site_columns));extra=sorted(set(range(len(template)))-set(source_rows))
    mismatch=[int(col) for row,col in zip(source_rows,site_columns) if template[row].symbol!=sites[col].symbol]
    if extra:center=template.positions[extra[0]].copy()
    elif missing:center=sites.positions[missing[0]].copy()
    elif mismatch:center=sites.positions[mismatch[0]].copy()
    else:raise ValueError('Template contains no identified defect')
    scale=unit.cell.lengths()[0]/source_a
    shift=(np.floor(nrepeat/2)-np.floor(center/source_a))*unit.cell.lengths()[0]
    target_center=center*scale+shift
    relative=sites.positions-center
    relative-=np.rint(relative/sites.cell.lengths())*sites.cell.lengths()
    target_sites=target_center+relative*scale
    near=differences(target_sites,big.positions,big.cell.lengths())
    d2=np.sum(near**2,axis=2);mapping=np.argmin(d2,axis=1)
    if len(set(mapping))!=len(mapping) or np.sqrt(d2[np.arange(len(mapping)),mapping]).max()>1e-6:
        raise ValueError('Author template failed one-to-one lattice mapping into target cell')
    for row,col in zip(source_rows,site_columns):
        identifier=int(mapping[col]);big.positions[identifier]+=delta[row,col]*scale
        big[identifier].symbol=template[row].symbol
    for row in extra:
        relative=template.positions[row]-center
        relative-=np.rint(relative/template.cell.lengths())*template.cell.lengths()
        big.append(Atoms(template[row].symbol,positions=[target_center+relative*scale])[0])
    if missing:del big[sorted(int(mapping[col]) for col in missing)]
    big.wrap()
    baseline=4*nrepeat**3
    counts=Counter(big.get_chemical_symbols());change={x:counts[x]-baseline for x in ['Si','C']}
    if change!=record['delta_atoms']:raise ValueError('Embedded defect has incorrect composition')
    info={'source_atoms':len(template),'source_repeat':ns,'target_repeat':nrepeat,
          'original_source_cell_A':original_cell.tolist(),
          'homogeneous_source_strain_removed':not bool(np.allclose(original_cell,template.cell.array,atol=1e-6)),
          'missing_host_sites':len(missing),'extra_atoms':len(extra),'substituted_host_sites':len(mismatch),
          'delta_atoms':change,'scale_source_to_target':float(scale),
          'largest_assigned_displacement_A':float(np.sqrt(cost[source_rows,site_columns]).max()*scale),
          'construction':'Minimum-distance one-to-one host-site assignment; embed source defect and displacement field once in a larger perfect cell. Source periodic images are not replicated.'}
    return big,info


def topology(atoms,pristine):
    delta=differences(atoms.positions,pristine.positions,pristine.cell.lengths())
    ds=np.sum(delta**2,axis=2);near=np.argmin(ds,axis=1)
    occupation=np.bincount(near,minlength=len(pristine));symbols=np.array(atoms.get_chemical_symbols())
    missing=[{'site':int(i),'host':pristine[i].symbol} for i in np.flatnonzero(occupation==0)]
    substituted=[];multiple=[]
    for site in np.flatnonzero(occupation):
        occupants=np.flatnonzero(near==site)
        if len(occupants)==1 and atoms[int(occupants[0])].symbol!=pristine[int(site)].symbol:
            substituted.append({'site':int(site),'host':pristine[int(site)].symbol,'species':symbols[occupants[0]]})
        if len(occupants)>1:
            entry={'site':int(site),'host':pristine[int(site)].symbol,'species':symbols[occupants].tolist(),
                   'distances_to_site_A':np.sqrt(ds[occupants,site]).tolist()}
            if len(occupants)==2:
                vec=atoms.positions[occupants[1]]-atoms.positions[occupants[0]]
                vec-=np.rint(vec/atoms.cell.lengths())*atoms.cell.lengths()
                length=float(np.linalg.norm(vec));entry['pair_length_A']=length
                if length>0:
                    direction=vec/length
                    entry['pair_direction']=direction.tolist()
                    directions={'100':np.array([1,0,0]),'010':np.array([0,1,0]),'001':np.array([0,0,1]),
                                '110':np.array([1,1,0])/np.sqrt(2),'1-10':np.array([1,-1,0])/np.sqrt(2),
                                '101':np.array([1,0,1])/np.sqrt(2),'10-1':np.array([1,0,-1])/np.sqrt(2),
                                '011':np.array([0,1,1])/np.sqrt(2),'01-1':np.array([0,1,-1])/np.sqrt(2)}
                    axis,maxdot=max(((name,abs(float(np.dot(direction,d)))) for name,d in directions.items()),key=lambda t:t[1])
                    entry.update(nearest_axis=axis,axis_deviation_degrees=float(np.degrees(np.arccos(np.clip(maxdot,-1,1)))))
            multiple.append(entry)
    return {'empty_sites':missing,'substituted_sites':substituted,'multiply_occupied_sites':multiple,
            'scope':'Nearest-site Wigner-Seitz occupancy and dumbbell geometry diagnostics; not an automatic guarantee of the literature defect identity.'}


def relax(atoms,calculator,destination,fmax,maxsteps,cell=False,stress_tol=0.005):
    destination.mkdir(parents=True,exist_ok=False);atoms=atoms.copy();atoms.calc=calculator
    write(destination/'initial.xyz',atoms,format='extxyz',write_results=False)
    started=time.monotonic();initial_volume=atoms.get_volume()
    record={'state':'running','fmax_eV_per_A':fmax,'max_steps':maxsteps,'cell_mode':'isotropic' if cell else 'fixed',
            'atoms':len(atoms),'started_at_utc':datetime.now(timezone.utc).isoformat()}
    save(destination/'relaxation.json',record)
    try:
        target=FrechetCellFilter(atoms,hydrostatic_strain=True) if cell else atoms
        opt=FIRE(target,logfile=str(destination/'optimizer.log'),maxstep=0.1)
        with (destination/'history.csv').open('w',newline='') as stream:
            writer=csv.writer(stream);writer.writerow(['step','energy_eV','maximum_force_eV_A','pressure_GPa','volume_A3'])
            def observe():
                energy=float(atoms.get_potential_energy());forces=atoms.get_forces();stress=atoms.get_stress()
                if not (np.isfinite(energy) and np.isfinite(forces).all() and np.isfinite(stress).all()):raise ValueError('Nonfinite relaxation observable')
                volume=float(atoms.get_volume())
                if cell and not 0.4<volume/initial_volume<2.5:raise ValueError('Reference cell left declared volume guard')
                maximum=float(np.linalg.norm(forces,axis=1).max());pressure=float(-stress[:3].mean()/units.GPa)
                writer.writerow([opt.nsteps,energy,maximum,pressure,volume]);stream.flush()
                write(destination/'relaxation.xyz',atoms,format='extxyz',append=True)
                save(destination/'progress.json',{'step':opt.nsteps,'energy_eV':energy,'maximum_force_eV_A':maximum,'pressure_GPa':pressure})
            opt.attach(observe,interval=10)
            converged=bool(opt.run(fmax=fmax,steps=maxsteps))
        energy=float(atoms.get_potential_energy());forces=atoms.get_forces();stress=atoms.get_stress()
        maximum=float(np.linalg.norm(forces,axis=1).max());pressure=float(-stress[:3].mean()/units.GPa)
        good=converged and maximum<=fmax and (not cell or abs(pressure)<=stress_tol)
        write(destination/'relaxed.xyz',atoms,format='extxyz')
        write(destination/'relaxed.lammps.data',atoms,format='lammps-data',atom_style='atomic',masses=True,units='metal',specorder=['Si','C'] if 'C' in atoms.get_chemical_symbols() else ['Si'])
        record.update(state='completed' if good else 'not_converged',converged=good,optimizer_converged=converged,
            energy_eV=energy,maximum_force_eV_per_A=maximum,pressure_GPa=pressure,steps=int(opt.nsteps),
            volume_A3=float(atoms.get_volume()),cell_A=atoms.cell.array.tolist(),
            wall_seconds=time.monotonic()-started,ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(destination/'relaxation.json',record);return atoms,record
    except Exception as error:
        record.update(state='failed',converged=False,error=str(error),traceback=traceback.format_exc(),wall_seconds=time.monotonic()-started)
        save(destination/'relaxation.json',record);return atoms,record


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',type=Path,required=True);parser.add_argument('--size-index',type=int,required=True)
    args=parser.parse_args();protocol_path=ROOT/args.protocol;p=json.loads(protocol_path.read_text());nr=p['repeats'][args.size_index]
    for relative,expected in p['implementation_sha256'].items():
        if digest(ROOT/relative)!=expected:raise SystemExit('Pinned implementation changed: '+relative)
    model=resolve_model(p['model_selector']);unit_path=ROOT/p['unit_cell']['path']
    if digest(unit_path)!=p['unit_cell']['sha256']:raise SystemExit('Starting unit cell changed')
    manifest_path=ROOT/p['templates']['manifest']
    if digest(manifest_path)!=p['templates']['sha256']:raise SystemExit('Template manifest changed')
    manifest=json.loads(manifest_path.read_text())
    output=ROOT/p['run_directory']/f'n{8*nr**3}';output.mkdir(parents=True,exist_ok=False)
    (output/'protocol.json').write_bytes(protocol_path.read_bytes());save(output/'resolved-model.json',model)
    (output/'runner.py').write_bytes(Path(__file__).read_bytes())
    report={'state':'running','repeat':nr,'pristine_atoms':8*nr**3,'job_id':os.environ.get('SLURM_JOB_ID'),
            'started_at_utc':datetime.now(timezone.utc).isoformat(),'model':model,'protocol_sha256':digest(protocol_path),
            'template_source':manifest['source'],'literature_comparison_policy':manifest['comparison_policy'],
            'final_prediction_test_evaluated':False,'cases':[]}
    save(output/'summary.json',report)
    try:
        import torch
        torch.set_num_threads(2)
        from mace.calculators import MACECalculator
        calc=MACECalculator(model_paths=str(ROOT/model['path']),device='cuda',default_dtype='float64')
        unit=read(unit_path,format='lammps-data',atom_style='atomic',Z_of_type={1:14,2:6})
        base216,bulk_reference=relax(unit.repeat((3,3,3)),calc,output/'bulk-lattice-reference',p['bulk_fmax_eV_A'],p['max_steps'],cell=True)
        if not bulk_reference.get('converged'):raise RuntimeError('SiC bulk lattice relaxation failed convergence')
        a=float(base216.cell.lengths()[0]/3);unit.set_cell(np.eye(3)*a,scale_atoms=True)
        pristine=unit.repeat((nr,nr,nr));pristine.calc=calc
        bulk_energy=float(pristine.get_potential_energy());write(output/'pristine.xyz',pristine,format='extxyz')
        silicon=bulk('Si','diamond',a=5.43,cubic=True).repeat((2,2,2))
        silicon,silicon_reference=relax(silicon,calc,output/'silicon-diamond-reference',p['bulk_fmax_eV_A'],p['max_steps'],cell=True)
        mu_pair=bulk_energy/(len(pristine)/2)
        mu_si=float(silicon_reference['energy_eV']/len(silicon)) if silicon_reference.get('converged') else None
        mu_c=mu_pair-mu_si if mu_si is not None else None
        report['references']={'bulk_lattice':bulk_reference,'silicon_diamond':silicon_reference,
            'lattice_constant_A':a,'pristine_energy_eV':bulk_energy,'SiC_energy_per_formula_unit_eV':mu_pair,
            'mu_Si_eV':mu_si,'mu_C_eV':mu_c,'limit':'Si-rich',
            'formula':'Eformation=Edefect-Epristine-delta_N_Si*mu_Si-delta_N_C*mu_C; mu_Si=E(diamond Si)/N; mu_C=E(SiC)/Npairs-mu_Si.',
            'scope':'Model-consistent stationary diamond-Si and SiC references. Isolated-atom E0 values are not chemical potentials. No matched PBEsol DFT accuracy score is inferred from PBE literature values.'}
        save(output/'summary.json',report)
        for template_record in manifest['templates']:
            item={'id':template_record['id'],'source_index':template_record['source_index'],
                  'delta_atoms':template_record['delta_atoms'],'literature_formation_energy_eV_PBE':template_record['literature_formation_energy_eV_PBE'],
                  'literature_state':template_record['literature_state']}
            try:
                source=ROOT/template_record['path']
                if digest(source)!=template_record['sha256']:raise RuntimeError('Template changed: '+template_record['id'])
                atoms,construction=embed_template(read(source),template_record,unit,nr)
                item['construction']=construction
                folder=output/template_record['id'];folder.mkdir(exist_ok=False)
                relaxed,result=relax(atoms,calc,folder/'standard',p['defect_fmax_eV_A'],p['max_steps'])
                item['standard']=result
                if nr==p['tight_force_repeat'] and result.get('converged'):
                    tight_atoms,tight=relax(relaxed,calc,folder/'tight-force',p['tight_fmax_eV_A'],p['max_steps'])
                    item['tight_force']=tight
                    if tight.get('converged'):
                        item['tightening_energy_change_eV']=float(tight['energy_eV']-result['energy_eV']);result=tight;relaxed=tight_atoms
                        item['force_tightening_within_tolerance']=bool(abs(item['tightening_energy_change_eV'])<=p['force_energy_tolerance_eV'])
                    else:item['force_tightening_within_tolerance']=False
                if result.get('converged'):
                    excess=float(result['energy_eV']-bulk_energy);d=template_record['delta_atoms']
                    formation=excess-d['Si']*mu_si-d['C']*mu_c if mu_si is not None else None
                    item.update(state='completed',energy_excess_eV=excess,formation_energy_eV=formation,
                                selected_relaxation='tight-force' if result is item.get('tight_force') else 'standard',
                                final_topology=topology(relaxed,pristine),reference_accuracy_score=None)
                else:item.update(state='not_converged',reference_accuracy_score=None)
                save(folder/'outcome.json',item)
            except Exception as error:item.update(state='failed',error=str(error),traceback=traceback.format_exc())
            report['cases'].append(item);save(output/'summary.json',report)
        ranking={}
        for species,change in [('Si',{'Si':1,'C':0}),('C',{'Si':0,'C':1})]:
            rows=[x for x in report['cases'] if x.get('state')=='completed' and x['delta_atoms']==change]
            rows.sort(key=lambda x:x['energy_excess_eV'])
            ranking[species]=[{'id':x['id'],'relative_to_lowest_eV':x['energy_excess_eV']-rows[0]['energy_excess_eV'],
                              'formation_energy_eV':x.get('formation_energy_eV'),'literature_state':x['literature_state']} for x in rows]
        report['interstitial_ordering']=ranking
        by_id={x['id']:x for x in report['cases']}
        if all(by_id[k].get('state')=='completed' for k in ['Si_i_Si_110','Si_TC']):
            gap=by_id['Si_i_Si_110']['energy_excess_eV']-by_id['Si_TC']['energy_excess_eV']
            report['near_degenerate_Si_interstitial_pair']={'predicted_E_Si_i_Si_110_minus_E_Si_TC_eV':gap,
                'literature_PBE_gap_eV':-0.09,'same_order_as_PBE_literature':bool(gap<0),
                'scope':'Same-composition chemical-potential-independent comparison; PBE literature supplies qualitative context, not a matched PBEsol target. Check final geometries and finite-size/force convergence.'}
        fields=['id','state','energy_excess_eV','formation_energy_eV','literature_formation_energy_eV_PBE','selected_relaxation','tightening_energy_change_eV']
        with (output/'defect-energies.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(report['cases'])
        failures=sum(x['state']!='completed' for x in report['cases'])
        report.update(state='completed' if failures==0 else 'completed_with_failures',failed_or_unconverged_cases=failures,
                      ended_at_utc=datetime.now(timezone.utc).isoformat())
        save(output/'summary.json',report)
        print(json.dumps({'state':report['state'],'output':str(output),'cases':len(report['cases']),'failed_or_unconverged_cases':failures,'lattice_constant_A':a},indent=2),flush=True)
    except BaseException as error:
        report.update(state='failed',error=str(error),traceback=traceback.format_exc());save(output/'summary.json',report);raise

if __name__=='__main__':main()
