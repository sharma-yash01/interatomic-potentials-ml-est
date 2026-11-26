#!/usr/bin/env python3
"""Report reservoir-independent combinations without fitting away MLIP error."""
import argparse,json
from pathlib import Path
from sic_physical_common import ROOT
from run_sic_lammps import save
REACTIONS={
 'Si_interstitial_gap':({'Si_i_Si_110':1,'Si_TC':-1},-.09),
 'C_dumbbell_gap':({'C_i_C_110':1,'C_i_C_100':-1},.35),
 'separated_antisite_formation_sum':({'Si_C':1,'C_Si':1},7.27),
 'separated_C_Frenkel_formation_sum':({'V_C':1,'C_i_C_100':1},10.99),
 'separated_Si_Frenkel_formation_sum':({'V_Si':1,'Si_i_Si_110':1},16.09),
 'divacancy_binding':({'V_Si':1,'V_C':1,'D_vac':-1},4.59)}

def main():
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',type=Path,required=True);args=parser.parse_args()
 p=json.loads((ROOT/args.protocol).read_text());suite=ROOT/p['run_directory'];suite.mkdir(parents=True,exist_ok=True)
 manifest=json.loads((ROOT/p['templates']['manifest']).read_text());templates={x['id']:x for x in manifest['templates']}
 for name,(terms,reference) in REACTIONS.items():
  for species in ['Si','C']:
   if sum(coeff*templates[key]['delta_atoms'][species] for key,coeff in terms.items())!=0:raise ValueError('Unbalanced reaction '+name)
 results=[];missing=[]
 for n in p['pristine_sizes']:
  path=suite/f'n{n}/summary.json'
  if not path.exists():missing.append(n);continue
  summary=json.loads(path.read_text());cases={x['id']:x for x in summary.get('cases',[])}
  rows=[]
  for name,(terms,reference) in REACTIONS.items():
   available=all(key in cases and cases[key].get('state')=='completed' for key in terms)
   value=sum(cases[key]['energy_excess_eV']*coeff for key,coeff in terms.items()) if available else None
   rows.append({'name':name,'coefficients':terms,'prediction_eV':value,'PBE_literature_eV':reference,
                'prediction_minus_PBE_eV':value-reference if value is not None else None,
                'status':'available' if available else 'missing_or_unconverged',
                'reference_accuracy_score':None})
  results.append({'pristine_atoms':n,'source_state':summary['state'],'reactions':rows})
 save(suite/'balanced-reactions.json',{'state':'completed' if not missing and all(x['source_state'] in ['completed','completed_with_failures'] for x in results) else 'incomplete',
   'results':results,'missing_sizes':missing,'scope':'Chemical-potential-independent differences; PBE references remain labeled comparisons, not calibrated PBEsol truth. No universal functional correction applied. Inspect final geometries for transformations and size/force sensitivity. Separated-defect sums are not adjacent-pair energies.',
   'final_prediction_test_evaluated':False})
 print('Saved',suite/'balanced-reactions.json')
if __name__=='__main__':main()
