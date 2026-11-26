#!/usr/bin/env python3
"""Check identities and independently reconstruct baseline RMSEs from per-frame CSVs."""
import argparse, csv, hashlib, json, math, re
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
    with p.open() as f:return list(csv.DictReader(f))
def check_close(a,b):
    if not math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-10):raise AssertionError((a,b))
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--with-data',action='store_true');a=p.parse_args()
    models=json.loads((ROOT/'models/manifest.json').read_text())['models']
    for info in models.values():assert sha(ROOT/info['path'])==info['sha256']
    manifest=json.loads((ROOT/'data/partitions/sic-stratified-v1/manifest.json').read_text());sets={}
    for part,info in manifest['membership'].items():
        path=ROOT/info['path'];assert sha(path)==info['sha256'];items=json.loads(path.read_text());assert len(items)==manifest['partitions'][part]['configurations'];sets[part]={x['geometry_sha256'] for x in items};assert len(sets[part])==len(items)
        if a.with_data:assert sha(ROOT/manifest['partitions'][part]['path'])==manifest['partitions'][part]['sha256']
    assert not (sets['train']&sets['test'] or sets['validation']&sets['test'] or sets['train']&sets['validation'])
    summary={x['route']:x for x in rows(ROOT/'results/prediction-summary.csv')};groups={(x['route'],x['configuration_group']):x for x in rows(ROOT/'results/prediction-by-group.csv')}
    checks=0
    for route in models:
        data=rows(ROOT/f'results/{route}-per-configuration.csv');assert len(data)==2557
        for group in ['all',*sorted({x['group'] for x in data})]:
            selected=data if group=='all' else [x for x in data if x['group']==group]
            expected=summary[route] if group=='all' else groups[route,group]
            check_close(len(selected),expected['configurations'])
            e=math.sqrt(math.fsum(float(x['energy_error_meV_atom'])**2 for x in selected)/len(selected))
            # Each per-configuration force RMSE contains 3*N equally weighted components.
            f=math.sqrt(math.fsum(float(x['force_RMSE_eV_A'])**2*int(x['atoms']) for x in selected)/sum(int(x['atoms']) for x in selected))
            s=math.sqrt(math.fsum(float(x['stress_RMSE_meV_A3'])**2 for x in selected)/len(selected))
            for actual,key in [(e,'energy_RMSE_meV_atom'),(f,'force_RMSE_eV_A'),(s,'stress_RMSE_meV_A3')]:check_close(actual,expected[key]);checks+=1
    for protocol in (ROOT/'protocols').rglob('*.json'):
        d=json.loads(protocol.read_text())
        for rel,h in d['implementation_sha256'].items():assert sha(ROOT/rel)==h
        for key in ['structure','unit_cell']:
            if key in d:assert sha(ROOT/d[key]['path'])==d[key]['sha256']
    template=json.loads((ROOT/'simulations/sic-defects-v2/templates/manifest.json').read_text());assert len(template['templates'])==23
    for x in template['templates']:assert sha(ROOT/x['path'])==x['sha256']
    for doc in [ROOT.parent/'README.md',*ROOT.rglob('*.md')]:
        if not doc.is_file() or 'outputs' in doc.parts:continue
        for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',doc.read_text()):
            if target.startswith(('https://','http://','#','mailto:')):continue
            target=target.split('#')[0]
            if target:assert (doc.parent/target).exists(),(doc,target)
    print(json.dumps({'state':'passed','model_hashes_verified':len(models),'independent_RMSE_comparisons':checks,'templates_verified':23,'prepared_data_hashes_checked':a.with_data}))
if __name__=='__main__':main()
