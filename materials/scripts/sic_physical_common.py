"""Resolve and freeze an explicitly selected completed MACE baseline."""
from pathlib import Path
import hashlib,json,re
ROOT=Path(__file__).resolve().parents[1]

def digest(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def resolve_model(selector):
    path=ROOT/selector['path']
    if selector.get('completed_run'):
        parent=ROOT/selector['completed_run']
        status=json.loads((parent/'status.json').read_text())
        if status.get('state')!='completed' or status.get('return_code')!=0:
            raise RuntimeError('Selected training run has not completed successfully')
        if str(path.relative_to(ROOT)) not in status.get('model_files',[]):
            raise RuntimeError('Selected standard model was not exported by the completed run')
        checkpoints=list((parent/'checkpoints').glob('*.pt'))
        if len(checkpoints)!=1:raise RuntimeError('Expected exactly one saved best checkpoint')
        match=re.search(r'epoch-(\d+)\.pt$',checkpoints[0].name)
        epoch=int(match[1])
        training_job=status.get('slurm_job_id')
    else:
        epoch=selector['selected_epoch_index'];training_job=selector.get('training_job_id')
    actual=digest(path)
    if selector.get('sha256') and actual!=selector['sha256']:raise RuntimeError('Selected model identity changed')
    return {'path':str(path.relative_to(ROOT)),'sha256':actual,'training_route':selector['training_route'],
            'selected_epoch_index':epoch,'training_job_id':training_job,'completed_run':selector.get('completed_run'),
            'selection':'Saved best validation-loss checkpoint; model identity frozen before physical evaluation.'}
