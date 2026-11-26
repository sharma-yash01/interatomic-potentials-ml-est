#!/usr/bin/env python3
"""Restore the exact committed SiC split from the checksum-pinned source archive."""
import argparse, hashlib, io, json, shutil, tarfile, tempfile, urllib.request
from contextlib import ExitStack
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fetch(url,expected,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    if dest.exists():
        if sha(dest)!=expected:raise RuntimeError('Existing file has a different checksum: '+str(dest))
        return dest
    temp=dest.with_suffix(dest.suffix+'.part')
    if temp.exists():raise FileExistsError('Review the incomplete download first: '+str(temp))
    request=urllib.request.Request(url,headers={'User-Agent':'SiC-materials-reproduction/1.0'})
    with urllib.request.urlopen(request,timeout=120) as response,temp.open('xb') as out:shutil.copyfileobj(response,out)
    if sha(temp)!=expected:raise RuntimeError('Download checksum mismatch; retained '+str(temp))
    temp.replace(dest);return dest
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,help='Existing original tar.gz, read without changing it')
    p.add_argument('--download',action='store_true',help='Download the original dataset archive')
    p.add_argument('--foundation-only',action='store_true',help='Fetch only the optional original FT checkpoint')
    args=p.parse_args()
    if args.foundation_only:
        info=json.loads((ROOT/'models/manifest.json').read_text())['foundation']
        dest=fetch(info['url'],info['sha256'],ROOT/info['path'])
        print(json.dumps({'state':'verified','foundation':str(dest),'sha256':info['sha256']}));return
    source=json.loads((ROOT/'data/source.json').read_text())
    manifest=json.loads((ROOT/'data/partitions/sic-stratified-v1/manifest.json').read_text())
    files=manifest['partitions']
    if all((ROOT/v['path']).exists() and sha(ROOT/v['path'])==v['sha256'] for v in files.values()):
        print(json.dumps({'state':'verified','partitions':files}));return
    if args.archive is None and not args.download:p.error('Supply --archive PATH or --download')
    archive=args.archive.resolve() if args.archive else fetch(source['archive_url'],source['archive_sha256'],ROOT/'data/downloads/SiC_polytype_melting_MACE_data.tar.gz')
    if sha(archive)!=source['archive_sha256']:raise RuntimeError('Source archive checksum differs')
    targets={};membership={}
    for part,v in files.items():
        dest=ROOT/v['path']
        if dest.exists() and sha(dest)!=v['sha256']:raise RuntimeError('Refusing to overwrite existing different data: '+str(dest))
        entry=manifest['membership'][part];path=ROOT/entry['path']
        if sha(path)!=entry['sha256']:raise RuntimeError('Membership file changed: '+part)
        membership[part]=json.loads(path.read_text())
        for row in membership[part]:
            key=row['source_id']
            if key in targets:raise RuntimeError('Source frame belongs to multiple partitions')
            targets[key]=part
    counts={k:0 for k in files};seen={k:[] for k in files}
    with tempfile.TemporaryDirectory(prefix='.prepare-',dir=ROOT/'data') as td:
        temp=Path(td)
        with ExitStack() as stack,tarfile.open(archive,'r:gz') as tar:
            outputs={part:stack.enter_context((temp/(part+'.xyz')).open('w',encoding='utf8',newline='\n')) for part in files}
            for original,member in source['source_members'].items():
                raw=tar.extractfile(tar.getmember(member))
                if raw is None:raise RuntimeError('Missing archive member: '+member)
                with io.TextIOWrapper(raw,encoding='utf8',newline=None) as stream:
                    index=0
                    while line:=stream.readline():
                        if not line.strip():continue
                        n=int(line)
                        if not 1<=n<=1000000:raise ValueError('Invalid atom count')
                        header=stream.readline();rows=[stream.readline() for _ in range(n)]
                        if not header or not all(rows):raise ValueError('Truncated XYZ frame')
                        identity=f'{original}:{index:05d}';index+=1
                        if identity in targets:
                            part=targets[identity];outputs[part].write(line+header+''.join(rows));counts[part]+=1;seen[part].append(identity)
        for part,v in files.items():
            if counts[part]!=v['configurations'] or seen[part]!=[x['source_id'] for x in membership[part]]:raise RuntimeError('Membership/order mismatch: '+part)
            if sha(temp/(part+'.xyz'))!=v['sha256']:raise RuntimeError('Prepared data checksum mismatch: '+part)
        for part,v in files.items():
            dest=ROOT/v['path'];dest.parent.mkdir(parents=True,exist_ok=True)
            if not dest.exists():(temp/(part+'.xyz')).replace(dest)
    print(json.dumps({'state':'verified','source_archive_sha256':source['archive_sha256'],'configurations':counts,'all_output_hashes_match':True},indent=2))
if __name__=='__main__':main()
