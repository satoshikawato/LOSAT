"""Additional check: retain per-OID order even across successive query blocks."""
import gzip,hashlib,json,sys
from pathlib import Path
from collections import defaultdict
def read(path):
    records=defaultdict(list)
    with gzip.open(path,'rb') as f:
        for row in f:
            if not row.startswith(b'PAIR_TRACE '):continue
            fields=dict(t.split(b'=',1) for t in row.split()[1:])
            records[int(fields.pop(b'oid'))].append(fields)
    assert len(records)==142894 and all(len(v)==2 for v in records.values())
    return records
def digest(s,k):
    h=hashlib.sha256()
    for oid,group in sorted(s.items()):
        for block,values in enumerate(group):
            h.update(str(oid).encode()+b' '+str(block).encode()+b' '+values[k]+b'\n')
    return h.hexdigest()
d=Path(sys.argv[1])
for f in sorted(d.rglob('*-audit-0-off.stderr.gz')):
    prefix=f.name.removesuffix('off.stderr.gz')
    source=read(f)
    for target in sorted(f.parent.glob(prefix+'*.stderr.gz')):
        arm=target.name[len(prefix):].removesuffix('.stderr.gz')
        if arm=='dev':continue
        trial=read(target) if arm!='off' else source
        keys=list(next(iter(trial.values()))[0])
        assert {b'ext',b'init',b'late'} <= set(keys)
        diffs=0
        for oid,values in trial.items():
            for i,v in enumerate(values):
                if not all(source[oid][i][k]==v[k] for k in keys):diffs+=1
        row=dict(kind='ordered',case='main',index=int(prefix.split('-')[2]),mode=arm,units=2*len(trial),changed=diffs,hashes={k.decode():digest(trial,k) for k in keys})
        print('PAIRJSON',json.dumps(row,separators=(',',':')),flush=True)
        assert not diffs
assert list(d.rglob('*-audit-0-off.stderr.gz'))
