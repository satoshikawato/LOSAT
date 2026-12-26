"""Validate logged event order and tabular results; list first differing event."""
import sys, pathlib, gzip, json, hashlib, csv, collections
root=pathlib.Path(sys.argv[1])
rows=[]
for ref in sorted(root.glob('*_off.json')):
    obj=json.loads(ref.read_text()); name=obj['name']
    data=gzip.decompress((root/(name+'_off.txt.gz')).read_bytes())
    assert hashlib.sha256(data).hexdigest()==obj['sha']
    lines=data.decode().splitlines()
    pairs=collections.Counter();right=0; repeats=0; multi=0; last=None; crossing=0
    length=int(name.split('_')[-1])
    recent=set()
    for i,line in enumerate(lines):
        if line.startswith('THC '):
            sid,s,q,prev,diff,raw=map(int,line.split()[1:])
            assert s-prev==diff and 3<=diff<40
            pairs[diff]+=1
            if last and sid==last[0]:assert s>=last[1]
            if q%(length+1)<diff: crossing+=1
            last=sid,s
            diag=(sid,q-s)
            if diag in recent:repeats+=1
            recent.add(diag)
        elif line.startswith('THE '):
            a=line.split()
            if a[-2]=='true':right+=1
            assert lines[i+1].startswith('THD ')
            assert (int(lines[i+1].split()[1])>>31)==(a[-2]=='true')
    for mode in ['off','force','auto']:
        item=json.loads((root/(name+'_'+mode+'.json')).read_text())
        rows.append(dict(name=name,mode=mode,route='|'.join(item['th']),callbacks=item['THC'],extension=item['THE'],flagged=right,crosses=crossing,repeated_diag=repeats,d3=pairs[3],d39=pairs[39],first=item['first'],match_trace=item['sha']==obj['sha'],match_output=item['result']==obj['result'],trace_sha=item['sha'],output_sha=item['result']))
if not rows: raise ValueError("no event logs")
with (root/'audit.csv').open("w") as f:
    w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
print(len(rows),sum(r['callbacks'] for r in rows if r['mode']=='off'),sum(not r['match_trace'] for r in rows))
