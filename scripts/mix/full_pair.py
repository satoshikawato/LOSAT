"""Additional complete E. coli query vs 3 complete yeast proteomes. Run after prepare_inputs."""
import os,sys,time,json,hashlib,subprocess,csv
from pathlib import Path as P
from proteomes import read,manifest,pair,csvout
root=P('work')
src=root/'sources'
out=root/'whole'
out.mkdir(exist_ok=True)
a={i['name'][:-4]:(src/i['name']).read_bytes() for i in manifest}
H=lambda b:hashlib.sha256(b).hexdigest()
for i in manifest:assert H(a[i['name'][:-4]])==i['sha256']
(out/'q.fa').write_bytes(a['ec'])
(out/'db.fa').write_bytes(b''.join(a[k].rstrip()+b'\n' for k in ('kl','sc','yl')))
q=read(out/'q.fa');db=read(out/'db.fa')
info=pair('whole',q,db)
print(info)
cmd=['makeblastdb','-dbtype','prot','-in','db.fa','-blastdb_version','4','-out','db']
start=time.monotonic()
with (out/'make.log').open('wb') as f:subprocess.run(cmd,cwd=out,stdout=f,stderr=f,check=True)
row=dict(name='whole',selection='all ec vs all kl,sc,yl',q=q[3],db=db[3],shared_sequences=info['distinct_exact_sequences'],identical_ids=info['unique_id_overlap'],source_sha256={k:H(v) for k,v in a.items()},cmd=cmd,sec=time.monotonic()-start,version=subprocess.check_output(['makeblastdb','-version']).decode())
print(row['q']['n'],row['q']['aa'],row['db']['n'],row['db']['aa'])
(out/'input.json').write_text(json.dumps(row,indent=2)+'\n')
