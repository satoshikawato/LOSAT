#!/usr/bin/env python3
"""Build unmodified full-length test pairs, preserving FASTA bytes and order.
Use proteomes.py from satoshikawato/LOSAT d3f83878f702e9458a0c4f1bb8b44ece69613b72, scripts/r26/datasets.
Example: python3 prepare_inputs.py --fasta path/to/LOSAT/tests/fasta --download --out work
"""
import argparse, os, json, hashlib, shutil, time, subprocess
from pathlib import Path as P
from proteomes import manifest, acquire, read, records, pair, csvout
H=lambda b:hashlib.sha256(b).hexdigest()
expected={
'NZ_CP006932':'1b40c6afa93d0c6dd0e49f58a017432b205b04cc1c8f47706a04f014c0712db2',
'AP027078':'541a29e152ff3b4be406ee71618b6294530a034175d003bf8a0988018152a5b7',
'AP027131':'7389181c47021a82770a2dfd5ec4ec78b8682d00867b196298cba4e2f1864084',
'AP027132':'7947c0c9ab62a004f03000acdab0c6532a74b79ad6638289b944a715e6628a8a',
'AP027133':'758384b6c2c6f6baf2c46133808d54f780136565b5ddac2c61fc5adad9f6b46d'}
ref='a8c5ffa2f1cb6d6e000ba03421069b27dfc579fe'
srcurl='https://raw.githubusercontent.com/satoshikawato/LOSAT/'+ref+'/LOSAT/tests/fasta/'
p=argparse.ArgumentParser()
p.add_argument('--out',type=P,default=P('work'))
p.add_argument('--fasta',type=P,default=P('LOSAT/tests/fasta'))
p.add_argument('--datasets',type=P)
p.add_argument('--download',action='store_true')
p.add_argument('--cases',nargs='+',default=['close','far','AP027078','AP027131','native-short','holdout','holdout-ec'])
p.add_argument('--reuse-oracles',type=P,help='Optional folder with verified outputs and metadata for exact pairs')
p.add_argument('--only-fasta',action='store_true')
a=p.parse_args()
os.environ.update(NCBI_DONT_USE_NCBIRC='1',NCBI_DONT_USE_LOCAL_CONFIG='1',BLAST_USAGE_REPORT='false',LC_ALL='C')
root=a.out.resolve()
src=root/'sources'
src.mkdir(exist_ok=True,parents=True)
if a.datasets:
 for m in manifest:
  d=a.datasets/m['name']
  if d.is_file() and d.resolve()!=(src/m['name']).resolve():shutil.copyfile(d,src/m['name'])
acquire(src,a.download)
raw={m['name'][:-4]:(src/m['name']).read_bytes() for m in manifest}
sources=manifest.copy()
for k,v in expected.items():
 name=k+'.faa'
 d=a.fasta/name
 if d.exists():b=d.read_bytes()
 elif (src/name).exists():b=(src/name).read_bytes()
 elif a.download:
  import urllib.request
  with urllib.request.urlopen(srcurl+name,timeout=120) as r:b=r.read()
 else: raise FileNotFoundError(d)
 if H(b)!=v:raise ValueError('Changed fixture '+name)
 raw[k]=b
 (src/name).write_bytes(b)
 sources.append(dict(name=name,sha256=v,url=srcurl+name,commit=ref))
(root/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
def pick(k,start):return b''.join(x[2] for x in list(records(raw[k]))[start::2])
pairs={'close':('kl','sc',0),'far':('ec','yl',0),'holdout':('kl','yl',1),'holdout-ec':('ec','sc',1)}
stats=[];matches=[]
for case in a.cases:
 out=root/case
 out.mkdir(exist_ok=True)
 if case in pairs:
  qn,dn,i=pairs[case]
  q=pick(qn,i);db=raw[dn]
  rule=qn+'['+str(i)+'::2] vs '+dn
  keys=[qn,dn]
 elif case in expected:
  q=raw[case].rstrip()+b'\n'
  db=b''.join(raw[k].rstrip()+b'\n' for k in expected if k!=case)
  rule=case+' vs '+' + '.join(k for k in expected if k!=case)
  keys=list(expected)
 elif case=='native-short':
  q=b''.join(x[2] for k in ['kl','sc','yl','ec'] for x in records(raw[k]) if len(x[1])<=50)
  db=raw['NZ_CP006932']
  rule='all kl,sc,yl,ec <= 50 aa vs NZ_CP006932'
  keys=['kl','sc','yl','ec','NZ_CP006932']
 else:raise ValueError(case)
 (out/'q.fa').write_bytes(q);(out/'db.fa').write_bytes(db)
 qr=read(out/'q.fa');dr=read(out/'db.fa')
 match=pair(case,qr,dr)
 matches.append(match)
 for z in (qr,dr):stats.append(dict(case=case,selection=rule,**z[3]))
 row=dict(name=case,selection=rule,q=qr[3],db=dr[3],shared_sequences=match['distinct_exact_sequences'],identical_ids=match['unique_id_overlap'],source_sha256={k:H(raw[k]) for k in keys})
 if not a.only_fasta:
  cmd=['makeblastdb','-dbtype','prot','-in','db.fa','-blastdb_version','4','-out','db']
  start=time.monotonic()
  with (out/'make.log').open('wb') as f:subprocess.run(cmd,cwd=out,stdout=f,stderr=f,check=True)
  row.update(cmd=cmd,sec=time.monotonic()-start,version=subprocess.check_output(['makeblastdb','-version']).decode())
 if a.reuse_oracles and (a.reuse_oracles/case).exists():
  old=a.reuse_oracles/case
  for fn in ['q.fa','db.fa']+([] if a.only_fasta else ['db.psq','db.phr']):
   if (out/fn).read_bytes()!=(old/fn).read_bytes():raise ValueError('Input mismatch '+case+' '+fn)
  for meta in old.glob('*.ncbi.json'):
   r=json.loads(meta.read_text())
   o=old/r['cmd'][-1]
   if H(o.read_bytes())!=r['sha'] or r['rc']!=0 or '2.17.0+' not in r['version']:raise ValueError('Reference mismatch')
   shutil.copyfile(o,out/o.name);shutil.copyfile(meta,out/meta.name)
  row['oracles']='Copied prior NCBI BLAST+ 2.17.0+ after byte comparison of inputs and verification of output digests'
 (out/'input.json').write_text(json.dumps(row,indent=2)+'\n')
 print(case,rule,qr[3]['n'],qr[3]['aa'],dr[3]['n'],dr[3]['aa'],row['shared_sequences'],flush=True)
csvout(root/'pairs.csv',matches)
csvout(root/'stats.csv',stats)
