#!/usr/bin/env python3
import os,csv,sys,time,subprocess as sp,itertools,random,hashlib,json,platform,re,shutil
from pathlib import Path as P
import argparse
a=argparse.ArgumentParser()
a.add_argument('case');a.add_argument('task');a.add_argument('n',type=int);a.add_argument('variants')
a.add_argument('--trial',default='bin/v3');a.add_argument('--base',default='bin/dev');a.add_argument('--v1',default='bin/v1');a.add_argument('--threads',type=int,default=4);a.add_argument('--label',default='results');a.add_argument('--profile',action='store_true');a.add_argument('--seed',type=int,default=12647)
a.add_argument('--suffix',default='');a.add_argument('--opt',default='local')
arg=a.parse_args()
def flags(**kw):return {'LOSAT_X_'+k:str(v) for k,v in kw.items()}
A=flags(K26LOG=1);B=flags(K26PARK=1);AB=A|B
D=flags(DEADLINE='d');G=flags(DEADLINE='ga')
P0=flags(BPQBLOCK=10000,BPLK16=1,BPLKPAHEAD=0);PA=P0|flags(BPLKPAHEAD=1)
F=flags(CLUT5=1)
modes=dict(dev={},off={},A=A,B=B,AB=AB,G=G,D=D,P=P0,PA=PA,DPA=D|PA,GPA=G|PA,GA=G|A,GAB=G|AB,APA=A|PA,ABPA=AB|PA,DPAA=D|PA|A,DPAAB=D|PA|AB,F=F,L=flags(CLUT5='loop'),FA=F|A,FAB=F|AB,GF=G|F,GFA=G|F|A,FPA=F|PA,FAPA=F|A|PA,GAPA=G|A|PA,v1=A,v1AB=AB)
modes.update({'BPA':B|PA,'DPAB':D|PA|B,'GB':G|B,'GFAB':G|F|AB,'FP':F|P0,'FPAB':F|PA|AB})
env={k:v for k,v in os.environ.items() if not k.startswith(('K26_','LOSAT_')) and k not in ['BATCH_SIZE','BLASTDB']}
env.update(LC_ALL="C",BLAST_USAGE_REPORT="false",NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1",RUST_MIN_STACK='8388608')
task=arg.task
variants=arg.variants.split(',')
def ex(v):return P(arg.base if v=='dev' else arg.v1 if v.startswith('v1') else arg.trial).resolve()
def digest(z):return hashlib.sha256(z).hexdigest()
d=P('work',arg.case).resolve()
dest=P(arg.label,f'{arg.case}_{task}_{arg.threads}{arg.suffix}').resolve()
dest.mkdir(parents=True,exist_ok=True)
meter=str(P('bin/meter').resolve())
assert sp.run([str(ex('dev')),'blastp','-version'],capture_output=True).returncode==0
nc=json.loads((d/(task+'.ncbi.json')).read_text())
oracle=((d/('out.ncbi.'+task)).read_bytes(),bytes.fromhex(nc['stdout']),bytes.fromhex(nc['stderr']),nc['rc'])
assert digest(oracle[0])==nc['sha']
cmd=['blastp','-task',task,'-query',str(d/'q.fa'),'-db',str(d/'db'),'-outfmt','6','-num_threads',str(arg.threads),'-out','out.tsv']
sha={str(path):digest(path.read_bytes()) for path in set(map(ex,variants+['dev']))}
row=dict(arg=vars(arg),modes={v:modes[v] for v in variants},cmd=cmd,cpu=re.search('model name.*?: (.*)',P('/proc/cpuinfo').read_text())[1],cpus=sorted(os.sched_getaffinity(0)),platform=platform.platform(),bins=sha,revision=os.environ.get('GITHUB_SHA',''),run=os.environ.get('GITHUB_RUN_ID',''),base='bc779711c311b1d1b5e439bf2683e20cf88654fe',ncbi=nc,inputs=json.loads((d/'input.json').read_text()))
(dest/'env.json').write_text(json.dumps(row,indent=2))
gen=random.Random(arg.seed)
order=variants.copy();gen.shuffle(order)
if len(order)==3 and arg.n==6:
 rounds=list(itertools.permutations(order));gen.shuffle(rounds)
else:
 rounds=[]
 for i in range(arg.n):
  j=i//2%len(order)
  seq=order[j:]+order[:j]
  rounds.append(seq[::-1] if i%2 else seq)
if not arg.profile:assert variants[0]=='dev'
out=dest/'out.tsv'
def save(v,raw):
 for key,z in zip(['tsv','stdout','stderr'],raw):
  if z is not None:(dest/(v+'.'+key)).write_bytes(z)
with (dest/('profiles.csv' if arg.profile else 'trials.csv')).open('w',newline='') as f:
 writer=None
 for rep,ordr in enumerate(([variants] if arg.profile else [variants]+rounds)):
  for j,v in enumerate(ordr):
   opt=modes[v].copy()
   if arg.profile:opt.update(LOSAT_TIMING='1',LOSAT_X_STATS='1')
   out.unlink(missing_ok=True)
   raw=sp.run([meter,str(ex(v)),*cmd],env=env|opt,cwd=dest,capture_output=True)
   file=out.read_bytes() if out.is_file() else None
   z=(file,raw.stdout,raw.stderr,raw.returncode)
   if rep==0 and j==0:dev=z;save('dev',dev)
   if arg.profile:(dest/(v+'.route')).write_bytes(raw.stderr)
   if not arg.profile and z!=dev:save(v+str(rep),z)
   w,rss,anon,hwm,n,gap,u,s,ib,ob,mn,mj=(dest/'meter.txt').read_text().split()
   r=dict(case=arg.case,task=task,threads=arg.threads,build=arg.opt,group=dest.name,rep=rep,order=j,mode=v,wall=float(w),cpu=round(float(u)+float(s),6),rss=int(rss),anon=int(anon),maxgap=float(gap),samples=int(n),hwm=int(hwm),user=u,sys=s,inblock=ib,outblock=ob,minflt=mn,majflt=mj,rc=raw.returncode,rows=len((file or b'').splitlines()),sha=digest(file or b''),stdout=digest(raw.stdout),stderr=digest(raw.stderr),vs_dev=z==dev,file_dev=file==dev[0],vs_ncbi=z==oracle,file_ncbi=file==oracle[0],bin=sha[str(ex(v))],run=row['run'])
   if writer is None:writer=csv.DictWriter(f,fieldnames=list(r));writer.writeheader()
   writer.writerow(r);f.flush()
   print(dest.name,rep,v,w,rss,anon,r['rows'],r['file_dev'],r['file_ncbi'],flush=True)
   if not arg.profile and (raw.returncode!=0 or file is None or z!=dev):print('DIVERGENCE',raw.stderr[:250],flush=True)
out.unlink(missing_ok=True)
