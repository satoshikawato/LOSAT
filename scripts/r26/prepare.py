from pathlib import Path as P
import subprocess as sp,os,hashlib,time,sys,json,re,shutil
from datasets.proteomes import acquire,read,records
os.environ.update(NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1",BLAST_USAGE_REPORT="false",LC_ALL="C")
root=P(os.environ.get('REPO','base'))/'LOSAT/tests/fasta'
def sha(b):return hashlib.sha256(b).hexdigest()
def prepare(case):
 d=P('work')/case;d.mkdir(parents=True,exist_ok=True)
 sources={}
 if case.startswith('AP') or case=='pilot':
  names=['NZ_CP006932','AP027078','AP027131','AP027132','AP027133']
  sources={n:(root/(n+'.faa')).read_bytes() for n in names}
  q0='AP027078' if case=='pilot' else case
  q=sources[q0].rstrip()+b'\n'
  db=b''.join(sources[n].rstrip()+b'\n' for n in names if n!=q0)
  if case=='pilot':q=b''.join(x[-1] for x in list(records(q))[:120])
 elif case in ['real','short','main']:
  for f in ['q.fa','db.fa','control.json']:shutil.copyfile(P('ga/controls',case,f),d/f)
  q=(d/'q.fa').read_bytes();db=(d/'db.fa').read_bytes()
 elif case=='native-short':
  q=P('datasets/short.faa').read_bytes();db=(root/'NZ_CP006932.faa').read_bytes()
 else:
  a,b=('kl','sc') if case.startswith('close') else ('ec','yl')
  q=b''.join(x[-1] for x in list(records(P('datasets',a+'.faa').read_bytes()))[::9 if case.endswith('9') else 2])
  db=P('datasets',b+'.faa').read_bytes()
 (d/'q.fa').write_bytes(q);(d/'db.fa').write_bytes(db)
 start=time.monotonic()
 cmd=['makeblastdb','-dbtype','prot','-in','db.fa','-blastdb_version','4','-out','db']
 if case in ('real','short','main'):cmd+=['-title','general']
 with open(d/'make.log','wb') as fo:sp.run(cmd,check=True,cwd=d,stdout=fo,stderr=fo)
 row={'cmd':cmd,'sec':time.monotonic()-start,'source_sha256':{k:sha(v) for k,v in sources.items()},'version':sp.check_output(['makeblastdb','-version']).decode()}
 qi,qs,_,row['q']=read(d/'q.fa');di,ds,_,row['db']=read(d/'db.fa')
 row['identical_ids']=len(set(qi)&set(di));row['shared_sequences']=len(set(qs)&set(ds))
 (d/'input.json').write_text(json.dumps(row,indent=2))
 print(case,row['q']['n'],row['db']['aa'],row['shared_sequences'],flush=True)
if __name__=='__main__':
 if any(x.startswith(('close','far')) for x in sys.argv[1:]):acquire(P('datasets'),True)
 for case in sys.argv[1:]:prepare(case)
