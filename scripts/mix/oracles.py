from pathlib import Path as P
import subprocess as sp,os,hashlib,time,sys,json
def sha(b):return hashlib.sha256(b).hexdigest()
for case in sys.argv[1:]:
 d=P('work',case)
 tasks=['blastp-short'] if 'short' in case else ['blastp-fast','blastp']
 for task in tasks:
  if os.environ.get('TASK',task)!=task:continue
  cmd=['blastp','-task',task,'-query','q.fa','-db','db','-outfmt','6','-num_threads','4','-out','out.ncbi.'+task]
  start=time.monotonic()
  proc=sp.run(cmd,cwd=d,capture_output=True)
  path=d/cmd[-1]
  row=dict(cmd=cmd,rc=proc.returncode,s=time.monotonic()-start,stdout=proc.stdout.hex(),stderr=proc.stderr.hex(),lines=len(path.read_bytes().splitlines()) if path.exists() else 0,sha=sha(path.read_bytes()) if path.exists() else None,version=sp.check_output(['blastp','-version']).decode())
  (d/(task+'.ncbi.json')).write_text(json.dumps(row,indent=2))
  print(case,task,row,flush=True)
  assert proc.returncode==0 and '2.17.0+' in row['version'] and row['lines']>0
