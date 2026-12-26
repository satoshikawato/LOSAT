#!/usr/bin/env python3
"""Run in a clean directory with bin/{dev,mix,meter} and work/CASE/."""
from pathlib import Path as P
import argparse,csv,hashlib,json,os,platform,random,re,subprocess,sys,time
sha=lambda b:hashlib.sha256(b).hexdigest()
def variant(task,name):
    # B = stock executable with existing tuning; M = workload-specific selection.
    knobs={}
    if name in ('dev','off'):return knobs
    raw=re.fullmatch(r'([A-Z]+)([0-9]+)?(n?)',name)
    assert raw,name
    kind,size,no=raw.groups()
    if kind=='M':
        kind={'blastp':'LD','blastp-fast':'LF','blastp-short':'L'}[task]
    if kind=='ALL':kind='LFG'
    if 'L' in kind:knobs['K26LOG']='1'
    if 'F' in kind:knobs['CLUT5']='1'
    if 'D' in kind:knobs['DEADLINE']='d'
    if 'G' in kind:knobs['DEADLINE']='ga'
    if size:
        knobs['BPQBLOCK']=str(int(size)*1000)
        knobs['BPLKPAHEAD']='0' if no else '1'
    return {'LOSAT_X_'+k:v for k,v in knobs.items()}
# Block widths are in thousands of residues. Suffix n disables prebuilding.
FAST='dev off L F G M ALL B10n B10 M5 M10n M10 M15 M20 M30 ALL10'
STD='dev off L D G M ALL B10n B10 M10n M10 M20 M30 ALL10'
SHORT='dev off L ALL B10n B10 M10 M5'
def selection(case,task):
    if task=='blastp-short':return SHORT
    if task=='blastp-fast':
        if case.startswith('holdout'):return 'dev M M10 M20 M30 ALL10'
        return FAST
    if case.startswith('holdout'):return 'dev M M10 M20 ALL10'
    if case=='close':return 'dev L M ALL B10 M10 M20 ALL10'
    return STD
def main():
 p=argparse.ArgumentParser()
 p.add_argument('case');p.add_argument('task');p.add_argument('--modes')
 p.add_argument('--label',default='results');p.add_argument('--build',default='release')
 p.add_argument('--rounds',default=3,type=int);p.add_argument('--threads',type=int,default=4)
 p.add_argument('--diagnose',default='');p.add_argument('--suffix',default='')
 a=p.parse_args();case=a.case;t=a.task
 modes=(a.modes or selection(case,t)).split()
 assert modes[0]=='dev' and len(set(modes))==len(modes)
 folder=P('work',case).resolve();out=P(a.label,case+'_'+t+'_'+str(a.threads)+a.suffix).resolve()
 out.mkdir(exist_ok=True,parents=True)
 bins={k:P('bin',k).resolve() for k in ('dev','mix','meter')}
 binsha={k:sha(v.read_bytes()) for k,v in bins.items()}
 meta=json.loads((folder/'input.json').read_text())
 for k in ('q','db'):assert meta[k]['sha256']==sha((folder/(k+'.fa')).read_bytes())
 assert meta['shared_sequences']==0
 nc=json.loads((folder/(t+'.ncbi.json')).read_text())
 oracle=((folder/('out.ncbi.'+t)).read_bytes(),bytes.fromhex(nc['stdout']),bytes.fromhex(nc['stderr']),nc['rc'])
 assert nc['rc']==0 and '2.17.0+' in nc['version'] and sha(oracle[0])==nc['sha'] and oracle[0]
 cmd=['blastp','-task',t,'-query',str(folder/'q.fa'),'-db',str(folder/'db'),'-outfmt','6','-num_threads',str(a.threads),'-out','out.tsv']
 env={k:v for k,v in os.environ.items() if not k.startswith(('LOSAT_','K26_')) and k not in ('BLASTDB','BATCH_SIZE')}
 env.update(LC_ALL='C',NCBI_DONT_USE_NCBIRC='1',NCBI_DONT_USE_LOCAL_CONFIG='1',BLAST_USAGE_REPORT='false',RUST_MIN_STACK='8388608')
 diag=a.diagnose.split()
 settings={k:variant(t,k) for k in dict.fromkeys(modes+diag)}
 run=env.get('GITHUB_RUN_ID','local')
 info=dict(base='a8c5ffa2f1cb6d6e000ba03421069b27dfc579fe',run=run,revision=env.get('GITHUB_SHA',''),build=a.build,
  task=t,threads=a.threads,cpu=re.search('model name.*?: (.*)',P('/proc/cpuinfo').read_text())[1],cpus=sorted(os.sched_getaffinity(0)),host=platform.release(),bins=binsha,cmd=cmd,variants=settings,ncbi=nc,inputs=meta)
 (out/'env.json').write_text(json.dumps(info,indent=2))
 order=modes.copy();rnd=random.Random(62017);rnd.shuffle(order)
 routes=[modes]+[list(reversed(order)) if r%2 else order[(r//2)*(len(order)//2):]+order[:(r//2)*(len(order)//2)] for r in range(a.rounds)]
 invalid=0
 print('BEGIN',case,t,info['cpu'],binsha,flush=True)
 def execute(name,profile=False):
    exe='dev' if name=='dev' or name.startswith('B') else 'mix'
    dest=out/'out.tsv';dest.unlink(missing_ok=True)
    e=env|settings[name]
    if profile:e.update(LOSAT_TIMING='1',LOSAT_X_STATS='1')
    proc=subprocess.run([bins['meter'],bins[exe],*cmd],env=e,cwd=out,capture_output=True)
    data=(dest.read_bytes() if dest.is_file() else b'',proc.stdout,proc.stderr,proc.returncode)
    return exe,data
 with (out/'trials.csv').open('w',newline='') as f:
    writer=None
    for rep,seq in enumerate(routes):
      for j,name in enumerate(seq):
        exe,z=execute(name)
        if rep==j==0:baseline=z
        w,rss,anon,hwm,n,gap,u,s,ib,ob,mn,mj=(out/'meter.txt').read_text().split()
        r=dict(case=case,task=t,threads=a.threads,build=a.build,group=out.name,rep=rep,order=j,mode=name,wall=float(w),cpu=round(float(u)+float(s),6),rss=int(rss),anon=int(anon),maxgap=float(gap),samples=int(n),hwm=int(hwm),user=u,sys=s,inblock=ib,outblock=ob,minflt=mn,majflt=mj,rc=z[3],rows=z[0].count(b'\n'),sha=sha(z[0]),stdout=sha(z[1]),stderr=sha(z[2]),vs_dev=z==baseline,file_dev=z[0]==baseline[0],vs_ncbi=z==oracle,file_ncbi=z[0]==oracle[0],bin=binsha[exe],run=run)
        if writer is None:writer=csv.DictWriter(f,fieldnames=list(r));writer.writeheader()
        writer.writerow(r);f.flush()
        print('MEASURE',rep,name,w,rss,anon,r['rows'],r['vs_dev'],r['vs_ncbi'],flush=True)
        if z!=baseline or z!=oracle or z[3] or not z[0]:
            invalid+=1
            for key,val in zip(['out','stdout','stderr'],z[:3]):(out/(name+'-'+str(rep)+'.'+key)).write_bytes(val)
 for name in diag:
    exe,z=execute(name,True);(out/(name+'.route')).write_bytes(z[2])
    text=z[2].decode(errors='replace')
    if z[0]!=oracle[0] or z[3]:invalid+=1
    print('ROUTE',name,z[0]==oracle[0],text.count('[TABLE]'),text.count('prebuilt=true'),text.count('active=true'),text.count('log=true'),re.findall(r'BPLKPAHEAD blocks=.*',text)[-1:],flush=True)
 (out/'out.tsv').unlink(missing_ok=True)
 if invalid:sys.exit(f'{invalid} output comparisons failed')
if __name__=='__main__':main()
