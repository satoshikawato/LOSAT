"""Prebuilt -db, identical arguments, serial BLAST oracle, counterbalanced measurements."""
import sys
import hashlib
import json
import os
import platform
import shutil
import statistics
import subprocess
import threading
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "joined_scans_20261212"))
from inputs import checksum, make

# The same profile input directory is reused by the profile jobs.
OPTIONS = {
    'mega': 'blastn -task megablast -db nt -query nq.fa',
    'dc': 'blastn -task dc-megablast -db nt -query nq.fa',
    'nucl': 'blastn -task blastn -db nt -query nq.fa',
    'short': 'blastn -task blastn-short -db nt -query nq.fa',
    'rm': 'blastn -task rmblastn -db nt -query nq.fa',
    'p': 'blastp -task blastp -db prot -query pq.fa',
    'pf': 'blastp -task blastp-fast -db prot -query pq.fa',
    'ps': 'blastp -task blastp-short -db prot -query pq.fa',
    'x': 'blastx -task blastx -db prot -query xq.fa',
    'xf': 'blastx -task blastx-fast -db prot -query xq.fa',
    'tn': 'tblastn -task tblastn -db tnt -query pq.fa',
    'tf': 'tblastn -task tblastn-fast -db tnt -query pq.fa',
    'tx': 'tblastx -db tnt -query xq.fa',
    'psi': 'psiblast -db prot -query pq.fa -num_iterations 3',
    'rps': 'rpsblast -db profiledb -query rpsq.fa',
    'rpst': 'rpstblastn -db profiledb -query rpstq.fa',
    'delta': 'deltablast -db prot -rpsdb profiledb -query deltaq.fa -num_iterations 3',
    'phi': 'psiblast -db prot -query phi.fa -phi_pattern phi.pat',
    'pssm': 'psiblast -db prot -in_pssm seed.pssm',
    'msa': 'psiblast -db prot -in_msa msa.fa',
    'tpssm': 'tblastn -db tnt -in_pssm seed.pssm',
}

def monitor(p, stop, peaks):
    f = Path(f'/proc/{p.pid}/status')
    while not stop.is_set():
        try:
            lines=f.read_text().splitlines()
        except OSError:
            break
        for line in lines:
            k, _, v = line.partition(':')
            if k in ('RssAnon','RssFile'):
                peaks[k]=max(peaks.get(k,0),int(v.split()[0]))
        stop.wait(.002)

def execute(cmd,label,folder,td):
    out=td/(label+'.tsv')
    err=folder/(label+'.err')
    print('BEGIN',label,' '.join(cmd),flush=True)
    stop=threading.Event()
    peaks={}
    with out.open('xb') as stdout, err.open('xb') as stderr:
        start=time.perf_counter()
        p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,stdin=subprocess.DEVNULL,cwd=td)
        th=threading.Thread(target=monitor,args=(p,stop,peaks),daemon=True)
        th.start()
        try:
            _, status, ru=os.wait4(p.pid,0)
            elapsed=time.perf_counter()-start
            p.returncode=os.waitstatus_to_exitcode(status)
        finally:
            stop.set()
            th.join()
    rec=dict(label=label,argv=cmd,wall=elapsed,cpu=ru.ru_utime+ru.ru_stime,rss=ru.ru_maxrss,
             anon=peaks.get('RssAnon'),file=peaks.get('RssFile'),exit=p.returncode,
             sha=checksum(out),err_sha=checksum(err),length=out.stat().st_size,
             rows=sum(1 for _ in out.open('rb')))
    print('RAW',json.dumps(rec),flush=True)
    with (folder/'runs.jsonl').open('a') as f:
        print(json.dumps(rec),file=f)
    if p.returncode:
        raise RuntimeError(label+' failed: '+err.read_text(errors='replace')[:1500])
    return rec

def first_difference(reference,actual,dest):
    from itertools import zip_longest
    fields='qid sid pident length mismatch gapopen qstart qend sstart send evalue bitscore'.split()
    with reference.open('rb') as x, actual.open('rb') as y:
        for i,(a,b) in enumerate(zip_longest(x,y,fillvalue=b''),1):
            if a!=b:
                left=a.decode(errors='replace').split('\t')
                right=b.decode(errors='replace').split('\t')
                diff={'first_row':i,'oracle':left,'found':right,'changed':
                    [f for f,u,v in zip_longest(fields,left,right) if u!=v]}
                print('DIFF',dest,json.dumps(diff),flush=True)
                dest.write_text(json.dumps(diff,indent=2))
                return

def measure(code,td,bins,result_dir):
    prog,*flags=OPTIONS[code].split()
    flags+=['-evalue','0.001','-outfmt','6']
    path=shutil.which(prog)
    arms={'N':[path],'D':[str(bins/'dev-losat'),prog],'P':[str(bins/'previous'),prog],'L':[str(bins/'losat'),prog]}
    threads=4
    folder=result_dir/code
    folder.mkdir()
    version=subprocess.check_output([path,'-version'],text=True).strip()
    assert '2.17.0' in version
    metadata=dict(code=code,mode=OPTIONS[code],ncbi_version=version,processor=platform.platform(),
                  threads=threads,affinity=sorted(os.sched_getaffinity(0)),git=os.environ.get('GITHUB_SHA'),
                  binary_sha256={k:checksum(Path(v[0])) for k,v in arms.items()})
    (folder/'system.json').write_text(json.dumps(metadata,indent=2))
    print('ENV',json.dumps(metadata),flush=True)
    def run(k,rep,nt=threads):
        label=code+'-'+k+rep
        return execute(arms[k]+flags+['-num_threads',str(nt)],label,folder,td)
    warm={k:run(k,'warm') for k in 'NDPL'}
    timed={k:[] for k in 'NDPL'}
    for rep,order in enumerate(['NDPL','LPND','PLDN'],1):
        for k in order:
            timed[k].append(run(k,str(rep)))
    def stats(runs):
        answer={}
        for key in ('wall','cpu','rss','anon','file'):
            values=[r[key] for r in runs]
            answer[key]=[round(x,6) for x in (statistics.median(values),min(values),max(values))] if None not in values else None
        return answer
    allstats={k:stats(t) for k,t in timed.items()}
    def ratio(name,base='N'):
        a,b=allstats[base][name],allstats['L'][name]
        return round(a[0]/b[0],6) if a and b and b[0] else None
    info=dict(code=code,mode=OPTIONS[code],stats=allstats,speed=ratio('wall'),vs_dev=ratio('wall','D'),vs_previous=ratio('wall','P'),
              rss_gain=ratio('rss'),anon_gain=ratio('anon'),rows=warm['L']['rows'],
              sha=warm['L']['sha'],match4=all(t['sha']==warm['N']['sha'] for k in 'NL' for t in [warm[k]]+timed[k]),
              match_dev=all(t['sha']==warm['L']['sha'] for k in 'DL' for t in [warm[k]]+timed[k]))
    print('TIMED',json.dumps(info),flush=True)
    (folder/'timed.json').write_text(json.dumps(info,indent=2))
    ref=run('N','oracle',1)
    info['serial_sha']=ref['sha']
    for k in 'NDPL':
        rows=[warm[k]]+timed[k]
        bad=next((r for r in rows if r['sha']!=ref['sha']),None)
        info['match1_'+k]=not bad
        if bad:
            first_difference(td/(ref['label']+'.tsv'),td/(bad['label']+'.tsv'),folder/(k+'-diff.json'))
    info['pass_all']=bool(info['rows'] and info['match1_L'] and info['match4']
                    and statistics.median(r['wall'] for r in timed['N']) >= 2*statistics.median(r['wall'] for r in timed['L'])
                    and allstats['N']['rss'][0] > allstats['L']['rss'][0])
    (folder/'result.json').write_text(json.dumps(info,indent=2))
    print('RESULT',json.dumps(info),flush=True)
    for r in [ref]+list(warm.values())+[r for vv in timed.values() for r in vv]:
        (td/(r['label']+'.tsv')).unlink()

def main():
    codes=sys.argv[1].split(',')
    td=Path('data').resolve()
    dest=Path('evidence').resolve()
    dest.mkdir(exist_ok=True)
    bins=Path('bin').resolve()
    if not (td/'inputs.json').exists():
        inputs=make(codes[0],td)
        (td/'inputs.json').write_text(json.dumps(inputs,indent=2)+'\n')
    for j in td.glob('*.json'):
        shutil.copyfile(j,dest/j.name)
    failed=[]
    for code in codes:
        try:
            measure(code,td,bins,dest)
        except Exception:
            traceback.print_exc()
            failed.append(code)
    if failed:
        raise SystemExit(f'Not measured: {failed}')
if __name__=='__main__':
    main()
