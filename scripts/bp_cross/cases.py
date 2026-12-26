from pathlib import Path
import hashlib, json, os, re, subprocess, sys, csv
T=Path("work/LOSAT/tests")
sys.path.insert(0,str(T.resolve()))
from losat_wording import losat_output_bytes
D=Path("inputs")
O=Path("out")
R=Path("outputs")
R.mkdir(exist_ok=True)
O.mkdir(exist_ok=True)
env={k:v for k,v in os.environ.items() if not k.startswith('LOSAT_')}
env.update(NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1",BLAST_USAGE_REPORT="false")
MODES=['base','off','direct','defer','small']
def sha(b):return hashlib.sha256(b).hexdigest()
cases={}
def add(name,q,db,threads=1,extra='',fmt='6',variables=None,active=True,subject=False):
    if isinstance(q,str):q=D/(q+'.faa')
    if isinstance(db,str):db=D/(db+('.faa' if subject else ''))
    args=['-query',str(q),'-subject' if subject else '-db',str(db),'-outfmt',fmt,'-num_threads',str(threads),*extra.split()]
    cases[name]=(args,variables or {},active)
# Actual protein sequences. The larger DB deliberately repeats its input six times.
add('one','q1','big')
add('four','q4','mixed')
add('twelve','q12','mixed')
add('mid','q48','hep')
add('dense','q120','hep')
add('batch','q595','hep',4)
add('parallel','q12','big',4)
add('low_redo','q12','mixed',1,'-comp_based_stats 0')
add('ecoli','ec96','hep')
perf=list(cases)
for stem in ['gapmix','residues','scanpage','acbs','nz_psi','oreal','oseed','tm_psi']:
    add(stem,T/'db_search'/(stem+'_q.faa'),T/'db_search'/stem)
add('vol2',T/'db_search'/'vol2_q.faa',T/'db_search'/'vol2.faa',subject=True)
add('tabseq','q8','hep',1,'','6 qseqid sseqid qstart qend sstart send pident length nident positive gaps gapopen score bitscore evalue qseq sseq btop')
add('pairwise','q4','hep',1,'','0')
add('commented','q4','hep',1,'','7')
add('subject','q12','hep',1,'','6',subject=True)
add('w2','q4','hep',1,'-word_size 2')
add('w4','q12','hep',1,'-word_size 4')
add('window','q4','hep',1,'-window_size 8')
add('seg','q12','hep',1,'-seg yes')
add('blosum50','q4','hep',1,'-matrix BLOSUM50 -gapopen 13 -gapextend 2')
add('pam30','q4','hep',1,'-matrix PAM30 -gapopen 9 -gapextend 1')
add('uncapped','q4','hep',1,'-ungapped -comp_based_stats 0')
add('wide','q12','hep',variables={'LOSAT_X_BPLK16':'0'})
add('no_sentinel','q12','hep',variables={'LOSAT_X_BPUNGAPSENT':'0'})
add('fast','q12','hep',1,'-task blastp-fast',active=False)
add('onehit','q4','hep',1,'-window_size 0',active=False)
add('scalar','q4','hep',variables={'LOSAT_X_BPDIAG_SIMD':'0'},active=False)
add('no_bpdiag','q4','hep',variables={'LOSAT_X_BPDIAG':'0'},active=False)
add('w128','q4','hep',variables={'LOSAT_X_BPCELL128':'2'},active=False)
def command(name,mode,timing=False):
    args,variables,_=cases[name]
    if mode=='ncbi':return ['blastp']+args,env
    e=env.copy()
    e.update(variables)
    if mode not in ('base','off'): e['LOSAT_BP_CROSS']=mode
    if timing:e['LOSAT_TIMING']='1'
    return (['./base' if mode=='base' else './prototype','blastp']+args,e)
def path(name,mode):return R/(name+'.'+mode+'.txt')
def run(name,mode):
    cmd,e=command(name,mode,True)
    r=subprocess.run(cmd,env=e,capture_output=True)
    (R/(name+'.'+mode+'.log')).write_bytes(r.stderr)
    if r.returncode:raise RuntimeError((name,mode,r.returncode,r.stderr.decode(errors='replace')[:500]))
    raw=r.stdout
    if mode=='ncbi':
        path(name,'raw').write_bytes(raw)
        raw=losat_output_bytes(raw)
    path(name,mode).write_bytes(raw)
    return raw
def diag(name,mode):
    val=(R/(name+'.'+mode+'.log')).read_text(errors='replace')
    if mode in ('base','off'):
        fields=r'x_bpdiag: mode=\S+ cells=(\d+) batched_hits=(\d+) candidates=(\d+)'
        rows=re.findall(fields,val)
        sums=[sum(int(r[i]) for r in rows) for i in range(3)]
        return [0,*sums,0]
    rows=re.findall(r'bp_cross: mode=\S+ scans=(\d+) cells=(\d+) hits=(\d+) candidates=(\d+) splits=(\d+)',val)
    if not rows:
        raise RuntimeError(("no cross timing line",name,mode))
    return [sum(int(r[i]) for r in rows) for i in range(5)]
if __name__=='__main__':
    (O/'cases.json').write_text(json.dumps(cases,indent=2))
    for name in cases:
        for mode in sys.argv[1:]:
            raw=run(name,mode)
            print(name,mode,len(raw),sha(raw)[:10],'' if mode=='ncbi' else diag(name,mode),flush=True)
