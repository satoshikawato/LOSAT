from measure import record,data,digest,delta
from common import *
import resource
resource.setrlimit(resource.RLIMIT_CORE,(0,0))
with tempfile.TemporaryDirectory(dir=".") as td:
    r=Path(td)
    db,q,src,out=[r/p for p in ('db','q.faa','s.faa','out')]
    rng=random.Random(SEED+127)
    x,y=[rng.randbytes(60).translate(TRANSLATE) for _ in range(2)]
    for label,title,parsed in [('punct',b', ,',0),('valid',b'id2',0),('parsed',b'id2',1)]:
        src.write_bytes(b'>normal\n'+x+b'\n>'+title+b'\n'+y+b'\n')
        subprocess.run(['makeblastdb','-in',src,'-dbtype','prot','-blastdb_version','4','-out',db]+(['-parse_seqids'] if parsed else []),check=True,stdout=subprocess.DEVNULL)
        for n in [640,1240]:
            q.write_bytes(b''.join(b'>q%d\n%s\n'%(j,x) for j in range(n))+b'>last\n'+y+b'\n')
            for mode in ['stdout','file','run']:
                refs={}
                for arm in ['A','C','A10000','C10000','C20000','C30000']:
                    k=arm[0]
                    if k=='E' and not Path('bin/E').exists() or k=='N' and mode=='run': continue
                    out.write_bytes(b'PREVIOUS')
                    cmd=[f'bin/{k}-api','run',q,db,out,'4'] if mode=='run' else (['blastp'] if k=='N' else [f'bin/{k}','blastp'])+['-query',q,'-db',db,'-outfmt','6','-num_threads','4']+(['-out',out] if mode=='file' else [])
                    env={**os.environ,'BATCH_SIZE':'120'}
                    if len(arm)>1:env['LOSAT_X_BPQBLOCK']=arm[1:]
                    p=subprocess.run(cmd,capture_output=True,env=env)
                    v=dict(rc=p.returncode,stdout=p.stdout,stderr=p.stderr,file=data(out))
                    row=dict(label=label,n=n,mode=mode,k=arm,exit=p.returncode,lines=(p.stdout if mode=='stdout' else (v['file'] or b'')).count(b'\n'),err=str(p.stderr[:220]),hashes=[digest(v[i]) for i in ('stdout','stderr','file')])
                    for other in ('A','C','N'):
                        if other in refs: row[other]=delta(other,v,refs[other])
                    refs[arm]=v
                    record('native_edge',row)
                    print(label,n,mode,arm,row['exit'],row['lines'],row.get('C'),flush=True)
