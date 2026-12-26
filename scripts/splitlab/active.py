"""Repeat the panel on guard-eligible headers. Add failures after a partial write."""
from common import *
import parity,apicheck,resource,signal
from measure import record,digest,delta,data
parity.LANES=tuple("ABCDE")
if sys.argv[1]=='simple':
    # Strip the title and taxid only on subjects, leave query records alone.
    s=(Path(__file__).parent/'parity.py').read_text()
    s=s.replace('fasta((f"s{i}", s) for i, s in enumerate(aa))','"".join(f">s{i}\\n{s}\\n" for i,s in enumerate(aa)).encode()').replace('["-parse_seqids", "-taxid", "9606"]','["-parse_seqids"]')
    s=s.replace('("A", "B", "C", "D")','tuple("ABCDE")')
    exec(compile(s,"parity.py","exec"),dict(__name__="__main__"))
elif sys.argv[1]=='simpleapi':
    s=(Path(__file__).parent/'apicheck.py').read_text().replace('>s{i} sample','>s{i}').replace('in "ABCD"','in "ABCDE"').replace('key == "D"', 'key in ("D","E")')
    exec(compile(s,"apicheck.py","exec"),dict(__name__="__main__"))
elif sys.argv[1]=='fault':
    def limit():
        signal.signal(signal.SIGXFSZ,signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE,(cut,cut))
    with tempfile.TemporaryDirectory(dir=".") as td:
        r=Path(td)
        for parsed in (0,1):
            CASES["compare"]=(18000,4096,(30,))
            db,q,_=prepare("compare",r,parsed,4)
            for mode in ('cli','run'):
                for cut in (0,8191,24577,65539,151111):
                    out=r/'out'
                    refs={}
                    for k in 'NABCDE':
                        if mode=='run' and k=='N':continue
                        out.write_bytes(b'old')
                        cmd=[f'bin/{k}-api','run',q,db,out,'4'] if mode=='run' else (['blastp'] if k=='N' else [f'bin/{k}','blastp'])+['-query',q,'-db',db,'-outfmt','6','-num_threads','4']
                        with out.open('wb') as f:
                            p=subprocess.run(cmd,stdout=f,stderr=subprocess.PIPE,preexec_fn=limit,timeout=90)
                        v=dict(rc=p.returncode,stderr=p.stderr,file=data(out))
                        row=dict(parsed=parsed,cut=cut,mode=mode,k=k,exit=p.returncode,bytes=len(v['file'] or b''),err=str(p.stderr[:200]),sha=digest(v['file']))
                        for other in ('A','C','N'):
                            if other in refs: row[other]=delta(other,v,refs[other])
                        refs[k]=v
                        record('fault',row)
                        print(parsed,cut,mode,k,p.returncode,row.get('C'),flush=True)
