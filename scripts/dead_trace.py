"""Diagnostics only. Do not include in CLI benchmark samples."""
from dead_bench import *
out=Path("results")
out.mkdir(exist_ok=True)
case=sys.argv[1]
folder=Path("probe")
info=prepare(folder,*CASES[case])
print(info)
sp.run(["bin/base","makeblastdb","-in",str(folder/"db.fa"),"-dbtype","prot","-out",str(folder/"prot")],check=True)
for mode in sys.argv[2:]:
    opt=settings(mode)
    kind=os.getenv("TRACE_BIN","diag")
    dest=folder/"hits"
    dest.unlink(missing_ok=True)
    threads=os.getenv("TRACE_THREADS","1")
    cmd=["bin/"+kind,"blastp","-db",str(folder/"prot"),"-query",str(folder/"q.fa"),"-outfmt","6","-num_threads",threads,"-out",str(dest)]
    start=time.monotonic()
    r=sp.run(cmd,env={**clean(),**opt,"LOSAT_TIMING":"1"},capture_output=True)
    sec=time.monotonic()-start
    key=f"{case}-{threads}-{mode}-{kind}"
    (out/(key+".stderr")).write_bytes(r.stderr)
    data=dest.read_bytes() if dest.exists() else b""
    obj=dict(name=key,cmd=cmd,input=info,opts=opt,rc=r.returncode,sha=digest(data),rows=data.count(b"\n"),stdout=digest(r.stdout),elapsed=sec)
    (out/(key+".json")).write_text(json.dumps(obj))
    print("TRACE",json.dumps(obj))
    for line in r.stderr.decode(errors="replace").splitlines():
        if line.startswith(("[DEAD]","[ROUTE]","[TABLE]","[TIMING]")): print(key,line)
    assert r.returncode==0,r.stderr[-600:]
