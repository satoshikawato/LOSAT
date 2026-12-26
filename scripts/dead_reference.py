"""One uninstrumented NCBI output for each performance workload."""
from dead_bench import *
from pathlib import Path
out=Path("results")
out.mkdir(exist_ok=True)
version=sp.check_output(["blastp","-version"]).decode()
assert "2.17.0+" in version
for case in sys.argv[1:]:
    p=Path("input")
    info=prepare(p,*CASES[case])
    cmd=["makeblastdb","-dbtype","prot","-in","input/db.fa","-out","input/db","-blastdb_version","4"]
    start=time.monotonic()
    sp.run(cmd,check=True,stdout=sp.DEVNULL)
    elapsed=time.monotonic()-start
    run=["blastp","-query","input/q.fa","-db","input/db","-num_threads","4","-outfmt","6","-out","input/hits"]
    r=sp.run(run,capture_output=True)
    b=(p/"hits").read_bytes()
    obj=dict(case=case,version=version,input=info,make=cmd,make_wall=elapsed,cmd=run,rc=r.returncode,
             sha=digest(b),rows=b.count(b"\n"),stdout=digest(r.stdout),stderr=digest(r.stderr))
    print(json.dumps(obj))
    (out/(case+".json")).write_text(json.dumps(obj,indent=2))
    assert r.returncode==0
