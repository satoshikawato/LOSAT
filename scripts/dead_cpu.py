"""Confirm non-AVX2 fallback using two x86 CPU models on a small CLI fixture."""
from dead_bench import *
p=Path("cpu")
out=Path("results")
out.mkdir(exist_ok=True)
p.mkdir(exist_ok=True)
rng=random.Random(26122641)
q=[letters(rng,80) for _ in range(48)]
for file,seqs in [("q",q),("db",q[:6])]:
    (p/file).write_bytes(b"".join(b">a%d\n%s\n"%(i,s) for i,s in enumerate(seqs)))
sp.run(["bin/base","makeblastdb","-dbtype","prot","-in","cpu/db","-out","cpu/p"],check=True)
with (out/"cpu.jsonl").open("w",buffering=1) as log:
    for cpu in ("Nehalem","qemu64"):
        ref=None
        for binary,mode in [("base","dev"),("trial","off"),("trial","d"),("trial","e"),("diag","d"),("diag","e")]:
            cmd=["qemu-x86_64","-cpu",cpu,"bin/"+binary,"blastp","-db","cpu/p","-query","cpu/q","-num_threads","1","-outfmt","6"]
            r=sp.run(cmd,capture_output=True,env={**clean(),**settings(mode)},timeout=120)
            if ref is None: ref=(r.returncode,r.stdout,r.stderr)
            match=(r.returncode,r.stdout)==ref[:2] and (binary=="diag" or r.stderr==ref[2])
            j=dict(cpu=cpu,cmd=cmd,mode=mode,binary=binary,match=match,sha=digest(r.stdout),rc=r.returncode,stderr=r.stderr.decode(errors="replace"))
            print(j);print(json.dumps(j),file=log)
            assert r.returncode==0 and match and r.stdout and (binary!="diag" or (b"reason=cpu-or-dispatch" in r.stderr and b"reason=active" not in r.stderr))
