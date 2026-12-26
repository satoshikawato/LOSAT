"""Optional cgroup v2 sweep. Only writes limits on fresh child cgroups.
Run on a disposable or delegated host. DB construction and baseline comparison
are outside the limit. Each measured process is moved before exec.
"""
from pathlib import Path
import csv
import os
import subprocess
import sys
import tempfile
import time
from bench import prepare, route, sha256

def main():
    root=Path(os.environ.get("CGROUP_ROOT","/sys/fs/cgroup"))
    if not (root/"cgroup.controllers").is_file():
        raise SystemExit("cgroup v2 unavailable")
    paths=[Path(x).resolve() for x in sys.argv[1:4]]
    losat,probe,dest=paths
    dest.mkdir(parents=True,exist_ok=True)
    cpus=sorted(os.sched_getaffinity(0))[:4]
    with tempfile.TemporaryDirectory(prefix="ad-cg-") as tmp, (dest/"hard.csv").open("w") as f:
        base=Path(tmp)
        db,q,inp=prepare(losat,base,"budget")
        wr=csv.writer(f)
        wr.writerow(["route","memory_max_mib","swap_max","rep","returncode","oom_kill","memory_peak","matches","elapsed_s","tsv_sha256","meta_sha256","diag_sha256","db_sha256","q_sha256"])
        ref=None
        for label in ("batch","q128","q512","C64","single"):
            mode,count,aa,budget=route(label)
            for m in (128,64,48,40,32,24,16,12,8):
                ok=0
                for rep in range(3):
                    cg=root/("losat-ad-"+str(os.getpid()))
                    cg.mkdir()
                    try:
                        (cg/"memory.max").write_text(str(m<<20))
                        (cg/"memory.swap.max").write_text("0")
                        assert (cg/"memory.swap.max").read_text().strip()=="0"
                        assert int((cg/"memory.max").read_text())==m<<20
                        def enter():
                            os.sched_setaffinity(0,cpus)
                            (cg/"cgroup.procs").write_text(str(os.getpid()))
                        out=base/"run"
                        cmd=[probe,mode,db,q,out,len(cpus),count,aa,15,budget,inp["aa"],inp["oids"],0]
                        t=time.monotonic()
                        p=subprocess.run(list(map(str,cmd)),cwd=base,preexec_fn=enter,capture_output=True,timeout=180)
                        elapsed=time.monotonic()-t
                        events=dict(line.split() for line in (cg/"memory.events").read_text().splitlines())
                        peak=cg/"memory.peak"
                        hashes=[sha256(out.with_suffix("."+ext)) for ext in ("tsv","meta","diag")] if p.returncode==0 else [""]*3
                        if ref is None and p.returncode==0 and label=="batch":
                            ref=hashes
                        passed=hashes==ref and p.returncode==0
                        wr.writerow([label,m,0,rep,p.returncode,events["oom_kill"],peak.read_text().strip() if peak.exists() else "",passed,elapsed,*hashes,inp["db_sha256"],inp["query_sha256"]])
                        f.flush()
                        ok+=passed
                        for file in base.glob("run.*"):
                            file.unlink()
                    finally:
                        cg.rmdir()
                if ok==0:
                    break
if __name__=="__main__":
    main()
