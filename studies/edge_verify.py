"""Small, serial correctness cases. Run from project root after sourcing env.sh.
  python3 studies/edge_verify.py
  python3 studies/edge_verify.py --dev bin/dev --out evidence/edge_dev
The first invocation compares trial off, force, auto, split and NCBI. No
unchanged dev binary is claimed unless --dev is explicitly supplied.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import time
from collections import Counter
from matrix import Study, sha, EXT
import inputs as I


def cases():
    for n in (31,32,33,63,64,65):
        yield "near", n, 100, ()
    for panel, length, flags in (
            ("edge",64,("-seg","no","-comp_based_stats","0")), ("edge",64,()),
            ("dup",300,()), ("low",100,("-seg","yes")), ("masked",100,("-lcase_masking",)),
            ("ambig",100,()), ("indel",300,()), ("lengths",100,()), ("near",300,()),
            ("diverse",300,()), ("real",300,()), ("ultra",300,()),
            ("near",100,("-threshold","12")), ("near",100,("-window_size","0")),
            ("near",100,("-word_size","2")), ("near",100,("-matrix","BLOSUM50"))):
        yield panel, 32, length, flags


def prepare(root):
    # Include positives even with a tiny DB. The copies give distinct tied OIDs.
    anchor100 = I.fragments(100,3,4917309)
    anchor300 = I.fragments(300,1,4917309)
    seqs = list(I.db("edge")) + 2*anchor100 + 2*anchor300
    seqs += I.queries("diverse",4,300) + I.queries("real",4,300)
    db = root / "edgeplus"
    fa = db.with_suffix(".faa")
    n, aa = I.write(fa,seqs,"s")
    cmd=["makeblastdb","-in",str(fa),"-dbtype","prot","-blastdb_version","4","-out",str(db)]
    t=time.perf_counter()
    log=sp.check_output(cmd,text=True)
    dt=time.perf_counter()-t
    return db,dict(db_n=n,db_aa=aa,db_fasta_sha256=sha(fa),db_command=cmd,db_build_s=dt,db_build_log=log)


class Labeled(Study):
    """Override role labels only. The Study 'dev' slot holds the chosen reference."""
    def __init__(self, args, out):
        super().__init__(args.dev or args.trial,args.trial,out)
        self.use_dev = bool(args.dev)
    def emit(self,row):
        if row["mode"] != "mode" and not self.use_dev:
            row["mode"] = {"dev":"trial_off","split32":"split32_trial_off"}.get(row["mode"],row["mode"])
        super().emit(row)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path)
    ap.add_argument("--trial",default="bin/trial")
    ap.add_argument("--dev")
    args=ap.parse_args()
    out=args.out or Path("evidence/edge_dev" if args.dev else "evidence/edge_local")
    if (out/"trials.csv").exists():
        raise SystemExit("Choose a fresh --out directory")
    out.mkdir(exist_ok=True,parents=True)
    for key in ("LOSAT_TH_V1","LOSAT_TH_TRACE","LOSAT_TH_STATS","LOSAT_TIMING"):
        os.environ.pop(key,None)
    db,meta=prepare(out)
    modes=["dev"]+(["off"] if args.dev else [])+["force","auto","split32","ncbi"]
    meta.update(reference="dev" if args.dev else "trial_off", trial=args.trial,
                trial_sha256=sha(args.trial),dev=args.dev,dev_sha256=sha(args.dev) if args.dev else None,
                split32_binary=args.dev or args.trial,split32_env="off",threads=1,
                ncbi=sp.check_output(["blastp","-version"],text=True),ncbi_sha256=sha(shutil.which("blastp")),
                makeblastdb=sp.check_output(["makeblastdb","-version"],text=True),formats=["6",EXT],
                purpose="correctness only. match compares exact stdout bytes to reference per case/format.",
                reduction="bench.py 'dev' role denotes the selected reference even for diff file names.")
    (out/"manifest.json").write_text(json.dumps(meta,indent=2))
    b=Labeled(args,out)
    rows=[]
    for panel,n,length,extra in cases():
        name=f"{panel}_{n}_{length}_edgeplus_t1"+("_"+extra[0][1:] if extra else "")
        q=out/(name+".faa")
        I.write(q,I.queries(panel,n,length))
        rows.extend(b.run(name,q,db,threads=1,reps=0,modes=modes,formats=("6","ext"),
                          extra=extra,db_fasta=db.with_suffix(".faa")))
    summary=Counter((r["fmt"],r["mode"],r["th"].split(" ")[0],r["match"],r["rc"],int(r["bytes"]>0)) for r in rows)
    with (out/"summary.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["fmt","mode","route","match","rc","nonempty","trials"])
        for key,count in summary.items():
            writer.writerow([*key,count])
    print("DONE",len(rows),"differences",sum(r["match"]==0 for r in rows),"errors",sum(r["rc"]!=0 for r in rows))


if __name__=="__main__":
    main()
