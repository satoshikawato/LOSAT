#!/usr/bin/env python3
"""Ordered byte comparisons. Run at repo root after building ./devbin and ./newbin."""
import csv, hashlib, json, os, random, re, subprocess, tempfile
from pathlib import Path

out = Path("out/compat")
out.mkdir(parents=True, exist_ok=True)
tmp = tempfile.TemporaryDirectory(dir=".")
base = Path(tmp.name)
env0 = {k:v for k,v in os.environ.items() if not k.startswith("LOSAT_")}
env0.update(LC_ALL="C", BLAST_USAGE_REPORT="false")
def digest(b):
    return hashlib.sha256(b).hexdigest()

def write_csv(name, items):
    with (out / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(items[0]))
        w.writeheader()
        w.writerows(items)

def fasta(name, seqs):
    path = base / (name + ".faa")
    path.write_text("".join(f">{name}_{i:04d}\n{seq}\n" for i,seq in enumerate(seqs)))
    return path

rng = random.Random(2026122604)
def aa(n):
    return "".join(rng.choices("ACDEFGHIKLMNPQRSTVY", k=n))  # deliberately exclude W
s = [aa(142) for _ in range(32)]
s[1] = s[0]  # tie
db = base / "probe"
src = fasta("d", s)
cmd = ["makeblastdb", "-dbtype", "prot", "-blastdb_version", "4", "-title", "probe",
       "-in", str(src), "-out", str(db)]
p = subprocess.run(cmd, env=env0, check=True, capture_output=True)
(out/"db.txt").write_text(f"{cmd!r}\n{digest(src.read_bytes())}\n"+p.stdout.decode()+p.stderr.decode())
versions = {key:subprocess.check_output(args+["-version"],env=env0,stderr=subprocess.STDOUT).decode()
            for key,args in (("makeblastdb",["makeblastdb"]),("ncbi",["blastp"]))}
(out/"versions.json").write_text(json.dumps(versions, indent=2))
# Four output formats contain positives on both sides of the 10k- and 50k-aa boundaries.
mix = [aa(100) for _ in range(601)]
for idx in (0, 99, 100, 101, 199, 200, 499, 500, 501, 599, 600):
    mix[idx] = s[0 if idx%2 == 0 else 2][10:110]
mix[97] = s[3][:45] + "BXZXX" + s[3][50:100]
mix[102] = s[4][:30] + "A"*40 + s[4][70:100]
mix[310] = "W"*100
mix.append(s[8][4:41])
# For n sequences, sum(len+1) is tested just below, at, and above 65535.
def border(length):
    q = [aa(99) for _ in range(654)] + [aa(length-654*100-1)]
    q[0] = q[500] = s[0][:99]
    q[-1] = s[7][:len(q[-1])]
    assert sum(len(x)+1 for x in q)==length
    return q

ext = "6 qseqid sseqid qstart qend sstart send evalue bitscore score length nident qseq sseq btop"
cases = [("mixed"+k, mix, fmt, []) for k,fmt in (("6","6"),("ext",ext),("7","7"),("0","0"))]
cases += [("seg",mix,ext,["-seg","yes"]),
          ("nohit",["W"*59],"6",["-seg","no"]),
          ("long",[aa(35611)+s[0]+aa(36374)],ext,[]),
          ("warn",[s[0],"X"*30,s[2]],"7",["-seg","yes"])]
cases += [(f"border{n}",border(n),ext,[]) for n in [65534,65535,65536,65537]]
cases += [("remainder", [aa(100) for _ in range(500)] + [s[0][:70]], "6", [])]
runs = []
comparisons = []
diffs = []
checks = {}
traces = []
def compare(case, reference, test, x, y):
    (a,b,c), (u,v,w) = x, y
    # Secondary report-only check, independent of raw output equality. No other substitutions.
    def banner(t):
        return re.sub(rb'(?m)^((?:# )?BLASTP )(?:[0-9]+(?:\.[0-9]+){2}\+|\(LOSAT [^\r\n)]+\))(?=[ \r\n]|$)',rb'\1VERSION',t)
    comparisons.append(dict(case=case, reference=reference, test=test, stdout_eq=int(a==u),
        stderr_eq=int(b==v),exit_eq=int(c==w),both_ok=int(c==w==0),banner_only_eq=int(banner(a)==banner(u)),
        raw_ok=int(x==y and c==0)))
    for label,left,right in (("stdout",a,u),("stderr",b,v),("status",str(c).encode(),str(w).encode()),
                             ("stdout_version_mapped",banner(a),banner(u))):
        if left==right:
            continue
        pos = next((i for i,(m,n) in enumerate(zip(left,right)) if m!=n), min(len(left),len(right)))
        diffs.append(dict(case=case, reference=reference,test=test, stream=label, byte0=pos,
            line1=left.count(b"\n",0,pos)+1, left=repr(left[max(0,pos-50):pos+150]),
            right=repr(right[max(0,pos-50):pos+150])))

for case,seqs,fmt,extra in cases:
    path = fasta("q",seqs)
    args = ["-query", str(path), "-db", str(db), "-outfmt",fmt,"-num_threads","2"]+extra
    variants = {
        "ncbi": (["blastp"],{}), "dev": (["./devbin","blastp"],{}),
        "off": (["./newbin","blastp"],{}),
        "fixed10": (["./devbin","blastp"],{"LOSAT_X_BPQBLOCK":"10000"}),
        "cache12": (["./newbin","blastp"],{"LOSAT_X_BPCACHE":"12","LOSAT_X_BPCACHE_NARROW":"1"}),
        "cache50": (["./newbin","blastp"],{"LOSAT_X_BPCACHE":"50"}),
        "tiny": (["./newbin","blastp"],{"LOSAT_X_BPCACHE":"25","LOSAT_X_BPCACHE_L3":"4194304"}),
    }
    if case.startswith("border"):
        variants.update(wide=(["./devbin","blastp"],{"LOSAT_X_BPQBLOCK":"100000"}),
                        large=(["./newbin","blastp"],{"LOSAT_X_BPCACHE":"75","LOSAT_X_BPCACHE_L3":"134217728"}))
    outputs = {}
    for name,(prefix,settings) in variants.items():
        reach = base / f"reach_{case}_{name}"
        env = dict(env0,**settings)
        if name != "ncbi":
            env.update(LOSAT_X_REACH=str(reach.resolve()))
        p = subprocess.run(prefix+args,capture_output=True,env=env)
        outputs[name] = p.stdout,p.stderr,p.returncode
        side = {}
        for file in reach.glob("reach-*.tsv"):
            with file.open() as f:
                for r in csv.DictReader(f,delimiter="\t"):
                    side[r["switch"]] = r["new"]+"/"+r["ref"]
        planned = ""
        if "LOSAT_X_BPCACHE" in settings:
            t = subprocess.run(prefix+args,capture_output=True,env=dict(env,LOSAT_X_BPCACHE_LOG="1"))
            lines = [line for line in t.stderr.decode(errors="replace").splitlines() if line.startswith("CACHE_")]
            traces.append(dict(case=case, test=name, lines=lines, same_output=t.stdout==p.stdout and t.returncode==p.returncode))
            planned = sum(line.startswith("CACHE_BLOCK") for line in lines)
        runs.append(dict(case=case, mode=name,n=len(seqs), aa=sum(map(len,seqs)),query_sha256=digest(path.read_bytes()),
            command=json.dumps(prefix+args),settings=json.dumps(settings),status=p.returncode,
            stdout_bytes=len(p.stdout),stdout_lines=p.stdout.count(b"\n"),stdout_sha256=digest(p.stdout),
            stderr_sha256=digest(p.stderr),stderr=repr(p.stderr[:400]),
            qblock_new_ref=side.get("LOSAT_X_BPQBLOCK",""),lk16_new_ref=side.get("LOSAT_X_BPLK16",""),cache_plan_lines=planned))
    for name in list(outputs)[1:]:
        compare(case,"ncbi",name,outputs["ncbi"],outputs[name])
        if name!="dev":
            compare(case,"dev",name,outputs["dev"],outputs[name])
    if case=="mixed6":
        rows=outputs["ncbi"][0].splitlines()
        checks["tied"] = {b"d_0000",b"d_0001"} <= {r.split(b"\t")[1] for r in rows if r.startswith(b"q_0000\t")}
        checks["tail_hit"]=any(r.startswith(b"q_0601\t") for r in rows)
    if case=="nohit":
        checks["nohit"]=outputs["ncbi"][0]==b"" and outputs["ncbi"][2]==0
    if case in ("long","seg") or case.startswith("border"):
        checks[case]=bool(outputs["ncbi"][0])
write_csv("runs.csv", runs)
write_csv("comparisons.csv", comparisons)
if diffs:
    write_csv("first_diff.csv",diffs)
else:
    (out/"first_diff.csv").write_text("case,reference,test,stream,byte0,line1,left,right\n")
(out/"traces.json").write_text(json.dumps(traces,indent=2))
def counts(ref, mode=None):
    rs = [r for r in comparisons if r["reference"]==ref and (not mode or r["test"]==mode)]
    return dict(n=len(rs), **{k:sum(r[k] for r in rs) for k in ("raw_ok","stdout_eq","banner_only_eq","stderr_eq","both_ok")})
result = dict(n_cases=len(cases), ncbi_dev=counts("ncbi","dev"), dev_other=counts("dev"),
              ncbi_improved=counts("ncbi","cache12"),ncbi_cache=counts("ncbi","cache50"), ncbi_tiny=counts("ncbi","tiny"),
              checked_controls=checks, logged_multiple=sum((r["cache_plan_lines"] or 0)>1 for r in runs),
              trace_changes=sum(not r["same_output"] for r in traces))
(out/"result.json").write_text(json.dumps(result,indent=2))
print("COMPAT",json.dumps(result),flush=True)
for r in diffs:
    if r["reference"]=="dev" or (r["test"]=="dev" and r["stream"]!="stdout"):
        print("COMPAT_DIFF",json.dumps(r),flush=True)
