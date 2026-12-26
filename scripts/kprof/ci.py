"""Translated-search controls for the opt-in composition change.
Run at repository root. Requires bin/dev, bin/trial, bin/meter (tile_meter
protocol) and BLAST+ 2.17.0 in PATH. Synthetic fixtures only.
"""
import csv, hashlib, json, os, random, shutil, subprocess, tempfile
from pathlib import Path

out = Path("out")
objects = out/"tx_outputs"
objects.mkdir(exist_ok=True, parents=True)
env = {k: v for k, v in os.environ.items() if not k.startswith("LOSAT_")
       and k not in ("BATCH_SIZE", "CHUNK_SIZE", "OVERLAP_CHUNK_SIZE")}
env.update(LC_ALL="C", BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1",
           NCBI_DONT_USE_LOCAL_CONFIG="1")
A, B, C, G = ("LOSAT_X_" + n for n in ("KPREF", "KLOG", "KMEM", "DEADLINE"))
modes = dict(ncbi={}, dev={}, off={}, A={A:"1"}, B={B:"1"}, C={C:"1"},
             AB={A:"1", B:"1"}, ABC={A:"1", B:"1", C:"1"}, ga={G:"ga"},
             all={A:"1", B:"1", C:"1", G:"ga"})
timed = ["ncbi", "dev", "off", "B", "all"]
extra = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score qseq sseq btop"
rng = random.Random(70213)
letters = "ACDEFGHIKLMNPQRSTVWY"
triplets = dict(zip(letters, "GCA TGC GAT GAG TTC GGC CAC ATT AAG CTC ATG AAT CCC CAG AGG TCA ACT GTG TGG TAC".split()))

def az(n):
    return "".join(rng.choices(letters, k=n))

def nt(word, i):
    t = "AG"[:i%3] + "".join(triplets[c] for c in word)
    return t.translate(str.maketrans("ACGT","TGCA"))[::-1] if i%2 else t

def sha(b):
    return hashlib.sha256(b).hexdigest() if b is not None else ""

def fasta(path, words, translated):
    path.write_text("".join(f">id{i}\n{nt(x,i) if translated else x}\n"
                            for i,x in enumerate(words)))

def tool(cmd):
    return subprocess.run(cmd, check=True, env=env, capture_output=True).stdout.decode()

def run(program, query, db, threads, fmt, mode, rep):
    dest = work/"results"
    dest.unlink(missing_ok=True)
    prefix = ([shutil.which(program)] if mode=="ncbi" else
              ["bin/dev" if mode=="dev" else "bin/trial", program])
    cmd = prefix + ["-query", str(query), "-db", str(db), "-num_threads", str(threads),
                    "-outfmt", fmt, "-out", str(dest)]
    meter = Path("meter.txt")
    meter.unlink(missing_ok=True)
    r = subprocess.run(["bin/meter"] + cmd, env={**env, **modes[mode]}, capture_output=True, timeout=90)
    metrics = meter.read_text().split()[:8]
    raw = (r.returncode, dest.read_bytes() if dest.exists() else None, r.stdout, r.stderr)
    for data in raw[1:]:
        if data:
            (objects/sha(data)).write_bytes(data)
    log.write(json.dumps(dict(command=cmd,mode=mode,rep=rep,env=modes[mode],rc=raw[0],
                              file=sha(raw[1]),stdout=sha(raw[2]),stderr=sha(raw[3])))+"\n")
    log.flush()
    return raw, metrics

def test(program, query, db, threads, fmt):
    ext = fmt!="6"
    controls = {}
    for rep in ([-1] if ext else [0,1,2,3]):
        order = list(modes) if ext else timed
        if rep>0 and rep%2==0:
            order=order[::-1]
        results = {m:run(program,query,db,threads,fmt,m,rep) for m in order}
        if rep<=0:
            controls = {key:results[key][0] for key in ("ncbi","dev")}
        for mode,(r,metrics) in results.items():
            matches_dev = r==controls["dev"]
            matches_ncbi = r==controls["ncbi"]
            if (not r[1] or r[0] or (mode!="ncbi" and not matches_dev)
                    or (mode=="ncbi" and not matches_ncbi)):
                issues.append([program,threads,fmt,rep,mode])
            writer.writerow([program,threads,"ext" if ext else "6",rep,mode,r[0],
                             (r[1] or b"").count(b"\n"),*map(sha,r[1:]),
                             int(matches_ncbi),int(matches_dev),*metrics])
        csvfile.flush()

with tempfile.TemporaryDirectory(prefix="translated-") as d, (out/"tx.csv").open("w",newline="") as csvfile, (out/"tx.jsonl").open("w") as log:
    work=Path(d)
    issues=[]
    writer=csv.writer(csvfile)
    writer.writerow(["program","threads","fmt","rep","mode","rc","rows","sha256","stdout","stderr",
                     "ncbi_equal","dev_equal","wall_s","rss_kib","anon_kib","vmhwm_kib","samples","maxgap_s","user_s","sys_s"])
    versions={k:tool([k,"-version"]) for k in ("blastx","tblastn","makeblastdb")}
    assert all("2.17.0+" in s for s in versions.values()), versions
    print(versions,flush=True)
    q=[az(rng.randrange(110,230)) for _ in range(64)]
    s=[az(rng.randrange(90,280)) for _ in range(240)]
    s += [x[:65]+az(i%7)+x[68:] for i,x in enumerate(q)]
    for prog in ("blastx","tblastn"):
        query,subject,db=(work/(prog+ext) for ext in (".q",".s",".db"))
        fasta(query,q,prog=="blastx")
        fasta(subject,s,prog=="tblastn")
        make=["makeblastdb","-in",str(subject),"-dbtype","nucl" if prog=="tblastn" else "prot",
              "-blastdb_version","4","-out",str(db)]
        tool(make)
        log.write(json.dumps(dict(input=prog,query=sha(query.read_bytes()),subject=sha(subject.read_bytes()),make=make))+"\n")
        for threads in (4,1):
            for fmt in ("6",extra):
                test(prog,query,db,threads,fmt)
    print("translated checks",issues,flush=True)
    (out/"tx_status.json").write_text(json.dumps(dict(versions=versions,issues=issues),indent=2))
    if issues:
        raise SystemExit("Translated control failed, see out/tx.csv")
