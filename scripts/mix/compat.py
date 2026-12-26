#!/usr/bin/env python3
"""Run small CLI comparisons on Linux with NCBI BLAST+ 2.17.0+ installed.
Example: python3 ci.py --repo . --dev bin/dev --trial bin/trial --modes modes.json --out checks
The variant file maps labels to environment variables, omitting dev and off.
Optional --diag-base and --diag binaries are built after applying trace_patch.py.
"""
import argparse, csv, gzip, hashlib, json, os, random, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path
from itertools import product, zip_longest

cli=argparse.ArgumentParser(description=__doc__)
for key in ("repo","dev","trial","modes","out","diag-base","diag"):
    cli.add_argument("--"+key,type=Path,required=not key.startswith("diag"))
cli.add_argument("--repeats",type=int,default=3)
cli.add_argument("--smoke",action="store_true",help="small check of the harness, blastp and makeblastdb only")
cfg=cli.parse_args()
assert bool(cfg.diag_base)==bool(cfg.diag)
sys.path.insert(0,str(cfg.repo.resolve()/"LOSAT/tests"))
from losat_wording import losat_output_bytes, losat_bytes, NCBI_VERSION
assert NCBI_VERSION==b"2.17.0+"
out=cfg.out.resolve()
out.mkdir(exist_ok=True,parents=True)
modes={"dev":{},"off":{}}
exp=json.loads(cfg.modes.read_text())
assert not modes.keys() & exp.keys()
for lab,spec in exp.items():
    assert re.fullmatch(r"[a-zA-Z0-9_+.-]+",lab)
    modes[lab]={k:str(v) for k,v in spec.items()}
lablist=list(modes)
env={k:v for k,v in os.environ.items() if not k.startswith(("K26_","LOSAT_")) and k!="BATCH_SIZE"}
env.update(LC_ALL="C",BLAST_USAGE_REPORT="false",NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1")
tmp=tempfile.TemporaryDirectory()
root=Path(tmp.name)
sha=lambda data: hashlib.sha256(data).hexdigest()
def put(data):
    if data is None:return "missing"
    name=sha(data)
    obj=out/(name+".gz")
    if not obj.exists():obj.write_bytes(gzip.compress(data,mtime=0))
    return name

audit=(out/"checks.jsonl").open("w")
def note(**entry):
    print(json.dumps(entry,separators=(",",":")),file=audit,flush=True)
def setup(*cmd):
    r=subprocess.run(cmd,cwd=root,env=env,capture_output=True,timeout=90)
    note(setup=cmd,status=r.returncode,stdout=put(r.stdout),stderr=put(r.stderr))
    if r.returncode:raise RuntimeError((cmd,r.stderr[:1000]))
    return r.stdout.decode()
tools=["makeblastdb","blastp"]+([] if cfg.smoke else ["blastdbcmd","segmasker","blastx","tblastn"])
for name in tools:
    assert shutil.which(name),name
    version=setup(name,"-version")
    expected="Package: blast 2.17.0," if name=="segmasker" else "2.17.0+"
    assert expected in version,(name,version)
note(modes=modes,executables={str(p):sha(p.read_bytes()) for p in [cfg.dev,cfg.trial,cfg.diag,cfg.diag_base] if p})
rng=random.Random(95603)
residues="ARNDCQEGHILKMFPSTWYV"
triplets="GCA AGA AAT GAT TGC CAA GAA GGA CAT ATT CTC AAG ATG TTT CCA TCA ACT TGG TAC GTC".split()
genetic=dict(zip(residues,triplets))
def gene(seq,index):
    dna="AA"[:index%3]+"".join(genetic.get(a,"NNN") for a in seq)
    if index%2: return dna[::-1].translate(str.maketrans("ACGT","TGCA"))
    return dna
def noise(n):
    return "".join(rng.choices(residues,k=n))
def array(tag,prefix,entries,translate):
    f=root/(tag+"."+prefix)
    f.write_text("".join(f">{prefix}{i}\n{gene(v,i) if translate else v}\n" for i,v in enumerate(entries)))
    note(fasta=f.name,sha=put(f.read_bytes()),records=len(entries))
    return f.name
def fixture(tag,q,s,querydna=False,subjectdna=False,mask=False):
    qf=array(tag,"Q",q,querydna)
    sf=array(tag,"S",s,subjectdna)
    args=["makeblastdb","-dbtype","nucl" if subjectdna else "prot","-in",sf,"-out",tag,"-blastdb_version","4","-title",tag]
    if mask:
        setup("segmasker","-in",sf,"-parse_seqids","-outfmt","maskinfo_asn1_bin","-out","m.asnb")
        args+=["-parse_seqids","-mask_data","m.asnb"]
    setup(*args)
    return ["-db",tag,"-query",qf]

def table(filename,header):
    io=(out/filename).open("w",newline="",buffering=1)
    writer=csv.writer(io)
    writer.writerow(header.split())
    return writer
results=table("compat.csv","case mode ncbi_rc rc dev_equal raw_equal mapped_equal verdict file stdout stderr")
times=table("translated.csv","case mode rep position wall_s cpu_s rss_kib anon_kib maxgap_s samples rc dev_equal")
trace=table("stages.csv","case mode stage rows same_internals same_output object")
def execute(cmd,params):
    report=root/"report"
    report.unlink(missing_ok=True)
    peak=elapsed_gap=cnt=0
    settings={**env,**params}
    with tempfile.TemporaryFile() as bout,tempfile.TemporaryFile() as berr:
        t0=previous=time.monotonic()
        child=subprocess.Popen(cmd,cwd=root,env=settings,stdout=bout,stderr=berr)
        stat=Path("/proc")/str(child.pid)/"status"
        while True:
            tick=time.monotonic()
            try:
                observed=re.search(rb"(?m)^RssAnon:\s+([0-9]+)",stat.read_bytes())
                if observed:
                    peak=max(peak,int(observed[1]))
                    cnt+=1
                    elapsed_gap=max(elapsed_gap,tick-previous)
                    previous=tick
            except (FileNotFoundError,ProcessLookupError):pass
            pid,rc,u=os.wait4(child.pid,os.WNOHANG)
            if pid:break
            if tick-t0>90:child.kill()
            time.sleep(max(0,0.001-(time.monotonic()-tick)))
        finished=time.monotonic()
        child.returncode=os.waitstatus_to_exitcode(rc)
        metrics=(finished-t0,u.ru_utime+u.ru_stime,u.ru_maxrss,peak,max(finished-previous,elapsed_gap),cnt)
        bout.seek(0)
        berr.seek(0)
        return (child.returncode,report.read_bytes() if report.exists() else None,bout.read(),berr.read()),metrics

def first(expected,actual):
    for field,a,b in zip(("rc","file","stdout","stderr"),expected,actual):
        if a==b:continue
        if not isinstance(a,bytes) or not isinstance(b,bytes):return {"field":field}
        i=next(i for i,(x,y) in enumerate(zip_longest(a,b)) if x!=y)
        return {"field":field,"byte":i,"line":a[:i].count(b"\n")+1}
    return None

fail=[]
extended="6 qseqid sseqid score evalue bitscore qstart qend sstart send length gapopen gaps qseq sseq btop"
def test(task,title,fixture,flags=(),nt=4,fmt=extended,file=True,inspect=False,timed=False):
    prog=task if task in ("tblastn","blastx") else "blastp"
    ident=f"{task}-{title}-{nt}-"+("file" if file else "stdout")
    a=[*fixture,"-outfmt",fmt,"-num_threads",str(nt),*flags]
    if prog=="blastp":a+=["-task",task]
    if file:a+=["-out","report"]
    oracle,_=execute([prog,*a],{})
    note(case=ident,program=prog,args=a,oracle_status=oracle[0],data=list(map(put,oracle[1:])))
    normalized=(oracle[0],None if oracle[1] is None else losat_output_bytes(oracle[1]),losat_output_bytes(oracle[2]),losat_bytes(oracle[3]))
    if title!="invalid" and oracle[0]!=0:fail.append((ident,"NCBI",oracle[0]))
    if title=="invalid" and oracle[0]==0:fail.append((ident,"expected error"))
    cmds={m:[str((cfg.dev if m=="dev" else cfg.trial).resolve()),prog,*a] for m in modes}
    for m in modes:
        val,_=execute(cmds[m],modes[m])
        if m=="dev": ref=val
        status="new" if val!=ref else "raw" if val==oracle else "wording" if val==normalized else "existing"
        if val!=ref:fail.append((ident,m,"release"))
        results.writerow([ident,m,oracle[0],val[0],int(val==ref),int(val==oracle),int(val==normalized),status,*map(put,val[1:])])
        if status!="raw":note(case=ident,mode=m,raw=first(oracle,val),mapped=first(normalized,val),new=first(ref,val))
    if timed:
        if not ref[1]:fail.append((ident,"empty timing fixture"))
        for i in range(cfg.repeats):
            turn=lablist[i%len(modes):]+lablist[:i%len(modes)]
            if i%2:turn.reverse()
            for j,m in enumerate(turn):
                val,counters=execute(cmds[m],modes[m])
                times.writerow([ident,m,i+1,j+1,*counters,val[0],int(val==ref)])
                if val!=ref:fail.append((ident,m,i+1))
    if inspect and cfg.diag:
        baseline={}
        for m in modes:
            binary=cfg.diag_base if m=="dev" else cfg.diag
            val,_=execute([str(binary.resolve()),prog,*a],{**modes[m],"K26_HSP_TRACE":"1"})
            note(case=ident,mode=m,trace=put(val[3]))
            for step in ("candidate","pair","distinct","rank"):
                lines=[x for x in val[3].splitlines() if x.startswith(f"[K26] {step} ".encode())]
                if step in ("pair","distinct"):lines.sort()
                if m=="dev":baseline[step]=lines
                same=lines==baseline[step]
                trace.writerow([ident,m,step,len(lines),int(same),int(val[:3]==ref[:3]),put(b"\n".join(lines))])
                if not lines or not same or val[:3]!=ref[:3]:
                    fail.append((ident,m,step))
    print(ident,flush=True)

queries=[noise(n) for n in range(129,237,9)]
subjects=[x[:31]+"GT"+x[31:69]+x[72:] for x in queries]
subjects+=[subjects[1]]*5+[queries[3]+noise(58)+queries[3],noise(212)]
panel=fixture("p",queries+["A"*100,"MXBJZ"+queries[2],"I",noise(34)],subjects+["A"*95+queries[4]])
if not cfg.smoke:
    tiny=fixture("pep",[x[:16] for x in queries],[x[:16] for x in queries]+[noise(8)])
    empty=fixture("empty",["V"*24],["D"*47])
    protein=noise(65601)
    long=fixture("long",[protein],[protein[500:665],protein[-125:]])
    masked=fixture("mask",queries[:4],[queries[0]+"P"*96+queries[2],"P"*96,queries[1]],mask=True)
    desc=setup("blastdbcmd","-db","mask","-info")
    alg=re.search(r"(?im)^\s*(\d+)\s+\S*seg\S*",desc)
    if not alg:raise ValueError(desc)
for task in ("blastp","blastp-fast","blastp-short"):
    for nt in (1,4):
        test(task,"trace",panel,["-comp_based_stats","2"],nt=nt,inspect=True)
    if cfg.smoke:continue
    sample=tiny if task=="blastp-short" else panel
    for nt,file,fmt in product((1,4),(True,False),(extended,"6","7","0","1")):
        test(task,"out"+("ext" if fmt==extended else fmt),sample,nt=nt,fmt=fmt,file=file)
    for key,v in (("comp_based_stats","0 1 2 3 D F T"),("seg","yes no"),
                  ("matrix","BLOSUM50 BLOSUM80 PAM30 PAM70"),("max_target_seqs","1 5 6 7"),
                  ("max_hsps","1 2")):
        for opt in v.split():test(task,key+opt,panel,["-"+key,opt])
    for kind in ("hard","soft"):test(task,kind,masked,["-db_"+kind+"_mask",alg[1]])
    test(task,"empty",empty)
    test(task,"invalid",sample,["-max_target_seqs","0"])
    test(task,"sw",sample,["-use_sw_tback"])
    if task!="blastp-short":test(task,"long",long)
if not cfg.smoke:
    more=[noise(230+i%54) for i in range(96)]
    for prog in ("blastx","tblastn"):
        dna=prog=="blastx"
        pair=fixture(prog,queries,subjects,dna,not dna)
        batch=fixture(prog+"b",more,[v[:108]+"RE"+v[109:] for v in more]+[noise(288) for _ in range(125)],dna,not dna)
        for nt in (1,4):
            test(prog,"batch",batch,nt=nt,fmt="6",timed=False)
            for fmt,file in product((extended,"6"),(True,False)):
                test(prog,"ext" if fmt==extended else "6",pair,nt=nt,fmt=fmt,file=file)
note(failures=fail)
print("FAILURES",fail)
if fail:raise SystemExit(1)
