"""Use only these synthetic or public data. One matrix row is one runner."""
from common import *
import csv
import hashlib
here=Path(__file__).parent
RESULTS.mkdir(exist_ok=True)
def digest(b):
    return hashlib.sha256(b).hexdigest() if b is not None else "absent"
def data(p):
    return p.read_bytes() if p.exists() else None
def record(name,row):
    with (RESULTS/(name+".jsonl")).open("a") as f:
        print(json.dumps(row,separators=(",",":")),file=f)
def delta(label,row,ref):
    for k in ref:
        x,y=row[k],ref[k]
        if x==y: continue
        if k=="rc" or x is None or y is None:
            return [label,k,str(x)[:48],str(y)[:48]]
        pos=next((i for i,(a,b) in enumerate(zip(x,y)) if a!=b), min(len(x),len(y)))
        return [label,k,pos,x[:pos].count(b'\n')+1,str(x[pos:pos+130]),str(y[pos:pos+130])]
def run(case,parsed,surface,version=4,diag=False):
    casekey=case+'-'+str(parsed)+'-'+surface+'-'+str(version)
    fast=case in ("fast","swiss")
    task="blastp-fast" if fast else "blastp"
    with tempfile.TemporaryDirectory(dir=".") as td:
        root=Path(td)
        db,query,info=prepare(case,root,parsed,version)
        info.update(id=casekey,parsed=parsed,version=version,case=case,task=task,threads=4)
        hashes=json.loads((here/"hashes.json").read_text())
        if case in hashes: assert [info["db_fasta_sha"],info["query_sha"]]==hashes[case]
        mode=surface if surface in ("run","collect","batches","typed") else "cli"
        arms=[(k,mode,'base') for k in "ABCD"]
        if surface=="sparse":
            arms=[(k,"cli","base") for k in "ABCDE"]+[("C","cli","10000"),("C","cli","repeat")]
        if surface in ("bal","balapi"):
            m="run" if surface=="balapi" else "cli"
            arms=[("C",m,n) for n in ("base","repeat")]+[("E",m,n) for n in ("mid","wide")]
        if surface in ("match","matchapi","matcha","matchp"):
            m='run' if surface=='matchapi' else 'cli'
            key='A' if surface=='matcha' else 'C'
            test='B' if surface=='matcha' else 'E'
            arms=[(key,m,n) for n in ('base','10000','20000')]+[(test,m,'base')]
            if case=='high':arms+=[('C',m,'repeat'),('E',m,'adapt')]
            if surface=='matchp':arms=[('C',m,n) for n in ('base','30000','repeat')]+[('E',m,'base')]
        if surface.startswith("guard"):
            m='run' if surface=='guardapi' else 'cli'
            arms=[(k,m,'base') for k in 'ACE']
            if case in ('compare','high','step4'):
                arms+=[('D',m,'base'),('C',m,'20000'),('E',m,'wide'),('C',m,'repeat')]
        if surface=="consume":
            arms=[("A",m,"base") for m in ("run","collect","typed","batches")]
        if surface=="settings":
            key="C" if parsed else "A"
            arms=[(key,"cli",n) for n in ("base","20000","32000")]+[("D" if parsed else "B","cli","wide")]
        if surface=="controls":
            arms += [(k,mode,n) for k in "AC" for n in ('20000','32000','0')]
            arms += [(k,mode,n) for k in "BD" for n in ('wide','adapt','off')]
            arms += [('A',mode,'repeat'),('C',mode,'repeat')]
        if surface=="api":
            arms=[(k,m,'base') for k in "AC" for m in ('run','collect','typed','batches')]+[('B','run','base'),('D','run','base')]
        if surface=="extra":
            arms=[(k,'run','base') for k in 'ACD']+[('A',m,'base') for m in ('collect','typed','batches')]
        if surface=="tune":
            arms=[('C','cli',n) for n in ('base','20000','32000','repeat')]+[('D','cli',n) for n in ('base','wide','mid','adapt')]
        if surface=="alt":
            arms=[(k,'cli',n) for k,n in [('A','base'),('C','base'),('D','wide'),('D','mid')]]
        if surface=="ablate":
            arms=[(k,'cli',n) for k,n in [('A','base'),('A','32000'),('C','base'),('C','20000'),('C','32000'),('D','wide'),('D','base'),('D','adapt')]]
        if diag:
            arms=[(sys.argv[2],m,n) for m,n in [('cli','base'),('run','base'),('collect','base'),('batches','base'),('cli','20000'),('cli','32000'),('cli','0'),('cli','wide'),('cli','adapt')]]
        if diag and surface=="exact":
            arms=[(sys.argv[2],m,n) for m in ("cli","run") for n in ("base","10000","20000","30000","32000")]
        if diag and surface=="main": arms=[(sys.argv[2],m,"base") for m in ("cli","run")]
        out=root/"out"
        err=root/"err"
        stdout=Path('child.stdout')
        args=['-db',str(db),'-query',str(query),'-num_threads','4','-outfmt','6','-out',str(out)]
        if surface=="sparse": args+=["-evalue","1e-10"]
        if fast: args+=['-task',task]
        info["command"]=["blastp",*args]
        if not diag:
            subprocess.run(["cc","-O2","-x","c","-","-o",str(root/"waiter")],input=LAUNCH,text=True,check=True)
            nc=subprocess.run(info["command"],capture_output=True,check=True)
            oracle=dict(rc=nc.returncode,stdout=nc.stdout,stderr=nc.stderr,file=data(out))
            info.update(ncbi_sha=digest(oracle["file"]),ncbi_err=digest(nc.stderr),ncbi_stdout=digest(nc.stdout))
        record("inputs",info)
        refs={}
        def iteration(k,m,n,rep):
            env={**os.environ,"SPLIT_TASK":task}
            if n.isdigit(): env["LOSAT_X_BPQBLOCK"]=n
            if n=="off": env["LOSAT_BPS_Q"]="0"
            if n=="wide": env["LOSAT_BPS_Q"]="1024"
            if n=="mid": env["LOSAT_BPS_Q"]="768"
            if n=="adapt": env["LOSAT_BPS_ADAPT"]="1"
            cmd=([f"bin/{k}","blastp",*args] if m=="cli" else [f"bin/{k}-api",m,str(query),str(db),str(out),"4"])
            out.unlink(missing_ok=True)
            stdout.unlink(missing_ok=True)
            row=dict(case=case,parsed=parsed,version=version,group=surface,k=k,mode=m,setting=n,rep=rep)
            if diag:
                from diagsum import counts
                r=subprocess.run(cmd,capture_output=True,env=env)
                record("diag",{**row,"rc":r.returncode,"file":digest(data(out)),**counts(r.stderr)})
                return
            stats=measure(cmd,env,err)
            values=dict(rc=stats["rc"],stdout=data(stdout),stderr=data(err),file=data(out))
            body=values["file"]
            kind="typed" if m in ("typed","batches") else 'text'
            comparisons=[]
            for label,ref in [('ncbi',oracle if kind=='text' else None),('dev',refs.get(('A',kind))),('pr',refs.get(('C',kind)))]:
                if ref is None: continue
                diff=delta(label,values,ref)
                row[label]=int(not diff)
                if diff:comparisons.append(diff)
            if k in 'AC' and n=='base' and (k,kind) not in refs:
                refs[k,kind]=values
            row.update(stats,bytes=len(body or b''),lines=body.count(b'\n') if body and kind=='text' else 0,sha=digest(body),stderr=digest(values["stderr"]),stdout=digest(values["stdout"]))
            if comparisons: record("differences",dict(**row,diffs=comparisons))
            record("trials",row)
            print(casekey,k,m,n,rep,round(stats["wall_s"],3),stats["rss_kib"],stats["anon_kib"],stats['rc'],len(comparisons),flush=True)
        for rep in ([-1] if diag else [-1,1,2,3]):
            order=arms[:]
            if rep==1: order.reverse()
            if rep==2: order=arms[len(arms)//2:]+arms[:len(arms)//2]
            if rep==3: order=arms[1::2][::-1]+arms[::2]
            for a in order:iteration(*a,rep)
        stdout.unlink(missing_ok=True)
if __name__=="__main__":
    cpus=sorted(os.sched_getaffinity(0))[:4]
    os.sched_setaffinity(0,cpus)
    print("CPUs",len(cpus))
    assert len(cpus)==4
    if sys.argv[1]=="exact":
        CASES['tenK']=(50000,10000,(30,))
        CASES['f4k']=(50000,4096,(30,))
        CASES['longer']=(50000,1000,(240,))
        for c in ['tenK','f4k','longer']:
            for parsed in [0,1]: run(c,parsed,'exact',4,True)
    elif sys.argv[1]=="diag":
        CASES["fast"]=(150000,1100,(140,))
        CASES["compare"]=(150000,4096,(30,))
        for c in ["compare","high","fast","proteinSmall","tiny"]:
            CASES['proteinSmall']=(200000,1000,(240,))
            for parsed in [0,1]:
                run(c,parsed,"diag",4,True)
        for c in ["many","both","protein"]:
            for parsed in [0,1]: run(c,parsed,"main",4,True)
    else:
        for entry in sys.argv[1].split("+"):
            c,p,m,*vs=entry.split("-")
            run(c,int(p),m,int(vs[0]) if vs else 4)
