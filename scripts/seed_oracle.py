"""Direct CLI comparison with a pinned NCBI executable on independent inputs."""
from seed_bench import independent, digest, RESULTS, Path, time, sp, sys, TUNE_SEED, EVAL_SEED, json, os, settings
def one(target,nq,seed,name,variants,threads):
    d=Path("oracle")/name
    d.mkdir(parents=True,exist_ok=True)
    f=RESULTS/('oracle-'+name+'.jsonl')
    with f.open('w') as out:
        def emit(typ,**row):
            s=json.dumps(dict(kind=typ,**row),separators=(',',':'))
            print(s,flush=True);print(s,file=out,flush=True)
        env={k:v for k,v in os.environ.items() if not k.startswith("LOSAT_")}
        env.update(BLAST_USAGE_REPORT="false",NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1")
        version=sp.check_output(["blastp","-version"],env=env).decode()
        assert version.startswith("blastp: 2.17.0+")
        emit("input",version=version,**independent(d,"short",target,nq,seed))
        db=str(d/"prot")
        cmd=["makeblastdb","-dbtype","prot","-in",str(d/"db.fa"),"-out",db,"-blastdb_version","4"]
        start=time.monotonic()
        sp.run(cmd,env=env,check=True,stdout=sp.DEVNULL)
        emit("build",cmd=cmd,elapsed=time.monotonic()-start)
        ref=None
        for mode in variants:
            cmd=(["blastp"] if mode=="ncbi" else ["bin/base" if mode=="dev" else "bin/trial","blastp"])+["-query",str(d/"q.fa"),"-db",db,"-outfmt","6","-num_threads",str(threads),"-out",str(d/"out")]
            opt=settings(mode,96) if mode!="ncbi" else {}
            (d/"out").unlink(missing_ok=True)
            r=sp.run(cmd,env={**env,**opt},capture_output=True)
            data=(d/"out").read_bytes() if (d/"out").exists() else None
            rc=r.returncode
            val=(data,r.stdout,r.stderr,rc)
            if ref is None:ref=val
            emit("compare",mode=mode,rc=rc,cmd=cmd,options=opt,sha=digest(data or b""),rows=(data or b"").count(b"\n"),stdout=digest(r.stdout),stderr=digest(r.stderr),equal=val==ref)
            for label,p in (("tsv",data),("stdout",r.stdout),("stderr",r.stderr)):
                if p is not None and (mode=="ncbi" or val!=ref):
                    import gzip
                    (RESULTS/(f"oracle-{name}-{mode}.{label}.gz")).write_bytes(gzip.compress(p,mtime=0))
            assert rc == 0
if __name__=="__main__":
    RESULTS.mkdir(exist_ok=True)
    one(int(sys.argv[1]),2000,TUNE_SEED if int(sys.argv[1])==400000 else EVAL_SEED,sys.argv[2],sys.argv[3:] or ["ncbi","dev","off","ctl50","ctl100","t100","d100","f100"],4)
