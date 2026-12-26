"""Compare the untouched base CLI, feature build CLI and official BLAST+.
Use the repository's version and diagnostic mapping, retain literal checks too.
"""
from pathlib import Path
import sys, csv, hashlib, subprocess, os, tempfile
from bench import prepare, sha256

def main():
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"LOSAT"/"tests"))
    from losat_wording import losat_output_bytes
    before,after,blastp,results=[Path(p).resolve() for p in sys.argv[1:]]
    results.mkdir(exist_ok=True,parents=True)
    os.environ.update(BLAST_USAGE_REPORT="false",NCBI_DONT_USE_NCBIRC="1",NCBI_DONT_USE_LOCAL_CONFIG="1",MALLOC_ARENA_MAX="2",RUST_MIN_STACK="8388608")
    with (results/"oracle.csv").open("w") as out:
        wr=csv.writer(out)
        wr.writerow(["scenario","fmt","scope","stream","base_trial_equal","literal_ncbi","mapped_ncbi","base_sha","trial_sha","ncbi_sha","mapped_sha","bytes","hsps_or_rows","db_source_sha","query_sha"])
        for tag in ("smoke","tie","low","dup","real","dense","mix","sparse"):
            with tempfile.TemporaryDirectory() as tmp:
                root=Path(tmp)
                db,q,inp=prepare(before,root,tag)
                subprocess.run([blastp.with_name("makeblastdb"),"-in","db.faa","-out","oracle","-dbtype","prot","-blastdb_version","4"],cwd=root,check=True,stdout=subprocess.DEVNULL)
                sample=q.read_bytes().splitlines(keepends=True)
                for scope,k in (("single",2),("batch",16)):
                    q.write_bytes(b"".join(sample[:k]))
                    for fmt in ("6","7","0","6 qseqid sseqid score bitscore evalue qseq sseq qstart qend sstart send"):
                        args=["-query",q.name,"-db","oracle","-num_threads","4","-outfmt",fmt]
                        if tag=="tie":
                            args+=["-max_target_seqs","5"] if fmt!="0" else ["-num_descriptions","5","-num_alignments","5"]
                        calls=[subprocess.run(cmd+args,cwd=root,capture_output=True,check=True,timeout=60) for cmd in ([before,"blastp"],[after,"blastp"],[blastp])]
                        for stream in ("stdout","stderr"):
                            x,y,z=[getattr(p,stream) for p in calls]
                            zz=losat_output_bytes(z)
                            wr.writerow([tag,fmt,scope,stream,x==y,z==y,zz==y,*[hashlib.sha256(b).hexdigest() for b in (x,y,z,zz)],len(y),y.count(b"\n"),inp["db_sha256"],sha256(q)])
                            if x!=y or zz!=y:
                                key=f"{tag}_{scope}_{fmt.split()[0]}{'ext' if len(fmt)>1 else ''}_{stream}"
                                for kind,b in zip(["base","trial","ncbi","mapped"],(x,y,z,zz)):
                                    (results/(key+"."+kind)).write_bytes(b)
if __name__=="__main__":
    main()
