#!/usr/bin/env python3
"""Acquire public protein FASTA files, validate both digests, and tabulate samples.
python3 proteomes.py --out ./inputs [--download] [--fasta ./LOSAT/tests/fasta]
"""
import argparse, csv, hashlib, json, math, statistics, urllib.request, re, time
from pathlib import Path
from collections import Counter

manifest = [
    {
        "name": "kl.faa",
        "organism": "Kluyveromyces_lactis_NRRL_Y-1140",
        "repo": "JLSteenwyk/orthofisher",
        "commit": "3505b7216825a467944e5258ff47472870596a98",
        "path": "docs/data/gal_tutorial/Kluyveromyces_lactis_NRRL_Y-1140.faa",
        "blob": "80ba68db862f0453d1df72460e4510e3dbd3fc2e",
        "sha256": "ca651010be0bc5aabe8e1c87dfeac84135262bf57c220395fb366f17ac113425",
        "url": "https://raw.githubusercontent.com/JLSteenwyk/orthofisher/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Kluyveromyces_lactis_NRRL_Y-1140.faa",
        "display": "https://github.com/JLSteenwyk/orthofisher/blob/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Kluyveromyces_lactis_NRRL_Y-1140.faa"
    },
    {
        "name": "sc.faa",
        "organism": "Saccharomyces_cerevisiae_S288C",
        "repo": "JLSteenwyk/orthofisher",
        "commit": "3505b7216825a467944e5258ff47472870596a98",
        "path": "docs/data/gal_tutorial/Saccharomyces_cerevisiae_S288C.faa",
        "blob": "f8e3f967afec4c46f744f5d9d3a67a8ecc7acbbc",
        "sha256": "e6760577cd25c00130966dfd6dbe96a5d12a906c65cadcbf51b747749649e42a",
        "url": "https://raw.githubusercontent.com/JLSteenwyk/orthofisher/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Saccharomyces_cerevisiae_S288C.faa",
        "display": "https://github.com/JLSteenwyk/orthofisher/blob/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Saccharomyces_cerevisiae_S288C.faa"
    },
    {
        "name": "yl.faa",
        "organism": "Yarrowia_lipolytica_DSM3286",
        "repo": "JLSteenwyk/orthofisher",
        "commit": "3505b7216825a467944e5258ff47472870596a98",
        "path": "docs/data/gal_tutorial/Yarrowia_lipolytica_DSM3286.faa",
        "blob": "f4260f3622ee5388e280c85c32c3e15a7ffa6a8a",
        "sha256": "ad998c4fb0fdd7f3eb75295875415e499a45e7d1454dc4cca71ca2b3852f8637",
        "url": "https://raw.githubusercontent.com/JLSteenwyk/orthofisher/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Yarrowia_lipolytica_DSM3286.faa",
        "display": "https://github.com/JLSteenwyk/orthofisher/blob/3505b7216825a467944e5258ff47472870596a98/docs/data/gal_tutorial/Yarrowia_lipolytica_DSM3286.faa"
    },
    {
        "name": "ec.faa",
        "organism": "Escherichia_coli_K12_MG1655",
        "repo": "cdanielmachado/carveme",
        "commit": "5b25ce504de41060fb5dbaf4c87e13627c650632",
        "path": "carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa",
        "blob": "5aba877abdd254349608abf17578bec342844faf",
        "sha256": "295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f",
        "url": "https://raw.githubusercontent.com/cdanielmachado/carveme/5b25ce504de41060fb5dbaf4c87e13627c650632/carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa",
        "display": "https://github.com/cdanielmachado/carveme/blob/5b25ce504de41060fb5dbaf4c87e13627c650632/carveme/data/benchmark/fasta/Ecoli_K12_MG1655.faa"
    }
]

def acquire(folder,download):
    for m in manifest:
        dst = folder / m["name"]
        if not dst.exists() and not download:
            raise SystemExit("Missing " + str(dst) + " (supply FASTA or run with --download)")
        if dst.exists():
            data = dst.read_bytes()
        else:
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(m["url"], timeout=120) as r: data=r.read()
                    break
                except OSError:
                    if attempt==3: raise
                    time.sleep(2**attempt)
        blob = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\x00" + data).hexdigest()
        if blob != m["blob"] or hashlib.sha256(data).hexdigest() != m["sha256"]:
            raise ValueError("Digest mismatch: " + str(dst))
        if not dst.exists(): dst.write_bytes(data)
    (folder/"sources.json").write_text(json.dumps(manifest, indent=2)+"\n")

def records(data):
    if data[:1]!=b">": raise ValueError("Header missing")
    cuts=[m.start() for m in re.finditer(b"^>", data, re.M)]+[len(data)]
    for start,end in zip(cuts,cuts[1:]):
        raw=data[start:end]
        header,seq=raw[1:].split(b"\n",1)
        seq=b"".join(seq.split()).upper()
        yield header.split()[0], seq, raw

def read(path):
    raw=path.read_bytes()
    ids,seqs,blocks=zip(*records(raw))
    lengths=sorted(map(len,seqs))
    n=len(seqs)
    counts=Counter(seqs)
    m=dict(file=path.name, sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),n=n,aa=sum(lengths),
           min=lengths[0],p05=lengths[math.ceil(.05*n)-1],q25=lengths[math.ceil(.25*n)-1],
           median=statistics.median(lengths),q75=lengths[math.ceil(.75*n)-1],
           p95=lengths[math.ceil(.95*n)-1],max=lengths[-1],le30=sum(x<=30 for x in lengths),
           le50=sum(x<=50 for x in lengths),gt1000=sum(x>1000 for x in lengths),unique_seqs=len(counts),excess_copies=n-len(counts),
           duplicate_pct=round(100*(n-len(counts))/n,6),records_in_repeated_classes=sum(c for c in counts.values() if c>1),
           excess_ids=n-len(set(ids)),alphabet=bytes(sorted(set(b"".join(seqs)))).decode())
    return ids,seqs,blocks,m

def pair(name,q,d):
    qi,qs,_,qm=q
    di,ds,_,dm=d
    qcount,dcount=Counter(qs),Counter(ds)
    shared_ids=set(qi).intersection(di)
    shared_seqs=set(qcount).intersection(dcount)
    return dict(pair=name,query=qm["file"],db=dm["file"],q_records=len(qs),db_records=len(ds),
                unique_id_overlap=len(shared_ids),distinct_exact_sequences=len(shared_seqs),
                exact_query_records=sum(qcount[k] for k in shared_seqs),
                exact_db_records=sum(dcount[k] for k in shared_seqs),
                exact_pairs=sum(qcount[k]*dcount[k] for k in shared_seqs),
                distinct_id_seq_overlap=len(set(zip(qi,qs))&set(zip(di,ds))))

def csvout(path,rows):
    with path.open("w",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,default=Path("."))
    p.add_argument("--download",action="store_true")
    p.add_argument("--fasta",type=Path)
    a=p.parse_args()
    out=a.out; out.mkdir(parents=True,exist_ok=True)
    acquire(out,a.download)
    files={x["name"].split(".")[0]:read(out/x["name"]) for x in manifest}
    def subset(keys,k2,condition):
        path=out/(k2+".faa")
        blocks=[raw for k in keys for i,(s,raw) in enumerate(zip(files[k][1],files[k][2])) if condition(i,s)]
        if any(not b.endswith(b"\n") for b in blocks[:-1]): raise ValueError("Missing newline between records")
        path.write_bytes(b"".join(blocks))
        files[k2]=read(path)
        assert files[k2][2]==tuple(blocks)
    subset(["ec"],"ec30",lambda i,s:len(s)<=30)
    subset(["kl","sc","yl","ec"],"short",lambda i,s:len(s)<=50)
    pairs=[("close","kl","sc"),("distant","ec","yl"),("ec30","ec30","yl")]
    for i in ("kl","ec"):
        subset([i],i+"odd",lambda k,s:k%2==0)
        pairs.append(("odd-"+i,i+"odd","sc" if i=="kl" else "yl"))
    if a.fasta:
        for k in ["AP027078","AP027131","AP027132","AP027133","NZ_CP006932"]:
            files[k]=read(a.fasta/(k+".faa"))
        pairs.extend([("tune","AP027078","AP027131"),("small","AP027132","AP027133"),("small2","NZ_CP006932","AP027133"),("short","short","NZ_CP006932")])
    csvout(out/"input_stats.csv",[x[3] for x in files.values()])
    csvout(out/"pair_stats.csv",[pair(name,files[q],files[d]) for name,q,d in pairs])
if __name__=="__main__":main()
