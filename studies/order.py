"""Independent lookup-count model for the LOSAT standard BLASTP experiment.

Run from a checkout with studies/inputs.py, LOSAT/src/utils/matrix.rs,
LOSAT/tests/fasta, and (optionally) evidence/local_early/*.stderr.
Pass --previous DIR to check against the previous C++ experiment's
prepare.py and results.csv. Uses small NumPy score arrays and one thread.

Order follows LOSAT/src/algorithm/tblastx/lookup/x_lut_direct.rs:
ascending NCBIstdaa source word, then original concatenated offsets.
No search or query reordering is performed. Model weights are measured
numbers of DB word occurrences (boundaries respected), not time.
full    : each (target, 32-group, local position) once
source  : full, partitioned by exact source word
within  : source, additionally split at each interruption in source chain
fold    : actual consecutive ascending runs; may bridge source boundaries
flat    : original individual hits
Decomposition: fold - full = (within - source) + (source - full)
                             - (within - fold).
When the source changes at a run boundary but merging remains possible,
the last term credits that to the different-source component.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import argparse
import ast
import csv
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import re
import numpy as np
import inputs as I

# Include every NCBIstdaa subject symbol except gap, whose score is INT16_MIN.
DB = "ABCDEFGHIKLMNPQRSTVWXYZU*OJ"
PACK = I.ALPHABET + "BJZX*"
ENC = {a: i for i, a in enumerate(DB)}
D = len(DB)
M = D**3
KINDS = ("flat", "full", "source", "within", "fold")


def load(previous):
    text = (I.FOLDER.parents[1] / "src/utils/matrix.rs").read_text()
    array = text.split("pub const BLOSUM62: ")[1].split(" = [")[1].split("];")[0]
    scores = np.asarray(list(map(int,re.findall(r"-?\d+",re.sub(r"/\*.*?\*/", "", array)))),
                        dtype="i2").reshape(25,25)
    if previous:
        old = (previous/"prepare.py").read_text().split("b=np.array(")[1].split(",dtype=")[0]
        old = np.array(ast.literal_eval(old))
        assert np.array_equal(scores[:20,:20],old)
        scores[:20,:20] = old
    idx = [PACK.index(c) for c in DB.replace("U","C").replace("O","X")]
    score = scores[np.ix_(idx,idx)]
    freq = [0]*M
    for p in I.proteins():
        a = [ENC[c] for c in p]
        for x,y,z in zip(a,a[1:],a[2:]):
            freq[(x*D+y)*D+z] += 1
    assert sum(freq)==967808
    standard = [int(x in I.ALPHABET and y in I.ALPHABET and z in I.ALPHABET)
                for x in DB for y in DB for z in DB]
    return score, freq, standard


@lru_cache(None)
def neighbors(src):
    x,y,z=src
    return np.flatnonzero(score[x,:,None,None]+score[y,None,:,None]+score[z,None,None,:] >= 11).tolist()


def analyze(panel, group, n):
    chains = defaultdict(list)
    for j,q in enumerate(I.queries(panel,n,300,group)):
        a = [ENC[c] for c in q]
        for u,word in enumerate(zip(a,a[1:],a[2:])):
            # base is a unique pair (group, local position), lane in 0..31
            chains[word].append(((j//32)*300+u,j%32))
    cells = [set() for _ in range(M)]
    last = [(-1,-1)]*M
    flat,source,within,fold=([0]*M for _ in range(4))
    for src, chain in sorted(chains.items()):
        bases = {base for base,lane in chain}
        runs = 1+sum(b1!=b2 or i1>=i2 for (b1,i1),(b2,i2) in zip(chain,chain[1:]))
        first_base,first_lane=chain[0]
        for key in neighbors(src):
            cells[key].update(bases)
            flat[key] += len(chain)
            source[key] += len(bases)
            within[key] += runs
            prev_base,prev_lane=last[key]
            fold[key] += runs - int(prev_base==first_base and prev_lane<first_lane)
            last[key]=chain[-1]
    out = dict(panel=panel, group=group, n=n, exact_words=len(chains))
    for name, counts in zip(KINDS,[flat,list(map(len,cells)),source,within,fold]):
        out[name+"_visits"] = sum(f*c for f,c in zip(freq,counts))
        out[name+"_rows20"] = sum(v*c for v,c in zip(standard,counts))
        out[name+"_rows_all"] = sum(counts)
        out[name+"_ratio"] = out["flat_visits"]/out[name+"_visits"]
    flat,full,source,within,fold=[out[k+"_visits"] for k in KINDS]
    assert full <= source <= within <= flat and full <= fold <= within
    out.update(extra=fold-full, repeated_positions=within-source,
               different_words_gross=source-full, boundary_credit=within-fold,
               different_words_net=source-full-(within-fold))
    if fold!=full:
        out.update(repeat_fraction=out["repeated_positions"]/(fold-full),
                   different_fraction=out["different_words_net"]/(fold-full))
    out["previous_checked"]=out["rust_checked"]=False
    if (panel,group,n) in old:
        ref=old[panel,group,n]
        actual=[out["flat_rows20"],out["full_rows20"],flat,full]
        expected=[int(ref[k]) for k in ("flat_rows","mask_rows","flat_visits","mask_visits")]
        assert actual==expected,(panel,group,n,actual,expected)
        out["previous_checked"]=True
    path=Path(f"evidence/local_early/{panel}_{n}_force.stderr")
    if group==0 and path.exists():
        stderr=path.read_text()
        actual=[out["fold_rows_all"],fold,flat]
        expected=[int(re.search(r"TH shared n=\d+ rows=(\d+)",stderr)[1]),
                  *map(int,re.search(r"THSTAT .*?rows=(\d+) visits=(\d+)",stderr).groups())]
        assert actual==expected,(panel,group,n,actual,expected)
        out["rust_checked"]=True
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",type=Path)
    parser.add_argument("--out",type=Path,default=Path("evidence/order.csv"))
    args=parser.parse_args()
    score,freq,standard=load(args.previous)
    old={}
    if args.previous:
        with (args.previous/"results.csv").open() as f:
            for r in csv.DictReader(f):
                old[r["panel"],int(r["batch"]),int(r["lanes"])]=r
    jobs=[(p,g,32) for p in I.ORIGINAL for g in range(4)]
    jobs += [(p,0,32) for p in ("near","diverse","ultra","dup","sorted","mixed")]
    jobs += [(p,0,128) for p in ("near","sorted","mixed","real","real_unsorted")]
    rows=[analyze(*job) for job in jobs]
    with args.out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("checked",sum(r["previous_checked"] for r in rows),"historical rows and",
          sum(r["rust_checked"] for r in rows),"Rust stderr files")
    for panel,n in dict.fromkeys((p,n) for p,g,n in jobs):
        sub=[r for r in rows if (r["panel"],r["n"])==(panel,n)]
        total=lambda k: sum(r[k] for r in sub)
        print(panel,n,"ratios full/source/fold",*[round(total("flat_visits")/total(k+"_visits"),4)
              for k in ("full","source","fold")],"extra",total("extra"),
              "repeat %",round(100*total("repeated_positions")/max(1,total("extra")),3),
              "different net %",round(100*total("different_words_net")/max(1,total("extra")),3))
