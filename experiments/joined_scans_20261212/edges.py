"""Untimed differential checks on alternate inputs; run separately from benchmarks."""
from pathlib import Path
import json
import random
import subprocess

from inputs import AA, DNA, encode, write, checksum

def generate(d):
    rng=random.Random(20715)
    def sequence(alphabet, n):
        return bytes(rng.choices(alphabet, k=n))
    meta={}
    # Include both sides of page boundaries, a non-full last page and duplicate hits.
    aa=[sequence(AA, 70+(i*17)%180) for i in range(1065)]
    for i in (31,32,511,512,1023,1024):
        aa[i]=aa[4]
    nt=[sequence(DNA, 120+(i*13)%459) for i in range(1100)]
    nt[127]=nt[128]=nt[1024]=nt[0]
    write(d,'ref','ref',aa,'prot',meta)
    write(d,'translated','tref',(encode(s) for s in aa),'nucl',meta)
    write(d,'direct','nref',nt,'nucl',meta)
    def mixed(s,sym,i):
        return s if i%3 else s[:16]+sym+s[16+len(sym):]
    query=[mixed(s,b'X',i) for i,s in enumerate(aa[:570])]
    dna=[mixed(s,b'NNR',i) for i,s in enumerate(nt[:181])]
    write(d,'aa','qa',query,None,meta)
    def strands():
        for i,s in enumerate(aa[:36]):
            seq=mixed(encode(s), b'NNN',i)
            yield seq if i%2==0 else seq.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
    write(d,'x','qx',strands(),None,meta)
    write(d,'peptides','pep',(s[:13+i%13] for i,s in enumerate(query[:110])),None,meta)
    write(d,'short','nqs',(s[:18+i%12] for i,s in enumerate(dna)),None,meta)
    write(d,'dna','nq',dna,None,meta)
    write(d,'iter','it',query[:20],None,meta)
    varied = [s if i%4 else sequence(AA, len(s)) for i,s in enumerate(query[:37])]
    write(d,'unequal','more',varied,None,meta)
    return meta

def main():
    d=Path('edge_data').resolve()
    d.mkdir()
    dest=Path('evidence').resolve()
    dest.mkdir(exist_ok=True)
    meta=generate(d)
    (dest/'edge-inputs.json').write_text(json.dumps(meta,indent=2))
    cases={
        'dc':'blastn -task dc-megablast -query dna.fa -db direct',
        'rm':'blastn -task rmblastn -query dna.fa -db direct',
        'n':'blastn -task blastn -query dna.fa -db direct',
        'm':'blastn -task megablast -query dna.fa -db direct',
        's':'blastn -task blastn-short -query short.fa -db direct',
        's6':'blastn -task blastn-short -word_size 6 -query short.fa -db direct',
        's8':'blastn -task blastn-short -word_size 8 -query short.fa -db direct',
        's_custom':'blastn -task blastn-short -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -query short.fa -db direct',
        'ps':'blastp -task blastp-short -query peptides.fa -db ref',
        'xf':'blastx -task blastx-fast -query x.fa -db ref',
        'xf_minus':'blastx -task blastx-fast -strand minus -query x.fa -db ref',
        'tn':'tblastn -query aa.fa -db translated',
        'tf':'tblastn -task tblastn-fast -query aa.fa -db translated',
        'tx':'tblastx -query x.fa -db translated',
        'tx_plus':'tblastx -strand plus -query x.fa -db translated',
        'joined':'psiblast -num_iterations 3 -query unequal.fa -db ref',
        'joined4':'psiblast -num_iterations 4 -query unequal.fa -db ref -comp_based_stats 0',
        'psi':'psiblast -num_iterations 3 -query iter.fa -db ref',
    }
    data=[]
    for name,cmd in cases.items():
        flags=cmd.split()+['-outfmt','6 qseqid sseqid qstart qend sstart send score evalue bitscore frames btop','-evalue','0.001']
        if name.startswith('joined'):
            flags[flags.index('-outfmt')+1]='6'
        rec={'case':name,'args':flags,'arms':{}}
        files={}
        for arm,exe,n in [('N',None,1),('D','dev-losat',4),('L','losat',4),('S','losat',1)]:
            out=d/(name+'-'+arm+'.txt')
            files[arm]=out
            args=([str(Path('bin').resolve()/exe)] if exe else [])+flags+['-num_threads',str(n)]
            with out.open('wb') as f:
                run=subprocess.run(args,cwd=d,stdout=f,stderr=subprocess.PIPE,timeout=120)
            rec['arms'][arm]={'exit':run.returncode,'rows':len(out.read_bytes().splitlines()),'sha':checksum(out)}
            if run.returncode:
                rec['arms'][arm]['err']=run.stderr.decode(errors='replace')[:500]
        r=rec['arms']
        rec['parity']=all(a['exit']==0 and a['sha']==r['N']['sha'] for a in r.values())
        rec['dev_same']=r['D']['exit']==r['L']['exit']==0 and r['D']['sha']==r['L']['sha']
        print('EDGE',json.dumps(rec),flush=True)
        data.append(rec)
        if not rec['parity']:
            for arm in 'DLS':
                if r[arm]['sha']!=r['N']['sha']:
                    a=files['N'].read_bytes().splitlines()
                    b=files[arm].read_bytes().splitlines()
                    pos=next((i for i in range(min(len(a),len(b))) if a[i]!=b[i]),min(len(a),len(b)))
                    print('FIRST',name,arm,pos+1,a[pos:pos+1],b[pos:pos+1],flush=True)
    (dest/'edge-results.json').write_text(json.dumps(data,indent=2))
    if not all(r['dev_same'] for r in data):
        raise SystemExit('Candidate and dev differ on an edge input')
if __name__=='__main__':
    main()
