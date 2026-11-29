#!/usr/bin/env python3
"""Compare isolated-hit removal using unchanged official C consumer functions.

This is a finite theorem/adapter check, not a Rust execution or full BLAST gate.
The independently archived public NCBI source revision is af393bc, not a claim
that its bytes equal the project's unavailable 598d8ae6 reference checkout.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import re
import subprocess

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "tile_join_prototype"
OUT = HERE / "validation/isolation-c"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def function(source, name):
    found = re.search(r"(?:static\s+)?Int[24]\s+" + re.escape(name) +
                      r"\s*\([^;{}]*\)\s*\{", source)
    if not found:
        raise ValueError(name)
    start = found.start()
    begin = found.end() - 1
    # Ignore comments and string literals for brace counting; keep original bytes.
    clean = re.sub(r'/\*.*?\*/|//[^\n]*|"(?:\\.|[^"\\])*"',
                   lambda m: " " * len(m.group()), source, flags=re.S)
    level = 0
    for at in range(begin, len(source)):
        level += (clean[at] == "{") - (clean[at] == "}")
        if level == 0:
            return source[start:at + 1]
    raise ValueError("unclosed " + name)


PREFIX = r'''
#include <assert.h>
#include <stdbool.h>
#include <stdint.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../../../tile_join_prototype/matrix28.h"
typedef int32_t Int4; typedef int16_t Int2; typedef uint32_t Uint4;
typedef uint8_t Uint1; typedef int Boolean;
#define TRUE 1
#define FALSE 0
#define MIN(a,b) ((a)<(b)?(a):(b))
#define MAX(a,b) ((a)>(b)?(a):(b))
#define ASSERT assert
#define NCBI_RESTRICT restrict
#define INT4_MAX INT32_MAX
enum { QLEN=129, SLEN=400, CELLS=256, CAP=2048 };
typedef struct { Int4 left,right; } RefRange;
typedef struct { Uint1 *sequence; Int4 length; RefRange *seq_ranges; } BLAST_SequenceBlk;
typedef struct { struct { Uint4 q_off,s_off; } qs_offsets; } BlastOffsetPair;
typedef struct { int lut_type; void *lut; } LookupTableWrap;
typedef Int4 (*TAaScanSubjectFunction)(const LookupTableWrap*,const BLAST_SequenceBlk*,BlastOffsetPair*,Int4,Int4*);
typedef struct { Int4 word_length; Boolean use_pssm; TAaScanSubjectFunction scansub_callback; } BlastAaLookupTable;
typedef BlastAaLookupTable BlastCompressedAaLookupTable;
enum { eAaLookupTable=1 };
typedef struct { Int4 last_hit:31; Uint4 flag:1; } DiagStruct;
typedef struct { Int4 offset,diag_mask,window; DiagStruct *hit_level_array;
                 Int4 diag_array_length; Uint1 *hit_len_array; } BLAST_DiagTable;
typedef struct { Int4 offset,window,occupancy,num_buckets; void *backbone; } BLAST_DiagHash;
typedef struct { BLAST_DiagTable *diag_table; BLAST_DiagHash *hash_table; } Blast_ExtendWord;
typedef struct { Int4 query_offset; } BlastContextInfo;
typedef struct { BlastContextInfo *contexts; Int4 count; } BlastQueryInfo;
typedef struct { Int4 x_dropoff,cutoff_score; } BlastUngappedCutoffs;
typedef struct { BlastUngappedCutoffs *cutoffs; } BlastInitialWordParameters;
typedef struct { Int4 total; } BlastInitHitList;
typedef struct { uint64_t hits,extended; } BlastUngappedStats;
typedef struct { Int4 v[8]; } Tuple;
typedef struct { Tuple candidates[CAP], hsps[CAP]; unsigned nc,nh; } Trace;
static Trace *trace;
static Int4 BSearchContextInfo(Uint4 q,BlastQueryInfo *i){
    Int4 k=0; while(k+1<i->count && q >= (Uint4)i->contexts[k+1].query_offset) ++k;
    return k;
}
static void Blast_UngappedStatsUpdate(BlastUngappedStats *s,Int4 h,Int4 e,Int4 n){
    s->hits+=(unsigned)h;s->extended+=(unsigned)e;(void)n;
}
static void BlastSaveInitHsp(BlastInitHitList *l,Int4 q,Int4 s,Uint4 tq,Uint4 ts,Int4 n,Int4 score){
    assert(trace->nh<CAP); l->total++;
    trace->hsps[trace->nh++]=(Tuple){{q,s,n,score,(Int4)tq,(Int4)ts,0,0}};
}
'''

WRAPPER = r'''
/* Test-only interception: original function bodies below stay unchanged. */
static Int4 trace_extend(Int4 **matrix,const BLAST_SequenceBlk *s,const BLAST_SequenceBlk *q,
                         Int4 left,Int4 sp,Int4 qp,Int4 drop,Int4 *hq,Int4 *hs,Int4 *hn,
                         Boolean pssm,Int4 ws,Boolean *right,Int4 *last){
    assert(trace->nc<CAP);
    trace->candidates[trace->nc++]=(Tuple){{left,sp,qp,drop,pssm,ws,0,0}};
    return s_BlastAaExtendTwoHit(matrix,s,q,left,sp,qp,drop,hq,hs,hn,pssm,ws,right,last);
}
#define s_BlastAaExtendTwoHit trace_extend
'''

TESTS = r'''
#undef s_BlastAaExtendTwoHit
static const BlastOffsetPair *feed; static unsigned feed_n;
static Int4 scan_events(const LookupTableWrap*l,const BLAST_SequenceBlk*s,BlastOffsetPair*p,Int4 cap,Int4*r){
    (void)l;(void)s;assert(cap>=(Int4)feed_n);
    memcpy(p,feed,feed_n*sizeof(*p));r[1]=r[2]+1;return (Int4)feed_n;
}
static uint64_t rng=UINT64_C(0x8255bf0a916c23da);
static uint32_t random32(void){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return (uint32_t)rng;}
static uint64_t cases,events,removed,candidate_count,hsp_count,next_observations;
static uint64_t state_differences,barriers,context_cross_pairs,alias_cases,reset_cases;
static int same_trace(const Trace*a,const Trace*b){
    return a->nc==b->nc && a->nh==b->nh &&
      !memcmp(a->candidates,b->candidates,a->nc*sizeof(Tuple)) &&
      !memcmp(a->hsps,b->hsps,a->nh*sizeof(Tuple));
}
static unsigned keep(const BlastOffsetPair *in,unsigned n,BlastOffsetPair *out,int window,int minimum){
    unsigned k=0;
    for(unsigned i=0;i<n;i++){
        int retained=0;
        for(unsigned j=0;j<n;j++) if(i!=j){
            int ds=(int)in[j].qs_offsets.s_off-(int)in[i].qs_offsets.s_off;
            int dq=(int)in[j].qs_offsets.q_off-(int)in[i].qs_offsets.q_off;
            if(abs(ds)>=minimum && abs(ds)<window && ds==dq) retained=1;
        }
        if(retained) out[k++]=in[i];
    }
    return k;
}
static Int4 mat[28][28],*rows[28];
static void run_subject(const Uint1*q,const Uint1*s,BlastQueryInfo*qi,
                        const BlastOffsetPair*hits,unsigned n,BLAST_DiagTable*dt,
                        int xdrop,int cutoff,Trace*out){
    Blast_ExtendWord ew={dt,NULL}; RefRange range={0,SLEN};
    BLAST_SequenceBlk subject={(Uint1*)s,SLEN,&range},query={(Uint1*)q,QLEN,&range};
    BlastAaLookupTable aa={3,FALSE,scan_events};LookupTableWrap lut={eAaLookupTable,&aa};
    BlastUngappedCutoffs co[2]={{xdrop,cutoff},{xdrop+1,cutoff+3}};
    BlastInitialWordParameters wp={co}; BlastInitHitList hl={0};BlastUngappedStats stats={0};
    BlastOffsetPair buffer[CAP]; memset(out,0,sizeof(*out)); trace=out;feed=hits;feed_n=n;
    s_BlastAaWordFinder_TwoHit(&subject,&query,&lut,&ew,rows,&wp,qi,buffer,CAP,&hl,&stats);
    assert(out->nc==stats.extended && out->nh==(unsigned)hl.total);
}
static void check(const BlastOffsetPair*hit,unsigned n,unsigned kind,int window,int negative_control){
    Uint1 qbuf[QLEN+2],sbuf[SLEN+2];Uint1*q=qbuf+1,*s=sbuf+1;
    memset(qbuf,0,sizeof(qbuf));memset(sbuf,0,sizeof(sbuf));
    for(unsigned i=0;i<QLEN;i++)q[i]=kind%3==0?1:(Uint1)(1+random32()%27);
    for(unsigned i=0;i<SLEN;i++)s[i]=kind%3==0?1:(Uint1)(1+random32()%27);
    BlastContextInfo ci[2]={{0},{65}};BlastQueryInfo qi={ci,kind%2?2:1};
    if(qi.count==2)q[64]=0;
    DiagStruct a[CELLS]={0},b[CELLS]={0};
    BLAST_DiagTable da={window,CELLS-1,window,a,CELLS,NULL},db={window,CELLS-1,window,b,CELLS,NULL};
    if(kind%13==12){da.offset=db.offset=INT4_MAX/4;reset_cases++;}
    BlastOffsetPair kept[CAP];unsigned nk=keep(hit,n,kept,window,negative_control?3:1);
    Trace ta,tb;int drop=kind%7==0?1:15,cutoff=kind%5==0?0:20;
    run_subject(q,s,&qi,hit,n,&da,drop,cutoff,&ta);
    run_subject(q,s,&qi,kept,nk,&db,drop,cutoff,&tb);
    if(negative_control){
        if(same_trace(&ta,&tb)){fprintf(stderr,"negative control did not fail\n");exit(1);} return;
    }
    if(!same_trace(&ta,&tb)){fprintf(stderr,"divergence case=%llu n=%u nk=%u kind=%u window=%d\n",(unsigned long long)cases,n,nk,kind,window);exit(1);}
    cases++;events+=n;removed+=n-nk;candidate_count+=ta.nc;hsp_count+=ta.nh;
    for(unsigned i=0;i<CELLS;i++){if(a[i].flag)barriers++;if(a[i].flag!=b[i].flag||a[i].last_hit!=b[i].last_hit)state_differences++;}
    assert(da.offset==db.offset);
    /* Observe the same next subject, using every hit (no second filtering).
     * This is stronger than merely filtering both later streams again. */
    BlastOffsetPair next[CAP];unsigned nn=0;
    for(unsigned sp=0;sp<SLEN-2;sp+=1+(kind%7)){
        unsigned qp=sp%(QLEN-2);
        if(qi.count==2 && qp>=62 && qp<=64)continue;
        next[nn++]=(BlastOffsetPair){{qp,sp}};
        if(sp%5==0){unsigned qp2=(qp+7)%(QLEN-2);if(qi.count==1||qp2<62||qp2>64)next[nn++]=(BlastOffsetPair){{qp2,sp}};}
    }
    run_subject(q,s,&qi,next,nn,&da,drop,cutoff,&ta);
    run_subject(q,s,&qi,next,nn,&db,drop,cutoff,&tb);
    if(!same_trace(&ta,&tb)){fprintf(stderr,"next-subject divergence case=%llu\n",(unsigned long long)cases);exit(1);}
    next_observations++;candidate_count+=ta.nc;hsp_count+=ta.nh;
}
int main(void){
    for(unsigned i=0;i<28;i++){rows[i]=mat[i];for(unsigned j=0;j<28;j++)mat[i][j]=TJ_BLOSUM[i][j];}
    BlastOffsetPair special[]={{{0,0}},{{1,1}},{{40,40}}};
    check(special,3,0,40,1);
    const unsigned points[]={0,1,2,3,38,39,40,41,78,79,80};
    const int windows[]={1,2,3,4,40};
    for(unsigned w=0;w<5;w++)for(unsigned subset=0;subset<(1u<<11);subset++){
        BlastOffsetPair hit[32];unsigned n=0;
        for(unsigned j=0;j<11;j++)if(subset&(1u<<j))hit[n++]=(BlastOffsetPair){{points[j],points[j]}};
        for(unsigned kind=0;kind<3;kind++)check(hit,n,kind,windows[w],0);
    }
    /* A context boundary remains in the retained set; NCBI owns its rejection. */
    BlastOffsetPair context[]={{{60,10}},{{65,15}},{{66,16}},{{69,19}},{{100,50}}};
    for(unsigned k=0;k<16;k++){check(context,5,2*k+1,40,0);context_cross_pairs++;}
    /* Same physical ring cell at a distance >=W: no nearby alias is invented. */
    BlastOffsetPair alias[]={{{0,0}},{{3,3}},{{0,256}},{{3,259}},{{43,299}}};
    for(unsigned k=0;k<16;k++){check(alias,5,k,40,0);alias_cases++;}
    for(unsigned trial=0;trial<12000;trial++){
        BlastOffsetPair hit[CAP];unsigned n=0;
        unsigned kind=trial;int window=windows[trial%5];
        for(unsigned sp=0;sp<SLEN-2;sp+=1+random32()%5){
            unsigned used[QLEN]={0},count=random32()%5;
            for(unsigned j=0;j<count;j++){
                unsigned qp= j==0 && trial%4==0 ? sp%(QLEN-2):random32()%(QLEN-2);
                if(used[qp] || (kind%2 && qp>=62 && qp<=64))continue;
                used[qp]=1;hit[n++]=(BlastOffsetPair){{qp,sp}};
            }
        }
        check(hit,n,kind,window,0);
    }
    assert(removed>0 && candidate_count>0 && hsp_count>0 && state_differences>0 && barriers>0);
    printf("{\"status\":\"pass\",\"cases\":%llu,\"input_hits\":%llu,\"removed_isolated_hits\":%llu,\"ordered_candidate_arguments\":%llu,\"ordered_hsps\":%llu,\"next_subject_comparisons\":%llu,\"stale_cell_differences_allowed\":%llu,\"extended_barriers_observed\":%llu,\"context_boundary_cases\":%llu,\"ring_alias_cases\":%llu,\"offset_clear_cases\":%llu,\"overlap_negative_control\":\"detected\"}\n",
      (unsigned long long)cases,(unsigned long long)events,(unsigned long long)removed,
      (unsigned long long)candidate_count,(unsigned long long)hsp_count,(unsigned long long)next_observations,
      (unsigned long long)state_differences,(unsigned long long)barriers,(unsigned long long)context_cross_pairs,
      (unsigned long long)alias_cases,(unsigned long long)reset_cases);
    return 0;
}
'''


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    aa_path = OLD / "reference/ncbi_af393bc_aa_ungapped.c"
    exit_path = OLD / "reference/ncbi_af393bc_blast_extend.c"
    aa, ex = aa_path.read_text(), exit_path.read_text()
    names = ("s_BlastAaExtendRight", "s_BlastAaExtendLeft", "s_BlastPSSMExtendRight",
             "s_BlastPSSMExtendLeft", "s_BlastAaExtendTwoHit", "s_BlastAaWordFinder_TwoHit")
    fragments = {n: function(aa, n) for n in names}
    fragments.update({n: function(ex, n) for n in ("s_BlastDiagClear", "Blast_ExtendWordExit")})
    source = PREFIX + "\n" + fragments["s_BlastDiagClear"] + "\n" + fragments["Blast_ExtendWordExit"] + "\n"
    source += "\n\n".join(fragments[n] for n in names[:-1]) + "\n" + WRAPPER
    source += fragments[names[-1]] + "\n" + TESTS
    output = OUT / "isolation_reference.c"
    output.write_text(source)
    commands = [
        ["gcc", "-O2", "-std=c11", "-Wall", "-Wextra", str(output), "-o", str(OUT / "isolation_reference")],
        [str(OUT / "isolation_reference")],
    ]
    records = []
    for command in commands:
        result = subprocess.run(command, capture_output=True, text=True, timeout=90)
        records.append({"command": command, "returncode": result.returncode,
                        "stdout": result.stdout, "stderr": result.stderr})
        (OUT / "commands.json").write_text(json.dumps(records, indent=2) + "\n")
        if result.returncode:
            raise RuntimeError(result.stderr or result.stdout)
    result = json.loads(records[-1]["stdout"])
    result.update(
        source_revision="af393bc9ff24bdd0ac77a8d88a8adf66c887cacb",
        source_scope="unchanged original official C consumer/extension/subject-exit functions, test-only feed and trace mocks",
        candidate_scope="finite isolated-hit-removal theorem; does not execute new Rust index or certify full BLAST output",
        domain="w3; monotone unique hits; same original within-subject order; ring>=query span+window; complete subject; no chunks or wrapping",
        fixtures="all 2048 subsets of eleven boundary positions x five windows x three sequences; 12000 random streams; context/alias/offset-clear fixtures; every case followed by an unfiltered next subject",
        reference_files=[{"path": str(p), "sha256": digest(p)} for p in (aa_path, exit_path, OLD / "matrix28.h")],
        extracted_function_sha256={n: hashlib.sha256(s.encode()).hexdigest() for n, s in fragments.items()},
        harness_sha256=digest(Path(__file__)), generated_c_sha256=digest(output),
        full_ncbi_parity=False, rust_candidate_executed=False, formal_performance_measurement=False)
    (OUT / "summary.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
