#!/usr/bin/env python3
"""Add diagnostic probes to a fresh repository copy. Build normally, run LOSAT_TIMING=1. Never include in benchmark builds."""
import sys,re
from pathlib import Path
root=Path(sys.argv[1])/'LOSAT/src'
bp='algorithm/blastp/'
ca='core/composition_adjustment/'
s={}
def file(p):
    return s.setdefault(p,(root/p).read_text())
def setfile(p,v):
    s[p]=v
def sub(p,a,b):
    z=file(p)
    assert z.count(a)==1,(p,a,z.count(a))
    setfile(p,z.replace(a,b))
def probe(p,name,metric,more=''):
    z=file(p)
    m=list(re.finditer(r'\bfn '+name+r'\b[^{}]*\{',z))
    assert len(m)==1,(p,name,len(m))
    i=m[0].end()
    setfile(p,z[:i]+'\n    // No NCBI counterpart: diagnostic clock only.\n    let _r26clock = crate::r26::clock(crate::r26::'+metric+');\n    '+more+z[i:])
def before(p,anchor,insert):
    sub(p,anchor,'// No NCBI counterpart: diagnostic measurement only.\n    '+insert+'\n    '+anchor)
def after(p,anchor,insert):
    sub(p,anchor,anchor+'\n    // No NCBI counterpart: diagnostic measurement only.\n    '+insert)
metrics='JOB BUILD_SCRATCH PREFETCH SOLVE_VEC SOLVE_SCALAR POSTPROC MATCH_DP EXTEND WALK FETCH GET_RANGE QUERY_COPY SUBJECT_COPY CACHE_GET CACHE_INSERT LOCK SEG AA_COMP WHOLE_COMP ADJUST CHOOSE LAMBDA SCALE SCORES PREP_INPUT EVAL_PURGE EVAL IDENT SORT HEAP_INSERT HEAP_TEST HEAP_FILL REPLAY PROTEIN_WINDOWS QUERY_WORK SPACE_WAIT DP_KERNEL'.split()
sizes='JOB_NS SCRATCH_B TRACE_B SIMD_B RANGE_B RESULT_B PENDING_HSP CACHE_N BATCH_B'.split()
source=r"""
// No NCBI counterpart: statistics of dedicated diagnostic builds, never read by search code.
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::time::{Instant,SystemTime,UNIX_EPOCH};
static NEXT: AtomicUsize = AtomicUsize::new(0);
thread_local! {static SLOT:usize=NEXT.fetch_add(1,Relaxed).min(63);}
const NAMES:&[&str]=&[LABELS];
const N:usize=NAMES.len();
static ROW:[[AtomicU64;N*2];64]=[const {[const { AtomicU64::new(0) };N*2]};64];
pub struct Timer(Instant,usize);
#[inline] pub fn clock(k:usize)->Timer{Timer(Instant::now(),k)}
impl Drop for Timer{
    fn drop(&mut self){
        let v=self.0.elapsed().as_nanos() as u64;
        SLOT.with(|&i|{
            ROW[i][self.1*2].fetch_add(1,Relaxed);
            ROW[i][self.1*2+1].fetch_add(v,Relaxed);
            if self.1==JOB {ROW[i][JOB_NS*2+1].fetch_max(v,Relaxed);}
        });
    }
}
#[inline] pub fn peak(k:usize,v:usize){
    SLOT.with(|&i|{ROW[i][k*2+1].fetch_max(v as u64, Relaxed);});
}
pub fn report(){
    for i in 0..NEXT.load(Relaxed).min(64){
        let mut out=format!("[R26worker] slot={}",i);
        for (j,key) in NAMES.iter().enumerate(){
            let c=ROW[i][j*2].load(Relaxed);
            let v=ROW[i][j*2+1].load(Relaxed);
            if c!=0 || v!=0 {out.push_str(&format!(" {key}={c},{v}"));}
        }
        eprintln!("{out}");
    }
    for (j,key) in NAMES.iter().enumerate(){
        let c:u64=ROW.iter().map(|row|row[j*2].load(Relaxed)).sum();
        let vs=ROW.iter().map(|row|row[j*2+1].load(Relaxed));
        if j<JOB_NS {eprintln!("[R26] metric={key} calls={c} ns={}",vs.sum::<u64>());}
        else {eprintln!("[R26max] metric={key} max={}",vs.max().unwrap_or(0));}
    }
}
pub fn phase(tag:&str){
    let epoch_ns=SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default().as_nanos();
    let z=std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let value=|key:&str| z.lines().find_map(|l|l.strip_prefix(key)).and_then(|r|r.split_whitespace().next()).unwrap_or("0");
    eprintln!("[R26phase] tag={tag} epoch_ns={epoch_ns} rss_kib={} anon_kib={} hwm_kib={}",value("VmRSS:"),value("RssAnon:"),value("VmHWM:"));
}
pub fn bytes<T>(v:&Vec<T>)->usize{v.capacity()*std::mem::size_of::<T>()}
"""
source=source.replace('LABELS',','.join('"'+k+'"' for k in metrics+sizes))
source+='\n'.join('pub const %s:usize=%d;'%(k,i) for i,k in enumerate(metrics+sizes))
setfile('lib.rs',file('lib.rs')+'\n// No NCBI counterpart: diagnostic build only.\npub(crate) mod r26 {\n'+source+'\n}\n')
after('utils/xtiming.rs','crate::report::ostream::diag_line!("{}", line(since, search));','crate::r26::report();')
k=bp+'kappa.rs'; h=bp+'hsp.rs'; rp=bp+'x_redo_par.rs'; eng=bp+'blast_engine.rs'; g=bp+'gapalign.rs'
a=ca+'adjust_scores.rs'; l=ca+'x_newton_lanes.rs'; xr='utils/xdrop_simd.rs'
for p,names in [
 (k,'x_newton_lanes_prefetch_matches:PREFETCH postprocess_with:POSTPROC build_subject_range_data:GET_RANGE build_subject_range_data_direct:SUBJECT_COPY build_query_range_data:QUERY_COPY get:CACHE_GET insert:CACHE_INSERT shard:LOCK evaluate_and_purge:EVAL_PURGE get_evalues:EVAL recompute_num_identities:IDENT build_query_workspace:QUERY_WORK'),
 (rp,'x_replay:REPLAY'),
 (h,'would_insert:HEAP_TEST insert:HEAP_INSERT fill_results_from_compo_heaps:HEAP_FILL sort_hsplist_by_score:SORT'),
 (bp+'x_redo_subjects.rs',''),
 (g,'align_ex_protein:EXTEND'),
 (a,'blast_adjust_scores:ADJUST read_aa_composition:AA_COMP compute_lambda_ratio:LAMBDA build_scaled_square_matrix:SCALE scores_std_alphabet:SCORES blast_choose_matrix_adjust_rule:CHOOSE x_newton_input:PREP_INPUT'),
 (ca+'redo_alignment.rs','windows_from_protein_aligns:PROTEIN_WINDOWS x_whole_subject_composition:WHOLE_COMP'),
 (ca+'x_newton_exact.rs','optimize_target_frequencies_exact:SOLVE_SCALAR'),
 (xr,'walk:WALK')]:
    for pair in names.split():probe(p,*pair.split(':'))
probe(k,'redo_preliminary_blastp_hit','MATCH_DP','crate::r26::peak(crate::r26::RANGE_B, query_data.buffer.capacity()+subject_data.buffer.capacity());')
probe(l,'solve_batch','SOLVE_VEC','crate::r26::peak(crate::r26::BATCH_B, inputs.len()*(std::mem::size_of::<NewtonInput>()+std::mem::size_of::<NewtonOutput>()));')
after(bp+'x_redo_subjects.rs',"pub(crate) fn read(&self, s_idx: u32) -> Result<XRedoSubject<'a>> {",'let _r26read=crate::r26::clock(crate::r26::FETCH);')
before(k,'let intervals = masker.mask_sequence(subject.data());','let r26seg=crate::r26::clock(crate::r26::SEG);')
after(k,'let intervals = masker.mask_sequence(subject.data());','drop(r26seg);')
sub(a,'if !crate::utils::xdiag::ON {\n        return false;\n    }\n    static ON: OnceLock<bool> = OnceLock::new();\n    *ON.get_or_init(|| crate::utils::xdiag::var_os("LOSAT_X_ADJMEMO_STATS").is_some())','// No NCBI counterpart: optional diagnostic input distinctness.\n    static ON: OnceLock<bool> = OnceLock::new();\n    *ON.get_or_init(|| std::env::var_os("LOSAT_X_ADJMEMO_STATS").is_some())')
after(rp,'fn new(range_cache: BlastpKappaSubjectRangeCache, matrix: ScoringMatrix) -> Self {','let _r26build=crate::r26::clock(crate::r26::BUILD_SCRATCH);')
after(rp,'let run_job = |scratch: &mut XScratch, job: &Range<usize>| -> XWindowResults {','let _r26job=crate::r26::clock(crate::r26::JOB);')
before(rp,'let query_workspace =\n            workspaces[q_idx - queries.start].get_or_init(|| x_query_workspace(search, q_idx));','let r26space=crate::r26::clock(crate::r26::SPACE_WAIT);')
after(rp,'workspaces[q_idx - queries.start].get_or_init(|| x_query_workspace(search, q_idx));','drop(r26space);')
before(rp,'let subject_raw = subject.residues();\n    postprocess_preliminary_hits(','''crate::r26::peak(crate::r26::SCRATCH_B, std::mem::size_of_val(scratch)+crate::r26::bytes(&scratch.hits)+scratch.gap_scratch.r26_bytes());''')
before(g,'pub(crate) fn new() -> Self {\n        let dp_mem_alloc = 1000usize;', '''pub(crate) fn r26_bytes(&self)->usize{
        use crate::r26::bytes;
        bytes(&self.dp_mem)+bytes(&self.trace_rows)+bytes(&self.trace_offsets)+bytes(&self.trace_ops_reversed)+self.trace_rows.iter().map(bytes).sum::<usize>()+self.fast.r26_bytes()
    }''')
before(xr,'pub(crate) fn x_trace_release(&mut self) {','''pub(crate) fn r26_bytes(&self)->usize{
       use crate::r26::bytes;
       (self.ha.len()+self.hb.len()+self.e.len())*2+self.h8a.len()+self.h8b.len()+self.e8.len()+self.sb.len()+bytes(&self.tabs)+bytes(&self.surv)+bytes(&self.ops)+bytes(&self.trace.t)+self.trace.t.iter().map(bytes).sum::<usize>()
    }
    #[inline]''')
before(g,'let fast = with_x_scores(score_matrix, |scores| {\n            xdrop_align(\n                &q,\n                &s,\n                scores,\n                len1,\n                len2,\n                gap_open,\n                gap_extend,\n                x_drop,\n                true,\n                true,','let r26dp=crate::r26::clock(crate::r26::DP_KERNEL);')
before(g,'scratch.fast.x_trace_release();','''drop(r26dp);
    crate::r26::peak(crate::r26::SIMD_B, scratch.fast.r26_bytes());''')
before(xr,'self.trace.x_purge();\n    }\n}\n\n/// No NCBI counterpart: `LOSAT_X_DP32`','crate::r26::peak(crate::r26::TRACE_B, self.trace.t.iter().map(crate::r26::bytes).sum::<usize>());')
before(rp,'if seg_win.is_some_and(|min| shared.x_len() >= min) {','''{
    let mut bytes=crate::r26::bytes(&results);
    let mut count=0usize;
    for r in results.iter().flatten(){
        if let Ok(out)=&r.result {
            if let Some(list)=&out.hsp_list {
                bytes+=crate::r26::bytes(&list.hsps);
                count+=list.hsps.len();
                for h in &list.hsps {if let Some(g)=&h.gap_info {bytes+=crate::r26::bytes(g);}}
            }
        }
    }
    crate::r26::peak(crate::r26::CACHE_N, shared.x_len());
    crate::r26::peak(crate::r26::RESULT_B,bytes);
    crate::r26::peak(crate::r26::PENDING_HSP,count);
    }''')
rr=bp+'blast_engine/redo_run.rs'
sub(rr,'match plan_redo_and_expand_lists(redo, preliminary_hit_lists, x_compact_hit_lists) {','''// No NCBI counterpart: label the selected path.
    let r26path = plan_redo_and_expand_lists(redo, preliminary_hit_lists, x_compact_hit_lists);
    eprintln!("[R26path] path={}",match &r26path {
        RedoPath::Windows=>"Windows",
        RedoPath::OneThread=>"OneThread",
        RedoPath::QueryParallel(_)=>"QueryParallel",
        RedoPath::MatchParallel(_)=>"MatchParallel",
        RedoPath::SwC0Windows=>"SwC0Windows",
        RedoPath::SwC0OneThread=>"SwC0OneThread",
    });
    match r26path {''')
for tag,anchor in [
('start','let t_total = blastp_timing_start(timing_enabled);'),
('lookup','let lookup_start = blastp_timing_start(timing_enabled);'),
('prelim','crate::utils::xtiming::add(crate::utils::xtiming::Phase::BuildLookup, lookup_start);'),
('prelim_done','prelim_run::close_stream(&args, &mut preliminary_hit_lists, &mut x_compact_hit_lists);'),
('redo','let kappa_redo_start = blastp_timing_start(timing_enabled);'),
('redo_done','let final_traceback_start = blastp_timing_start(timing_enabled);'),
('output','let output_format_start = blastp_timing_start(timing_enabled);'),
('output_done','crate::utils::xtiming::add(crate::utils::xtiming::Phase::Output, output_format_start);')]:
    before(eng,anchor,'crate::r26::phase("'+tag+'");')
# Use the same list traversal order as the respective stored representations; no global sorting.
def digest(tag,lists,compact):
    fields=['h.query_start','h.query_end','h.subject_start','h.subject_end','h.gapped_query_start','h.gapped_subject_start'] if compact else ['h.q_start','h.q_end','h.s_start','h.s_end','h.gapped_q_start','h.gapped_s_start']
    fields+=['h.raw_score','h.q_idx','h.s_idx','entry.e_value.to_bits()']
    if not compact:fields+=['h.bit_score.to_bits()','h.num_ident','h.comp_adjustment_method']
    return '''{
    use std::hash::Hasher;
    let mut r26hasher=std::collections::hash_map::DefaultHasher::new();
    let mut cap=0usize;
    let mut n_pairs=0usize;
    let mut n_hsps=0usize;
    let mut gaps=0usize;
    for (qi,slot) in %s.iter().enumerate(){
        let Some(hitlist)=slot.as_ref() else { continue; };
        cap+=crate::r26::bytes(&hitlist.hsplist_array);
        for group in hitlist.hsplist_array.iter().take(hitlist.hsplist_count) {
            n_pairs+=1;
            cap+=crate::r26::bytes(&group.hsps);
            n_hsps+=group.hsps.len();
            r26hasher.write_usize(qi);
            r26hasher.write_u32(group.oid);
            r26hasher.write_usize(group.hsps.len());
            for entry in &group.hsps {
                let h=%s;
                for field in [%s] {r26hasher.write_u64(field);}
                %s
            }
        }
    }
    eprintln!("[R26list] stage=%s pairs={n_pairs} hsps={n_hsps} slots_b={cap} gaps_b={gaps} ordered={:016x}",r26hasher.finish());
    }'''%(lists,'&entry.hsp' if compact else 'entry',','.join(f+' as u64' for f in fields),'''if let Some(ops)=&h.gap_info {
                    gaps+=crate::r26::bytes(ops);
                    r26hasher.write_usize(ops.len());
                    for op in ops {
                        use crate::common::GapEditOp;
                        let (code,n)=match op {GapEditOp::Sub(n)=>(0,*n),GapEditOp::Del(n)=>(1,*n),GapEditOp::Ins(n)=>(2,*n)};
                        r26hasher.write_u8(code); r26hasher.write_u32(n);
                    }
                } else {r26hasher.write_usize(usize::MAX);}''' if not compact else 'gaps+=0;',tag)
before(eng,'let mut listed_subjects = match database {',digest('prelim_full','preliminary_hit_lists',False)+'\n'+digest('prelim_compact','x_compact_hit_lists',True))
before(eng,'let reads = database::CallTitles::new(database, &query_batches);',digest('final','hit_lists',False))
before(eng,'fetch_notes.after(&redone_matches, &ordinary_hit_lists, &kappa_query_batches)?;',r'''{
        let mut r26heap_bytes=0usize;
        let mut r26heap_hsp=0usize;
        for heap in &redone_matches {
            for recs in [&heap.array,&heap.heap_array].into_iter().flatten(){
                r26heap_bytes+=crate::r26::bytes(recs);
                for record in recs {
                    if let Some(l)=record.hsplist.as_ref() {
                        r26heap_bytes+=crate::r26::bytes(&l.hsps);
                        r26heap_hsp+=l.hsps.len();
                        for hit in &l.hsps {
                            if let Some(g)=&hit.gap_info {r26heap_bytes+=crate::r26::bytes(g);}
                        }
                    }
                }
            }
        }
        eprintln!("[R26heap] bytes={r26heap_bytes} hsps={r26heap_hsp}");
    }''')
# Capture task CPU service and runqueue delay at redo boundaries, when /proc schedstats are available.
sub('lib.rs','let z=std::fs::read_to_string("/proc/self/status").unwrap_or_default();',r'''let z=std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    if matches!(tag,"redo"|"redo_done"){
        if let Ok(entries)=std::fs::read_dir("/proc/self/task"){
            for t in entries.flatten() {
                if let Ok(st)=std::fs::read_to_string(t.path().join("schedstat")) {
                    let mut v=st.split_whitespace();
                    if let (Some(cpu), Some(rq))=(v.next(),v.next()){
                        eprintln!("[R26sched] tag={tag} tid={} cpu_ns={cpu} rq_ns={rq}",t.file_name().to_string_lossy());
                    }
                }
            }
        }
    }''')
# One selected path, one reproducible workspace in a fresh copy.
for path,z in s.items():
    if path=='lib.rs': assert 'pub(crate) mod r26 {' in z
    (root/path).write_text(z)
    print(path)
