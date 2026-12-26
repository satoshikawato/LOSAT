"""Install test-only counters into a disposable LOSAT checkout. Use --features diagnostics."""
from pathlib import Path
p=Path('LOSAT/src/algorithm/blastp')
def replace(f,a,b,n=1):
    f=p/f
    t=f.read_text()
    assert t.count(a)==n, (str(f),a,t.count(a))
    f.write_text(t.replace(a,b))
cfg='#[cfg(all(feature = "diagnostics", feature = "parallel", target_os = "linux"))]'
engine='blast_engine.rs'
run='blast_engine/prelim_run.rs'
kernel='blast_engine/prelim_kernel.rs'
ref='// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498'
replace(engine,'mod prelim_run;',f'mod prelim_run;\n{ref}\n{cfg}\npub(super) mod ram;')
replace(engine,'    let call_setup::BlastpCallLookup {',f'''    {ref}
    {cfg}
    let ram_clock = std::time::Instant::now();
    let call_setup::BlastpCallLookup {{''')
key='        BlastpTiming::record_duration(&timing.lookup_ns, lookup_start);'
replace(engine, '    if let Some(timing) = timing.as_ref() {\n'+key,
        f'''    {ref}
    {cfg}
    ram::BUILD.store(ram_clock.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    if let Some(timing) = timing.as_ref() {{
'''+key)
with (p/'x_seed_fused.rs').open('a') as f:
    f.write('\n'+cfg+r"""
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-113
// Diagnostic only. Use the same branch-free cell enumeration and table; count
// all offsets and sample the first in every occupied cell instead of extending.
pub(crate) fn ram_words<K: XCell>(lookup: &BlastAaLookupTable<K>, s: &[u8], len: usize)
    -> (u64,u64,u64) {
    let (mut cells,mut hits,mut ck) = (0u64,0u64,0u64);
    x_scan_cells_bf(lookup,s,len,|pos,h|{
        cells+=1;
        hits+=h.len() as u64;
        ck=ck.wrapping_add((pos as u64) ^ (h[0].q() as u64));
    });
    (cells,hits,ck)
}
""")
(p/'blast_engine/ram.rs').write_text(r"""
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
// Diagnostic probes only; no change to the search decisions. One CLI search per process.
use super::{BlastpRuntimeLookup,BlastpSubjectRef};
use std::sync::atomic::{AtomicBool,AtomicU64,Ordering::Relaxed};
pub(super) static BUILD:AtomicU64=AtomicU64::new(0);
pub(super) static TRACE:AtomicBool=AtomicBool::new(false);
#[repr(align(128))]
struct Lane([AtomicU64;16]);
static LANES:[Lane;128]=[const {Lane([const {AtomicU64::new(0)};16])};128];
#[inline]
fn lane()-> &'static [AtomicU64;16] {
    &LANES[rayon::current_thread_index().unwrap_or(127)%128].0
}
#[inline]
pub(super) fn note(field:usize) {
    if TRACE.load(Relaxed) {lane()[field].fetch_add(1,Relaxed);}
}
pub(super) fn take(i:usize)->u64 {
    LANES.iter().map(|l|l.0[i].swap(0,Relaxed)).fold(0,u64::wrapping_add)
}
pub(super) fn block(seq:usize,aa:usize,bytes:&[u8]){
    let l=lane();
    l[0].fetch_add(seq as u64,Relaxed);
    l[1].fetch_add(aa as u64,Relaxed);
    l[2].fetch_add(aa as u64 ^ (bytes[bytes.len()/2] as u64),Relaxed);
    l[10].fetch_add(1,Relaxed);
    l[11].fetch_add(bytes.len() as u64,Relaxed);
}
pub(crate) fn reread(field:usize,aa:usize) {
    if TRACE.load(Relaxed){
        let l=lane();
        l[field].fetch_add(1,Relaxed);
        l[field+1].fetch_add(aa as u64,Relaxed);
    }
}
pub(super) fn observe(q:&BlastpRuntimeLookup,s:BlastpSubjectRef<'_>,word:bool){
    let seq=std::hint::black_box(&s.aa_seq[1..]);
    if word && s.aa_len>0 {
        use crate::algorithm::blastp::x_seed_fused::ram_words;
        let (cells,hits,c)=match q{
            BlastpRuntimeLookup::Aa(a)=>ram_words(a,seq,s.aa_len),
            BlastpRuntimeLookup::Aa16(a)=>ram_words(a,seq,s.aa_len),
            _=>unreachable!(),
        };
        let count=lane();
        count[3].fetch_add((s.aa_len+1).saturating_sub(q.word_length() as usize).max(1) as u64,Relaxed);
        count[4].fetch_add(cells,Relaxed);
        count[5].fetch_add(hits,Relaxed);
        count[2].fetch_add(c,Relaxed);
    }

}
""")
diag=r'''
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
        // Independent repetitions, one fixed query table. Never enter for the timing binary.
        CFG
        {
            use super::ram;
            use std::sync::atomic::Ordering::Relaxed;
            let spec=std::env::var("LOSAT_RAM_DIAG").unwrap_or_default();
            let trace=std::env::var("LOSAT_RAM_TRACE").as_deref()==Ok("1");
            if !spec.is_empty() || trace {
                let (kind,n)=if trace {("trace",1usize)} else {
                    let (kind,n)=spec.split_once(':').expect("stage:passes");
                    (kind,n.parse::<usize>().unwrap())
                };
                assert!(matches!(kind,"read"|"word"|"prelim"|"trace") && n>0);
                assert!(prelim_filter.is_none() && db_masking.is_none() && !per_subject);
                let width=match lookup {
                    BlastpRuntimeLookup::Aa(_)=>32,
                    BlastpRuntimeLookup::Aa16(_)=>16,
                    _=>panic!("standard BLASTP only"),
                };
                ram::TRACE.store(trace,Relaxed);
                let mode=if trace {"RAMTRACE"} else {"RAMDIAG"};
                let ns_build=ram::BUILD.load(Relaxed);
                for pass in 1..=n {
                    if pass>1 {for slot in x_compact_hit_lists.iter_mut(){*slot=None;}}
                    let start=std::time::Instant::now();
                    let probe=|scratch:&mut BlastpSubjectScratch,i:usize,s:BlastpSubjectRef<'_>,result:&mut BlastpSubjectResult|{
                        ram::observe(lookup,s,kind=="word" || trace);
                        if trace || kind=="prelim" {
                            process_subject(scratch,i,s,result);
                        } else {result.reset(i);}
                    };
                    search_database_blocks!(&probe)?;
                    let ns=start.elapsed().as_nanos();
                    let hsp:usize=x_compact_hit_lists.iter().flatten()
                        .flat_map(|list| list.hsplist_array.iter().take(list.hsplist_count))
                        .map(|h|h.hsps.len()).sum();
                    let checksum=ram::take(2).wrapping_add(hsp as u64);
                    let seq=ram::take(0);
                    let aa=ram::take(1);
                    assert_eq!(seq,u64::from(database.num_sequences()));
                    assert_eq!(aa,database.total_letters() as u64);
                    eprintln!(r#"{} {{"stage":"{}","pass":{},"ns":{},"ns_build":{},"seq":{},"aa":{},"checksum":{},"words":{},"cells":{},"hits":{},"two_hit":{},"ungapped":{},"init_hsp":{},"gapped":{},"hsp":{},"width":{},"diag_entries":{},"span":{},"window":{},"word_size":{},"queries":{},"blocks":{},"bytes":{}}}"#,
                        mode,kind,pass,ns,ns_build,seq,aa,checksum,ram::take(3),ram::take(4),ram::take(5),ram::take(6),ram::take(7),ram::take(8),ram::take(9),hsp,width,diag_array_size,total_query_span,window,lookup.word_length(),query_records.len(),ram::take(10),ram::take(11));
                }
                if !trace {std::process::exit(0);}
            }
        }
'''.replace('CFG',cfg)
# A trace invocation must not repeat the search (would duplicate HSPs).
key='        let searched = if per_subject {\n            search_database_blocks!(process_own_subject)'
replace(run,key,diag+'''        CFG
        let ram_done=super::ram::TRACE.load(std::sync::atomic::Ordering::Relaxed);
        #[cfg(not(all(feature = "diagnostics", feature = "parallel", target_os = "linux")))]
        let ram_done=false;
        let searched = if ram_done { Ok(()) } else if per_subject {
            search_database_blocks!(process_own_subject)'''.replace('CFG',cfg))
for k,i,n in [
    ('                    let (ctx_idx, frame_base) = x_context_table',6,2),
    ('                    let Some(ungapped_hit) = $extend(\n                        $($lead,)?\n                        concatenated_query.as_slice(),\n                        subject_raw,\n                        last_hit + word_size,',7,1),
    ('                    let s_left_off = last_hit + word_size;',7,1),
    ('                    if ungapped_hit.ungapped_data.score >= cutoff {',8,3),
    ('            let preliminary_hsp = extend_preliminary_blastp_hit(',9,1)]:
    if i==8:replace(kernel,k,k+'\n                        '+ref+'\n                        '+cfg+'\n                        super::ram::note(8);',n)
    else:replace(kernel,k,'            '+ref+'\n            '+cfg+'\n            super::ram::note('+str(i)+');\n'+k,n)
# Sequence counts and buffers entering LOSAT's actual validation pass.
db='blast_engine/database.rs'
for key,stmt in [
 ('    let sentinels_in_place = (0..sequences).all(|i| {','let mut ram_aa=0usize;'),
 ('        with_sentinels.len() == 2','{ram_aa+=with_sentinels.len()-2;}'),
 ('    if !invalid && sentinels_in_place {','super::ram::block(sequences,ram_aa,block.protein_bytes());')]:
    replace(db,key,'    '+ref+'\n    '+cfg+'\n    '+stmt+'\n'+key)
key='        if x_has_recounted_residue(block.protein(0)) {'
replace('x_redo_subjects.rs',key,'''        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1381-1385
        CFG
        super::blast_engine::ram::reread(12,block.protein(0).len());
'''.replace('CFG',cfg)+key)
key='            shown.subjects[rank] = EncodedProtein {'
replace('blast_engine/database/x_redo_db_subjects.rs',key,'            '+ref+'\n            '+cfg+'\n            super::super::ram::reread(14,aa_len);\n'+key)
key='    let titles = listed_titles.map(database::ListedTitles::held);'
replace(engine,key,'    '+ref+'\n    '+cfg+r'''
    if ram::TRACE.load(std::sync::atomic::Ordering::Relaxed) {
        eprintln!(r#"RAMPOST {{"redo_seq":{},"redo_aa":{},"shown_seq":{},"shown_aa":{}}}"#,ram::take(12),ram::take(13),ram::take(14),ram::take(15));
    }
'''+key,2)
