//! Release diagnostic build only. Run with one thread. Sample one independent
//! subject per 101, timing the real scan (plus a compact outcome log), cell
//! retrieval, and a replay of the exact callback writes, in that order. These
//! are local cost estimates and are never used as CLI timings.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
use super::*;
use std::time::Instant;
use std::hint::black_box;
use std::sync::atomic::{AtomicU64,Ordering::Relaxed};

static OID:AtomicU64=AtomicU64::new(0);
static T:std::sync::Mutex<[u64;10]>=std::sync::Mutex::new([0;10]);
pub(super) fn sample()->bool {OID.fetch_add(1,Relaxed)%101==0}
pub(crate) fn flush(){
    let mut t=T.lock().unwrap();
    if t[0]>0 {eprintln!("[PARTS] subjects,hits,candidates,full_ns,cells_ns,replay_ns,context_ns,misses,rejects,ring_bytes={:?}",*t);}
    *t=[0;10];
}
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(super) fn measure<K:XCell,F>(
    lookup:&BlastAaLookupTable<K>,subject:&[u8],n:usize,entries:&mut [DiagStruct],
    mask:i32,offset:i32,window:i32,word:i32,ctx:&XContextTable,mut candidate:F,
) where F:FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    let mut before=entries.to_vec();
    let mut calls=Vec::with_capacity(16*n);
    let start=Instant::now();
    x_scan_two_hit(lookup,subject,n,entries,mask,offset,window,word,
        |q,s,l,d,e:&mut DiagStruct|{
            candidate(q,s,l,d,e);
            calls.push((q,d,*e));
        });
    let full=start.elapsed().as_nanos() as u64;
    let mut hits=0;
    let start=Instant::now();
    x_scan_cells_bf(lookup,subject,n,|_,cell|{hits+=cell.len() as u64;});
    black_box(hits);
    let cells=start.elapsed().as_nanos() as u64;
    let start=Instant::now();
    let mut idx=0;
    x_scan_two_hit(lookup,subject,n,&mut before,mask,offset,window,word,
        |_,_,_,_,e:&mut DiagStruct| {*e=calls[idx].2;idx+=1;});
    let replay=start.elapsed().as_nanos() as u64;
    assert_eq!(idx,calls.len());
    assert_eq!(before,entries);
    let mut missed=0;
    let mut rejected=0;
    let start=Instant::now();
    for &(q,d,_) in &calls {
        if let Some((_,base))=ctx.get_with_start(q){
            rejected+=u64::from((q.wrapping_sub(d) as u32)<base as u32);
        } else {missed+=1;}
    }
    black_box((missed,rejected));
    let context=start.elapsed().as_nanos() as u64;
    let v=[1,hits,idx as u64,full,cells,replay,context,missed,rejected,std::mem::size_of_val(entries) as u64];
    for (a,b) in T.lock().unwrap().iter_mut().zip(v){*a+=b;}
}
