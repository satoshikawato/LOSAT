//! Diagnostic binary only. One worker-local tally, merged once per subject.
//! The sequence digests are order-sensitive. Use one thread for whole-stream
//! comparisons. No event stream is retained.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
use super::*;
use std::cell::RefCell;
use std::sync::Mutex;
use std::collections::BTreeMap;
type Key=(&'static str,&'static str,bool);
#[derive(Default)]
struct Totals {
    counts:[u64;32],
    routes:BTreeMap<Key,(u64,u64)>,
    hits:u64, calls:u64, raw:u64
}
static TOTAL:Mutex<Option<Totals>>=Mutex::new(None);
#[derive(Default)]
struct Local {
    key:Option<Key>, other:u64,
    counts:[u64;32], hits:u64,calls:u64,raw:u64,
    seen:Vec<u64>, epoch:u64,
}
thread_local! {static LOCAL:RefCell<Local>=RefCell::new(Local::default());}
#[inline(always)]
fn mix(h:u64,x:u64)->u64 {h.rotate_left(9).wrapping_add(x).wrapping_mul(0x9e3779b185ebca87)}
pub(crate) fn route(mode:&'static str,r:&'static str,sent:bool,other:u64){
    LOCAL.with(|p|{let mut a=p.borrow_mut(); a.key=Some((mode,r,sent));a.other=other;});
}
static RESETS:std::sync::Mutex<(u64,u64)> = std::sync::Mutex::new((0,0));
pub(crate) fn extra(hits:u64,cleared:u64){
    LOCAL.with(|p|p.borrow_mut().other+=hits);
    if cleared!=0 {let mut v=RESETS.lock().unwrap();v.0+=1;v.1+=cleared;}
}
pub(crate) fn range_hit(){
    LOCAL.with(|p|p.borrow_mut().other+=1);
}
pub(crate) fn finish(){
    LOCAL.with(|p|{
        let mut a=p.borrow_mut();
        let mut g=TOTAL.lock().unwrap();
        let t=g.get_or_insert_with(Totals::default);
        let r=t.routes.entry(a.key.take().unwrap_or(("other","range",false))).or_default();
        r.0+=1;r.1+=a.other+a.counts[0..5].iter().sum::<u64>();
        t.raw=mix(t.raw,a.raw);a.raw=0;t.hits=mix(t.hits,a.hits);t.calls=mix(t.calls,a.calls);
        for (n,c) in t.counts.iter_mut().zip(a.counts.iter_mut()){*n+=*c;*c=0;}
        a.other=0;a.hits=0;a.calls=0;
    });
}
pub(crate) fn flush(){
    let Some(t)=TOTAL.lock().unwrap().take() else{return};
    let mut resets=RESETS.lock().unwrap();
    eprintln!("[COMPACT] resets={} bytes={}",resets.0,resets.1);
    *resets=(0,0);
    for ((mode,r,sent),(subjects,hits)) in t.routes{
        eprintln!("[ROUTE] mode={mode} reason={r} sent={sent} subjects={subjects} hits={hits}");
    }
    eprintln!("[DEAD] counts={:?} hit_order={:016x} call_order={:016x} raw_order={:016x}",t.counts,t.hits,t.calls,t.raw);
}
pub(crate) fn call(q:i32,s:i32,last:i32,diff:i32){
    LOCAL.with(|p|{let mut a=p.borrow_mut();a.counts[30]+=1;
        a.calls=mix(mix(a.calls,(q as u64)<<32 | s as u32 as u64),(last as u64)<<32 | diff as u32 as u64);
    });
}
pub(crate) fn event(i:usize,last:i32){
    LOCAL.with(|p|{let mut a=p.borrow_mut();a.counts[25+i]+=1;
        a.calls=mix(a.calls,((i as u64)<<32)|last as u32 as u64);
    });
}
// Valid lanes only. Count a repeated coordinate using a cell generation and
// an exact batch-local check on repeats. The ring-wrap revisit count includes
// any return in a later cell of this subject.
pub(in super::super) fn inspect<H:XHit>(hits:&[H],s:i32,table:&XDiagTable<'_>,t:XDiagTest,bias:bool){
    LOCAL.with(|p|{
        let a=&mut *p.borrow_mut();
        if a.seen.len()<table.entries.len(){a.seen.resize(table.entries.len(),0);}
        a.epoch+=1;
        let first_epoch=a.epoch-a.counts[31];
        a.counts[31]+=1;
        let h=s+t.diag_offset;
        for group in hits.chunks(8) {
            let mut c=0;let mut all=true;let mut far=true;
            for (i,hit) in group.iter().enumerate(){
                let q=hit.q();
                a.raw=mix(a.raw,((q as u64)<<32) | s as u32 as u64);
                let coord=table.coord(q,s);
                let last=a.seen[coord];
                if last==a.epoch{
                    a.counts[21]+=1;
                    if group[..i].iter().any(|prev|table.coord(prev.q(),s)==coord){a.counts[22]+=1;}
                }else if last>=first_epoch {a.counts[23]+=1;}
                a.seen[coord]=a.epoch;
                let e=table.entries[coord];
                let l=e.last_hit()+if bias && e.flag()!=0{t.window}else{0};
                let class=if e.flag()!=0 {if h<l{3}else{4}}
                    else if h-l>=t.window {0} else if h-l<t.word_size{1}else{2};
                a.counts[class]+=1;
                all &= class==0 || class==4;far &= class==0;c+=usize::from(class==2);
                a.hits=mix(a.hits,((q as u64)<<32) ^ ((s as u64)<<3) ^ class as u64);
            }
            a.counts[5+c]+=1;
            if all {a.counts[14]+=1;a.counts[15]+=group.len() as u64;}
            if far {a.counts[16]+=1;}
            if c==0 && !all {a.counts[17]+=1;}
            if group.len()<8 {a.counts[18]+=1;a.counts[19]+=group.len() as u64;}
            if all && group.len()<8 {a.counts[20]+=1;}
            if all && !far {a.counts[24]+=1;}
        }
    });
}

// Match the ordered (query, subject) stream independently of ring contents.
// Clearing an expired flag on a new local generation is semantically inert.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-552
pub(in super::super) fn compact_stream<H:XHit>(hits:&[H],s:i32){
    LOCAL.with(|p|{
        let a=&mut *p.borrow_mut();
        for hit in hits {
            a.raw=mix(a.raw,((hit.q() as u64)<<32) | s as u32 as u64);
        }
    });
}
