//! Opt-in BLASTP experiment. The stored coordinate is T-W, in a signed
//! 31-bit field. Thus ordinary entries (including 0 and -W) and the input of
//! every callback already have the native representation. Only a callback
//! which sets the flag needs a conversion. No lookup offsets are narrowed.
//!
//! A different mode can see this ring only at a whole-subject boundary.
//! The next base is at least previous base + length + W, or a cleared ring.
//! Even a stale suppression in either encoding is expired then. Masked walks
//! with nonmonotone offsets are excluded, including their unmasked subjects.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
use super::*;

#[cfg(feature="deadmetrics")]
#[path="x_deadline_stats.rs"]
pub(crate) mod stats;
#[cfg(target_arch="x86_64")]
#[path="x_deadline_compact.rs"]
mod compact;
#[cfg(all(feature="deadparts",not(feature="deadmetrics")))]
#[path="x_deadline_parts.rs"]
pub(crate) mod parts;

// No NCBI counterpart: experimental dispatch only, never part of the strict set.
fn selected() -> u8 {
    static M: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *M.get_or_init(|| match std::env::var("LOSAT_X_DEADLINE").as_deref() {
        Ok("b")=>1,Ok("c")=>2,Ok("cf")=>3,Ok("d")=>4,Ok("e")=>5,
        _=>0,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552,596-606
fn eligible(offset:i32,n:usize,window:i32,word:i32)->bool {
    word==3 && window==40 && offset>=window && (3..=5_000_000).contains(&n)
        && XHitBf::fits(offset,n,window,word)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn scan<K:XCell,F>(
    #[cfg(all(feature="deadparts",not(feature="deadmetrics")))] ctx:&XContextTable,
    reason:&'static str,sentinel:bool, lookup:&BlastAaLookupTable<K>,subject:&[u8],
    n:usize,entries:&mut [DiagStruct],mask:i32,offset:i32,window:i32,word:i32,
    mut candidate:F,
) where F: FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    if crate::algorithm::common::diag_entry::gd_enabled() && reason!="mask-or-chunk" {
        if general::<4,_,_>(lookup,subject,n,entries,mask,offset,window,word,&mut candidate,0).is_some() {
            #[cfg(feature="deadmetrics")]
            stats::finish();
            return;
        }
    }
    let m=selected();
    #[cfg(all(feature="deadparts",not(feature="deadmetrics")))]
    if m==0 && reason=="eligible" && eligible(offset,n,window,word) && parts::sample(){
        return parts::measure(lookup,subject,n,entries,mask,offset,window,word,ctx,candidate);
    }
    if m!=0 || cfg!(feature="deadmetrics") {
        let mode=x_bp_table_mode(x_diag_mode(),lookup);
        #[cfg(target_arch="x86_64")]
        let masked=mode==XDiagMode::Avx2DeferMasked;
        #[cfg(not(target_arch="x86_64"))]
        let masked=false;
        #[cfg(target_arch="x86_64")]
        let available=masked && (m<4 || x_cross_available());
        #[cfg(not(target_arch="x86_64"))]
        let available=false;
        let reason=if reason!="eligible" { reason }
            else if window!=40 || word!=3 {"shape"}
            else if !eligible(offset,n,window,word) {"range"}
            else if m==5 && n>32727 {"compact-range"}
            else if !available {"cpu-or-dispatch"}
            else if m==0 {"off"} else {"active"};
        #[cfg(feature="deadmetrics")]
        {
            // A separate census for fallback kernels, never in benchmark builds.
            let mut hits=0;
            if !masked {
                x_scan_cells_bf(lookup,subject,n,|_,h|hits+=h.len() as u64);
            }
            stats::route(mode.name(),reason,sentinel,hits);
        }
        let _=sentinel;
        #[cfg(target_arch="x86_64")]
        if reason=="active" {
            if m==5 {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
                // Whole independent subjects only, with a reserved terminal
                // window. The original scratch stays valid for a later fallback.
                // SAFETY: shape and AVX2+POPCNT were checked before dispatch.
                unsafe {compact::run(lookup,subject,n,mask,offset,&mut candidate);}
                #[cfg(feature="deadmetrics")]
                stats::finish();
                return;
            }
            let table=&mut XDiagTable::new(entries,mask);
            let test=XDiagTest{diag_offset:offset,window,word_size:word,prefetch:X_PREFETCH_DISTANCE};
            // SAFETY: Avx2DeferMasked requires run-time AVX2 detection.
            unsafe {
                match m {
                    1=>run::<1,_,_>(lookup,subject,n,table,test,&mut candidate),
                    2=>run::<2,_,_>(lookup,subject,n,table,test,&mut candidate),
                    3=>run::<3,_,_>(lookup,subject,n,table,test,&mut candidate),
                    // D also requires POPCNT (x_cross_available above).
                    4=>run_d::<_,_>(lookup,subject,n,table,test,&mut candidate),
                    _=>unreachable!(),
                }
            }
            #[cfg(feature="deadmetrics")]
            stats::finish();
            return;
        }
    }
    x_scan_two_hit(lookup,subject,n,entries,mask,offset,window,word,candidate);
    #[cfg(feature="deadmetrics")]
    stats::finish();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
#[inline(never)]
unsafe fn run<const M:u8,K:XCell,F>(
    lookup:&BlastAaLookupTable<K>,subject:&[u8],n:usize,table:&mut XDiagTable<'_>,
    test:XDiagTest,candidate:&mut F,
) where F:FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    let mut buffer=X_DEFER_BUFFER.take();
    let mut counts=XDiagCounts::default();
    x_scan_cells_bf(lookup,subject,n,|s,hits|{
        #[cfg(feature="deadmetrics")]
        stats::inspect(hits,s,table,test,M>=2);
        let n=unsafe{cell::<M,_,_>(hits,s,table,test,candidate,&mut buffer)};
        counts.add_cell(hits.len(),n);
    });
    X_DEFER_BUFFER.set(buffer);
    counts.add_to_totals();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2,popcnt")]
#[inline(never)]
unsafe fn run_d<K:XCell,F>(
    lookup:&BlastAaLookupTable<K>,subject:&[u8],n:usize,table:&mut XDiagTable<'_>,
    test:XDiagTest,candidate:&mut F,
) where F:FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    let mut buffer=X_DEFER_BUFFER.take();
    let mut counts=XDiagCounts::default();
    x_scan_cells_bf(lookup,subject,n,|s,hits|{
        #[cfg(feature="deadmetrics")]
        stats::inspect(hits,s,table,test,true);
        let n=unsafe{cell::<4,_,_>(hits,s,table,test,candidate,&mut buffer)};
        counts.add_cell(hits.len(),n);
    });
    X_DEFER_BUFFER.set(buffer);
    counts.add_to_totals();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
/// Eight real or replicated lanes. The extra mask bit 8 means that ALL
/// lanes update. Zero by itself does not authorize overwriting a lane.
/// Safety: AVX2, coordinates in the ring, subject passes eligible().
#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2")]
#[inline]
unsafe fn update<const M:u8>(coords:[u32;8],s:i32,table:&mut XDiagTable<'_>,t:XDiagTest)->u32 {
    use std::arch::x86_64::*;
    let h=s+t.diag_offset;
    let e=|i:usize|table.entries.get_unchecked(coords[i] as usize).raw_bits() as i32;
    let old=_mm256_setr_epi32(e(0),e(1),e(2),e(3),e(4),e(5),e(6),e(7));
    let v=_mm256_set1_epi32(h);
    // M=4: remove the sign extension's right shift. The doubled
    // coordinate is still a signed i32. Only the movemask consumes the
    // candidate predicate, so the suppression bit is already in place.
    let flag=if M==4 || M==6 { old } else { _mm256_srai_epi32::<31>(old) };
    let twice=_mm256_slli_epi32::<1>(old);
    let x=if M==4 || M==6 {twice} else {_mm256_srai_epi32::<1>(twice)};
    let scale=if M==4 || M==6 {2} else {1};
    let keep=if M==6 {
        // For native L, compare 2L > 2h - (flag ? 0 : 2W).
        let span=_mm256_andnot_si256(_mm256_srai_epi32::<31>(old),_mm256_set1_epi32(2*t.window));
        _mm256_cmpgt_epi32(x,_mm256_sub_epi32(_mm256_set1_epi32(2*h),span))
    } else if M==1 {
        let normal=_mm256_cmpgt_epi32(_mm256_set1_epi32(t.window),_mm256_sub_epi32(v,x));
        _mm256_blendv_epi8(normal,_mm256_cmpgt_epi32(x,v),flag)
    } else {
        _mm256_cmpgt_epi32(x,_mm256_set1_epi32(scale*(h-t.window)))
    };
    if (M==1 || M==3) && _mm256_movemask_ps(_mm256_castsi256_ps(keep))==0 {
        for c in coords {table.entries.get_unchecked_mut(c as usize).set_raw_bits(h as u32);}
        return 256;
    }
    let overlap=_mm256_cmpgt_epi32(x,_mm256_set1_epi32(scale*(h-t.word_size)));
    let cand=_mm256_andnot_si256(_mm256_or_si256(flag,overlap),keep);
    let new=if M==4 || M==6 {
        _mm256_castps_si256(_mm256_blendv_ps(_mm256_castsi256_ps(v),
            _mm256_castsi256_ps(old),_mm256_castsi256_ps(keep)))
    }else{_mm256_blendv_epi8(v,old,keep)};
    let mut raw=[0u32;8];
    _mm256_storeu_si256(raw.as_mut_ptr().cast(),new);
    for (c,r) in coords.into_iter().zip(raw) {
        table.entries.get_unchecked_mut(c as usize).set_raw_bits(r);
    }
    _mm256_movemask_ps(_mm256_castsi256_ps(cand)) as u32
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// Same safety and order as x_cell_avx2_defer_masked: distinct valid
// coordinates, a padded u16 lookup, and callbacks in ascending lane order.
#[cfg(target_arch="x86_64")]
// Always inline into a target-feature caller. This lets D use POPCNT
// for the packed cursor, without enabling it in B or C.
#[inline(always)]
unsafe fn cell<const M: u8, H: XHit, F>(
    hits: &[H],
    s: i32,
    table: &mut XDiagTable<'_>,
    test: XDiagTest,
    candidate: &mut F,
    buffer: &mut Vec<i32>,
) -> u32
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    use std::arch::x86_64::*;
    let mut batches = hits.chunks_exact(X_DIAG_LANES);
    // Room for a full register past the last candidate (each batch stores eight lanes).
    buffer.clear();
    buffer.reserve(hits.len() + X_DIAG_LANES);
    let out = buffer.as_mut_ptr();
    let mut packed = 0usize;
    let mask = table.mask;
    for batch in &mut batches {
        let p = batch.as_ptr();
        // SAFETY: the batch has eight hits.
        let query = H::x_load8(p);
        // The coordinates from scalar loads of the hits, not taken out of `query`: the volatile
        // reads keep the compiler from extracting them from the register, which would start the
        // chain of the entry loads 3-6 cycles later (line R's probe of blastp's cell test,
        // 2026-10-18).
        // i < X_DIAG_LANES = batch.len()
        let lane_coords: [u32; X_DIAG_LANES] =
            std::array::from_fn(|i| (H::x_read_volatile(p.add(i)).wrapping_sub(s) & mask) as u32);
        debug_assert!(x_batch_coords_distinct(&lane_coords.map(|c| c as usize)));
        let lanes = update::<M>(lane_coords, s, table, test);
        if lanes == 256 {continue;}
        let order = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
            X_PACK_LANES[lanes as usize].as_ptr().cast(),
        ));
        // packed <= the hits of the batches before this one, so the eight stores stay inside
        // the reserved capacity.
        _mm256_storeu_si256(
            out.add(packed).cast(),
            _mm256_permutevar8x32_epi32(query, order),
        );
        packed += lanes.count_ones() as usize;
    }
    let rest = batches.remainder();
    if !rest.is_empty() {
        let n = rest.len();
        let in_rest = _mm256_cmpgt_epi32(
            _mm256_set1_epi32(n as i32),
            _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
        );
        // Lanes 0..n hold the hits (the masked load reads nothing past them), the others the
        // first hit again: they read and store its entry as lane 0 does (x_batch_avx2_at).
        // SAFETY (`x_load_tail`): the lanes below `n` are set in `in_rest`; for `u16` hits the 16
        // bytes at `rest` lie inside the table's allocation (the cells and the overflow array
        // are padded, `XCell::PAD_CELLS` and `XCell::PAD_HITS`).
        let query = _mm256_blendv_epi8(
            _mm256_set1_epi32(rest[0].q()),
            H::x_load_tail(rest.as_ptr(), in_rest),
            in_rest,
        );
        let mut lane_hits = [0i32; X_DIAG_LANES];
        _mm256_storeu_si256(lane_hits.as_mut_ptr().cast(), query);
        let lane_coords: [u32; X_DIAG_LANES] =
            std::array::from_fn(|i| (lane_hits[i].wrapping_sub(s) & mask) as u32);
        debug_assert!(x_batch_coords_distinct(
            &lane_coords.map(|c| c as usize)[..n]
        ));
        // The repeated lanes' candidate bits are lane 0's; only lanes 0..n are hits.
        let lanes = update::<M>(lane_coords, s, table, test);
        if lanes != 256 {
        let lanes = lanes & ((1u32 << n) - 1);
        let order = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
            X_PACK_LANES[lanes as usize].as_ptr().cast(),
        ));
        // packed <= hits.len() - n, so the eight stores end inside the reserved capacity.
        _mm256_storeu_si256(
            out.add(packed).cast(),
            _mm256_permutevar8x32_epi32(query, order),
        );
        packed += lanes.count_ones() as usize;
    }
    }
    // The first `packed` values were stored above.
    buffer.set_len(packed);
    for &query_offset in buffer.iter() {
        let entry = table.entry(query_offset, s);
        // The batch stored a candidate's old value back, and no other batch of the cell touches
        // its entry, so this is the entry the test read.
        let last_hit = entry.last_hit().wrapping_sub(test.diag_offset);
        let diff = s.wrapping_sub(last_hit);
        candidate(query_offset, s, last_hit, diff, entry);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:596-606
        if M >= 2 && M != 6 && entry.flag() != 0 {
            entry.set_last_hit(entry.last_hit() - test.window);
        }
    }
    packed as u32
}


#[cfg(all(test,target_arch="x86_64"))]
#[path="x_deadline_tests.rs"]
mod tests;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// Full, unmasked subjects use D's persistent T-W. Shared/mixed rings
// compare in the native encoding (M=6) so no state conversion is needed.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(super) fn general<const M:u8,K:XCell,F>(
    lookup:&BlastAaLookupTable<K>,subject:&[u8],n:usize,entries:&mut [DiagStruct],
    mask:i32,offset:i32,window:i32,word:i32,candidate:&mut F,route:usize
) -> Option<[u64;4]> where F:FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    use crate::algorithm::common::diag_entry::{gd_fits,gd_native};
    if !gd_fits(offset,n,word,window) {
        #[cfg(feature="deadmetrics")]
        {
            let mut total=0;
            x_scan_cells_bf(lookup,subject,n,|_,hits| total+=hits.len() as u64);
            crate::algorithm::common::diag_entry::gd_record(12,total,0);
        }
        return None;
    }
    let table=&mut XDiagTable::new(entries,mask);
    let test=XDiagTest{diag_offset:offset,window,word_size:word,prefetch:X_PREFETCH_DISTANCE};
    #[cfg(target_arch="x86_64")]
    if x_cross_available() && x_bp_table_ratio(lookup).0 >= x_bp_masked_min() {
        // SAFETY: checked features, signed headroom, exact same padded
        // cells and unique coordinates within a cell as the native scan.
        let counts=unsafe{gd_vectors::<M,_,_>(lookup,subject,n,table,test,candidate)};
        #[cfg(feature="deadmetrics")]
        crate::algorithm::common::diag_entry::gd_record(route,counts.hits,counts.candidates);
        return Some([counts.cells,counts.hits,counts.candidates,0]);
    }
    let _=(test,route);
    let mut counts=XDiagCounts::default();
    x_scan_cells_bf(lookup,subject,n,|s,hits|{
        let mut passed=0;
        for &hit in hits {
            let q=hit.q();
            let e=table.entry(q,s);
            let (raw,pass)=gd_native(e.raw_bits(),s+offset,word,window);
            e.set_raw_bits(raw);
            if pass {
                let last=e.last_hit()-offset;
                candidate(q,s,last,s-last,e);
                passed+=1;
            }
        }
        counts.add_cell(hits.len(),passed);
    });
    #[cfg(feature="deadmetrics")]
    crate::algorithm::common::diag_entry::gd_record(2,counts.hits,counts.candidates);
    Some([counts.cells,counts.hits,counts.candidates,0])
}

#[cfg(target_arch="x86_64")]
#[target_feature(enable="avx2,popcnt")]
#[inline(never)]
unsafe fn gd_vectors<const M:u8,K:XCell,F>(
    lookup:&BlastAaLookupTable<K>,subject:&[u8],n:usize,table:&mut XDiagTable<'_>,
    test:XDiagTest,candidate:&mut F,
) -> XDiagCounts where F:FnMut(i32,i32,i32,i32,&mut DiagStruct) {
    let mut buffer=X_DEFER_BUFFER.take();
    let mut counts=XDiagCounts::default();
    x_scan_cells_bf(lookup,subject,n,|s,hits|{
        let passed=unsafe{cell::<M,_,_>(hits,s,table,test,candidate,&mut buffer)};
        counts.add_cell(hits.len(),passed);
    });
    X_DEFER_BUFFER.set(buffer);
    counts
}
