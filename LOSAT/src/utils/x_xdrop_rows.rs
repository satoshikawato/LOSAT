//! Row control for X-drop SIMD. Expand in the target-feature function itself so the
//! hardware-specific blocks keep their masks and order of operations.
//! The 128-bit fallback also shares row zero. Its bitmap scan and the special
//! 32-bit path keep their own row loops.

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:476-500,3095-3114
// SAFETY: the caller has checked the bias and gap range. ensure reserves row zero
// through the first failed X-drop test (or the end of B), including PAD.
macro_rules! xdrop_row_zero {
    (
        $tb:ident, $nib:ident;
        $sc:ident, $len2:ident, $num_extra:ident, $bias:ident, $goe:ident, $gap_extend:ident, $x:ident;
        $lane:ident, $ha:ident, $gap:ident, $dirty:ident => $b_size:ident
    ) => {
        $sc.reset();

        // Row 0 goes to buffer A (as in `align_body`).
        $sc.ensure($num_extra.min($len2 + 2) + 16);
        let mut $b_size = 1usize;
        {
            let h = $sc.$ha.as_mut_ptr().add(PAD);
            let e = $sc.$gap.as_mut_ptr().add(PAD);
            *h = $bias as $lane;
            *e = ($bias - $goe) as $lane;
            let mut score = -$goe;
            for i in 1..=$len2 {
                if score < -$x {
                    break;
                }
                *h.add(i) = ($bias + score) as $lane;
                *e.add(i) = ($bias + score - $goe) as $lane;
                score -= $gap_extend;
                $b_size = i + 1;
            }
            // In row 1 the scalar loop never forms the diagonal into column $b_size.
            *h.add($b_size - 1) = 0;
        }
        $sc.$dirty = $b_size;
        if $tb {
            $sc.trace.x_row_zero($nib, $b_size);
        }
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:638-675
// SAFETY: the scratch padding covers the last vector. The AVX2 byte kernel can
// zero E at each drop instead, in which case no trailing stores are needed.
macro_rules! clear_xdrop_gap {
    ($e:ident, $last:ident, $end:ident, $store:ident, $zero:expr, $step:literal, $masked:ident) => {
        if !$masked {
            clear_xdrop_gap!($e, $last, $end, $store, $zero, $step);
        }
    };
    ($e:ident, $last:ident, $end:ident, $store:ident, $zero:expr, $step:literal) => {
        let mut b = $last + 1;
        while b < $end {
            $store($e.add(b), $zero);
            b += $step;
        }
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:500-578,601-614,638-675
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:862-918,3125-3193
// SAFETY: x_room can move all the buffers, so take the pointers only after it
// returns. The caller supplies the matching H/E fields, lane count per store and
// zero vector. The block loop sets the exclusive write end and survivor bounds.
// Keep the fence check after storing a new best, even for the final partial row.
macro_rules! xdrop_rows {
    (
        trace($tb:ident, $nib:ident)
        input($q:ident, $s:ident, $scores:ident, $sc:ident, $len1:ident, $len2:ident, $check_fence:ident)
        table($static_tabs:ident, $ncols:ident)
        band($b_size:ident, $num_extra:ident, $bias:ident, $first:ident, $bend:ident, $limit:ident)
        buffers($ha:ident, $hb:ident, $gap:ident, $dirty:ident, $wide:literal)
        clear($store:ident, $zero:expr, $step:literal $(, $masked:ident)?)
        row($t:ident, $hr:ident, $hw:ident, $e:ident, $sb:ident, $base:ident, $best_rel:ident)
        blocks($b0:ident, $lo_surv:ident, $hi_surv:ident) { $($body:tt)* }
        best($slow:expr, $col:expr, $best_lane:expr)
    ) => {{
        let mut cells: u64 = 0;

        let mut $base: i32 = 0;
        let mut $best_rel: i32 = 0;
        let mut a_off = 0usize;
        let mut b_off = 0usize;
        let mut $first = 0usize;
        let mut fence_hit = false;
        // exclusive end of the lanes last written in each H buffer
        let mut wend = [$b_size, 0usize];
        let mut cur = 0usize; // buffer holding the previous row

        // the rows over the band (`XdropScratch::x_room`): columns below are relative to `$sc.x_sh`
        let mut $len2 = $len2;
        for a in 1..=$len1 {
            if !$sc.fits($b_size + $num_extra + 64) {
                let d = $sc.x_room($first, $b_size + $num_extra + 64, $wide);
                $first -= d;
                $b_size -= d;
                $len2 -= d;
                wend[0] = wend[0].saturating_sub(d);
                wend[1] = wend[1].saturating_sub(d);
            }
            if $sc.sb_filled < $b_size {
                fill_cols($s, $sc, ($b_size + 64).min($len2 + 1), $ncols, $check_fence);
            }
            if $sc.bad_k < $b_size {
                return None;
            }
            let mut $limit = $len2 + 1;
            let mut $bend = $b_size;
            let mut fence_row = false;
            if $sc.fence_k < $b_size {
                $limit = $sc.fence_k;
                $bend = $sc.fence_k;
                fence_row = true;
                if $bend <= $first {
                    fence_hit = true;
                    break;
                }
            }
            let qa = $q.get(a)? as usize;
            if qa >= $ncols {
                return None;
            }
            cells += ($b_size - $first) as u64;
            let $t: *const u8 = if let Some(tabs) = $static_tabs {
                tabs.add(qa * TAB)
            } else {
                if $sc.tab_ok & (1u32 << qa) == 0 {
                    if !build_row($scores, qa, &mut $sc.tabs[qa * TAB..(qa + 1) * TAB]) {
                        return None;
                    }
                    $sc.tab_ok |= 1u32 << qa;
                }
                $sc.tabs.as_ptr().add(qa * TAB)
            };
            let ($hr, $hw) = if cur == 0 {
                ($sc.$ha.as_mut_ptr().add(PAD), $sc.$hb.as_mut_ptr().add(PAD))
            } else {
                ($sc.$hb.as_mut_ptr().add(PAD), $sc.$ha.as_mut_ptr().add(PAD))
            };
            let $e = $sc.$gap.as_mut_ptr().add(PAD);
            let $sb = $sc.sb.as_ptr().add(PAD);
            $($body)*
            let proc_end = $b0;
            $(if $masked {
                $sc.$dirty = $sc.$dirty.max(proc_end);
            } else)? if proc_end > $sc.$dirty {
                $sc.$dirty = proc_end;
            }
            // lanes this buffer held beyond what the row wrote are stale
            let wi = 1 - cur;
            let mut b = proc_end;
            while b < wend[wi] {
                $store($hw.add(b), $zero);
                b += $step;
            }
            wend[wi] = proc_end;
            cur = wi;
            let rec = if $tb {
                $sc.trace.x_row_done($nib, $first + $sc.x_sh, proc_end - $first)
            } else {
                core::ptr::null()
            };
            if $slow {
                b_off = $col + $sc.x_sh;
                a_off = a;
                $best_rel = $best_lane - $bias;
                if $tb {
                    // No NCBI counterpart: the walk starts at this row's record (`XTrace::x_best`)
                    $sc.trace.x_best(rec);
                }
            }
            if fence_row {
                fence_hit = true;
                break;
            }
            if $lo_surv == usize::MAX {
                break;
            }
            // columns right of the last survivor leave the band: E = -inf
            let last = $hi_surv;
            clear_xdrop_gap!($e, last, proc_end, $store, $zero, $step $(, $masked)?);
            $first = $lo_surv;
            $b_size = last + 1;
            if $b_size <= $len2 {
                $b_size += 1;
            }
        }

        let best = $base + $best_rel;
        finish::<$tb, $nib>($sc, a_off, b_off, best, fence_hit, cells)
    }};
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:736-770
// SAFETY: the caller has verified the CPU features for these entries. Only
// AVX2 takes the two additional const parameters for the 8-bit loop.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
macro_rules! xdrop_wide_dispatch {
    (
        $q:ident, $s:ident, $scores:ident, $len1:ident, $len2:ident, $go:ident,
        $ge:ident, $x:ident, $tb:ident, $fence:ident, $sc:ident $(; $em:ident, $lm:ident)?
    ) => {{
        let m8 = fits_8bit($scores, $go, $ge, $x);
        match ($tb, m8) {
            (true, Some(m)) if $sc.x_nib => align8::<true, $($em, )?true$(, $lm)?>(
                $q, $s, $scores, m, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
            (true, Some(m)) => align8::<true, $($em, )?false$(, $lm)?>(
                $q, $s, $scores, m, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
            (false, Some(m)) => align8::<false, $($em, )?false$(, $lm)?>(
                $q, $s, $scores, m, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
            (true, None) if $sc.x_nib => align16::<true, true>(
                $q, $s, $scores, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
            (true, None) => align16::<true, false>(
                $q, $s, $scores, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
            (false, None) => align16::<false, false>(
                $q, $s, $scores, $len1, $len2, $go, $ge, $x, $fence, $sc,
            ),
        }
    }};
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:736-770
// Both 128-bit kernels select the same layout. Off x86_64, keep byte traceback
// out of line. With 8-bit scores only, forward the checked matrix maximum.
// SAFETY: the caller checks the features required by the row function.
macro_rules! xdrop_128_entry {
    ($vis:vis fn $entry:ident $(, $max_m:ident)? => $rows:ident, $bytes:ident) => {
        #[inline(always)]
        $vis unsafe fn $entry<const TB: bool>(
            q: &RowSeq<'_>,
            s: &ColSeq<'_>,
            scores: &Scores<'_>,
            $($max_m: i32,)?
            len1: usize,
            len2: usize,
            gap_open: i32,
            gap_extend: i32,
            x_drop: i32,
            check_fence: bool,
            sc: &mut XdropScratch,
        ) -> Option<XdropResult> {
            if !TB || sc.x_nib {
                $rows::<TB, TB>(
                    q, s, scores, $($max_m,)? len1, len2, gap_open, gap_extend, x_drop, check_fence, sc,
                )
            } else {
                $bytes(
                    q, s, scores, $($max_m,)? len1, len2, gap_open, gap_extend, x_drop, check_fence, sc,
                )
            }
        }

        #[cfg_attr(target_arch = "x86_64", inline(always))]
        #[cfg_attr(not(target_arch = "x86_64"), inline(never))]
        unsafe fn $bytes(
            q: &RowSeq<'_>,
            s: &ColSeq<'_>,
            scores: &Scores<'_>,
            $($max_m: i32,)?
            len1: usize,
            len2: usize,
            gap_open: i32,
            gap_extend: i32,
            x_drop: i32,
            check_fence: bool,
            sc: &mut XdropScratch,
        ) -> Option<XdropResult> {
            $rows::<true, false>(
                q, s, scores, $($max_m,)? len1, len2, gap_open, gap_extend, x_drop, check_fence, sc,
            )
        }
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:415-432,457-460,3061-3085
// A zero length succeeds with an empty edit list, before any checked addition.
// The common bounds keep all surviving scores exact. The additional limit of
// the prefix ramp stays at each call site, since even at equal lane widths
// the kernels use different unsigned intermediates.
macro_rules! xdrop_costs {
    ($sc:ident, $len1:ident, $len2:ident, $open:ident, $extend:ident, $drop:ident
        => $goe:ident, $x:ident) => {
        $sc.ops.clear();
        if $len1 == 0 || $len2 == 0 {
            return Some(XdropResult {
                a_offset: 0,
                b_offset: 0,
                score: 0,
                fence_hit: false,
                cells: 0,
            });
        }
        let $goe = $open.checked_add($extend)?;
        let mut $x = $drop;
        if $x < $goe {
            $x = $goe;
        }
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:415-432,457-460,3061-3085
macro_rules! xdrop_bounds {
    (i16; $sc:ident, $len1:ident, $len2:ident, $open:ident, $extend:ident, $drop:ident
        => $goe:ident, $x:ident, $bias:ident, $limit:ident) => {
        xdrop_costs!($sc, $len1, $len2, $open, $extend, $drop => $goe, $x);
        if $extend < 1 || $open < 0 {
            return None;
        }
        let $bias = $x as i64 + $goe as i64 + MAX_M as i64 + 1;
        let $limit = VMAX - $bias - MAX_M as i64;
        if $limit < MAX_M as i64 || $extend as i64 * 8 > VMAX {
            return None;
        }
    };
    (u8, $max_m:ident; $sc:ident, $len1:ident, $len2:ident, $open:ident, $extend:ident, $drop:ident
        => $goe:ident, $x:ident, $bias:ident, $limit:ident) => {
        xdrop_costs!($sc, $len1, $len2, $open, $extend, $drop => $goe, $x);
        if $extend < 1 || $open < 0 || $max_m < 0 {
            return None;
        }
        let $bias = $x as i64 + $goe as i64 + $max_m as i64 + 1;
        let $limit = 127 - $bias - $max_m as i64;
        if $limit < 0 {
            return None;
        }
    };
}
