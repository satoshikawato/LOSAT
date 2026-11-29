//! Natural logarithms of a slice through the existing pure-Rust glibc-compatible scalar code.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/optimize_target_freq.c:636,679
//! NCBI calls `log` element by element in EvaluateReFunctions and ComputeScoresFromProbs.
//! Each element here uses the unchanged `glibc_fma_libm` logarithm and its existing FMA policy.
//! `LOSAT_X_LOG_SLICE=1` opts into selecting that policy once per native slice. The default
//! remains the old scalar-call loop. The Wasm path retains the existing Emulated scalar loop.

use crate::utils::glibc_fma_libm::{self, GlibcLibm};
use std::sync::atomic::{AtomicU64, Ordering};

// No NCBI counterpart: diagnostic-only slice counts; no counter is updated per input value.
static SLICES: AtomicU64 = AtomicU64::new(0);
static VALUES: AtomicU64 = AtomicU64::new(0);

// No NCBI counterpart: explicitly opt in only for =1, once per process. Unset and all other
// values preserve the scalar-call loop. CLI tests use separate processes for the two states.
fn slice_dispatch_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("LOSAT_X_LOG_SLICE").ok().as_deref() == Some("1"))
}

// No NCBI counterpart: the existing statistics variable, read once outside the element loop.
fn stats_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_X_STATS").is_some())
}

// No NCBI counterpart: the pre-existing command-exit hook now reports this experiment's reach.
/// No shadow arithmetic: the diagnostic identifies the selected implementation and work count.
pub fn print_shadow_stats() {
    if stats_enabled() {
        let slices = SLICES.load(Ordering::Relaxed);
        let mode = if slices == 0 {
            "unused"
        } else {
            glibc_fma_libm::ln_slice_mode()
        };
        eprintln!(
            "[X_STATS] LOGSLICE enabled={} slices={} values={} mode={}",
            u8::from(slice_dispatch_enabled()),
            slices,
            VALUES.load(Ordering::Relaxed),
            mode,
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/optimize_target_freq.c:636,679
/// Each zipped `out[k]` receives the same logarithm of `src[k]` as the scalar path.
#[inline]
pub(crate) fn log_slice(src: &[f64], out: &mut [f64]) {
    debug_assert_eq!(src.len(), out.len());
    log_slice_with(src, out, slice_dispatch_enabled());
}

// No NCBI counterpart: explicit selection also lets tests compare both paths without changing
// process environment. The public entry keeps its original debug guard before reading the
// switch; this body preserves the release zip/min-length rule independently of assertion mode.
#[inline]
fn log_slice_with(src: &[f64], out: &mut [f64], bulk: bool) {
    if bulk {
        glibc_fma_libm::ln_slice(src, out);
        let count = src.len().min(out.len());
        if count != 0 && stats_enabled() {
            SLICES.fetch_add(1, Ordering::Relaxed);
            VALUES.fetch_add(count as u64, Ordering::Relaxed);
        }
        return;
    }
    for (o, &x) in out.iter_mut().zip(src) {
        *o = x.glibc_ln();
    }
}

#[cfg(test)]
#[path = "x_logclone_tests.rs"]
mod tests;
