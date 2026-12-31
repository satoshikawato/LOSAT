//! Cache hints. No NCBI counterpart: NCBI BLAST+ gives none. A hint asks the CPU for a line ahead of
//! its use; it reads nothing that the program sees, so no value changes. This is the one place that
//! gives them.

/// Whether this target has an instruction for a hint (x86-64 `prefetcht0`, aarch64
/// `prfm pldl1keep`). Elsewhere (Wasm) `prefetch` does nothing, and the megablast fills, whose delay
/// costs time without the hint, take their other form.
pub(crate) const X_HINT: bool = cfg!(any(target_arch = "x86_64", target_arch = "aarch64"));

/// Brings the line of `p` toward the core (`X_HINT`; else nothing). `p` may point anywhere: a
/// prefetch does not fault.
#[inline(always)]
pub(crate) fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: a prefetch does not access memory architecturally; any address is allowed.
    unsafe {
        core::arch::x86_64::_mm_prefetch::<{ core::arch::x86_64::_MM_HINT_T0 }>(p.cast::<i8>());
    }
    // `core::arch::aarch64::_prefetch` is not stable.
    #[cfg(target_arch = "aarch64")]
    // SAFETY: as above; the instruction changes no register, no flag and no memory.
    unsafe {
        core::arch::asm!(
            "prfm pldl1keep, [{p}]",
            p = in(reg) p,
            options(nostack, preserves_flags, readonly)
        );
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    let _ = p;
}
