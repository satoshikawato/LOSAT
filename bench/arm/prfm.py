#!/usr/bin/env python3
"""Probe patch: aarch64 takes the delay queue with a prfm prefetch instead of the batch."""
import sys
p = sys.argv[1]; s = open(p).read()
def r(a, b):
    global s
    assert s.count(a) == 1, (s.count(a), a); s = s.replace(a, b)
r('const X_BATCH: bool = !cfg!(target_arch = "x86_64");', 'const X_BATCH: bool = cfg!(target_arch = "wasm32");')
r('''    #[cfg(not(target_arch = "x86_64"))]
    let _ = (hashtable, bucket);''', '''    #[cfg(target_arch = "aarch64")]
    // SAFETY: a prefetch does not fault.
    unsafe {
        let p: *const i8 = if H24 {
            x_mb_narrow::at(hashtable, bucket)
        } else {
            hashtable.wrapping_add(bucket) as *const i8
        };
        core::arch::asm!("prfm pldl1keep, [{p}]", p = in(reg) p, options(nostack, preserves_flags, readonly));
    }''')
open(p, "w").write(s)
