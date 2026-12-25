#!/usr/bin/env python3
"""Compare the unrelocated instruction bytes of the measured kernel functions."""
from collections import Counter
import hashlib
from pathlib import Path
import subprocess
import sys


def summary(directory):
    obj = Path(directory) / "probe.o"
    sections = subprocess.check_output(["objdump", "-h", obj], text=True)
    data = obj.read_bytes()
    counts = Counter()
    sizes = Counter()
    for section in sections.splitlines():
        fields = section.split()
        if len(fields) < 6 or not fields[0].isdigit() or not fields[1].startswith(".text."):
            continue
        name = fields[1]
        if "xdrop_simd" not in name:
            continue
        backend = next((b for b in ("x_avx2", "x_neon2", "x_w128") if b in name), None)
        if not backend:
            continue
        # All monomorphizations. On aarch64 and wasm the body may be inlined.
        # Compare multisets because the mangled suffix and section order can change.
        length = int(fields[2], 16)
        offset = int(fields[5], 16)
        code = data[offset:offset + length]
        assert length == len(code)
        counts[backend, hashlib.sha256(code).hexdigest()] += 1
        sizes[backend] += length
    return counts, sizes


def read_uleb(data, i):
    value, shift = 0, 0
    while True:
        x = data[i]
        i += 1
        value |= (x & 127) << shift
        if x < 128:
            return value, i
        shift += 7


def wasm_code(path):
    data = path.read_bytes()
    assert data[:4] == b"\0asm"
    pos = 8
    while pos < len(data):
        section = data[pos]
        length, start = read_uleb(data, pos + 1)
        pos = start + length
        if section == 10:
            return data[start:pos]
    raise ValueError("missing Wasm code section")


if __name__ == "__main__":
    a, b = map(Path, sys.argv[1:])
    counts_a, sizes_a = summary(a)
    counts_b, sizes_b = summary(b)
    print("ELF .text sections named for a backend, before relocations (not the linked binary)")
    for name in sorted(sizes_a.keys() | sizes_b.keys()):
        def total(mapping):
            return sum(v for (backend, _), v in mapping.items() if backend == name)
        print(name, "base/trial sections", total(counts_a), total(counts_b),
              "exact matches", total(counts_a & counts_b),
              "bytes", sizes_a[name], sizes_b[name])
    if not sizes_a or not sizes_b:
        print("No separate backend sections found")
    if (a / "probe.wasm").exists():
        ca, cb = [wasm_code(d / "probe.wasm") for d in (a, b)]
        print("Wasm probe code section", len(ca), len(cb), "equal", ca == cb,
              "SHA256", hashlib.sha256(ca).hexdigest(), hashlib.sha256(cb).hexdigest())
