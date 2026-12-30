#!/usr/bin/env python3
"""Leave the function names out of a built `losat`, the last step before a release file is packed.

No NCBI counterpart: the size of LOSAT's release files. The linker writes a table of function names
that no search reads (6 % of v0.2.0's Linux x86_64 `losat`). `LOSAT/tests/check_fp_contract.py` and
profilers read it, so the build keeps it, and it goes here, after the checks of the built file. A crash
report of the new file holds no names: `RUST_BACKTRACE=1` lists no frame, `RUST_BACKTRACE=full` lists
addresses, and a Wasm trap shows function numbers.

`rust-objcopy` of the toolchain that built the file (part of rustup's `rustc` component on every host)
takes the names out of an ELF, Mach-O or Wasm file and signs a signed Mach-O file again (ad hoc, as
the linker does). An .exe of MSVC's linker holds none (they are in the .pdb file, which no archive
holds) and is copied; one that holds a symbol table is refused.

Then the two files are compared: everything that the system loads must be the same bytes at the same
addresses, no symbol table (ELF), local name (Mach-O) or name section (Wasm) may be left, and a Mach-O
signature must fit the new file. Any other result fails, and nothing is written.

Usage: python3 scripts/strip_release_binary.py <built file> <new file>
Prints a JSON record: the hash and size of both files, and the command.
"""

from __future__ import annotations

import hashlib
import json
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

# Kept besides what is loaded: the note of the compilers that made the file.
OPTIONS = {
    "ELF": ("--strip-all", "--keep-section=.comment"),
    "Mach-O": ("--strip-all",),
    "Wasm": ("--strip-all", "--keep-section=producers"),
}
MAGIC = {b"\x7fELF": "ELF", b"\xcf\xfa\xed\xfe": "Mach-O", b"\0asm": "Wasm"}

SHT_SYMTAB, PT_LOAD = 2, 1
LC_SYMTAB, LC_DYSYMTAB, LC_SEGMENT_64, LC_CODE_SIGNATURE = 0x2, 0xB, 0x19, 0x1D
# Load commands that hold (offset, size) pairs of data which the loader reads: the older bind tables
# (LC_DYLD_INFO, LC_DYLD_INFO_ONLY), the chained fixups and the exports.
DYLD_DATA = {0x22: 5, 0x80000022: 5, 0x80000034: 1, 0x80000033: 1}
# Load commands that hold only an (offset, size) pair into __LINKEDIT: split info, function starts,
# data in code, code signing requirements, linker optimization hints, atom info.
LINKEDIT_OFFSETS = (0x1E, 0x26, 0x29, 0x2B, 0x2E, 0x36)
N_STAB, N_TYPE, N_EXT, N_UNDF = 0xE0, 0x0E, 0x01, 0x0


class StripFailure(Exception):
    """The names cannot be taken out, or the result differs in more than the names."""


def file_format(data: bytes) -> str:
    if data[:2] == b"MZ":
        return "PE"
    try:
        return MAGIC[data[:4]]
    except KeyError:
        raise StripFailure("not an ELF, Mach-O, PE or Wasm file") from None


def elf_parts(data: bytes) -> tuple[dict[str, bytes], int]:
    """What the kernel and the loader map, and the number of symbol tables."""
    if data[4:6] != b"\x02\x01":
        raise StripFailure("not a 64-bit little-endian ELF file")
    header = bytearray(data[:64])
    phoff, shoff = struct.unpack_from("<QQ", header, 0x20)
    phentsize, phnum, shentsize, shnum = struct.unpack_from("<HHHH", header, 0x36)
    # Where the section headers are: no loader reads them.
    header[0x28:0x30] = bytes(8)
    header[0x3A:0x40] = bytes(6)
    image = bytes(header) + data[64:]
    parts = {"header": bytes(header), "program headers": data[phoff : phoff + phentsize * phnum]}
    for index in range(phnum):
        kind, _, offset, _, _, size = struct.unpack_from("<IIQQQQ", data, phoff + phentsize * index)
        if kind == PT_LOAD:
            parts[f"segment {index}"] = image[offset : offset + size]
    kinds = [struct.unpack_from("<I", data, shoff + shentsize * index + 4)[0] for index in range(shnum)]
    return parts, kinds.count(SHT_SYMTAB)


def macho_parts(data: bytes) -> tuple[dict[str, bytes], int]:
    """What the kernel and dyld map, and the number of names that dyld does not need."""
    count, size = struct.unpack_from("<II", data, 16)
    parts = {"header": data[:32]}
    names, at = 0, 32
    for index in range(count):
        command, length = struct.unpack_from("<II", data, at)
        body = data[at : at + length]
        label = f"load command {index} ({command:#x})"
        if command == LC_SEGMENT_64:
            name = body[8:24].rstrip(b"\0").decode()
            if name == "__LINKEDIT":
                body = body[:32]  # Its size changes with the names in it; what dyld reads is below.
            else:
                offset, filled = struct.unpack_from("<QQ", body, 40)
                start = max(offset, 32 + size) if filled else offset
                parts[name] = data[start : offset + filled]
        elif command in DYLD_DATA:
            for pair in range(DYLD_DATA[command]):
                offset, filled = struct.unpack_from("<II", body, 8 + 8 * pair)
                parts[f"{label} data {pair}"] = data[offset : offset + filled]
            body = body[:8]
        elif command == LC_SYMTAB:
            symbols, number = struct.unpack_from("<II", body, 8)
            for entry in range(number):
                kind = data[symbols + 16 * entry + 4]
                names += bool(kind & N_STAB) or (kind & N_TYPE != N_UNDF and not kind & N_EXT)
            body = body[:8]
        elif command == LC_CODE_SIGNATURE:
            check_signature(data, *struct.unpack_from("<II", body, 8))
            body = body[:8]
        elif command == LC_DYSYMTAB or command in LINKEDIT_OFFSETS:
            body = body[:8]  # Offsets into __LINKEDIT.
        parts[label] = body
        at += length
    return parts, names


def check_signature(data: bytes, offset: int, length: int) -> None:
    """The page hashes of an ad hoc signature: macOS on Apple silicon ends a program that fails them."""
    if offset + length != len(data):
        raise StripFailure("the code signature is not the end of the file")
    for index in range(struct.unpack_from(">I", data, offset + 8)[0]):
        blob = offset + struct.unpack_from(">I", data, offset + 16 + 8 * index)[0]
        if data[blob : blob + 4] != b"\xfa\xde\x0c\x02":
            continue
        hashes, pages, limit = (struct.unpack_from(">I", data, blob + at)[0] for at in (16, 28, 32))
        size, kind, _, shift = data[blob + 36 : blob + 40]
        if (size, kind, limit) != (32, 2, offset):
            raise StripFailure("the code signature is not SHA-256 over the whole file")
        for page in range(pages):
            signed = data[page << shift : min(limit, (page + 1) << shift)]
            at = blob + hashes + size * page
            if hashlib.sha256(signed).digest() != data[at : at + size]:
                raise StripFailure(f"the code signature does not fit page {page}")
        return
    raise StripFailure("the code signature has no code directory")


def wasm_parts(data: bytes) -> tuple[dict[str, bytes], int]:
    """Every section but the names, in order, and the number of name sections."""

    def number(at: int) -> tuple[int, int]:
        value = shift = 0
        while True:
            byte = data[at]
            value |= (byte & 0x7F) << shift
            at, shift = at + 1, shift + 7
            if byte < 0x80:
                return value, at

    parts, names, at = {"header": data[:8]}, 0, 8
    while at < len(data):
        kind = data[at]
        size, start = number(at + 1)
        name = b""
        if kind == 0:
            length, text = number(start)
            name = data[text : text + length]
        if name == b"name":
            names += 1
        else:
            parts[f"section {len(parts)} ({kind} {name.decode()})"] = data[start : start + size]
        at = start + size
    return parts, names


PARTS = {"ELF": elf_parts, "Mach-O": macho_parts, "Wasm": wasm_parts}


def check(built: bytes, stripped: bytes) -> None:
    """Fail unless `stripped` is `built` without its names."""
    parts = PARTS[file_format(built)]
    before, _ = parts(built)
    after, names = parts(stripped)
    changed = sorted(label for label in before.keys() | after.keys() if before.get(label) != after.get(label))
    if changed:
        raise StripFailure(f"more than the names changed: {', '.join(changed)}")
    if names:
        raise StripFailure("the names are still there")


def strip(built: Path, output: Path) -> dict[str, object]:
    """Write `built` without its function names to `output`; return the record of the step."""
    data = built.read_bytes()
    kind = file_format(data)
    record: dict[str, object] = {"input_sha256": hashlib.sha256(data).hexdigest(), "input_size": len(data)}
    if kind == "PE":
        (header,) = struct.unpack_from("<I", data, 0x3C)
        if struct.unpack_from("<I", data, header + 16)[0]:
            raise StripFailure("an .exe with a symbol table: only MSVC's linker makes LOSAT's")
        result, record["command"] = data, None
    else:
        toolchain = subprocess.run(["rustc", "-vV"], check=True, capture_output=True, text=True).stdout
        host = next(line.removeprefix("host: ") for line in toolchain.splitlines() if line.startswith("host: "))
        sysroot = subprocess.run(["rustc", "--print", "sysroot"], check=True, capture_output=True, text=True)
        lib = Path(sysroot.stdout.strip()) / "lib"
        tool = lib / "rustlib" / host / "bin/rust-objcopy"
        # On Linux the tool looks for libLLVM in rustlib/<host>/lib, where only rustup's `llvm-tools`
        # component puts a copy; rustc's own is in lib.
        paths = [str(lib), *filter(None, [os.environ.get("LD_LIBRARY_PATH")])]
        env = {**os.environ, "LD_LIBRARY_PATH": os.pathsep.join(paths)}
        with tempfile.TemporaryDirectory(prefix="losat-strip-") as folder:
            # The new signature of a Mach-O file names the file it is written to.
            target = Path(folder) / output.name
            subprocess.run([str(tool), *OPTIONS[kind], str(built), str(target)], check=True, env=env)
            result = target.read_bytes()
        check(data, result)
        record["command"] = " ".join(("rust-objcopy", *OPTIONS[kind]))
    output.write_bytes(result)
    output.chmod(0o755)
    return {**record, "sha256": hashlib.sha256(result).hexdigest(), "size": len(result)}


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print("usage: strip_release_binary.py <built file> <new file>", file=sys.stderr)
        return 2
    try:
        print(json.dumps(strip(Path(argv[0]), Path(argv[1])), indent=2))
    except (OSError, StripFailure, subprocess.SubprocessError) as error:
        print(f"strip_release_binary.py: {argv[0]}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
