#!/usr/bin/env python3
"""Check what a built `losat` needs from the system it runs on.

No NCBI counterpart: the needs of LOSAT's release files. A release binary must start on a system
where nothing was installed for it, so this check reads the built file itself (Python's standard
library only: a Windows runner has no `readelf`) and fails on a need outside these limits.

- ELF (Linux, 64-bit little-endian): no symbol version of glibc newer than `--glibc` (2.17 by
  default, as the wheels); no shared library outside `LINUX_LIBRARIES` (so no `libgcc_s.so.1`);
  no function of the system's `libm` outside `LIBM_FUNCTIONS`, so that a new platform math
  function, whose results could differ between systems, is seen here.
- PE (Windows, 64-bit): no DLL outside `WINDOWS_LIBRARIES` in the import table or the delay-load
  import table; so none of the Visual C++ Redistributable and none of the Universal C Runtime.

A file whose needs cannot be read (another format or machine, cut, no dynamic section, no version
sections, no import table or an empty one) fails.

Usage: python3 LOSAT/tests/check_binary_requirements.py <binary>...
"""

from __future__ import annotations

import argparse
import re
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

DEFAULT_GLIBC = "2.17"
# No NCBI counterpart: the libraries of glibc itself, which every glibc system has.
LINUX_LIBRARIES = frozenset({
    "libc.so.6", "libm.so.6", "libpthread.so.0", "libdl.so.2",
    "ld-linux-x86-64.so.2", "ld-linux-aarch64.so.1",
})
# No NCBI counterpart: `pow` is the progress bar's (crate indicatif); `sin` is in the branch x < 0
# of `s_ln_gamma` (LOSAT/src/stats/sum_statistics.rs), which its callers never take. No report
# value comes from either.
LIBM_FUNCTIONS = frozenset({"pow", "sin"})
# No NCBI counterpart: the DLLs of Windows itself that losat.exe needs, in lower case. Add a name
# only if every supported Windows has it without an installation, Server Core included.
WINDOWS_LIBRARIES = frozenset({
    "kernel32.dll", "ntdll.dll", "bcryptprimitives.dll", "userenv.dll",
    "api-ms-win-core-synch-l1-2-0.dll",
})
# The DLLs that `+crt-static` replaces: only the message differs.
C_RUNTIME_DLL_RE = re.compile(r"^(?:vcruntime|msvcp|msvcr|concrt|ucrtbase|api-ms-win-crt-)", re.IGNORECASE)

SHT_DYNAMIC, SHT_DYNSYM = 6, 11
SHT_GNU_VERNEED, SHT_GNU_VERSYM = 0x6FFFFFFE, 0x6FFFFFFF
DT_NULL, DT_NEEDED = 0, 1
MACHINES = {0x3E: "x86_64", 0xB7: "aarch64"}
PE_MACHINES = {0x8664: "x86_64", 0xAA64: "aarch64"}


class Unreadable(Exception):
    """The file's needs cannot be read."""


@dataclass
class Needs:
    kind: str
    arch: str
    libraries: list[str] = field(default_factory=list)
    # ELF only: (library, version) pairs, and the imported functions of libm.so.6.
    versions: list[tuple[str, str]] = field(default_factory=list)
    libm: list[str] = field(default_factory=list)


def machine_name(names: dict[int, str], machine: int) -> str:
    if machine not in names:
        raise Unreadable(f"unknown machine {machine:#x}")
    return names[machine]


def c_string(data: bytes, offset: int) -> str:
    end = data.find(b"\0", offset)
    if offset < 0 or end < 0:
        raise Unreadable(f"no string at offset {offset}")
    return data[offset:end].decode("utf-8", "replace")


def read_elf(data: bytes) -> Needs:
    if data[4] != 2 or data[5] != 1:
        raise Unreadable("not a 64-bit little-endian ELF file")
    machine = struct.unpack_from("<H", data, 18)[0]
    needs = Needs("ELF", machine_name(MACHINES, machine))
    section_table = struct.unpack_from("<Q", data, 40)[0]
    entry_size, count = struct.unpack_from("<HH", data, 58)
    sections = []
    for index in range(count):
        # sh_name, sh_type, sh_flags, sh_addr, sh_offset, sh_size, sh_link, sh_info, ...
        fields = struct.unpack_from("<IIQQQQIIQQ", data, section_table + index * entry_size)
        sections.append({"type": fields[1], "offset": fields[4], "size": fields[5], "link": fields[6]})

    def one(kind: int) -> dict[str, int] | None:
        return next((s for s in sections if s["type"] == kind), None)

    def string(section: dict[str, int], offset: int) -> str:
        return c_string(data, sections[section["link"]]["offset"] + offset)

    dynamic, dynsym = one(SHT_DYNAMIC), one(SHT_DYNSYM)
    if dynamic is None or dynsym is None:
        raise Unreadable("no dynamic section or no dynamic symbols: not a dynamically linked ELF file")
    for offset in range(dynamic["offset"], dynamic["offset"] + dynamic["size"], 16):
        tag, value = struct.unpack_from("<qQ", data, offset)
        if tag == DT_NULL:
            break
        if tag == DT_NEEDED:
            needs.libraries.append(string(dynamic, value))

    verneed, versym = one(SHT_GNU_VERNEED), one(SHT_GNU_VERSYM)
    if needs.libraries and (verneed is None or versym is None):
        raise Unreadable("no symbol versions: the glibc version and the libm functions are unknown")
    # Version index -> library, from the chains of Verneed (one per library) and Vernaux.
    version_library: dict[int, str] = {}
    offset = verneed["offset"] if verneed else None
    while verneed and offset is not None:
        _, aux_count, file_name, aux, following = struct.unpack_from("<HHIII", data, offset)
        library = string(verneed, file_name)
        aux_offset = offset + aux
        for _ in range(aux_count):
            _, _, index, name, next_aux = struct.unpack_from("<IHHII", data, aux_offset)
            needs.versions.append((library, string(verneed, name)))
            version_library[index & 0x7FFF] = library
            aux_offset += next_aux
        offset = offset + following if following else None

    for index in range(1, dynsym["size"] // 24 if versym else 0):
        name, _, _, section_index = struct.unpack_from("<IBBH", data, dynsym["offset"] + index * 24)
        version = struct.unpack_from("<H", data, versym["offset"] + index * 2)[0] & 0x7FFF
        if section_index == 0 and version_library.get(version) == "libm.so.6":
            needs.libm.append(string(dynsym, name))
    return needs


def read_pe(data: bytes) -> Needs:
    header = struct.unpack_from("<I", data, 0x3C)[0]
    if data[header:header + 4] != b"PE\0\0":
        raise Unreadable("no PE header")
    machine, section_count = struct.unpack_from("<HH", data, header + 4)
    optional_size = struct.unpack_from("<H", data, header + 20)[0]
    optional = header + 24
    if struct.unpack_from("<H", data, optional)[0] != 0x20B:
        raise Unreadable("not a 64-bit PE file")
    needs = Needs("PE", machine_name(PE_MACHINES, machine))
    sections = []
    for index in range(section_count):
        # VirtualSize, VirtualAddress, SizeOfRawData, PointerToRawData
        sections.append(struct.unpack_from("<IIII", data, optional + optional_size + index * 40 + 8))
    if any(raw + raw_size > len(data) for _, _, raw_size, raw in sections):
        raise Unreadable("cut or damaged file: a section ends after the end of the file")

    def file_offset(rva: int) -> int:
        for _, address, raw_size, raw in sections:
            if address <= rva < address + raw_size:
                return raw + rva - address
        raise Unreadable(f"address {rva:#x} is in no section")

    directory_count = struct.unpack_from("<I", data, optional + 108)[0]

    def descriptors(directory: int, size: int, name_field: int) -> bool:
        """The DLL names of one directory's descriptors, which an all-zero one ends."""
        if directory >= directory_count:
            return False
        rva = struct.unpack_from("<I", data, optional + 112 + directory * 8)[0]
        if rva == 0:
            return False
        offset = file_offset(rva)
        while any(struct.unpack_from(f"{size}s", data, offset)[0]):
            needs.libraries.append(c_string(data, file_offset(struct.unpack_from("<I", data, offset + name_field)[0])))
            offset += size
        return bool(needs.libraries)

    if not descriptors(1, 20, 12):
        raise Unreadable("no import table, or an empty one")
    descriptors(13, 32, 4)
    return needs


def read_needs(data: bytes) -> Needs:
    try:
        if data[:4] == b"\x7fELF":
            return read_elf(data)
        if data[:2] == b"MZ":
            return read_pe(data)
    except (struct.error, IndexError) as error:
        raise Unreadable(f"cut or damaged file: {error}") from error
    raise Unreadable("neither an ELF nor a PE file")


def version_key(text: str) -> tuple[int, ...] | None:
    """`2.17` as (2, 17); None for a name that is not a number (`PRIVATE`, `ABI_DT_RELR`)."""
    return tuple(map(int, text.split("."))) if re.fullmatch(r"\d+(?:\.\d+)*", text) else None


def glibc_versions(needs: Needs) -> list[str]:
    """The glibc versions needed, oldest first; names that are not numbers last."""
    names = {v[len("GLIBC_"):] for _, v in needs.versions if v.startswith("GLIBC_")}
    return sorted(names, key=lambda v: (version_key(v) is None, version_key(v) or (), v))


def judge(needs: Needs, glibc: str = DEFAULT_GLIBC) -> list[str]:
    errors = []
    if needs.kind == "PE":
        for name in needs.libraries:
            if C_RUNTIME_DLL_RE.match(name):
                errors.append(f"needs {name}: link the C runtime statically (`+crt-static`, LOSAT/.cargo/config.toml)")
            elif name.lower() not in WINDOWS_LIBRARIES:
                errors.append(f"needs {name}, which is not in WINDOWS_LIBRARIES")
        return errors
    limit = version_key(glibc)
    assert limit is not None
    for name in needs.libraries:
        if name not in LINUX_LIBRARIES:
            errors.append(f"needs the shared library {name}")
    for version in glibc_versions(needs):
        key = version_key(version)
        if key is None or key > limit:
            errors.append(f"needs GLIBC_{version}, newer than glibc {glibc}")
    for name in needs.libm:
        if name not in LIBM_FUNCTIONS:
            errors.append(f"calls {name} of the system's libm (LOSAT/src/utils/glibc_fma_libm.rs is LOSAT's own)")
    return errors


def report(binary: str, needs: Needs) -> str:
    text = f"{binary}\t{needs.kind} {needs.arch}\tlibraries={','.join(needs.libraries)}"
    if needs.kind == "ELF":
        versions = glibc_versions(needs)
        text += f"\tglibc={versions[-1] if versions else 'none'}\tlibm={','.join(sorted(needs.libm)) or 'none'}"
    return text


def glibc_argument(text: str) -> str:
    if version_key(text) is None:
        raise argparse.ArgumentTypeError(f"{text!r} is not a version such as {DEFAULT_GLIBC}")
    return text


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("binary", type=Path, nargs="+")
    parser.add_argument("--glibc", type=glibc_argument, default=DEFAULT_GLIBC,
                        help="newest glibc version an ELF file may need (default: %(default)s)")
    args = parser.parse_args(argv)
    failed = False
    for binary in args.binary:
        try:
            needs = read_needs(binary.read_bytes())
        except Unreadable as error:
            errors = [str(error)]
        else:
            print(report(str(binary), needs))
            errors = judge(needs, args.glibc)
        for error in errors:
            print(f"FAIL {binary}: {error}", file=sys.stderr)
        failed = failed or bool(errors)
    if not failed:
        print("system requirements: check passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
