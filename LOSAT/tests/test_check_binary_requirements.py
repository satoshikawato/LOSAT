#!/usr/bin/env python3
"""Tests for the system-requirements check of a built binary (`check_binary_requirements.py`).

No NCBI counterpart: release tooling. The files read are small ELF and PE images made here.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import struct
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_binary_requirements.py")
SPEC = importlib.util.spec_from_file_location("binary_requirements", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
br = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = br
SPEC.loader.exec_module(br)


class Strings:
    def __init__(self) -> None:
        self.data = b"\0"

    def add(self, text: str) -> int:
        offset = len(self.data)
        self.data += text.encode() + b"\0"
        return offset


def elf(needed: list[str], versions: dict[str, list[str]], imports: list[tuple[str, str | None]],
        defined: tuple[str, ...] = (), hidden: int = 0) -> bytes:
    """An ELF image with these DT_NEEDED entries, version needs per library, and imports by version.

    The imports named in `defined` get a section; `hidden` is set in every version index.
    """
    strings = Strings()
    dynamic = b"".join(struct.pack("<qQ", 1, strings.add(name)) for name in needed) + bytes(16)
    indexes: dict[str, int] = {}
    verneed = b""
    for position, (library, names) in enumerate(versions.items()):
        aux = b""
        for i, name in enumerate(names):
            indexes[name] = len(indexes) + 2
            aux += struct.pack("<IHHII", 0, 0, indexes[name] | hidden, strings.add(name),
                               16 if i + 1 < len(names) else 0)
        following = 16 + len(aux) if position + 1 < len(versions) else 0
        verneed += struct.pack("<HHIII", 1, len(names), strings.add(library), 16, following) + aux
    dynsym, versym = bytes(24), bytes(2)
    for name, version in imports:
        dynsym += struct.pack("<IBBHQQ", strings.add(name), 0x12, 0, int(name in defined), 0, 0)
        versym += struct.pack("<H", indexes[version] | hidden if version else 1)
    bodies = [(0, b""), (3, strings.data), (6, dynamic), (11, dynsym), (0x6FFFFFFF, versym)]
    if verneed:
        bodies.append((0x6FFFFFFE, verneed))
    body, headers = b"", b""
    for kind, data in bodies:
        headers += struct.pack("<IIQQQQIIQQ", 0, kind, 0, 0, 64 + len(body), len(data), 1, 0, 0, 0)
        body += data
    ident = b"\x7fELF" + bytes([2, 1, 1]) + bytes(9)
    header = ident + struct.pack("<HHIQQQIHHHHHH", 3, 0x3E, 1, 0, 0, 64 + len(body), 0, 64, 0, 0, 64, len(bodies), 0)
    return header + body + headers


def pe(imports: list[str], delayed: list[str] | None = None, table: bool = True) -> bytes:
    """A PE32+ image whose one section holds the import (and delay-load import) descriptors."""
    base, raw = 0x1000, 0x400
    sizes = (20 * (len(imports) + 1), 32 * (len(delayed or []) + 1))
    names = b""

    def name_rva(name: str) -> int:
        nonlocal names
        rva = base + sum(sizes) + len(names)
        names += name.encode() + b"\0"
        return rva

    section = b"".join(struct.pack("<IIIII", 1, 0, 0, name_rva(n), 1) for n in imports) + bytes(20)
    section += b"".join(struct.pack("<8I", 1, name_rva(n), 0, 0, 0, 0, 0, 0) for n in delayed or []) + bytes(32)
    section += names
    directories = [(0, 0)] * 16
    if table:
        directories[1] = (base, sizes[0])
    if delayed:
        directories[13] = (base + sizes[0], sizes[1])
    optional = struct.pack("<H", 0x20B) + bytes(106) + struct.pack("<I", 16)
    optional += b"".join(struct.pack("<II", *d) for d in directories)
    coff = struct.pack("<HHIIIHH", 0x8664, 1, 0, 0, 0, len(optional), 0x22)
    header = b".rdata\0\0" + struct.pack("<IIII", len(section), base, len(section), raw) + bytes(16)
    image = b"MZ" + bytes(0x3A) + struct.pack("<I", 0x40) + b"PE\0\0" + coff + optional + header
    return image.ljust(raw, b"\0") + section


GLIBC = {"libm.so.6": ["GLIBC_2.2.5"], "libc.so.6": ["GLIBC_2.3.4", "GLIBC_2.17"]}


def errors_of(data: bytes, glibc: str = "2.17") -> list[str]:
    return br.judge(br.read_needs(data), glibc)


class ElfTests(unittest.TestCase):
    def test_glibc_2_17_and_the_known_libm_functions_pass(self) -> None:
        data = elf(["libm.so.6", "libc.so.6", "libpthread.so.0", "libdl.so.2", "ld-linux-x86-64.so.2"], GLIBC,
                   [("pow", "GLIBC_2.2.5"), ("sin", "GLIBC_2.2.5"), ("memcpy", "GLIBC_2.17"), ("statx", None)])
        needs = br.read_needs(data)
        self.assertEqual(br.judge(needs), [])
        self.assertEqual(needs.libm, ["pow", "sin"])
        self.assertTrue(br.report("x", needs).endswith("\tglibc=2.17\tlibm=pow,sin"))

    def test_a_newer_glibc_fails(self) -> None:
        data = elf(["libc.so.6"], {"libc.so.6": ["GLIBC_2.4", "GLIBC_2.34"]}, [("stat", "GLIBC_2.34")])
        self.assertEqual(errors_of(data), ["needs GLIBC_2.34, newer than glibc 2.17"])
        self.assertEqual(errors_of(data, "2.34"), [])

    def test_a_version_that_is_not_a_number_fails(self) -> None:
        data = elf(["libc.so.6"], {"libc.so.6": ["GLIBC_2.2.5", "GLIBC_ABI_DT_RELR"]}, [])
        self.assertEqual(errors_of(data), ["needs GLIBC_ABI_DT_RELR, newer than glibc 2.17"])

    def test_another_library_fails(self) -> None:
        data = elf(["libgcc_s.so.1", "libc.so.6"], {"libgcc_s.so.1": ["GCC_3.0"], **GLIBC}, [])
        self.assertEqual(errors_of(data), ["needs the shared library libgcc_s.so.1"])

    def test_another_libm_function_fails(self) -> None:
        errors = errors_of(elf(["libm.so.6", "libc.so.6"], GLIBC, [("exp", "GLIBC_2.2.5"), ("pow", "GLIBC_2.2.5")]))
        self.assertEqual(len(errors), 1)
        self.assertIn("calls exp of the system's libm", errors[0])

    def test_a_symbol_defined_here_is_not_an_import(self) -> None:
        data = elf(["libm.so.6", "libc.so.6"], GLIBC, [("signgam", "GLIBC_2.2.5"), ("pow", "GLIBC_2.2.5")],
                   defined=("signgam",))
        self.assertEqual(br.read_needs(data).libm, ["pow"])

    def test_the_hidden_bit_of_a_version_is_no_part_of_its_index(self) -> None:
        data = elf(["libm.so.6", "libc.so.6"], GLIBC, [("exp", "GLIBC_2.2.5")], hidden=0x8000)
        self.assertEqual(br.read_needs(data).libm, ["exp"])

    def test_no_symbol_versions_fails(self) -> None:
        with self.assertRaisesRegex(br.Unreadable, "no symbol versions"):
            br.read_needs(elf(["libm.so.6", "libc.so.6"], {}, [("exp", None)]))
        # The version needs are there, the version indexes (section 4) are not.
        data = bytearray(elf(["libm.so.6", "libc.so.6"], GLIBC, [("exp", "GLIBC_2.2.5")]))
        struct.pack_into("<I", data, struct.unpack_from("<Q", data, 40)[0] + 4 * 64 + 4, 1)
        with self.assertRaisesRegex(br.Unreadable, "no symbol versions"):
            br.read_needs(bytes(data))

    def test_another_class_byte_order_or_machine_fails(self) -> None:
        for offset, value, message in ((4, 1, "64-bit little-endian"), (5, 2, "64-bit little-endian"),
                                       (18, 0x28, "unknown machine 0x28")):
            data = bytearray(elf(["libc.so.6"], GLIBC, []))
            data[offset] = value
            with self.subTest(offset=offset), self.assertRaisesRegex(br.Unreadable, message):
                br.read_needs(bytes(data))

    def test_no_dynamic_section_fails(self) -> None:
        data = bytearray(elf(["libc.so.6"], GLIBC, []))
        table = struct.unpack_from("<Q", data, 40)[0]
        struct.pack_into("<I", data, table + 2 * 64 + 4, 1)
        with self.assertRaisesRegex(br.Unreadable, "no dynamic section"):
            br.read_needs(bytes(data))


class PeTests(unittest.TestCase):
    def test_system_dlls_pass(self) -> None:
        data = pe(["KERNEL32.dll", "ntdll.dll", "api-ms-win-core-synch-l1-2-0.dll", "bcryptprimitives.dll"],
                  delayed=["USERENV.dll"])
        self.assertEqual(errors_of(data), [])
        self.assertEqual(len(br.read_needs(data).libraries), 5)

    def test_any_other_dll_fails(self) -> None:
        for name in ("libwinpthread-1.dll", "zlib1.dll", "mfc140u.dll"):
            with self.subTest(name=name):
                for data in (pe(["KERNEL32.dll", name]), pe(["KERNEL32.dll"], delayed=[name])):
                    self.assertEqual(errors_of(data), [f"needs {name}, which is not in WINDOWS_LIBRARIES"])

    def test_the_c_and_cpp_runtime_dlls_fail(self) -> None:
        for name in ("VCRUNTIME140.dll", "vcruntime140_1.dll", "MSVCP140.dll", "MSVCR120.dll",
                     "concrt140.dll", "ucrtbase.dll", "api-ms-win-crt-math-l1-1-0.dll"):
            with self.subTest(name=name):
                for data in (pe(["KERNEL32.dll", name]), pe(["KERNEL32.dll"], delayed=[name])):
                    errors = errors_of(data)
                    self.assertEqual(len(errors), 1)
                    self.assertIn(f"needs {name}: link the C runtime statically", errors[0])

    def test_no_import_table_fails(self) -> None:
        with self.assertRaisesRegex(br.Unreadable, "no import table"):
            br.read_needs(pe(["KERNEL32.dll"], table=False))
        with self.assertRaisesRegex(br.Unreadable, "or an empty one"):
            br.read_needs(pe([], delayed=["KERNEL32.dll"]))

    def test_a_file_cut_before_or_in_its_import_table_fails(self) -> None:
        data = pe(["VCRUNTIME140.dll"])
        for size in (0x400, 0x400 + 10, 0x400 + 20):
            with self.subTest(size=size), self.assertRaisesRegex(br.Unreadable, "cut or damaged file|no string"):
                br.read_needs(data[:size])

    def test_a_section_past_the_end_of_the_file_fails(self) -> None:
        data = bytearray(pe(["KERNEL32.dll"]))
        # SizeOfRawData one byte past the end
        struct.pack_into("<I", data, 0x158, len(data) - 0x400 + 1)
        with self.assertRaisesRegex(br.Unreadable, "a section ends after the end"):
            br.read_needs(bytes(data))

    def test_an_unknown_machine_fails(self) -> None:
        data = bytearray(pe(["KERNEL32.dll"]))
        struct.pack_into("<H", data, 0x44, 0x1C0)
        with self.assertRaisesRegex(br.Unreadable, "unknown machine 0x1c0"):
            br.read_needs(bytes(data))


class CommandTests(unittest.TestCase):
    def run_main(self, *files: bytes) -> tuple[int, str, str]:
        with tempfile.TemporaryDirectory() as tmp:
            paths = [Path(tmp) / f"losat{index}" for index in range(len(files))]
            for path, data in zip(paths, files):
                path.write_bytes(data)
            out, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                status = br.main([str(path) for path in paths])
            return status, out.getvalue(), err.getvalue()

    def test_exit_status(self) -> None:
        status, out, err = self.run_main(pe(["KERNEL32.dll"]))
        self.assertEqual((status, err), (0, ""))
        self.assertIn("libraries=KERNEL32.dll", out)
        status, out, err = self.run_main(pe(["VCRUNTIME140.dll"]))
        self.assertEqual(status, 1)
        self.assertIn("needs VCRUNTIME140.dll", err)
        self.assertNotIn("check passed", out)

    def test_one_bad_file_among_good_ones_fails(self) -> None:
        good, bad = pe(["KERNEL32.dll"]), pe(["VCRUNTIME140.dll"])
        for files in ((bad, good), (good, bad)):
            status, out, _ = self.run_main(*files)
            self.assertEqual(status, 1)
            self.assertNotIn("check passed", out)

    def test_an_unreadable_file_fails(self) -> None:
        for data in (b"", b"#!/bin/sh\n", b"\x7fELF", elf(["libc.so.6"], GLIBC, [])[:200], b"MZ" + bytes(80)):
            with self.subTest(size=len(data)):
                status, _, err = self.run_main(data)
                self.assertEqual(status, 1)
                self.assertIn("FAIL", err)


if __name__ == "__main__":
    unittest.main()
