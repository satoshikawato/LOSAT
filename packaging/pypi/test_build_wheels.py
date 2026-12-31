"""Tests of build_wheels.py: what it packs, how it names it, and what it refuses.

No NCBI counterpart: LOSAT's own packaging tooling (.github/workflows/losat-wheels.yml runs them).
"""

from __future__ import annotations

import base64
import hashlib
import io
import json
import struct
import subprocess
import tarfile
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import build_wheels as packer

VERSION = "9.8.7"


def mach_o(command: int, version: int) -> bytes:
    """A Mach-O header with a load command before the one that names the oldest macOS."""
    first = struct.pack("<II8x", 0x19, 16)
    fields = (1, version, 0, 0) if command == 0x32 else (version, 0)
    second = struct.pack(f"<II{len(fields)}I", command, 8 + 4 * len(fields), *fields)
    return struct.pack("<8I", 0xFEEDFACF, 0, 0, 2, 2, len(first + second), 0, 0) + first + second


class Release(unittest.TestCase):
    def setUp(self) -> None:
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.archives = self.root / "archives"
        self.archives.mkdir()

    def archive(self, target: str, executable: bytes, recorded: bytes | None = None, version: str = VERSION,
                leave_out: str = "") -> Path:
        """An archive of the release's form, with its line in SHA256SUMS."""
        windows = "windows" in target
        folder = f"LOSAT-{VERSION}-{target}"
        binary = {"sha256": hashlib.sha256(recorded or executable).hexdigest(), "version": f"losat {version}"}
        files = {"losat.exe" if windows else "losat": executable, "README.md": b"readme\n",
                 "RELEASE-METADATA.json": json.dumps({"binary": binary}).encode(),
                 **{name: name.encode() for name in packer.LICENSE_FILES}}
        files.pop(leave_out, None)
        path = self.archives / (folder + (".zip" if windows else ".tar.gz"))
        if windows:
            with zipfile.ZipFile(path, "w") as bundle:
                for name, data in files.items():
                    bundle.writestr(f"{folder}/{name}", data)
        else:
            with tarfile.open(path, "w:gz") as bundle:
                for name, data in files.items():
                    member = tarfile.TarInfo(f"{folder}/{name}")
                    member.size = len(data)
                    bundle.addfile(member, io.BytesIO(data))
        with open(self.archives / "SHA256SUMS", "a") as sums:
            sums.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n")
        return path

    def pack(self, target: str, out: str = "out") -> Path:
        (self.root / out).mkdir(exist_ok=True)
        return packer.pack(self.archives, VERSION, target, "# The page\n\n{text}\n", self.root / out)


class PackTests(Release):
    def test_the_wheel_holds_the_archives_executable_as_a_script(self) -> None:
        self.archive("x86_64-pc-windows-msvc", b"MZ program")
        wheel = self.pack("x86_64-pc-windows-msvc")
        self.assertEqual(wheel.name, f"losat-{VERSION}-py3-none-win_amd64.whl")
        with zipfile.ZipFile(wheel) as bundle:
            info = f"losat-{VERSION}.dist-info"
            script = f"losat-{VERSION}.data/scripts/losat.exe"
            self.assertEqual(bundle.read(script), b"MZ program")
            self.assertEqual(bundle.getinfo(script).external_attr >> 16, 0o100755)
            self.assertEqual(sorted(bundle.namelist()), sorted(
                [script, *(f"{info}/{name}" for name in ("METADATA", "WHEEL", "RECORD")),
                 *(f"{info}/licenses/{name}" for name in packer.LICENSE_FILES)]))
            metadata = bundle.read(f"{info}/METADATA").decode()
            self.assertIn(f"Name: losat\nVersion: {VERSION}\n", metadata)
            for name in packer.LICENSE_FILES:
                self.assertIn(f"\nLicense-File: {name}\n", metadata)
            self.assertTrue(metadata.endswith("\n\n# The page\n\n{text}\n"))
            self.assertEqual(bundle.read(f"{info}/WHEEL").decode().splitlines()[2:],
                             ["Root-Is-Purelib: false", "Tag: py3-none-win_amd64"])

    def test_record_names_every_file_with_its_hash_and_size(self) -> None:
        self.archive("x86_64-pc-windows-msvc", b"MZ program")
        with zipfile.ZipFile(self.pack("x86_64-pc-windows-msvc")) as bundle:
            record = f"losat-{VERSION}.dist-info/RECORD"
            expected = [f"{record},,"]
            for name in set(bundle.namelist()) - {record}:
                data = bundle.read(name)
                digest = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).decode().rstrip("=")
                expected.append(f"{name},sha256={digest},{len(data)}")
            self.assertEqual(sorted(bundle.read(record).decode().splitlines()), sorted(expected))

    def test_no_entry_has_the_date_of_the_packing(self) -> None:
        self.archive("x86_64-pc-windows-msvc", b"MZ program")
        with zipfile.ZipFile(self.pack("x86_64-pc-windows-msvc")) as bundle:
            self.assertEqual({entry.date_time for entry in bundle.infolist()}, {(1980, 1, 1, 0, 0, 0)})

    def test_refuses_an_archive_with_another_hash_than_sha256sums(self) -> None:
        path = self.archive("x86_64-pc-windows-msvc", b"MZ program")
        path.write_bytes(path.read_bytes() + b"\0")
        with self.assertRaisesRegex(packer.PackError, "SHA256SUMS says"):
            self.pack("x86_64-pc-windows-msvc")

    def test_refuses_another_executable_than_the_metadatas(self) -> None:
        self.archive("x86_64-pc-windows-msvc", b"MZ program", recorded=b"MZ other")
        self.archive("x86_64-apple-darwin", mach_o(0x24, 0x000A0C00), version="9.8.6")
        for target in ("x86_64-pc-windows-msvc", "x86_64-apple-darwin"):
            with self.subTest(target), self.assertRaisesRegex(packer.PackError, "describes another executable"):
                self.pack(target)

    def test_refuses_a_missing_archive_and_a_missing_license(self) -> None:
        self.archive("x86_64-pc-windows-msvc", b"MZ program", leave_out="THIRD_PARTY_LICENSES")
        with self.assertRaisesRegex(packer.PackError, "does not hold .*THIRD_PARTY_LICENSES"):
            self.pack("x86_64-pc-windows-msvc")
        with self.assertRaisesRegex(packer.PackError, "no LOSAT-.*apple-darwin.tar.gz"):
            self.pack("aarch64-apple-darwin")


class TagTests(Release):
    def test_macos_tag_is_the_oldest_macos_of_the_load_commands(self) -> None:
        self.archive("aarch64-apple-darwin", mach_o(0x32, 0x000B0300))
        self.assertTrue(self.pack("aarch64-apple-darwin").name.endswith("-macosx_11_0_arm64.whl"))
        self.assertEqual(packer.macos_tag(mach_o(0x24, 0x000A0C00), "x86_64"), "macosx_10_12_x86_64")

    def linux_tag(self, *lines: str) -> str:
        listing = subprocess.CompletedProcess([], 0, stdout="\n".join(lines))
        with mock.patch.object(packer.subprocess, "run", return_value=listing):
            return packer.linux_tag(b"\x7fELF", "x86_64")

    def test_linux_tag_is_the_newest_glibc_version_needed(self) -> None:
        libc = " 0x0000000000000001 (NEEDED)             Shared library: [libc.so.6]"
        self.assertEqual(self.linux_tag(libc, "  Name: GLIBC_2.34  Flags: none", "  Name: GLIBC_2.4  Flags: none"),
                         "manylinux_2_34_x86_64")
        self.assertEqual(self.linux_tag(libc, "  Name: GLIBC_2.2.5  Flags: none"),
                         "manylinux_2_17_x86_64.manylinux2014_x86_64")

    def test_linux_tag_refuses_a_library_that_not_every_linux_has(self) -> None:
        with self.assertRaisesRegex(packer.PackError, "libzstd.so.1"):
            self.linux_tag(" 0x0000000000000001 (NEEDED)             Shared library: [libzstd.so.1]")


if __name__ == "__main__":
    unittest.main()
