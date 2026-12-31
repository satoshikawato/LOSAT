#!/usr/bin/env python3
"""Pack the native executables of a LOSAT release as the wheels of the PyPI project `losat`.

No NCBI counterpart: LOSAT's own packaging (.github/workflows/losat-wheels.yml runs it).

Nothing is compiled. Each wheel holds the executable of one archive of the GitHub release, byte for
byte, as a script (`losat-<version>.data/scripts/`), which pip puts into the environment's `bin`
(Windows: `Scripts`) folder, and the archive's license files. There is no Python code in it: `losat`
starts as it does from the archive, and one wheel per platform serves every Python 3.

An archive is taken only with the SHA-256 that the release's SHA256SUMS gives it, and its executable
only with the SHA-256 of the archive's RELEASE-METADATA.json. The machine of the platform tag is the
archive's; the oldest system in it is read from the executable:

- Linux: the newest glibc symbol version it needs (`readelf`): manylinux_2_34 for v0.2.0,
  manylinux_2_17 (also under its older name manylinux2014) for an executable that needs glibc 2.17;
- macOS: the oldest macOS of its load commands.

Windows has one tag, win_amd64, which names no oldest version.

The same archives and description always give the same wheels: fixed order, dates and modes.

Usage: build_wheels.py --archives DIR --description README.md --out DIR vX.Y.Z
DIR holds SHA256SUMS and the five native archives of the release.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import io
import json
import re
import struct
import subprocess
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path

# The native targets of a release and the machine name of their wheel tags.
TARGETS = {
    "x86_64-unknown-linux-gnu": "x86_64",
    "aarch64-unknown-linux-gnu": "aarch64",
    "x86_64-apple-darwin": "x86_64",
    "aarch64-apple-darwin": "arm64",
    "x86_64-pc-windows-msvc": "amd64",
}
LICENSE_FILES = ("LICENSE", "THIRD_PARTY_NOTICES", "THIRD_PARTY_LICENSES")
# The libraries that auditwheel's manylinux policies allow and that a LOSAT release may need.
LINUX_LIBRARIES = frozenset({
    "libc.so.6", "libm.so.6", "libpthread.so.0", "libdl.so.2", "libgcc_s.so.1",
    "ld-linux-x86-64.so.2", "ld-linux-aarch64.so.1",
})
REPOSITORY = "https://github.com/satoshikawato/LOSAT"
METADATA = """\
Metadata-Version: 2.4
Name: losat
Version: {version}
Summary: The losat command: an independent Rust reimplementation of the local search programs and database tools of NCBI BLAST+ 2.17.0
Keywords: blast,bioinformatics,alignment,genomics
Classifier: Environment :: Console
Classifier: Programming Language :: Rust
Classifier: Topic :: Scientific/Engineering :: Bio-Informatics
License-Expression: MIT
{license_files}
Project-URL: Homepage, {repository}
Project-URL: Documentation, https://satoshikawato.github.io/LOSAT/
Project-URL: Changelog, {repository}/blob/main/CHANGELOG.md
Project-URL: Issues, {repository}/issues
Description-Content-Type: text/markdown

{description}"""


class PackError(RuntimeError):
    """A release file that is missing or is not what the release says it is."""


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def archive_files(archive: bytes, folder: str) -> dict[str, bytes]:
    """The files right under `folder` of a .zip or .tar.gz archive, by name; nothing is unpacked."""
    found = {}
    if archive[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(archive)) as bundle:
            for name in bundle.namelist():
                found[name] = bundle.read(name)
    else:
        with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as bundle:
            for member in bundle:
                if member.isfile():
                    found[member.name] = bundle.extractfile(member).read()
    prefix = folder + "/"
    return {name[len(prefix):]: data for name, data in found.items() if name.startswith(prefix)}


def linux_tag(executable: bytes, machine: str) -> str:
    """manylinux_2_<n>_<machine> for the newest glibc symbol version `executable` needs."""
    with tempfile.NamedTemporaryFile() as file:
        file.write(executable)
        file.flush()
        listing = subprocess.run(["readelf", "--wide", "--dynamic", "--version-info", file.name],
                                 check=True, capture_output=True, text=True).stdout
    unknown = set(re.findall(r"\(NEEDED\)\s+Shared library: \[(.+?)\]", listing)) - LINUX_LIBRARIES
    if unknown:
        raise PackError(f"the executable needs libraries that manylinux does not name: {sorted(unknown)}")
    versions = [int(minor) for minor in re.findall(r"Name: GLIBC_2\.(\d+)", listing)]
    if not versions:
        raise PackError("the executable names no glibc symbol version")
    minor = max(17, *versions)
    # pip before 20.3 knows glibc 2.17's tag only by its older name.
    older_name = f".manylinux2014_{machine}" if minor == 17 else ""
    return f"manylinux_2_{minor}_{machine}{older_name}"


def macos_tag(executable: bytes, machine: str) -> str:
    """macosx_<major>_<minor>_<machine> for the oldest macOS in the Mach-O load commands."""
    if executable[:4] != b"\xcf\xfa\xed\xfe":
        raise PackError("the executable is no 64-bit Mach-O file")
    count, offset = struct.unpack_from("<I", executable, 16)[0], 32
    for _ in range(count):
        command, size = struct.unpack_from("<II", executable, offset)
        # LC_BUILD_VERSION holds the platform before the version, LC_VERSION_MIN_MACOSX does not.
        if command in (0x32, 0x24):
            version = struct.unpack_from("<I", executable, offset + (12 if command == 0x32 else 8))[0]
            major, minor = version >> 16, version >> 8 & 0xFF
            # From macOS 11 on, tags name the major version alone (minor 0).
            return f"macosx_{major}_{minor if major == 10 else 0}_{machine}"
        offset += size
    raise PackError("the executable does not name the oldest macOS it runs on")


def platform_tag(target: str, executable: bytes) -> str:
    machine = TARGETS[target]
    if "linux" in target:
        return linux_tag(executable, machine)
    if "darwin" in target:
        return macos_tag(executable, machine)
    return f"win_{machine}"


def write_wheel(out: Path, version: str, tag: str, executable: tuple[str, bytes], licenses: dict[str, bytes],
                description: str) -> Path:
    """The wheel `losat-<version>-py3-none-<tag>.whl` in `out`."""
    info = f"losat-{version}.dist-info"
    metadata = METADATA.format(version=version, repository=REPOSITORY, description=description,
                               license_files="\n".join(f"License-File: {name}" for name in licenses))
    wheel = ["Wheel-Version: 1.0", "Generator: losat packaging/pypi/build_wheels.py", "Root-Is-Purelib: false",
             *(f"Tag: py3-none-{platform}" for platform in tag.split("."))]
    name, data = executable
    files = [(f"losat-{version}.data/scripts/{name}", data, 0o755),
             *((f"{info}/licenses/{name}", data, 0o644) for name, data in licenses.items()),
             (f"{info}/METADATA", metadata.encode(), 0o644),
             (f"{info}/WHEEL", ("\n".join(wheel) + "\n").encode(), 0o644)]
    record = "".join(
        f"{path},sha256={base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b'=').decode()},{len(data)}\n"
        for path, data, _ in files) + f"{info}/RECORD,,\n"
    path = out / f"losat-{version}-py3-none-{tag}.whl"
    with zipfile.ZipFile(path, "w") as bundle:
        for name, data, mode in [*files, (f"{info}/RECORD", record.encode(), 0o644)]:
            entry = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            entry.create_system = 3  # Unix: the reader takes the mode below, on every system that packs.
            entry.external_attr = (0o100000 | mode) << 16
            bundle.writestr(entry, data, zipfile.ZIP_DEFLATED, 9)
    return path


def pack(archives: Path, version: str, target: str, description: str, out: Path) -> Path:
    """The wheel of `target`, from the release's archive for it in `archives`."""
    folder = f"LOSAT-{version}-{target}"
    windows = "windows" in target
    path = archives / (folder + (".zip" if windows else ".tar.gz"))
    sums = dict(reversed(line.split(maxsplit=1)) for line in (archives / "SHA256SUMS").read_text().splitlines() if line)
    if not path.is_file():
        raise PackError(f"no {path.name} in {archives}")
    archive = path.read_bytes()
    if sums.get(path.name) != sha256(archive):
        raise PackError(f"{path.name}: SHA-256 {sha256(archive)}, SHA256SUMS says {sums.get(path.name)}")
    files = archive_files(archive, folder)
    name = "losat.exe" if windows else "losat"
    missing = [file for file in (name, "RELEASE-METADATA.json", *LICENSE_FILES) if file not in files]
    if missing:
        raise PackError(f"{path.name} does not hold {missing}")
    recorded = json.loads(files["RELEASE-METADATA.json"])["binary"]
    if (recorded["sha256"], recorded["version"]) != (sha256(files[name]), f"losat {version}"):
        raise PackError(f"{path.name}: its RELEASE-METADATA.json describes another executable: {recorded}")
    return write_wheel(out, version, platform_tag(target, files[name]), (name, files[name]),
                       {file: files[file] for file in LICENSE_FILES}, description)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--archives", type=Path, required=True)
    parser.add_argument("--description", type=Path, required=True, help="the project's page on PyPI (Markdown)")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("tag", help="the release's tag, vX.Y.Z")
    args = parser.parse_args()
    if not re.fullmatch(r"v\d+\.\d+\.\d+", args.tag):
        parser.error(f"not a release tag (vX.Y.Z): {args.tag!r}")
    args.out.mkdir(parents=True, exist_ok=True)
    try:
        for target in TARGETS:
            wheel = pack(args.archives, args.tag[1:], target, args.description.read_text(encoding="utf-8"), args.out)
            print(f"{sha256(wheel.read_bytes())}  {wheel.name}")
    except PackError as error:
        print(f"build_wheels.py: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
