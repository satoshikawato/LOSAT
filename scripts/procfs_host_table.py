#!/usr/bin/env python3
"""The entries of procfs that LOSAT Web's Linux has below its folders (LOSAT/src/report/procfs_host.txt).

LOSAT Web gives an output name that the command line cannot open the command line's reason
(LOSAT/src/report/run_files.rs, `output_name`). In procfs that reason depends on what procfs has
there: a name that it does not have is not found (`ENOENT`), a file that the user does not write
is refused (`EACCES`), a folder is a directory (`EISDIR`). The model lists the entries of `/proc`,
of a process and of a thread in run_files.rs; this script measures the rest, as the model's user
on the model's host: the entries below the folders of `/proc` (`acpi`, `bus`, `driver`, `fs`,
`irq`, `net`, `sys`, `sysvipc`, `tty`) and below a process's `net` and `ns` (measured in the
script's own process, `/proc/self`).

Each row is `<class> <path below /proc>`, `net/...` and `ns/...` for those of a process:

    d   a directory
    m   a directory of another file system (`binfmt_misc`): it makes no name that it does not
        have, but its open of one fails at the create (`EACCES`), and it takes no name longer
        than `NAME_MAX`
    f   a file, or a link to one, that the system's open for writing refuses (`EACCES`)
    n   a link to a namespace, whose open for writing the system refuses (`EPERM`)
    w   a file that the user may open for writing (not opened here)

The class is the system's open of the entry (O_WRONLY | O_CREAT | O_TRUNC), as the command line
opens an output file.

    python3 scripts/procfs_host_table.py --out LOSAT/src/report/procfs_host.txt
"""
from __future__ import annotations

import argparse
import errno
import os
import stat
import sys

FOLDERS = ["acpi", "bus", "driver", "fs", "irq", "net", "sys", "sysvipc", "tty"]
PROCESS_FOLDERS = ["net", "ns"]


def mounts() -> set[str]:
    """The mount points below `/proc`, from the process's mountinfo."""
    with open("/proc/self/mountinfo", encoding="utf-8") as info:
        points = {line.split()[4] for line in info}
    return {point for point in points if point.startswith("/proc/")}


def entry_class(path: str, mount_points: set[str]) -> str:
    status = os.lstat(path)
    if stat.S_ISDIR(status.st_mode):
        return "m" if path in mount_points else "d"
    try:
        target = os.stat(path)
    except OSError:
        target = None
    if target is not None and stat.S_ISDIR(target.st_mode):
        return "d"
    if os.access(path, os.W_OK):
        return "w"
    try:
        os.close(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644))
    except OSError as error:
        if error.errno == errno.EACCES:
            return "f"
        if error.errno == errno.EPERM:
            return "n"
        raise SystemExit(f"{path}: open gives {errno.errorcode[error.errno]}, no class for it")
    raise SystemExit(f"{path}: opens for writing though the user may not write it")


def rows(mount_points: set[str]) -> list[str]:
    out: list[str] = []

    def walk(directory: str, key: str) -> None:
        for name in sorted(os.listdir(directory)):
            path = f"{directory}/{name}"
            kind = entry_class(path, mount_points)
            out.append(f"{kind} {key}/{name}")
            if kind in "dm" and not os.path.islink(path) and os.access(path, os.R_OK | os.X_OK):
                walk(path, f"{key}/{name}")

    for folder in FOLDERS:
        source = f"/proc/self/{folder}" if folder == "net" else f"/proc/{folder}"
        if os.access(source, os.R_OK | os.X_OK):
            walk(source, folder)
    for folder in PROCESS_FOLDERS:
        if folder != "net":
            walk(f"/proc/self/{folder}", folder)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    table = rows(mounts())
    with open(args.out, "w", encoding="utf-8", newline="\n") as out:
        out.write("\n".join(table) + "\n")
    print(f"{len(table)} rows", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
