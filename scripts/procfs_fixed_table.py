#!/usr/bin/env python3
"""The entries of procfs that LOSAT Web's Linux has (LOSAT/core/src/report/procfs_fixed.txt).

LOSAT Web gives an output name that the command line cannot open the command line's reason
(LOSAT/core/src/report/run_files.rs, `output_name`). In procfs that reason depends on what procfs has
there: a name that it does not have is not found (`ENOENT`), a file that the user does not write
is refused (`EACCES`), a folder is a directory (`EISDIR`). The model's Linux is a Linux without
host state: it has the entries that the kernel always makes, and none that a host's devices,
network, mounts, registered formats or other processes make. This script measures procfs on
Linux hosts as an ordinary user (`measure`, once on each kernel) and keeps what they all have
(`combine`).

    python3 scripts/procfs_fixed_table.py measure --out <host>.tsv    # on each host
    python3 scripts/procfs_fixed_table.py combine --out LOSAT/core/src/report/procfs_fixed.txt <host>.tsv...

The list of line WQA's D34 (2026-11-29) combines Linux 5.15 (WSL 2) and Linux 6.8 (Ubuntu 24.04).
The measurements hold their hosts' names (interfaces, devices) and are not committed.

Each row is `<class> <path below /proc>`. A process's entries are below `[pid]` (measured in
`/proc/self` and in init's `/proc/1`), a thread's below `[pid]/task/[tid]` (`/proc/self/task/<tid>`
and `/proc/1/task/1`), and those of their network namespace below `net` (`/proc/self/net`, where
`/proc/net` leads). Their descriptors and mappings (`fd`, `fdinfo`, `map_files`) are the run's and
have no rows. The classes:

    d   a directory, or a link to one (`/proc/net`)
    m   a directory of another file system (`binfmt_misc`): it makes no name that it does not
        have, but its open of one fails at the create (`EACCES`), and it takes no name longer
        than `NAME_MAX`
    f   a file, or a link to one, whose open for writing the system refuses (`EACCES`), in a
        process the user's own and another's; a process's links `cwd`, `exe` and `root` too
        (never opened here: the model's user follows none of another process's, and the run's
        own are the model's links)
    w   a file that the user opens for writing, in a process the user's own and another's
        (`[pid]/attr/current`, `[pid]/timerslack_ns`)
    o   a process's file that the user opens for writing in the user's own process only
        (`[pid]/mem`); another's refuses it (`EACCES`)
    n   a link to a namespace, whose open for writing the system refuses (`EPERM`) in the user's
        own process; another's refuses its lookup (`EACCES`)
    l   a link of procfs, `l <path> <target>` with the target as the kernel gives it (relative to
        the link's folder, or from `/`): `l net self/net`, `l mounts self/mounts`. It is a row
        besides the class row of what the link leads to, and the one producer of the model's
        procfs links (run_files.rs, `procfs_link`; line WQA DECISIONS 77, D34 review r3, M-c). The
        links of `/proc` to the run's process and thread (`self`, `thread-self`) and a process's
        `cwd`, `exe`, `root` and `ns` are the model's own (run_files.rs, `LINKS`, `SELF`, `THREAD`)
        and have no `l` row.
    s   a file system mounted in sysfs whose lookups take no name longer than `NAME_MAX`,
        `s <mount point> <file system>` (`s /sys/fs/fuse/connections fusectl`): sysfs itself
        takes a name of any length, a file system mounted in it may not, and the mount point is a
        directory that the model knows (run_files.rs, `sysfs_mounts`, `takes_any_length`,
        `directory_at`; line WQA DECISIONS 80, D34 review r4, L2). `measure` records each mount
        below `/sys` with the system's answer to the open of a name of `NAME_MAX` + 1 bytes in it
        (`s <mount point> <file system> <errno>`); `combine` keeps a mount point that every
        measured host mounts, with the newest kernel's answer, as a row where that answer is
        `ENAMETOOLONG` (where the hosts mount different file systems at one point, the newest
        kernel's is kept, line WQA DECISIONS 70: Linux 6.8's cgroup2 at `/sys/fs/cgroup`, where
        WSL 2's 5.15 mounts a tmpfs). A mount of one measured host only (6.8's securityfs and
        configfs) is that host's state and is not listed (counted).

The class is the system's open of the entry (O_WRONLY | O_CREAT | O_TRUNC), as the command line
opens an output file. Only files of procfs (and of `binfmt_misc`) are opened, never a name below a
process's `cwd`, `exe`, `root`, `fd` or `map_files`, and the script does not run as root.

`combine` keeps a row that every measurement has; where the kernels give the row different
classes, the newest kernel's (`kernel-dependent`, counted); a link only where every measurement
has it with one target. It refuses a measurement without links (one made before links were
recorded). It then drops the names that host state makes (`DROP_RULES`):

    interface   a network interface of a measured host other than `lo` (`eth0`, `docker0`), in
                any folder (`net/dev_snmp6/eth0`, `sys/net/ipv4/conf/eth0`)
    format      a format registered with `binfmt_misc` (an entry of a class `m` folder other than
                `register` and `status`)
    device      the ids of the host's devices and the entries of its drivers: interrupt lines
                (`irq/<number>`), PCI buses (`bus/pci/<bus>`, not `bus/pci/devices`), the
                entries of `driver` and of `tty/driver`
    mount       the entries of a mounted device below `fs` (`fs/ext4/sdc`, `fs/jbd2/sdc-8`: a
                block device of a measured host)
    process     no rule: the rows hold no process but the run's own (`[pid]`); the model's other
                process is `/proc/1` (run_files.rs, `INIT`)
"""
from __future__ import annotations

import argparse
import errno
import os
import re
import stat
import sys

# The links of `/proc` to the run's process and thread: the model's links (run_files.rs, `LINKS`).
PROCESS_LINKS = {"self", "thread-self"}
# The run's descriptors and mappings, which are no entries that the kernel always makes.
RUN_STATE = {"fd", "fdinfo", "map_files"}
# The entries of `binfmt_misc` that it always has.
FORMAT_FILES = {"register", "status"}


def mount_table() -> dict[str, str]:
    """The mount points of the process's mountinfo and their file systems (the last mount of a
    point, the one that a lookup sees)."""
    table: dict[str, str] = {}
    with open("/proc/self/mountinfo", encoding="utf-8") as info:
        for line in info:
            fields = line.split()
            table[fields[4]] = fields[fields.index("-") + 1]
    return table


def mounts() -> set[str]:
    """The mount points below `/proc`, from the process's mountinfo."""
    return {point for point in mount_table() if point.startswith("/proc/")}


# A name one byte longer than `NAME_MAX`, which a file system that limits names refuses.
LONG_NAME = "a" * 256


def sysfs_rows() -> list[str]:
    """The mounts below `/sys` (`s <mount point> <file system> <errno>`): the system's answer to
    the open for writing of a name of `NAME_MAX` + 1 bytes in each, `OPENED` where it opens (the
    file is removed again)."""
    out: list[str] = []
    for point, kind in sorted(mount_table().items()):
        if not point.startswith("/sys/"):
            continue
        path = f"{point}/{LONG_NAME}"
        if os.path.lexists(path):
            raise SystemExit(f"{path} exists: no answer for a new name there")
        try:
            os.close(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644))
        except OSError as error:
            answer = errno.errorcode.get(error.errno, str(error.errno))
        else:
            os.unlink(path)
            answer = "OPENED"
        out.append(f"s {point} {kind} {answer}")
    return out


def open_class(path: str) -> str:
    """The class of the system's open of `path` for writing, a file of procfs (`w`, `f` or `n`)."""
    try:
        os.close(os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644))
    except OSError as error:
        if error.errno == errno.EACCES:
            return "f"
        if error.errno == errno.EPERM:
            return "n"
        raise SystemExit(f"{path}: open gives {errno.errorcode[error.errno]}, no class for it")
    return "w"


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
    return open_class(path)


# A process's class from the open of its entry in the user's own process and in another's.
PROCESS_CLASSES = {("f", "f"): "f", ("w", "w"): "w", ("w", "f"): "o", ("n", "f"): "n"}
# A process's links that the script never opens nor follows (class `f`).
PROCESS_PATH_LINKS = {"cwd", "exe", "root"}


def searchable(path: str) -> bool:
    return os.access(path, os.R_OK | os.X_OK)


def measure_rows() -> list[str]:
    mount_points = mounts()
    out: list[str] = []

    def link(path: str, key: str) -> None:
        if os.path.islink(path):
            out.append(f"l {key} {os.readlink(path)}")

    def walk(directory: str, key: str) -> None:
        for name in sorted(os.listdir(directory)):
            path = f"{directory}/{name}"
            kind = entry_class(path, mount_points)
            out.append(f"{kind} {key}/{name}")
            link(path, f"{key}/{name}")
            if kind in "dm" and not os.path.islink(path) and searchable(path):
                walk(path, f"{key}/{name}")

    def process(directory: str, other: str, key: str) -> None:
        """A process's or a thread's entries, `directory` in the user's own process and `other` in
        init's (`/proc/1`), with its `task`, `attr` and `ns`."""
        out.append(f"d {key}")
        for name in sorted(os.listdir(directory)):
            path = f"{directory}/{name}"
            folder = stat.S_ISDIR(os.lstat(path).st_mode)
            if folder:
                out.append(f"d {key}/{name}")
            elif name in PROCESS_PATH_LINKS:
                out.append(f"f {key}/{name}")
            else:
                out.append(f"{process_class(path, f'{other}/{name}')} {key}/{name}")
            if not folder or name in RUN_STATE or name == "net":
                continue
            if name == "task":
                for tid in sorted(os.listdir(path))[:1]:
                    process(f"{path}/{tid}", f"{other}/task/1", f"{key}/task/[tid]")
            else:
                files(path, f"{other}/{name}", f"{key}/{name}")

    def files(directory: str, other: str, key: str) -> None:
        """The entries of a process's folder (`attr`, `ns`)."""
        for name in sorted(os.listdir(directory)):
            path = f"{directory}/{name}"
            folder = stat.S_ISDIR(os.lstat(path).st_mode)
            if folder:
                out.append(f"d {key}/{name}")
                if searchable(path):
                    files(path, f"{other}/{name}", f"{key}/{name}")
            else:
                out.append(f"{process_class(path, f'{other}/{name}')} {key}/{name}")

    def process_class(path: str, other: str) -> str:
        pair = (open_class(path), open_class(other))
        if pair not in PROCESS_CLASSES:
            raise SystemExit(f"{path}: opens {pair[0]}, {other} {pair[1]}: no class for them")
        return PROCESS_CLASSES[pair]

    for name in sorted(os.listdir("/proc")):
        if name.isdigit() or name in PROCESS_LINKS:
            continue
        path = f"/proc/{name}"
        kind = entry_class(path, mount_points)
        out.append(f"{kind} {name}")
        link(path, name)
        if kind in "dm" and not os.path.islink(path) and searchable(path):
            walk(path, name)
    walk("/proc/self/net", "net")
    process("/proc/self", "/proc/1", "[pid]")
    return out


def measure(path: str) -> int:
    if os.geteuid() == 0:
        raise SystemExit("measure as an ordinary user: root opens what the model's user cannot")
    with open("/proc/self/net/dev", encoding="utf-8") as dev:
        interfaces = sorted(line.split(":", 1)[0].strip() for line in dev if ":" in line)
    with open("/proc/partitions", encoding="utf-8") as partitions:
        devices = sorted(line.split()[3] for line in partitions if line.split()[:1] != ["major"]
                         and len(line.split()) == 4)
    rows = measure_rows()
    sysfs = sysfs_rows()
    with open(path, "w", encoding="utf-8", newline="\n") as out:
        out.write(f"# kernel {os.uname().release}\n")
        out.write(f"# interfaces {' '.join(interfaces)}\n")
        out.write(f"# devices {' '.join(devices)}\n")
        out.write(f"# sysfs-mounts {len(sysfs)}\n")
        out.write("\n".join(rows + sysfs) + "\n")
    print(f"{os.uname().release}: {len(rows)} rows, {len(sysfs)} mounts below /sys", file=sys.stderr)
    return 0


Measurement = tuple[dict[str, str], dict[str, list[str]], dict[str, str], dict[str, tuple[str, str]]]


def read_measurement(path: str) -> Measurement:
    """A measurement's rows (key: class), facts (`# kernel`, `# interfaces`, `# devices`,
    `# sysfs-mounts`), links (key: target) and mounts below `/sys` (mount point: file system,
    errno)."""
    rows: dict[str, str] = {}
    facts: dict[str, list[str]] = {}
    links: dict[str, str] = {}
    sysfs: dict[str, tuple[str, str]] = {}
    with open(path, encoding="utf-8") as text:
        for line in text:
            line = line.rstrip("\n")
            if line.startswith("# "):
                name, _, value = line[2:].partition(" ")
                facts[name] = value.split()
            elif line.startswith("l "):
                key, target = line[2:].split(" ", 1)
                links[key] = target
            elif line.startswith("s "):
                point, kind, answer = line[2:].split(" ")
                sysfs[point] = (kind, answer)
            elif line:
                kind, key = line.split(" ", 1)
                rows[key] = kind
    if not links:
        raise SystemExit(f"{path}: records no links (measured before links were recorded): measure again")
    if "sysfs-mounts" not in facts:
        raise SystemExit(f"{path}: records no mounts below /sys (measured before they were recorded): measure again")
    return rows, facts, links, sysfs


def kernel_version(facts: dict[str, list[str]]) -> tuple[int, ...]:
    """The version of a measurement's kernel (`5.15.167.4-microsoft-standard-WSL2`: 5, 15, 167, 4)."""
    release = facts.get("kernel", ["0"])[0]
    return tuple(int(part) for part in re.findall(r"\d+", release.split("-", 1)[0]))


def drop_rule(key: str, rows: dict[str, str], interfaces: set[str], devices: set[str]) -> str | None:
    """The rule of the module's docstring that drops `key`, or `None`."""
    parts = key.split("/")
    if interfaces & set(parts):
        return "interface"
    for at in range(1, len(parts)):
        if rows.get("/".join(parts[:at])) == "m" and parts[at] not in FORMAT_FILES:
            return "format"
    if (
        (parts[0] == "irq" and len(parts) > 1 and parts[1].isdigit())
        or (parts[:2] == ["bus", "pci"] and len(parts) > 2 and parts[2] != "devices")
        or (parts[0] == "driver" and len(parts) > 1)
        or (parts[:2] == ["tty", "driver"] and len(parts) > 2)
    ):
        return "device"
    named = re.compile(r"(.+)-\d+")
    if parts[0] == "fs" and any(
        part in devices or ((match := named.fullmatch(part)) and match.group(1) in devices)
        for part in parts[1:]
    ):
        return "mount"
    return None


DROP_RULES = ["interface", "format", "device", "mount"]


def combine(out_path: str, paths: list[str]) -> int:
    measured = [read_measurement(path) for path in paths]
    interfaces = {name for _, facts, _, _ in measured for name in facts.get("interfaces", [])} - {"lo"}
    devices = {name for _, facts, _, _ in measured for name in facts.get("devices", [])}
    # The newest kernel's class where the kernels differ (`kernel-dependent`).
    newest = max(range(len(measured)), key=lambda at: kernel_version(measured[at][1]))
    first = measured[0][0]
    common = {key: measured[newest][0][key] for key in first if all(key in rows for rows, _, _, _ in measured)}
    dependent = sum(1 for key in common if any(rows[key] != common[key] for rows, _, _, _ in measured))
    # A link that every measurement has with one target.
    links = {key: target for key, target in measured[0][2].items()
             if key in common and all(found.get(key) == target for _, _, found, _ in measured)}
    for path, (rows, facts, _, _) in zip(paths, measured):
        alone = sum(1 for key in rows if key not in common)
        print(f"{' '.join(facts.get('kernel', ['?']))} ({path}): {len(rows)} rows, {alone} not on every kernel",
              file=sys.stderr)
    print(f"kernel-dependent: {dependent} rows of every kernel with another class there, kept with"
          f" {' '.join(measured[newest][1].get('kernel', ['?']))}'s", file=sys.stderr)
    kept: list[str] = []
    dropped = dict.fromkeys(DROP_RULES, 0)
    for key, kind in common.items():
        rule = drop_rule(key, common, interfaces, devices)
        if rule:
            dropped[rule] += 1
        else:
            kept.append(f"{kind} {key}")
            if key in links:
                kept.append(f"l {key} {links[key]}")
    print(f"on every kernel: {len(common)} rows; dropped " + ", ".join(f"{rule} {count}" for rule, count in
          dropped.items()) + f"; kept {len(kept)}, of which links "
          + " ".join(row[2:] for row in kept if row.startswith("l ")), file=sys.stderr)
    # A mount below `/sys` that every measured host mounts, with the newest kernel's answer.
    points = [point for point in measured[newest][3] if all(point in sysfs for _, _, _, sysfs in measured)]
    for path, (_, facts, _, sysfs) in zip(paths, measured):
        alone = sorted(point for point in sysfs if point not in points)
        print(f"{' '.join(facts.get('kernel', ['?']))}: {len(sysfs)} mounts below /sys, not on every host:"
              f" {' '.join(alone) or 'none'}", file=sys.stderr)
    limited = [f"s {point} {measured[newest][3][point][0]}" for point in points
               if measured[newest][3][point][1] == "ENAMETOOLONG"]
    print(f"mounts below /sys on every host: {' '.join(points) or 'none'}; kept (names to NAME_MAX):"
          f" {' '.join(row.split(' ')[1] for row in limited) or 'none'}", file=sys.stderr)
    with open(out_path, "w", encoding="utf-8", newline="\n") as out:
        out.write("\n".join(kept + limited) + "\n")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    measuring = commands.add_parser("measure", help="measure this host's procfs")
    measuring.add_argument("--out", required=True)
    combining = commands.add_parser("combine", help="keep the rows of every measurement")
    combining.add_argument("--out", required=True)
    combining.add_argument("measurements", nargs="+")
    args = parser.parse_args()
    if args.command == "measure":
        return measure(args.out)
    return combine(args.out, args.measurements)


if __name__ == "__main__":
    raise SystemExit(main())
