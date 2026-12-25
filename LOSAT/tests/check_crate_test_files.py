#!/usr/bin/env python3
"""Keep the source files that only unit tests read out of the published `losat` crate, and leave no
Rust file of the repository's Cargo packages that rustc never compiles.

No NCBI counterpart: this checks LOSAT's own packaging and build, not ported behavior.

The packages are the directories of the `Cargo.toml` files that Git tracks and that have a
`[package]` (LOSAT/, web/adapter/, python/ and a probe under docs/evidence/ on 2026-12-01; an
untracked tree such as `cargo vendor`'s `vendor/` is not one); a package's files are those under its
directory, less those of a nested package (a directory whose `Cargo.toml` has a `[package]`, tracked
or not; a manifest without one is a data file) and its `target`.

In each package the check follows, from the crate roots (`src/lib.rs` or `[lib] path`, the
`[[bin]]` and `[[example]]` targets, `src/main.rs`, `src/bin/`, `build.rs`, `examples/`) and from
the test targets (the `[[test]]` and `[[bench]]` targets, and `tests/*.rs`, `tests/*/main.rs`,
`benches/*.rs`, `benches/*/main.rs` unless `autotests` / `autobenches` is false), the `mod x;`
declarations (with `#[path]`) and the `include!`, `include_str!` and `include_bytes!` of a string
path (also `concat!(env!("CARGO_MANIFEST_DIR"), "...")`). It fails
- when a `.rs` file of a package is reached by nothing: rustc never compiles it and its tests never
  run. Declare the file again, delete it, or teach the check the form that declares it. Before
  2026-12-01 only LOSAT's packaged `.rs` files were checked this way, and its `tests/*.rs` by a
  unit test (since PS13a, 2026-11-24: `tests/deltablast_refusals.rs` had not run since it was
  written); no other package was. `src/api/reader_end_tests.rs` (line WQA's D10), which `exclude`
  leaves out, lost its `#[path] mod` in a merge of dev on 2026-11-21 and its tests did not run for
  ten days (D50);
- when a target that `Cargo.toml` declares (`[lib] path`, `[[bin]]`, `[[example]]`, `[[test]]`,
  `[[bench]]`) has no file at its `path`, or, without one, where Cargo looks for its name: Cargo
  cannot build the target;
- when a `mod` declaration has no file. A `mod` whose `#[path]` leads out of its package (to a
  file Git tracks) is allowed when only tests read it and its declaring file is not packaged: one
  test support module that the tests of two packages use (`LOSAT/tests/case_table_support/`, read
  by core's unit tests and losat's `tests/masker_fixtures.rs`; library DECISIONS 58,
  2026-12-25). The check walks that file in the package it lies in. Out of a packaged file, or
  when the build reads it, such a `mod` fails: the published crate would not have the file.

A package that is published (no `publish = false` in its `Cargo.toml`: `losat`) is checked against
its `exclude` too. crates.io refuses a `.crate` file over 10 MiB (the "Crate size" step of ci.yml).
A file that only `#[cfg(test)]` code reaches (`#[cfg(test)] mod x_tests;`, a `tests.rs`, a table
that a test `include!`s) is never read by `cargo build`, by the build with which `cargo publish`
verifies the package, or by docs.rs, so packaging it only adds size: on 2026-11-20 the 118 such
files were 0.58 MiB of the 7.84 MiB crate. `exclude` in LOSAT/Cargo.toml leaves them out by their
names (`*_tests.rs`, `tests.rs`, `tests_*.rs`, a `*_tests/` directory) and names the few others.
A file that a crate root reaches outside an item under `#[cfg(test)]` or `#[cfg(all(test, ...))]`
is read by the build; a file reached only from such items, or only from a test target, is a test
file. The check fails, naming the file and the `exclude` pattern to change,
- when the build reads a file that is not packaged (an `exclude` pattern matches it, or it lies
  outside the package): the published crate would not build;
- when a `.rs` file that only tests reach is packaged: name it as above, or add its path to
  `exclude`.

The packaged files are computed as Cargo lists them, without cargo: `git ls-files` of the package
(tracked files, and untracked ones that .gitignore does not ignore), less a nested package and the
root `target`, less what `exclude` matches with the gitignore rules of the `ignore` crate that
Cargo uses (`matched_path_or_any_parents`: the file, then each parent directory; the last
matching pattern decides). `cargo package --list --offline` is not used: it needs the registry
index, which a runner with an empty cache lacks (2026-11-20: "no matching package named `bzip2`"
offline). `--list` prints the computed list (relative to the package), to compare with
`cargo package --list`.

Usage: python3 LOSAT/tests/check_crate_test_files.py --root . [--list]
"""

from __future__ import annotations

import argparse
import posixpath
import re
import subprocess
import sys
import tomllib
from collections import Counter
from dataclasses import dataclass, replace
from functools import lru_cache
from pathlib import Path
from typing import Callable, Iterable, Sequence

CRATE = "LOSAT"  # the `losat` package (check_inline_test_modules.py reads its packaged sources)
FIX_TEST = ("name it <name>_tests.rs, tests.rs or tests_<name>.rs, or put it in a <name>_tests/ "
            "directory, or add its path to `exclude` in {manifest}")


# ---------------------------------------------------------------- Cargo's `exclude`
@dataclass(frozen=True)
class Pattern:
    text: str
    negated: bool
    dir_only: bool
    regex: re.Pattern[str]


def glob_regex(glob: str) -> str:
    """The regex of a gitignore glob in which `*` and `?` do not match `/` (the `ignore` crate)."""
    parts = glob.split("/")
    out = []
    for i, part in enumerate(parts):
        last = i == len(parts) - 1
        if part == "**":
            if last:
                out.append(".*")
            else:
                out.append("(?:.*/)?")
            continue
        j = 0
        piece = ""
        while j < len(part):
            c = part[j]
            if c == "*":
                while j + 1 < len(part) and part[j + 1] == "*":
                    j += 1
                piece += "[^/]*"
            elif c == "?":
                piece += "[^/]"
            elif c == "[":
                start = j + 1 + (part[j + 1:j + 2] in ("!", "^"))
                close = part.find("]", start + (part[start:start + 1] == "]"))
                if close < 0:
                    piece += re.escape(c)
                else:
                    body = part[j + 1:close]
                    if body[:1] in ("!", "^"):
                        body = "^" + body[1:]
                    piece += "[" + body.replace("\\", "\\\\") + "]"
                    j = close
            elif c == "\\" and j + 1 < len(part):
                j += 1
                piece += re.escape(part[j])
            else:
                piece += re.escape(c)
            j += 1
        out.append(piece + ("" if last else "/"))
    return "".join(out)


def compile_pattern(line: str) -> Pattern:
    """One `exclude` entry, read as a .gitignore line is (`!`, a leading or inner `/`, a trailing `/`)."""
    text = line
    negated = line.startswith("!")
    if negated:
        line = line[1:]
    elif line.startswith("\\!") or line.startswith("\\#"):
        line = line[1:]
    dir_only = line.endswith("/")
    line = line.rstrip("/")
    anchored = line.startswith("/")
    line = line.lstrip("/")
    if not anchored and "/" not in line and not line.startswith("**/"):
        line = "**/" + line
    if line.endswith("/**"):
        line += "/*"
    return Pattern(text, negated, dir_only, re.compile(glob_regex(line)))


class Exclude:
    """The `exclude` list of a Cargo.toml, as Cargo applies it to a path under the package."""

    def __init__(self, lines: Iterable[str]) -> None:
        self.patterns = [compile_pattern(line) for line in lines]

    def _match(self, path: str, is_dir: bool) -> Pattern | None:
        for pattern in reversed(self.patterns):
            if pattern.dir_only and not is_dir:
                continue
            if pattern.regex.fullmatch(path):
                return pattern
        return None

    @lru_cache(maxsize=None)
    def _dir(self, path: str) -> Pattern | None:
        hit = self._match(path, True)
        if hit is not None:
            return hit
        parent = posixpath.dirname(path)
        return self._dir(parent) if parent else None

    def excluding(self, path: str) -> Pattern | None:
        """The pattern that leaves `path` (a file) out of the package, or None when it is packaged."""
        hit = self._match(path, False)
        if hit is None:
            parent = posixpath.dirname(path)
            hit = self._dir(parent) if parent else None
        return None if hit is None or hit.negated else hit


def ls_files(root: Path, *options: str) -> set[str]:
    out = subprocess.run(["git", "-C", str(root), "ls-files", "-z", *options],
                         capture_output=True, check=True).stdout.decode("utf-8")
    return set(out.split("\0")) - {""}


def repo_files(root: Path) -> list[str]:
    """The files that Git tracks or would add (not ignored), relative to `root`."""
    return sorted(ls_files(root, "--cached", "--others", "--exclude-standard") - ls_files(root, "--deleted"))


def tracked_files(root: Path) -> list[str]:
    """The files that Git tracks (and the working tree still has), relative to `root`."""
    return sorted(ls_files(root, "--cached") - ls_files(root, "--deleted"))


def under(files: Iterable[str], directory: str) -> list[str]:
    """The files under `directory` ("" for all), relative to it."""
    prefix = directory + "/" if directory else ""
    return [f[len(prefix):] for f in files if f.startswith(prefix)]


def git_files(root: Path, crate: str = CRATE) -> list[str]:
    """The files under `crate`/ that Git tracks or would add (not ignored), relative to it."""
    return under(repo_files(root), crate)


def own_files(files: Sequence[str], nested: Sequence[str] | None = None) -> list[str]:
    """The files of a package (relative to it) less those of a nested package and the root `target`.
    `nested` are the directories of the nested packages (relative to the package); without it, the
    directory of every `Cargo.toml` in `files` counts (a manifest without `[package]` is data, so
    `check` passes the real ones)."""
    if nested is None:
        nested = [posixpath.dirname(f) for f in files if f.endswith("/Cargo.toml")]
    return [f for f in files if not f.startswith("target/") and not any(f.startswith(d + "/") for d in nested)]


def package_files(files: Sequence[str], exclude: Exclude,
                  nested: Sequence[str] | None = None) -> tuple[list[str], dict[str, Pattern]]:
    """Cargo's package list: no nested package, no root `target`, nothing `exclude` matches."""
    packaged = []
    excluded = {}
    for f in own_files(files, nested):
        pattern = exclude.excluding(f)
        if pattern is None:
            packaged.append(f)
        else:
            excluded[f] = pattern
    return packaged, excluded


# ---------------------------------------------------------------- Rust sources
TOKEN_RE = re.compile(r'//|/\*|(?<![A-Za-z0-9_])(?:br|cr|r)(#*)"|"|\'')
STRING_BODY_RE = re.compile(r'(?:[^"\\]|\\.)*"', re.S)
CHAR_RE = re.compile(r"'(?:[^\\'\n]|\\(?:x[0-9a-fA-F]{2}|u\{[0-9a-fA-F_]{1,6}\}|[nrt\\0'\"]))'")
CFG_RE = re.compile(r"#(!?)\[\s*cfg\s*\(")
MOD_RE = re.compile(r"(?<![A-Za-z0-9_])mod\s+(?:r#)?([A-Za-z_][A-Za-z0-9_]*)\s*([;{])")
PATH_ATTR_RE = re.compile(r'#\[\s*path\s*=\s*"([^"]*)"\s*\]')
INCLUDE_RE = re.compile(r"(?<![A-Za-z0-9_$])(include|include_str|include_bytes)!\s*\(\s*")
STRING_ARG_RE = re.compile(r'"([^"]*)"\s*,?\s*\)')
MANIFEST_ARG_RE = re.compile(r'concat!\s*\(\s*env!\s*\(\s*"([^"]*)"\s*\)\s*,\s*"([^"]*)"\s*,?\s*\)\s*,?\s*\)')


def blank(text: str) -> str:
    return re.sub(r"[^\n]", " ", text) if "\n" in text else " " * len(text)


def mask(text: str) -> str:
    """`text` with comments and the insides of string literals blanked (newlines kept)."""
    out = []
    pos = 0
    n = len(text)
    while True:
        m = TOKEN_RE.search(text, pos)
        if not m:
            break
        s = m.start()
        token = m.group(0)
        if token == "//":
            e = text.find("\n", s)
            e = n if e < 0 else e
            out.append(text[pos:s] + blank(text[s:e]))
        elif token == "/*":
            depth, i = 1, s + 2
            while depth and i < n:
                inner, end = text.find("/*", i), text.find("*/", i)
                if end < 0:
                    i = n
                    break
                if 0 <= inner < end:
                    depth, i = depth + 1, inner + 2
                else:
                    depth, i = depth - 1, end + 2
            e = i
            out.append(text[pos:s] + blank(text[s:e]))
        elif token == "'":
            c = CHAR_RE.match(text, s)
            e = c.end() if c else s + 1
            out.append(text[pos:e])
        else:
            if token == '"':
                body = STRING_BODY_RE.match(text, s + 1)
                start, end = s + 1, (body.end() - 1 if body else n)
                e = body.end() if body else n
            else:  # a raw string, `r#"..."#`
                start = m.end()
                end = text.find('"' + m.group(1), start)
                end, e = (n, n) if end < 0 else (end, end + 1 + len(m.group(1)))
            out.append(text[pos:start] + blank(text[start:end]) + text[end:e])
        pos = e
    out.append(text[pos:])
    return "".join(out)


def closing(masked: str, i: int, open_ch: str, close_ch: str) -> int:
    """The index of the bracket that closes the one at `i`."""
    depth = 0
    for j in range(i, len(masked)):
        if masked[j] == open_ch:
            depth += 1
        elif masked[j] == close_ch:
            depth -= 1
            if depth == 0:
                return j
    return len(masked) - 1


def item_end(masked: str, i: int) -> int:
    """The end of the item at `i`: its `;` or the `}` of its block, or the end of the enclosing one."""
    depth = 0
    braced = False
    for j in range(i, len(masked)):
        c = masked[j]
        if c in "([{":
            braced = braced or (c == "{" and depth == 0)
            depth += 1
        elif c in ")]}":
            depth -= 1
            if depth < 0:
                return j
            if depth == 0 and c == "}" and braced:
                return j + 1
        elif c == ";" and depth == 0:
            return j + 1
    return len(masked)


def after_attributes(masked: str, i: int) -> int:
    while True:
        while i < len(masked) and masked[i].isspace():
            i += 1
        if not masked.startswith("#[", i):
            return i
        i = closing(masked, i + 1, "[", "]") + 1


def split_args(text: str) -> list[str]:
    args, depth, current = [], 0, ""
    for c in text:
        depth += (c == "(") - (c == ")")
        if c == "," and depth == 0:
            args.append(current)
            current = ""
        else:
            current += c
    return args + [current]


def test_only(predicate: str) -> bool:
    """Whether a `cfg(...)` predicate holds only in a test build: `test`, or `all(...)` with such an argument."""
    predicate = re.sub(r"\s+", "", predicate)
    if predicate == "test":
        return True
    if predicate.startswith("all(") and predicate.endswith(")"):
        return any(test_only(arg) for arg in split_args(predicate[4:-1]))
    return False


@dataclass(frozen=True)
class Edge:
    kind: str  # "mod" or "include"
    name: str  # module name, or the include's path
    path_attr: str | None  # the module's `#[path]`
    inline: tuple[str, ...]  # the inline modules around a `mod` declaration
    test: bool
    line: int
    manifest: bool = False  # an include path relative to CARGO_MANIFEST_DIR


def edges(text: str) -> tuple[list[Edge], int]:
    """The `mod x;` declarations and string-path includes of a source file, and its unread includes."""
    masked = mask(text)
    inline = []  # (open, close, name) of every `mod name { ... }`
    declared = []
    for m in MOD_RE.finditer(masked):
        if m.group(2) == "{":
            brace = m.end() - 1
            inline.append((brace, closing(masked, brace, "{", "}"), m.group(1)))
        else:
            declared.append(m)
    gated = []
    for m in CFG_RE.finditer(masked):
        paren = m.end() - 1
        if not test_only(masked[paren + 1:closing(masked, paren, "(", ")")]):
            continue
        if m.group(1):  # `#![cfg(test)]` gates the enclosing inline module, or the file
            around = [(o, c) for o, c, _ in inline if o < m.start() < c]
            gated.append(max(around) if around else (0, len(masked)))
        else:
            end = closing(masked, m.start() + 1, "[", "]")
            gated.append((m.start(), item_end(masked, after_attributes(masked, end + 1))))

    def is_test(pos: int) -> bool:
        return any(s <= pos < e for s, e in gated)

    def line(pos: int) -> int:
        return masked.count("\n", 0, pos) + 1

    out = []
    for m in declared:
        s = m.start()
        window = max(masked.rfind(c, 0, s) for c in ";{}") + 1
        attrs = list(PATH_ATTR_RE.finditer(masked, window, s))
        path_attr = None
        if attrs:  # the masked string is blank: read it from the source
            path_attr = text[attrs[-1].start(1):attrs[-1].end(1)]
        around = tuple(name for o, c, name in sorted(inline) if o < s < c)
        out.append(Edge("mod", m.group(1), path_attr, around, is_test(s), line(s)))
    unread = 0
    for m in INCLUDE_RE.finditer(masked):
        arg = STRING_ARG_RE.match(masked, m.end())
        if arg:
            target = text[arg.start(1):arg.end(1)]
            out.append(Edge("include", target, None, (), is_test(m.start()), line(m.start())))
            continue
        arg = MANIFEST_ARG_RE.match(masked, m.end())
        if arg and text[arg.start(1):arg.end(1)] == "CARGO_MANIFEST_DIR":
            target = text[arg.start(2):arg.end(2)].lstrip("/")
            out.append(Edge("include", target, None, (), is_test(m.start()), line(m.start()), True))
            continue
        unread += 1
    return out, unread


# ---------------------------------------------------------------- the module tree
# Where Cargo looks for the file of a target that `Cargo.toml` names without a `path` (Cargo's
# `target_path`: `<dir>/<name>.rs` or `<dir>/<name>/main.rs`; a binary named as the package is
# `src/main.rs` too; a `[lib]` is `src/lib.rs`).
TARGET_DIRS = {"bin": "src/bin", "example": "examples", "test": "tests", "bench": "benches"}


def declared_targets(manifest: dict, kind: str) -> list[tuple[str, list[str]]]:
    """The targets of `kind` ("lib", "bin", "example", "test", "bench") that `Cargo.toml` declares:
    a label (`[[test]] name`) and the paths Cargo takes the target's root file from."""
    package_name = manifest.get("package", {}).get("name", "")
    tables = manifest.get(kind, [])
    if kind == "lib":
        tables = [tables] if "lib" in manifest else []
    out = []
    for table in tables:
        name = table.get("name", package_name)
        if "path" in table:
            paths = [table["path"]]
        elif kind == "lib":
            paths = ["src/lib.rs"]
        else:
            directory = TARGET_DIRS[kind]
            paths = [f"{directory}/{name}.rs", f"{directory}/{name}/main.rs"]
            paths += ["src/main.rs"] if kind == "bin" and name == package_name else []
        label = f"[{kind}]" if kind == "lib" else f"[[{kind}]] {name}"
        out.append((label, [posixpath.normpath(p) for p in paths]))
    return out


def declared_roots(manifest: dict, kinds: Sequence[str], files: set[str]) -> list[str]:
    """The root files of the declared targets of `kinds` that are in `files`."""
    return [next(p for p in paths if p in files)
            for kind in kinds for _, paths in declared_targets(manifest, kind) if any(p in files for p in paths)]


def missing_targets(manifest: dict, exists: Callable[[str], bool]) -> list[str]:
    """The declared targets that have no root file (`exists` says whether a path is a file)."""
    return [f"{label} has no file at {' or '.join(paths)}"
            for kind in ("lib", *TARGET_DIRS) for label, paths in declared_targets(manifest, kind)
            if not any(exists(p) for p in paths)]


def crate_roots(manifest: dict, files: set[str]) -> list[str]:
    """The files Cargo compiles as crate roots for the library, binaries, build script and examples."""
    package = manifest.get("package", {})
    roots = [] if "lib" in manifest else ["src/lib.rs"]  # a library Cargo finds without a `[lib]`
    roots += declared_roots(manifest, ("lib", "bin", "example"), files)
    build = package.get("build", "build.rs")
    if isinstance(build, str):
        roots.append(build)
    if package.get("autobins", True):
        roots.append("src/main.rs")
        roots += [f for f in files if re.fullmatch(r"src/bin/(?:[^/]+\.rs|[^/]+/main\.rs)", f)]
    if package.get("autoexamples", True):
        roots += [f for f in files if re.fullmatch(r"examples/(?:[^/]+\.rs|[^/]+/main\.rs)", f)]
    return sorted({posixpath.normpath(r) for r in roots if posixpath.normpath(r) in files})


def test_roots(manifest: dict, files: set[str]) -> list[str]:
    """The crate roots of the integration tests and benchmarks (Cargo's "Target auto-discovery")."""
    package = manifest.get("package", {})
    roots = declared_roots(manifest, ("test", "bench"), files)
    for directory in ("tests", "benches"):
        if package.get(f"auto{directory}", True):
            roots += [f for f in files if re.fullmatch(rf"{directory}/(?:[^/]+\.rs|[^/]+/main\.rs)", f)]
    return sorted({posixpath.normpath(r) for r in roots if posixpath.normpath(r) in files})


def module_candidates(path: str, mod_rs: bool, edge: Edge) -> list[str]:
    """Where rustc looks for the file of `mod name;` declared in `path` (the Rust reference, "Modules")."""
    directory = posixpath.dirname(path)
    owner = directory if mod_rs else posixpath.join(directory, posixpath.basename(path)[:-3])
    if edge.path_attr is not None:
        base = posixpath.join(owner, *edge.inline) if edge.inline else directory
        return [posixpath.normpath(posixpath.join(base, edge.path_attr))]
    base = posixpath.join(owner, *edge.inline)
    return [posixpath.join(base, edge.name + ".rs"), posixpath.join(base, edge.name, "mod.rs")]


@dataclass
class Reach:
    build: bool  # reached outside `#[cfg(test)]`
    via: str  # the first declaration that reached it, `file:line`


@dataclass(frozen=True)
class Leaving:
    """A `mod` whose `#[path]` leads out of its package (the check does not walk the file there)."""
    via: str  # the declaring file, relative to the package
    line: int
    name: str
    target: str  # relative to the package: it starts with `../`
    build: bool  # the build reads it (reached outside `#[cfg(test)]` from a crate root)


def walk(crate: Path, files: set[str], roots: Sequence[str],
         leaving: list[Leaving] | None = None) -> tuple[dict[str, Reach], list[str], int]:
    """Every file reached from the roots, whether the build reads it, the unresolved declarations,
    and the number of includes whose path is not a string the check reads. With `leaving`, a `mod`
    whose `#[path]` leads out of the package goes there instead of to the unresolved ones."""
    reach: dict[str, Reach] = {}
    mod_rs: dict[str, bool] = {}
    parsed: dict[str, tuple[list[Edge], int]] = {}
    unresolved = []
    stack = []
    for root in roots:
        reach[root] = Reach(True, "crate root")
        mod_rs[root] = True
        stack.append(root)
    while stack:
        path = stack.pop()
        if not path.endswith(".rs") or path not in files:
            continue
        if path not in parsed:
            parsed[path] = edges((crate / path).read_text(encoding="utf-8", errors="replace"))
        for edge in parsed[path][0]:
            build = reach[path].build and not edge.test
            via = f"{path}:{edge.line}"
            if edge.kind == "mod":
                candidates = module_candidates(path, mod_rs[path], edge)
                target = next((c for c in candidates if c in files), None)
                if target is None and leaving is not None and edge.path_attr is not None \
                        and candidates[0].startswith("../"):
                    leaving.append(Leaving(path, edge.line, edge.name, candidates[0], build))
                    continue
                if target is None:
                    unresolved.append(f"{via}: mod {edge.name} (looked for {', '.join(candidates)})")
                    continue
                child_mod_rs = edge.path_attr is not None or posixpath.basename(target) == "mod.rs"
            else:
                base = "" if edge.manifest else posixpath.dirname(path)
                target = posixpath.normpath(posixpath.join(base, edge.name))
                child_mod_rs = False
            seen = reach.get(target)
            if seen is not None and (seen.build or not build):
                continue
            reach[target] = Reach(build, via)
            if edge.kind == "mod":  # an included file is read as text or as part of its includer
                mod_rs[target] = child_mod_rs
                stack.append(target)
    return reach, unresolved, sum(unread for _, unread in parsed.values())


# ---------------------------------------------------------------- the check
def packages(root: Path, files: Sequence[str], lenient: bool = False) -> list[tuple[str, dict]]:
    """The Cargo packages among `files`: each directory ("" for `root`) whose `Cargo.toml` has a
    `[package]` (a virtual manifest's members are packages of their own), with its manifest.
    `lenient` skips a manifest that cannot be read or parsed instead of failing."""
    out = []
    for path in files:
        if posixpath.basename(path) == "Cargo.toml":
            try:
                manifest = tomllib.loads((root / path).read_text(encoding="utf-8"))
            except (OSError, ValueError):
                if lenient:
                    continue
                raise
            if "package" in manifest:
                out.append((posixpath.dirname(path), manifest))
    return out


def check(root: Path) -> tuple[list[str], str, list[str]]:
    """The findings, a one-line summary, and the packaged files of the published packages."""
    repo = repo_files(root)
    in_repo = set(repo)
    # The packages to check are Git's own: an untracked tree (`cargo vendor`'s `vendor/`, a scratch
    # copy) is not the repository's. Any package directory, tracked or not, is a nested package's
    # files' owner, as Cargo's package list has it.
    tracked = tracked_files(root)
    tracked_set = set(tracked)
    found = packages(root, tracked)
    package_dirs = [d for d, _ in packages(root, repo, lenient=True)]
    if not found:
        raise ValueError("no Cargo.toml with a [package] in Git's files (is --root the repository root?)")
    findings: list[str] = []
    parts = []
    packaged_files: list[str] = []
    unread = 0
    for crate, manifest in found:
        def name(path: str) -> str:
            return posixpath.join(crate, path)

        package = manifest["package"]
        inside = [d[len(crate) + 1:] if crate else d for d in package_dirs
                  if d != crate and (not crate or d.startswith(crate + "/"))]
        files = own_files(under(repo, crate), inside)
        file_set = set(files)
        roots = crate_roots(manifest, file_set)
        if not roots:
            raise ValueError(f"{name('Cargo.toml')}: no crate root found")
        targets = test_roots(manifest, file_set)
        leaving: list[Leaving] = []
        test_leaving: list[Leaving] = []
        reach, unresolved, crate_unread = walk(root / crate, file_set, roots, leaving)
        test_reach, test_unresolved, _ = walk(root / crate, file_set, targets, test_leaving)
        unread += crate_unread
        findings += [f"{name('Cargo.toml')}: {missing}: Cargo cannot build the target; fix its `path` or name, "
                     f"or add the file"
                     for missing in missing_targets(manifest, lambda p: posixpath.normpath(name(p)) in in_repo)]
        findings += [f"{name(u)}: the check finds no such file; fix the declaration or teach the check its form"
                     for u in sorted(set(unresolved) | set(test_unresolved))]
        published = package.get("publish", True) not in (False, [])
        in_package: set[str] = set()
        if published:
            if "include" in package:
                raise ValueError(f"{name('Cargo.toml')} has `include`: this check reads only `exclude`")
            packaged, excluded = package_files(files, Exclude(package.get("exclude", [])), inside)
            packaged_files += packaged
            in_package = set(packaged)
            for path, r in sorted(reach.items()):
                if not r.build or path in in_package:
                    continue
                if path in excluded:
                    findings.append(f"{name(path)}\tthe build reads it ({r.via}) but `exclude` pattern "
                                    f"{excluded[path].text!r} leaves it out: the published crate would not build; "
                                    f"rename the file or narrow the pattern in {name('Cargo.toml')}")
                else:
                    findings.append(f"{name(path)}\tthe build reads it ({r.via}) but it is not in the package "
                                    f"(outside the crate, or not in Git)")
        # A test-only `#[path]` out of the package (library DECISIONS 58, 2026-12-25): allowed when
        # the declaring file is not packaged and the target is a file Git tracks (one copy of a test
        # support module that two packages' tests use); the published crate has neither file. Its
        # file is walked as a file of the package it lies in. A test target's modules are test-only.
        out_of: dict[tuple[str, int, str], Leaving] = {}
        for edge in leaving + [replace(e, build=False) for e in test_leaving]:
            key = (edge.via, edge.line, edge.target)
            if key not in out_of or edge.build:
                out_of[key] = edge
        outside = []
        for _, edge in sorted(out_of.items()):
            target = posixpath.normpath(posixpath.join(crate, edge.target))
            if target.startswith("../") or target not in tracked_set:
                findings.append(f"{name(edge.via)}:{edge.line}: mod {edge.name} (looked for {edge.target}): the "
                                f"check finds no such file in Git; fix the declaration or teach the check its form")
            elif edge.build or edge.via in in_package:
                why = "the build reads it" if edge.build else f"{name(edge.via)} is packaged"
                findings.append(f"{name(edge.via)}:{edge.line}: mod {edge.name} (#[path] to {target}) leads out of "
                                f"the package {crate or '.'} and {why}: the published crate would not have the "
                                f"file; move it into the package, or declare it only in tests of a file that "
                                f"`exclude` leaves out")
            else:
                outside.append(target)
        for path in files:
            if not path.endswith(".rs"):
                continue
            r = reach.get(path) or test_reach.get(path)
            if r is None:
                findings.append(f"{name(path)}\tno `mod` or `include!` that the check reads reaches it from a "
                                f"crate root or a test target: rustc never compiles it and its tests never run; "
                                f"declare it again (`#[cfg(test)] #[path = \"..\"] mod ..;`), delete it, or teach "
                                f"the check the form that declares it")
            elif path in in_package and not (path in reach and reach[path].build):
                via = "a test target" if r.via == "crate root" else r.via  # the build's roots are read by the build
                findings.append(f"{name(path)}\tonly tests read it ({via}) but it is packaged: "
                                + FIX_TEST.format(manifest=name("Cargo.toml")))
        if published:
            test_files = sorted(p for p, r in reach.items() if not r.build and p.endswith(".rs") and p in excluded)
            by_pattern = Counter(excluded[p].text for p in test_files)
            parts.append(f"{crate or '.'}: {len(packaged)} files packaged; the build reads "
                         f"{sum(1 for r in reach.values() if r.build)}, all packaged; the {len(test_files)} .rs "
                         f"files that only tests read are left out ("
                         + ", ".join(f"{pattern} {count}" for pattern, count in by_pattern.most_common())
                         + f"); the {len(targets)} test targets reach the other "
                         f"{sum(1 for p in excluded if p.endswith('.rs') and p in test_reach and p not in reach)} "
                         f".rs files left out"
                         + (f"; test-only modules outside it: {', '.join(outside)}" if outside else ""))
        else:
            parts.append(f"{crate or '.'} (not published): the {len(roots)} crate roots and {len(targets)} test "
                         f"targets reach its {sum(1 for p in files if p.endswith('.rs'))} .rs files"
                         + (f"; test-only modules outside it: {', '.join(outside)}" if outside else ""))
    summary = (f"crate test-file check: {'; '.join(parts)}; includes of a computed path, not followed: {unread}")
    return findings, summary, packaged_files


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=Path("."), help="the repository root")
    parser.add_argument("--list", action="store_true", help="print the packaged files (of the published packages, relative to the package) and exit")
    args = parser.parse_args(argv)
    root = args.root.resolve()
    try:
        findings, summary, packaged = check(root)
    except (OSError, ValueError, subprocess.CalledProcessError, tomllib.TOMLDecodeError) as error:
        print(f"crate test-file check error: {error}", file=sys.stderr)
        return 2
    if args.list:
        print("\n".join(packaged))
        return 0
    for finding in findings:
        print(finding)
    if findings:
        print(f"crate test-file check: {len(findings)} findings", file=sys.stderr)
        return 1
    print(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
