#!/usr/bin/env python3
"""Tests for the owner-site ratchet (`check_owner_sites.py`).

No NCBI counterpart: the checker reads LOSAT's own source structure.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock


CHECKER_PATH = Path(__file__).with_name("check_owner_sites.py")
SPEC = importlib.util.spec_from_file_location("owner_site_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

LIB = "pub mod a;\n"
CODE = "a.rs"  # under LOSAT/src, reached from lib.rs, not an owner, not in db-u32's scope
FAMILIES = ("ncbi-env", "os-text", "direct-io", "db-u32", "web-wait", "batch-driver", "scope")
OWNERS_HEADER = "entry\tname\treason\tcase\n"  # LOSAT/tests/scope_owners.tsv with no row
# The fixtures' one source root. Paths under it are written from this name: the crate split's move
# script rewrites a literal `LOSAT/src/<moved file>` in tracked text to `LOSAT/core/src/...`, and a
# fixture of one crate must keep its files under LOSAT/src.
SRC = "LOSAT/src"


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def make_tree(root: Path, files: dict[str, str], lib: str = LIB) -> None:
    """A crate under LOSAT/src whose lib.rs declares `mod a;`, and family scope's owners' table
    with no row; `files` (from the repository root when they start with `web/` or `LOSAT/tests/`,
    else under LOSAT/src) replace or add files."""
    write(root, "LOSAT/src/lib.rs", lib)
    write(root, "LOSAT/src/a.rs", "")
    write(root, "LOSAT/tests/scope_owners.tsv", OWNERS_HEADER)
    for rel, text in files.items():
        write(root, rel if rel.startswith(("web/", "LOSAT/tests/")) else f"LOSAT/src/{rel}", text)


def counts(root: Path) -> dict[tuple[str, str, str], int]:
    return {key: found.n for key, found in ratchet.count(root)[0].items()}


def tsv(rows: list[str], policies: dict[str, str] | None = None,
        exempt: list[str] | None = None) -> str:
    """A list: a comment, the policy lines (`reasons` unless given), the `#exempt` lines, the
    header row, `rows`."""
    policy = {family: "reasons" for family in FAMILIES} | (policies or {})
    return ("# comment\n" + "".join(f"#policy\t{f}\t{p}\n" for f, p in policy.items())
            + "".join(f"{line}\n" for line in exempt or [])
            + "\t".join(ratchet.LIST_HEADER) + "\n" + "".join(f"{line}\n" for line in rows))


def run(root: Path, text: str | None, *extra: str) -> tuple[int, str]:
    if text is not None:
        write(root, "LOSAT/tests/owner_sites.tsv", text)
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        try:
            code = ratchet.main(["--root", str(root), *extra])
        except SystemExit as stop:  # argparse's errors
            code = stop.code
    return code, out.getvalue()


class Sites(unittest.TestCase):
    def check(self, files: dict[str, str], want: dict[tuple[str, str, str], int],
              family: str | None = None) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, files)
            got = {key: n for key, n in counts(root).items() if family in (None, key[0])}
            self.assertEqual(got, want, files)

    def code(self, text: str, want: dict[str, int], family: str, rel: str = CODE) -> None:
        """`text` as `rel`; `want`: key -> count in `rel` for `family`."""
        self.check({rel: text}, {(family, f"LOSAT/src/{rel}", k): n for k, n in want.items()},
                   family)


class NcbiEnv(Sites):
    def test_forms_counted(self) -> None:
        self.code(
            "fn f(name: &str) {\n"
            "    std::env::var(\"BATCH_SIZE\");\n"
            "    ::std::env::var_os(\"HOME\");\n"
            "    std::env::var_os(r\"TZ\");\n"
            "    std::env::var(name);\n"
            "    let _ = std::env::vars();\n"
            "    std::env::vars_os().count();\n"
            "    [\"A\"].iter().map(std::env::var_os);\n"
            "    std::env::var(\n        \"PWD\",\n    );\n"
            "}\n",
            {"BATCH_SIZE": 1, "HOME": 1, "TZ": 1, "<expr>": 2, "<all>": 2, "PWD": 1},
            "ncbi-env")

    def test_after_use(self) -> None:
        self.code(
            "use std::env;\nuse std::env as e;\nuse std::env::{self as sys_env};\n"
            "use std::env::var_os;\nuse std::env::{var as getenv, vars};\n"
            "fn f() {\n"
            "    env::var(\"A\");\n    e::var(\"B\");\n    sys_env::var_os(\"C\");\n"
            "    var_os(\"D\");\n    getenv(\"E\");\n    vars();\n"
            "}\n",
            {"A": 1, "B": 1, "C": 1, "D": 1, "E": 1, "<all>": 1}, "ncbi-env")

    def test_glob_use(self) -> None:
        self.code("use std::env::*;\nfn f() { var(\"A\"); }\n", {"A": 1}, "ncbi-env")

    def test_not_sites(self) -> None:
        self.code(
            "use std::env::var_os;\n"
            "fn var(x: &str) {}\n"
            "fn f(x: S) {\n"
            "    std::env::var(\"LOSAT_X_DEBUG\");\n"
            "    env::var_os(\"LOSAT_SWITCH\");\n"
            "    env!(\"CARGO_PKG_VERSION\");\n"
            "    option_env!(\"HOME\");\n"
            "    x.var(\"A\");\n    x.var_os(\"A\");\n    other::env::var(\"A\");\n"
            "    // std::env::var(\"A\")\n"
            "    /* std::env::var_os(\"A\") */\n"
            "    let s = \"std::env::var(\\\"A\\\")\";\n"
            "    let r = r#\"env::var(\"A\")\"#;\n"
            "}\n",
            {}, "ncbi-env")

    def test_bare_name_needs_the_import(self) -> None:
        self.code("fn f() { var(\"A\"); var_os(\"B\"); }\n", {}, "ncbi-env")

    def test_owners(self) -> None:
        text = "fn f() { std::env::var(\"A\"); }\n"
        lib = "pub mod a;\npub mod blastinput;\npub mod utils;\n"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "blastinput/mod.rs": "pub mod ncbi_environment;\n",
                "blastinput/ncbi_environment.rs": text,
                "utils/mod.rs": "pub mod xdiag;\npub mod xswitch;\n",
                "utils/xdiag.rs": text, "utils/xswitch.rs": text,
            }, lib)
            self.assertEqual(counts(root), {})


class TestCode(Sites):
    SITE = "fn f() { std::env::var(\"A\"); }\n"

    def test_test_items(self) -> None:
        self.code(
            "#[cfg(test)]\nmod tests {\n    fn f() { std::env::var(\"A\"); }\n}\n"
            "#[test]\nfn t() { std::env::var(\"B\"); }\n"
            "#[cfg(all(test, feature = \"x\"))]\nfn g() { std::env::var(\"C\"); }\n"
            "#[cfg(any(test, feature = \"x\"))]\nfn h() { std::env::var(\"D\"); }\n"
            "fn k() {\n    #[cfg(test)]\n    std::env::var(\"E\");\n}\n",
            {"D": 1}, "ncbi-env")

    def test_test_files(self) -> None:
        self.check({
            CODE: "#[cfg(test)]\nmod helper;\n",
            "a/helper.rs": "mod deep;\n" + self.SITE,
            "a/helper/deep.rs": self.SITE,
            "inner.rs": "#![cfg(test)]\n" + self.SITE,
            "unreached_tests.rs": self.SITE,
            "tests.rs": self.SITE,
        }, {}, "ncbi-env")

    def test_inner_cfg_test(self) -> None:
        self.check({CODE: "pub mod inner;\n", "a/inner.rs": "#![cfg(test)]\n" + self.SITE},
                   {}, "ncbi-env")

    def test_a_comment_inside_a_mod_declaration(self) -> None:
        # `mod /* c */ x;` declares `x` all the same: its file is test code under `cfg(test)`
        self.check({CODE: "#[cfg(test)]\nmod /* c */ helper;\n", "a/helper.rs": self.SITE},
                   {}, "ncbi-env")

    def test_code_outside_the_lib_tree(self) -> None:
        want = {("ncbi-env", f"LOSAT/src/{rel}", "A"): 1
                for rel in ("main.rs", "bin/tool.rs", "bin/x.rs", "bin/other/main.rs",
                            "bin/other/y.rs", "unreached.rs")}
        self.check({
            "main.rs": self.SITE,
            "bin/tool.rs": "mod x;\n" + self.SITE,  # a crate root: its modules sit beside it
            "bin/x.rs": self.SITE,
            "bin/other/main.rs": "mod y;\n" + self.SITE,
            "bin/other/y.rs": self.SITE,
            "unreached.rs": self.SITE,
        }, want, "ncbi-env")

    def test_reached_by_code_and_by_test(self) -> None:
        self.check({
            CODE: "#[cfg(test)]\n#[path = \"shared.rs\"]\nmod t;\n#[path = \"shared.rs\"]\nmod c;\n",
            "shared.rs": self.SITE,
        }, {("ncbi-env", "LOSAT/src/shared.rs", "A"): 1}, "ncbi-env")


    def test_symlinked_bin_directories_are_not_crate_roots(self) -> None:
        # The walk's file list does not follow directory links, so no root may sit under one.
        with tempfile.TemporaryDirectory() as tmp:
            src = Path(tmp)
            (src / "real").mkdir()
            (src / "real" / "main.rs").write_text("mod helper;\n")
            (src / "lib.rs").write_text("")
            (src / "bin").mkdir()
            (src / "bin" / "t.rs").write_text("")
            try:
                (src / "bin" / "dirlink").symlink_to(src / "real", target_is_directory=True)
                (src / "binlink").symlink_to(src / "bin", target_is_directory=True)
            except OSError as error:
                self.skipTest(f"no symlinks here: {error}")
            self.assertEqual(ratchet.crate_roots(src), ["bin/t.rs", "lib.rs"])
            sub = src / "nested"
            sub.mkdir()
            (sub / "lib.rs").write_text("")
            (sub / "bin").symlink_to(src / "bin", target_is_directory=True)
            self.assertEqual(ratchet.crate_roots(sub), ["lib.rs"])


class OsText(Sites):
    def test_counted(self) -> None:
        self.code(
            "fn f(p: &Path, o: &OsStr) {\n"
            "    println!(\"{}\", p.display());\n"
            "    let s = o.to_string_lossy();\n"
            "    let t = p\n        .display()\n        .to_string();\n"
            "    if !verbose { println!(\"{}\", p.display()); }\n"
            "    if !args.verbose { println!(\"{}\", p.display()); }\n"
            "    if verbosity > 1 { println!(\"{}\", p.display()); }\n"
            "    eprintln!(\"[11] {}\", p.display());\n"
            "}\n",
            {"display": 6, "to_string_lossy": 1}, "os-text")

    def test_not_sites(self) -> None:
        self.code(
            "fn display() {}\n"
            "fn f(p: &Path, s: &mut Shown) {\n"
            "    s.display(p);\n    display();\n"
            "    // p.display()\n    let x = \"p.display()\";\n"
            "}\n",
            {}, "os-text")

    def test_debug_lines(self) -> None:
        self.code(
            "fn f(p: &Path, args: &Args) {\n"
            "    if verbose { eprintln!(\"{}\", p.display()); }\n"
            "    if args.verbose && x { eprintln!(\"{}\", p.display()); }\n"
            "    if debug_enabled() { eprintln!(\"{}\", p.display()); }\n"
            "    if is_DEBUG { eprintln!(\"{}\", p.display()); }\n"
            "    if xdiag::on(\"x\") { eprintln!(\"{}\", p.display()); }\n"
            "    if a { } else if verbose { eprintln!(\"{}\", p.display()); }\n"
            "    while verbose { eprintln!(\"{}\", p.display()); }\n"
            "    match x { Some(y) if verbose => { eprintln!(\"{}\", p.display()); } _ => {} }\n"
            "    if verbose { for q in v { eprintln!(\"{}\", q.display()); } }\n"
            "    eprintln!(\"LOSAT_X_DPCAPTURE: cannot open {}\", p.display());\n"
            "    log(format!(\"{}\", p.to_string_lossy()), \"LOSAT_TRACE\");\n"
            "}\n",
            {}, "os-text")

    def test_guarded_arm_does_not_hide_next_arm(self) -> None:
        self.code(
            "fn f(p: &Path) { match e {\n"
            "    E::Io(e) if verbose => eprintln!(\"{e:?}\"),\n"
            "    E::Path(p) => { eprintln!(\"cannot open {}\", p.display()); }\n"
            "} }\n",
            {"display": 1}, "os-text")

    def test_negated_paren_is_not_debug(self) -> None:
        self.code(
            "fn f(p: &Path) {\n"
            "    if !(verbose) { eprintln!(\"{}\", p.display()); }\n"
            "    if ! ( debug ) { eprintln!(\"{}\", p.display()); }\n"
            "}\n",
            {"display": 2}, "os-text")

    def test_negated_chain_with_spaces_is_not_debug(self) -> None:
        self.code(
            "fn f(p: &Path) {\n"
            "    if ! args . opts ( ) . verbose { eprintln!(\"{}\", p.display()); }\n"
            "    if !args.opts().verbose { eprintln!(\"{}\", p.display()); }\n"
            "}\n",
            {"display": 2}, "os-text")

    def test_long_spaced_chain_before_debug_name_is_linear(self) -> None:
        # `!a .a .a ... || verbose`: the chain never reaches the name, so `verbose` is a debug
        # guard. An ambiguous NEGATED_RE (two `\s*` around the optional call) backtracks 2^n here,
        # so the call runs in a child with a timeout: a regression fails instead of hanging CI.
        code = (
            "import importlib.util, sys\n"
            "spec = importlib.util.spec_from_file_location('owner_site_ratchet', sys.argv[1])\n"
            "r = importlib.util.module_from_spec(spec)\n"
            "sys.modules[spec.name] = r\n"
            "spec.loader.exec_module(r)\n"
            "chain = '!a' + ' .a' * 60\n"
            "print(r.names_debug(chain + ' || verbose '), r.names_debug(chain + ' .verbose '))\n"
        )
        done = subprocess.run(
            [sys.executable, "-I", "-c", code, str(CHECKER_PATH)],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(done.stdout.split(), ["True", "False"], done.stderr)

    def test_tagged_debug_macros(self) -> None:
        self.code(
            "fn f(p: &Path) {\n"
            "    eprintln!(\"[X_REACH] cannot write {}: {e}\", p.display());\n"
            "    eprint!(\"[TBLASTX_STAGE_DUMP] failed {}\", p.display());\n"
            "    let s = format!(\"[COORDS] {}\", g(p.to_string_lossy()));\n"
            "    std::println!(\"[A1_B] {}\", p.display());\n"
            "    print!{\"[X] {}\", p.display()};\n"
            "    eprintln!(r\"[X] {}\", { let q = p.display(); q });\n"
            "    println!(\n        \"[X] {}\",\n        p.display()\n    );\n"
            "    crate::report::ostream::diag_line!(\"[DPCAPTURE] {}\", p.display());\n"
            "}\n",
            {}, "os-text")

    def test_untagged_or_other_macros(self) -> None:
        self.code(
            "fn f(p: &Path, w: &mut W) {\n"
            "    eprintln!(\"[11] database disk image is malformed: {}\", p.display());\n"
            "    eprintln!(\"[x_reach] {}\", p.display());\n"
            "    eprintln!(\" [X] {}\", p.display());\n"
            "    eprintln!(\"{} [X]\", p.display());\n"
            "    writeln!(w, \"[X] {}\", p.display());\n"
            "    g(\"[X] {}\", p.display());\n"
            "    myeprintln!(\"[X] {}\", p.display());\n"
            "    eprintln!(\"[X]\"); p.display();\n"
            "}\n",
            {"display": 8}, "os-text")

    def test_losat_literal_only_in_its_statement(self) -> None:
        self.code(
            "fn f(p: &Path) {\n"
            "    g(\"LOSAT_X\", { println!(\"{}\", p.display()); 1 });\n"
            "}\n",
            {"display": 1}, "os-text")

    def test_owner(self) -> None:
        self.check({CODE: "pub mod os_bytes;\n",
                    "a/os_bytes.rs": "fn f(p: &Path) { p.display(); }\n"},
                   {("os-text", "LOSAT/src/a/os_bytes.rs", "display"): 1}, "os-text")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {"utils/mod.rs": "pub mod os_bytes;\n",
                             "utils/os_bytes.rs": "fn f(p: &Path) { p.display(); }\n"},
                      "pub mod a;\npub mod utils;\n")
            self.assertEqual(counts(root), {})


class DirectIo(Sites):
    def test_stdout_and_stderr(self) -> None:
        self.code(
            "use std::io::{self as sio, stdout};\nuse std::io;\n"
            "fn f() {\n"
            "    std::io::stdout();\n    ::std::io::stdout();\n    io::stdout();\n"
            "    sio::stdout();\n    stdout();\n"
            "    print!(\"a\");\n    println!(\"a\");\n    std::println!(\"a\");\n"
            "    std::io::stderr();\n    io::stderr().lock();\n"
            "    eprint!(\"a\");\n    eprintln!(\"a\");\n    std::eprintln!(\"a\");\n"
            "    ::std::eprint!(\"a\");\n    eprintln!{\"a\"};\n"
            "}\n",
            {"stdout": 5, "stderr": 2, "print": 8}, "direct-io")

    def test_print_field_is_not_stdout(self) -> None:
        self.code(
            "fn f(o: O, print: u8) {\n"
            "    if o.print != 0 {}\n    if print != 0 {}\n    if self.print!=0 {}\n"
            "    println!(\"a\");\n"
            "}\n",
            {"print": 1}, "direct-io")

    def test_not_stdout(self) -> None:
        self.code(
            "fn stdout() {}\n"
            "fn f(x: X) {\n"
            "    x.stdout();\n    my::io::stdout();\n    stdout();\n    sprint!(\"a\");\n"
            "    // println!(\"a\")\n    let s = \"io::stdout()\";\n"
            "    my_eprintln!(\"a\");\n    xeprint!(\"a\");\n    my::eprintln!(\"a\");\n"
            "    // eprintln!(\"a\")\n    let t = \"eprintln!(a)\";\n    if x.eprint != 0 {}\n"
            "}\n",
            {}, "direct-io")

    def test_eprint_in_test_code_is_not_counted(self) -> None:
        # LOSAT's own stderr lines in a unit test module are not sites (line RG-T item W2h).
        self.code(
            "fn f() {\n    eprintln!(\"a\");\n}\n"
            "#[cfg(test)]\nmod tests {\n    fn g() { eprintln!(\"a\"); eprint!(\"b\"); }\n}\n",
            {"print": 1}, "direct-io")

    def test_file_create(self) -> None:
        self.code(
            "use std::fs::{self, File, OpenOptions};\n"
            "fn f(p: &Path) {\n"
            "    File::create(p);\n    std::fs::File::create(p);\n    File::create_new(p);\n"
            "    File::options().write(true);\n    OpenOptions::new();\n"
            "    fs::write(p, b\"\");\n    std::fs::write(p, b\"\");\n"
            "    MyFile::create(p);\n    File::open(p);\n    other::fs::write(p, b\"\");\n"
            "}\n",
            {"file-create": 7}, "direct-io")

    def test_closed_pipe(self) -> None:
        self.code(
            "use crate::report::ostream::ends_like_sigpipe;\n"
            "fn ends_like_sigpipe(e: &Error) -> bool { false }\n"
            "fn f(e: &Error) {\n"
            "    if e.kind() == ErrorKind::BrokenPipe {}\n"
            "    if e.kind() == std::io::ErrorKind::BrokenPipe {}\n"
            "    ends_like_sigpipe(e);\n    errors.iter().any(ends_like_sigpipe);\n"
            "}\n",
            {"closed-pipe": 4}, "direct-io")

    def test_owners(self) -> None:
        text = ("fn f(p: &Path, e: &Error) {\n    std::io::stdout();\n    io::stderr();\n"
                "    File::create(p);\n    if e.kind() == ErrorKind::BrokenPipe {}\n}\n"
                "#[cfg(test)]\nmod tests {\n    fn g() { println!(\"a\"); }\n}\n")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "report/mod.rs": "pub mod ostream;\npub mod run_files;\n",
                "report/ostream.rs": text, "report/run_files.rs": text,
                "ncbi_app/mod.rs": "pub mod files;\n", "ncbi_app/files.rs": text,
                "algorithm/mod.rs": "pub mod psiblast;\n",
                "algorithm/psiblast/mod.rs": "pub mod pssm_save;\n",
                "algorithm/psiblast/pssm_save.rs": text,
            }, "pub mod a;\npub mod report;\npub mod ncbi_app;\npub mod algorithm;\n")
            self.assertEqual(counts(root), {})

    def test_print_macros_count_in_the_owners(self) -> None:
        # A print macro panics when its write fails, in an owner too: key print is nobody's
        # (line RG-T item W2h).
        text = ("fn f() {\n    println!(\"a\");\n    eprintln!(\"b\");\n    std::eprint!(\"c\");\n"
                "    io::stderr();\n}\n")
        owners = ("report/ostream.rs", "report/run_files.rs", "ncbi_app/files.rs",
                  "algorithm/psiblast/pssm_save.rs")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_tree(root, {
                "report/mod.rs": "pub mod ostream;\npub mod run_files;\n",
                "report/ostream.rs": text, "report/run_files.rs": text,
                "ncbi_app/mod.rs": "pub mod files;\n", "ncbi_app/files.rs": text,
                "algorithm/mod.rs": "pub mod psiblast;\n",
                "algorithm/psiblast/mod.rs": "pub mod pssm_save;\n",
                "algorithm/psiblast/pssm_save.rs": text,
            }, "pub mod a;\npub mod report;\npub mod ncbi_app;\npub mod algorithm;\n")
            self.assertEqual(counts(root),
                             {("direct-io", f"LOSAT/src/{rel}", "print"): 3 for rel in owners})


class DbU32(Sites):
    TEXT = ("fn f(n: u64) {\n    let a = n as u32;\n    let b = n as  i32;\n"
            "    let c = n as usize;\n    let d = n as u64;\n    // n as u32\n"
            "    let has u32;\n}\n")

    def test_in_scope(self) -> None:
        for rel in ("seqdb/volume.rs", "writedb/x/y.rs", "report/query_bioseq.rs",
                    "algorithm/tblastx/database.rs"):
            with self.subTest(rel=rel):
                self.code(self.TEXT, {"as u32": 1, "as i32": 1}, "db-u32", rel)

    def test_out_of_scope(self) -> None:
        for rel in (CODE, "report/query_bioseq_x.rs", "seqdbx/a.rs", "algorithm/blastp/database.rs"):
            with self.subTest(rel=rel):
                self.code(self.TEXT, {}, "db-u32", rel)


class WebWait(Sites):
    def web(self, text: str, want: dict[str, int], rel: str = "web/app/tests/e2e/a.spec.ts"
            ) -> None:
        self.check({rel: text}, {("web-wait", rel, k): n for k, n in want.items()}, "web-wait")

    def test_wait_for_timeout(self) -> None:
        self.web(
            "await page.waitForTimeout(100);\n"
            "await page\n  .waitForTimeout(5);\n"
            "const x = a / 2; await page.waitForTimeout(1); const y = b / 3;\n"
            "const t = `${await page.waitForTimeout(1)}`;\n"
            "// page.waitForTimeout(1)\n/* page.waitForTimeout(1) */\n"
            "const s = 'page.waitForTimeout(1)';\nconst u = \"page.waitForTimeout(1)\";\n"
            "const v = `page.waitForTimeout(1) ${x} page.waitForTimeout(1)`;\n"
            "const r = /a.waitForTimeout(1)/;\nconst q = x.filter(Boolean); waitForTimeout(1);\n",
            {"waitForTimeout": 4})

    def test_settle_helpers(self) -> None:
        self.web(
            "function settle() { return new Promise((r) => setTimeout(r, 0)); }\n"
            "async function until(c: () => boolean) {}\n"
            "const settled = async () => {};\n"
            "const waitForIdle = (x: number): Promise<void> => x;\n"
            "let settle = function () {};\n"
            "var until = c => c;\n"
            "export async function waitForReady(page: Page) {}\n"
            "const until = <T,>(c: () => T) => c();\n",
            {"settle-helper": 8})

    def test_not_settle_helpers(self) -> None:
        self.web(
            "const settled = file.refused === last;\n"
            "const settled = (a === b);\n"
            "let until = 5;\n"
            "function waitfor() {}\n"
            "function settleAll() {}\n"
            "// function settle() {}\n"
            "const s = 'function until() {}';\n"
            "await settle();\nawait until(() => ok);\n",
            {})

    def test_owners(self) -> None:
        helpers = ("export function settle() {}\nexport function until() {}\n"
                   "export function settled() {}\nawait page.waitForTimeout(1);\n")
        self.check({"web/app/tests/unit/support/wait.ts": helpers,
                    "web/app/tests/e2e/support/search.ts": helpers},
                   {("web-wait", "web/app/tests/e2e/support/search.ts", "waitForTimeout"): 1,
                    ("web-wait", "web/app/tests/unit/support/wait.ts", "waitForTimeout"): 1},
                   "web-wait")

    def test_node_modules_skipped(self) -> None:
        self.check({"web/app/tests/node_modules/x/a.ts": "await page.waitForTimeout(1);\n"},
                   {}, "web-wait")


SITE = "fn f() {\n    std::env::var(\"A\");\n    std::env::var(\"A\");\n}\n"
ROW = "ncbi-env\tLOSAT/src/a.rs\t{key}\t{n}\t{frozen}\t{case}"
HEADER = "\t".join(ratchet.LIST_HEADER) + "\n"


def row(n: int | str = 2, frozen: int | str | None = None, case: str = "", key: str = "A") -> str:
    """A list row of key `key` in a.rs; `frozen` defaults to the count."""
    return ROW.format(key=key, n=n, frozen=n if frozen is None else frozen, case=case)


def b_row(n: int | str = 2, frozen: int | str | None = None, case: str = "") -> str:
    """`row` in b.rs."""
    return row(n, frozen, case).replace("LOSAT/src/a.rs", "LOSAT/src/b.rs")


class Ratchet(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        make_tree(self.root, {CODE: SITE})

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_clean(self) -> None:
        for listed in (row(), row(2, 2, "#9999: why"), row(2, 1, "#9999: why"),
                       "ncbi-env\tLOSAT/src/a.rs\tA\t2\t2"):
            with self.subTest(listed=listed):
                code, out = run(self.root, tsv([listed]))
                self.assertEqual(code, 0, out)
                self.assertIn("unexpected=0\tstale=0\tbase=-\n", out)

    def test_unexpected_above_count(self) -> None:
        code, out = run(self.root, tsv([row(1, 1, "#9999: why")]))
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tA\tfound=2 listed=1\t"
                      "LOSAT/src/a.rs:2; LOSAT/src/a.rs:3\ta new site (above the row)", out)
        self.assertIn("ncbi_environment.rs", out)
        code, out = run(self.root, tsv([]))
        self.assertEqual(code, 1, out)
        self.assertIn("\tfound=2 listed=0\t", out)

    def test_above_frozen(self) -> None:
        for case in ("", "  "):
            with self.subTest(case=case):
                code, out = run(self.root, tsv([row(2, 1, case)]))
                self.assertEqual(code, 1, out)
                self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tA\tfound=2 listed=2\t", out)
                self.assertIn("above the frozen 1 with an empty case", out)
        for bad in ("fix #1", "N/A", "I/O path", "and/or later", "c++/src/app/x.cpp"):
            with self.subTest(bad=bad):
                code, out = run(self.root, tsv([row(2, 1, bad)]))
                self.assertEqual(code, 1, out)
                self.assertIn("does not start with a pull request or branch", out)
        for good in ("#9999: NCBI reads it here (x.cpp:12)", "#1830 NCBI Int4",
                     "feature/rg-x7 why", "fix/y"):
            with self.subTest(good=good):
                code, out = run(self.root, tsv([row(2, 1, good)]))
                self.assertEqual(code, 0, out)
        # S4: the db-u32 advice names a case form that CASE_RE accepts.
        self.assertIn("`#<pr> NCBI Int4`", ratchet.FAMILY_BY_NAME["db-u32"].advice)

    def test_new_row(self) -> None:
        write(self.root, "LOSAT/src/a.rs", SITE + "fn g() { std::env::var(\"B\"); }\n")
        code, out = run(self.root, tsv([row(), row(1, 0, "#9999: why", key="B")]))
        self.assertEqual(code, 0, out)
        for listed in (row(1, 0, key="B"), "ncbi-env\tLOSAT/src/a.rs\tB\t1\t0"):
            with self.subTest(listed=listed):
                code, out = run(self.root, tsv([row(), listed]))
                self.assertEqual(code, 1, out)
                self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tB\tfound=1 listed=1\t", out)
                self.assertIn("above the frozen 0 with an empty case", out)

    def test_shrink_only(self) -> None:
        shrink = {"ncbi-env": "shrink-only"}
        code, out = run(self.root, tsv([row(2, 1, "#9999: why")], shrink))
        self.assertEqual(code, 1, out)
        self.assertIn("above the frozen 1, and ncbi-env is shrink-only", out)
        code, out = run(self.root, tsv([row(2, 2)], shrink))
        self.assertEqual(code, 0, out)
        write(self.root, "LOSAT/src/a.rs", SITE + "fn g() { std::env::var(\"B\"); }\n")
        rows = [row(), row(1, 0, "#9999: why", key="B")]
        code, out = run(self.root, tsv(rows, shrink))
        self.assertEqual(code, 1, out)
        code, out = run(self.root, tsv(rows, {"db-u32": "shrink-only"}))
        self.assertEqual(code, 0, out)

    def test_stale(self) -> None:
        code, out = run(self.root, tsv([row(3, 3, "#9999: why")]))
        self.assertEqual(code, 0, out)
        self.assertIn("STALE\tncbi-env\tLOSAT/src/a.rs\tA\tfound=2 listed=3\tLOSAT/src/a.rs:2\t",
                      out)
        self.assertIn("lower the row to 2", out)
        self.assertIn("::warning file=LOSAT/tests/owner_sites.tsv::STALE ncbi-env LOSAT/src/a.rs "
                      "A: 2 of 3 sites left: lower the row to 2\n", out)
        self.assertIn("unexpected=0\tstale=1\tbase=-\n", out)
        code, out = run(self.root, None, "--strict")
        self.assertEqual(code, 1, out)
        self.assertIn("stale=1 (strict)", out)
        code, out = run(self.root, tsv([row(), row(1, key="B")]))
        self.assertEqual(code, 0, out)
        self.assertIn("STALE\tncbi-env\tLOSAT/src/a.rs\tB\tfound=0 listed=1\t-\t", out)
        self.assertIn("remove the row", out)

    def test_malformed(self) -> None:
        bad = {
            "count letters": tsv([row("x", 2)]),
            "count zero": tsv([row(0, 0)]),
            "count negative": tsv([row(-1, 0)]),
            "count leading zero": tsv([row("02", 2)]),
            "frozen letters": tsv([row(2, "x")]),
            "frozen negative": tsv([row(2, -1)]),
            "frozen leading zero": tsv([row(2, "01")]),
            "frozen above count": tsv([row(1, 2)]),
            "frozen missing": tsv(["ncbi-env\tLOSAT/src/a.rs\tA\t2"]),
            "seven cells": tsv([row(case="why") + "\tmore"]),
            "duplicate": tsv([row(), row()]),
            "unknown family": tsv(["no-such\tLOSAT/src/a.rs\tA\t2\t2\t"]),
            "unknown key": tsv(["os-text\tLOSAT/src/a.rs\tshow\t2\t2\t"]),
            "empty file": tsv(["ncbi-env\t\tA\t2\t2\t"]),
            "no header row": tsv([row()]).replace(HEADER, ""),
            "old header row": tsv([row()]).replace(HEADER, "family\tfile\tkey\tcount\tnote\n"),
            "row before the header": tsv([row()]).replace(HEADER, row() + "\n" + HEADER),
        }
        for name, text in bad.items():
            with self.subTest(name):
                code, out = run(self.root, text)
                self.assertEqual(code, 2, out)
                self.assertIn("owner-site ratchet error", out)

    def test_malformed_policy(self) -> None:
        rows = [row()]
        bad = {
            "missing": tsv(rows).replace("#policy\tdb-u32\treasons\n", ""),
            "duplicate": tsv(rows) + "#policy\tdb-u32\treasons\n",
            "unknown family": tsv(rows) + "#policy\tno-such\treasons\n",
            "unknown policy": tsv(rows, {"db-u32": "loose"}),
            "four cells": tsv(rows).replace("#policy\tdb-u32\treasons", "#policy\tdb-u32\treasons\tx"),
            "spaces": tsv(rows).replace("#policy\tdb-u32\treasons", "#policy db-u32 reasons"),
        }
        for name, text in bad.items():
            with self.subTest(name):
                code, out = run(self.root, text)
                self.assertEqual(code, 2, out)
                self.assertIn("owner-site ratchet error", out)

    def test_unreadable(self) -> None:
        code, out = run(self.root, None)
        self.assertEqual(code, 2, out)
        code, out = run(self.root, tsv([row()]), "--sites", str(self.root / "missing"))
        self.assertEqual(code, 2, out)

    def test_removed_options(self) -> None:
        for extra in (("--base-tsv", "x"), ("--list", "--note", "x")):
            with self.subTest(extra=extra):
                code, out = run(self.root, tsv([row()]), *extra)
                self.assertEqual(code, 2, out)

    def test_mod_without_file(self) -> None:
        write(self.root, "LOSAT/src/a.rs", "mod gone;\n" + SITE)
        code, out = run(self.root, tsv([row()]))
        self.assertEqual(code, 2, out)
        self.assertIn("no file found for `mod gone;`", out)

    def test_mod_path_from_cfg_attr(self) -> None:
        write(self.root, "LOSAT/src/a.rs", "#[cfg_attr(x, path = \"y.rs\")]\nmod b;\n" + SITE)
        write(self.root, "LOSAT/src/a/b.rs", "")
        code, out = run(self.root, tsv([row()]))
        self.assertEqual(code, 2, out)

    def test_no_lib(self) -> None:
        (self.root / "LOSAT/src/lib.rs").unlink()
        code, out = run(self.root, tsv([row()]))
        self.assertEqual(code, 2, out)

    def test_list_without_a_list(self) -> None:
        code, out = run(self.root, None, "--list")
        self.assertEqual((code, out), (0, HEADER + "ncbi-env\tLOSAT/src/a.rs\tA\t2\t2\t\n"))
        code, out = run(self.root, tsv([]).replace(HEADER, "") + out)
        self.assertEqual(code, 0, out)
        self.assertIn("unexpected=0\tstale=0\tbase=-\n", out)

    def test_list_keeps_case_and_lowers_frozen(self) -> None:
        write(self.root, "LOSAT/src/a.rs", SITE + "fn g() { std::env::var(\"B\"); }\n")
        for listed, want_a in ((row(3, 3, "the case of A"), "2\t2\tthe case of A"),
                               (row(3, 1, "the case of A"), "2\t1\tthe case of A"),
                               ("ncbi-env\tLOSAT/src/a.rs\tA\t2\t2", "2\t2\t")):
            with self.subTest(listed=listed):
                code, out = run(self.root, tsv([listed]), "--list")
                self.assertEqual(code, 0, out)
                self.assertEqual(out, HEADER + f"ncbi-env\tLOSAT/src/a.rs\tA\t{want_a}\n"
                                               "ncbi-env\tLOSAT/src/a.rs\tB\t1\t0\t\n")

    def test_list_malformed_list(self) -> None:
        code, out = run(self.root, tsv([row(0, 0)]), "--list")
        self.assertEqual(code, 2, out)


# ---- batch-driver: the ratchet of #1829, folded into this one; its tests on this harness --------

BATCH = ratchet.FAMILY_BY_NAME["batch-driver"]
BATCH_LIB = "pub mod algorithm;\npub mod blastinput;\n"
BLASTN = "algorithm/blastn/mod.rs"  # under LOSAT/src


def batch_tree(root: Path, files: dict[str, str], lib: str = BATCH_LIB) -> None:
    """A crate under LOSAT/src with algorithm/mod.rs, algorithm/blastn/mod.rs and
    blastinput/mod.rs; `files` (under LOSAT/src) replace or add files."""
    make_tree(root, {"algorithm/mod.rs": "pub mod blastn;\n", BLASTN: "", "blastinput/mod.rs": "",
                     **files}, lib)


def batch_counts(root: Path, exempt: dict[tuple[str, str], int] | None = None
                 ) -> dict[tuple[str, str], int]:
    """The batch-driver counts, (file under LOSAT/src, key) -> n; `exempt`: (file under LOSAT/src,
    iterated expression) -> the loops it takes."""
    spare = {("batch-driver", f"LOSAT/src/{rel}", expr): n
             for (rel, expr), n in (exempt or {}).items()}
    got, _ = ratchet.count(root, (BATCH,), spare)
    return {(rel.removeprefix("LOSAT/src/"), key): found.n for (_, rel, key), found in got.items()}


def batch_row(row: str) -> str:
    """`file kind count [frozen [case]]` (the file under LOSAT/src) as a batch-driver row of the
    list; `frozen` is the count when it is not given."""
    cells = row.split("\t")
    if len(cells) == 3:
        cells.append(cells[2])
    return "\t".join(["batch-driver", f"LOSAT/src/{cells[0]}", *cells[1:]])


def batch_run(root: Path, rows: list[str] | None, *extra: str, exempt: list[str] | None = None,
              policies: dict[str, str] | None = None) -> tuple[int, str]:
    """The ratchet over a list of `rows` (as `batch_row` takes them) and `exempt` lines
    `file<TAB>expression<TAB>count<TAB>reason` (the file under LOSAT/src); None keeps the list."""
    if rows is None:
        return run(root, None, *extra)
    lines = [f"{ratchet.EXEMPT_MARK}\tbatch-driver\tLOSAT/src/{line}" for line in exempt or []]
    return run(root, tsv([batch_row(r) for r in rows], policies, lines), *extra)


class BatchDriver(unittest.TestCase):
    def check(self, text: str, want: dict[str, int], rel: str = BLASTN) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {rel: text})
            got = {kind: n for (file, kind), n in batch_counts(root).items() if file == rel}
            self.assertEqual(got, want, text)

    def test_constructions_of_the_wrap(self) -> None:
        self.check(
            "fn f() {\n"
            "    ErrorAfterBatchReports::new(e);\n"
            "    crate::blastinput::app::ErrorAfterBatchReports::of_batch(1, e);\n"
            "    ErrorAfterBatchReports::after_reads(e, None);\n"
            "    ErrorAfterBatchReports::held(e);\n"
            "    anyhow::Error::new(ErrorAfterBatchReports { error: e, query: None });\n"
            "    let r = ErrorAfterBatchReports { error: e, ..Default::default() };\n"
            "}\n",
            {"wrap": 6},
        )

    def test_a_precise_capturing_bound_is_not_a_use_item(self) -> None:
        # `use<'a>` in `impl Trait + use<'a>` (blastinput/database.rs has it) is no import: the sites up to
        # the next `;` are counted; a real `use` item still is not.
        self.check(
            "use crate::blastinput::query_batch::read_query_batches;\n"
            "fn holders<'a>(x: &'a u8) -> impl Iterator<Item = u8> + use<'a> {\n"
            "    let _w = ErrorAfterBatchReports::new(batch_failure(read_query_batches(x)));\n"
            "    std::iter::empty()\n"
            "}\n"
            "fn h<'a>(x: &'a u8) -> impl Sized + use <'a> {\n"
            "    run_query_batches(x);\n"
            "}\n",
            {"wrap": 2, "reader": 1, "loop": 1},
        )

    def test_a_raw_identifier_use_is_not_a_use_item(self) -> None:
        # `r#use` is a name (a raw identifier), not the keyword: the sites after it are counted.
        self.check(
            "fn f(){ let r#use = read_query_batches(x); }\n"
            "fn g(){ x.r#use(read_query_batches(y)); }\n",
            {"reader": 2},
        )

    def test_types_patterns_methods_and_the_definition_are_not_constructions(self) -> None:
        self.check(
            "pub(crate) struct ErrorAfterBatchReports { pub error: E }\n"
            "impl ErrorAfterBatchReports { }\n"
            "impl std::error::Error for ErrorAfterBatchReports {}\n"
            "fn f(e: anyhow::Error) -> Option<ErrorAfterBatchReports> {\n"
            "    if e.is::<ErrorAfterBatchReports>() {}\n"
            "    match e.downcast::<ErrorAfterBatchReports>() {\n"
            "        Ok(x) => x.title_posts(), _ => 0 };\n"
            "    ErrorAfterBatchReports::title_posts(&x);\n"
            "    let Ok(ErrorAfterBatchReports { error, .. }) = r else { return };\n"
            "    let ErrorAfterBatchReports { error, query } = x;\n"
            "    matches!(r, Err(ErrorAfterBatchReports { query: Some(_), .. }));\n"
            "    match r { ErrorAfterBatchReports { error, query } => 1 }\n"
            "}\n",
            {},
        )

    def test_comments_and_strings_are_not_sites(self) -> None:
        self.check(
            "//! ErrorAfterBatchReports::new, read_query_batches, write_pairwise_prologs\n"
            "/// next_ranged_batch and `for b in query_batches`\n"
            "// QueryBatches::scope_refusal\n"
            "/* BatchCount::next_batch */\n"
            'const A: &str = "ErrorAfterBatchReports::new read_query_batches";\n',
            {},
        )

    def test_reader_and_prolog_calls_but_not_definitions(self) -> None:
        self.check(
            "pub(crate) fn read_query_batches() {}\n"
            "fn write_pairwise_prologs() {}\n"
            "fn f() {\n"
            "    let b = query_batch::read_query_batches(a);\n"
            "    let q = QueryBatches::new(a);\n"
            "    let n = BatchCount::next_batch(a);\n"
            "    write_pairwise_prologs(w);\n"
            "    write_first_batch_prologs(w);\n"
            "    write_format_prolog(w);\n"
            "    write_tabular_prolog(w);\n"
            "    write_tabular_prolog_warning(w);\n"
            "    write_exception_prolog(w);\n"
            "    write_mapped_empty_prologs(w);\n"
            "    write_blastp_pairwise_prolog(w);\n"
            "}\n",
            {"reader": 3, "prolog": 7},
        )

    def test_loops_over_the_query_batches(self) -> None:
        self.check(
            "fn f() {\n"
            "    for (range, input) in ranged_batches.iter() {}\n"
            "    for batch in &query_batches {}\n"
            "    for (i, s) in batches.starts.iter().enumerate() {}\n"
            "    let x = reader.next_ranged_batch();\n"
            "    for batch in batches {}\n"
            "    for r in result_batches {}\n"
            "    for r in 0..n { let query_batches = 1; }\n"
            "    let v = ranged_batches.len();\n"
            "    for r in items {}\n"
            "}\n",
            {"loop": 6},
        )

    def test_loops_are_counted_by_what_they_iterate_not_by_the_variable(self) -> None:
        self.check(
            "fn f() {\n"
            "    for (index, batch) in batches.into_iter().enumerate() {}\n"
            "    for batch in &phi.call.batches {}\n"
            "    for batch in &batches[a..b] {}\n"
            "    for batch in prepare_batches(batches, o).into_iter() {}\n"
            "    for chunk in other {}\n"
            "}\n",
            {"loop": 4},
        )

    def test_field_accesses_of_the_batch_table_are_not_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    let a = batches.starts[3];\n"
            "    batches.starts.truncate(2);\n"
            "    batches.starts.clear();\n"
            "    if batches.starts.is_empty() {}\n"
            "    for (i, s) in batches.starts.iter().enumerate() {}\n"
            "}\n",
            {"loop": 1},
        )

    def test_loops_with_a_brace_pattern_and_iterator_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    for Batch { input, searched } in query_batches {}\n"
            "    for (Batch { input }, n) in query_batches.iter().zip(x) {}\n"
            "    query_batches.iter().try_for_each(|b| g(b))?;\n"
            "    ranged_batches.par_iter().for_each(|b| g(b));\n"
            "    other.iter().for_each(|b| g(b));\n"
            "    let u = Foo { a: 1 };\n"
            "}\n"
            "impl<T> Trait for Batches<T> {\n"
            "    fn g(&self) { for x in 0..n {} }\n"
            "}\n"
            "fn h<F: for<'a> Fn(&'a batches)>(f: F) {}\n",
            {"loop": 4},
        )

    def test_while_let_collect_and_a_for_each_after_a_block_closure_are_loops(self) -> None:
        self.check(
            "fn f() {\n"
            "    while let Some(batch) = query_batches.pop_front() { g(batch)?; }\n"
            "    while let Some(b) = reader.next_ranged_batch() {}\n"
            "    while let Some(x) = queue.pop() {}\n"
            "    while i < batches.len() {}\n"
            "    let r: Vec<_> = query_batches.iter().map(|b| search(b)).collect::<Result<_>>()?;\n"
            "    let v = query_batches.iter().map(|b| s(b)).collect::<anyhow::Result<Vec<_>>>();\n"
            "    let w: Vec<_> = query_batches.iter().map(|b| search(b)).collect::<Vec<_>>();\n"
            "    let u = other.iter().map(|b| search(b)).collect::<Result<Vec<_>, E>>()?;\n"
            "    query_batches.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
            "    items.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
            "    items.iter().for_each(|x| { let batches = 1; });\n"
            "}\n",
            {"loop": 5},
        )

    def test_a_chain_ends_at_the_statement_not_at_a_block_closure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {BLASTN: (
                "fn f() {\n"
                "    let done = 1;\n"
                "    run(|| { x(); }, query_batches.len());\n"
                "    items.iter().map(|b| { g(b) }).for_each(|x| h(x));\n"
                "    let e = match r { A => query_batches.iter().for_each(|b| h(b)), B => () };\n"
                "}\n")})
            sites = ratchet.count(root, (BATCH,))[0][
                ("batch-driver", f"LOSAT/src/{BLASTN}", "loop")].sites
            # the site shows the iterated expression (the old checker's "for_each over ...")
            self.assertEqual(sites, [f"LOSAT/src/{BLASTN}:5 `query_batches.iter()`"])

    def test_a_rename_of_the_wrap_type_is_found_anywhere_outside_test_code(self) -> None:
        for text in (
            "#[cfg(test)]\nmod t { use crate::x::ErrorAfterBatchReports as T; }\n"
            "use crate::x::ErrorAfterBatchReports as Late;\nfn f() { Late::new(e); }\n",
            "type Late = ErrorAfterBatchReports;\nfn f() { Late::new(e); Late { error: e }; }\n",
            "type Late = crate::blastinput::app::ErrorAfterBatchReports;\n",
            "type Late = ErrorAfterBatchReports;\n#[cfg(test)]\nmod t { type T = X; }\n",
        ):
            with self.subTest(text), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                batch_tree(root, {BLASTN: text})
                code, out = batch_run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn("is renamed", out)
        with tempfile.TemporaryDirectory() as tmp:  # in test code, and not a rename
            root = Path(tmp)
            batch_tree(root, {BLASTN: (
                "#[cfg(test)]\nmod t { use crate::x::ErrorAfterBatchReports as T; }\n"
                "#[cfg(test)]\ntype U = ErrorAfterBatchReports;\n"
                "type R = Result<ErrorAfterBatchReports, E>;\n")})
            self.assertEqual(batch_run(root, [])[0], 0)

    def test_a_rename_in_an_owner_file_stops_the_check_too(self) -> None:
        for owner in ("batch_run", "query_batch", "seq_range"):
            with self.subTest(owner), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                batch_tree(root, {
                    "blastinput/mod.rs": f"pub mod {owner};\n",
                    f"blastinput/{owner}.rs": "use crate::x::ErrorAfterBatchReports as Late;\n",
                })
                code, out = batch_run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn(f"{SRC}/blastinput/{owner}.rs:1", out)

    def test_a_name_inside_a_longer_name_is_not_a_site(self) -> None:
        # As the old checker's leading `\b` decided: a word character before the name (`_`, a
        # digit, a letter of any script) hides it, and a name may start inside a longer match.
        self.check(
            "fn f() {\n"
            "    MyErrorAfterBatchReports::new(e);\n"
            "    \u00e9ErrorAfterBatchReports::new(e);\n"
            "    my_read_query_batches(a);\n"
            "    not_batch_failure(e);\n"
            "    x2write_format_prolog(w);\n"
            "    re_next_ranged_batch(r);\n"
            "    transfor b in batches {}\n"
            "    xErrorAfterBatchReports::ErrorAfterBatchReports::new(e);\n"
            "}\n",
            {"wrap": 1},
        )

    def test_run_query_batches_next_ranged_batch_and_the_planner(self) -> None:
        self.check(
            "fn run_query_batches() {}\n"
            "fn next_ranged_batch() {}\n"
            "fn f() {\n"
            "    run_query_batches(a);\n"
            "    search.run_query_batches(a);\n"
            "    next_ranged_batch(a);\n"
            "    let b = query_input.batches(batch_size);\n"
            "    let c = QueryInput::whole(r)\n"
            "        .batches(n);\n"
            "    let d = traced.batches(&spans);\n"
            "    let e = engine.batches(&[count]);\n"
            "}\n",
            {"loop": 4, "reader": 2},
        )

    def test_reader_names_of_blastx_and_use_items_are_not_sites(self) -> None:
        self.check(
            "use crate::a::{read_batches, QueryBatchReader, write_pairwise_prologs};\n"
            "use crate::b::read_source_batches;\n"
            "pub(crate) use self::c::{\n    BatchCount::next_batch,\n    after_batch_reports,\n};\n"
            "pub(crate) fn read_batches() {}\n"
            "fn f(read: &mut QueryBatchReader<'_>) {\n"
            "    stream.read_batches(a);\n"
            "    read_source_batches(a);\n"
            "}\n",
            {"reader": 3},
        )

    def test_helpers_that_make_the_wrap_are_counted_at_their_callers(self) -> None:
        self.check(
            "fn after_batch_reports(e: E) -> E { ErrorAfterBatchReports::new(e) }\n"
            "fn batch_failure(e: E) -> E { e }\n"
            "fn search_error_held(e: E) -> E { e }\n"
            "fn f() {\n"
            "    return Err(after_batch_reports(e));\n"
            "    batch_failure(e);\n"
            "    split_steps::batch_failure(args, 0, e);\n"
            "    map_err(&after_batch_reports);\n"
            "    super::native::search_error_held(e);\n"
            "}\n",
            {"wrap": 6},
        )

    def test_a_match_guard_is_a_pattern_not_a_construction(self) -> None:
        self.check(
            "fn f(r: R) {\n"
            "    match r {\n"
            "        Ok(ErrorAfterBatchReports { error, query }) if query.is_some() => 1,\n"
            "        Err(ErrorAfterBatchReports { error, query })\n"
            "            if error.is_empty() => 2,\n"
            "        _ => 3,\n"
            "    }\n"
            "}\n",
            {},
        )

    def test_the_blastx_prolog_writer_is_counted_only_under_blastx(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {
                "algorithm/mod.rs": "pub mod blastn;\npub mod blastx;\n",
                "algorithm/blastx/mod.rs": "",
                "algorithm/blastx/native.rs": "fn f() { report::write_prolog(w); }\n",
                BLASTN: "fn f() { report::write_prolog(w); }\n",
            })
            write(root, "LOSAT/src/algorithm/blastx/mod.rs", "mod native;\n")
            self.assertEqual(batch_counts(root), {("algorithm/blastx/native.rs", "prolog"): 1})

    def test_the_readers_own_module_is_not_counted_for_reader_and_loop(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {
                "blastinput/mod.rs": "pub mod query_batch;\npub mod seq_range;\n",
                "blastinput/query_batch.rs":
                    "fn a() { read_batches(x); next_ranged_batch(y); "
                    "write_pairwise_prologs(w); }\n",
                "blastinput/seq_range.rs": "fn a() { for b in batches {} x.batches(n); }\n",
            })
            self.assertEqual(batch_counts(root), {("blastinput/query_batch.rs", "prolog"): 1})

    def test_an_exempted_loop_is_not_counted_up_to_its_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {BLASTN: (
                "fn f() {\n    for b in &mut batches {}\n    for b in &mut  batches {}\n"
                "    for b in &mut batches {}\n    for b in batches {}\n}\n")})
            exempt = {(BLASTN, "&mut batches"): 2}
            self.assertEqual(batch_counts(root, exempt), {(BLASTN, "loop"): 2})

    def test_a_test_loop_does_not_take_the_exemption_of_a_production_loop(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {BLASTN: (
                "#[cfg(test)]\nmod t { fn a() { for b in &mut batches {} } }\n"
                "fn f() { for b in &mut batches {} }\n"
                "fn g() { for b in &mut batches {} }\n")})
            spare = ("batch-driver", f"LOSAT/src/{BLASTN}", "&mut batches")
            got, used = ratchet.count(root, (BATCH,), {spare: 1})
            key = ("batch-driver", f"LOSAT/src/{BLASTN}", "loop")
            self.assertEqual({k: found.n for k, found in got.items()}, {key: 1})
            self.assertEqual(used, {spare: 1})
            self.assertEqual(got[key].sites, [f"LOSAT/src/{BLASTN}:4 `&mut batches`"])

    def test_test_code_is_left_out(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {
                BLASTN: (
                    "#[cfg(test)]\nmod loops_tests;\nmod helper;\n"
                    "fn code() { ErrorAfterBatchReports::new(e); }\n"
                    "#[cfg(test)]\nmod inline { fn t() { ErrorAfterBatchReports::new(e); } }\n"
                    "#[test]\nfn one() { ErrorAfterBatchReports::new(e); }\n"
                    "#[cfg(test)]\nfn two() { read_query_batches(a); }\n"
                    "#[cfg(not(test))]\nfn three() { read_query_batches(a); }\n"
                ),
                "algorithm/blastn/loops_tests.rs": "fn t() { ErrorAfterBatchReports::new(e); }\n",
                "algorithm/blastn/helper.rs": "fn h() { ErrorAfterBatchReports::new(e); }\n",
            })
            self.assertEqual(batch_counts(root), {
                (BLASTN, "wrap"): 1,
                (BLASTN, "reader"): 1,
                ("algorithm/blastn/helper.rs", "wrap"): 1,
            })

    def test_a_tests_file_the_tree_does_not_reach_is_test_code(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {
                "algorithm/blastn/orphan_tests.rs": "fn t() { read_query_batches(a); }\n",
                "algorithm/blastn/orphan.rs": "fn t() { read_query_batches(a); }\n",
            })
            self.assertEqual(batch_counts(root), {("algorithm/blastn/orphan.rs", "reader"): 1})

    def test_the_driver_file_is_not_counted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            batch_tree(root, {
                "blastinput/mod.rs": "pub mod batch_run;\n",
                "blastinput/batch_run.rs":
                    "fn run() { read_query_batches(a); write_pairwise_prologs(w); }\n",
            })
            self.assertEqual(batch_counts(root), {})


class BatchDriverRatchet(unittest.TestCase):
    WHERE = f"LOSAT/src/{BLASTN}"

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        batch_tree(self.root, {BLASTN: (
            "fn f() {\n"
            "    ErrorAfterBatchReports::new(a);\n"
            "    ErrorAfterBatchReports::new(b);\n"
            "    read_query_batches(c);\n"
            "}\n")})

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def unexpected(self, out: str) -> list[str]:
        return [line for line in out.splitlines() if line.startswith("UNEXPECTED")]

    def test_listed_counts_pass(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 0, out)
        self.assertIn("unexpected=0\tstale=0", out)

    def test_a_count_above_the_row_is_unexpected_and_names_every_site(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 1, out)
        cells = self.unexpected(out)[0].split("\t")
        self.assertEqual(cells[1:5], ["batch-driver", self.WHERE, "wrap", "found=2 listed=1"])
        # every site: the new one is one of them
        self.assertEqual(cells[5].split("; "), [f"{self.WHERE}:2", f"{self.WHERE}:3"])
        self.assertIn("unexpected=1\tstale=0", out)
        self.assertIn("above the row", cells[6])

    def test_every_unexpected_says_to_move_the_code_onto_the_driver(self) -> None:
        # The old message named the cut's date; this check holds no date (the `#policy` line
        # does), and each UNEXPECTED says what to do instead.
        cases = {
            "above the row": ([f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"], None),
            "above frozen, no case": ([f"{BLASTN}\twrap\t2\t1\t", f"{BLASTN}\treader\t1"], None),
            "not listed": ([f"{BLASTN}\twrap\t2"], None),
            "shrink-only": ([f"{BLASTN}\twrap\t2\t1\t#1900", f"{BLASTN}\treader\t1"],
                            {"batch-driver": "shrink-only"}),
        }
        for name, (rows, policies) in cases.items():
            with self.subTest(name):
                code, out = batch_run(self.root, rows, policies=policies)
                self.assertEqual(code, 1, out)
                (line,) = self.unexpected(out)
                self.assertIn("move the code onto the one batch driver", line)
                self.assertIn(ratchet.FAMILY_BY_NAME["batch-driver"].advice, line)
        line = self.unexpected(batch_run(self.root, cases["above the row"][0])[1])[0]
        self.assertIn("under policy reasons, raise the row", line)
        self.assertIn("name the pull request (`#<number>`) or branch at the start of the row's "
                      "column case", line)

    def test_a_raised_row_passes_with_a_case_and_fails_without(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2\t1\t#1900 a v0.2.0 fix",
                                          f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 0, out)
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2\t1\t", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 1, out)  # raised above `frozen`, no case
        self.assertIn(f"UNEXPECTED\tbatch-driver\t{self.WHERE}\twrap\tfound=2 listed=2", out)
        self.assertIn("above the frozen 1 with an empty case", out)
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2\t1", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 1, out)  # a row that ends after `frozen` has an empty case
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t1\t1\t#1900", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 1, out)  # a case does not raise the row
        self.assertIn("above the row", out)

    def test_a_row_that_is_not_listed_has_frozen_0_and_needs_a_case(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1\t0\t#1901"])
        self.assertEqual(code, 0, out)
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1\t0\t"])
        self.assertEqual(code, 1, out)
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2"])
        self.assertEqual(code, 1, out)
        self.assertIn(f"UNEXPECTED\tbatch-driver\t{self.WHERE}\treader\tfound=1 listed=0", out)

    def test_a_case_may_stay_on_a_row_that_fell_back_to_frozen(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2\t2\t#1900", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 0, out)

    def test_an_unlisted_file_or_kind_is_unexpected(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2"])
        self.assertEqual(code, 1, out)
        self.assertIn(f"UNEXPECTED\tbatch-driver\t{self.WHERE}\treader\tfound=1 listed=0", out)

    def test_a_count_below_the_list_or_a_gone_row_is_stale(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t3", f"{BLASTN}\treader\t1",
                                          "algorithm/blastn/gone.rs\tloop\t1"])
        self.assertEqual(code, 0, out)  # STALE alone does not fail
        self.assertEqual(batch_run(self.root, None, "--strict")[0], 1)
        self.assertIn("::warning file=LOSAT/tests/owner_sites.tsv::STALE "
                      f"batch-driver {self.WHERE} wrap: 2 of 3 sites left: lower the row to 2", out)
        self.assertIn("::warning file=LOSAT/tests/owner_sites.tsv::STALE batch-driver "
                      "LOSAT/src/algorithm/blastn/gone.rs loop: 0 of 1 sites left: remove the row",
                      out)
        self.assertIn(f"STALE\tbatch-driver\t{self.WHERE}\twrap\tfound=2 listed=3", out)
        self.assertIn("STALE\tbatch-driver\tLOSAT/src/algorithm/blastn/gone.rs\tloop\t"
                      "found=0 listed=1\t-", out)
        self.assertIn("unexpected=0\tstale=2", out)

    def test_stale_is_printed_without_failing_and_fails_with_strict(self) -> None:
        rows = [f"{BLASTN}\twrap\t3", f"{BLASTN}\treader\t1"]
        code, out = batch_run(self.root, rows)
        self.assertEqual(code, 0, out)
        self.assertIn(f"STALE\tbatch-driver\t{self.WHERE}\twrap", out)
        self.assertNotIn("UNEXPECTED", out)
        code, out = batch_run(self.root, rows, "--strict")
        self.assertEqual(code, 1, out)
        self.assertIn("unexpected=0\tstale=1", out)
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"], "--strict")
        self.assertEqual(code, 0, out)

    def test_unexpected_fails_without_strict_too(self) -> None:
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t1", f"{BLASTN}\treader\t1"])
        self.assertEqual(code, 1, out)

    def test_the_sites_option_reads_another_list(self) -> None:
        other = self.root / "other.tsv"
        other.write_text(tsv([batch_row(f"{BLASTN}\twrap\t2\t2"),
                              batch_row(f"{BLASTN}\treader\t1\t1")]), encoding="utf-8")
        code, out = batch_run(self.root, [f"{BLASTN}\twrap\t1"], "--sites", str(other))
        self.assertEqual(code, 0, out)
        self.assertIn("unexpected=0\tstale=0", out)

    def test_a_listed_exemption_that_is_gone_is_stale_and_a_malformed_one_exits_2(self) -> None:
        rows = [f"{BLASTN}\twrap\t2", f"{BLASTN}\treader\t1"]
        code, out = batch_run(self.root, rows, exempt=[f"{BLASTN}\t&mut batches\t1\tsimd lanes"])
        self.assertEqual(code, 0, out)
        self.assertIn(f"STALE\tbatch-driver\t{self.WHERE}\t#exempt `&mut batches`\t"
                      "found=0 listed=1\t-\t", out)
        self.assertIn("::warning file=LOSAT/tests/owner_sites.tsv::STALE batch-driver "
                      f"{self.WHERE} #exempt `&mut batches`: 0 of 1 exempted sites left: "
                      "remove the line", out)
        self.assertEqual(batch_run(self.root, rows, "--strict",
                                   exempt=[f"{BLASTN}\t&mut batches\t1\tsimd lanes"])[0], 1)
        for bad in (
            [f"{BLASTN}\t&mut batches\t1\t"],  # no reason
            [f"{BLASTN}\t&mut  batches\t1\tsimd"],  # spaces not collapsed
            [f"{BLASTN}\t&mut batches\t0\tsimd"],
            [f"{BLASTN}\tb\t1\tr", f"{BLASTN}\tb\t2\tr"],
            [f"{BLASTN}\t&mut batches\t1"],  # five cells
            [f"{BLASTN}\t&mut batches\t1\tsimd\tmore"],  # seven cells
            ["algorithm/blastn/mod\t&mut batches\t1\tsimd"],  # not a .rs file
            [f"{BLASTN}\t\t1\tsimd"],  # no expression
        ):
            with self.subTest(bad=bad):
                code, out = batch_run(self.root, rows, exempt=bad)
                self.assertEqual(code, 2, out)
                self.assertIn("owner-site ratchet error", out)
        text = tsv([batch_row(r) for r in rows],
                   exempt=[f"#exempt\tno-such\tLOSAT/src/{BLASTN}\tb\t1\tr"])
        self.assertEqual(run(self.root, text)[0], 2)  # an unknown family

    def test_an_exemption_takes_its_count_and_the_loops_beyond_it_are_sites(self) -> None:
        # Not STALE: a loop beyond the exemption's count is counted as a site (as before the fold).
        write(self.root, f"LOSAT/src/{BLASTN}",
              "fn f() {\n    for b in &mut batches {}\n    for b in &mut batches {}\n"
              "    for b in &mut batches {}\n}\n")
        lanes = f"{BLASTN}\t&mut batches\t{{}}\tsimd lanes"
        code, out = batch_run(self.root, [f"{BLASTN}\tloop\t1"], exempt=[lanes.format(2)])
        self.assertEqual(code, 0, out)
        self.assertIn("exempt=2\tunexpected=0\tstale=0", out)
        code, out = batch_run(self.root, [], exempt=[lanes.format(2)])
        self.assertEqual(code, 1, out)
        self.assertIn(f"UNEXPECTED\tbatch-driver\t{self.WHERE}\tloop\tfound=1 listed=0\t"
                      f"{self.WHERE}:4 `&mut batches`\t", out)
        code, out = batch_run(self.root, [], exempt=[lanes.format(3)])
        self.assertEqual(code, 0, out)
        code, out = batch_run(self.root, [], exempt=[lanes.format(4)])
        self.assertEqual(code, 0, out)
        self.assertIn(f"STALE\tbatch-driver\t{self.WHERE}\t#exempt `&mut batches`\t"
                      "found=3 listed=4\t-\tfewer sites than the exemption takes: lower its count "
                      "to 3", out)

    def test_a_rename_of_the_wrap_type_exits_2(self) -> None:
        write(self.root, f"LOSAT/src/{BLASTN}",
              "use crate::blastinput::app::ErrorAfterBatchReports as Late;\n"
              "fn f() { Late::new(e); }\n")
        code, out = batch_run(self.root, [])
        self.assertEqual(code, 2, out)
        self.assertIn("is renamed", out)
        self.assertIn(f"{self.WHERE}:1", out)

    def test_list_without_a_list_file_freezes_every_count(self) -> None:
        code, out = batch_run(self.root, None, "--list")
        self.assertEqual(code, 0, out)
        self.assertEqual(out.splitlines(), [  # sorted by family, file and key
            HEADER.rstrip("\n"), f"batch-driver\t{self.WHERE}\treader\t1\t1\t",
            f"batch-driver\t{self.WHERE}\twrap\t2\t2\t"])

    def test_list_keeps_the_case_and_frozen_and_gives_a_new_row_frozen_0(self) -> None:
        write(self.root, "LOSAT/tests/owner_sites.tsv",
              tsv([batch_row(f"{BLASTN}\twrap\t1\t1\t#1900")]))
        code, out = batch_run(self.root, None, "--list")
        self.assertEqual(code, 0, out)
        self.assertEqual(out.splitlines()[1:], [
            f"batch-driver\t{self.WHERE}\treader\t1\t0\t",
            f"batch-driver\t{self.WHERE}\twrap\t2\t1\t#1900"])
        # the listed rows after `--list` fail the check until the new row names its case
        self.assertEqual(batch_run(self.root, [f"{BLASTN}\twrap\t2\t1\t#1900",
                                               f"{BLASTN}\treader\t1\t0"])[0], 1)

    def test_list_lowers_frozen_to_a_count_that_fell(self) -> None:
        write(self.root, "LOSAT/tests/owner_sites.tsv",
              tsv([batch_row(f"{BLASTN}\twrap\t5\t4\t#1900")]))
        code, out = batch_run(self.root, None, "--list")
        self.assertEqual(code, 0, out)
        self.assertEqual(out.splitlines()[2], f"batch-driver\t{self.WHERE}\twrap\t2\t2\t#1900")

    def test_list_with_a_malformed_list_exits_2_and_only_a_missing_list_is_empty(self) -> None:
        write(self.root, "LOSAT/tests/owner_sites.tsv",
              tsv([batch_row(f"{BLASTN}\twrap\t2")]).replace(HEADER, ""))
        code, out = batch_run(self.root, None, "--list")
        self.assertEqual(code, 2, out)
        self.assertIn("header", out)
        write(self.root, "LOSAT/tests/owner_sites.tsv",
              tsv([f"batch-driver\t{self.WHERE}\twrap\ttwo\t2"]))
        self.assertEqual(batch_run(self.root, None, "--list")[0], 2)

    def test_a_malformed_list_or_tree_exits_2(self) -> None:
        for rows in (
            [f"{BLASTN}\twrap\t2\t1\tcase\textra"],
            [f"{BLASTN}\twrap\t2\tcase"],  # `frozen` is not a number
            [f"{BLASTN}\twrap\t2\t-1"],
            [f"{BLASTN}\tsometimes\t2"],
            [f"{BLASTN}\twrap\t0"],
            [f"{BLASTN}\twrap\ttwo"],
            ["algorithm/blastn/mod\twrap\t2"],
            [f"{BLASTN}\twrap\t2", f"{BLASTN}\twrap\t1"],
        ):
            with self.subTest(rows=rows):
                self.assertEqual(batch_run(self.root, rows)[0], 2, rows)
        rows = [batch_row(f"{BLASTN}\twrap\t2")]
        code, out = run(self.root, tsv(rows).replace(HEADER, ""))
        self.assertEqual(code, 2)
        self.assertIn("header", out)
        code, out = run(self.root, tsv(rows).replace(HEADER, "family\tfile\tkey\tcount\tcase\n"))
        self.assertEqual(code, 2)
        self.assertIn("header", out)
        (self.root / "LOSAT/src/lib.rs").unlink()
        self.assertEqual(batch_run(self.root, [])[0], 2)

    def test_a_module_that_cannot_be_followed_exits_2(self) -> None:
        cases = {
            "no file found for `mod missing;`": {BLASTN: "mod missing;\n"},
            "takes its path from `cfg_attr`": {
                BLASTN: '#[cfg_attr(unix, path = "imp_unix.rs")]\nmod imp;\n',
                "algorithm/blastn/imp.rs": "",
                "algorithm/blastn/imp_unix.rs": "",
            },
        }
        for message, files in cases.items():
            with self.subTest(message), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                batch_tree(root, files)
                code, out = batch_run(root, [])
                self.assertEqual(code, 2, out)
                self.assertIn(f"LOSAT/src/{BLASTN}:", out)
                self.assertIn(message, out)


class MaskTs(unittest.TestCase):
    def test_offsets_kept(self) -> None:
        text = "a = 'x\\'y'; // c\nb = `t ${ {k: 1}.k } u`; /* d\n e */ c = /re[/]/g;\n"
        masked = ratchet.mask_ts(text)
        self.assertEqual(len(masked), len(text))
        self.assertEqual(masked.count("\n"), text.count("\n"))
        self.assertIn("{k: 1}.k", masked)
        for gone in ("x\\'y", "// c", "t ", " u", "e */", "re[/]"):
            self.assertNotIn(gone, masked)


SCOPE = ratchet.FAMILY_BY_NAME["scope"]
HAS_KEY = "fn f(scope: &Scope, keys: &[u64]) -> bool {\n    scope.has_key(keys)\n}\n"
# The owner of `has_key` in the scope trees (`owner.rs`, under LOSAT/src).
SCOPE_OWNER_RS = ("pub(crate) struct Scope;\nimpl Scope {\n"
                  "    pub(crate) fn has_key(&self, k: &[u64]) -> bool { !k.is_empty() }\n}\n")
SCOPE_OWNERS = OWNERS_HEADER + "owner\tScope\tthe test's owner\t-\n"


def scope_tree(root: Path, files: dict[str, str], owners: str = SCOPE_OWNERS) -> None:
    """A crate with the owner `Scope` (owner.rs, which no module declares: code) and `files` (as
    make_tree takes them)."""
    make_tree(root, {"owner.rs": SCOPE_OWNER_RS, "LOSAT/tests/scope_owners.tsv": owners, **files})


def scope_sites(root: Path) -> dict[tuple[str, str], list[int]]:
    """Family scope's sites, (file under LOSAT/src, key) -> lines."""
    got, _ = ratchet.count(root, (SCOPE,))
    return {(rel.removeprefix("LOSAT/src/"), key): [int(s.rsplit(":", 1)[1]) for s in found.sites]
            for (_, rel, key), found in got.items()}


class Scope(unittest.TestCase):
    """Family scope: check_scope_sites.py's kinds, counted by this walk (test_check_scope_sites.py
    tests the kinds)."""

    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_test_code_is_not_counted(self) -> None:
        lib = (
            "mod a;\nmod named_tests;\n"
            "#[cfg(test)]\n#[path = \"a_tests.rs\"]\nmod a_tests;\n"
            "#[cfg(all(test, feature = \"x\"))]\nmod b_tests;\n"
        )
        a = (
            HAS_KEY
            + "#[cfg(test)]\nfn helper(s: &Scope) -> bool { s.has_key(&[]) }\n"
            + "#[test]\nfn t() { assert!(s.has_key(&[])); }\n"
            + "#[cfg(test)]\nimpl Scope {\n    fn of(s: &Scope) -> bool { s.has_key(&[]) }\n}\n"
            + "#[cfg(any(test, feature = \"x\"))]\n"
            + "fn either(s: &Scope) -> bool { s.has_key(&[]) }\n"
            # A `#[cfg(test)]` match arm with a block body hides only itself.
            + "fn arm(x: u32, s: &Scope) -> bool {\n"
            + "    match x {\n        #[cfg(test)]\n        0 => { s.has_key(&[]) }\n"
            + "        _ => { s.has_key(&[1]) }\n    }\n}\n"
        )
        scope_tree(self.root, {
            "lib.rs": lib,
            "a.rs": a,
            "a_tests.rs": HAS_KEY,
            "b_tests.rs": "mod deeper;\n" + HAS_KEY,
            "b_tests/deeper.rs": HAS_KEY,
            # Named like a test file but read by the build: counted.
            "named_tests.rs": HAS_KEY,
            # Named like a test file and reached by no crate root: test code.
            "loose_tests.rs": HAS_KEY,
        })
        self.assertEqual(scope_sites(self.root), {("a.rs", "lookup"): [2, 13, 18],
                                                  ("named_tests.rs", "lookup"): [2]})

    def test_a_typed_call_counts_in_a_file_that_names_no_owner(self) -> None:
        # `c.rs` names neither an owner nor a counted name: only its `typed` call on a field
        # that holds an owner brings it in; `d.rs` has the call in a comment only.
        scope_tree(self.root, {
            "lib.rs": "mod owner;\nmod held;\nmod c;\nmod d;\n",
            "held.rs": ("pub(crate) struct R {\n    pub(crate) seen: Scope,\n}\n"
                        "impl Scope {\n    pub(crate) fn load(&self) -> u32 { 0 }\n}\n"),
            "c.rs": "fn f(r: &R) -> u32 {\n    r.seen\n        .load()\n}\n",
            "d.rs": "fn f() {}\n// r.seen.load()\n",
        }, SCOPE_OWNERS + "typed\tload\tthe test's typed name\t-\n")
        self.assertEqual(scope_sites(self.root), {("c.rs", "lookup"): [3]})

    def test_the_scope_module_and_the_owners_are_not_counted(self) -> None:
        scope_tree(self.root, {
            "lib.rs": "mod scope;\nmod blastinput;\nmod seqid;\n",
            "scope/mod.rs": "mod find;\n" + HAS_KEY + "fn w() { ScopeWalk::new(a, b); }\n",
            "scope/find.rs": HAS_KEY + "fn q() -> QueryScope { QueryScope::default() }\n",
            "blastinput/mod.rs": "mod query_batch;\n",
            # query_batch.rs builds query scopes: only its other kinds count.
            "blastinput/query_batch.rs": HAS_KEY + "fn q() { QueryScope::default(); }\n",
            "seqid/mod.rs": "mod relation;\n",
            # relation.rs owns the index types: its lookups and builds are not sites.
            "seqid/relation.rs": HAS_KEY + "fn q() { QueryIndex::default(); }\n"
                                 + "fn r(s: &S) { s.reported_keys(); }\n",
        })
        self.assertEqual(scope_sites(self.root), {("blastinput/query_batch.rs", "lookup"): [2],
                                                  ("seqid/relation.rs", "subject_keys"): [5]})
        self.assertIsNone(SCOPE.owned("LOSAT/src/scopes/a.rs"))
        self.assertEqual(SCOPE.owned("LOSAT/src/scope.rs"), ())
        self.assertEqual(SCOPE.owned("LOSAT/src/scope/x/y.rs"), ())

    def test_scope_rows_in_the_list(self) -> None:
        scope_tree(self.root, {CODE: HAS_KEY})
        code, out = run(self.root, tsv(["scope\tLOSAT/src/a.rs\tlookup\t1\t1"]))
        self.assertEqual(code, 0, out)
        code, out = run(self.root, tsv([]))
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tscope\tLOSAT/src/a.rs\tlookup\tfound=1 listed=0\t"
                      "LOSAT/src/a.rs:2\ta new site (above the row): go through the owner "
                      "(LOSAT/src/scope/", out)
        code, out = run(self.root, tsv(["scope\tLOSAT/src/a.rs\tquery\t1\t1"]))
        self.assertEqual(code, 2, out)
        self.assertIn("unknown key `query` for scope", out)

    def test_a_malformed_owners_table_or_source_stops_the_check(self) -> None:
        scope_tree(self.root, {CODE: HAS_KEY})
        listed = tsv(["scope\tLOSAT/src/a.rs\tlookup\t1\t1"])
        for owners, error in (
                (SCOPE_OWNERS + "site\tq.has_key\tr\t-\n",
                 "`site` rows of a name that no `typed` row names"),
                # A bare `not-a-site` name: rows name the owner (`Scope::len`).
                (SCOPE_OWNERS + "not-a-site\tlen\tr\t-\n", "not-a-site<TAB>Owner::name"),
                (SCOPE_OWNERS + "not-a-site\tOther::len\tr\t-\n",
                 "`not-a-site` rows of a type that no `owner` row names: Other::len")):
            write(self.root, "LOSAT/tests/scope_owners.tsv", owners)
            code, out = run(self.root, listed)
            self.assertEqual(code, 2, out)
            self.assertIn(error, out)
        write(self.root, "LOSAT/tests/scope_owners.tsv", SCOPE_OWNERS)
        (self.root / "LOSAT/src/a.rs").write_bytes(b"fn f() { s.has_key(k) }\n// \xff\n")
        code, out = run(self.root, listed)
        self.assertEqual(code, 2, out)
        self.assertIn("LOSAT/src/a.rs: not UTF-8 (invalid start byte at byte 27)", out)


def git(root: Path, *args: str) -> str:
    done = subprocess.run(["git", "-C", str(root), "-c", "user.name=t", "-c", "user.email=t@t",
                           "-c", "commit.gpgsign=false", *args],
                          capture_output=True, text=True, check=True)
    return done.stdout.strip()


EXEMPT = f"{ratchet.EXEMPT_MARK}\tbatch-driver\tLOSAT/src/a.rs\tbatches"
SHRINK = {"ncbi-env": "shrink-only"}
THREE = SITE + "fn g() {\n    std::env::var(\"A\");\n}\n"  # a.rs with one site more


class Base(unittest.TestCase):
    """`--base`: the list and family scope's owners' table against their copies at a commit."""

    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        scope_tree(self.root, {CODE: SITE})
        git(self.root, "init", "-q")
        self.base = self.commit(tsv([row()]))

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def commit(self, listed: str | None = None) -> str:
        if listed is not None:
            write(self.root, "LOSAT/tests/owner_sites.tsv", listed)
        git(self.root, "add", "-A")
        git(self.root, "commit", "-qm", "base", "--allow-empty")
        return git(self.root, "rev-parse", "HEAD")

    def against(self, listed: str, base: str | None = None) -> tuple[int, str]:
        return run(self.root, listed, "--base", base or self.base)

    def src(self, rel: str, text: str) -> None:
        write(self.root, f"LOSAT/src/{rel}", text)

    def with_b(self, text: str = "") -> None:
        self.src("lib.rs", LIB + "pub mod b;\n")
        self.src("b.rs", text)

    def test_the_same_list_passes_and_says_its_base(self) -> None:
        code, out = self.against(tsv([row()]))
        self.assertEqual(code, 0, out)
        self.assertIn(f"unexpected=0\tstale=0\tbase={self.base}\n", out)
        self.assertNotIn("NOTE", out)

    def test_a_base_that_is_not_here_stops_the_check(self) -> None:
        code, out = self.against(tsv([row()]), "0" * 40)
        self.assertEqual(code, 2, out)
        self.assertIn("fetch it first", out)

    def commit_cased(self) -> str:
        return self.commit(tsv([row(2, 1, "#1: why")]))

    def check_rows(self, rows: list[str], base: str | None = None,
                   policies: dict[str, str] | None = None) -> tuple[int, str]:
        return self.against(tsv(rows, policies), base)

    def test_frozen_rises_only_with_a_site_that_moves(self) -> None:
        base = self.commit_cased()
        code, out = run(self.root, tsv([row(2, 2, "#1: why")]))
        self.assertEqual(code, 0, out)  # without a base only count, frozen and case are read
        code, out = self.check_rows([row(2, 2, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tA\tfrozen=2 base=1\t"
                      "LOSAT/src/a.rs:2; LOSAT/src/a.rs:3\tfrozen rose above its 1 at the base "
                      f"{base}, and the ncbi-env A total of frozen rose from 1 to 2", out)
        # One site moves to b.rs with its frozen count: the total stays (D36).
        one_a = "fn f() {\n    std::env::var(\"A\");\n}\n"
        one_b = "fn g() {\n    std::env::var(\"A\");\n}\n"
        self.src("a.rs", one_a)
        self.with_b(one_b)
        moved = "ncbi-env\tLOSAT/src/b.rs\tA\t1\t1\t"
        code, out = self.check_rows([row(1, 1), moved])
        self.assertEqual(code, 0, out)
        code, out = self.check_rows([row(2, 2), moved])  # a.rs keeps its frozen 2: total 3
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/b.rs\tA\tfrozen=1 base=0\t", out)
        # S2: frozen above count stops the check and names family, file and key (H3, H4a).
        code, out = self.check_rows([row(1, 1), "ncbi-env\tLOSAT/src/b.rs\tA\t1\t2\t"])
        self.assertEqual(code, 2, out)
        self.assertIn("ncbi-env LOSAT/src/b.rs A: frozen 2 is above count 1: lower frozen to", out)
        # A moved frozen cannot leave STALE slack on the target row.
        self.src("b.rs", "")
        code, out = self.against(tsv([row(1, 1), moved]))
        self.assertEqual(code, 1, out)
        self.assertIn("a frozen count moved with its site raises frozen only", out)
        self.assertIn("remove the row", out)

    def test_move_advice_under_shrink_only(self) -> None:
        # S3: after a move under shrink-only, `--list` leaves the new row at frozen 0 and the
        # UNEXPECTED line names the hand-move route when the total of frozen has room (L1b/L1c).
        so = {"ncbi-env": "shrink-only"}
        self.with_b()
        base_so = self.commit(tsv([row(2, 2)], so))
        self.src("a.rs", "fn f() {\n    std::env::var(\"A\");\n}\n")
        self.src("b.rs", "fn g() {\n    std::env::var(\"A\");\n}\n")
        code, out = self.check_rows([row(1, 1), "ncbi-env\tLOSAT/src/b.rs\tA\t1\t0\t"], base_so, so)
        self.assertEqual(code, 1, out)
        self.assertIn("lower the source row's frozen and raise this row's count and frozen to 1 "
                      "by hand (--list does not move it)", out)
        code, out = self.check_rows([row(1, 1), "ncbi-env\tLOSAT/src/b.rs\tA\t1\t1\t"], base_so, so)
        self.assertEqual(code, 0, out)
        # No move route when the total of frozen has no room (a new site, not a move).
        self.src("a.rs", SITE)
        code, out = self.check_rows([row(2, 2), "ncbi-env\tLOSAT/src/b.rs\tA\t1\t0\t"], base_so, so)
        self.assertEqual(code, 1, out)
        self.assertNotIn("--list does not move it", out)

    def test_the_flip_to_shrink_only(self) -> None:
        # B1: a raised frozen passes in the PR that flips the family from reasons to shrink-only
        # only when frozen == count == found and <= the base row's count (C1 passes; C2, C3, a
        # new row, a non-flipping family, and a family already shrink-only at the base fail).
        shrink = {"ncbi-env": "shrink-only"}
        base = self.commit_cased()
        # C1: flip PR sets frozen to count == found.
        code, out = self.check_rows([row(2, 2, "#1: why")], base, shrink)
        self.assertEqual(code, 0, out)
        # C2: flip PR adds a site and tries to freeze it (above base count 2).
        one_more = "fn g() {\n    std::env::var(\"A\");\n}\n"
        self.src("a.rs", SITE + one_more)
        code, out = self.check_rows([row(3, 3, "#1: why")], base, shrink)
        self.assertEqual(code, 1, out)
        self.assertIn("above the base's count 2", out)
        write(self.root, "LOSAT/src/a.rs", SITE)
        # C3: flip PR freezes STALE slack (count 3, frozen 3, found 2; base count 3, frozen 1).
        base_stale = self.commit(tsv([row(3, 1, "#1: why")]))
        code, out = self.check_rows([row(3, 3, "#1: why")], base_stale, shrink)
        self.assertEqual(code, 1, out)
        self.assertIn("the flip of ncbi-env to shrink-only raises frozen only to the row's count "
                      "and to the sites found here (2)", out)
        # Lowering count and setting frozen to the count found passes.
        code, out = self.check_rows([row(2, 2, "#1: why")], base_stale, shrink)
        self.assertEqual(code, 0, out)
        # Flip PR cannot freeze a row the base lacks.
        self.with_b(one_more)
        code, out = self.check_rows([row(2, 2, "#1: why"),
                                     "ncbi-env\tLOSAT/src/b.rs\tA\t1\t1\t"], base, shrink)
        self.assertEqual(code, 1, out)
        self.assertIn("in a row that is not at the base", out)
        self.with_b("")
        # A rise in a family already shrink-only at the base fails.
        base_so = self.commit(tsv([row(2, 1, "#1: why")], shrink))
        code, out = self.check_rows([row(2, 2, "#1: why")], base_so, shrink)
        self.assertEqual(code, 1, out)
        self.assertIn("ncbi-env is shrink-only at the base", out)

    def test_a_rise_needs_a_case_of_its_own(self) -> None:
        base = self.commit_cased()
        self.src("a.rs", SITE + "fn g() { std::env::var(\"A\"); }\n")
        code, out = self.check_rows([row(3, 1, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tA\tfound=3 listed=3\t", out)
        self.assertIn(f"2 above the frozen 1, 1 above it at the base {base}, with the base's case "
                      "(no case of its own)", out)
        code, out = self.check_rows([row(3, 1, "#2: one more")], base)
        self.assertEqual(code, 0, out)
        # A frozen lowered on a cased row frees no count (D45).
        self.src("a.rs", SITE)
        code, out = self.check_rows([row(2, 0, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("with the base's case (no case of its own)", out)

    def test_shrink_only_at_the_base_holds(self) -> None:
        base = self.commit(tsv([row()], {"ncbi-env": "shrink-only"}))
        # B2 (P1a): setting a shrink-only family back to reasons fails even with unchanged rows.
        code, out = self.check_rows([row()], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/tests/owner_sites.tsv\t#policy reasons\t"
                      f"base=shrink-only\t-\tncbi-env is shrink-only at the base {base}", out)
        write(self.root, "LOSAT/src/a.rs", SITE + "fn g() { std::env::var(\"A\"); }\n")
        listed = tsv([row(3, 2, "#2: why")])
        code, out = run(self.root, listed)
        self.assertEqual(code, 0, out)
        code, out = self.against(listed, base)
        self.assertEqual(code, 1, out)
        self.assertIn(f"above the frozen 2, and ncbi-env is shrink-only at the base {base}", out)

    def test_an_exemption_added_or_raised(self) -> None:
        base = self.commit(tsv([row()], exempt=[f"{EXEMPT}\t1\tnot query batches"]))
        cases = (
            ("raised, same reason", f"{EXEMPT}\t2\tnot query batches", {}, 1,
             "raised with the base's reason"),
            ("raised, its reason", f"{EXEMPT}\t2\ttwo SIMD chunk loops (#2)", {}, 0, ""),
            ("lowered", f"{EXEMPT}\t1\tnot query batches", {"batch-driver": "shrink-only"}, 0, ""),
            ("raised, shrink-only", f"{EXEMPT}\t2\ttwo (#2)", {"batch-driver": "shrink-only"}, 1,
             "batch-driver is shrink-only: an exemption may not take more matches"),
            ("added", f"{EXEMPT}2\t1\tanother (#2)", {}, 0, ""),
            ("added, shrink-only", f"{EXEMPT}2\t1\tanother (#2)", {"batch-driver": "shrink-only"},
             1, "batch-driver is shrink-only"),
        )
        for name, line, policies, rc, message in cases:
            with self.subTest(name):
                code, out = self.against(tsv([row()], policies, [line]), base)
                self.assertEqual(code, rc, out)  # the exemptions take no site: STALE only
                self.assertIn(message, out)
                if rc:
                    self.assertIn("UNEXPECTED\tbatch-driver\tLOSAT/src/a.rs\t#exempt `batches", out)

    def test_what_the_base_lacks_is_a_note(self) -> None:
        write(self.root, "LOSAT/tests/owner_sites.tsv", "")
        (self.root / "LOSAT/tests/owner_sites.tsv").unlink()
        empty = self.commit()
        code, out = self.against(tsv([row(2, 2), row(1, 1, key="B")]), empty)
        self.assertEqual(code, 0, out)
        self.assertIn(f"NOTE\tLOSAT/tests/owner_sites.tsv is not at the base {empty} (this pull "
                      "request adds it): no row is compared with the base", out)
        # A family with no policy line at the base: its rows are not compared (the scope row's
        # frozen rises from 0 to 1, which fails once the base has the policy line).
        write(self.root, "LOSAT/src/a.rs", SITE + HAS_KEY)
        scope = "scope\tLOSAT/src/a.rs\tlookup\t1\t{}\t{}"
        at_base = tsv([row(), scope.format(0, "#1: x")])
        listed = tsv([row(), scope.format(1, "")])
        no_scope = self.commit(at_base.replace("#policy\tscope\treasons\n", ""))
        code, out = self.against(listed, no_scope)
        self.assertEqual(code, 0, out)
        self.assertIn(f"NOTE\tscope has no #policy line at the base {no_scope}", out)
        with_scope = self.commit(at_base)
        code, out = self.against(listed, with_scope)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tscope\tLOSAT/src/a.rs\tlookup\tfrozen=1 base=0\t", out)
        self.assertNotIn("NOTE", out)

    def test_the_base_is_read_by_its_columns_names(self) -> None:
        # Another column, a row that does not parse: read by the header's names, passed over.
        other = tsv([]).replace(HEADER, "family\tfile\tkey\tnote\tcount\tfrozen\tcase\n")
        other += ("ncbi-env\tLOSAT/src/a.rs\tA\tx\t2\t1\t#1: why\n"
                  "ncbi-env\tLOSAT/src/c.rs\tA\tx\tmany\t1\t\n")
        base = self.commit(other)
        code, out = self.against(tsv([row(2, 2, "#1: why")]), base)
        self.assertEqual(code, 1, out)
        self.assertIn("frozen rose above its 1", out)
        # A base whose list has no `frozen` column stops the check.
        base = self.commit(tsv([]).replace(HEADER, "family\tfile\tkey\tcount\tcase\n"))
        code, out = self.against(tsv([row()]), base)
        self.assertEqual(code, 2, out)
        self.assertIn("no header with the columns family, file, key, count, frozen", out)

    def test_the_owners_table_is_compared_with_the_base(self) -> None:
        owners = "LOSAT/tests/scope_owners.tsv"
        listed = tsv([row()])
        for added in ("owner\tOther\tr", "not-a-site\tScope::has_key\tr",
                      "not-a-site\tq.has_key\tr", "typed\thas_key\tr"):
            for policy, case, rc in (("reasons", "-", 1), ("reasons", "#1840", 0),
                                     ("shrink-only", "#1840", 1)):
                with self.subTest(added=added, policy=policy, case=case):
                    write(self.root, owners, SCOPE_OWNERS + f"{added}\t{case}\n")
                    code, out = self.against(tsv([row()], {"scope": policy}))
                    self.assertEqual(code, rc, out)
                    if rc:
                        entry, name, _ = added.split("\t")
                        self.assertIn(f"UNEXPECTED\tscope\t{owners}\t{entry} {name}\tadded, not "
                                      f"at the base {self.base} (it takes sites out", out)
        # A removed `owner` row, whatever its policy.
        write(self.root, owners, OWNERS_HEADER)
        code, out = self.against(listed)
        self.assertEqual(code, 1, out)
        self.assertIn(f"UNEXPECTED\tscope\t{owners}\towner Scope\tremoved, a row at the base", out)
        # A row's new reason or case is no new row; an added `typed` row beside a base
        # `not-a-site Owner::name` row still narrows the count (S1).
        write(self.root, owners, SCOPE_OWNERS + "not-a-site\tScope::has_key\tr\t#1840\n")
        base = self.commit(listed)
        write(self.root, owners, SCOPE_OWNERS + "not-a-site\tScope::has_key\tanother reason\t-\n")
        code, out = self.against(tsv([row()], {"scope": "shrink-only"}), base)
        self.assertEqual(code, 0, out)
        write(self.root, owners, SCOPE_OWNERS + "typed\thas_key\tr\t-\n")
        for policy in ratchet.POLICIES:
            with self.subTest(s1_policy=policy):
                code, out = self.check_rows([row()], base, {"scope": policy})
                self.assertEqual(code, 1, out)
                self.assertIn(f"UNEXPECTED\tscope\t{owners}\ttyped has_key\tadded", out)
        # The table at a base without it: a note.
        git(self.root, "rm", "-qf", owners)
        none = self.commit(listed)
        write(self.root, owners, SCOPE_OWNERS)
        code, out = self.against(listed, none)
        self.assertEqual(code, 0, out)
        self.assertIn(f"NOTE\t{owners} is not at the base {none} (this pull request adds it)", out)

    def test_an_added_typed_row_narrows_even_beside_not_a_site(self) -> None:
        # S1 probe: owners Walk and Other both define `first`; base has `not-a-site Other::first`,
        # so `w.first(2)` counts. Adding `typed first` with no case hides `w.first` and is refused.
        owners = "LOSAT/tests/scope_owners.tsv"
        write(self.root, "LOSAT/src/owner.rs",
              "pub struct Walk;\nimpl Walk {\n    pub fn first(&self, r: u32) -> bool { r > 0 }\n"
              "}\npub struct Other;\nimpl Other {\n    pub fn first(&self) -> u32 { 0 }\n}\n")
        base_owners = (OWNERS_HEADER + "owner\tWalk\tw\t-\nowner\tOther\to\t-\n"
                       "not-a-site\tOther::first\tgetter\t-\n")
        a1 = "pub fn f(w: &crate::x::Wrap) -> bool {\n    w.first(2)\n}\n"
        a2 = a1 + "pub fn g(v: &crate::x::Wrap) -> bool {\n    v.first(3)\n}\n"
        srow = "scope\tLOSAT/src/a.rs\tlookup\t1\t1\t"
        for policy in ("reasons", "shrink-only"):
            with self.subTest(policy=policy):
                write(self.root, "LOSAT/src/a.rs", a1)
                write(self.root, owners, base_owners)
                base = self.commit(tsv([srow], {"scope": policy}))
                self.assertEqual(self.check_rows([srow], base, {"scope": policy})[0], 0)
                write(self.root, owners, base_owners + "typed\tfirst\tstd-like\t-\n")
                write(self.root, "LOSAT/src/a.rs", a2)
                code, out = self.check_rows([srow], base, {"scope": policy})
                self.assertEqual(code, 1, out)
                self.assertIn(f"UNEXPECTED\tscope\t{owners}\ttyped first\tadded", out)

    def test_a_non_utf8_table_at_the_base_is_named(self) -> None:
        # N2: a non-UTF-8 table at the base exits 2 and names `<sha>:<path>`.
        listed = tsv([row()])
        for rel in ("LOSAT/tests/owner_sites.tsv", "LOSAT/tests/scope_owners.tsv"):
            with self.subTest(rel=rel):
                path = self.root / rel
                clean = path.read_bytes()
                path.write_bytes(clean + b"# \xff\n")
                base = self.commit()
                path.write_bytes(clean)
                code, out = self.against(listed, base)
                self.assertEqual(code, 2, out)
                self.assertIn(f"{base}:{rel}: not UTF-8", out)

    # ---- A shrink-only family against the tree at the base (ESR DECISIONS 18) ----------------

    def slack_base(self, policy: str) -> str:
        """A base whose a.rs has 2 sites under a row with count 3 and frozen 3: a fix removed a
        site and left the row (STALE, a warning), so the row has room for one site."""
        return self.commit(tsv([row(3, 3)], {"ncbi-env": policy}))

    def test_a_site_in_the_slack_of_a_shrink_only_family_fails(self) -> None:
        base = self.slack_base("shrink-only")
        code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 0, out)  # the base's own tree: STALE only
        self.assertIn("STALE\tncbi-env\tLOSAT/src/a.rs\tA\tfound=2 listed=3\t", out)
        self.src("a.rs", THREE)
        for policies, closed in ((SHRINK, ""), (None, f" at the base {base}")):
            with self.subTest(listed=policies):
                code, out = self.check_rows([row(3, 3)], base, policies)
                self.assertEqual(code, 1, out)
                self.assertIn("UNEXPECTED\tncbi-env\t-\tA\tfound=3 base=2\tLOSAT/src/a.rs:2; "
                              "LOSAT/src/a.rs:3; LOSAT/src/a.rs:6\tncbi-env is shrink-only"
                              f"{closed} (its counts may only fall), and its A sites, summed over "
                              f"the files, rose from 2 in the tree at the base {base} to 3 here",
                              out)
                self.assertIn(f"go through the owner ({ratchet.FAMILY_BY_NAME['ncbi-env'].owner_text})",
                              out)
        code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(out.count("UNEXPECTED"), 1, out)  # the row itself has room
        code, out = run(self.root, tsv([row(3, 3)], SHRINK))
        self.assertEqual(code, 0, out)  # without --base only the list is read
        # A frozen count carried to a new row with no site that moved: the sum rises too.
        self.with_b("fn g() {\n    std::env::var(\"A\");\n}\n")
        self.src("a.rs", SITE)
        code, out = self.check_rows([row(2, 2), "ncbi-env\tLOSAT/src/b.rs\tA\t1\t1\t"], base,
                                    SHRINK)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\t-\tA\tfound=3 base=2\t", out)

    def test_a_site_that_moves_to_another_file_keeps_the_sum(self) -> None:
        one = "fn g() {\n    std::env::var(\"A\");\n}\n"
        moved = "ncbi-env\tLOSAT/src/b.rs\tA\t1\t1\t"
        for listed, rows in ((row(2, 2), [row(1, 1), moved]), (row(3, 3), [row(2, 2), moved])):
            with self.subTest(base_row=listed):
                self.src("lib.rs", LIB)
                self.src("a.rs", SITE)
                base = self.commit(tsv([listed], SHRINK))
                self.src("a.rs", one)
                self.with_b(one)
                code, out = self.check_rows(rows, base, SHRINK)
                self.assertEqual(code, 0, out)
                self.assertNotIn("UNEXPECTED", out)

    def test_fewer_sites_pass_and_stale_stays_a_warning(self) -> None:
        base = self.commit(tsv([row(2, 2)], SHRINK))
        self.src("a.rs", "fn f() {\n    std::env::var(\"A\");\n}\n")
        code, out = self.check_rows([row(2, 2)], base, SHRINK)
        self.assertEqual(code, 0, out)
        self.assertNotIn("UNEXPECTED", out)
        self.assertIn("STALE\tncbi-env\tLOSAT/src/a.rs\tA\tfound=1 listed=2\t", out)
        self.assertIn("unexpected=0\tstale=1\t", out)

    def test_the_slack_under_reasons_is_not_compared_with_the_tree(self) -> None:
        base = self.slack_base("reasons")
        self.src("a.rs", THREE)
        code, out = self.check_rows([row(3, 3)], base)
        self.assertEqual(code, 0, out)
        self.assertNotIn("UNEXPECTED", out)

    def test_the_flip_may_not_add_a_site_within_frozen(self) -> None:
        base = self.slack_base("reasons")
        code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 0, out)  # the flip itself, the sites kept
        self.src("a.rs", THREE)
        code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\t-\tA\tfound=3 base=2\t", out)
        self.assertIn("\tncbi-env is shrink-only (its counts may only fall), and its A sites", out)

    def test_a_base_tree_that_cannot_be_read_exits_2(self) -> None:
        spare = Path(self.tmp.name, "spare")  # the checker's temporary directories go here
        spare.mkdir()
        base = self.slack_base("shrink-only")
        bad = self.root / "LOSAT/src/a.rs"
        bad.write_bytes(b"// \xff\n")
        not_utf8 = self.commit()
        bad.write_text(SITE, encoding="utf-8")
        blob = git(self.root, "rev-parse", f"{base}:LOSAT/src/a.rs")
        (self.root / ".git/objects" / blob[:2] / blob[2:]).unlink()  # the blob of a.rs
        for commit, message in (
                (base, f"base {base}: its tree could not be read with git archive"),
                (not_utf8, f"base {not_utf8}: {not_utf8}:LOSAT/src/a.rs: not UTF-8")):
            with self.subTest(message), mock.patch.object(ratchet.tempfile, "tempdir", str(spare)):
                code, out = self.check_rows([row(3, 3)], commit, SHRINK)
                self.assertEqual(code, 2, out)
                self.assertIn(message, out)
                self.assertEqual(list(spare.iterdir()), [])  # removed on the error too

    def test_a_git_archive_that_fails_after_a_whole_tar_exits_2(self) -> None:
        # Its exit status decides: a tar cut at a member's header reads as a whole one.
        base = self.slack_base("shrink-only")
        popen = subprocess.Popen

        def archive_fails(args: list[str], *rest: object, **kwargs: object) -> object:
            if "archive" in args:
                args = ["sh", "-c", '"$@"; exit 3', "sh", *args]
            return popen(args, *rest, **kwargs)

        with mock.patch.object(ratchet.subprocess, "Popen", side_effect=archive_fails):
            code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 2, out)
        self.assertIn(f"base {base}: its tree could not be read with git archive: exit "
                      "status 3", out)

    def test_git_archive_writing_after_the_end_block_is_read_to_its_end(self) -> None:
        # tarfile stops at the first zero block; git may write the rest of its trailer later (two
        # writes when the last member ends 512 bytes before a record boundary). The check reads
        # the pipe to its end instead of closing it under git (SIGPIPE, a false rc 2).
        base = self.slack_base("shrink-only")
        popen = subprocess.Popen

        def late_trailer(args: list[str], *rest: object, **kwargs: object) -> object:
            if "archive" in args:
                args = ["sh", "-c", '"$@" && sleep 0.3 && head -c 10240 /dev/zero', "sh", *args]
            return popen(args, *rest, **kwargs)

        with mock.patch.object(ratchet.subprocess, "Popen", side_effect=late_trailer):
            code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 0, out)  # the base's own tree: STALE only
        self.assertNotIn("could not be read", out)

    def test_no_shrink_only_family_reads_no_base_tree(self) -> None:
        base = self.slack_base("reasons")
        self.src("a.rs", THREE)
        with mock.patch.object(ratchet.BaseCommit, "tree_counts", autospec=True,
                               side_effect=AssertionError("the base's tree was read")) as tree, \
                mock.patch.object(ratchet, "count", wraps=ratchet.count) as walk:
            code, out = self.check_rows([row(3, 3)], base)
        self.assertEqual(code, 0, out)
        tree.assert_not_called()
        self.assertEqual(walk.call_count, 1)  # this tree only
        with mock.patch.object(ratchet, "count", wraps=ratchet.count) as walk:
            code, out = self.check_rows([row(3, 3)], base, SHRINK)
        self.assertEqual(code, 1, out)
        self.assertEqual(walk.call_count, 2)  # and the base's, for the shrink-only family only
        self.assertEqual([family.name for family in walk.call_args_list[1].args[1]], ["ncbi-env"])

    def test_every_path_the_walk_reads_is_taken_from_the_base(self) -> None:
        # The Rust walk, the TypeScript walk and family scope's own data (scope_owners.tsv): an
        # unchanged tree passes, one site more per family fails per family.
        web = "web/app/tests/e2e/a.spec.ts"
        wait = "await page.waitForTimeout(100);\n"
        policies = {name: "shrink-only" for name in ("ncbi-env", "web-wait", "scope")}
        rows = [row(3, 3), "scope\tLOSAT/src/a.rs\tlookup\t2\t2\t",
                f"web-wait\t{web}\twaitForTimeout\t2\t2\t"]
        self.src("a.rs", SITE + HAS_KEY)
        write(self.root, web, wait)
        base = self.commit(tsv(rows, policies))
        self.assertEqual(ratchet.walked([ratchet.FAMILY_BY_NAME[name] for name in policies]),
                         ["LOSAT/core/src", "LOSAT/src", "LOSAT/tests/scope_owners.tsv",
                          "web/app/tests"])
        code, out = self.check_rows(rows, base, policies)
        self.assertEqual(code, 0, out)
        self.assertNotIn("UNEXPECTED", out)
        self.src("a.rs", SITE + HAS_KEY + "fn g(scope: &Scope, keys: &[u64]) -> bool {\n"
                 "    std::env::var(\"A\");\n    scope.has_key(keys)\n}\n")
        write(self.root, web, wait * 2)
        code, out = self.check_rows(rows, base, policies)
        self.assertEqual(code, 1, out)
        for line in ("ncbi-env\t-\tA\tfound=3 base=2", "scope\t-\tlookup\tfound=2 base=1",
                     "web-wait\t-\twaitForTimeout\tfound=2 base=1"):
            self.assertIn(f"UNEXPECTED\t{line}\t", out)
        self.assertEqual(out.count("UNEXPECTED"), 3, out)

    def test_a_base_from_before_the_crate_split(self) -> None:
        # The base has one root; here the core modules are under LOSAT/core/src (git sees each
        # move as a rename). The families name their files as this tree has them
        # (`LOSAT/core/src/seqdb/`, the owner `LOSAT/core/src/blastinput/ncbi_environment.rs`):
        # the base's files are judged at the same paths under LOSAT/src, so the scope and the
        # owner stay what they were and an unchanged tree passes.
        db = "fn f(n: u64) {\n    let a = n as u32;\n    let b = n as u32;\n}\n"
        env = "fn e() {\n    std::env::var(\"B\");\n}\n"
        self.src("lib.rs", LIB + "pub mod seqdb;\npub mod blastinput;\n")
        self.src("seqdb/mod.rs", db)
        self.src("blastinput/mod.rs", "pub mod ncbi_environment;\n")
        self.src("blastinput/ncbi_environment.rs", env)
        policies = {"ncbi-env": "shrink-only", "db-u32": "shrink-only"}
        db_row = "db-u32\t{}/seqdb/mod.rs\tas u32\t2\t2\t"
        base = self.commit(tsv([row(), db_row.format(SRC)], policies))
        (self.root / "LOSAT/core/src").mkdir(parents=True)
        for module in ("seqdb", "blastinput"):
            git(self.root, "mv", f"{SRC}/{module}", f"LOSAT/core/src/{module}")
        write(self.root, "LOSAT/core/src/lib.rs", "pub mod seqdb;\npub mod blastinput;\n")
        self.src("lib.rs", LIB)
        git(self.root, "add", "-A")
        rows = [row(), db_row.format("LOSAT/core/src")]
        self.assertEqual(run(self.root, tsv(rows, policies))[0], 0)
        code, out = self.check_rows(rows, base, policies)
        self.assertEqual(code, 0, out)
        self.assertNotIn("UNEXPECTED", out)
        # The base is counted: a site more in the moved file still fails.
        write(self.root, "LOSAT/core/src/seqdb/mod.rs", db + "fn g(n: u64) -> u32 {\n    n as u32\n}\n")
        code, out = self.check_rows(rows, base, policies)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tdb-u32\tLOSAT/core/src/seqdb/mod.rs\tas u32\tfound=3 listed=2\t", out)
        self.assertIn("UNEXPECTED\tdb-u32\t-\tas u32\tfound=3 base=2\t", out)
        self.assertEqual(out.count("UNEXPECTED"), 2, out)

    def test_the_base_tree_is_counted_with_the_base_lists_exemptions(self) -> None:
        # 2 loops at the base, 1 of them exempted: 1 site under a row of 2; a third loop fails.
        loop = "fn h() {\n    for b in batches {}\n}\n"
        policies = {"batch-driver": "shrink-only"}
        spare = [f"{EXEMPT}\t1\tnot query batches (#1)"]
        rows = ["batch-driver\tLOSAT/src/a.rs\tloop\t2\t2\t"]
        self.src("a.rs", loop * 2)
        base = self.commit(tsv(rows, policies, spare))
        self.src("a.rs", loop * 3)
        code, out = self.against(tsv(rows, policies, spare), base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tbatch-driver\t-\tloop\tfound=2 base=1\t", out)

    def test_an_exemption_left_above_its_matches_gives_no_room(self) -> None:
        # An exemption of 2 that takes 1 loop at the base: a second loop that it takes is a new
        # site under shrink-only; under reasons the tree is not compared.
        loop = "fn h() {\n    for b in batches {}\n}\n"
        spare = [f"{EXEMPT}\t2\tnot query batches (#1)"]
        for policy, code_then in (("shrink-only", 1), ("reasons", 0)):
            with self.subTest(policy):
                self.src("a.rs", loop)
                listed = tsv([], {"batch-driver": policy}, spare)
                base = self.commit(listed)
                self.src("a.rs", loop * 2)
                code, out = self.against(listed, base)
                self.assertEqual(code, code_then, out)
                line = (f"UNEXPECTED\tbatch-driver\tLOSAT/src/a.rs\t{ratchet.EXEMPT_MARK} "
                        "`batches`\tfound=2 base=1\t-\tbatch-driver is shrink-only (its counts "
                        "may only fall), and this exemption took 2 matches here, 1 in the tree "
                        f"at the base {base} (an exemption above")
                self.assertEqual(line in out, policy == "shrink-only", out)

    def rename_a(self, text: str = SITE) -> None:
        """a.rs renamed to b.rs since the base (`git mv`, not committed), b.rs then `text`."""
        self.src("lib.rs", "pub mod b;\n")
        git(self.root, "mv", "LOSAT/src/a.rs", "LOSAT/src/b.rs")
        self.src("b.rs", text)

    def test_a_renamed_file_keeps_its_base_rows(self) -> None:
        # A row of a file renamed since the base is compared with the base row at the old path:
        # its excess and its case pass as they would in place (the crate split moves files).
        base = self.commit_cased()
        self.rename_a()
        code, out = self.check_rows([b_row(2, 1, "#1: why")], base)
        self.assertEqual(code, 0, out)
        # The old path names no base row: the base row went with the file, so a row left there
        # (STALE) cannot keep its frozen count beside the moved one.
        code, out = self.check_rows([row(2, 1, "#1: why"), b_row(2, 1, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/a.rs\tA\tfrozen=1 base=0\t-\tfrozen rose "
                      f"above its 0 at the base {base}, and the ncbi-env A total of frozen rose "
                      "from 1 to 2", out)
        # A file added that is less than half like the deleted one is no rename: a new row.
        self.src("b.rs", SITE + "".join(f"// line {n} of another file\n" for n in range(40)))
        code, out = self.check_rows([b_row(2, 1, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/b.rs\tA\tfrozen=1 base=0\t", out)

    def test_a_renamed_file_whose_excess_rose_fails(self) -> None:
        base = self.commit_cased()
        self.rename_a(SITE + "fn g() { std::env::var(\"A\"); }\n")
        code, out = self.check_rows([b_row(3, 1, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/b.rs\tA\tfound=3 listed=3\t", out)
        self.assertIn(f"2 above the frozen 1, 1 above it at the base {base}, with the base's case "
                      "(no case of its own)", out)
        code, out = self.check_rows([b_row(3, 1, "#2: one more")], base)
        self.assertEqual(code, 0, out)

    def test_a_renamed_file_whose_frozen_rose_fails(self) -> None:
        base = self.commit_cased()
        self.rename_a()
        code, out = self.check_rows([b_row(2, 2, "#1: why")], base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\tLOSAT/src/b.rs\tA\tfrozen=2 base=1\tLOSAT/src/b.rs:2; "
                      f"LOSAT/src/b.rs:3\tfrozen rose above its 1 at the base {base}, and the "
                      "ncbi-env A total of frozen rose from 1 to 2", out)

    def test_a_renamed_files_exemptions_and_owners_rows_follow_it(self) -> None:
        loop = "fn h() {\n    for b in batches {}\n}\n"
        owners = "LOSAT/tests/scope_owners.tsv"
        block = "not-a-site\t{}:Scope\tnot a site\t-\n"
        write(self.root, owners, SCOPE_OWNERS + block.format("a.rs"))
        self.src("a.rs", loop)
        spare = f"{EXEMPT}\t1\tnot query batches"
        shrink = {"batch-driver": "shrink-only", "scope": "shrink-only"}
        base = self.commit(tsv([], shrink, [spare]))
        self.rename_a(loop)
        moved = spare.replace("a.rs", "b.rs")
        write(self.root, owners, SCOPE_OWNERS + block.format("b.rs"))
        code, out = self.against(tsv([], shrink, [moved]), base)
        self.assertEqual(code, 0, out)  # the exemption takes its 1 loop, as at the base
        code, out = self.against(tsv([], shrink, [moved.replace("\t1\t", "\t2\t")]), base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tbatch-driver\tLOSAT/src/b.rs\t#exempt `batches`\tlisted=2 "
                      "base=1\t-\tbatch-driver is shrink-only: an exemption may not take more", out)
        # The owners' row left at the old path is an added one.
        write(self.root, owners, SCOPE_OWNERS + block.format("b.rs") + block.format("a.rs"))
        code, out = self.against(tsv([], shrink, [moved]), base)
        self.assertEqual(code, 1, out)
        self.assertIn(f"UNEXPECTED\tscope\t{owners}\tnot-a-site a.rs:Scope\tadded, not at the "
                      f"base {base}", out)
        self.assertNotIn("b.rs:Scope", out)

    def test_a_rename_that_git_cannot_diff_exits_2(self) -> None:
        # An object that the clone lacks (here the base's a.rs, which an inexact rename reads)
        # stops the check: a rename it missed would fail the moved rows as new ones.
        base = self.commit_cased()
        self.rename_a(SITE + "fn g() {}\n")
        blob = git(self.root, "rev-parse", f"{base}:LOSAT/src/a.rs")
        (self.root / ".git/objects" / blob[:2] / blob[2:]).unlink()
        code, out = self.check_rows([b_row(2, 1, "#1: why")], base)
        self.assertEqual(code, 2, out)
        self.assertIn(f"owner-site ratchet error: base {base}: the files renamed since it could "
                      "not be read with git diff-index -M: ", out)

    def test_a_shallow_clone_follows_a_rename(self) -> None:
        # As in CI: the rename committed, a clone of depth 1, and the base fetched with depth 1.
        base = self.commit_cased()
        self.rename_a()
        self.commit(tsv([b_row(2, 1, "#1: why")]))
        with tempfile.TemporaryDirectory() as tmp:
            clone = Path(tmp, "clone")
            subprocess.run(["git", "clone", "-q", "--depth=1", self.root.as_uri(), str(clone)],
                           capture_output=True, check=True)
            code, out = run(clone, None, "--base", base)
            self.assertEqual(code, 2, out)  # the base is not in the clone yet
            self.assertIn("fetch it first", out)
            git(clone, "fetch", "-q", "--no-tags", "--depth=1", "origin", base)
            code, out = run(clone, None, "--base", base)
        self.assertEqual(code, 0, out)

    def test_a_shallow_clone_with_the_base_fetched_alone(self) -> None:
        # As in CI: a clone of depth 1, and the base commit fetched with depth 1.
        base = self.slack_base("shrink-only")
        self.src("a.rs", THREE)
        self.commit()
        with tempfile.TemporaryDirectory() as tmp:
            clone = Path(tmp, "clone")
            subprocess.run(["git", "clone", "-q", "--depth=1", self.root.as_uri(), str(clone)],
                           capture_output=True, check=True)
            git(clone, "fetch", "-q", "--no-tags", "--depth=1", "origin", base)
            self.assertEqual(git(clone, "rev-parse", "--is-shallow-repository"), "true")
            code, out = run(clone, None, "--base", base)
        self.assertEqual(code, 1, out)
        self.assertIn("UNEXPECTED\tncbi-env\t-\tA\tfound=3 base=2\t", out)


if __name__ == "__main__":
    unittest.main()
