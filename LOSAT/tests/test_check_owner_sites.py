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


CHECKER_PATH = Path(__file__).with_name("check_owner_sites.py")
SPEC = importlib.util.spec_from_file_location("owner_site_ratchet", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
ratchet = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = ratchet
SPEC.loader.exec_module(ratchet)

LIB = "pub mod a;\n"
CODE = "a.rs"  # under LOSAT/src, reached from lib.rs, not an owner, not in db-u32's scope
FAMILIES = ("ncbi-env", "os-text", "direct-io", "db-u32", "web-wait")


def write(root: Path, rel: str, text: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def make_tree(root: Path, files: dict[str, str], lib: str = LIB) -> None:
    """A crate under LOSAT/src whose lib.rs declares `mod a;`; `files` (from the repository
    root when they start with `web/`, else under LOSAT/src) replace or add files."""
    write(root, "LOSAT/src/lib.rs", lib)
    write(root, "LOSAT/src/a.rs", "")
    for rel, text in files.items():
        write(root, rel if rel.startswith("web/") else f"LOSAT/src/{rel}", text)


def counts(root: Path) -> dict[tuple[str, str, str], int]:
    return {key: found.n for key, found in ratchet.count(root).items()}


def tsv(rows: list[str], policies: dict[str, str] | None = None) -> str:
    """A list: a comment, the policy lines (`reasons` unless given), the header row, `rows`."""
    policy = {family: "reasons" for family in FAMILIES} | (policies or {})
    return ("# comment\n" + "".join(f"#policy\t{f}\t{p}\n" for f, p in policy.items())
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
            "}\n",
            {"stdout": 8, "stderr": 2}, "direct-io")

    def test_print_field_is_not_stdout(self) -> None:
        self.code(
            "fn f(o: O, print: u8) {\n"
            "    if o.print != 0 {}\n    if print != 0 {}\n    if self.print!=0 {}\n"
            "    println!(\"a\");\n"
            "}\n",
            {"stdout": 1}, "direct-io")

    def test_not_stdout(self) -> None:
        self.code(
            "fn stdout() {}\n"
            "fn f(x: X) {\n"
            "    eprintln!(\"a\");\n    eprint!(\"a\");\n    std::eprintln!(\"a\");\n"
            "    x.stdout();\n    my::io::stdout();\n    stdout();\n    sprint!(\"a\");\n"
            "    // println!(\"a\")\n    let s = \"io::stdout()\";\n"
            "}\n",
            {}, "direct-io")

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
        text = "fn f(p: &Path) { println!(\"a\"); File::create(p); }\n"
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
                self.assertIn("unexpected=0\tstale=0\n", out)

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
        code, out = run(self.root, tsv([row(2, 1, "#9999: NCBI reads it here (x.cpp:12)")]))
        self.assertEqual(code, 0, out)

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
        self.assertIn("unexpected=0\tstale=1\n", out)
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
        self.assertIn("unexpected=0\tstale=0\n", out)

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


class MaskTs(unittest.TestCase):
    def test_offsets_kept(self) -> None:
        text = "a = 'x\\'y'; // c\nb = `t ${ {k: 1}.k } u`; /* d\n e */ c = /re[/]/g;\n"
        masked = ratchet.mask_ts(text)
        self.assertEqual(len(masked), len(text))
        self.assertEqual(masked.count("\n"), text.count("\n"))
        self.assertIn("{k: 1}.k", masked)
        for gone in ("x\\'y", "// c", "t ", " u", "e */", "re[/]"):
            self.assertNotIn(gone, masked)


if __name__ == "__main__":
    unittest.main()
