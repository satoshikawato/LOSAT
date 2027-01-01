#!/usr/bin/env python3
"""Tests for the one table of the checks (`run_checks.py`).

No NCBI counterpart: the script runs LOSAT's own checks and tests of its tools.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import re
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("run_checks.py")
SPEC = importlib.util.spec_from_file_location("run_checks", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
run_checks = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = run_checks
SPEC.loader.exec_module(run_checks)

Check = run_checks.Check
Options = run_checks.Options


def python(code: str, *needs: str) -> Check:
    return Check(code[:12], "why", lambda o: ["python3", "-c", code], tuple(needs))


def row(name: str, code: str, *needs: str) -> Check:
    return Check(name, "why", lambda o: ["python3", "-c", code], tuple(needs))


def run(rows, options: Options | None = None) -> tuple[int, str]:
    out = io.StringIO()
    with tempfile.TemporaryDirectory() as tmp:
        code = run_checks.run_all(rows, options or Options(), Path(tmp), jobs=4, out=out)
    return code, out.getvalue()


def main(*argv: str) -> tuple[int, str, str]:
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = run_checks.main(list(argv))
    return code, out.getvalue(), err.getvalue()


def write(root: Path, rel: str, text: str = "") -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


class RunTests(unittest.TestCase):
    def test_passing_rows_pass_and_say_one_line_each(self) -> None:
        code, out = run([row("one", "print('hello')"), row("two", "pass")])
        self.assertEqual(code, 0, out)
        self.assertRegex(out, r"(?m)^ok +[0-9.]+s  one$")
        self.assertRegex(out, r"(?m)^ok +[0-9.]+s  two$")
        self.assertIn("2 ok, 0 failed", out)
        self.assertNotIn("hello", out, "the output of a passing row is not shown")

    def test_what_a_passing_row_says_as_a_warning_is_shown(self) -> None:
        code, out = run([row("quiet", "print('chatter')"),
                         row("warns", "print('::warning file=a.md,line=3::EB has no row'); print('NOTE: one')\nprint('chatter')"),
                         row("skips", "import sys; print('OK (skipped=2)', file=sys.stderr)"),
                         row("stale", "print('STALE row x'); print('fine')")])
        self.assertEqual(code, 0, out)
        for line in ("::warning file=a.md,line=3::EB has no row", "NOTE: one", "OK (skipped=2)", "STALE row x"):
            self.assertRegex(out, rf"(?m)^{re.escape(line)}$")
        self.assertIn("----- warns: what the passing row said -----", out)
        self.assertNotIn("chatter", out)
        self.assertNotIn("quiet: what", out)

    def test_a_failing_row_fails_the_run_and_its_output_is_shown(self) -> None:
        code, out = run([row("fine", "pass"),
                         row("broken", "import sys; print('the reason'); print('and stderr', file=sys.stderr); sys.exit(3)")])
        self.assertEqual(code, 1)
        self.assertRegex(out, r"(?m)^FAIL +[0-9.]+s  broken  \(exit 3\)$")
        self.assertIn("===== FAILED: broken (exit 3) =====\n", out)
        self.assertIn("the reason", out)
        self.assertIn("and stderr", out)
        self.assertIn("1 ok, 1 failed", out)

    def test_two_failures_are_both_shown(self) -> None:
        code, out = run([row("a", "print('first problem'); raise SystemExit(1)"), row("b", "pass"),
                         row("c", "print('second problem'); raise SystemExit(2)")])
        self.assertEqual(code, 1)
        self.assertIn("===== FAILED: a (exit 1) =====\nfirst problem", out)
        self.assertIn("===== FAILED: c (exit 2) =====\nsecond problem", out)
        self.assertIn("1 ok, 2 failed", out)

    def test_rows_run_side_by_side(self) -> None:
        # Each row waits for the file the other writes: they finish only when both run at once.
        with tempfile.TemporaryDirectory() as tmp:
            def code(mine: str, other: str) -> str:
                return (f"import pathlib, time\nd = pathlib.Path({tmp!r}); (d / {mine!r}).write_text('x')\n"
                        f"end = time.time() + 20\n"
                        f"while not (d / {other!r}).exists():\n    assert time.time() < end\n    time.sleep(0.02)\n")
            result, out = run([row("a", code("a", "b")), row("b", code("b", "a"))])
            self.assertEqual(result, 0, out)

    def test_a_missing_tool_is_not_run_and_an_error_under_ci(self) -> None:
        rows = [row("yaml", "pass", "pyyaml"), row("plain", "pass")]
        options = dict(yaml_python="/nonexistent/python")
        code, out = run(rows, Options(**options))
        self.assertEqual(code, 0, out)
        self.assertRegex(out, r"(?m)^not run +[0-9.]+s  yaml  \(needs pyyaml\)$")
        self.assertIn("1 ok, 0 failed, 1 not run", out)
        code, out = run(rows, Options(ci=True, **options))
        self.assertEqual(code, 1)
        self.assertIn("--ci: a check that could not run is an error: yaml", out)

    def test_a_row_without_its_context_is_shown_as_not_applicable_and_is_no_error(self) -> None:
        rows = [row("margin", "raise SystemExit(1)", "base", "cargo-files")]
        code, out = run(rows, Options(ci=True))
        self.assertEqual(code, 0, out)
        self.assertRegex(out, r"(?m)^n/a +[0-9.]+s  margin  \(no --base: not a pull request into dev\)$")
        code, out = run(rows, Options(base="abc", cargo_files=False))
        self.assertIn("no cargo file changed", out)
        code, out = run(rows, Options(base="abc"))
        self.assertEqual(code, 1, "with its context the row runs, and fails")

    def test_the_command_of_a_row_follows_the_options(self) -> None:
        by_name = {c.name: c for c in run_checks.CHECKS}
        self.assertEqual(by_name["module-edges"].command(Options()),
                         ["python3", "LOSAT/tests/check_module_edges.py", "--root", "."])
        self.assertEqual(by_name["module-edges"].command(Options(base="abc"))[-2:], ["--base", "abc"])
        fragments = by_name["decision-fragments"]
        self.assertEqual(fragments.command(Options())[-2:], ["--root", "."])
        self.assertEqual(fragments.command(Options(base="abc", pr="7"))[3:],
                         ["--root", ".", "--base", "abc", "--pr", "7", "--main", run_checks.MAIN_OF_ORIGIN])


class MainTests(unittest.TestCase):
    def test_an_unknown_name_is_an_error(self) -> None:
        code, out, err = main("--only", "conflict-markers", "no-such-check")
        self.assertEqual(code, 2)
        self.assertIn("no such check: no-such-check", err)
        self.assertEqual(out, "")
        code, _out, err = main("--tests", "--only", "conflict-markers")
        self.assertEqual(code, 2, "a check name is no test name")
        self.assertIn("no such test: conflict-markers", err)

    def test_list_names_every_row_and_what_is_left_out(self) -> None:
        code, out, _err = main("--list", "--base", "abc")
        self.assertEqual(code, 0)
        for check in run_checks.CHECKS:
            self.assertIn(f"{check.name}", out)
            self.assertIn(f"why: {check.why}", out)
        self.assertIn("python3 -I LOSAT/tests/check_function_size.py --root . --base abc", out)
        for script in run_checks.CHECKS_ELSEWHERE:
            self.assertIn(f"not run here: LOSAT/tests/{script}", out)
        code, out, _err = main("--list", "--tests")
        self.assertIn("test_run_checks.py", out)
        self.assertIn("unittest discover -s LOSAT/tests -p test_run_checks.py", out)
        for key in run_checks.TESTS_ELSEWHERE:
            self.assertIn(f"not run here: {key}", out)

    def test_only_selects_rows(self) -> None:
        code, out, _err = main("--only", "pd-numbers")
        self.assertEqual(code, 0, out)
        self.assertIn("1 ok", out)
        self.assertNotIn("conflict-markers", out)


class TableTests(unittest.TestCase):
    def test_the_table_and_the_files_of_this_tree_agree(self) -> None:
        self.assertEqual(run_checks.table_problems(), [])

    def test_names_are_unique_and_every_need_is_known(self) -> None:
        names = [c.name for c in run_checks.CHECKS]
        self.assertEqual(len(names), len(set(names)))
        for check in run_checks.CHECKS:
            for need in check.needs:
                self.assertTrue(need in run_checks.TOOLS or need in run_checks.CONTEXTS, (check.name, need))
            self.assertTrue(check.why.strip(), check.name)

    def test_a_check_script_in_no_row_is_a_problem(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write(root, "LOSAT/tests/check_brand_new.py")
            problems = run_checks.table_problems(root)
            self.assertTrue(any("check_brand_new.py is in no row of CHECKS" in p for p in problems), problems)

    def test_a_row_for_a_file_that_is_gone_is_a_problem(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            problems = run_checks.table_problems(root)
            for script in run_checks.CHECKS_ELSEWHERE:
                self.assertTrue(any(f"names LOSAT/tests/{script}, which is gone" in p for p in problems), script)
            for key in run_checks.TESTS_ELSEWHERE:
                self.assertTrue(any(f"names {key}, which is gone" in p for p in problems), key)

    def test_a_test_file_that_no_pattern_finds_and_no_row_names_is_a_problem(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write(root, "LOSAT/tests/test_fine.py")
            write(root, "tests/test_fine_too.py")
            write(root, "scripts/test_stray.py")
            write(root, "LOSAT/tests/sub/test_deep.py")
            problems = "\n".join(run_checks.table_problems(root))
            self.assertIn("scripts/test_stray.py is run by no pattern", problems)
            self.assertIn("LOSAT/tests/sub/test_deep.py is run by no pattern", problems)
            self.assertNotIn("test_fine.py is run by no pattern", problems)
            self.assertNotIn("test_fine_too.py is run by no pattern", problems)

    def test_the_patterns_run_every_python_test_but_the_excluded_ones(self) -> None:
        run = set(run_checks.test_files(run_checks.ROOT))
        self.assertIn("LOSAT/tests/test_run_checks.py", run)
        self.assertIn("tests/test_changelog_fragments.py", run)
        for key in run_checks.TESTS_ELSEWHERE:
            self.assertFalse(any(p == key or (key.endswith("/") and p.startswith(key)) for p in run), key)

    def test_a_row_of_the_tests_elsewhere_table_names_an_existing_workflow(self) -> None:
        for key, (reason, workflow) in run_checks.TESTS_ELSEWHERE.items():
            self.assertTrue((run_checks.ROOT / ".github/workflows" / workflow).is_file(), key)
            self.assertTrue(reason.strip(), key)


if __name__ == "__main__":
    unittest.main()
