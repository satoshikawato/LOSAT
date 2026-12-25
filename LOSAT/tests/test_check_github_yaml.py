#!/usr/bin/env python3
"""Tests for the check that every YAML file under `.github/` is read as written (`check_github_yaml.py`).

No NCBI counterpart: the checker reads LOSAT's own GitHub workflows and configuration files.
"""

from __future__ import annotations

import contextlib
import datetime
import importlib.util
import io
import sys
import tempfile
import unittest
from pathlib import Path


CHECKER_PATH = Path(__file__).with_name("check_github_yaml.py")
SPEC = importlib.util.spec_from_file_location("github_yaml", CHECKER_PATH)
assert SPEC is not None and SPEC.loader is not None
github_yaml = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = github_yaml
SPEC.loader.exec_module(github_yaml)

# The two lines that broke runs, as they stood. The 2026-11-20 command was amended before it was
# pushed; this is the step that wasm-threading.yml runs, on the one line it was first written on.
COLON_LINE_2026_11_20 = ("run: python3 -m pip install --disable-pip-version-check --require-hashes "
                         "--only-binary=:all: -r LOSAT/tests/requirements-wasm-threading.txt")
HASH_LINE_2026_12_11 = 'run: echo "Signalling auto-merge check for pull request #$PR_NUMBER."'

GOOD_WORKFLOW = """\
name: CI
on:
  pull_request:
  workflow_dispatch:  # by hand
jobs:
  lint:
    runs-on: ubuntu-latest  # why: the image has python3
    steps:
      - uses: actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1 # v7.0.1
      - name: "Regression of #1459"
        run: |
          echo "Signalling auto-merge check for pull request #$PR_NUMBER."  # a shell comment
          python3 -m pip install --only-binary=:all: -r requirements.txt
      - name: Quoted
        run: 'echo "#$PR_NUMBER"'
"""


def run(root: Path) -> tuple[int, str]:
    out = io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
        code = github_yaml.main(["--root", str(root)])
    return code, out.getvalue()


def write(root: Path, relative: str, text: str) -> None:
    path = root / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def step(line: str) -> str:
    """A workflow whose one step holds `line` (a `run:` line or another key) on line 7."""
    return ("on: push\n"
            "jobs:\n"
            "  a:\n"
            "    runs-on: ubuntu-latest\n"
            "    steps:\n"
            "      - name: Step\n"
            f"        {line}\n")


class GithubYamlTests(unittest.TestCase):
    def check(self, files: dict[str, str]) -> tuple[int, str]:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / ".github").mkdir()
            for relative, text in files.items():
                write(root, relative, text)
            return run(root)

    def test_well_formed_files_pass(self) -> None:
        code, text = self.check({
            ".github/workflows/ci.yml": GOOD_WORKFLOW,
            ".github/dependabot.yml": "version: 2\nupdates:\n  - package-ecosystem: cargo  # the crate\n"
                                      "    directory: /LOSAT\n",
            ".github/ISSUE_TEMPLATE/bug_report.yml": "name: Bug report\ndescription: 'Something is wrong (#1)'\n",
        })
        self.assertEqual(code, 0, text)
        self.assertIn("the 3 YAML files", text)

    def test_the_colon_line_of_2026_11_20_does_not_parse(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step(COLON_LINE_2026_11_20)})
        self.assertEqual(code, 1, text)
        self.assertIn(".github/workflows/w.yml:7: does not parse as YAML (mapping values are not allowed here)",
                      text)

    def test_the_hash_line_of_2026_12_11_loses_text_to_a_comment(self) -> None:
        code, text = self.check({".github/workflows/auto-merge-trigger.yml": step(HASH_LINE_2026_12_11)})
        self.assertEqual(code, 1, text)
        self.assertIn(".github/workflows/auto-merge-trigger.yml:7: the plain scalar of run: is followed by the "
                      "comment '#$PR_NUMBER.\"'", text)

    def test_the_block_scalar_of_2094_passes(self) -> None:
        fixed = "run: |\n          " + HASH_LINE_2026_12_11.removeprefix("run: ")
        code, text = self.check({".github/workflows/auto-merge-trigger.yml": step(fixed)})
        self.assertEqual(code, 0, text)

    def test_any_comment_after_a_plain_run_line_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: cargo test  # every feature")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:7: the plain scalar of run: is followed by the comment '# every feature'", text)

    def test_a_comment_after_the_last_line_of_a_multi_line_run_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo one\n          echo two # three")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:8: the plain scalar of run:", text)

    def test_a_hash_glued_to_text_after_another_plain_value_fails(self) -> None:
        code, text = self.check({
            ".github/workflows/w.yml": step("run: echo ok").replace("name: Step", "name: Regression of #1459"),
            ".github/ISSUE_TEMPLATE/config.yml": "blank_issues_enabled: false\ncontact_links:\n"
                                                 "  - name: Discussions #general\n    url: https://example.org\n",
        })
        self.assertEqual(code, 1, text)
        self.assertIn(".github/ISSUE_TEMPLATE/config.yml:3: the plain scalar of name: is followed by the "
                      "comment '#general'", text)
        self.assertIn(".github/workflows/w.yml:6: the plain scalar of name: is followed by the comment '#1459'",
                      text)

    def test_an_empty_value_followed_by_a_glued_hash_fails(self) -> None:
        code, text = self.check({".github/x.yml": "colour: #ffffff\nsize: 1\n"})
        self.assertEqual(code, 1, text)
        self.assertIn(".github/x.yml:1: the plain scalar of colour:", text)

    def test_a_comment_written_hash_space_after_another_value_passes(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo ok").replace(
            "runs-on: ubuntu-latest", "runs-on: ubuntu-latest  # 24.04 has python3-yaml")})
        self.assertEqual(code, 0, text)

    def test_an_open_double_quote_before_a_comment_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo ok").replace(
            "name: Step", 'name: Say "hello # world"')})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:6: the plain scalar of name: leaves a double quote open and is followed by the "
                      "comment '# world\"'", text)

    def test_hashes_that_yaml_keeps_pass(self) -> None:
        workflow = ("on: push\n"
                    "jobs:\n"
                    "  a:\n"
                    "    runs-on: ubuntu-latest\n"
                    "    steps:\n"
                    "      - name: Glued to the text before it\n"
                    "        run: echo a#b\n"
                    "      - name: 'Quoted #1459'\n"
                    "        run: \"echo 'a #b'\"  # a comment after a quoted command\n"
                    "      - name: Folded\n"
                    "        if: >-\n"
                    "          github.event_name == 'push' # kept by the folded scalar\n"
                    "        with: {args: [a, b]}  # a comment after a flow mapping\n"
                    "        run: echo ok\n")
        code, text = self.check({".github/workflows/w.yml": workflow})
        self.assertEqual(code, 0, text)

    def test_a_node_reused_by_an_alias_is_read_once(self) -> None:
        workflow = ("on: push\n"
                    "jobs:\n"
                    "  a:\n"
                    "    runs-on: ubuntu-latest\n"
                    "    steps:\n"
                    "      - &step\n"
                    "        name: Regression of #1459\n"
                    "        run: echo ok\n"
                    "  b:\n"
                    "    runs-on: ubuntu-latest\n"
                    "    steps:\n"
                    "      - *step\n")
        code, text = self.check({".github/workflows/w.yml": workflow})
        self.assertEqual(code, 1, text)
        self.assertEqual(text.count("#1459"), 1, text)
        self.assertIn("w.yml:7: the plain scalar of name:", text)

    def test_a_key_given_twice_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo one\n        run: echo two")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:8: key 'run' is given twice in one mapping (first at line 7 as 'run')", text)

    def test_a_key_given_twice_in_another_case_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("Name: Again\n        run: echo ok")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:7: key 'Name' is given twice in one mapping (first at line 6 as 'name')", text)

    def test_a_key_given_twice_outside_the_workflows_names_pyyaml_only(self) -> None:
        code, text = self.check({
            ".github/dependabot.yml": "version: 2\nversion: 2\nupdates: []\n",
            ".github/ISSUE_TEMPLATE/bug_report.yml": "name: Bug\nName: Other readers compare keys exactly\n",
        })
        self.assertEqual(code, 1, text)
        self.assertIn(".github/dependabot.yml:2: key 'version' is given twice in one mapping (first at line 1 as "
                      "'version'): PyYAML keeps the last value without a word\n", text)
        self.assertNotIn("GitHub's workflow reader", text)
        self.assertNotIn("bug_report.yml", text)

    def test_a_composite_action_is_read_as_github_reads_it(self) -> None:
        # The runner reads a composite action's action.yml with its workflow reader: keys are compared
        # without regard to case, and '<<' is a key there (review round 2 of #2175, N1).
        code, text = self.check({
            ".github/actions/a/action.yml": ("name: A\nName: B\nruns:\n  using: composite\n  steps: []\n"),
            ".github/actions/b/action.yaml": ("x: &x {using: composite}\nruns:\n  <<: *x\n  steps: []\n"),
        })
        self.assertEqual(code, 1, text)
        self.assertIn(".github/actions/a/action.yml:2: key 'Name' is given twice in one mapping (first at line 1 as "
                      "'name')", text)
        self.assertIn(".github/actions/b/action.yaml:3: " + github_yaml.merge_reason(workflow=True), text)

    def test_the_merge_reason_outside_github_s_reader_claims_no_reader_s_behaviour(self) -> None:
        reason = github_yaml.merge_reason(workflow=False)
        self.assertNotIn("do not", reason)
        self.assertIn("readers differ", reason)

    def test_a_merge_key_fails_at_its_line(self) -> None:
        workflow = ("on: push\n"
                    "jobs:\n"
                    "  a: &base\n"
                    "    runs-on: ubuntu-latest\n"
                    "    steps:\n"
                    "      - run: echo ok\n"
                    "  b:\n"
                    "    <<: *base\n"
                    "    name: B\n")
        code, text = self.check({".github/workflows/w.yml": workflow,
                                 ".github/dependabot.yml": "x: &d {a: 1}\nversion: 2\nupdates:\n  - <<: *d\n"})
        self.assertEqual(code, 1, text)
        self.assertIn(".github/workflows/w.yml:8: the merge key '<<' is not expanded by GitHub's workflow reader, "
                      "which reads it as a key", text)
        self.assertIn(".github/dependabot.yml:4: " + github_yaml.merge_reason(workflow=False), text)

    def test_a_merge_key_and_a_key_of_its_anchor_fail_once_as_a_merge_key(self) -> None:
        workflow = ("x-defaults: &d\n"
                    "  runs-on: ubuntu-22.04\n"
                    "on: push\n"
                    "jobs:\n"
                    "  a:\n"
                    "    <<: *d\n"
                    "    runs-on: ubuntu-latest\n"
                    "    steps:\n"
                    "      - run: echo ok\n")
        code, text = self.check({".github/workflows/w.yml": workflow})
        self.assertEqual(code, 1, text)
        self.assertEqual(text.splitlines(), [
            ".github/workflows/w.yml:6: " + github_yaml.merge_reason(workflow=True)], text)

    def test_an_if_expression_cut_inside_a_string_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo ok").replace(
            "name: Step", "if: github.event.label.name == 'a # b'")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:6: the plain scalar of if: leaves a string of its GitHub expression (an odd number "
                      "of ') open and is followed by the comment \"# b'\"", text)

    def test_an_expression_cut_before_its_braces_close_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step("run: echo ok").replace(
            "name: Step", "name: Build ${{ matrix.os == 'a # b' }}")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:6: the plain scalar of name: leaves a GitHub expression (${{ with no }} after it) "
                      "open and is followed by the comment \"# b' }}\"", text)

    def test_any_comment_after_a_plain_script_fails(self) -> None:
        code, text = self.check({".github/workflows/w.yml": step(
            "uses: actions/github-script@60a0d83039c74a4aee543508d2ffcb1c3799cdea # v7.0.1\n"
            "        with:\n"
            "          script: core.setOutput('x', 'a # b')")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:9: the plain scalar of script: is followed by the comment \"# b')\"", text)
        self.assertNotIn("uses:", text)

    def test_closed_expressions_and_apostrophes_before_a_comment_pass(self) -> None:
        workflow = ("on: push\n"
                    "jobs:\n"
                    "  a:\n"
                    "    if: github.ref == 'refs/heads/main' && !cancelled()  # main only\n"
                    "    runs-on: ${{ matrix.os }}  # the matrix\n"
                    "    steps:\n"
                    "      - name: Don't build twice  # an apostrophe outside if: is prose\n"
                    "        if: ${{ github.event_name == 'push' }} # pushes\n"
                    "        run: echo ok\n")
        code, text = self.check({".github/workflows/w.yml": workflow})
        self.assertEqual(code, 0, text)

    def test_an_invalid_date_fails_at_its_line_without_a_traceback(self) -> None:
        workflow = ("on: push\n"
                    "jobs:\n"
                    "  a:\n"
                    "    runs-on: ubuntu-latest\n"
                    "    env:\n"
                    "      SINCE: 2026-02-30\n"
                    "      AT: 2026-12-22 25:00:00\n"
                    "    steps:\n"
                    "      - run: echo \"$SINCE\"\n")
        # PyYAML builds the date with `datetime.date`, whose message differs between Python versions
        # (3.13: "day is out of range for month"; 3.14: "day 30 must be in range 1..28 for month 2 in year 2026").
        try:
            datetime.date(2026, 2, 30)
        except ValueError as error:
            reason = str(error)
        else:
            self.fail("datetime.date(2026, 2, 30) did not raise")
        code, text = self.check({".github/workflows/w.yml": workflow})
        self.assertEqual(code, 1, text)
        self.assertEqual(text.splitlines(), [
            ".github/workflows/w.yml:6: PyYAML's safe loader reads the value '2026-02-30' as a YAML 1.1 timestamp "
            f"and cannot build it ({reason}); quote the value to keep it a string"], text)
        code, text = self.check({".github/workflows/w.yml": workflow.replace("2026-02-30", "'2026-02-30'")})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:7: PyYAML's safe loader reads the value '2026-12-22 25:00:00' as a YAML 1.1 timestamp",
                      text)

    def test_a_tab_is_named_as_the_cause(self) -> None:
        for line in ("run: echo a\tb", "uses: actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1\t# v7.0.1"):
            with self.subTest(line=line):
                code, text = self.check({".github/workflows/w.yml": step(line)})
                self.assertEqual(code, 1, text)
                self.assertIn("w.yml:7: does not parse as YAML (", text)
                self.assertIn("PyYAML refuses a tab here", text)
                self.assertNotIn('": "', text)

    def test_a_line_break_that_only_yaml_counts_keeps_the_comment_on_its_line(self) -> None:
        for character in ("\u2028", "\u2029", "\x85"):
            with self.subTest(character=repr(character)):
                code, text = self.check({
                    ".github/w.yml": f'name: "x{character}y"\nrun: echo hi # lost\nother: z\n',
                    ".github/v.yml": f'name: "x{character}y"\nrun: echo hi\nother: "#keep" #glued\nlast: q\n',
                })
                self.assertEqual(code, 1, text)
                self.assertEqual(text.splitlines(), [
                    ".github/w.yml:2: the plain scalar of run: is followed by the comment '# lost': YAML drops it "
                    "from the command, which never sees it; write the command as a block scalar (run: |) or the "
                    "comment on a line of its own"], text)

    def test_the_summary_line_names_what_was_checked(self) -> None:
        code, text = self.check({".github/workflows/ci.yml": GOOD_WORKFLOW})
        self.assertEqual(code, 0, text)
        self.assertEqual(text, "github yaml check: the 1 YAML files under .github/ load with PyYAML's safe loader, "
                               "use no merge key and give no key twice; no comment follows a plain run: or script: "
                               "value, and no comment after another plain value has its # glued to text or follows "
                               "a double quote, a ${{ or (in if:) a single quote left open\n")

    def test_two_documents_do_not_parse(self) -> None:
        code, text = self.check({".github/workflows/w.yml": "on: push\n---\non: pull_request\n"})
        self.assertEqual(code, 1, text)
        self.assertIn("w.yml:", text)
        self.assertIn("does not parse as YAML", text)

    def test_yaml_extension_and_nested_directories_are_read(self) -> None:
        code, text = self.check({".github/a/b/c.yaml": "key: [unclosed\n"})
        self.assertEqual(code, 1, text)
        self.assertIn(".github/a/b/c.yaml:", text)

    def test_other_files_are_not_read(self) -> None:
        code, text = self.check({
            ".github/nextest.toml": "run: echo x #y\n",
            ".github/workflows/notes.md": "key: [unclosed\n",
            "docs/x.yml": "key: [unclosed\n",
        })
        self.assertEqual(code, 0, text)
        self.assertIn("the 0 YAML files", text)

    def test_a_missing_github_directory_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            code, text = run(Path(tmp))
        self.assertEqual(code, 2, text)


if __name__ == "__main__":
    unittest.main()
