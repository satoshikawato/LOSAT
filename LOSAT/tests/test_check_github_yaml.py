#!/usr/bin/env python3
"""Tests for the check that every YAML file under `.github/` is read as written (`check_github_yaml.py`).

No NCBI counterpart: the checker reads LOSAT's own GitHub workflows and configuration files.
"""

from __future__ import annotations

import contextlib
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
