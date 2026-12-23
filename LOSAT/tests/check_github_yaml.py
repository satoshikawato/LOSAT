#!/usr/bin/env python3
"""Every YAML file under `.github/` is read as it was written.

No NCBI counterpart: this checks LOSAT's own GitHub workflows and configuration files.

Two defects of one kind were found only after they broke runs, because the tooling tests read the
workflows with regular expressions, not with a YAML parser:

- 2026-11-20: a step `run: python3 -m pip install ... --only-binary=:all: -r <file>` does not
  load: the ": " after `:all` starts a mapping inside a plain (unquoted) scalar.
- 2026-12-11 (#2050): `run: echo "Signalling auto-merge check for pull request #$PR_NUMBER."` in
  auto-merge-trigger.yml: in a plain scalar " #" starts a YAML comment, so the shell got
  `echo "Signalling auto-merge check for pull request` with its quote unclosed, and the workflow
  failed on every pull request until #2094 made the command a block scalar.

So every `.yml` and `.yaml` file under `.github/` (workflows, dependabot.yml, ISSUE_TEMPLATE/):

1. loads with PyYAML's safe loader (`yaml.safe_load`) as one document. Where PyYAML stops at a
   tab, the reason names the tab. A value that YAML 1.1 types as a date or time and that PyYAML
   cannot build (`2026-02-30`) fails at its line: quote it.
2. uses no YAML merge key (`<<: *anchor`). PyYAML merges the anchored mapping in; GitHub's workflow
   reader does not (actions/runner#1182; src/Sdk/WorkflowParser/Conversion/YamlObjectReader.cs has
   no merge handling) and reads `<<` as a key, "Unexpected value '<<'". Merge keys are not part of
   YAML 1.2 either. Anchors and aliases themselves are fine.
3. gives no key twice in one mapping. In the files GitHub's workflow reader reads (`.github/workflows/`
   and a composite action's `action.yml` or `action.yaml` under `.github/`) keys are compared without
   regard to ASCII case: that reader compares them so and refuses such a file ("'name' is already
   defined"; actions/runner src/Sdk/WorkflowParser/ObjectTemplating/TemplateReader.cs). Other readers
   read the other files, so there keys are compared exactly. PyYAML keeps the last
   value without a word.
4. no plain scalar is followed on its line by a comment that reads as text cut from it:
   - the value of `run:` (a shell command) or `script:` (as actions/github-script takes it): no
     comment may follow it. The checker cannot tell a comment from the rest of a command cut at
     " #" (in a shell string, for example); write the command as a block scalar (`run: |`), or
     the comment on a line of its own.
   - any other value: a comment fails when its `#` is followed by a character other than a space
     (`#1459`, `#$VAR`), or when the value leaves open a double quote (`say "a # b"`), a GitHub
     expression (a `${{` with no `}}` after it: `name: Build ${{ matrix.os == 'a # b' }}`) or,
     in `if:`, whose whole value is an expression, a string (an odd number of `'`:
     `if: github.event.label.name == 'a # b'`). A comment written `# text` passes otherwise, as in
     the pins `uses: owner/repo@<sha> # v1.2.3` and `runs-on: ubuntu-latest  # why`.
   A quoted or block scalar keeps its `#`, so only plain scalars are read. Not caught: a single
   quote left open in a plain value other than `if:` and outside `${{ }}`, as `name: Say 'a # b'`,
   because there a single quote is as often an apostrophe (`name: Don't # why`).

CI runs it on PyYAML from LOSAT/tests/requirements-github-yaml.txt (version and wheel hashes).

Usage: python3 -I LOSAT/tests/check_github_yaml.py --root .
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Sequence

try:
    import yaml
except ImportError:  # pragma: no cover - the message is the point
    yaml = None

GITHUB_DIR = ".github"
WORKFLOW_DIR = ".github/workflows/"
ACTION_FILES = ("action.yml", "action.yaml")
MERGE_TAG = "tag:yaml.org,2002:merge"
COMMAND_KEYS = ("run", "script")
# PyYAML ends a line at each of these (yaml/reader.py), and its buffer ends with "\0".
REST_OF_LINE = re.compile("[^\0\r\n\x85\u2028\u2029]*")


class ValueNotBuilt(Exception):
    """A value of the document that PyYAML's safe loader cannot build, and the node that holds it."""

    def __init__(self, node, error: Exception) -> None:
        super().__init__(str(error))
        self.node = node
        self.error = error


if yaml is not None:
    class Loader(yaml.SafeLoader):
        """`yaml.SafeLoader`, but a value it cannot build fails with the node that holds the value."""

        def construct_object(self, node, deep=False):
            try:
                return super().construct_object(node, deep=deep)
            except (ValueError, OverflowError) as error:
                # A YAML 1.1 date such as 2026-02-30 makes `datetime` raise; the node gives the line.
                raise ValueNotBuilt(node, error) from error


def yaml_files(root: Path) -> list[Path]:
    """Every `.yml` and `.yaml` file under `root/.github`, in a fixed order."""
    directory = root / GITHUB_DIR
    return sorted(path for path in directory.rglob("*")
                  if path.is_file() and path.suffix in (".yml", ".yaml"))


def line_at(text: str, index: int) -> int:
    """The 1-based line of character `index` of `text`, as an editor counts it (PyYAML also breaks
    lines at U+0085, U+2028 and U+2029)."""
    return text.count("\n", 0, index) + 1


def error_line(error: Exception, text: str) -> int:
    """The 1-based line that a YAML error names."""
    mark = getattr(error, "problem_mark", None) or getattr(error, "context_mark", None)
    if mark is not None:
        return line_at(text, mark.index)
    position = getattr(error, "position", None)
    if isinstance(position, int):
        return line_at(text, position)
    return 1


def error_reason(error: Exception) -> str:
    problem = getattr(error, "problem", None)
    context = getattr(error, "context", None)
    words = " ".join(part for part in (context, problem) if part) or str(error).splitlines()[0]
    reason = f"does not parse as YAML ({words})"
    mark = getattr(error, "problem_mark", None)
    buffer = getattr(mark, "buffer", None)
    if buffer is not None and buffer[mark.pointer:mark.pointer + 1] == "\t":
        return (f"{reason}: PyYAML refuses a tab here, outside quoted and block scalars, though YAML 1.2 "
                f"and GitHub's workflow reader take one inside a line; write spaces, or quote the value")
    if problem == "mapping values are not allowed here":
        return f"{reason}: a plain scalar that holds \": \" is one cause; write it as a block scalar (|) or quote it"
    return reason


def trailing_comment(node) -> str | None:
    """The comment that follows plain scalar `node` on its last line, if any. The line is read from
    PyYAML's own buffer, so it is the line PyYAML ended the scalar on."""
    end = node.end_mark
    rest = REST_OF_LINE.match(end.buffer, end.pointer).group()
    stripped = rest.lstrip(" \t")
    return stripped.rstrip() if stripped.startswith("#") else None


def cut_reason(key: str, value: str, comment: str) -> str | None:
    """Why `comment`, after the plain scalar `value` of `key`, reads as text cut from it, or None."""
    if key in COMMAND_KEYS:
        return (f"the plain scalar of {key}: is followed by the comment {comment!r}: YAML drops it from the "
                f"command, which never sees it; write the command as a block scalar ({key}: |) or the "
                f"comment on a line of its own")
    if len(comment) > 1 and not comment[1].isspace():
        return (f"the plain scalar of {key}: is followed by the comment {comment!r}, whose text reads as part "
                f"of the value: YAML drops it; quote the value, or write a comment as \"# text\"")
    if value.count('"') % 2:
        left_open = "a double quote"
    elif value.rfind("${{") > value.rfind("}}"):
        left_open = "a GitHub expression (${{ with no }} after it)"
    elif key == "if" and value.count("'") % 2:
        left_open = "a string of its GitHub expression (an odd number of ')"
    else:
        return None
    return (f"the plain scalar of {key}: leaves {left_open} open and is followed by the comment {comment!r}, "
            f"which reads as the rest of the value: YAML drops it; quote the whole value, or write it as a "
            f"block scalar")


def node_findings(node, text: str, workflow: bool) -> list[tuple[int, str]]:
    """Merge keys, duplicate keys and plain scalars that lose text to a comment, as (line, reason).

    Reads the node tree as composed, before PyYAML's constructor folds merge keys away."""
    findings: list[tuple[int, str]] = []
    seen_nodes: set[int] = set()

    def visit(current, key: str) -> None:
        if id(current) in seen_nodes:
            return
        seen_nodes.add(id(current))
        if isinstance(current, yaml.MappingNode):
            first: dict[str, object] = {}
            for key_node, value_node in current.value:
                if key_node.tag == MERGE_TAG:
                    findings.append((line_at(text, key_node.start_mark.index), merge_reason(workflow)))
                    name = key_node.value
                elif isinstance(key_node, yaml.ScalarNode):
                    name = key_node.value
                    folded = name.lower() if workflow else name
                    if folded in first:
                        findings.append(duplicate_finding(key_node, first[folded], text, workflow))
                    else:
                        first[folded] = key_node
                else:
                    name = "?"
                    visit(key_node, name)
                visit(value_node, name)
        elif isinstance(current, yaml.SequenceNode):
            for item in current.value:
                visit(item, key)
        elif isinstance(current, yaml.ScalarNode) and current.style is None:
            comment = trailing_comment(current)
            reason = None if comment is None else cut_reason(key, current.value, comment)
            if reason is not None:
                findings.append((line_at(text, current.end_mark.index), reason))

    if node is not None:
        visit(node, "")
    return findings


def merge_reason(workflow: bool) -> str:
    if workflow:
        return ("the merge key '<<' is not expanded by GitHub's workflow reader, which reads it as a key "
                "(\"Unexpected value '<<'\"; actions/runner#1182), while PyYAML merges its mapping in; "
                "write the keys out in this mapping")
    return ("the merge key '<<' is a YAML 1.1 type outside YAML 1.2's schemas: PyYAML merges its mapping "
            "in, and readers differ on it; write the keys out in this mapping")


def duplicate_finding(key_node, first_node, text: str, workflow: bool) -> tuple[int, str]:
    """A key given twice: compared without regard to case in a file GitHub's workflow reader reads, as it
    compares keys, and exactly in the other files."""
    why = ("GitHub's workflow reader compares keys without regard to case and refuses the file, and PyYAML "
           "keeps the last value without a word" if workflow else "PyYAML keeps the last value without a word")
    return (line_at(text, key_node.start_mark.index),
            f"key {key_node.value!r} is given twice in one mapping (first at line "
            f"{line_at(text, first_node.start_mark.index)} as {first_node.value!r}): {why}")


def check_text(text: str, workflow: bool) -> list[tuple[int, str]]:
    """The findings of one file's text, as (line, reason) in line order."""
    loader = Loader(text)
    try:
        try:
            node = loader.get_single_node()
        except yaml.YAMLError as error:
            return [(error_line(error, text), error_reason(error))]
        findings = node_findings(node, text, workflow)
        if node is not None:
            try:
                loader.construct_document(node)
            except yaml.YAMLError as error:
                findings.append((error_line(error, text), error_reason(error)))
            except ValueNotBuilt as failure:
                kind = failure.node.tag.rpartition(":")[2]
                findings.append((line_at(text, failure.node.start_mark.index),
                                 f"PyYAML's safe loader reads the value {failure.node.value!r} as a YAML 1.1 "
                                 f"{kind} and cannot build it ({failure.error}); quote the value to keep it a "
                                 f"string"))
    finally:
        loader.dispose()
    return sorted(findings, key=lambda finding: finding[0])


def check_file(path: Path, root: Path) -> list[str]:
    """The findings of one file, each `path:line: reason`."""
    relative = path.relative_to(root).as_posix()
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as error:
        return [f"{relative}:1: is not UTF-8 ({error.reason})"]
    return [f"{relative}:{line}: {reason}"
            for line, reason in check_text(text, workflow=workflow_read(relative))]


def workflow_read(relative: str) -> bool:
    """Whether GitHub's workflow reader reads the file at `relative` (a path under the root): a
    workflow, or a composite action's metadata file, which the runner reads with the same reader."""
    return relative.startswith(WORKFLOW_DIR) or relative.rsplit("/", 1)[-1] in ACTION_FILES


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args(argv)
    if yaml is None:
        print("github yaml check error: PyYAML is not installed (Ubuntu: python3-yaml)", file=sys.stderr)
        return 2
    root = args.root.resolve()
    if not (root / GITHUB_DIR).is_dir():
        print(f"github yaml check error: no directory {GITHUB_DIR}", file=sys.stderr)
        return 2
    files = yaml_files(root)
    findings = [finding for path in files for finding in check_file(path, root)]
    for finding in findings:
        print(finding)
    if findings:
        return 1
    print(f"github yaml check: the {len(files)} YAML files under {GITHUB_DIR}/ load with PyYAML's safe loader, "
          f"use no merge key and give no key twice; no comment follows a plain run: or script: value, and no "
          f"comment after another plain value has its # glued to text or follows a double quote, a ${{{{ or (in "
          f"if:) a single quote left open")
    return 0


if __name__ == "__main__":
    sys.exit(main())
