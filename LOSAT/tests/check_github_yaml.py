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

1. parses with PyYAML's safe loader (`yaml.safe_load`) as one document;
2. gives no key twice in one mapping, with keys compared without regard to ASCII case: GitHub's
   workflow reader compares them so and refuses such a file ("'name' is already defined";
   actions/runner src/Sdk/WorkflowParser/ObjectTemplating/TemplateReader.cs), while PyYAML keeps
   the last value without a word;
3. no plain scalar loses text to a comment on its line:
   - the value of `run:`, a shell command: no comment may follow it on its line. The checker
     cannot tell a comment from the rest of a command cut at " #" (in a shell string, for
     example); write the command as a block scalar (`run: |`), or the comment on a line of its own.
   - any other value: no comment whose `#` is followed by a character other than a space
     (`#1459`, `#$VAR`), and none after a value that leaves a double quote open (`say "a # b"`):
     such text reads as part of the value. A comment written `# text`, as in the pins
     `uses: owner/repo@<sha> # v1.2.3` and `runs-on: ubuntu-latest  # why`, passes.
   A quoted or block scalar keeps its `#`, so only plain scalars are read.

CI runs it on PyYAML from LOSAT/tests/requirements-github-yaml.txt (version and wheel hashes).

Usage: python3 -I LOSAT/tests/check_github_yaml.py --root .
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

try:
    import yaml
except ImportError:  # pragma: no cover - the message is the point
    yaml = None

GITHUB_DIR = ".github"


def yaml_files(root: Path) -> list[Path]:
    """Every `.yml` and `.yaml` file under `root/.github`, in a fixed order."""
    directory = root / GITHUB_DIR
    return sorted(path for path in directory.rglob("*")
                  if path.is_file() and path.suffix in (".yml", ".yaml"))


def parse(text: str):
    """The node tree of `text`, after loading it as `yaml.safe_load` does (which raises on an error)."""
    loader = yaml.SafeLoader(text)
    try:
        node = loader.get_single_node()
        if node is not None:
            loader.construct_document(node)
        return node
    finally:
        loader.dispose()


def error_line(error: Exception, text: str) -> int:
    """The 1-based line that a YAML error names."""
    mark = getattr(error, "problem_mark", None) or getattr(error, "context_mark", None)
    if mark is not None:
        return mark.line + 1
    position = getattr(error, "position", None)
    if isinstance(position, int):
        return text.count("\n", 0, position) + 1
    return 1


def error_reason(error: Exception) -> str:
    problem = getattr(error, "problem", None)
    context = getattr(error, "context", None)
    words = " ".join(part for part in (context, problem) if part) or str(error).splitlines()[0]
    return (f"does not parse as YAML ({words}); a plain scalar that holds \": \" is one cause: write "
            f"it as a block scalar (|) or quote it")


def trailing_comment(node, lines: list[str]) -> str | None:
    """The comment that follows plain scalar `node` on its last line, if any."""
    end = node.end_mark
    rest = lines[end.line][end.column:] if end.line < len(lines) else ""
    stripped = rest.lstrip(" \t")
    return stripped.rstrip() if stripped.startswith("#") else None


def scalar_findings(node, lines: list[str]) -> list[tuple[int, str]]:
    """Duplicate keys and plain scalars that lose text to a comment, as (line, reason)."""
    findings: list[tuple[int, str]] = []
    seen_nodes: set[int] = set()

    def visit(current, key: str) -> None:
        if id(current) in seen_nodes:
            return
        seen_nodes.add(id(current))
        if isinstance(current, yaml.MappingNode):
            first: dict[str, tuple[str, int]] = {}
            for key_node, value_node in current.value:
                if isinstance(key_node, yaml.ScalarNode):
                    name = key_node.value
                    line = key_node.start_mark.line + 1
                    folded = name.lower()
                    if folded in first:
                        first_name, first_line = first[folded]
                        findings.append((line, f"key {name!r} is given twice in one mapping (first at line "
                                               f"{first_line} as {first_name!r}): GitHub's workflow reader "
                                               f"compares keys without regard to case and refuses the file, "
                                               f"and PyYAML keeps the last value without a word"))
                    else:
                        first[folded] = (name, line)
                else:
                    name = "?"
                    visit(key_node, name)
                visit(value_node, name)
        elif isinstance(current, yaml.SequenceNode):
            for item in current.value:
                visit(item, key)
        elif isinstance(current, yaml.ScalarNode) and current.style is None:
            comment = trailing_comment(current, lines)
            if comment is None:
                return
            line = current.end_mark.line + 1
            if key == "run":
                findings.append((line, f"the plain scalar of run: is followed by the comment {comment!r}: "
                                       f"YAML drops it from the command, and the shell never sees it; "
                                       f"write the command as a block scalar (run: |) or the comment on "
                                       f"a line of its own"))
            elif len(comment) > 1 and not comment[1].isspace():
                findings.append((line, f"the plain scalar of {key}: is followed by the comment {comment!r}, "
                                       f"whose text reads as part of the value: YAML drops it; quote the "
                                       f"value, or write a comment as \"# text\""))
            elif current.value.count('"') % 2:
                findings.append((line, f"the plain scalar of {key}: leaves a double quote open and is "
                                       f"followed by the comment {comment!r}, which reads as the rest of "
                                       f"the value: YAML drops it; quote the whole value, or write it as "
                                       f"a block scalar"))

    if node is not None:
        visit(node, "")
    return findings


def check_file(path: Path, root: Path) -> list[str]:
    """The findings of one file, each `path:line: reason`."""
    relative = path.relative_to(root).as_posix()
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as error:
        return [f"{relative}:1: is not UTF-8 ({error.reason})"]
    try:
        node = parse(text)
    except yaml.YAMLError as error:
        return [f"{relative}:{error_line(error, text)}: {error_reason(error)}"]
    lines = text.split("\n")
    return [f"{relative}:{line}: {reason}" for line, reason in scalar_findings(node, lines)]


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
    print(f"github yaml check: the {len(files)} YAML files under {GITHUB_DIR}/ parse, give no key twice, and "
          f"no plain scalar loses text to a comment")
    return 0


if __name__ == "__main__":
    sys.exit(main())
