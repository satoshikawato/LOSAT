# Pending CHANGELOG entries

A pull request does not edit `CHANGELOG.md`. It adds one file here:

- Name: the branch name with `/` written as `-`, then `.md`, for example
  `perf-tbx-unit-prefetch.md` for `perf/tbx-unit-prefetch`.
- Content: the entry as it will read in the release's list of changes, one line starting with `- `
  (lines that continue an entry start with two spaces; a file may hold several entries). Write
  links to files of the repository from the repository root, for example
  `[diagnostics](docs/agents/diagnostics.md)`.
- A later change of the same work edits its own file.

Why: every line added under `## [Unreleased]` went to the same place, right below the heading,
so any two open pull requests conflicted there and the second one became `DIRTY` when the first
merged. Files with different names never conflict.

`python3 scripts/changelog_fragments.py check` (CI) checks the form of every file here, that the
relative target of each inline link or image `[text](target)` names a file of the repository, and
that no file holds a link form that `collect` does not rewrite: a reference definition
`[label]: target`, or an HTML `href`, `src` or `srcset` whose target is relative (not `scheme:`,
`#...` or `/...`). Write those as inline links. Links in code spans and fenced code blocks are
text and are not checked. A release runs
`python3 scripts/changelog_fragments.py collect <version>`, which moves the entries into
`docs/release/<version>-changes.md`, newest first (by the commit that added each file), with their
links rewritten for that folder, gives the release's section of `CHANGELOG.md` the line that links
that file, and deletes the files (`RELEASE.md`).
