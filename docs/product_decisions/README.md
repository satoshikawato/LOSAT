# Product Decisions

Each `PD-*.md` file here is one record of what LOSAT decided to do and why: where it differs from NCBI
BLAST+ 2.17.0, and where it keeps a result of NCBI's that looks wrong. A record is its file and the
files in its fragment directory `PD-<name>.d/`, read in the order of their numbers.

## Adding to a record

A pull request does not add to a record's file: its version list (`- Version:`, `- Date:`), its
approved exceptions, its lists of rules 2, 3 and 4 and its other sections, lists and tables stay as
they were when the fragments began (an entry there may still be corrected; a correction keeps the
number of lines of the `- Date:` field and the number of headings, top-level list items and table
rows, and added text goes into `PD-<name>.d/<n>.md`). What a pull request adds goes into one file of
its own next to the record (Owner, 2026-12-05):

- Name: `PD-<name>.d/<pull request number>.md`, for example `PD-LOSAT-NCBI-DEFECTS.d/<n>.md`. Open the
  draft pull request first, then name the file with its number. One file per pull request and record;
  a later change of the same entry edits that file.
- Content: first the entry, a `- Date: YYYY-MM-DD` line and a `- Entry:` line (the entry goes on over
  lines that start with two spaces; a file may hold several such pairs), then an empty line and what
  the entry adds: the section of an approved exception, an item of a rule 2, 3 or 4 list under the
  heading of that list.
- ID: the pull request's number, which GitHub gives when the pull request is opened and which never
  changes. The entry is cited `PD-LOSAT-NCBI-DEFECTS #<n>`. A new exception is introduced in the entry
  as `exception #<n>,` and cited `PD-LOSAT-NCBI-DEFECTS exception #<n>`; a second one of the same pull
  request is `#<n>-2`. Code comments, tests and manifests cite it from the first commit.
- The versions (`PD-LOSAT-NCBI-DEFECTS 1.156`) and exception numbers (`exception 42`) given before the
  fragments keep their meaning; nothing merged is renumbered. An entry names an earlier exception
  without a comma right after its number (`exception 14 also for ...`, `exception 14:`): `exception 14,`
  introduces one.

Example, `PD-LOSAT-NCBI-DEFECTS.d/<n>.md`:

```markdown
- Date: 2026-12-06
- Entry: approved exception #<n>, <the input where NCBI fails, and what LOSAT writes there>
  (<who decided it, when, and with which words>)

## Approved exception #<n> (<the input where NCBI fails>)

<what NCBI does, what LOSAT does instead, why, and the evidence>
```

`LOSAT/tests/check_decision_fragments.py` (CI) checks the names of the fragments and their first
lines. On a pull request into dev it also fails when a record's file takes a new version entry,
exception introduction or line in its `- Date:` field, or, from its first heading (`## ` to
`###### `) on, a new heading, top-level list item (a line that starts with `- ` or with a number and
`. `, such as `18. `; a nested item is not counted) or table row (a line that starts with `| `, other
than a header row and its `| ---` line), or when a fragment the pull request adds is named for
another one. Run it on a branch as CI does, with the number of its pull request:

```sh
python3 -I LOSAT/tests/check_decision_fragments.py --root . --base "$(git merge-base HEAD origin/dev)" --pr <n>
```

A pull request that merges `main` into dev brings the fragments of `main`'s pull requests; they pass
with the content they have on `main` (`--main origin/main`; CI passes it).

Without `--base` it checks only the names and the first lines of the fragments.
`LOSAT/tests/check_pd_numbers.py` checks the version lists of the records' files.
