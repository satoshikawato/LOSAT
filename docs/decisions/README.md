# Decision registries

The registries here give one row to each item that the repository cites:
[`OWNER_DECISIONS.md`](OWNER_DECISIONS.md) the Owner's decisions, [`LINE_IDS.md`](LINE_IDS.md) the IDs
of the work lines and their stages, and [`SWITCH_APPROVALS.md`](SWITCH_APPROVALS.md) the approvals of
the conditional switches. The Product Decisions are in [`docs/product_decisions/`](../product_decisions/README.md).
A registry is its file and the files in its fragment directory (`OWNER_DECISIONS.d/`, `LINE_IDS.d/`,
`SWITCH_APPROVALS.d/`), read in the order of their numbers.
A `path:line` cite in a row points at the code as of the merge of the pull request that last changed
that row; `git blame` on the row's line finds it.

## Adding a row

A pull request does not add a row to a registry's file. The rows there stay, and a row may still be
edited (its state, a correction); the counts in the file's header cover its own rows. The rows a pull
request adds go into one file of its own next to the registry (Owner, 2026-12-05):

- Name: `<registry>.d/<pull request number>.md`, for example `LINE_IDS.d/<n>.md`. Open the draft pull
  request first, then name the file with its number. One file per pull request and registry; a later
  change of the same row edits that file.
- Content: the header line of the registry's table and its `| --- |` line, then the rows in the
  columns of that table. An Owner decision cited by date takes the columns of "Decisions cited by
  date", with the first citing lines in "Cited in" and no count; one cited by a work line's log entry
  goes under a heading that names the log, as in "Decisions cited by log entry".
- Rows are cited as before: an Owner decision by its date ("Owner, 2026-12-05"), a line or a stage by
  its ID, a switch by its name.

Example, `LINE_IDS.d/<n>.md`:

```markdown
| ID | Meaning | State | Main pull requests | Record in this repository |
| --- | --- | --- | --- | --- |
| `<ID>` | <what the line or stage is, and what it does>. | in progress | #<n> | external |
```

Example, `OWNER_DECISIONS.d/<n>.md`:

```markdown
| Date | Rule | Kind | Owner's words | Decision | Scope | Cited in | Source |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2026-12-06 | <the rule, in one line> | Owner | 「<the Owner's words, as written>」 | <what was decided, and the options not taken> | <what it covers> | <the first citing lines> | <where the words are recorded> |
```

`LOSAT/tests/check_decision_fragments.py` (CI) checks the names of the fragments. On a pull request
into dev it also fails when a registry's file takes a new table row, or when a fragment the pull
request adds is named for another one. Run it on a branch as CI does, with the number of its pull
request:

```sh
python3 -I LOSAT/tests/check_decision_fragments.py --root . --base "$(git merge-base HEAD origin/dev)" --pr <n>
```

A pull request that merges `main` into dev brings the fragments of `main`'s pull requests; they pass
with the content they have on `main` (`--main origin/main`; CI passes it).

Without `--base` it checks only the fragments' names and the form of the Product Decision
fragments. `python3 scripts/line_ids.py check` reads the rows of `LINE_IDS.md` and of `LINE_IDS.d/`.
