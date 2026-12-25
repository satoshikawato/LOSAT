#!/usr/bin/env python3
"""Keep the sites that go around a concept's one owner from growing in number.

No NCBI counterpart: this checks LOSAT's own source structure, not ported behavior.

For each family below LOSAT has one owner, a file through which the concept should go. A site that
goes around the owner has to be found and fixed again in every program, one pull request at a time:
the pull requests named with each family fixed the same defect program by program. This check
counts the sites outside the owners and outside test code per family, file and key, and freezes
the numbers in `LOSAT/tests/owner_sites.tsv`, so that a new site fails CI unless its row says why.

Families (key: what is counted):

- `ncbi-env`: an environment variable read outside `LOSAT/core/src/blastinput/ncbi_environment.rs`
  (#1729 and #1730 removed per-site reads of variables NCBI ignores). A site is `env::var`,
  `env::var_os`, `env::vars` or `env::vars_os`, called or passed as a value, with or without
  `std::`/`::std::`, through an alias (`use std::env as e;`), or bare after
  `use std::env::{var_os, ..}` (also `::*` and `var_os as getenv`). Key: the name when the first
  argument is a string literal (`BATCH_SIZE`), `<all>` for `vars`/`vars_os`, else `<expr>`. Not
  sites: names that start `LOSAT_` (LOSAT's own debug and switch variables), `env!` and
  `option_env!` (compile time), and the owners `LOSAT/core/src/blastinput/ncbi_environment.rs`,
  `LOSAT/core/src/utils/xdiag.rs` (diagnostic variables) and `LOSAT/core/src/utils/xswitch.rs` (speed
  switches).
- `os-text`: a file or OS name turned into text outside `LOSAT/core/src/utils/os_bytes.rs`, the owner
  that keeps a name's bytes as NCBI writes them (#1602, #1609 and #1659 each fixed names that are
  not UTF-8 in several tools). A site is a method call `.display()` or `.to_string_lossy()` with
  no arguments; key: the method. Debug lines are not sites: a site inside a block whose
  controlling `if`, `else if`, `while` or match guard names `verbose` or `debug` (a word or a
  `_`-separated part of a name, any case, not negated by a `!` or `!(` right before its path) or
  `xdiag::`, and a site inside a call, macro call, tuple or array, up to the enclosing block, that
  has a string literal starting `LOSAT_` as an argument
  (`eprintln!("LOSAT_X_DPCAPTURE: {}", p.display())`), and a site anywhere inside the arguments of
  `eprintln!`, `eprint!`, `format!`, `println!`, `print!` or `diag_line!` (LOSAT's diagnostic
  line, `report::ostream`) whose first argument is a string literal that starts with a bracketed
  tag of upper-case letters, digits and `_` that starts with a letter
  (`eprintln!("[X_REACH] {}", p.display())`; not `"[11] ..."`, an SQLite code).
- `direct-io`: output written, or a closed pipe judged, outside the output owners
  `LOSAT/core/src/report/ostream.rs` (`ReportStream`, `ends_like_sigpipe`), `LOSAT/core/src/ncbi_app/files.rs`
  (`open_output_file`), `LOSAT/core/src/report/run_files.rs` and
  `LOSAT/src/algorithm/psiblast/pssm_save.rs` (the -out_pssm writer that line WQA's D48 adds;
  listed ahead of it). #1508, #1563, #1604, #1620, #1667, #1734, #1786, #1809 and #1812 moved the
  tools onto the owners one group at a time. Keys: `stdout` (`io::stdout` with or without
  `std::`, through an alias of `std::io` or a bare import), `stderr` (`io::stderr` in the same
  forms), `print` (`print!`, `println!`, `eprint!` and `eprintln!`, also with `std::`; counted in
  the owners too, which own the other four keys only, as these macros panic when the write
  fails, on a full device or into a pipe whose reader has gone; line RG-T item W2h moved the last
  ones, LOSAT's own standard error lines, onto `report::ostream::diag_line!`, which drops a line
  that cannot be written without touching the report or NCBI's posts, and NCBI's posts stay on
  `report::ostream::cerr_post`), `file-create` (`File::create`, `File::create_new`,
  `File::options`, `OpenOptions::new`, `fs::write`), `closed-pipe`
  (`ErrorKind::BrokenPipe`, a mention of `ends_like_sigpipe` other than its definition and
  imports).
- `db-u32`: `as u32` and `as i32` (the keys) in the database readers and writers, as a preventive
  count (#1593, #1616, #1660 and #1781 widened 32-bit lengths reader by reader): the files under
  `LOSAT/core/src/seqdb/`, `writedb/`, `dbindex/`, `seqmasks_io/`, `blastdbcmd/`, `blastdbcheck/` and
  `blast_formatter/`, and `LOSAT/core/src/report/query_bioseq.rs`,
  `LOSAT/core/src/blastinput/database.rs`, `LOSAT/src/algorithm/blastn/blast_engine/database.rs`,
  `LOSAT/src/algorithm/tblastn/database.rs`, `LOSAT/src/algorithm/tblastx/database.rs` (and
  `LOSAT/src/common/database.rs` should it appear). No owner. `as usize` is not counted (too many,
  and 32 bits on wasm32 anyway).
- `web-wait`: fixed sleeps and copied settle helpers in `web/app/tests/**/*.ts` (#1598, #1687,
  #1712, #1744, #1762, #1767 and #1815 each added a local wait). Keys: `waitForTimeout` (a call
  `.waitForTimeout(`, spaces and line breaks allowed around the dot; no owner), `settle-helper` (a
  function named `settle`, `settled`, `until` or `waitFor` + an upper-case letter: `function name`,
  `async function name`, or `const`/`let`/`var name =` an `async` or `function` expression or an
  arrow function, also a generic one `<T,>(..) =>`; a value of another kind is not one). Owners of `settle-helper`:
  `web/app/tests/e2e/support/search.ts` (`settled`, for the end-to-end tests) and
  `web/app/tests/unit/support/wait.ts` (`settle` and `until`, for the unit tests).
- `batch-driver`: the loops over the query batches, the wraps of a batch's error, and the readers
  and prolog writers they call, outside the one batch driver (#1829 froze them). NCBI has one loop
  over the query batches per program application: it prints the prolog, then for each batch reads
  it, searches it and prints its reports, then prints the epilog; an exception anywhere ends the
  loop at once, so the position in the loop decides what was written, not the kind of error. NCBI
  reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-304 (`PrintProlog` :253, the loop
  :257, `GetNextSeqBatch` :259, `PrintEpilog` :295, `CATCH_ALL` :304; the macro is
  c++/src/app/blast/blast_app_util.hpp:167). The other applications have the same shape; blastn
  adds the batch-size mixer, c++/src/app/blast/blastn_app.cpp:261-272. LOSAT reads, searches and
  reports its query batches in several loops, and each marks the errors that come after the
  reports of the earlier batches with `ErrorAfterBatchReports` (`LOSAT/core/src/blastinput/app.rs`).
  The one driver that takes both over belongs in `LOSAT/core/src/blastinput/batch_run.rs`: nothing
  else under `LOSAT/src` may then read the batches, write a program's prolog or wrap a batch's
  error. The rows freeze the numbers of 2026-12-01 (origin/dev 82190b2a97), per file and key, so
  that a new loop or a new wrap fails CI and every step that moves a program onto the driver has
  to lower its rows; when every program is on the driver the family has no rows. Keys (a `use`
  item is never a site):
  - `wrap`: a construction of `ErrorAfterBatchReports`: a struct literal `ErrorAfterBatchReports {
    ... }` (not the definition, an `impl` header, nor a pattern: a brace body that ends in `..`, or
    that is followed by `=`, `=>`, `|` or a match guard `if`), or a path
    `ErrorAfterBatchReports::name` of any associated function but `title_posts` (a method of an
    existing value); and a mention of a program's helper that makes the wrap
    (`after_batch_reports` of blastn, `batch_failure` of blastp and of tblastn,
    `search_error_held` of blastx) other than its `fn` line. A mention as a type
    (`downcast_ref::<ErrorAfterBatchReports>()`, a signature) is not a construction. A rename
    (`ErrorAfterBatchReports as Other`, `type Other = ErrorAfterBatchReports;`) outside test code,
    in any file under `LOSAT/src` (the owners' included), stops the check (exit 2): the names
    above are how it counts.
  - `reader`: a mention of an entry point that reads the batches, other than its `fn` line:
    `read_query_batches`, `QueryBatches::`, `BatchCount::next_batch`, `read_batches` (blastx's
    `QueryStream::read_batches` and the reader's own), `read_source_batches`, `QueryBatchReader`
    (the type of the reader that blastx and rpstblastn pass to their loop), and a call
    `.batches(n)` of the planner `QueryInput::batches` (an argument that does not start with `&`:
    `batches(&spans)` splits a database's, a search's or one RPS volume's results, and the loops
    over what it returns are counted as loops).
  - `prolog`: a mention of a program's prolog writer: `write_pairwise_prologs`,
    `write_first_batch_prologs`, `write_format_prolog`, `write_tabular_prolog`,
    `write_tabular_prolog_warning`, `write_exception_prolog`, `write_mapped_empty_prologs`, other
    than a `fn` line; and `report::write_prolog` under `LOSAT/src/algorithm/blastx/` (blastx's
    writer; the same name in `report/` and `blast_formatter/` formats one prolog and is what the
    programs call).
  - `loop`: a mention of `next_ranged_batch` (other than its `fn` line) or of `run_query_batches`
    (blastx's and rpstblastn's loop and its callers; the `fn` line is one too, it is the loop),
    and every `for .. in` (the pattern may hold braces), `while let .. = ..`, `.for_each`,
    `.try_for_each` and `.collect::<Result<..>>()` (a loop that ends at the first error) whose
    iterated expression names `batches` (`query_batches`, `batches.starts`, `call.batches`,
    `batches.iter()`, ...; for the iterator methods the whole chain before the call, which ends
    at `;`, `,`, `=`, `|` or an open bracket, a group in brackets or a closure taken whole). A
    loop is counted by what it iterates, not by whose variable it is: the producers above are
    `reader` sites, and what they produce is named `..batches` in this code. A loop that iterates
    something else under such a name (a database's volumes or chunks, the spans of an RPS search)
    is reviewed and listed with its reason as an `#exempt` line of the list, its detail the
    iterated expression with its spaces collapsed (the expression a `loop` site shows); a loop
    that is not listed is a `loop` site.
  Owners: `LOSAT/core/src/blastinput/batch_run.rs` (the driver, every key) and the reader's own module
  `LOSAT/core/src/blastinput/query_batch.rs` and `LOSAT/core/src/blastinput/seq_range.rs` (`reader` and
  `loop`: the module that defines the reader, which the driver calls). The matching is simple on
  purpose and over- or under-counts at the margins (a macro that builds a name is not seen); the
  number only has to move when someone adds a loop or a wrap, and fall when one goes. Policy
  `reasons` until the v0.2.0 cut (C5), as for the others: until then other
  changes still fix v0.2.0 defects in their own program and may raise a row naming their pull
  request in `case`; after it, move the code onto the one batch driver instead.
- `scope`: the places that decide which holder a Seq-id resolves to, or whether a query of the
  batch takes a subject, outside the one scope that is to answer both. NCBI answers them with one
  object, the scope (`CScope`: a priority-ordered list of data sources with one cache of what each
  Seq-id resolved to); LOSAT holds the same facts in several places that its callers compose, and
  about 29 pull requests from 2026-11-24 to 2026-12-01 fixed that one question at about 11
  separate sites. Keys: the kinds `lookup`, `subject_keys`, `query_refusal`, `scope_walk`,
  `scope_index` and `query_index_new`, found by `LOSAT/tests/check_scope_sites.py` (its docstring
  says what each kind counts and what it misses). The names that `lookup` counts are not written
  down: they are the methods of the owner types and traits that `LOSAT/tests/scope_owners.tsv`,
  the family's own data, lists with its reviewed `not-a-site` rows, found in the tree once before
  the files are read. Owners: the module `scope` (`LOSAT/src/scope.rs` and the directory
  `LOSAT/src/scope/`, every file under it: one `Scope` with one `resolve()`, line DBID, every key),
  `LOSAT/core/src/seqid/relation.rs` (`lookup` and `query_index_new`: its index types answer the
  lookups) and `LOSAT/core/src/blastinput/query_batch.rs` (`query_index_new`: the query index's
  builders). With `--base`, `scope_owners.tsv` is compared with its copy at the base too: an added
  `not-a-site`, `owner` or `typed` row takes sites out of the count, so it names its pull request
  or branch in its `case` cell under `reasons` and is refused under `shrink-only`; a removed
  `owner` or `site` row is refused (a row that matches nothing may stay).

How sites are found. Rust: every `.rs` under `LOSAT/src`, with comments, string literals and char
literals blanked by check_program_edges.py's masking (keys that are string literals are read from
the original text at the same offsets). Test code is left out as check_program_edges.py reads it:
a site inside an item, statement or field under a `cfg` that requires `test` (`all(test, x)`;
`any(test, x)` is code), inside a `#[test]` fn, in a file reached only through a
`#[cfg(test)] mod x;` (transitively, from the crate roots `lib.rs`, `main.rs` and `bin/`), or under
an inner `#![cfg(test)]`; a file `*_tests.rs` or `tests.rs` that no crate root reaches is test code
too, any other file no root reaches is code. TypeScript: `//` and `/* */` comments, string and
template literals (not their `${...}` parts) and regular expression literals are blanked by a small
masker here; a `/` starts a regular expression after an operator, an opening bracket, `}`, `,`,
`;` or a keyword such as `return`, and divides anywhere else.

Known limits: the matching is textual, so a name the code builds (in a macro), a `use` inside one
item (read as the whole file's), `use std::io::ErrorKind::BrokenPipe;` then a bare `BrokenPipe`, or
another type's `File::create` can be missed or counted. A `settle-helper` that is an object
property (`settle: async () => {}`) or a class method (`async until() {}`) is not counted. `.display()` and `.to_string_lossy()` are
counted on any type, LOSAT's own included. A file brought in by `include!` is read as the file it
is (code unless named `*_tests.rs` or `tests.rs`). The TypeScript masker does not know JSX, and a
`/` right after a closing parenthesis is read as division, so a regular expression that starts
right after the condition of an `if` is not blanked. A `mod x;` whose file cannot be found, or one
with `#[cfg_attr(..., path = "...")]`, stops the check (exit 2).

The list. `LOSAT/tests/owner_sites.tsv` holds a header line and one row per family, file and key,
`family<TAB>file<TAB>key<TAB>count<TAB>frozen<TAB>case`: the file from the repository root, the
count allowed now (above 0), the count of 2026-12-01 (origin/dev 90bc3762c4; batch-driver's of
origin/dev 82190b2a97, scope's at its fold into this list) and, optional, free text (a row may end
after `frozen`). `frozen` is the number the ratchet started from, never above `count` (a row with
`frozen` above `count` stops the check: lower `frozen` with the count), and only falls, except for
a site that moves to another file and at the flip to `shrink-only` (both below). Its `#` header
holds one policy line per family,
`#policy<TAB><family><TAB>reasons` or `shrink-only`, and the exemptions,
`#exempt<TAB><family><TAB><file><TAB><detail><TAB><count><TAB><reason>`: the first `count` sites
of the family in the file (in file order, outside the owners and test code) whose detail is
`detail` (a batch-driver loop's iterated expression; the other families' sites have none) are
matches that are not sites, reviewed and with their reason; they are not counted. A row's `case`
accepts real sites above `frozen` when it starts with the pull request (`#1830`) or the branch
(`feature/x`: a prefix that this repository's branches use, `feature`, `fix`, `docs`, `ci`, ...,
then `/`) that raised the row, then free text; an exemption says that matches
are not sites. A site beyond an exemption's count is counted. Policy `reasons`: a change may add
a site by raising the `count` of its row (or adding a row with `frozen` 0) and naming its pull
request at the start of `case` (then the NCBI reference, or why the site cannot go through the
owner); a reviewer reads `case`. Policy `shrink-only`: no count may rise above `frozen`, case or
not. Until v0.2.0's cut (C5, which has no fixed date) every family is `reasons`; after it a pull
request flips the families that have an owner to `shrink-only`. That pull request runs `--list` on
its base, which gives each row the count found there, and then sets `frozen` to `count` by hand in
each row of the families it flips: the one time `frozen` rises, and `--base` accepts it only in
the pull request that flips that family, and only to the count found (never above the base's
`count`; `--list` keeps a lower `frozen`, so that no pull request can regenerate the list past the
ratchet). A row raised for a pull request that has not merged by then falls back to the count
found. The check holds no date: it compares counts and reads the policy lines.

`--base <commit>` compares the list with its copy at a pull request's base, read by the names of
its header's columns (CI passes the base of a pull request into dev and fetches it first; the
check reads it with `git show`, `git archive` and `git diff-index` and never fetches). Without it
(a local run, a push) only `count`, `frozen` and `case` are checked. A list that is not at the
base, or a family with no policy line there, is not compared, and a NOTE line says so. A file
renamed since the base (git's rename detection between the base's tree and the files that git
tracks in the working tree, `git diff-index -M -l0`: a file deleted and a file added that are at
least half alike; renames only, never copies; `git mv` or `git add` an uncommitted move) is
compared under its old path: each rule below that reads a row, an exemption or an owners'
`not-a-site file.rs:Type` row at the base reads the old path's, and the old path names none there
(they went with the file), so that a renamed file has no more room than it had and a site added
in the rename fails as one added in place would. For each family that is compared:
- its policy is `shrink-only` when the base's is (a pull request cannot open a family for itself),
  and a policy line set back from `shrink-only` to `reasons` is refused (it would open the family
  for the next pull request);
- a row's `frozen` may rise above the base's (0 for a new row) only to the row's `count` and to the
  number of sites found on the pull request's tree, and only when a site moves to another file or
  the family flips. A site that moves takes its frozen count with it: the family and key's total
  of `frozen` stays at most the base's. `--list` does not move it (it gives a new row `frozen` 0
  and lowers the source row's to the count found), so lower the source row's `frozen` and raise
  the target's by the same count by hand. The pull request that flips the family from `reasons`
  to `shrink-only` raises `frozen` to `count` in rows that are at the base, never above the base
  row's `count` (a site added in it is not frozen). A family `shrink-only` at the base takes
  moves only;
- a row above `frozen` whose excess (`count` minus `frozen`) rose above the base row's needs a case
  of its own, not the base row's (an earlier pull request's case covers no further rise, nor a
  `frozen` lowered on a cased row to free counts elsewhere);
- an `#exempt` line added or raised is refused under `shrink-only`; under `reasons` a raised one
  needs a reason other than the base's;
- the family's own data is compared with its copy at the base (`scope`: scope_owners.tsv);
- and, when the family is `shrink-only` here or at the base, the sites found per family and key,
  summed over the files, and the matches each exemption takes, may not rise above those found in
  the tree at the base (the paths that the walk reads, taken out of the commit with `git archive`
  into a temporary directory and counted with the base list's exemptions and the family's data
  there; not read when no family is `shrink-only`), so that a row or an exemption left above
  what is found (STALE) gives no room for a new site, a site that moves to another file keeps
  the sum, and the flip adds no site.

The ratchet prints one tab-separated line per finding, with every site of the row (a new site may
be any of them: the site after the listed count in file order is not necessarily the new one):
- UNEXPECTED (exit 1): a count above `count` (or a family, file and key not listed), or above
  `frozen` with a `case` that does not start with a pull request or branch or under
  `shrink-only`: a new site; or, with `--base`, a rule above broken. The line names the owner to
  go through and what to do instead; the one of the comparison with the base's tree has `-` for
  its file and every site of the family and key (or, for an exemption, its file and `-`).
- NOTE (with `--base`): what was not compared with the base, and why.
- STALE: a count below `count`, or an exemption that takes fewer sites than its count (lower it,
  or remove the line when none is left). It is printed, with a GitHub `::warning file=...::`
  annotation on the list that names the row or exemption and the count to lower it to, and does
  not fail, so that a change elsewhere that removes a site is never red because of this list: that
  change lowers its row when it can. `--strict` fails on STALE too (exit 1).

Usage: python3 LOSAT/tests/check_owner_sites.py --root .
       python3 LOSAT/tests/check_owner_sites.py --root . --base <commit>
       python3 LOSAT/tests/check_owner_sites.py --root . --strict
       python3 LOSAT/tests/check_owner_sites.py --root . --list
       (`--list` prints the header line and every count as list rows; a row keeps its `case` and
       its `frozen` (lowered to the count when that is lower), a row that is not yet listed gets
       `frozen` 0, and with no list file every `frozen` is the count. Keep the `#` lines at the
       top of the list and put the `--list` output below them:
       { grep '^#' LOSAT/tests/owner_sites.tsv; python3 LOSAT/tests/check_owner_sites.py --root . --list; } > owner_sites.new && mv owner_sites.new LOSAT/tests/owner_sites.tsv
       then name the pull request in the `case` of each new or raised row. `--sites FILE` reads
       another list. A list that exists and is malformed exits 2.)
Exit status: 0 clean (STALE and NOTE are printed), 1 UNEXPECTED, or STALE with `--strict`, 2 a
source file or a list (here, or a header at the base) could not be read or is malformed, the base
commit is not in the clone (fetch it), its tree or the renames since it cannot be read (git
diff-index), a `mod x;` cannot be followed,
or `ErrorAfterBatchReports` is renamed outside test code (`as`, or `type X = ..`).
"""

from __future__ import annotations

import argparse
import bisect
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from dataclasses import dataclass, field, replace
from functools import lru_cache
from pathlib import Path
from typing import Callable, Iterator, Mapping, Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

from check_program_edges import (  # noqa: E402  (a sibling checker: one masking, one cfg(test) reader, one module walk)
    SourceFile,
    match_brackets,
    read_utf8,
    walk_modules,
)
import check_scope_sites as scope_sites  # noqa: E402  (the finder of family `scope`)
import source_roots  # noqa: E402  (the Rust source roots: LOSAT/src, LOSAT/core/src once split)

LIST_NAME = "owner_sites.tsv"
LIST_HEADER = ("family", "file", "key", "count", "frozen", "case")
POLICY_MARK = "#policy"
EXEMPT_MARK = "#exempt"
POLICIES = ("reasons", "shrink-only")
RUST_SRC = "LOSAT/src"
WEB_TESTS = "web/app/tests"

# The patterns start with a literal where they can: Python's `re` then skips ahead to it, where a
# leading `\b` or look-behind is tried at every offset (20-40 times slower over 40 MB). What comes
# before a match is checked by `name_starts` and `path_start` instead, or by `word_matches`, which
# checks what a leading `\b` checks (the batch-driver patterns, moved from a script that had it).
NAME_CHARS = frozenset("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_$")
LINE_RE = re.compile(r"\n")
ELEMENT_SCAN_RE = re.compile(r"[,(\[{]")
# Not `use<'a>`, the precise-capturing bound of `impl Trait + use<'a>`: no use item starts with `<`.
USE_RE = re.compile(r"use\b(?!\s*<)")
USE_TOKEN_RE = re.compile(r"::|[{},*]|(?:r#)?[A-Za-z_][A-Za-z0-9_]*")
FN_BEFORE_RE = re.compile(r"\bfn\s+$")
STD_BEFORE_RE = re.compile(r"(?:::\s*)?std\s*::\s*$")
SPACE_RE = re.compile(r"\s*")
STRING_LITERAL_RE = re.compile(r'(?:[bc]?r(#*)"(.*)"\1|[bc]?"((?:[^"\\]|\\.)*)")', re.S)
COUNT_RE = re.compile(r"[1-9][0-9]*")
FROZEN_RE = re.compile(r"0|[1-9][0-9]*")
SPACES_RE = re.compile(r"\s+")
# A row above `frozen` stands only on a case that starts with the pull request (`#1830`) or the
# branch (`feature/rg-x7`; check_scope_sites.BRANCH_PREFIXES has the prefixes) that raised it; the
# owners' table of family `scope` names its cases the same way.
CASE_RE = re.compile(rf"(?:{scope_sites.PULL_RE})(?![A-Za-z0-9_])")

# tarfile's extraction filter where this Python has one (3.12, and the backports): no member or
# link outside the target (the tree at a pull request's base, read with `git archive`).
EXTRACT: dict[str, str] = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}

# What a family's finder yields per site: (offset, key, detail). The detail is what an `#exempt`
# line names (a batch-driver loop's iterated expression), or "" when the site has none.
Hit = tuple[int, str, str]


def name_starts(masked: str, at: int) -> bool:
    """Whether a name starts at `at` (not the end of a longer one)."""
    return at == 0 or masked[at - 1] not in NAME_CHARS


def word_matches(regex: re.Pattern[str], masked: str) -> Iterator[re.Match[str]]:
    """The matches of `regex`, whose matches start with a word character, that start at a word
    boundary: the matches of a leading `\\b` + `regex`, as `finditer` finds them (a word character
    is `_` or what `str.isalnum` takes, as for `\\w`), without trying `\\b` at every offset."""
    pos = 0
    while (m := regex.search(masked, pos)) is not None:
        at = m.start()
        if at == 0 or not (masked[at - 1].isalnum() or masked[at - 1] == "_"):
            yield m
            pos = m.end()
        else:
            pos = at + 1  # a match that starts inside this one may start at a boundary


def path_start(masked: str, at: int) -> int | None:
    """Where the path whose segment starts at `at` starts: `at` when no `::` comes before it, the
    `std::` or `::std::` before it, or None when it continues another name or path."""
    if not name_starts(masked, at):
        return None
    j = at
    while j > 0 and masked[j - 1].isspace():
        j -= 1
    if masked[max(0, j - 2) : j] != "::":
        return at
    m = STD_BEFORE_RE.search(masked, max(0, at - 32), at)
    if m is None or not name_starts(masked, m.start()) or masked[m.start() - 1 : m.start()] == ":":
        return None
    return m.start()


# ---- Source text as the families read it ---------------------------------------------------------


class Text:
    """A source file: its text, the masked text (same offsets), bracket pairs and test spans."""

    def __init__(
        self, rel: str, text: str, masked: str, pairs: dict[int, int],
        in_test: Callable[[int], bool] = lambda offset: False,
    ) -> None:
        self.rel = rel  # from the repository root
        self.text = text
        self.masked = masked
        self.pairs = pairs  # opener offset -> closer offset
        self.in_test = in_test
        self._line_starts: list[int] | None = None
        self._opens: list[int] | None = None
        self._parent: dict[int, int] = {}
        self._openers: dict[int, int] | None = None
        self._uses: list[tuple[int, int]] | None = None

    @classmethod
    def rust(cls, rel: str, source: SourceFile) -> Text:
        return cls(rel, source.text, source.masked, source.pairs, source.in_test)

    def line(self, offset: int) -> int:
        if self._line_starts is None:
            self._line_starts = [0] + [m.end() for m in LINE_RE.finditer(self.text)]
        return bisect.bisect_right(self._line_starts, offset)

    def enclosing(self, offset: int) -> Iterator[int]:
        """The openers of the bracket groups around `offset`, innermost first."""
        if self._opens is None:
            self._opens = sorted(self.pairs)
            stack: list[int] = []
            for o in self._opens:
                while stack and self.pairs[stack[-1]] < o:
                    stack.pop()
                self._parent[o] = stack[-1] if stack else -1
                stack.append(o)
        k = bisect.bisect_left(self._opens, offset) - 1
        o = self._opens[k] if k >= 0 else -1
        while o >= 0 and self.pairs[o] < offset:
            o = self._parent[o]
        while o >= 0:
            yield o
            o = self._parent[o]

    def opener(self, closer: int) -> int | None:
        if self._openers is None:
            self._openers = {c: o for o, c in self.pairs.items()}
        return self._openers.get(closer)

    def elements(self, open_: int) -> Iterator[tuple[int, int]]:
        """The comma-separated elements of the group at `open_`: (first non-space, end)."""
        close = self.pairs.get(open_, len(self.masked))
        start = i = open_ + 1
        while True:
            m = ELEMENT_SCAN_RE.search(self.masked, i, close)
            end = close if m is None else m.start()
            if m is not None and m.group() != ",":
                i = min(self.pairs.get(end, close), close) + 1
                continue
            first = start
            while first < end and self.text[first].isspace():
                first += 1
            if first < end:
                yield first, end
            if m is None:
                return
            start = i = end + 1

    def uses(self) -> list[tuple[int, int]]:
        """The `use` declarations: (offset of `use`, offset after its `;`)."""
        if self._uses is None:
            self._uses = []
            for m in USE_RE.finditer(self.masked):
                # `r#use` is a raw identifier (a name), not the keyword.
                if (name_starts(self.masked, m.start())
                        and self.masked[m.start() - 1:m.start()] != "#"):
                    end = self.masked.find(";", m.end())
                    self._uses.append((m.start(), len(self.masked) if end < 0 else end + 1))
        return self._uses

    def in_use(self, offset: int) -> bool:
        """Whether `offset` is inside a `use` declaration (an import is not a site)."""
        uses = self.uses()
        k = bisect.bisect_right(uses, (offset, len(self.masked) + 1)) - 1
        return k >= 0 and uses[k][0] <= offset < uses[k][1]


# ---- The TypeScript masker -----------------------------------------------------------------------

TS_CANDIDATE_RE = re.compile(r"//|/\*|[\"'`/]")
TS_CANDIDATE_IN_EXPR_RE = re.compile(r"//|/\*|[\"'`/{}]")  # inside `${...}` braces count
TS_STRING_RE = {
    '"': re.compile(r'"(?:[^"\\\n]|\\[\s\S])*"?'),
    "'": re.compile(r"'(?:[^'\\\n]|\\[\s\S])*'?"),
}
TS_TEMPLATE_TEXT_RE = re.compile(r"(?:[^`\\$]|\\[\s\S]|\$(?!\{))*")
TS_REGEX_AFTER = frozenset("(,=:[!&|?{};+-*%<>~^")
TS_REGEX_KEYWORDS = frozenset({
    "return", "typeof", "instanceof", "in", "of", "new", "delete", "void", "throw", "case", "do",
    "else", "yield", "await",
})


def blank(text: str) -> str:
    """`text` as spaces, keeping its newlines (so offsets and line numbers stay)."""
    if "\n" not in text:
        return " " * len(text)
    return "\n".join(" " * len(part) for part in text.split("\n"))


def regex_literal_end(text: str, start: int) -> int | None:
    """The end of the regular expression literal whose `/` is at `start`, if it is one."""
    k = start - 1
    while k >= 0 and text[k].isspace():
        k -= 1
    if k >= 0 and text[k] not in TS_REGEX_AFTER:
        w = k
        while w >= 0 and text[w] in NAME_CHARS:
            w -= 1
        if text[w + 1 : k + 1] not in TS_REGEX_KEYWORDS:
            return None
    j, in_class = start + 1, False
    while j < len(text) and text[j] != "\n":
        c = text[j]
        if c == "\\":
            j += 2
            continue
        if c == "[":
            in_class = True
        elif c == "]":
            in_class = False
        elif c == "/" and not in_class:
            return j + 1
        j += 1
    return None


def mask_ts(text: str) -> str:
    """`text` with comments, string and template literals (not `${...}`) and regexes blanked."""
    spans: list[tuple[int, int]] = []
    braces: list[int] = []  # per open `${`, the depth of the plain braces inside it
    n = len(text)

    def template(blank_from: int, at: int) -> int:
        """Blank a template literal from `blank_from` (its opening backtick, or the text after a
        `${...}`) over its text from `at` to its closing backtick, or up to a `${` (kept)."""
        end = TS_TEMPLATE_TEXT_RE.match(text, at).end()
        if text.startswith("${", end):
            spans.append((blank_from, end))
            braces.append(0)
            return end + 2
        end = min(end + 1, n)
        spans.append((blank_from, end))
        return end

    i = 0
    while i < n:
        m = (TS_CANDIDATE_IN_EXPR_RE if braces else TS_CANDIDATE_RE).search(text, i)
        if m is None:
            break
        start, token = m.start(), m.group()
        if token == "//":
            end = text.find("\n", start)
            i = n if end < 0 else end
            spans.append((start, i))
        elif token == "/*":
            end = text.find("*/", start + 2)
            i = n if end < 0 else end + 2
            spans.append((start, i))
        elif token in TS_STRING_RE:
            i = TS_STRING_RE[token].match(text, start).end()
            spans.append((start, i))
        elif token == "`":
            i = template(start, start + 1)
        elif token == "{":
            braces[-1] += 1
            i = start + 1
        elif token == "}":
            if braces[-1]:
                braces[-1] -= 1
                i = start + 1
            else:  # the end of a `${...}`: the template's text goes on
                braces.pop()
                i = template(start + 1, start + 1)
        else:  # "/"
            end = regex_literal_end(text, start)
            if end is None:
                i = start + 1
            else:
                spans.append((start, end))
                i = end
    out, last = [], 0
    for a, b in spans:
        out.append(text[last:a])
        out.append(blank(text[a:b]))
        last = b
    out.append(text[last:])
    return "".join(out)


# ---- Paths through a module of std: `std::env::var`, `io::stdout`, bare imports ------------------


def use_leaves(tokens: list[str]) -> list[tuple[tuple[str, ...], str | None]]:
    """The paths a `use` tree names, each with its `as` name: `std::env::{self as e, var}` gives
    (std, env, self) as e and (std, env, var)."""
    leaves: list[tuple[tuple[str, ...], str | None]] = []

    def tree(i: int, prefix: tuple[str, ...]) -> int:
        if i < len(tokens) and tokens[i] == "::":
            i += 1
        path = list(prefix)
        while i < len(tokens):
            token = tokens[i]
            if token == "{":
                i += 1
                while i < len(tokens) and tokens[i] != "}":
                    if tokens[i] == ",":
                        i += 1
                        continue
                    j = tree(i, tuple(path))
                    i = j if j > i else i + 1
                return i + 1
            if token == "*":
                leaves.append((tuple(path) + ("*",), None))
                return i + 1
            if token in ("::", ",", "}"):
                return i
            path.append(token.removeprefix("r#"))
            i += 1
            if i < len(tokens) and tokens[i] == "::":
                i += 1
                continue
            alias = None
            if i + 1 < len(tokens) and tokens[i] == "as":
                alias = tokens[i + 1].removeprefix("r#")
                i += 2
            leaves.append((tuple(path), alias))
            return i
        return i

    tree(0, ())
    return leaves


def imports(source: Text, module: tuple[str, ...], functions: tuple[str, ...]
            ) -> tuple[tuple[str, ...], dict[str, str]]:
    """The names that stand for `module` in the file (its last segment and its aliases), and the
    bare names that stand for its `functions` (name -> function)."""
    names = {module[-1]}
    bare: dict[str, str] = {}
    masked = source.masked
    for start, end in source.uses():
        if module[-1] not in masked[start:end]:
            continue
        for path, alias in use_leaves(USE_TOKEN_RE.findall(masked, start + 3, end - 1)):
            if path in (module, module + ("self",)):
                if alias and alias != "_":
                    names.add(alias)
            elif len(path) == len(module) + 1 and path[:-1] == module:
                if path[-1] == "*":
                    bare.update({name: name for name in functions})
                elif path[-1] in functions and alias != "_":
                    bare[alias or path[-1]] = path[-1]
    return tuple(sorted(names)), bare


@lru_cache(maxsize=None)
def qualified_re(names: tuple[str, ...], functions: tuple[str, ...]) -> re.Pattern[str]:
    """`env::var` (or an alias's `e::var`); what comes before is checked by `path_start`."""
    return re.compile(
        rf"(?:{'|'.join(names)})\s*::\s*({'|'.join(functions)})\b(?!\s*!)"
    )


@lru_cache(maxsize=None)
def bare_re(names: tuple[str, ...]) -> re.Pattern[str]:
    return re.compile(rf"({'|'.join(names)})\s*\(")


def path_sites(source: Text, module: tuple[str, ...], functions: tuple[str, ...]
               ) -> list[tuple[int, str, int | None]]:
    """The calls of `module`'s `functions` (module `std::x`) and their uses as values:
    (offset, function, offset of the call's `(` or None)."""
    names, bare = imports(source, module, functions)
    masked = source.masked
    found: list[tuple[int, str, int | None]] = []
    for m in qualified_re(names, functions).finditer(masked):
        at = path_start(masked, m.start())
        if at is None or source.in_use(at):
            continue
        after = SPACE_RE.match(masked, m.end()).end()
        found.append((at, m.group(1), after if masked.startswith("(", after) else None))
    if bare:
        for m in bare_re(tuple(sorted(bare))).finditer(masked):
            at = m.start()
            if (not name_starts(masked, at) or masked[at - 1 : at] in (".", ":")
                    or source.in_use(at) or FN_BEFORE_RE.search(masked, max(0, at - 8), at)):
                continue
            found.append((at, bare[m.group(1)], m.end() - 1))
    return found


def literal_argument(source: Text, open_: int | None) -> str | None:
    """The first argument of the call at `open_` when it is a string literal: its text."""
    if open_ is None:
        return None
    for start, end in source.elements(open_):
        m = STRING_LITERAL_RE.fullmatch(source.text[start:end].rstrip())
        if m is None:
            return None
        value = m.group(2) if m.group(2) is not None else m.group(3)
        return value if value and not re.search(r"\s", value) else None
    return None


# ---- The families ---------------------------------------------------------------------------------

ENV_FUNCTIONS = ("var", "var_os", "vars", "vars_os")
ENV_ALL = frozenset({"vars", "vars_os"})


def ncbi_env_sites(source: Text) -> Iterator[Hit]:
    for at, function, open_ in path_sites(source, ("std", "env"), ENV_FUNCTIONS):
        if function in ENV_ALL:
            key = "<all>"
        else:
            key = literal_argument(source, open_) or "<expr>"
        if not key.startswith("LOSAT_"):
            yield at, key, ""


OS_TEXT_RE = re.compile(r"\.\s*(display|to_string_lossy)\s*\(\s*\)")
DEBUG_NAME_RE = re.compile(r"(?<![A-Za-z0-9])(?:verbose|debug)(?![A-Za-z0-9])", re.I)
NEGATED_PAREN_RE = re.compile(r"!\s*\(\s*$")
# `!`, then `name.`, `name().` or `name ( ) .` steps. The space before `(` belongs to the optional
# call and the space before `.` to the step, so no two neighbouring repeats can take the same
# space (CodeQL py/redos #53 on the form that put `\s*` on both sides of the optional call).
NEGATED_RE = re.compile(r"!\s*(?:[A-Za-z_][A-Za-z0-9_]*(?:\s*\(\s*\))?\s*\.\s*)*$")
XDIAG_RE = re.compile(r"\bxdiag\s*::")
CONTROL_RE = re.compile(r"\b(?:if|while)\b")
LOSAT_LITERAL_RE = re.compile(r'(?:[bc]?r#*)?"LOSAT_')
# "[X_REACH] ...": a debug tag. Not "[11] database disk image is malformed" (an SQLite code the
# user reads, seqdb/tax_sqlite.rs), so the tag starts with a letter.
TAG_LITERAL_RE = re.compile(r'(?:[bc]?r#*)?"\[[A-Z][A-Z0-9_]*\]')
TAG_MACROS = frozenset({"eprintln", "eprint", "format", "println", "print", "diag_line"})
MACRO_BEFORE_RE = re.compile(r"([A-Za-z_][A-Za-z0-9_]*)\s*!\s*$")


def control_condition(source: Text, block: int) -> str | None:
    """The condition of the `if`, `else if`, `while` or match guard that controls the block whose
    `{` is at `block`, as masked text; None for any other block."""
    masked = source.masked
    i = block - 1
    while i >= 0:
        c = masked[i]
        if c in ")]":
            opener = source.opener(i)
            if opener is None:
                break
            i = opener - 1
            continue
        if c in ";{}([,":
            break
        i -= 1
    head = masked[i + 1 : block]
    for m in reversed(list(CONTROL_RE.finditer(head))):
        before = head[: m.start()]
        if sum(before.count(c) for c in "([") == sum(before.count(c) for c in ")]"):
            return head[m.end():]
    return None


def names_debug(condition: str) -> bool:
    """`verbose`, `args.verbose`, `debug_enabled()`, `xdiag::on(..)`; not `!args.verbose`."""
    if XDIAG_RE.search(condition):
        return True
    for m in DEBUG_NAME_RE.finditer(condition):
        name = m.start()
        while name > 0 and (condition[name - 1].isalnum() or condition[name - 1] == "_"):
            name -= 1
        if not NEGATED_RE.search(condition, 0, name) and not NEGATED_PAREN_RE.search(condition, 0, name):
            return True
    return False


def tagged_macro(source: Text, open_: int) -> bool:
    """Whether the group at `open_` is the arguments of `eprintln!`, `eprint!`, `format!`,
    `println!`, `print!` or `diag_line!` (any path before it) whose first argument is a string literal that
    starts with a bracketed tag (`eprintln!("[X_REACH] cannot write {}", ..)`)."""
    m = MACRO_BEFORE_RE.search(source.masked, max(0, open_ - 40), open_)
    if m is None or m.group(1) not in TAG_MACROS or not name_starts(source.masked, m.start()):
        return False
    for start, _ in source.elements(open_):
        return source.masked[start] == " " and TAG_LITERAL_RE.match(source.text, start) is not None
    return False


def debug_reason(source: Text, at: int) -> str | None:
    """Why the site at `at` is a debug line (`condition`, `LOSAT_ literal` or `tag`), or None."""
    in_statement = True
    for open_ in source.enclosing(at):
        if tagged_macro(source, open_):
            return "tag"
        if source.masked[open_] == "{":
            condition = control_condition(source, open_)
            if condition is not None and names_debug(condition):
                return "condition"
            in_statement = False  # a literal counts only in the site's own statement
        elif in_statement:
            for start, _ in source.elements(open_):
                if source.masked[start] == " " and LOSAT_LITERAL_RE.match(source.text, start):
                    return "LOSAT_ literal"
    return None


def os_text_sites(source: Text) -> Iterator[Hit]:
    for m in OS_TEXT_RE.finditer(source.masked):
        if debug_reason(source, m.start(1)) is None:
            yield m.start(1), m.group(1), ""


PRINT_RE = re.compile(r"e?print(?:ln)?\s*!(?!=)")
FILE_CREATE_RE = re.compile(r"File\s*::\s*(?:create|create_new|options)\b|OpenOptions\s*::\s*new\b")
FS_WRITE_RE = re.compile(r"fs\s*::\s*write\b")
CLOSED_PIPE_RE = re.compile(r"ErrorKind\s*::\s*BrokenPipe\b|ends_like_sigpipe\b")


def direct_io_sites(source: Text) -> Iterator[Hit]:
    for at, function, _ in path_sites(source, ("std", "io"), ("stdout", "stderr")):
        yield at, function, ""
    masked = source.masked
    for m in PRINT_RE.finditer(masked):
        at = path_start(masked, m.start())
        if at is not None and masked[at - 1 : at] != ".":
            yield at, "print", ""
    for m in FILE_CREATE_RE.finditer(masked):
        if name_starts(masked, m.start()) and not source.in_use(m.start()):
            yield m.start(), "file-create", ""
    for m in FS_WRITE_RE.finditer(masked):
        at = path_start(masked, m.start())
        if at is not None and not source.in_use(at):
            yield at, "file-create", ""
    for m in CLOSED_PIPE_RE.finditer(masked):
        at = m.start()
        if (name_starts(masked, at) and not source.in_use(at)
                and not FN_BEFORE_RE.search(masked, max(0, at - 8), at)):
            yield at, "closed-pipe", ""


AS_32_RE = re.compile(r"as\s+([ui]32)\b")


def db_u32_sites(source: Text) -> Iterator[Hit]:
    for m in AS_32_RE.finditer(source.masked):
        if name_starts(source.masked, m.start()):
            yield m.start(), f"as {m.group(1)}", ""


WAIT_FOR_TIMEOUT_RE = re.compile(r"\.\s*(waitForTimeout)\s*\(")
HELPER_NAME = r"(settle|settled|until|waitFor[A-Z][A-Za-z0-9_$]*)"
HELPER_FUNCTION_RE = re.compile(rf"function\s*\*?\s*{HELPER_NAME}(?![\w$])")
HELPER_BINDING_RE = re.compile(
    rf"(?:const|let|var)\s+{HELPER_NAME}\s*(?::[^;]*?)?=(?![=>])\s*"
    r"(async\b|function\b|(?:<[^>()]*>\s*)?\(|[A-Za-z_$][\w$]*\s*=>)"
)
ARROW_AFTER_RE = re.compile(r"\s*(?::[^;{=]*)?=>")


def web_wait_sites(source: Text) -> Iterator[Hit]:
    masked = source.masked
    for m in WAIT_FOR_TIMEOUT_RE.finditer(masked):
        yield m.start(1), "waitForTimeout", ""
    for m in HELPER_FUNCTION_RE.finditer(masked):
        if name_starts(masked, m.start()):
            yield m.start(1), "settle-helper", ""
    for m in HELPER_BINDING_RE.finditer(masked):
        if not name_starts(masked, m.start()):
            continue
        if m.group(2).endswith("("):  # an arrow function, not a value in brackets
            close = source.pairs.get(m.end(2) - 1)
            if close is None or not ARROW_AFTER_RE.match(masked, close + 1):
                continue
        yield m.start(1), "settle-helper", ""


BATCH_KINDS = ("wrap", "reader", "prolog", "loop")
BLASTX_DIR = f"{RUST_SRC}/algorithm/blastx/"
# The patterns below that start with a name are matched through `word_matches` (a leading `\b`).
WRAP_LITERAL_RE = re.compile(r"ErrorAfterBatchReports\s*\{")
WRAP_PATH_RE = re.compile(r"ErrorAfterBatchReports\s*::\s*([A-Za-z_][A-Za-z0-9_]*)")
WRAP_ALIAS_RE = re.compile(r"ErrorAfterBatchReports\s+as\b")
WRAP_TYPE_ALIAS_RE = re.compile(
    r"type\s+\w+\s*=\s*(?:[A-Za-z_]\w*\s*::\s*)*ErrorAfterBatchReports\s*;"
)
WRAP_NOT_CONSTRUCTORS = frozenset({"title_posts"})
# a path before the literal is whole `name::` segments, so a segment never takes the `::` that follows it
HEAD_BEFORE_LITERAL_RE = re.compile(r"\b(?:struct|impl|for)\s+(?:[A-Za-z_][A-Za-z0-9_]*::)*$")
PATTERN_AFTER_RE = re.compile(r"[\s)]*(?:=>|=(?!=)|\||if\b)")
# `..`, then spaces, an optional `,` and spaces: the `,` belongs to the optional group with the
# spaces after it, so no two neighbouring repeats can take the same space.
REST_PATTERN_RE = re.compile(r"\.\.\s*(?:,\s*)?$")
WRAP_HELPER_RE = re.compile(r"(?:after_batch_reports|batch_failure|search_error_held)\b")
PROLOG_NAMES = (
    "write_pairwise_prologs",
    "write_first_batch_prologs",
    "write_format_prolog",
    "write_tabular_prolog",
    "write_tabular_prolog_warning",
    "write_exception_prolog",
    "write_mapped_empty_prologs",
)
PROLOG_RE = re.compile(r"(?:" + "|".join(PROLOG_NAMES) + r")\b")
BLASTX_PROLOG_RE = re.compile(r"report\s*::\s*write_prolog\b")
READER_RE = re.compile(
    r"read_query_batches\b|QueryBatches\s*::|BatchCount\s*::\s*next_batch\b"
    r"|read_batches\b|read_source_batches\b|QueryBatchReader\b"
)
PLANNER_RE = re.compile(r"\.\s*batches\s*\(\s*[^&\s)]")
LOOP_NAME_RE = re.compile(r"next_ranged_batch\b")
LOOP_FN_RE = re.compile(r"run_query_batches\b")  # its `fn` line is the loop: counted
FOR_RE = re.compile(r"for\b")
WHILE_LET_RE = re.compile(r"while\s+let\b")
FOR_EACH_RE = re.compile(r"\.\s*(?:try_)?for_each\s*\(")
COLLECT_RESULT_RE = re.compile(r"\.\s*collect\s*::\s*<\s*(?:[A-Za-z_]\w*\s*::\s*)*Result\b")
CHAIN_CHARS = frozenset("_.:?!&*<>'")
ARROWS = ("=>", "->")
WORD_CHAR_RE = re.compile(r"[A-Za-z0-9_]")


def named_sites(source: Text, regex: re.Pattern[str], skip_fn: bool) -> Iterator[int]:
    """The offsets of `regex`'s matches outside `use` items and, with `skip_fn`, not right after
    `fn` (the definition)."""
    masked = source.masked
    for m in word_matches(regex, masked):
        at = m.start()
        if source.in_use(at):
            continue
        if skip_fn and FN_BEFORE_RE.search(masked, max(0, at - 12), at):
            continue
        yield at


def wrap_sites(source: Text) -> Iterator[int]:
    """The constructions of `ErrorAfterBatchReports`, and the mentions of the helpers that make
    it."""
    masked = source.masked
    for m in word_matches(WRAP_LITERAL_RE, masked):
        if HEAD_BEFORE_LITERAL_RE.search(masked[max(0, m.start() - 80) : m.start()]):
            continue  # the definition, an impl header
        close = source.pairs.get(m.end() - 1)
        if close is None:
            continue
        if (REST_PATTERN_RE.search(masked[m.end() : close])
                or PATTERN_AFTER_RE.match(masked, close + 1)):
            continue  # a pattern
        yield m.start()
    for m in word_matches(WRAP_PATH_RE, masked):
        if m.group(1) not in WRAP_NOT_CONSTRUCTORS and not source.in_use(m.start()):
            yield m.start()
    yield from named_sites(source, WRAP_HELPER_RE, skip_fn=True)


def for_header(source: Text, end: int) -> tuple[int, int] | None:
    """The iterated expression of the `for` whose keyword ends at `end`: its first and last offset,
    or None when this `for` is not a loop (`for<'a>`, an `impl .. for Type`). The pattern may hold
    brackets and braces (`for Batch { input } in batches {`)."""
    masked, pairs = source.masked, source.pairs
    n = len(masked)
    i = end
    while i < n and masked[i].isspace():
        i += 1
    if i >= n or masked[i] == "<":
        return None
    in_at = None
    while i < n:
        c = masked[i]
        if c in "([":
            close = pairs.get(i)
            if close is None:
                return None
            i = close + 1
            continue
        if c == "{":
            close = pairs.get(i)
            if in_at is not None:
                return in_at, i  # the loop's body
            if close is None:
                return None
            i = close + 1  # a struct pattern: `in` follows it
            j = i
            while j < n and masked[j].isspace():
                j += 1
            if not (masked.startswith("in", j) and not WORD_CHAR_RE.match(masked, j + 2)):
                return None  # an `impl .. for Type { .. }`
            continue
        if c in ";}":
            return None
        if (
            in_at is None
            and masked.startswith("in", i)
            and not (i > 0 and WORD_CHAR_RE.match(masked, i - 1))
            and not WORD_CHAR_RE.match(masked, i + 2)
        ):
            in_at = i + 2
            i += 2
            continue
        i += 1
    return None


def while_let_header(source: Text, end: int) -> tuple[int, int] | None:
    """The scrutinee of the `while let` whose keywords end at `end`: its first and last offset."""
    masked, pairs = source.masked, source.pairs
    eq = None
    i = end
    while i < len(masked):
        c = masked[i]
        if c in "([{":
            close = pairs.get(i)
            if close is None:
                return None
            if c == "{" and eq is not None:
                return eq, i  # the loop's body
            i = close + 1
            continue
        if c in ";}":
            return None
        if eq is None and c == "=" and masked[i + 1 : i + 2] not in ("=", ">") \
                and masked[i - 1] not in "<>!=":
            eq = i + 1
        i += 1
    return None


def chain_start(source: Text, at: int) -> int:
    """The start of the method chain that ends before the `.` at `at`: groups in brackets and
    closures are skipped as a whole, and the chain ends at `;`, `,`, `=`, `|` or an open bracket."""
    masked = source.masked
    i = at
    while i > 0:
        c = masked[i - 1]
        if c in ")]}":
            open_ = source.opener(i - 1)
            if open_ is None:
                break
            i = open_
        elif c.isalnum() or c.isspace() or (c in CHAIN_CHARS and masked[i - 2 : i] not in ARROWS):
            i -= 1
        else:
            break
    return i


def loop_sites(source: Text) -> Iterator[Hit]:
    """The mentions of the loop functions (no detail), and the loops whose iterated expression
    names `batches` (the detail: the expression, spaces collapsed)."""
    masked = source.masked
    for at in named_sites(source, LOOP_NAME_RE, skip_fn=True):
        yield at, "loop", ""
    for at in named_sites(source, LOOP_FN_RE, skip_fn=False):
        yield at, "loop", ""
    iterated: list[tuple[int, int, int]] = []  # (offset, first, last) of the iterated expression
    for m in word_matches(FOR_RE, masked):
        span = for_header(source, m.end())
        if span is not None:
            iterated.append((m.start(), *span))
    for m in word_matches(WHILE_LET_RE, masked):
        span = while_let_header(source, m.end())
        if span is not None:
            iterated.append((m.start(), *span))
    for regex in (FOR_EACH_RE, COLLECT_RESULT_RE):
        for m in regex.finditer(masked):
            iterated.append((m.start(), chain_start(source, m.start()), m.start()))
    for at, first, last in iterated:
        if "batches" in masked[first:last]:
            yield at, "loop", SPACES_RE.sub(" ", masked[first:last]).strip()


def batch_sites(source: Text) -> Iterator[Hit]:
    """The batch-driver sites (keys `wrap`, `reader`, `prolog`, `loop`). A rename of
    `ErrorAfterBatchReports` outside test code raises ValueError: the names are how it counts."""
    masked = source.masked
    for alias in (*word_matches(WRAP_ALIAS_RE, masked), *word_matches(WRAP_TYPE_ALIAS_RE, masked)):
        if not source.in_test(alias.start()):
            raise ValueError(
                f"{source.rel}:{source.line(alias.start())}: `ErrorAfterBatchReports` is renamed "
                "(`as ..` or `type X = ..`), which this check cannot count: use its name"
            )
    for at in wrap_sites(source):
        yield at, "wrap", ""
    for at in named_sites(source, READER_RE, skip_fn=True):
        yield at, "reader", ""
    for m in PLANNER_RE.finditer(masked):
        yield m.start(), "reader", ""
    for at in named_sites(source, PROLOG_RE, skip_fn=True):
        yield at, "prolog", ""
    if source.rel.startswith(BLASTX_DIR):
        for at in named_sites(source, BLASTX_PROLOG_RE, skip_fn=False):
            yield at, "prolog", ""
    yield from loop_sites(source)


Code = tuple[str, str, Callable[[], Text]]  # (file from the repository root, text, its loader)
Finder = Callable[[Text], Iterator[Hit]]
Reads = Callable[[str, str], bool]  # (file, text) -> whether the file may hold a site


def under(rel: str, paths: Sequence[str]) -> str | None:
    """The entry of `paths` (a file, or a directory that ends in `/`) that `rel` is or lies
    under, or None."""
    for p in paths:
        if rel.startswith(p) if p.endswith("/") else rel == p:
            return p
    return None


@dataclass(frozen=True)
class Family:
    name: str
    # A key of WALKS: "rs", every .rs under the Rust source roots; "ts", every .ts under web/app/tests.
    language: str
    scope: tuple[str, ...]  # from the repository root; a directory ends in `/`; empty: all
    # owner file, or directory ending in `/` (every file under it) -> the keys it owns (empty:
    # every key)
    owners: dict[str, tuple[str, ...]]
    keys: tuple[str, ...]  # the keys a row may name (empty: any)
    needles: tuple[str, ...]  # a file whose text has none of these has no site
    find: Finder | None  # None: `derive` gives it
    owner_text: str  # for the messages
    advice: str  # what to do instead of a new site
    # A family whose sites depend on the whole tree (the names that its owner types define
    # anywhere): called once, before the per-file loop, with the root and every file the family
    # reads (code, not owned for every key), it gives the finder and the file filter for this
    # tree, in place of `find` and `needles`.
    derive: Callable[[Path, Sequence[Code]], tuple[Finder, Reads]] | None = None
    # A family's own data (a table its finder reads) compared with its copy at a pull request's
    # base (`--base`): (root, the base (`BaseCommit`), the family's policy) -> (findings, notes).
    compare: Callable[[Path, BaseCommit, str], tuple[list[str], list[str]]] | None = None
    # The files of the family's own data that its finder (`derive`) reads, from the repository
    # root: with the walk's directory, the paths taken out of the tree at a pull request's base.
    data: tuple[str, ...] = ()

    def covers(self, rel: str) -> bool:
        return not self.scope or under(rel, self.scope) is not None

    def owned(self, rel: str) -> tuple[str, ...] | None:
        """The keys that the owners own in `rel` (empty: every key), or None (not an owner)."""
        at = under(rel, tuple(self.owners))
        return None if at is None else self.owners[at]

    def in_tree(self, root: Path) -> Family:
        """The family with its scope and owners as the tree at `root` names their files
        (`source_roots.in_tree`): they are written as this tree has them (`LOSAT/core/src/seqdb/`
        once the crate is split), and a tree with one root (a pull request's base from before the
        split) has the same files under `LOSAT/src`."""
        scope = tuple(source_roots.in_tree(root, path) for path in self.scope)
        owners = {source_roots.in_tree(root, path): keys for path, keys in self.owners.items()}
        if scope == self.scope and owners == self.owners:
            return self
        return replace(self, scope=scope, owners=owners)


# The keys of `direct-io` that its owners own: all but `print` (the print macros).
DIRECT_IO_OWNED = ("stdout", "stderr", "file-create", "closed-pipe")

DB_SCOPE = (
    "LOSAT/core/src/seqdb/", "LOSAT/core/src/writedb/", "LOSAT/src/dbindex/", "LOSAT/core/src/seqmasks_io/",
    "LOSAT/src/blastdbcmd/", "LOSAT/src/blastdbcheck/", "LOSAT/src/blast_formatter/",
    "LOSAT/core/src/report/query_bioseq.rs", "LOSAT/core/src/blastinput/database.rs",
    "LOSAT/src/common/database.rs", "LOSAT/src/algorithm/blastn/blast_engine/database.rs",
    "LOSAT/src/algorithm/tblastn/database.rs", "LOSAT/src/algorithm/tblastx/database.rs",
)

FAMILIES = (
    Family(
        name="ncbi-env",
        language="rs",
        scope=(),
        owners={
            "LOSAT/core/src/blastinput/ncbi_environment.rs": (),
            "LOSAT/core/src/utils/xdiag.rs": (),
            "LOSAT/core/src/utils/xswitch.rs": (),
        },
        keys=(),
        needles=("env",),
        find=ncbi_env_sites,
        owner_text="LOSAT/core/src/blastinput/ncbi_environment.rs; utils/xdiag.rs for diagnostic and "
                   "utils/xswitch.rs for speed-switch variables",
        advice="read the variable once through LOSAT/core/src/blastinput/ncbi_environment.rs (add a "
               "reader there) and pass the value",
    ),
    Family(
        name="os-text",
        language="rs",
        scope=(),
        owners={"LOSAT/core/src/utils/os_bytes.rs": ()},
        keys=("display", "to_string_lossy"),
        needles=("display", "to_string_lossy"),
        find=os_text_sites,
        owner_text="LOSAT/core/src/utils/os_bytes.rs",
        advice="write the name's bytes with utils::os_bytes (os_str_bytes, ...) as NCBI does",
    ),
    Family(
        name="direct-io",
        language="rs",
        scope=(),
        # Every key but `print`: a print macro panics when its write fails, in an owner too.
        owners={
            "LOSAT/core/src/report/ostream.rs": DIRECT_IO_OWNED,
            "LOSAT/core/src/ncbi_app/files.rs": DIRECT_IO_OWNED,
            "LOSAT/core/src/report/run_files.rs": DIRECT_IO_OWNED,
            # The -out_pssm writer that line WQA's D48 adds as an owner (not on dev yet).
            "LOSAT/src/algorithm/psiblast/pssm_save.rs": DIRECT_IO_OWNED,
        },
        keys=(*DIRECT_IO_OWNED, "print"),
        needles=("stdout", "stderr", "print", "File", "OpenOptions", "write", "BrokenPipe",
                 "ends_like_sigpipe"),
        find=direct_io_sites,
        owner_text="LOSAT/core/src/report/ostream.rs, LOSAT/core/src/ncbi_app/files.rs, "
                   "LOSAT/core/src/report/run_files.rs, LOSAT/src/algorithm/psiblast/pssm_save.rs",
        advice="write through ReportStream (report/ostream.rs) or ncbi_app::files "
               "(open_output_file), write LOSAT's own standard error line with "
               "report::ostream::diag_line! (NCBI's posts with cerr_post; no print!, println!, "
               "eprint! or eprintln!, in the owners too: they panic when the write fails), and "
               "judge a closed pipe with report::ostream",
    ),
    Family(
        name="db-u32",
        language="rs",
        scope=DB_SCOPE,
        owners={},
        keys=("as u32", "as i32"),
        needles=("u32", "i32"),
        find=db_u32_sites,
        owner_text="none (the database readers and writers)",
        advice="read a length or position as u64 or with u32::try_from; a cast that copies "
               "NCBI's own Int4 truncation may be listed (case: `#<pr> NCBI Int4` and the NCBI "
               "source)",
    ),
    Family(
        name="web-wait",
        language="ts",
        scope=(),
        owners={
            "web/app/tests/e2e/support/search.ts": ("settle-helper",),
            "web/app/tests/unit/support/wait.ts": ("settle-helper",),
        },
        keys=("waitForTimeout", "settle-helper"),
        needles=("waitForTimeout", "settle", "until", "waitFor"),
        find=web_wait_sites,
        owner_text="web/app/tests/e2e/support/search.ts (settled) and "
                   "web/app/tests/unit/support/wait.ts (settle, until); none for waitForTimeout",
        advice="wait for a state, not for time: expect(...).toPass, settled(page, ...) from "
               "e2e/support/search.ts, or settle/until from unit/support/wait.ts",
    ),
    Family(
        name="batch-driver",
        language="rs",
        scope=(),
        owners={
            # Every key, listed rather than empty so that the driver is read for a rename too.
            "LOSAT/core/src/blastinput/batch_run.rs": BATCH_KINDS,
            "LOSAT/core/src/blastinput/query_batch.rs": ("reader", "loop"),
            "LOSAT/core/src/blastinput/seq_range.rs": ("reader", "loop"),
        },
        keys=BATCH_KINDS,
        needles=("batch", "Batch", "prolog", "search_error_held"),
        find=batch_sites,
        owner_text="LOSAT/core/src/blastinput/batch_run.rs, the one batch driver; "
                   "for reader and loop also the reader's own module, "
                   "LOSAT/core/src/blastinput/query_batch.rs and LOSAT/core/src/blastinput/seq_range.rs",
        advice="move the code onto the one batch driver (LOSAT/core/src/blastinput/batch_run.rs), "
               "which reads the batches, writes the prolog and wraps a batch's "
               "error for every program",
    ),
    Family(
        name="scope",
        language="rs",
        scope=(),
        owners={
            "LOSAT/src/scope.rs": (),
            "LOSAT/src/scope/": (),
            # The index types that answer the lookups, and the query index's builders.
            "LOSAT/core/src/seqid/relation.rs": ("lookup", "query_index_new"),
            "LOSAT/core/src/blastinput/query_batch.rs": ("query_index_new",),
        },
        keys=scope_sites.KIND_NAMES,
        needles=(),
        find=None,
        owner_text="LOSAT/src/scope/ (one Scope with one resolve(), line DBID), and the sites "
                   "listed now",
        advice="decide it at a listed site or in LOSAT/src/scope/; a call of another type's "
               "method of an owner's name is taken out by a `not-a-site receiver.name` row of "
               f"{scope_sites.OWNERS_PATH} with its case",
        derive=scope_sites.bind,
        compare=scope_sites.compare,
        data=(scope_sites.OWNERS_PATH,),
    ),
)
FAMILY_BY_NAME = {family.name: family for family in FAMILIES}
SCOPE_OWNERS = scope_sites.OWNERS_PATH


# ---- The walk: which files are code, each read once -----------------------------------------------


def is_test_file_name(rel: str) -> bool:
    name = rel.rsplit("/", 1)[-1]
    return name.endswith("_tests.rs") or name == "tests.rs"


def files_under(root: Path, top: str, suffix: str) -> list[str]:
    """The files under `root/top` that end in `suffix`, relative to `root/top`, sorted."""
    base = root / top
    found = []
    for directory, subdirs, files in os.walk(base):
        subdirs[:] = sorted(d for d in subdirs if d != "node_modules")
        for name in files:
            if name.endswith(suffix):
                found.append(Path(directory, name).relative_to(base).as_posix())
    return sorted(found)


def crate_roots(src_root: Path) -> list[str]:
    """The crate roots under `src_root` as Cargo finds them by default: `lib.rs`, `main.rs`,
    `bin/*.rs` and `bin/*/main.rs`, sorted. A symlinked directory is not entered, as the walk's
    file list (`os.walk`, links not followed) does not list the files under it."""
    bin_dir = src_root / "bin"
    found = [rel for rel in ("lib.rs", "main.rs") if (src_root / rel).is_file()]
    if bin_dir.is_dir() and not bin_dir.is_symlink():
        for entry in bin_dir.iterdir():
            if entry.is_file() and entry.suffix == ".rs":
                found.append(f"bin/{entry.name}")
            elif not entry.is_symlink() and (entry / "main.rs").is_file():
                found.append(f"bin/{entry.name}/main.rs")
    return sorted(found)


def rust_code(root: Path) -> Iterator[tuple[str, str, Callable[[], Text]]]:
    """Every .rs under the Rust source roots (`source_roots.roots`: LOSAT/src, and LOSAT/core/src
    once the crate is split) that is not test code as a whole: (path from the repository root,
    text, a loader of its parsed Text). Each root's module tree is walked from its own crate
    roots; a file no crate root reaches is code unless it is named `*_tests.rs` or `tests.rs`."""
    if not (root / RUST_SRC / "lib.rs").is_file():
        raise ValueError(f"{root / RUST_SRC}: no lib.rs (is --root the repository root?)")
    for top in source_roots.roots(root):
        src_root = root / top
        sources, contexts, existing = walk_modules(src_root, roots=crate_roots(src_root), label=top)
        for rel in sorted(existing):
            ctx = contexts.get(rel)
            if ctx.test if ctx is not None else is_test_file_name(rel):
                continue
            text = sources[rel].text if rel in sources else read_utf8(src_root / rel)

            def load(rel: str = rel, text: str = text, top: str = top,
                     sources: dict[str, SourceFile] = sources) -> Text:
                source = sources.get(rel) or SourceFile(rel, text)
                return Text.rust(f"{top}/{rel}", source)

            yield f"{top}/{rel}", text, load


def web_tests(root: Path) -> Iterator[tuple[str, str, Callable[[], Text]]]:
    for rel in files_under(root, WEB_TESTS, ".ts"):
        path = f"{WEB_TESTS}/{rel}"
        text = read_utf8(root / path)

        def load(path: str = path, text: str = text) -> Text:
            masked = mask_ts(text)
            return Text(path, text, masked, match_brackets(masked))

        yield path, text, load


# Each language's walk: the directories it reads (from the repository root; a pull request's
# base is read with those it has) and the walk itself.
WALKS: dict[str, tuple[tuple[str, ...], Callable[[Path], Iterator[Code]]]] = {
    "rs": (tuple(top for top, _, _, _ in source_roots.ROOTS), rust_code),
    "ts": ((WEB_TESTS,), web_tests),
}


def walked(families: Sequence[Family]) -> list[str]:
    """The paths (from the repository root) that `count` reads for `families`: the directory of
    each one's walk and its own data (`Family.data`), sorted."""
    return sorted({top for family in families for top in WALKS[family.language][0]}
                  | {path for family in families for path in family.data})


# ---- The count and the list -----------------------------------------------------------------------

Key = tuple[str, str, str]  # (family, file, key)
ExemptKey = tuple[str, str, str]  # (family, file, detail)


@dataclass
class Count:
    sites: list[str] = field(default_factory=list)  # `file:line` (and `detail`), in file order

    @property
    def n(self) -> int:
        return len(self.sites)


def count(
    root: Path, families: Sequence[Family] = FAMILIES, exempt: Mapping[ExemptKey, int] | None = None
) -> tuple[dict[Key, Count], dict[ExemptKey, int]]:
    """The sites outside the owners and outside test code, per (family, file, key), sorted, and
    how many sites each exemption took: the first `exempt[(family, file, detail)]` sites with that
    detail, in file order, are not counted."""
    exempt = exempt or {}
    counts: dict[Key, Count] = {}
    used: dict[ExemptKey, int] = {}
    for language, (_, files) in WALKS.items():
        mine = [family.in_tree(root) for family in families if family.language == language]
        if not mine:
            continue
        code = list(files(root))
        kept: dict[str, Text] = {}  # what a family's `derive` loaded, for the per-file loop
        bound: list[tuple[Family, Finder, Reads]] = []
        for family in mine:
            if family.derive is None:
                assert family.find is not None
                needles = family.needles
                bound.append((family, family.find,
                              lambda rel, text, needles=needles: any(n in text for n in needles)))
                continue
            reads_code = [(rel, text, lambda rel=rel, load=load: kept.get(rel) or
                           kept.setdefault(rel, load()))
                          for rel, text, load in code
                          if family.covers(rel) and family.owned(rel) != ()]
            bound.append((family, *family.derive(root, reads_code)))
        for rel, text, load in code:
            source: Text | None = kept.pop(rel, None)
            for family, find, reads in bound:
                owned = family.owned(rel)
                if owned == () or not family.covers(rel) or not reads(rel, text):
                    continue
                source = source or load()
                for at, key, detail in sorted(find(source)):
                    if (owned and key in owned) or source.in_test(at):
                        continue
                    spare = (family.name, rel, detail)
                    if detail and used.get(spare, 0) < exempt.get(spare, 0):
                        used[spare] = used.get(spare, 0) + 1
                        continue
                    found = counts.setdefault((family.name, rel, key), Count())
                    found.sites.append(f"{rel}:{source.line(at)}"
                                       + (f" `{detail}`" if detail else ""))
    return dict(sorted(counts.items())), used


@dataclass
class Row:
    count: int  # allowed now
    frozen: int  # of 2026-12-01; only falls, except at the flip to shrink-only
    case: str  # the pull request that raised the row, and why


@dataclass
class Listed:
    rows: dict[Key, Row]
    policies: dict[str, str]  # family -> policy
    exempt: dict[ExemptKey, int] = field(default_factory=dict)  # -> the sites it takes
    reasons: dict[ExemptKey, str] = field(default_factory=dict)  # -> the exemption's reason


def load_listed(path: Path) -> Listed:
    """The rows, the policy lines and the exemptions of the list."""
    rows: dict[Key, Row] = {}
    policies: dict[str, str] = {}
    exempt: dict[ExemptKey, int] = {}
    reasons: dict[ExemptKey, str] = {}
    header_seen = False
    for number, line in enumerate(read_utf8(path).splitlines(), start=1):
        where = f"{path}:{number}"
        if line.startswith(POLICY_MARK):
            cells = line.split("\t")
            if len(cells) != 3 or cells[0] != POLICY_MARK or cells[2] not in POLICIES:
                raise ValueError(f"{where}: want `{POLICY_MARK}<TAB>family<TAB>"
                                 f"{' or '.join(POLICIES)}`")
            if cells[1] not in FAMILY_BY_NAME:
                raise ValueError(f"{where}: policy for unknown family `{cells[1]}`")
            if cells[1] in policies:
                raise ValueError(f"{where}: a second policy line for {cells[1]}")
            policies[cells[1]] = cells[2]
            continue
        if line.startswith(EXEMPT_MARK):
            cells = line.split("\t")
            if (len(cells) != 6 or cells[0] != EXEMPT_MARK or not cells[3]
                    or cells[3] != SPACES_RE.sub(" ", cells[3]).strip()
                    or not COUNT_RE.fullmatch(cells[4]) or not cells[5].strip()):
                raise ValueError(f"{where}: want `{EXEMPT_MARK}<TAB>family<TAB>file<TAB>detail<TAB>"
                                 "count<TAB>reason` with the detail's spaces collapsed, a count "
                                 "above 0 and a reason")
            family = FAMILY_BY_NAME.get(cells[1])
            if family is None:
                raise ValueError(f"{where}: exemption for unknown family `{cells[1]}`")
            if not cells[2].endswith(f".{family.language}"):
                raise ValueError(f"{where}: want a .{family.language} file for {cells[1]}")
            if (cells[1], cells[2], cells[3]) in exempt:
                raise ValueError(f"{where}: {cells[1]} {cells[2]} `{cells[3]}` is exempted twice")
            exempt[(cells[1], cells[2], cells[3])] = int(cells[4])
            reasons[(cells[1], cells[2], cells[3])] = cells[5].strip()
            continue
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split("\t")
        if not header_seen:
            if tuple(cells) != LIST_HEADER:
                raise ValueError(f"{where}: the first row must be the header "
                                 f"`{'<TAB>'.join(LIST_HEADER)}`")
            header_seen = True
            continue
        if len(cells) == len(LIST_HEADER) - 1:
            cells.append("")  # a row may end after `frozen`
        if (len(cells) != len(LIST_HEADER) or not cells[1].strip()
                or not COUNT_RE.fullmatch(cells[3]) or not FROZEN_RE.fullmatch(cells[4])):
            raise ValueError(f"{where}: want `{'<TAB>'.join(LIST_HEADER)}` with a file, a count "
                             "above 0, a frozen count and an optional free-text case")
        name, rel, key = cells[:3]
        family = FAMILY_BY_NAME.get(name)
        if family is None:
            raise ValueError(f"{where}: unknown family `{name}` (want one of "
                             f"{', '.join(FAMILY_BY_NAME)})")
        if family.keys and key not in family.keys:
            raise ValueError(f"{where}: unknown key `{key}` for {name} (want one of "
                             f"{', '.join(family.keys)})")
        if not rel.endswith(f".{family.language}"):
            raise ValueError(f"{where}: want a .{family.language} file for {name}")
        if (name, rel, key) in rows:
            raise ValueError(f"{where}: {name} {rel} {key} is listed twice")
        if int(cells[4]) > int(cells[3]):
            # Slack that no STALE line would show, for the next pull request to use uncased.
            raise ValueError(f"{where}: {name} {rel} {key}: frozen {cells[4]} is above count "
                             f"{cells[3]}: lower frozen to the count (frozen never rises above "
                             "it, and --list never writes it)")
        rows[(name, rel, key)] = Row(int(cells[3]), int(cells[4]), cells[5].strip())
    if not header_seen:
        raise ValueError(f"{path}: no header `{'<TAB>'.join(LIST_HEADER)}`")
    missing = [name for name in FAMILY_BY_NAME if name not in policies]
    if missing:
        raise ValueError(f"{path}: no `{POLICY_MARK}` line for {', '.join(missing)}")
    return Listed(rows, policies, exempt, reasons)


# ---- A pull request's base (`--base`) ------------------------------------------------------------


def columns(text: str, where: str, names: Sequence[str]) -> list[dict[str, str]]:
    """The rows of a tab-separated table (`#` and blank lines skipped) as dicts by the names of
    its header's columns, so that a pull request that changes a table's format still reads the
    table at its base. `names` must be among the header's columns; a row may lack the last ones."""
    rows = [line.split("\t") for line in text.splitlines()
            if line.strip() and not line.startswith("#")]
    header = rows[0] if rows else []
    if not set(names) <= set(header):
        raise ValueError(f"{where}: no header with the columns {', '.join(names)}")
    return [dict(zip(header, cells)) for cells in rows[1:]]


class BaseCommit:
    """A pull request's base commit, read with `git show`, `git archive` and `git diff-index`
    only: the check never fetches (CI fetches the commit before it runs the check)."""

    def __init__(self, root: Path, sha: str) -> None:
        self.root = root
        self.sha = sha
        self._renames: dict[str, str | None] | None = None  # `renames`, read once
        self._renamed_to: dict[str, str] = {}  # a renamed file's path at the base -> here

    def renames(self) -> dict[str, str | None]:
        """The paths that a rename since the base changed, as path here -> path at the base: a
        renamed file's new path -> its old one, and its old path -> None (the base's rows of the
        file went with it, so that no two rows here read one row there). Git's rename detection
        between the base's tree and the files that git tracks in the working tree (`git
        diff-index -M`: a file deleted and a file added, at least half alike; renames only, never
        copies, and `-l0`: for any number of files). A diff that git cannot make raises
        ValueError: a rename missed would compare a moved row with no base row and fail it as a
        new one."""
        if self._renames is None:
            shown = self.git("diff-index", "--name-status", "-z", "-M", "-l0", self.sha, "--")
            if shown.returncode != 0:  # `-l0`: no limit, so git never skips the detection
                stderr = shown.stderr.decode("utf-8", "replace").strip()
                raise ValueError(f"base {self.sha}: the files renamed since it could not be read "
                                 "with git diff-index -M: "
                                 f"{stderr or f'exit status {shown.returncode}'}")
            fields = shown.stdout.decode("utf-8", "replace").split("\0")
            renames: dict[str, str | None] = {}
            at = 0
            while at < len(fields) - 1:  # `status NUL path NUL` (a rename: two paths)
                status = fields[at][:1]
                if status == "R":
                    old, new = fields[at + 1], fields[at + 2]
                    renames.setdefault(old, None)
                    renames[new] = old  # a path that is both: its file is here
                at += 3 if status in ("R", "C") else 2
            self._renames = renames
            self._renamed_to = {old: new for new, old in renames.items() if old is not None}
        return self._renames

    def path_here(self, path: str) -> str:
        """A path at the base as this tree names its file (the new path of a renamed file)."""
        self.renames()
        return self._renamed_to.get(path, path)

    def git(self, *args: str) -> subprocess.CompletedProcess[bytes]:
        return subprocess.run(["git", "-C", str(self.root), *args], capture_output=True,
                              check=False)

    def check(self) -> None:
        if self.git("cat-file", "-e", f"{self.sha}^{{commit}}").returncode != 0:
            raise ValueError(f"--base {self.sha}: no such commit in {self.root} (fetch it first: "
                             f"git fetch --no-tags --depth=1 origin {self.sha})")

    def show(self, path: str) -> str | None:
        """The text of `path` (from the repository root) at the base (None: not in it)."""
        shown = self.git("show", f"{self.sha}:{path}")
        if shown.returncode == 0:
            try:
                return shown.stdout.decode("utf-8")
            except UnicodeDecodeError as error:  # as read_utf8: name the file
                raise ValueError(f"{self.sha}:{path}: not UTF-8 ({error.reason} at byte "
                                 f"{error.start})") from error
        if self.git("cat-file", "-e", f"{self.sha}:{path}").returncode != 0:
            return None
        raise ValueError(f"base {self.sha}: {path} could not be read: "
                         f"{shown.stderr.decode('utf-8', 'replace').strip()}")

    def table(self, path: str, names: Sequence[str]) -> list[dict[str, str]] | None:
        """`columns` of the table `path` at the base (None: not in it)."""
        text = self.show(path)
        return None if text is None else columns(text, f"{self.sha}:{path}", names)

    def tree_counts(self, families: Sequence[Family], exempt: Mapping[ExemptKey, int]
                    ) -> tuple[dict[Key, Count], dict[ExemptKey, int]]:
        """`count` of `families` on the tree at the base, with the base list's exemptions (the
        sites, and the matches each exemption took there): the
        paths that the walk reads for them (`walked`; those the base has) are taken out of the
        commit with `git archive` into a temporary directory, removed afterwards. A tree that
        cannot be read, or whose files the walk cannot read, raises ValueError naming the
        commit."""
        tree = self.git("rev-parse", "--verify", "--quiet", "--end-of-options",
                        f"{self.sha}^{{tree}}")
        if tree.returncode != 0:
            raise ValueError(f"base {self.sha}: its tree could not be found")
        tree_id = tree.stdout.decode("ascii", "replace").strip()
        shown = self.git("ls-tree", "--name-only", "-z", tree_id, "--", *walked(families))
        if shown.returncode != 0:
            raise ValueError(f"base {self.sha}: its tree could not be read: "
                             f"{shown.stderr.decode('utf-8', 'replace').strip()}")
        paths = [path for path in shown.stdout.decode("utf-8", "replace").split("\0") if path]
        with tempfile.TemporaryDirectory(prefix="owner-sites-base-") as tmp:
            if paths:
                archive = subprocess.Popen(
                    ["git", "-C", str(self.root), "archive", "--format=tar", tree_id, "--",
                     *paths], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                assert archive.stdout is not None and archive.stderr is not None
                failed = ""
                try:
                    with tarfile.open(fileobj=archive.stdout, mode="r|") as tar:
                        tar.extractall(tmp, **EXTRACT)
                    # Read to the end: tarfile stops at the first zero block, and git may still
                    # write the rest of its trailer (a closed pipe would kill it with SIGPIPE).
                    archive.stdout.read()
                except (tarfile.TarError, OSError) as error:
                    failed = str(error)
                finally:
                    archive.stdout.close()  # git stops if the extraction did
                    stderr = archive.stderr.read().decode("utf-8", "replace").strip()
                    archive.stderr.close()
                    status = archive.wait()
                if status != 0 or failed:
                    raise ValueError(f"base {self.sha}: its tree could not be read with git "
                                     f"archive: {stderr or failed or f'exit status {status}'}")
            try:
                return count(Path(tmp), families, exempt)
            except (OSError, ValueError) as error:
                raise ValueError(f"base {self.sha}: "
                                 + str(error).replace(f"{tmp}/", f"{self.sha}:")) from error


@dataclass
class BaseList:
    rows: dict[Key, Row]
    policies: dict[str, str]  # family -> policy
    exempt: dict[ExemptKey, tuple[int, str]]  # -> (the sites it takes, its reason)
    renames: Mapping[str, str | None] = field(default_factory=dict)  # `BaseCommit.renames`

    def key_at_base(self, key: Key | ExemptKey) -> Key | ExemptKey | None:
        """A row's or an exemption's key here (family, file, key or detail) as the base names
        it: a file renamed since the base is compared with its rows and exemptions at its old
        path (None: a renamed file's old path, whose rows went with the file)."""
        name, rel, rest = key
        then = self.renames.get(rel, rel)
        return None if then is None else (name, then, rest)

    def row(self, key: Key) -> Row | None:
        """The base's row of the row `key` here (None: none)."""
        then = self.key_at_base(key)
        return None if then is None else self.rows.get(then)

    def spare(self, key: ExemptKey) -> tuple[int, str] | None:
        """The base's exemption of the exemption `key` here (None: none)."""
        then = self.key_at_base(key)
        return None if then is None else self.exempt.get(then)


def read_base(base: BaseCommit, path: str) -> BaseList | None:
    """The list at the base (None: not in it), with the renames since it. Its rows are read by
    the names of the header's columns, and a row, policy line or exemption that does not parse
    is passed over: the base passed its own check, and a later format must not stop this one."""
    text = base.show(path)
    if text is None:
        return None
    policies: dict[str, str] = {}
    exempt: dict[ExemptKey, tuple[int, str]] = {}
    for line in text.splitlines():
        cells = line.split("\t")
        if cells[0] == POLICY_MARK and len(cells) == 3 and cells[2] in POLICIES:
            policies.setdefault(cells[1], cells[2])
        elif cells[0] == EXEMPT_MARK and len(cells) == 6 and COUNT_RE.fullmatch(cells[4]):
            exempt.setdefault((cells[1], cells[2], cells[3]), (int(cells[4]), cells[5].strip()))
    rows: dict[Key, Row] = {}
    for row in columns(text, f"{base.sha}:{path}", LIST_HEADER[:5]):
        cells = [row.get(name, "") for name in LIST_HEADER]
        if COUNT_RE.fullmatch(cells[3]) and FROZEN_RE.fullmatch(cells[4]):
            rows.setdefault((cells[0], cells[1], cells[2]),
                            Row(int(cells[3]), int(cells[4]), cells[5].strip()))
    return BaseList(rows, policies, exempt, base.renames())


def policies_with(listed: Listed, base: BaseList | None) -> dict[str, str]:
    """Each family's policy: `shrink-only` when the list or the base says so (a pull request
    cannot open a family that its base closed)."""
    return {name: "shrink-only" if "shrink-only" in (policy, base and base.policies.get(name))
            else policy for name, policy in listed.policies.items()}


def frozen_totals(rows: Mapping[Key, Row], families: frozenset[str]
                  ) -> dict[tuple[str, str], int]:
    """The total of `frozen` per family and key, over the families given."""
    totals: dict[tuple[str, str], int] = {}
    for (name, _, key), row in rows.items():
        if name in families:
            totals[(name, key)] = totals.get((name, key), 0) + row.frozen
    return totals


def frozen_rises(listed: Listed, base: BaseList, compared: frozenset[str],
                 counts: Mapping[Key, Count], flips: frozenset[str]
                 ) -> list[tuple[Key, int, str]]:
    """The rows whose `frozen` rose above the base's (0 for a row the base has not) against the
    rules, as (row, base frozen, why: the text after "frozen rose above its .. at the base ..").
    A raised `frozen` passes only when it equals the row's `count` and the number of sites found
    on this tree (a STALE row would keep slack for the next pull request), and either the family
    and key's total of `frozen` stays at most the base's (a site that moves to another file takes
    its frozen count with it) or the family flips from `reasons` to `shrink-only` in this pull
    request (`flips`) and the row is at the base with a `count` of at least the new `frozen` (a
    site added in the flip is not frozen)."""
    then = frozen_totals(base.rows, compared)
    now = frozen_totals(listed.rows, compared)
    found = []
    for row_key, row in listed.rows.items():
        name, _, key = row_key
        old = base.row(row_key)
        was = old.frozen if old else 0
        if name not in compared or row.frozen <= was:
            continue
        n = counts[row_key].n if row_key in counts else 0
        total = (then.get((name, key), 0), now.get((name, key), 0))
        moved = total[1] <= total[0]
        flipped = name in flips and old is not None and row.frozen <= old.count
        if (moved or flipped) and row.frozen == row.count == n:
            continue
        rose = f", and the {name} {key} total of frozen rose from {total[0]} to {total[1]}"
        moves = ("a site that moves to another file takes its frozen count with it, and the "
                 "total stays")
        if moved or flipped:
            how = (f"the flip of {name} to shrink-only" if flipped and not moved
                   else "a frozen count moved with its site")
            fix = "remove the row" if n == 0 else f"set both to {n}"
            why = (f": {how} raises frozen only to the row's count and to the sites found here "
                   f"({n}), and the row has count {row.count} and frozen {row.frozen}; {fix}")
        elif name in flips:
            where = (f"above the base's count {old.count}" if old is not None
                     else "in a row that is not at the base")
            why = (f"{rose}, {where}: the pull request that flips {name} to shrink-only raises "
                   "frozen to the count found only in the rows at its base, never above the "
                   f"base's count (a site added in it is not frozen); set it to {was}"
                   + ("" if old is None else f", or with its count to the count found, at most "
                                             f"{old.count}"))
        elif base.policies.get(name) == "shrink-only":
            why = (f"{rose}: {name} is shrink-only at the base, and frozen only falls ({moves}); "
                   f"set it to {was}")
        else:
            why = (f"{rose}: frozen only falls ({moves}), and rises to the count found only in "
                   f"the pull request that flips {name} to shrink-only; set it to {was} and name "
                   "the pull request in column case")
        found.append((row_key, was, why))
    return found


def print_list(counts: dict[Key, Count], listed: Listed | None) -> None:
    """The rows for the list. A row keeps its `case` and its `frozen` (lowered to the count when
    that is lower); a row that is not listed has `frozen` 0, and so has to name its case. Without
    a list, every `frozen` is the count."""
    print("\t".join(LIST_HEADER))
    for key, found in counts.items():
        if listed is None:
            frozen, case = found.n, ""
        else:
            row = listed.rows.get(key, Row(0, 0, ""))
            frozen, case = min(row.frozen, found.n), row.case
        print("\t".join(key + (str(found.n), str(frozen), case)))


def annotate(path: Path, root: Path, message: str) -> None:
    """A GitHub annotation on the list, so that the change that removes a site sees it."""
    try:
        shown = path.resolve().relative_to(root).as_posix()
    except ValueError:
        shown = path.as_posix()
    text = message.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
    print(f"::warning file={shown}::STALE {text}")


def go_instead(family: Family) -> str:
    """What to do instead of a new site of `family`, for the UNEXPECTED lines."""
    return (f"go through the owner ({family.owner_text}): {family.advice}" if family.owners
            else f"no owner: {family.advice}")


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--root", type=Path, default=Path("."), help="repository root")
    parser.add_argument("--sites", type=Path, help=f"default: <root>/LOSAT/tests/{LIST_NAME}")
    parser.add_argument("--list", action="store_true", help="print every count as list rows")
    parser.add_argument("--strict", action="store_true", help="STALE (fewer sites) fails too")
    parser.add_argument("--base", metavar="COMMIT",
                        help="compare the list and the families' own data with their copies at "
                             "this commit (a pull request's base; it must be fetched)")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    root = args.root.resolve()
    sites_path = args.sites or root / "LOSAT" / "tests" / LIST_NAME
    try:
        list_rel = sites_path.resolve().relative_to(root).as_posix()
    except ValueError:
        list_rel = f"LOSAT/tests/{LIST_NAME}"
    base: BaseCommit | None = None
    base_list: BaseList | None = None
    notes: list[str] = []
    data_findings: list[tuple[str, str]] = []  # (family, finding) from a family's `compare`
    try:
        try:
            listed: Listed | None = load_listed(sites_path)
        except FileNotFoundError:
            if not args.list:
                raise
            listed = None  # no list yet: the first rows
        counts, used = count(root, exempt=listed.exempt if listed else None)
        if args.list:
            print_list(counts, listed)
            return 0
        assert listed is not None
        if args.base:
            base = BaseCommit(root, args.base)
            base.check()
            base_list = read_base(base, list_rel)
            if base_list is None:
                notes.append(f"{list_rel} is not at the base {base.sha} (this pull request adds "
                             "it): no row is compared with the base")
        policies = policies_with(listed, base_list)
        compared = frozenset(name for name in listed.policies
                             if base_list is not None and name in base_list.policies)
        # The families whose policy line goes from `reasons` at the base to `shrink-only` here.
        flips = frozenset(name for name in compared if base_list is not None
                          and base_list.policies[name] == "reasons"
                          and listed.policies[name] == "shrink-only")
        if base_list is not None:
            notes += [f"{name} has no {POLICY_MARK} line at the base {args.base} (this pull "
                      "request adds the family): its rows are not compared with the base"
                      for name in listed.policies if name not in compared]
        # The compared families that are shrink-only here or at the base: their sites per family
        # and key, and the matches each of their exemptions takes, may not rise above those in
        # the tree at the base, so that a row or an exemption left above what is found (STALE)
        # gives no room for a new site. No other family reads it.
        by_tree = [family for family in FAMILIES
                   if family.name in compared and policies[family.name] == "shrink-only"]
        base_sums: dict[tuple[str, str], int] = {}  # (family, key) -> the sites at the base
        used_then: dict[ExemptKey, int] = {}  # an exemption -> the matches it took at the base
        if base is not None and base_list is not None and by_tree:
            spare_then = {spare: n for spare, (n, _) in base_list.exempt.items()}
            counts_then, used_then = base.tree_counts(by_tree, spare_then)
            for (family_name, _, key), found in counts_then.items():
                base_sums[(family_name, key)] = base_sums.get((family_name, key), 0) + found.n
        if base is not None:
            for family in FAMILIES:
                if family.compare is not None:
                    findings, more = family.compare(root, base, policies[family.name])
                    data_findings += [(family.name, finding) for finding in findings]
                    notes += more
    except (OSError, ValueError) as error:
        print(f"owner-site ratchet error: {error}", file=sys.stderr)
        return 2
    name = sites_path.name
    at_base = f" at the base {args.base}"
    unexpected = stale = 0
    totals: tuple[dict[tuple[str, str], int], dict[tuple[str, str], int]] = (
        (frozen_totals(base_list.rows, compared), frozen_totals(listed.rows, compared))
        if base_list is not None else ({}, {}))
    for key, found in counts.items():
        family = FAMILY_BY_NAME[key[0]]
        row = listed.rows.get(key, Row(0, 0, ""))
        old = base_list.row(key) if base_list and key[0] in compared else None
        instead = go_instead(family)
        name_it = (f"name the pull request (`#<number>`) or branch at the start of the row's "
                   f"column case in {name} (then the NCBI reference, or why the site cannot go "
                   "through the owner)")
        if found.n > row.count:
            why = (f"a new site (above the row): {instead}; or, under policy reasons, raise the "
                   f"row and {name_it}")
        elif found.n > row.frozen and policies[key[0]] == "shrink-only":
            closed = "" if listed.policies[key[0]] == "shrink-only" else at_base
            why = (f"above the frozen {row.frozen}, and {key[0]} is shrink-only{closed} (its "
                   f"counts may only fall): {instead}")
            then, now = (totals[0].get(key[::2], 0), totals[1].get(key[::2], 0))
            if then > now:
                why += (f"; if the site moved here from another file, its frozen count moves "
                        f"with it (the {key[0]} {key[2]} total of frozen is {now}, {then}{at_base})"
                        f": lower the source row's frozen and raise this row's count and frozen "
                        f"to {found.n} by hand (--list does not move it)")
        elif found.n > row.frozen and not CASE_RE.match(row.case):
            with_case = ("a case that does not start with a pull request or branch (`#<number>` "
                         f"or `<prefix>/<name>`, a prefix of {scope_sites.BRANCHES})" if row.case
                         else "an empty case")
            why = f"above the frozen {row.frozen} with {with_case}: {name_it}, or {instead}"
        elif (found.n > row.frozen and old is not None and row.case == old.case
              and row.count - row.frozen > old.count - old.frozen):
            why = (f"{row.count - row.frozen} above the frozen {row.frozen}, "
                   f"{old.count - old.frozen} above it{at_base}, with the base's case (no case "
                   f"of its own): {name_it}, or {instead}")
        else:
            continue
        unexpected += 1
        print("UNEXPECTED\t" + "\t".join(key) + f"\tfound={found.n} listed={row.count}\t"
              f"{'; '.join(found.sites)}\t{why}; the new site is one of those listed")
    # The sites of a shrink-only family per key, summed over the files, against the base's tree.
    tree_sites: dict[tuple[str, str], list[str]] = {}
    for (family_name, _, key), found in counts.items():
        if any(family.name == family_name for family in by_tree):
            tree_sites.setdefault((family_name, key), []).extend(found.sites)
    for (family_name, key), sites in tree_sites.items():
        was = base_sums.get((family_name, key), 0)
        if len(sites) <= was:
            continue
        unexpected += 1
        closed_at = "" if listed.policies[family_name] == "shrink-only" else at_base
        print(f"UNEXPECTED\t{family_name}\t-\t{key}\tfound={len(sites)} base={was}\t"
              f"{'; '.join(sites)}\t{family_name} is shrink-only{closed_at} (its counts may only "
              f"fall), and its {key} sites, summed over the files, rose from {was} in the tree"
              f"{at_base} to {len(sites)} here (a row's count or frozen above the sites found "
              f"leaves no room for a new site): {go_instead(FAMILY_BY_NAME[family_name])}; the "
              "new site is one of those listed")
    # The matches an exemption of a shrink-only family takes, against the base's tree.
    for spare, n in used.items():
        then = base_list.key_at_base(spare) if base_list is not None else None
        was = used_then.get(then, 0) if then is not None else 0  # a renamed file's: its old path
        if n <= was or not any(family.name == spare[0] for family in by_tree):
            continue
        unexpected += 1
        closed_at = "" if listed.policies[spare[0]] == "shrink-only" else at_base
        print(f"UNEXPECTED\t{spare[0]}\t{spare[1]}\t{EXEMPT_MARK} `{spare[2]}`\tfound={n} "
              f"base={was}\t-\t{spare[0]} is shrink-only{closed_at} (its counts may only fall), "
              f"and this exemption took {n} matches here, {was} in the tree{at_base} (an "
              "exemption above the matches found leaves no room for a new one): the new match "
              f"is a new site: {go_instead(FAMILY_BY_NAME[spare[0]])}")
    if base_list is not None:
        for family_name in sorted(compared):
            if (base_list.policies[family_name] == "shrink-only"
                    and listed.policies[family_name] == "reasons"):
                unexpected += 1
                print(f"UNEXPECTED\t{family_name}\t{list_rel}\t{POLICY_MARK} reasons\t"
                      f"base=shrink-only\t-\t{family_name} is shrink-only{at_base}: a pull "
                      "request may not set it back to reasons (the next pull request could then "
                      f"raise its rows); keep `{POLICY_MARK}<TAB>{family_name}<TAB>shrink-only`")
        for key, was, why in frozen_rises(listed, base_list, compared, counts, flips):
            unexpected += 1
            found = counts.get(key)
            print("UNEXPECTED\t" + "\t".join(key) + f"\tfrozen={listed.rows[key].frozen} "
                  f"base={was}\t{'; '.join(found.sites) if found else '-'}\tfrozen rose above "
                  f"its {was}{at_base}{why}")
        for spare, n in listed.exempt.items():
            old_spare = base_list.spare(spare) if spare[0] in compared else None
            if spare[0] not in compared or n <= (old_spare[0] if old_spare else 0):
                continue
            if policies[spare[0]] == "shrink-only":
                why = (f"{spare[0]} is shrink-only: an exemption may not take more matches out "
                       "of the count than at the base; lower it or remove the line")
            elif old_spare is not None and listed.reasons[spare] == old_spare[1]:
                why = ("raised with the base's reason: say in its reason why the added matches "
                       "are not sites (and name the pull request)")
            else:
                continue
            unexpected += 1
            print(f"UNEXPECTED\t{spare[0]}\t{spare[1]}\t{EXEMPT_MARK} `{spare[2]}`\tlisted={n} "
                  f"base={old_spare[0] if old_spare else 0}\t-\t{why}")
    for family_name, finding in data_findings:
        unexpected += 1
        print(f"UNEXPECTED\t{family_name}\t{finding}")
    for key, row in listed.rows.items():
        found = counts.get(key)
        n = found.n if found else 0
        if n < row.count:
            stale += 1
            where = found.sites[0] if found else "-"
            action = f"lower the row to {n}" if n else "remove the row"
            print("STALE\t" + "\t".join(key) + f"\tfound={n} listed={row.count}\t{where}\t"
                  f"fewer sites than listed: {action} in {name} (fewer is welcome); it fails "
                  "only with --strict")
            annotate(sites_path, root, f"{' '.join(key)}: {n} of {row.count} sites left: {action}")
    for (family_name, rel, detail), allowed in listed.exempt.items():
        n = used.get((family_name, rel, detail), 0)
        if n < allowed:
            stale += 1
            action = f"lower its count to {n}" if n else "remove the line"
            print(f"STALE\t{family_name}\t{rel}\t{EXEMPT_MARK} `{detail}`\tfound={n} "
                  f"listed={allowed}\t-\tfewer sites than the exemption takes: {action} in "
                  f"{name} (fewer is welcome); it fails only with --strict")
            annotate(sites_path, root, f"{family_name} {rel} {EXEMPT_MARK} `{detail}`: {n} of "
                                       f"{allowed} exempted sites left: {action}")
    for note in notes:
        print(f"NOTE\t{note}")
    total = sum(found.n for found in counts.values())
    print(f"owner-site ratchet\trows={len(counts)}\tlisted={len(listed.rows)}\tsites={total}\t"
          f"exempt={sum(used.values())}\tunexpected={unexpected}\t"
          f"stale={stale}{' (strict)' if args.strict else ''}\tbase={args.base or '-'}")
    return 1 if unexpected or (stale and args.strict) else 0


if __name__ == "__main__":
    raise SystemExit(main())
