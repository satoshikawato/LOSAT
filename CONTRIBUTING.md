# Contributing to LOSAT

Thank you for your interest in LOSAT. LOSAT is a maintainer-led open-source project providing a lightweight, pure-Rust reimplementation of NCBI BLAST+ local sequence alignment with bit-perfect parity.

Use, inspection, reproducible bug reports, minimal edge-case test sequences, research workflows, performance benchmarks, and focused documentation corrections are welcome.

The maintainer retains final authority over product behavior, architecture, algorithmic scope, compatibility policy, and releases. Bug reports with minimal reproducible FASTA inputs and small documentation corrections may be opened directly. Anything larger must begin with an issue and wait for explicit maintainer confirmation on the intended behavior and whether a pull request is the appropriate next step.

External pull requests are optional proposals, not the project's default development path or an entitlement to merge. An accepted idea may be revised, split, independently implemented, or adopted without merging the submitted patch. Contributing does not imply roadmap priority, repository access, a merge, or maintainer status.

---

## Governance and Decision Rights

User reports and scientific feedback inform the project, but LOSAT is not governed by contributor voting or consensus. The maintainer decides:

- whether a feature or use case belongs within LOSAT's scope;
- authoritative search, scoring, and output behavior;
- public CLI options, argument parsing, and output formatting contracts;
- internal architecture, data structures, and dependency changes;
- performance optimization strategies;
- release contents, milestones, and timing; and
- whether a proposed change is sufficiently maintainable, tested, and aligned with project goals to merge.

A technically functioning pull request may still be declined if it would introduce:

- any deviation from NCBI BLAST+ algorithm ground truth;
- heuristic approximations or non-NCBI candidate pruning;
- an external runtime dependency or fallback to NCBI binaries;
- unnecessary complexity or excessive maintenance overhead;
- parallel implementation paths, or options whose output has not been compared with NCBI BLAST+; or
- scope drift (e.g., features that NCBI BLAST+ does not have, unsupported programs).

---

## Core Technical Requirements

All contributions that touch alignment or search code must strictly satisfy these non-negotiable principles:

### 1. NCBI BLAST+ Source as the Ground Truth
- The authoritative reference for all algorithmic behavior is the official NCBI BLAST C/C++ source code (`ncbi-blast`).
- We do not speculate, approximate, or introduce heuristics that NCBI does not use. Every ported algorithm must faithfully follow NCBI's exact logic, scoring, and statistics.
- Code modifications affecting search or scoring behavior must cite the corresponding NCBI C/C++ source (file path and line numbers in the pinned tree, NCBI BLAST+ 2.17.0 at commit `598d8ae6`) immediately above the Rust code, without copying the source text into the comment (`scripts/ncbi_ref.py <file>[:<line>]` prints the cited lines):
  ```rust
  // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:993-1001
  ```

### 2. Standalone Pure-Rust Implementation
- LOSAT is a pure-Rust application. It must never embed, link, or invoke external NCBI BLAST+ binaries or C/C++ shared libraries at runtime or build time.
- Official NCBI BLAST+ executables (2.17.0) are used strictly as an **external validation oracle** during parity testing and benchmarks.
- Unsupported options must fail fast with an explicit error message rather than degrading silently or delegating to external tools.

### 3. Bit-Perfect Output Parity
- Alignment boundaries, coordinates, raw scores, bit scores, E-values, and tabular output (`-outfmt 6` and `-outfmt 7`) must match NCBI BLAST+ exactly.
- *Approved Project Exception*: In TBLASTX and TBLASTN searches against a local `-subject`, LOSAT applies `-db_gencode` to the subject for every non-standard genetic code (NCBI BLAST+ uses the standard code in local `-subject` mode); TBLASTN also accepts code 32. All other scoring, statistical calculations, and alignment logic strictly adhere to NCBI. `AGENTS.md` (requirement 3) lists this and the other approved exceptions.

---

## Before You Start

- **Search Existing Discussions**: Check [open and closed issues](https://github.com/satoshikawato/LOSAT/issues) and [pull requests](https://github.com/satoshikawato/LOSAT/pulls) before submitting.
- **Discuss Non-Trivial Changes First**: Open an issue to discuss proposed features, algorithmic changes, or refactoring before writing code. Do not invest time in large implementations without maintainer agreement.
- **Unsolicited Broad Changes**: Large uncoordinated pull requests, broad refactors, non-NCBI feature additions, or AI-generated bulk rewrites may be closed without line-by-line review.

---

## Reporting a Bug or Parity Discrepancy

When reporting an issue or output discrepancy against NCBI BLAST+, please provide:

1. **Exact command lines** used for both `LOSAT` and the matching NCBI BLAST+ program (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`, `rpsbproc`, `makeblastdb` or `blastdbcmd`).
2. **Minimal reproducible FASTA inputs** (synthetic or non-sensitive sequences).
3. **Exact diff of outputs**, highlighting discrepancies in coordinates, scores, or E-values.
4. **Environment details**: OS, architecture, LOSAT version/commit, and NCBI BLAST+ version.

Do not upload confidential, restricted, or proprietary genomic data. Minimal synthetic excerpts that reproduce the failure are preferred.

---

## Development Checks

Before submitting changes, ensure the codebase builds cleanly, passes all lints, and formats properly:

```bash
cd LOSAT
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo build --release
```

`--all-features` also turns on `blastx-worker-probe`, a diagnostic that writes a line to the file that
`LOSAT_BLASTX_WORKER_LOG` names for each start and end of a search thread and of a subject of a BLASTX
search. The tests do not need the variable; without it nothing is recorded.

For manual and documentation changes:

Every page in `docs/manual/src/SUMMARY.md` must start on line 1 with `<!-- description: ... -->` (its text for search results: 70 to 160 characters, unique to that page). After `mdbook build docs/manual`, run `finish_manual.py` to check those descriptions and finish the built site:

```bash
python3 -m unittest tests/test_check_manual_links.py tests/test_finish_manual.py
python3 scripts/check_manual_links.py docs/manual/src --repo-root . \
  --repo-readme README.md --repo-readme benchmarks/README.md \
  --repo-readme benchmarks/v0.2.0/README.md --repo-readme docs/release/v0.2.0.md \
  --repo-readme packaging/bioconda/README.md \
  --package-readme LOSAT/README.md --package-readme python/README.md \
  --package-readme packaging/pypi/README.md --package-readme web/packages/losat/README.md \
  --check-figure-sync
mdbook build docs/manual
python3 scripts/finish_manual.py docs/manual/src docs/manual/book --site-url https://satoshikawato.github.io/LOSAT/
```

For packaging changes:

```bash
cd LOSAT
cargo package --list
cargo publish --dry-run --locked \
  --config 'build.target-dir="/tmp/losat-cargo-publish-target"'
```

For changes to the library API (`LOSAT/src/api` and the types it re-exports, except `FastaRecord`, which
rustdoc does not show yet: library plan §14): the CI job `public api`
compares the public API of `losat::api` with the reviewed listing `LOSAT/tests/public_api.txt`. After a
deliberate change, update the listing and commit it with the change; when the job fails it also uploads
the new listing as the artifact `public-api`. The script names the pinned tool and toolchain, and does not
install them:

```bash
rustup toolchain install --no-self-update --profile minimal nightly-2026-05-24
cargo install --locked cargo-public-api@0.52.0
python3 LOSAT/tests/check_public_api.py update
```

A line of the listing that changes or goes, and that the version published on crates.io has (the listing
at its tag, `git show v<version>:LOSAT/tests/public_api.txt`), is a break unless you show that callers
still compile: keep the published item beside the new one. So is a removed Cargo feature, which the
listing does not show, and a new variant of an enum without `#[non_exhaustive]`, which it shows as an
added line only. A break needs the next 0.x version, which the maintainer decides. The CI job
`semver checks (report)` (cargo-semver-checks) lists the breaks it sees against the pull request's base
commit, and fails nothing.

---

## Parity Evidence & Testing

Any behavioral change to search, scoring, or filtering algorithms must be compared with the output of official NCBI BLAST+ (2.17.0):

1. **Run Comparison Suite**:
   ```bash
   cd LOSAT/tests
   ./run_comparison.sh
   ```
2. **Record Evidence**:
   - NCBI BLAST+ version used as oracle.
   - Exact LOSAT commit SHA.
   - Command lines, query/subject FASTA inputs, and parameter flags.
   - The output diffs between LOSAT and NCBI BLAST+, covering coordinates, bit scores, and E-values.

---

## Repository Hygiene

- Do not commit generated comparison output, trace files, temporary test outputs, or Python cache files unless deliberately adding documented canonical fixtures.
- Keep the git working tree clean of build targets, database index files, or local scratch scripts.

---

## Pull Request Checklist

Before opening a PR, please check:
- [ ] An issue was opened and approved by the maintainer for non-trivial changes.
- [ ] Relevant NCBI C/C++ source citations are included in code comments for all ported algorithms.
- [ ] No runtime, build, or fallback code invokes external NCBI binaries or libraries.
- [ ] `cargo fmt --check` and `cargo clippy --all-targets --all-features -- -D warnings` pass. The lint levels of every target are in the `[lints]` table of `LOSAT/Cargo.toml`. New code allows a lint there only with a reason, or with `#[expect(lint, reason = "...")]` on a single item that keeps a lint's shape on purpose; older item-level `#[allow]` attributes remain. No file may silence every warning with `#![allow(warnings ...)]` (`LOSAT/tests/check_lint_allow_ratchet.py` in `rust lint`).
- [ ] A program under `LOSAT/src/algorithm/` uses only the programs below it in the layering `common < blastn < tblastx < blastp < tblastn < blastx` (`common` uses none), and every reference between two programs has a row in `LOSAT/tests/program_edges.tsv`. Rows are added only by review, for an edge down the layering; remove a row when its edge goes (fewer edges are welcome) (`LOSAT/tests/check_program_edges.py` in `rust lint`).
- [ ] No top-level module of `LOSAT/src/` starts to name another that `dev` has, in code or in tests (a module that `lib.rs` declares under `#[cfg(test)]`, such as `lib_child_support`, or `#[cfg(losat_fuzz)]` may name any, and tests may name it): `LOSAT/tests/module_edges.tsv` lists the edges there are. Delete a row when its edge goes. A row may be added only for a module that the same pull request adds (so list all of its edges there, not in a later pull request) or that takes over a module it removes (`LOSAT/tests/check_module_edges.py` in `rust lint`).
- [ ] No function of `LOSAT/src` is over 1,000 lines or its cap (`LOSAT/tests/function_size_limit.rs`), and the pull request lengthens none to less than 20 lines below that bound and adds none there (one that is moved or renamed may stay as long as it is: a function that is new in its file passes when `LOSAT/src` has no more functions of its length or longer that are less than 20 lines below their bounds than before, both counted with the caps of the pull request; one that takes the name of a shorter function that goes away in its file is compared with that one): pull requests are not tested together before they merge, so each leaves room for the others. A cap that is raised, lowered or added is set 20 lines above the function's length. `python3 -I LOSAT/tests/check_function_size.py --root . --base "$(git merge-base HEAD origin/dev)"` checks both in seconds (`rust lint` runs it on pull requests into `dev`). Move code into a function of its own to pass it.
- [ ] Parity comparison tests confirm bit-identical output with NCBI BLAST+ on affected profiles.

---

## Branches and auto-merge

- `dev` is the integration branch. Work branches start from `origin/dev` and their pull requests target `dev`.
- `dev` goes to `main` once a week, in one pull request from a branch `promote/<date>` at a `dev` commit (a promotion with no change of its own). From the promotion of v0.2.0 on, a session of the release line opens it on Tuesday (JST):
  1. Pick the newest `dev` commit that has every change of `main` (`python3 scripts/check_main_in_dev.py --dev <sha> --max-hours 0`) and whose `ci.yml` run passed: the run that Dev head (`.github/workflows/dev-head.yml`) started, or a push run. Do not promote a commit whose run failed or is still running. The release `web-engine` must hold the web engine of that commit before the merge, or https://losat.app is not published; if it is missing, start its build on `promote/<date>` after step 2 ([web/deploy/README.md](web/deploy/README.md), "Before a merge into `main`").
  2. `git push origin <sha>:refs/heads/promote/<YYYY-MM-DD>` and `gh pr create --draft --base main --head promote/<YYYY-MM-DD>`. The body lists the pull requests merged into `dev` since the last promotion (`git log --first-parent --merges <last promotion>..<sha>`).
  3. The repository owner marks it ready. `platform checks result` runs the pull-request set (every `outputs (<id>)` job, the compare job and every `cargo test (<id>)` job), and auto-merge merges the pull request when it and the other required checks pass, unless the pull request changes `.github/` or has 3,000 or more changed files, in which case a maintainer merges it or dispatches Auto-merge on `main`.
  4. The push to `main` runs the full set of platform checks (five platforms) when the engine, the Cargo files or the workflow changed, as they do in a promotion. With the weekly run (Sunday 19:23 UTC) these are the two full-set runs that the switch lifetime rule counts (`AGENTS.md`, "Lifetime").
- Between promotions a change reaches `main` only as described in "Changes that go to `main` first" below.
- Each promotion is followed by one graduation round (Owner, 2026-12-31). Once the two full-set runs have ended, the same session runs `python3 scripts/graduation_round.py`, which lists the switches that are due (`AGENTS.md`, "Lifetime"), and does the round or hands the list to the line of work that does it: small pull requests into `dev`, by program and file. The release of v0.3.0 does not wait for a round (Owner, 2026-12-31).
- Pull requests of this repository get auto-merge (merge commit) when they are opened as ready or marked ready for review (`.github/workflows/auto-merge.yml`), except Dependabot's pull requests into `main` (its security updates), which the repository owner merges or closes (Owner, 2026-12-05), and pull requests that change `.github/` or have 3,000 or more changed files (a maintainer merges them or dispatches Auto-merge on `main`). A pull request opened or marked ready with a merge conflict starts no run of that workflow: once the conflict is resolved, turn auto-merge on with `gh pr merge --auto --merge <number>`.
- A pull request into `dev` merges when `rust`, `fast output regressions` and `web result` pass. The pull request into `main` merges when those and `platform checks result` pass (the rulesets are set by the repository owner).
- `rust` (`.github/workflows/ci.yml`) passes when its jobs do: `rust lint` (the Python checks, `cargo deny` with `deny.toml` for licences, sources and bans, `cargo fmt --check`, `cargo clippy`), `public api` (above), `cargo test (build lib)` and `cargo test (build rest)`, which build the test binaries in two parts on two runners (`cargo nextest archive`: the unit tests; the integration tests with `losat` and the examples) and run the doc tests, and `cargo test (lib 1/2)` to `cargo test (rest 4/4)`, which run `cargo test --all-features` from those archives in six shards on six runners (`--partition count:k/n`). On a pull request that changes `.github/` it also needs `review record` (below) and the CodeQL scan of the workflows. A run started by hand on a branch other than `dev` and `main` reports `rust (workflow_dispatch)`, which the rulesets do not take: the pull request's own run decides. CI builds the test profile as `LOSAT/Cargo.toml` has it: opt-level 1, no line tables, debug assertions and overflow checks on.
- On a pull request, unless it goes into `main`, the long jobs of `ci.yml` and `web.yml` can stand as `pending` (waiting for another job): at most five of each long job run at once for pull requests (the comment above `jobs` in `.github/workflows/ci.yml`). They start by themselves; a new push gives up the place.
- On a pull request, the job `scope` leaves out what the changed files cannot affect (`LOSAT/tests/ci_scope.py`): documents (`*.md`, `docs/` other than `docs/evidence/`, `changelog.d/`) and `web/` need no cargo job, except that the unit tests (`lib`) run for the files they read (`docs/manual/src/refusals.md`, `docs/agents/diagnostics.md`, `web/app/src/`, `web/packages/`, `web/adapter/src/`), and `cargo clippy`, `cargo deny` and `public api` for `web/adapter/`. The Python checks of `rust lint` always run. Any other file, one that the script does not list included, runs every job, as does every run on `dev` and `main`. A new Rust test that reads a file under `docs/` or `web/` may need a line there; `test_ci_scope.py` says so.
- `rust` runs the tests with the performance switches as they are by default (`LOSAT/src/utils/xswitch.rs`); a switch's own tests compare it with `LOSAT_X_<NAME>=0`. `fast output regressions` (`.github/workflows/ci.yml`) records which side each conditional switch took (`LOSAT_X_REACH`), and `LOSAT/tests/switch_reach_check.py` fails the pull request when a side that `LOSAT/tests/switch_reach_expected.tsv` requires was not reached.
- On a pull request into `main`, `platform checks result` (`.github/workflows/platform-checks.yml`) covers the outputs of the platform-check cases (the list is `LOSAT/tests/platform_check_cases.json`) at 1 and 4 threads on Linux x64, Linux arm64, Windows x64 and macOS arm64, and `cargo test --all-features` on Linux arm64 and Windows x64. Its platform jobs run only when the engine (`LOSAT/src/**`), the Cargo files, `LOSAT/build.rs`, `LOSAT/build/**`, `LOSAT/.cargo/**`, `rust-toolchain.toml` or the workflow's own files changed, and not on a draft or on a pull request into `dev` (a draft runs them when it is marked ready for review). macOS x64 and the macOS `cargo test` jobs run on each push to `main` (one run at a time) and weekly.
- Once the pull request into `main` is ready and its checks run, push to it only to resolve a merge conflict or to fix a failed check: each push cancels its Platform checks run and queues it again behind the other pull requests. Neither `dev` nor `main` requires the branch to be up to date, so merging the base into a branch without conflicts is not needed.
- A pull request that changes `.github/` needs the record of its review in its description, a line of this form (Owner, 2026-12-26):

  ```text
  Review record: <full SHA of the reviewed commit>, 0 open findings
  ```

  Write it after a review by someone other than the author of the change (another person, or an agent that did not write it) has no finding left open; the last such line counts. Without it, or with open findings, the job `review record` fails, and with it `rust`, also on a draft (`LOSAT/tests/check_review_record.py`). The description is read when the job runs: once the run has ended, `gh run rerun <run> --failed` repeats that job and `rust` without the tests that passed. Pushes that leave the pull request's change of `.github/` as it was reviewed keep the record, merges of the base branch included, as long as the reviewed commit stays in the branch (a rebase takes it out); another change of `.github/` needs a review of the new commit and a new line. Dependabot's pull requests with only its own commits need no record, and a promotion needs one only for files under `.github/` that differ from those of `dev`. The job shows that a review was recorded, not how good it was.
- Draft pull requests are not merged; mark one ready to turn auto-merge on, except for a pull request that changes `.github/` or has 3,000 or more changed files (a maintainer merges it or dispatches Auto-merge on `main`).
- Turn it off for one pull request with "Disable auto-merge" on its page.
- A push that changes the pull request's files under `.github/` after auto-merge was turned on turns it off (`.github/workflows/auto-merge-recheck.yml`; Owner, 2026-12-21): a maintainer reviews the change and turns it on again. Other pushes leave it on, also on a pull request that changes `.github/`.

### Changes that go to `main` first

`dev` is to have every change of `main`, apart from the last day's, in its history, so that a promotion has nothing to resolve.

- These changes go to `main` before the promotion, each in one pull request; everything else waits for it:
  - a change that the repository owner names for `main`;
  - the texts and figures of a release, and after its tag a fix that changes `.github/` only (`RELEASE.md`, "Release checklist" and "Publish");
  - a security update by Dependabot.
- The branch starts from `origin/main`, with `--base main`:
  - a change that `dev` does not have gets no second pull request into `dev`;
  - a change that `dev` already has is carried over with `(port of #<n>)` in the title. Open it as a draft as soon as the change is meant for `main`: the open pull request is the reminder. While `main` is frozen for a release (`RELEASE.md`, "Publish"), no port is merged.
- Whoever made the pull request marks it ready, and auto-merge merges it; one that changes `.github/` waits for a maintainer, as does Dependabot's.
- Within a day of the merge, whoever made the pull request merges `main` into `dev` (for Dependabot's, or when its maker works no longer, the release line does): a branch from `origin/dev`, `git merge --no-ff --no-commit origin/main`, the commit, and a pull request into `dev`. One such merge covers every change that `main` got until then.
  - For a port, `dev`'s side is the right one, also in files that merge without a conflict: read `git diff origin/dev` before the commit.
  - A change that `dev` must not have is merged all the same and undone in that merge.
  - A decision fragment that came with a pull request into `main` keeps its name and content (`LOSAT/tests/check_decision_fragments.py --main`).
  - When the merge changes `.github/`, a maintainer merges it, so mark it ready the same day.
  - A cherry-pick or a squash does not do: the histories stay apart and the next merge meets the same conflicts again.
- A promotion of a commit that has every change of `main` needs no such merge: its commit on `main` has the files of that `dev` commit.
- `.github/workflows/main-release-state.yml` runs `scripts/check_main_in_dev.py` every day, which fails while `main` holds a change for more than 24 hours that `dev` does not have, and names its pull request.
