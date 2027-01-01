---
name: losat-ship-pr
description: Open, watch, and finish a LOSAT pull request - the base and head branches of each track, the body, the staged-size check, which CI runs, one watcher per session, reading failing logs, and when a session may merge. Use when a branch is ready for a pull request, while its CI runs, and when it merges.
---

# Ship a LOSAT pull request

This skill covers the procedure; the session instruction decides when a PR is due and what it
contains.

## Branches

`dev` is the integration branch (Owner, 2026-10-17, as in gbdraw). Work pull requests target
`dev`, run the fast checks and merge there; `dev` goes to `main` in one pull request.

- Work: a branch from `origin/dev` (`fix/`, `feature/`, `perf/`, `docs/`, `audit/`, `ci/`) with a
  PR to `dev`.
- LOSAT Web campaign: the engine branch `feature/losat-web-gui` goes to `dev` when an
  instruction asks for "`main` への PR"; the app branch `feature/losat-web-gui-app` is merged
  into `feature/losat-web-gui` at the end of each app session (README rule 1), not into `dev`.
- Promotion: once a week (`CONTRIBUTING.md`, "Branches and auto-merge": the release line opens it)
  or when the Owner asks, a branch `promote/<date>` at the `dev` commit to promote, which has
  every change of `main` (`python3 scripts/check_main_in_dev.py --dev <sha> --max-hours 0`), and one
  PR from it to `main`. It contains no change of its own (not `dev` itself as the head: each merge
  into `dev` would restart its Platform checks); they run on it once for the batch, and auto-merge
  merges it when they pass (when it changes `.github/` or 3,000 or more files, see Merge below).
- Before the promotion, only these go to `main`: a change that the Owner names for it, the texts and
  figures of a release, a `.github/`-only fix after its tag, and Dependabot's security updates. One
  PR into `main` from a branch at `origin/main` (a change that `dev` has: a port, `(port of #<n>)` in
  the title; none while `main` is frozen for a release), no second PR with the same change into
  `dev`. Mark it ready yourself (a PR that changes `.github/` waits for the Owner), and within a day
  open a PR that merges `origin/main` into `dev` (`CONTRIBUTING.md`, "Changes that go to `main`
  first"; `scripts/check_main_in_dev.py`).

## Before opening

1. Run the full tier of skill `losat-gates` for what the branch touches, and record it in the gate
   record.
2. Check staged and committed sizes: no file over about 1 MB without the Owner's consent (skill
   `losat-worktree`); `git diff --stat origin/dev...HEAD | tail -1` for the size of the PR.
3. Write the body to a file in `$TASK_DIR`: what changed and why, the stages and DW decisions it
   covers, the gate record paths and results, the evidence hashes, the residuals, and
   Owner-delegated choices. Then `gh pr create --base dev --head <branch> --body-file <file>`.
4. Open the PR as a draft (`--draft`) while its content may still change: marking it ready turns
   on auto-merge into `dev` (not for a PR that changes `.github/` or 3,000 or more files:
   `auto-merge.yml` leaves that one to a maintainer, who merges it or dispatches Auto-merge).

## A switch that joins the strict set

A new speed-up joins the strict set in the PR that implements it (Owner, 2026-10-17): it is on by
default from its first merge, with no opt-in PR followed by a second default-set PR (that ran CI
twice per improvement).

- Before the PR: the gates of the default path (output identical to NCBI, full tier of skill
  `losat-gates`) and timings on the conditions the work measures, switch on and off in the same
  run. The body says it lands on by default and gives that evidence.
- A loss on a measured condition (time, or max RSS above NCBI or the previous default where the
  work holds RSS): the rule that turns it on only where it wins goes into the same PR when one is
  known. Without such a rule the speed-up still lands, opt-in (not in the strict set), with the
  conditions where it wins and loses in its diagnostics entry; its default is decided later,
  bundled with the work's next default PR (Owner, 2026-10-17: a speed-up that cannot be on by
  default is still adopted). A no-go is for a change that wins nowhere or is inexact.
- `LOSAT_X_<NAME>=0` turns it off. Shadow and diagnostic switches stay opt-in.
- Put its name in sorted order into `STRICT_SET` (`LOSAT/src/utils/xswitch.rs`) and its `export`
  line in sorted order into the block in `docs/agents/diagnostics.md` ("Performance switches"; the
  unit test `the_documented_block_lists_the_strict_set` compares them).
- Say since when and on what evidence in the switch's own entry in `diagnostics.md` and in the
  PR's own changelog file `changelog.d/<branch, "/" as "-">.md` (`changelog.d/README.md`; do not
  edit `CHANGELOG.md`: every line added under `[Unreleased]` lands right below the heading, so any
  two such PRs conflicted there). Write no count of the set, and add nothing at the end of a shared
  list or paragraph. Then two such PRs touch different lines, and one merging does not make the
  other `DIRTY` (the `dev` ruleset does not require an up-to-date branch); only two names next to
  each other in `STRICT_SET` and the `export` block still meet, and merging `origin/dev` keeps both.

## Decision records

As with the changelog, a PR that adds to a decision record writes its own file next to the record:
a Product Decision's entry or exception into `docs/product_decisions/<record>.d/<PR number>.md`, a
row of `OWNER_DECISIONS.md`, `LINE_IDS.md` or `SWITCH_APPROVALS.md` into
`docs/decisions/<registry>.d/<PR number>.md` (`docs/product_decisions/README.md`,
`docs/decisions/README.md`). Open the draft PR first and name the file with its number; a new
exception is `exception #<PR number>,` and is cited by that number from the first commit, so no
merge renumbers it. The main files take no new entry or row: CI's check `decision-fragments` (a row of `LOSAT/tests/run_checks.py`,
`LOSAT/tests/check_decision_fragments.py`) fails a PR that adds one, or that adds a fragment named
for another PR. Run it before the push as CI does,
`python3 -I LOSAT/tests/check_decision_fragments.py --root . --base "$(git merge-base HEAD origin/dev)" --pr <PR number>`;
without `--base` it checks only the fragments' names and form.

## Review record of a change of `.github/`

A PR that changes `.github/` needs this line in its body (Owner, 2026-12-26), or `review record` and
with it `rust` fails, on a draft too. Two exceptions: Dependabot's PRs with only its own commits,
and a promotion whose files under `.github/` are those of `dev`.

```text
Review record: <full SHA of the reviewed commit>, 0 open findings
```

1. Have the change reviewed by an agent that did not write it, and fix every finding. A fix gets a
   review too: the record names the last commit that was reviewed.
2. Put the line into the body (`gh pr edit <n> --body-file <file>`), outside comments and code blocks.
   Never write it before the review has ended, or for a commit that was not reviewed.
3. When the `CI` run of the head has ended, `gh run rerun <run id> --failed` repeats `review record`
   and `rust` only. Then hand the PR to the Owner.

A push that leaves the PR's change of `.github/` as it was reviewed keeps the record (other files, a
merge of `origin/dev` that touches none of the PR's `.github/` files), as long as the reviewed commit
stays in the branch (no rebase). Any other needs a review and a new line; the last line counts. The
rules are in `LOSAT/tests/check_review_record.py`; it can be run from a branch:
`python3 -I LOSAT/tests/check_review_record.py --repo satoshikawato/LOSAT --pr <n>`.

## Watch CI

- `ci.yml` (`rust`, `fast output regressions`) runs on every PR; `web.yml` runs its jobs on a PR that is
  ready for review (a draft's run skips them and reports `web result (draft)`, which no ruleset takes;
  marking the PR ready starts the whole set on its head) when a changed path matches the `pattern` of
  its `changes` job (`web/**`, the engine's sources and build inputs, and the Web tests' inputs; its
  `adapter` job also on `LOSAT/tests/**`). `rust` takes 10-12 minutes (it waits for `rust lint`, `cargo test (build lib)`, `cargo test (build rest)` and the six shards
  `cargo test (lib k/2)` and `cargo test (rest k/4)`), `web result` about 42 (2026-12-29/30), `fast output regressions`
  up to about 13 with all programs, the others less. To run the Web jobs on a draft or on a
  branch without a PR: `gh workflow run web.yml --ref <branch>` (the branch must
  contain dev of 2026-11-12 or later, whose web.yml has that trigger). A PR into
  `dev` needs these (`rust`, `fast output regressions`, `web result`) and merges by auto-merge.
  `fast output regressions` also requires that the default run reaches the sides of the
  conditional switches that `switch_reach_expected.tsv` requires.
- `platform-checks.yml` (`platform checks result`) runs its platform jobs only on a PR into `main`
  (the promotion PR), when `LOSAT/src/**`, `LOSAT/Cargo.*`, `LOSAT/build.rs`, `LOSAT/build/**`,
  `LOSAT/.cargo/**`, `rust-toolchain.toml` or its own files changed and the PR is not a draft:
  outputs on Linux x64, Linux arm64, Windows x64 and macOS arm64 and `cargo test` on Linux arm64 and
  Windows. Expect 1-2 hours, most of it the one macOS job waiting for a runner (GitHub runs five
  macOS jobs at a time for the whole account; the full five-platform set runs on `main` and weekly).
  On a PR into `dev` it passes without jobs.
- A PR into `dev` that another merge made `DIRTY` merges `origin/dev`, runs its gates again and
  pushes (no force); its checks take minutes, so several PRs of one program may be ready at once.
  Do not merge `origin/dev` into a PR that has no conflict.
- The promotion PR: do not push to it unless it is `DIRTY` or a check failed. A push cancels its
  Platform checks run and queues it again behind every other PR (2026-10-16: eight cancelled runs
  cost 41 hours of queue). Fix a failure through a work PR into `dev`, then merge `origin/dev`
  into the promotion branch once.
- Run one watcher per session, not one per agent:
  `python3 .claude/skills/losat-ship-pr/scripts/watch_prs.py --prs <n>` under Monitor or in the
  background, and act on its event lines (merged, closed, conflict, failed, cancelled, green).
  For long runs (nightly, dispatch workflows) check back at most every 30 minutes.
- Before acting on an event (merge, update, report done), re-read the PR:
  `gh pr view <n> --json state,mergeStateStatus,statusCheckRollup`. The Owner or another session
  may have merged or changed it.
- Read only failing logs, into a file: `gh run view <id> --log-failed > "$TASK_DIR/logs/<id>.log"`,
  and quote the failing lines. A run whose jobs passed but that ended `cancelled` is recovered
  with `gh run rerun <id> --failed`.

## Merge

- A PR into `dev` merges by auto-merge when its checks pass (`auto-merge.yml` turns it on when the
  PR is opened as ready or marked ready; not for a PR that changes `.github/` or 3,000 or more
  files, which a maintainer merges or dispatches Auto-merge for). A session merges by hand only
  when its instruction says so, with CI green: `gh pr merge <n> --merge --match-head-commit <full sha>`.
- A push that changes the PR's files under `.github/` turns auto-merge off
  (`auto-merge-recheck.yml`). Only the Owner turns it on again: ask, and do not arm it yourself.
- The promotion PR (`promote/<date>` to `main`) is opened as a draft, and the Owner marks it ready;
  it merges by auto-merge unless the Owner turns that off (when it changes `.github/` or 3,000 or
  more files, a maintainer merges it or dispatches Auto-merge).
- A PR that changes agent instructions, skills, settings or `AGENTS.md` waits for the Owner's merge.
  So does one whose entry in `docs/product_decisions/` decides what the Owner has not decided: a
  non-identical mode, a speed switch under a rule, a change of an Owner's decision on a named case
  that the records on dev do not mark as superseded, or a bug of NCBI's that the reviewer doubts.
  An entry that records what is decided, or a proven bug of NCBI's (`AGENTS.md` rule 3), merges by
  auto-merge.

## After the merge

Record the merge commit in the gate record and `STATE.md` (skill `losat-campaign`); clean up
task worktrees (skill `losat-worktree`).
