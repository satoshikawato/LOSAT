# Release Procedure

> **The next release (v0.3.0 on) starts at the [release checklist](#release-checklist)**; its
> tests are in the [v0.3.0 release test plan](docs/release/v0.3.0_certification_plan.md). The
> scope, platforms and order of v0.2.0 are in [docs/release/v0.2.0.md](docs/release/v0.2.0.md) and
> the [v0.2.0 release test plan](docs/release/v0.2.0_certification_plan.md). The v0.1.0 gate and
> tag instructions below are a historical reference only.

This file is the short entry point for publishing LOSAT releases. Historical v0.1.0 gate references:

- [docs/archive/v0.1.0_release_readiness_plan.md](docs/archive/v0.1.0_release_readiness_plan.md)
- [docs/release/v0.1.0.md](docs/release/v0.1.0.md)
- [docs/archive/v0.1.0_scope.md](docs/archive/v0.1.0_scope.md)
- [BLASTN v0.1.0 certification](docs/release/blastn_v0.1.0_certification.md)
- [BLASTP v0.1.0 certification](docs/release/blastp_v0.1.0_certification.md)
- [TBLASTX v0.1.0 certification](docs/release/tblastx_v0.1.0_certification.md)

## CHANGELOG entries

Pull requests leave their entries in [`changelog.d/`](changelog.d/README.md), one file each, not in
`CHANGELOG.md`. For a release, run `python3 scripts/changelog_fragments.py collect <version>` (it
moves the entries, newest first, into the release's list of changes
`docs/release/<version>-changes.md`, adds the section `## [<version>] - <date>` below
`## [Unreleased]` in `CHANGELOG.md` with the line that links that list, and deletes the files),
write the release's summary above that line, and commit the changes.

## Release checklist

For every release from v0.3.0 on. The release's own test plan says which checks its candidate needs;
these are the steps around them.

1. In `dev`, before the promotion: the new version in the files that carry it (the table's rows
   "step 1"), with the release's contract `docs/release/vX.Y.Z_rc_contract.json` (a copy of the
   last one with an empty lineage; `LOSAT/tests/test_prepare_release_candidate.py` fails without
   it). `LOSAT/Cargo.toml` and `LOSAT/Cargo.lock` are runtime inputs, which stay as they are from
   the promotion to the tag. So do these texts, which tests read or the archives hold; they are
   final here: `docs/manual/src/refusals.md` (it names the version), `docs/agents/`,
   `docs/product_decisions/`, `docs/evidence/` (but for the release's own folder), `packaging/bioconda/`,
   `LICENSE` and `THIRD_PARTY_NOTICES`.
2. Promote `dev` to `main` (`CONTRIBUTING.md`, "Branches and auto-merge") and keep `main` frozen until
   the tag ("Publish" below).
3. Before the tag, in `dev` before step 2 or after it by a pull request into `main` that changes
   nothing but documents: the release record, `CHANGELOG.md` and the pages (the table's rows "step
   3"), without those of step 1, whose change would need new tests. `SECURITY.md` waits for step 7.
   The files at the tag can never be corrected, so the record's status line does not say that the
   release is not published yet. It is

   `Status: the record as of the tag; the publication and later corrections are in
   [the record on main](https://github.com/satoshikawato/LOSAT/blob/main/docs/release/vX.Y.Z.md).`

   on one line.
4. When the maintainer gives the word for the release, the release session tags the release source
   that the release's files were built from (`$source` in "Release source" below), checks the tag,
   pushes it, and prepares the release as a draft. In a checkout of the commit of `main` that is
   released:

   ```bash
   git tag -a vX.Y.Z -m "LOSAT vX.Y.Z" "$source"
   python3 -I scripts/check_release_texts.py --new-tag vX.Y.Z
   git push origin vX.Y.Z
   gh release create vX.Y.Z --draft --verify-tag --title "LOSAT vX.Y.Z" --notes-file <notes> <files>
   ```

   The tag is annotated. Check it before the push: nobody can move or delete a pushed tag `v*` (the
   repository's ruleset "release tags"). `v0.2.0` is the one lightweight tag, and it stays as it is.
5. The maintainer opens the draft release and publishes it. That starts the workflow `Published
   binaries` (`.github/workflows/published-binaries.yml`), which compares the release's five native
   archives with the frozen outputs of the tag. The release session reads its tables (on the run's
   page, and at the end of the step `Fetch and check` in each job's log): each of the five rows
   `github:` says `passed` (the macOS job takes about 100 minutes, the others 10 to 30). If one does
   not, the session tells the maintainer before the next upload of step 6, with the outputs that the
   job's log names. Otherwise step 6 does not wait for this run. The rows `bioconda:` and `crates:`
   still show the version before this one, with a warning; the first weekly run after those channels
   have this version checks their new files. Until then the macOS job fails for v0.3.0, in its rows
   `bioconda:osx-arm64` and `bioconda:osx-64` alone, with `2 failures` each (the output
   `score.blastp.mat.chain.BLOSUM62.6` at 1 and 4 threads): v0.2.0 has frozen files whose names
   differ only in the case of letters, which macOS cannot keep apart.
6. PyPI (`losat` and `pylosat`), then crates.io ("Publish" below). Publishing the GitHub release
   starts the workflow `Command-line wheels` (`.github/workflows/losat-wheels.yml`) by itself; it
   packs the release's five executables, installs and checks each on its platform, and waits for
   the maintainer's approval in the environment `pypi`. `pylosat` and crates.io are started by hand
   on the tag.
7. The same day, after all three uploads of step 6 have passed (a fix that the `pylosat` upload
   needs goes into `main` before this step: its tag may differ from `vX.Y.Z` in `.github/` only),
   one pull request into `main` writes the publication into the texts of the table: the status line
   (`published on GitHub on <date>`, the tag, the commit of `main`, which is the tag's parent), the
   date in `CHANGELOG.md`, and the version in `SECURITY.md`. Then `main` is merged into `dev`
   (`CONTRIBUTING.md`, "Changes that go to `main` first").
8. `gh workflow run main-release-state.yml --ref main` passes. It runs `scripts/check_release_texts.py`,
   which compares the texts with the newest published release; the same run repeats every day.

Dates are the maintainer's, in Japan time.

| Text | What it says | Written by |
| --- | --- | --- |
| `LOSAT/Cargo.toml` | the version that every other file follows | release session, step 1 |
| `python/Cargo.toml`, `CITATION.cff`, `web/packages/losat/package.json`, `web/app/package.json` (`losat`), `packaging/bioconda/meta.yaml.template` | the version of `LOSAT/Cargo.toml` | release session, step 1, in the same commit |
| `LOSAT/Cargo.lock`, `python/Cargo.lock`, `web/adapter/Cargo.lock`, `web/package-lock.json` | the same version, for LOSAT's own packages | `cargo` and `npm`, step 1, in the same commit |
| `docs/release/vX.Y.Z.md`, line `Status:` | at the tag, the line of step 3; then published, date, tag, commit of `main` | release session, steps 3 and 7 |
| `CHANGELOG.md` | the section `## [vX.Y.Z] - <date>` | `scripts/changelog_fragments.py collect`, step 3; the date again in step 7 |
| `docs/manual/src/refusals.md` | "Not part of vX.Y.Z", "Status in vX.Y.Z" | documentation, step 1 |
| `README.md`, `LOSAT/README.md` (the page on crates.io), the rest of `docs/manual/src/`, `packaging/pypi/README.md` (the `losat` page on PyPI), `python/README.md`, `web/packages/losat/README.md` | archive names, version lines, "LOSAT vX.Y.Z is published" and links to the tag's files | documentation, step 3 |
| `SECURITY.md` | the published version and the supported minor version | release session, step 7 |

## v0.2.0

The [v0.2.0 release record](docs/release/v0.2.0.md) holds the scope, the platform status and the items still open. The [release test plan](docs/release/v0.2.0_certification_plan.md) lists the runs on the candidate commit and their order (section 7); v0.2.0 has its own contract (`docs/release/v0.2.0_rc_contract.json`), assembler (`LOSAT/tests/prepare_release_candidate_v020.py`) and workflow (`.github/workflows/release-readiness-v020.yml`); the last two are at the tag `v0.2.0`, and version-neutral ones took their place for v0.3.0. The v0.1.0 workflow and exact-SHA contract below are historical and must not be presented as a v0.2.0 artifact handoff.

## v0.1.0 Release Candidate Gate

Do not create a release candidate while any P0 readiness item is unresolved.

Before tagging:

- Confirm the release scope in README, CHANGELOG, CLI help, and release notes.
- Confirm NCBI BLAST+ is used only as a comparison oracle, never as LOSAT
  runtime, build, feature, fallback, or unsupported-feature implementation.
- Run the native quality gate from a clean release branch.
- Enforce the committed certification gates for every supported program
  profile; use older broad comparison scripts only as diagnostics.
- Record NCBI BLAST+ version, LOSAT commit, command lines, inputs, outputs,
  checksums, and diff summaries in the release note.
- Build native/Wasm artifacts only for targets documented in the release note.
- Record artifact checksums and smoke-test extracted artifacts.
- Keep generated comparison output and debug scratch out of release source.
- Use the exact-SHA RC contract in
  [`docs/release/v0.1.0_rc_contract.json`](docs/release/v0.1.0_rc_contract.json);
  do not copy version, target, or certification authority into another release
  script.

## Required Local Gate

```bash
cd LOSAT
cargo fmt --check
cargo clippy --all-targets --all-features -- -D warnings
cargo test --all-features
cargo build --release
cargo package --list
cargo package --locked \
  --config 'build.target-dir="/tmp/losat-cargo-package-target"'
cargo publish --dry-run --locked \
  --config 'build.target-dir="/tmp/losat-cargo-publish-target"'
```

## Certified Parity Authority

NCBI BLAST+ executables may be used only in this validation role.

The merged PR 5/PR 6 evidence satisfies this gate for an exact-SHA candidate
whose runtime, build, fixture, classifier, exception, and Product Decision
inputs remain unchanged. Do not rerun the commands below solely because release
documentation or artifact metadata changed. They remain the bounded
recertification entry points if the post-merge gate finds an invalidating
change; in that case, stop the ordinary RC path until the new evidence is
formally reviewed.

```bash
cd LOSAT
cargo build --release --locked
python3 tests/compare_blastn_parity.py \
  --manifest tests/blastn_parity_manifest.tsv \
  --fresh-paired \
  --paired-output-dir /tmp/losat-blastn-v010-certification/paired-base \
  --losat-bin target/release/losat \
  --ncbi-bin /home/kawato/tools/ncbi-blast-oracle/ncbi-blast-2.17.0+/bin/blastn
python3 tests/certify_blastn_v010.py \
  --manifest tests/blastn_parity_manifest.tsv \
  --paired-output-dir /tmp/losat-blastn-v010-certification/paired-base \
  --exceptions tests/blastn_v010_source_exceptions.tsv

cd ..
python LOSAT/tests/audit_blastp_v010.py \
  --output-dir /tmp/losat-blastp-v010-audit/final-native
python LOSAT/tests/audit_tblastx_v010.py \
  --output-dir /tmp/losat-tblastx-v010-certification/final-native
```

## Artifact Gate

Run `.github/workflows/release-readiness.yml` manually on the branch whose head is
the exact committed candidate SHA (`--ref <branch> -f candidate_sha=<SHA>`; the
workflow checks out the dispatched commit and fails early when it is not the
candidate). Leave `run_integrated_certification` false unless the post-merge
gate identifies an output-affecting runtime/build/contract change after the
certified lineage.

The workflow must finish with one `LOSAT-v0.1.0-rc-<SHA>` handoff artifact. It
contains:

- native archives for Linux x64, Windows x64, macOS arm64, and macOS x64;
- the serial `wasm32-wasip1` command artifact;
- the Cargo source package produced by the package/publish dry runs;
- `SHA256SUMS`, per-artifact metadata, `RC-HANDOFF.json`, and
  `RC-HANDOFF.md`.

The workflow verifies exact source ancestry and CERT_TOOLCHAIN identity,
records candidate-specific binary and archive hashes, inspects target
architecture, extracts every binary archive, performs `--version` and
representative BLASTP smoke checks, and installs/smokes the source package in a
clean temporary location. Historical certification binary hashes remain
provenance identities, not cross-runner byte-equality gates; the metadata
records whether a candidate build happens to match them. Signing and
notarization remain explicitly unperformed.

Record the workflow run URL and generated `RC-HANDOFF.json` with the release
review. Do not edit an artifact or checksum after the workflow creates it.

## Release source

From v0.3.0 on, a release's tag is on a commit that `scripts/release_source.py` makes: a child of the
commit of `main` that is released, without the development comments of the packages' Rust source
(`SOURCE_DIRS` in the script) and with nothing else changed (the maintainer's decision of 2026-12-26,
`docs/decisions/OWNER_DECISIONS.d/2412.md`). The binaries, the wheels, the crate on crates.io and
the Bioconda package are all built from that tag. `main` and `dev` keep their comments, and the tag's
parent is the commented source. Every line and column of the code stays where it was, so both commits
build the same binaries.

```bash
git switch --detach <commit of main to release>
source=$(python3 scripts/release_source.py commit)
git push origin "$source:refs/heads/release-source/v<version>"
```

1. The checks that read comments or source text belong to the commented commit, the parent: the job
   `rust lint` of `ci.yml`, the unit tests that scan sources, `cargo fmt --check` (a removed comment
   leaves an empty line) and `check_pure_rust_runtime_boundary.py` (it knows `LOSAT/build.rs` by its
   hash). The last two fail on a release source.
2. `.github/workflows/release-candidate.yml` builds the release's files. Dispatch it on the branch
   `release-source/v<version>`, whose head is its candidate:

   ```bash
   gh workflow run release-candidate.yml --ref "release-source/v<version>" -f candidate_sha="$source"
   ```

   It first checks that the candidate is a release source, that its parent changes no runtime input after the
   tested commit, that every set of tests in the contract still holds, and that the runs and evidence files the
   contract names are what it says (`LOSAT/tests/prepare_release_candidate.py`). Then it builds the five native archives, the two Wasm archives and the
   crate from the candidate, and compares the native archives with the frozen outputs: all of them on
   Linux, the `-subject` and `-db` rows on Windows and macOS.
   Each native and Wasm file loses its table of function names last (`scripts/strip_release_binary.py`, which the
   assembler runs when it packs a file). The check that reads the names runs before that, on the built file
   (`LOSAT/tests/check_fp_contract.py`).
3. The tag goes on that head as in "Release checklist", step 4. After that the branch can be deleted.

The commit's id depends only on its parent and on the script as it is there, so anyone can make it
again: `python3 scripts/release_source.py verify v<version>`, run on the tag, fails when the tag's
commit is anything but its parent without those comments. The `pylosat` and crates.io uploads below
check the same; `losat-wheels.yml` instead checks the release's archives against `SHA256SUMS` and
their attestations.

## Publish

Only after the release note, artifacts, checksums, and parity evidence agree:

```bash
git tag -a v0.1.0 -m "LOSAT v0.1.0"
git push origin release/v0.1.0
git push origin v0.1.0
```

From v0.2.0 the release is also published on PyPI (`losat` for the command line and `pylosat` for
the Python library, both under LOSAT's version number) and on crates.io (`losat`). All three
uploads are the maintainer's act after the GitHub release exists (the environments `pypi` and
`crates-io` accept runs on `main` and on tags `v*`). Publishing the GitHub release starts the
`losat` wheels workflow by itself; `pylosat` and crates.io are started by hand on the tag
`v<version>` ("Run workflow", "Use workflow from", tab "Tags"; or
`gh workflow run <file> --ref v<version>`), in the order below. Each of those two tag runs
publishes the commit it was started on, and an upload requires that commit to be the source of the
tag: the same tree, `.github/` aside (`.github/scripts/release_tag_source.sh`). The crate run also
compares its package byte for byte with the `.crate` file of the GitHub release, whose
`.cargo_vcs_info.json` names the tagged commit, so it passes only on that commit; a run started on
the tag packages that commit whatever merges into `main` later. `main` is frozen from the
promotion's merge until the tag: nothing merges into `main` then but pull requests that change no
runtime input (the paths the release's contract lists as runtime inputs; the release's test plan,
"Commits"), such as pull requests for the release documents or figures, so that the
release-candidate workflow builds the release source of `main`'s head after the last of them and the
tag goes on that release source, with the certified runtime inputs unchanged.
`.github/workflows/auto-merge.yml` arms auto-merge on every pull request into `main`
from a branch of this repository that is not a draft, except Dependabot's and, on automatic runs,
one that changes `.github/` or has 3,000 or more changed files, so during that time disable
auto-merge on any pull request into `main` that changes a runtime input, and on a Dependabot pull
request armed before the promotion ("Disable auto-merge" on its page, or
`gh pr merge --disable-auto <number>`).

A run on the tag runs the workflow files as they are at the tag. A defect in `publish-crate.yml`
found after the tag cannot be fixed by a run on the tag: the fixed file runs only from a later
commit, whose crate names that commit and so differs from the release's. Publishing that version
then needs a change of the byte comparison (for example leaving `.cargo_vcs_info.json` out of it),
which is the maintainer's decision. A defect in `python-wheels.yml` can be fixed by a pull request
into `main` that changes `.github/` only: make the release source of `main`'s new head, tag it
`v<version>-<n>` (`scripts/check_release_texts.py --new-tag` checks it before the push), and start
the `pylosat` PyPI run on that tag. It passes while that source outside `.github/`
is still that of the tag `v<version>`. A defect in `losat-wheels.yml` or `packaging/pypi/` needs
no second tag: merge the fix into `main` and start `losat-wheels.yml` by hand on `main`. A fix in
`losat-wheels.yml` alone may go into `main` at once; one in `packaging/pypi/` waits until the
`pylosat` upload has passed (so that a second tag for `pylosat` still sees the tree of `v<version>`
outside `.github/`), and the maintainer names it for `main` (`CONTRIBUTING.md`, "Changes that go to
`main` first").

1. PyPI (`losat`, the command line): publishing the GitHub release (not a prerelease such as
   `web-engine`) starts the workflow `Command-line wheels` (`.github/workflows/losat-wheels.yml`)
   by itself for PyPI. Nothing is compiled: after checking each archive's SHA-256 against the
   release's `SHA256SUMS` and its build provenance attestation of this repository, it packs the
   release's five executables byte for byte into wheels (no source distribution), installs and
   checks each on its platform (and the Linux wheels on the oldest glibc their tag names), and
   waits for the maintainer's approval in the environment `pypi` (Trusted Publishing; no token is
   stored). By hand (using `packaging/pypi/` from `main` and the executables of the tag; `testpypi`
   rehearses on TestPyPI and `nowhere` checks without uploading):

   ```bash
   gh workflow run losat-wheels.yml --ref main -f tag=vX.Y.Z -f publish=pypi
   ```

2. PyPI (`pylosat`, the Python library): workflow `Python wheels`
   (`.github/workflows/python-wheels.yml`), started on the tag `v<version>` with `publish` = `pypi`
   (`testpypi` rehearses the same upload on TestPyPI from any commit). It builds the five wheels and
   the sdist, runs the frozen search through each, and uploads them from the environment `pypi` by
   Trusted Publishing: no token is stored. PyPI never takes a file name twice, so a wrong upload
   cannot be replaced, only yanked. While every version on PyPI is yanked, the step that upgrades
   from the published version finds none and fails; it then needs a change of `.github/` as above.
3. crates.io, last: workflow `Publish crate` (`.github/workflows/publish-crate.yml`). With `publish`
   off it packages the crate, holds it to the 10 MiB limit, compares it byte for byte with the GitHub
   release's `losat-<version>.crate` and runs `cargo publish --dry-run`; with `publish` on it then
   uploads by Trusted Publishing from the environment `crates-io`: no token is stored. This needs one
   entry in the crate's settings on crates.io ("Trusted Publishing", "Add", GitHub), made once:
   repository owner `satoshikawato`, repository name `LOSAT`, workflow filename `publish-crate.yml`,
   environment `crates-io`. Without it the upload job fails before the upload; add the entry and
   run the failed job again. A version on crates.io can be yanked but never deleted.

Both environments have the maintainer as required reviewer; the upload job waits for that approval.


Threading remediation builds use separate `serial-command`, `threaded-command`,
`serial-reactor`, and `threaded-reactor` target directories. The release assembler
checks that its input is a serial command before running or packaging it. The
frozen v0.1.0 artifact contract remains serial-only. Threaded/reactor integration
checks are additional regression evidence, not promotion into that contract.
The Node 18 certification record is historical; current threading gates pin
Rust 1.92.0 and Node 24.21.0 and retain their own artifact metadata.
