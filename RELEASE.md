# Release Procedure

> **Active release (v0.2.0):** Release criteria, platform scope, and execution order for v0.2.0 live in [docs/release/v0.2.0.md](docs/release/v0.2.0.md) and the [v0.2.0 release test plan](docs/release/v0.2.0_certification_plan.md). The v0.1.0 gate and tag instructions below are retained as historical v0.1.0 reference only.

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

For every release from v0.2.1 on. The release's own test plan says which checks its candidate needs;
these are the steps around them.

1. Promote `dev` to `main` (`CONTRIBUTING.md`, "Branches and auto-merge") and keep `main` frozen until
   the tag ("Publish" below).
2. Before the tag, `main` carries the new version in every text of the table below. The status line of
   the release record says that the release is not published yet.
3. When the maintainer gives the word for the release, the release session tags the commit that the
   release's files were built from, checks the tag, pushes it, and prepares the release as a draft:

   ```bash
   git tag -a vX.Y.Z -m "LOSAT vX.Y.Z" <commit>
   python3 -I scripts/check_release_texts.py --new-tag vX.Y.Z
   git push origin vX.Y.Z
   gh release create vX.Y.Z --draft --verify-tag --title "LOSAT vX.Y.Z" --notes-file <notes> <files>
   ```

   The tag is annotated. Check it before the push: nobody can move or delete a pushed tag `v*` (the
   repository's ruleset "release tags"). `v0.2.0` is the one lightweight tag, and it stays as it is.
4. The maintainer opens the draft release and publishes it.
5. PyPI, then crates.io ("Publish" below).
6. The same day, one pull request into `main` writes the publication into the texts of the table: the
   status line with the date, the tag and the commit on `main`; the date in `CHANGELOG.md`; the
   version in `SECURITY.md`. Then `main` is merged into `dev` (`CONTRIBUTING.md`, "Changes that go to
   `main` first").
7. `gh workflow run main-release-state.yml --ref main` passes. It runs `scripts/check_release_texts.py`,
   which compares the texts with the newest published release; the same run repeats every day.

Dates are the maintainer's, in Japan time.

| Text | What it says | Written by |
| --- | --- | --- |
| `docs/release/vX.Y.Z.md`, line `Status:` | published, date, tag, commit on `main` | release session, steps 2 and 6 |
| `CHANGELOG.md` | the section `## [vX.Y.Z] - <date>` | `scripts/changelog_fragments.py collect` in step 2; the date again in step 6 |
| `SECURITY.md` | the published version and the supported minor version | release session, step 6 |
| `LOSAT/Cargo.toml` | the version that every other file follows | release session, step 2 |
| `python/Cargo.toml`, `CITATION.cff`, `web/packages/losat/package.json`, `web/app/package.json` (`losat`), `packaging/bioconda/meta.yaml.template` | the version of `LOSAT/Cargo.toml` | release session, in the same commit |
| `README.md`, `docs/manual/src/`, `python/README.md`, `web/packages/losat/README.md` | archive names, version lines and links to the tag's files | documentation, step 2 |

## v0.2.0

The [v0.2.0 release record](docs/release/v0.2.0.md) holds the scope, the platform status and the items still open. The [release test plan](docs/release/v0.2.0_certification_plan.md) lists the runs on the candidate commit and their order (section 7); v0.2.0 has its own contract (`docs/release/v0.2.0_rc_contract.json`), assembler (`LOSAT/tests/prepare_release_candidate_v020.py`) and workflow (`.github/workflows/release-readiness-v020.yml`). The v0.1.0 workflow and exact-SHA contract below are historical and must not be presented as a v0.2.0 artifact handoff.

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

## Publish

Only after the release note, artifacts, checksums, and parity evidence agree:

```bash
git tag -a v0.1.0 -m "LOSAT v0.1.0"
git push origin release/v0.1.0
git push origin v0.1.0
```

From v0.2.0 the release is also published on PyPI (`pylosat`, the Python package, under LOSAT's
version number) and on crates.io (`losat`). Both uploads are the maintainer's act, started by hand
after the GitHub release exists, on the tag `v<version>` ("Run workflow", "Use workflow from", tab
"Tags"; or `gh workflow run <file> --ref v<version>`), in this order (the environments `pypi` and
`crates-io` accept runs on `main` and on tags `v*`). A run publishes the commit it was started on,
and an upload requires that commit to be the source of the tag: the same tree, `.github/` aside
(`.github/scripts/release_tag_source.sh`). The crate run also compares its package byte for byte
with the `.crate` file of the GitHub release, whose `.cargo_vcs_info.json` names the tagged commit,
so it passes only on that commit; a run started on the tag packages that commit whatever merges into
`main` later. `main` is frozen from the promotion's merge until the tag: nothing merges into `main`
then but pull requests that change no runtime input (the paths the release's contract lists as
runtime inputs; for v0.2.0, rule 3 of the
[release test plan](docs/release/v0.2.0_certification_plan.md)), such as pull requests for the
release documents or figures, so that the release-candidate workflow builds `main`'s head after the
last of them and the tag goes on that commit, with the certified runtime inputs unchanged.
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
into `main` that changes `.github/` only; the PyPI run then starts on `main`, which passes while
`main`'s tree outside `.github/` is still the tag's.

1. PyPI: workflow `Python wheels` (`.github/workflows/python-wheels.yml`) with `publish` = `pypi`
   (`testpypi` rehearses the same upload on TestPyPI from any commit). It builds the five wheels and
   the sdist, runs the frozen search through each, and uploads them from the environment `pypi` by
   Trusted Publishing: no token is stored. PyPI never takes a file name twice, so a wrong upload
   cannot be replaced, only yanked.
2. crates.io, last: workflow `Publish crate` (`.github/workflows/publish-crate.yml`). With `publish`
   off it packages the crate, holds it to the 10 MiB limit, compares it byte for byte with the GitHub
   release's `losat-<version>.crate` and runs `cargo publish --dry-run`; with `publish` on it then
   uploads with the token of the environment `crates-io`. A version on crates.io can be yanked but
   never deleted.

Both environments have the maintainer as required reviewer; the upload job waits for that approval.


Threading remediation builds use separate `serial-command`, `threaded-command`,
`serial-reactor`, and `threaded-reactor` target directories. The release assembler
checks that its input is a serial command before running or packaging it. The
frozen v0.1.0 artifact contract remains serial-only. Threaded/reactor integration
checks are additional regression evidence, not promotion into that contract.
The Node 18 certification record is historical; current threading gates pin
Rust 1.92.0 and Node 24.21.0 and retain their own artifact metadata.
