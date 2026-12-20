- Changelog: a release's section of `CHANGELOG.md` keeps its summary and links the release's list
  of changes, `docs/release/<version>-changes.md`; the 1.2 MB of v0.2.0 entries moved to
  `docs/release/v0.2.0-changes.md`. `scripts/changelog_fragments.py collect <version>` writes a
  release's entries there, and `check` also fails a fragment whose relative link names no file of
  the repository.
