- CI: a pull request that breaks the library API of the newest `losat` on crates.io no longer passes:
  the job `semver checks` compares with the published version (before: with the pull request's base, as
  a report). Additions pass.
- Release: `Publish crate` uploads to crates.io by Trusted Publishing, with no stored token.
