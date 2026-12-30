- CI: a pull request that breaks the library API of the `losat` published on crates.io, as far as
  cargo-semver-checks sees it, no longer passes: the job `semver checks` compares with the published
  version (before: with the pull request's base, as a report).
- Release: `Publish crate` uploads to crates.io by Trusted Publishing, with no stored token.
