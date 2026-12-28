- ci: the tests of LOSAT Web's engine adapter are built with optimization (`[profile.test]` of `web/adapter/Cargo.toml`,
  as LOSAT's own tests), so that the `adapter` job stays away from its limit of 20 minutes, which two runs of dev
  reached on 2026-12-27. The same tests run, with debug assertions and overflow checks; LOSAT Web does not change.
