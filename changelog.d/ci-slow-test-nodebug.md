- ci: the workflows build the tests with `[profile.test]` of `LOSAT/Cargo.toml` as it stands (opt-level 1, now without
  line tables) instead of opt-level 3 with line tables. The compiler of the unit tests takes 14.0 GB instead of 16.3 GB;
  GitHub's Linux runner has 16 GB, and jobs near that limit ended without a log. Release builds do not change.
