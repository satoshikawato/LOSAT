- build: the tests take less memory and CPU time to build. `[profile.test]` of `LOSAT/Cargo.toml` has no LTO within the
  crate, 64 codegen units and no line tables, and the workflows build with it (opt-level 1) instead of opt-level 3 with
  line tables. The compiler of the unit tests takes 14.0 GB instead of 18.3 GB; GitHub's Linux runner has 16 GB. Release
  builds do not change.
