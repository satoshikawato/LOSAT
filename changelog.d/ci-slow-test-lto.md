- build: the test profile (`[profile.test]` of `LOSAT/Cargo.toml`) is built without LTO within the crate and with 64
  codegen units. At CI's opt-level 3 the compiler took 18.3 GB for the unit tests, more than GitHub's Linux runner has
  (16 GB); it takes 16.3 GB now, still about all of it, with 29 % less CPU time. Release builds do not change.
