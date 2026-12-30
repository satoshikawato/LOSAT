- build: the test profile (`[profile.test]` of `LOSAT/Cargo.toml`) is built without LTO within the crate and with 64
  codegen units. The compiler took 17.0 GiB for the unit tests at CI's opt-level 3, more than GitHub's runners have,
  and takes 15.2 GiB now, with 29 % less CPU time. Release builds do not change.
