- `pylosat`: on x86-64 Linux with glibc and on x86-64 Windows, a build from the source distribution uses the
  loop alignment of the published wheels, as it already did on Alpine Linux and, with a current maturin, on
  macOS. Cargo then ignores `build.rustflags` and `CARGO_BUILD_RUSTFLAGS` for that build: put flags of your
  own in `target.<triple>.rustflags`, which adds them, or in `RUSTFLAGS`, which replaces the alignment.
  Output is unchanged.
