- Windows x86-64: `losat.exe` holds the C runtime and no longer needs `VCRUNTIME140.dll` of the
  Microsoft Visual C++ Redistributable, so its users install nothing extra. This holds for a build
  from a checkout of the repository (`cargo build --release` in `LOSAT/`, MSVC toolchain) and for the
  release archives made from it; `cargo install losat` and the Python wheel link as before.
