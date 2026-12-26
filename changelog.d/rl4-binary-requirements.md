- Windows x86-64: `losat.exe` holds the C runtime, so it starts on a Windows without the Microsoft
  Visual C++ Redistributable (`VCRUNTIME140.dll`) and its users install nothing extra. This
  holds for a build from a checkout of the repository (`cargo build --release` in `LOSAT/`, MSVC
  toolchain) and for the release archives made from it; `cargo install losat` and the Python wheel
  link as before.
