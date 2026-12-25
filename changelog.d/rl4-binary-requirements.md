- Windows: `losat.exe` no longer needs the Microsoft Visual C++ Redistributable. The C runtime is
  linked into it, so it starts on a Windows where `VCRUNTIME140.dll` was never installed. This holds
  for a build from a checkout of the repository (`cargo build --release` in `LOSAT/`) and for the
  release archives made from it; `cargo install losat` and the Python wheel link as before.
