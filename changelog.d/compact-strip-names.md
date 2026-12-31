- The release archives hold `losat` without its table of function names, which no search reads: v0.2.0's
  files would unpack 6 % smaller on Linux x86_64 (42.9 to 40.2 MB), 12 % on Linux aarch64, 8 % and 7 % on macOS
  (arm64, x86_64), 5 % and 6 % as Wasm (serial, threaded), and download 4 to 5 % smaller.
  `losat.exe` never held one. The macOS wheels of pylosat and the build script proposed for Bioconda leave it out too.
  A crash report of these files holds no function names: `RUST_BACKTRACE=1` lists no frame,
  `RUST_BACKTRACE=full` lists addresses, and a Wasm trap shows function numbers.
