- CI: the v0.1.0 release workflow (`release-readiness.yml`) and its assembler are gone; what
  `prepare_release_candidate.py` still took from that assembler is now its own. The Python wheels' build
  installs zig by sha256, from the file that links the release's Linux archives.
