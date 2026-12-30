- Release: the Linux archives run on glibc 2.17 and later and need no `libgcc_s.so.1` (v0.2.0: glibc 2.34); zig links
  them, as it links pylosat's Linux wheels.
- Release: one set of version-neutral tools (`release-candidate.yml`, `prepare_release_candidate.py`,
  `verify_release_archive.py`) builds the release's files from the release source and compares the native archives with
  every frozen output before the tag. After a fix, only the tests that read a changed file run again
  ([test plan](docs/release/v0.2.1_certification_plan.md)).
