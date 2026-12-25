- release: from the next release on, the source of a release (its tag, the crate on crates.io, and what
  the binaries are built from) is made without LOSAT's development comments, which brings the crate from
  8.5 to 4.7 MiB; crates.io takes 10 MiB. The citations of NCBI's source, the safety comments, the
  license notices and the documentation of the public API stay, no code changes, and the commented source is
  the tag's parent commit (`scripts/release_source.py`). CI measures the crate in that form.
