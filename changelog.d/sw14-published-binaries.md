- ci: the binaries that users install (the GitHub release's five native archives, Bioconda's four packages, and
  `cargo install losat` with the latest stable rustc) are compared with the frozen NCBI outputs of their own release every
  week, and the archives of a GitHub release also when it is published (`published-binaries.yml`,
  `LOSAT/tests/check_published_binary.py`); dev is built and tested with the latest stable rustc every week
  (`latest-rust.yml`). LOSAT itself does not change.
