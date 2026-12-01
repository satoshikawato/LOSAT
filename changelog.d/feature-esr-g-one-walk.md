- CI: the three module-tree ratchets (`check_program_edges.py`, `check_batch_driver.py`, `check_owner_sites.py`) walk
  the module tree with one function, which takes the crate roots to start from and parses only the files that can
  declare a module. `check_owner_sites.py` now also follows a `mod` declaration with a comment inside it (it
  counted such a test file as code, and did not stop on one whose file is missing), and reads the same file list as
  the other two (it no longer skips a `node_modules` directory under `LOSAT/src`). No change of any output on the
  current tree.
