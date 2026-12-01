- CI: the three module-tree ratchets (`check_program_edges.py`, `check_batch_driver.py`, `check_owner_sites.py`) walk
  the module tree with one function, which takes the crate roots to start from and parses only the files that can
  declare a module. `check_owner_sites.py` now also follows a `mod` declaration with a comment before its name (it
  counted such a test file as code). No change of any output.
