- CI: a ratchet (`LOSAT/tests/check_module_edges.py`, run by `rust lint`) fails when a top-level module of
  `LOSAT/src/` starts to name another that dev has. `LOSAT/tests/module_edges.tsv` lists the 423 edges of
  2026-12-26, when 35 of the 40 modules were in one dependency cycle (12 of 17 on 2026-11-08); only a new
  module, or one that takes over a removed one, may bring rows.
