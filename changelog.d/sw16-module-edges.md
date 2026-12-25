- CI: a ratchet (`LOSAT/tests/check_module_edges.py`, run by `rust lint`) fails when a top-level module of
  `LOSAT/src/` starts to name another that `LOSAT/tests/module_edges.tsv` does not list. The list holds the
  423 edges of 2026-12-26 and only shrinks: 35 of the 40 modules are in one dependency cycle (17 modules,
  12 of them in a cycle, on 2026-11-08).
