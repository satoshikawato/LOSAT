- CI: a ratchet (`LOSAT/tests/check_scope_sites.py`, run by `rust lint`) counts, per file outside
  `LOSAT/src/scope/` and outside test code, the sites that decide which holder a Seq-id resolves to
  or whether a query of the batch takes a subject, by what each site does (a call of a method of
  the owners that `LOSAT/tests/scope_owners.tsv` lists, such as `QueryScope`, `ScopeKeySet` and
  `HitLoads`, the keys a lookup asks with, the query refusals such as `refuse_id_of_a_query` and
  `hidden_by_query`, the database-load walks of `ScopeWalk`, `HitLoads` and `RunLoads`, the
  `ScopeIndex` key indexes, a `QueryScope` or `QueryIndex` built outside its owners). The counted
  method names are read from the owners' `impl` and `trait` blocks, so a decision moved behind a
  new method name is counted at its callers and a rename moves a count instead of losing it; an
  owner's method whose name std uses everywhere (`any`, `of`, `load`) counts on the receivers that
  the code declares with an owner's type (a field, a parameter, a `let`, a method that returns
  one); reviewed calls that are not such sites (a getter, another type's method of the same name)
  are rows of that file with their reasons. It fails when a file has more sites of a kind than
  `LOSAT/tests/scope_sites.tsv` lists and when it has fewer (lower the row), so the count falls as
  these sites move into one scope (line DBID). The list and the owners' rows of a pull request into
  `dev` are compared with those at its base commit, so a pull request cannot raise its own
  reference: until v0.2.0's cut C5 a raised or new row, and an owners' row that takes sites out of
  the count, names its case (the fixture row and the pull request); the list's
  `# growth: closed` line, set by line DBID after C5, ends that (a site that moves to another file
  keeps its kind's total and passes).
