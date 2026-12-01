- CI: a ratchet (`LOSAT/tests/check_scope_sites.py`, run by `rust lint`) counts, per file outside
  `LOSAT/src/scope/` and outside test code, the sites that decide which holder a Seq-id resolves to
  or whether a query of the batch takes a subject, by what each site does (a lookup such as
  `has_key` or `found` with keys, the keys it asks with, the query refusals such as
  `refuse_id_of_a_query` and `hidden_by_query`, the database-load walks of `ScopeWalk`, `HitLoads`
  and `RunLoads`, the `ScopeIndex` key indexes, a `QueryScope` or `QueryIndex` built outside its
  owners), so that a rename moves a count instead of losing it. It fails when a file has more sites
  of a kind than `LOSAT/tests/scope_sites.tsv` lists and when it has fewer (lower the row), so the
  count falls as these sites move into one scope (line DBID). Until v0.2.0's cut C5 a pull request
  may raise a row when the row names its case (the fixture row and the pull request); the list's
  `# growth: closed` line ends that at C5.
