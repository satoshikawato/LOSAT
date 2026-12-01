- CI: a ratchet (`LOSAT/tests/check_scope_sites.py`, run by `rust lint`) counts, per file outside
  `LOSAT/src/scope/` and outside test code, the sites that decide which holder a Seq-id resolves to
  or whether a query of the batch takes a subject (`has_key` and `query_scope_keys` calls, the query
  refusals such as `refuse_id_of_a_query` and `hidden_by_query`, `ScopeWalk::new` and `HitLoads::of`,
  the `ScopeIndex` key indexes, a `QueryScope` built outside `query_batch.rs`). It fails when a file
  has more sites of a kind than `LOSAT/tests/scope_sites.tsv` lists (a new row needs its reason in
  the pull request), and when it has fewer (lower the row), so the count only falls as these sites
  move into one scope (line DBID).
