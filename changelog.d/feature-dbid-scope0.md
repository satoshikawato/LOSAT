- CI: `check_owner_sites.py` (run by `rust lint`) has a family `scope`: per file outside
  `LOSAT/src/scope/` and outside test code, the sites that decide which holder a Seq-id resolves to
  or whether a query of the batch takes a subject, by what each site does (a call of a method of
  the owners that `LOSAT/tests/scope_owners.tsv` lists, such as `QueryScope`, `ScopeKeySet` and
  `HitLoads`, the keys a lookup asks with, the query refusals such as `refuse_id_of_a_query` and
  `hidden_by_query`, the database-load walks of `ScopeWalk`, `HitLoads` and `RunLoads`, the
  `ScopeIndex` key indexes, a `QueryScope` or `QueryIndex` built outside its owners), found by
  `LOSAT/tests/check_scope_sites.py`. The counted method names are read from the owners' `impl` and
  `trait` blocks, so a decision moved behind a new method name is counted at its callers; an
  owner's method whose name std uses everywhere (`any`, `of`, `load`) counts on the receivers that
  the code declares with an owner's type; reviewed calls that are not such sites are
  `not-a-site Owner::name` (or receiver, or file and type) rows with their reasons. Its rows are in
  `LOSAT/tests/owner_sites.tsv` with the other families (one list, one walk of the tree), so the
  count falls as these sites move into one scope (line DBID).
- CI: `check_owner_sites.py --base <commit>` compares the list of a pull request into `dev` with the
  list at its base, for every family: a family `shrink-only` at the base stays so; a row's `frozen`
  rises only with a site that moves to another file (the family and key's total stays); a count
  that rose further above `frozen` names its own pull request, not the base row's; an `#exempt`
  line added or raised needs its own reason (none under `shrink-only`); and family `scope`'s rows of
  `scope_owners.tsv` that take sites out of the count name their pull request (refused under
  `shrink-only`). A row's `case` now starts with the pull request (`#<number>`) or the branch.
  No program output changes.
