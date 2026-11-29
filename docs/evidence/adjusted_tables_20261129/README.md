# Adjusted-matrix experiment: result and evidence

## Result

The exact adjusted-matrix table cache did not improve full-search performance.
Ecoli median: baseline 27.339707 s, candidate OFF 27.297476 s, candidate ON 27.548381 s.
The opt-in switch remains OFF by default. This is not a DIAMOND-speed achievement or
a new shared seed engine.

- [Japanese report](REPORT_JA.md) includes all measured medians and ranges, RSS, scope, and limitations.
- [Independent audit summary](independent_audit_summary.json) binds the retained evidence to the fixed commits.
- [Reproducible evidence verifier](verify_integrated_evidence.py) checks formal, refined, native recheck, and WASI recheck evidence.
- [Formal successful job](https://github.com/satoshikawato/LOSAT/actions/runs/46232574194/job/141251439169). The encompassing run retains the original two auxiliary harness failures.
- [Successful native/WASI recheck](https://github.com/satoshikawato/LOSAT/actions/runs/46234403264).
- [Successful evidence archive](https://github.com/satoshikawato/LOSAT/actions/runs/46236831356).

The first archival attempt stopped with HTTP 415 before creating any release.
Its receipt is preserved in `archive_initial_failure.json`; correcting only the
Actions download media type completed the transfer. This did not change runtime code,
input data, search results, or performance samples.

The final unit-test source contains the exact rustfmt-only change already tested by
the native gate. The search runtime is still the measured candidate. Completed
one-off experiment workflows are retained under `workflows/` and removed from active
workflow paths. Existing production workflows were not modified.

## Original evidence assets

This release remains an unpublished draft; it is not a software release.

Release: https://github.com/satoshikawato/LOSAT/releases/tag/untagged-0e94634da9cccaad7191

Release ID: 462140735; tag: `evidence-integrated-20261129`.

The release anchor is default-branch commit `cc4c77f860c0dfc15d049bc624ed6793486e45cb`; it is not the measured runtime.
Runtime source: `909486b78e1ea5f731072f63cac073dfdbece43c`. Auxiliary execution: `e7ea5973f9e1fa4a57c816e6430e6d88ff96f7bd`.

`MANIFEST.tsv` lists every regular ZIP member as `asset-name.zip/member-path`, bytes, and SHA256.
`artifact-manifest.json` binds these members to the original Actions IDs, runs, heads, job conclusions, and verified release assets.
Initial failed auxiliary gates are preserved as failed evidence. No archive member was extracted or executed.

| Asset | ZIP bytes | Files | Uncompressed bytes | SHA256 |
|---|---:|---:|---:|---|
| baseline-profile-artifact-15298402010.zip | 23772 | 34 | 73766 | 13aff97b1fb2220f8b3a6ece39d0cfabc6774c722113716db9b980db3a50c0e4 |
| formal-artifact-15299646216.zip | 57777 | 171 | 272518 | 65ff7d372fee72cd8790e449564d2a6f518b1312845c112aafa77f27c62bcc9e |
| native-initial-failure-artifact-15299117090.zip | 18228 | 39 | 53877 | 7b1f5ca7bf5d8914f89a725df85cd02aa583d5c8ff4710de001d9ee2104b8be9 |
| native-recheck-artifact-15300145832.zip | 34220 | 72 | 97493 | 0aa89f1f345237495b748e916651ed3fc4ab484d62d84890ba959c9992a16041 |
| refined-profile-artifact-15298739910.zip | 8333 | 7 | 46354 | 0cb7a8ac6898885a3a6d4dd64a650f01c1e3810a5e3f62868d9cd9de424d1ed1 |
| wasm-initial-failure-artifact-15298912740.zip | 11903 | 25 | 31405 | c2da4078258b360b93fd42d981904c5f3139e749248da6f45e05800eedda2409 |
| wasm-recheck-artifact-15300330094.zip | 27443 | 65 | 73580 | 2f34c02023dccf6e4ac7f1f4595c39257585a90583d82806c5049713281618d3 |
