# Preliminary-block diagnostic output

The baseline is LOSAT commit `f58753e096b9f7e2d7021c7cec650f79d821eca6`.
Only `candidate/LOSAT/src/algorithm/blastp/blast_engine.rs` changes. The
source and patch hashes are in `prelim_block_timing_manifest.json`.

## Why the baseline profile had zero parent scan calls

The Ecoli diagnostic in CI run 46230930194 prints one parent timing set.
The parent plans preliminary-only blocks in `blast_engine/call_setup.rs`
(baseline lines 507–535), then `blast_engine/prelim_run.rs` (485–565)
calls each block with `PrelimOnly::Block`. Every `run_call` creates its
own `BlastpTiming` (baseline `blast_engine.rs`, 9998–10007). The child's
early return (10405–10408) records the global common Search interval but
does not reach the full-call timing print (11388–11390), nor transfer its
timing counters to the parent.

Consequently, parent `scan_ungapped` and `prelim_gapped` have zero calls
although the searches ran. Parent `prelim_merge_sort` is only its final
sort, 0.006 s. Global `common.build_lookup` retains child measurements:
0.573 s total versus the parent's 0.234 s. `search_sum` 41.790 s exceeds
the Search union 26.987 s because child Search intervals overlap their
parent. Their 14.803 s difference must not be called pure seed time.

## Change and scope

The new `blastp_prelim_block` line reads only the child's existing atomic
counters, after its existing common Search marker and before returning.
It reports its query range, encoding/setup, lookup, scan/ungapped,
preliminary gapped, and preliminary merge timings with call counts.
There are no new clocks, environment variables, hot-loop measurements,
or run-level counter resets. No output is added when `LOSAT_TIMING` is
absent. `PrelimOnly::Chunk` is unchanged. The source comments explicitly
identify this as diagnostics with no NCBI counterpart.

Under `-db`, each child's `prelim_merge_sort` includes the database scan
and preliminary DP. Its scan and gapped values are nested components;
they must not be added again to that parent interval. The child's Search
interval excludes formatting this new line; the enclosing parent Search
still includes that small diagnostic cost. These timings are diagnostic
evidence, not the formal timing-off performance comparison.

## Validation status

Static review checked format arguments, copied labels before `hand_off`
consumes `prelim`, the existing timing guard, and the absence of new timer
or search-state writes. `git diff --no-index --check` reported no whitespace
errors. An independent read-only review by `gapped_redo_audit` found no
concrete defect, confirmed the source and patch hashes, and checked that
the early-return path records Search exactly once. No local Rust
compilation or runtime validation was performed.
The parent CI remains the compilation and output-equivalence gate.

For the additional Ecoli diagnostic, use the normal candidate binary with
the cache switch absent and `LOSAT_TIMING=1`. Retain all block lines;
check that their query ranges cover the 4,321 queries once, that scan call
counts are nonzero, and that the output hash matches the fixed baseline.
Do not combine timings from different runs into one denominator.
