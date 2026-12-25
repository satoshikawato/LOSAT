# Scoped search sessions

This branch is a Linux experiment. Build with the Cargo feature
`experimental-session`. The default feature set and DB format stay the same.

## Choosing a request boundary

Keep a logical input such as an entire FASTA intact with `run_request`.
Each call uses the existing `run_collect` for that whole request. Use separate
calls when the previous result determines the next request. Each call still
performs a search.

`run_ready` coalesces independent records that are already available. It
never waits for future arrivals. One program, database, option set and
optional PHI pattern are bound to the scope. The caller can drain successive
ready slices through the same session. A callback receives each group in
order. Add the range start to each local HSP query index for its index in
the stream. Warnings and errors belong to the group. An error ends the drain.

```rust
use losat::api::{read_inputs, validate, Error, Program};
use losat::api::session::{with_search_session, Limits};

fn search(db: &str, fasta: &[u8]) -> Result<usize, Error> {
    let search = validate(Program::Blastp, &["-num_threads", "2"])?;
    let (records, _) = read_inputs(&search, fasta, b"")?;
    let limits = Limits { max_queries: 8, estimated_bytes: 64 << 20 };
    with_search_session(&search, db, None, limits, |session| {
        let mut hits = 0;
        session.run_ready(&records, &["6"], |range, outcome| {
            hits += outcome.hsps.len();
            for hsp in &outcome.hsps {
                assert!(range.contains(&(range.start + hsp.q_idx)));
            }
            Ok(())
        })?;
        Ok(hits)
    })
}
```

In the first experiment, bulk and individual blastn calls returned different
HSPs. RPSBLAST reported different per-query kappa values even when report rows
agreed. Keep individual boundaries for ordinary blastn, RPS programs, defline
parsing, inputs with reader warnings and formats other than a single outfmt 6.
Other group-dependent behavior remains possible. Use `run_request` when
exact existing call boundaries are required. The session rejects options that
write log or PSSM files under repeated names.

## Resources

The scope keeps the existing Rayon pool alive. A bounded LRU of at most 32
Unix volume file descriptors checks identity on reuse. Keep the database and
settings immutable. The scope does not cache results, parsed databases,
entire volumes or RPS profile mappings. Mutable state remains per search.
The native engine may split a group further. Multiple PSI rounds still have
dependencies.

Admission charges 64 KiB per record plus a length term of 4096, 8192 or 12288
bytes per letter, and feedback from the previous group's report and fixed HSP
buffer capacities. These uncalibrated estimates do not bound memory use.
A single oversized record proceeds alone. Inputs, shared structures, thread
stacks, temporary buffers and caller-held results can dominate peak memory.
The limits do not split an existing `run_request`.

## Reproduce on Linux from the repository root

```sh
cd LOSAT
cargo test --locked --features experimental-session --lib -- session:: names_round_trip_and_the_tools_are_named profile_programs_collect_rows_and_hsps_from_database_records
cargo build --locked --release --features experimental-session --bin losat --example session_probe
cd ..
python3 scripts/session_frozen.py --probe LOSAT/target/release/examples/session_probe --losat LOSAT/target/release/losat
python3 scripts/session_bench.py --probe LOSAT/target/release/examples/session_probe --losat LOSAT/target/release/losat
```

Each frozen invocation is a single request. Benchmark references are single
calls and the original bulk call. Every divergence between them is logged.
Whole sessions must match bulk. Independent session routes must match single.
Checks cover outfmt 6, ordered HSPs, per-query and per-round statistics, and
diagnostics. All routes use the same optimized instrumented executable.

Warm each route once and retain three rotated measurements. Wall time excludes
FASTA parsing and the verification sink. Process VmHWM covers the invocation.
Max sampled RssAnon includes external 1 ms polls and in-process observations.
Counters are process-wide. Divide sequence records loaded in search blocks
by OIDs on these unfiltered fixtures for read-volume equivalents. Engine
entries and this measure may differ. Profile volume searches are separate.
Positional read bytes include metadata and exclude profile maps.
