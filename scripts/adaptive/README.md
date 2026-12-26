# Adaptive BLASTP session experiment

Start from ad6f4e3bd49b880639a0cdabf5ae9bb1f58eb95f. The experimental-session feature adds an opt-in API and isolated benchmark counters. Production command defaults and all search options stay unchanged. This scheduler supports independent ordinary BLASTP requests and the standard format 6. Use run_request for a whole request with other formats. Do not split a single logical multi-query submission when batch-specific warnings or headers matter.

## Build and check

On x86-64 Linux with Rust 1.92.0 and a complete checkout, from the repository root, run

```bash
export MALLOC_ARENA_MAX=2 RUST_MIN_STACK=8388608 BLAST_USAGE_REPORT=false
export NCBI_DONT_USE_NCBIRC=1 NCBI_DONT_USE_LOCAL_CONFIG=1
export CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_CODEGEN_UNITS=32 CARGO_PROFILE_RELEASE_DEBUG=0
cd LOSAT
cargo build --locked --release --features experimental-session --bin losat --example adaptive_probe --example adaptive_checks
target/release/examples/adaptive_checks
cargo test --locked --features experimental-session --lib api::session::adaptive::tests
cd ..
mkdir -p adaptive-tools
cp LOSAT/target/release/losat LOSAT/target/release/examples/adaptive_probe adaptive-tools/
sha256sum adaptive-tools/*
```

## Benchmark

Use a fresh results directory. Pass one scenario at a time and keep CPU affinity fixed for a comparison. The default is one warm-up plus three measured repetitions. For example

```bash
python3 scripts/adaptive/bench.py adaptive-tools/losat adaptive-tools/adaptive_probe results short --modes single,batch,reuse,q32,q128,q512,A,B,C,D
python3 scripts/adaptive/bench.py adaptive-tools/losat adaptive-tools/adaptive_probe results large --modes batch,q128,q512,A,B,C,D,C64
python3 scripts/adaptive/bench.py adaptive-tools/losat adaptive-tools/adaptive_probe results stream --modes batch,S
python3 scripts/adaptive/bench.py adaptive-tools/losat adaptive-tools/adaptive_probe results budget
python3 scripts/adaptive/summarize.py results tables
```

The optional --blastp path points to a local official comparison binary. Compare process times with real_ns only. The optional oracle.py BASE_LOSAT FEATURE_LOSAT BLASTP OUTPUT compares two CLI binaries on DBs built by the official makeblastdb next to BLASTP. It checks literal bytes and the project's wording map. The official binaries are used only by comparison tools.

For a full preset run execute bash scripts/adaptive/run.sh with parity, scale or stress. The parity preset downloads a checksum-pinned oracle when available. cgroup.py LOSAT PROBE OUTPUT requires a writable, delegated cgroup v2 parent CGROUP_ROOT with memory enabled. Each child gets its own memory.max, memory.swap.max=0 and a fresh exec. DB files are prepared and potentially cached outside each child. Its limits are charged memory, not physical host RAM.

## API and measurements

The example adaptive_probe shows how to use with_search_session, adaptive::channel, Sender::submit, Cancel::cancel and serve_adaptive. Use an independent producer. Producers block when the shared staging area is full. Close all senders to flush pending inputs. The sink processes one result at a time in successful insertion order. An interrupted sink may have consumed a prefix. Cancellation wakes blocked producers. It does not preempt an executing search. Do not call submit synchronously from the sink. Keep the database immutable throughout.

The queue charges capacities for record buffers plus a fixed envelope, up to 1/16 of the session budget. The active group also respects count, residue and estimated workspace limits. Maximum wait limits intentional accumulation from the first admission. Queueing behind an active request, computation and delivery can all take longer. If the initial or singleton estimate cannot fit, serve_adaptive returns an argument error before searching it. A sudden change in hits can overshoot the soft budget. No query, extension or output is dropped to satisfy it.

A uses static estimates. B starts at 96 and C starts with A's estimate. B/C smooth work and use additive increase and multiplicative decrease. D uses C with a single staging slot. S uses C without advance count or length hints and reads the generator's two-line ASCII FASTA on demand. The S reader is specific to this test data. A numeric suffix sets MiB. Default 128 MiB. Feedback counters are process-wide and assume no concurrent sessions in the measured process.

The benchmark uses the RSS target (heap_window is None). Interval heap peaks are logged independently by the observer. Setting heap_window to an allocator callback opts into a more conservative charge for all live requested bytes, including virtual capacity that may remain untouched.

The measured API interval excludes input preparation except for S and subtracts sink serialization time. total_ns includes the sink. real_ns includes startup and joining latency logs after the search. Peak live heap is requested Rust allocation size under System, excluding allocator slack, C allocations and thread stacks. RssAnon and RssFile are sampled peaks. groups.csv.gz contains adaptive decisions, group endpoints, heap interval high water marks and aggregate counts. latency.csv.gz stores submission to first delivery for each record. Quantiles use nearest ranks. A batch has a common start and return. passes is loaded DB records divided by the number of OIDs. File reads are logical requested bytes. Retained hashes and byte comparisons cover tabular output, normalized structured records and diagnostics. If a mismatch occurs the first divergent pair for that scenario is retained.

The source of the baseline timings is the same instrumented binary with its route set to single, batch, reuse or queue. Do not pool repetitions across binaries or runner hosts.
