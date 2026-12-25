# Reusing database words for repeated searches

This branch adds the opt-in Cargo feature `experimental-db-skip` to the LOSAT engine at
`aed765e4aa5adade8676677ac3f8cba2f1df735a`. It targets a caller that decides its next
query after reading the previous result. Default builds leave the feature off.

## Try it

From the repository root, use Rust 1.92 or later.

```sh
cd LOSAT
cargo build --locked --release --features experimental-db-skip
cargo test --locked --features experimental-db-skip --lib word_index
python3 ../scripts/test_db_skip.py
```

In a Rust client enable the feature on the `losat` dependency. On Unix, wrap repeated
synchronous API calls in a scope. Pass a BLAST database prefix and FASTA bytes.
The calls can use different queries and options. This example counts HSPs.

```rust
use losat::api::{read_inputs, run_collect, validate, with_database_word_index, Error, Inputs, Program};

fn counts(db: &str, queries: &[&[u8]]) -> Result<Vec<usize>, Error> {
    let search = validate(Program::Blastp, &["-num_threads", "1"])?;
    with_database_word_index(|| {
        let mut counts = Vec::new();
        for query in queries {
            let (records, _) = read_inputs(&search, query, b"")?;
            let outcome = run_collect(&search, Inputs::database(&records, db), &["6"])?;
            counts.push(outcome.hsps.len());
        }
        Ok(counts)
    })
}
```

Keep the local database immutable for the entire scope. Consume lazy batches before the
scope ends. The calling thread remembers one unfiltered database view. It compares file
identity, length and timestamps of the index and sequence files in volume order on each
open. A view change or missing identity prevents reuse. A filter change detaches the
handle. Concurrent file changes, truncated files and transient errors on a read that was
skipped cannot be detected reliably. The cache does not keep files or a thread pool open.

Separate CLI invocations share nothing. A single command can reuse an open database across
internal passes. The public Rust `Program` enum still covers six programs. DELTA-BLAST,
RPS-BLAST and RPSTBLASTN are exercised through the CLI, not new Rust API variants.

## What each path can omit

For the ordinary database reader, the first pass reads sequences normally. It stores the
distinct database words of a fully examined ordinal or block. A later query checks that
entry against its **current** lookup. Only a proven absence can bypass a sequence read.
A missing or incomplete entry, a positive result, or an unsupported lookup keeps the old
search. No entry is a cached hit list. The active database statistics, original ordinal
walk and the extension algorithms remain in charge of the result.

| Search | Decision in this experiment | Limits |
| --- | --- | --- |
| BLASTN, short, MegaBLAST, dc-megablast, rmblastn | Probe packed nucleotide words for every starting offset, including both spaced templates when used. For an existing MegaBLAST index, check the current seed ranges of validated ordinals. | Whole matching blocks stay on the reader. The existing MegaBLAST index is a separate path. |
| BLASTP, short, fast | Check each protein against the active amino-acid or compressed lookup, including query neighbours. Replay empty subject results and diagonal advances. | Serial block path only. Very short subjects still use the kernel. |
| BLASTX, fast | Probe protein words against the current translated query lookup. | Serial streaming path only. |
| TBLASTN, fast and TBLASTX | Require coverage of all translated subject frames for the selected code and word shape. | Unsupported, masked or incomplete cases continue the ordinary search. Length or boundary metadata can still be read. |
| PSI-BLAST and DELTA-BLAST | Reprobe stored subject words against the current protein or PSSM lookup in eligible protein passes. | The domain stage and other setup still run. Reuse across different database views is limited. |
| PHI-BLAST | Check conservative suffix states at each possible pattern endpoint. | One machine-word patterns only. |
| RPS-BLAST and RPSTBLASTN | Use the existing RPS volume presence vector to bypass preliminary work for an empty query context. | This saves work on an already indexed path. It does not build a second database index. |

The serial protein path requires `-num_threads 1`. Masks, diagnostics, query splitting,
special search spaces, long subjects, negative windows and parallel scheduling may
disable individual optimizations. Local `-subject` searches are outside this experiment.

## Interpretation and validation

- The cache still walks entries. It is not a global inverted index. A high-frequency
  word, a dense query lookup or a large batch can retain nearly everything. Small protein
  words can be particularly unselective. The basic word index has no positional filter.
- The accounting budget per index is 32 MiB, charging 256 bytes per entry plus word storage.
  A shared builder can temporarily hold both a 4 MiB vector and a 4 MiB bitmap. Allocator
  overhead, temporary plans, multiple open views and the rest of LOSAT are extra. This is
  not an RSS bound. A competing writer or exhausted budget can leave entries absent.
- Build with `--features experimental-db-skip,xstats` and set `LOSAT_X_STATS=1` for
  `word_index negatives=N` at index drop when positive. This counts negative predicates,
  not actual read calls or bytes saved. RPS uses its own table.
- The unit tests include cold and warm passes, incomplete entries, database changes and
  an API hit / miss / hit sequence with an assertion on omitted protein ordinals. The
  Python comparison runs 22 repository BLAST+ 2.17.0 freezes at one thread against each
  of the control and experimental binaries, using the project's wording rules. It does
  not prove a skip happened in every example. The CI log records which tests ran.
- Before enabling a path by default, require broader differential tests including thread
  counts, masks, long subjects, aliases, rare lookup variants and the indexed MegaBLAST
  path. Measure cold build cost, warm latency, sequence bytes actually read, index visits,
  peak RSS and RssAnon against the same unmodified workload. No speedup is assumed.

The reference comments use the project's BLAST+ 2.17.0 source map at
`598d8ae6`. The pinned fork was unavailable for direct review. The public
[NCBI core](https://github.com/ncbi/ncbi-cxx-toolkit-public/tree/caa0ad8ca9c0294733422804528138d0842099ef/src/algo/blast/core)
and existing port references were used for inspection. Recheck against the pinned
source before promotion. LOSAT's cache management and API scope are specific to this
experiment. No NCBI executable, library or service is required at runtime.

## BLASTP positional trial

On Unix, use `with_database_two_hit_index` in place of `with_database_word_index`
in the example above to select a block-level inverted list for standard, eligible
single-query, serial, positive-window 3-letter BLASTP calls. Other supported
shapes keep the membership check or ordinary reader. Call `database_index_stats()`
inside either scope to read cumulative skipped protein ordinals, skipped residues,
and charged index bytes for the current database, where available.

The first complete read stores each 3-letter key's (local ordinal, position)
pairs. Subsequent lookups join those lists to the current table's neighbour offsets.
A possible pair must have a common masked diagonal and a subject start distance
from 3 up to, but excluding, the window. The check keeps a subject whenever
uncertain. In particular it keeps third events in ambiguous diagonal cells,
and folds diagonals only to add candidates. It never returns alignments.
Subjects shorter than 3 or longer than 65,535 residues stay on the reader.
A block over 65,535 subjects or the size limit stays on the reader. There is
up to 8 MiB of temporary diagonal state in addition to the 32 MiB cache budget.

The Linux workflow builds the plain and experimental versions of
`examples/db_skip_probe.rs` with the same release profile. The driver
`scripts/bench_db_skip.py` builds a v4 database from five repository protein
FASTAs, rotates execution order and compares the complete structured outcomes.
Each process issues one first call and then 16 distinct single-query calls.
The timer encloses only `run_collect` with output format 6. The control repeats
the same calls without the experimental feature. No query parsing, database
construction or comparison serialization is timed. The report identifies one
discarded warmup and all three retained samples. Cold means a fresh in-process
index, with no attempt to evict the operating system's page cache. CPU times
use Linux scheduling statistics for the calling thread. Peak RSS covers the
process through the last search, including retained outcomes. Counts refer to
preliminary sequence reads only, not physical I/O or the final traceback.

## Direct BLASTP position replay

Use `losat::api::with_database_direct_index(|| { /* serial run_collect calls */ })`
under the same Unix feature and immutable database constraints. The first
eligible call builds the same positional index as the two-hit trial. On a
warm block, set one bit for each subject position in the posting lists of
the current query's active lookup cells. Walk set bits in ascending order,
read three letters at each marked position to address its lookup cell, and
feed every query offset in cell order to the existing per-hit diagonal
test and extension callback. This path omits the old pair prefilter and
full word enumeration. It still reads and validates each subject block,
keeps sentinel checks, and does ordinary extension and traceback. Missing
blocks, ineligible subjects and unhandled lookup shapes retain their scans.

The query-local bitmap and row descriptors are discarded after each block.
For at most 65,535 rows and 1,048,576 starts their payload is at most
1.125 MiB (8 bytes per row, 8 bytes per rounded group of 64 starts).
No vector of all query-subject pairs is allocated. The same 32 MiB cache
budget applies. Use `database_direct_stats()` in the scope for cumulative
replaced subject scans and selected subject starts, including rows with
zero selected starts in the first counter. A start may have many query hits.

The benchmark compares plain, positional screening and direct replay for
30, 100, 300 and 900 residues. It requires every warm subject to reach the
direct path in the direct runs. Three additional untimed comparisons check
permuted sequences, repeated motifs and four-residue queries. The CLI
freeze comparisons cover the builds. Warm replay is exercised separately
by the API comparisons and a candidate-order and diagonal-state unit test.
