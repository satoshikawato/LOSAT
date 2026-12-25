# Blocked BLASTP index experiment

The starting point is the direct bitmap experiment at f35c70fbd81b5fef25ea339630e9db1b9a5c7091.
The feature is off by default. Use a read-only, unfiltered local protein database
and independent synchronous Rust API calls on Unix. There are no new CLI flags.

## Algorithms

Zhang et al. (2016), [muBLASTP](https://doi.org/10.1186/s12859-016-1302-4),
Figs. 1–4, motivate the layout and ordering. NCBI 598d8ae6 defines the
hit, overlap, extension, reset and reporting rules.

* The first pass runs the regular search and builds all overlapping exact
  3-mer postings within a 32 MiB scoped index payload budget. Each original
  reader block is length-sorted into whole-sequence sub-blocks of up to
  131072 letters. Each list is sorted by subject offset and local row.
  The compact format uses a 16-bit header (8-bit delta, 8-bit count),
  continuation headers and 16-bit row IDs.
* Later passes transpose the active LOSAT lookup, including neighbors,
  repeated positions and each offset's original rank in its cell. They walk
  q in order, placing hits into signed s−q bins. Thus s is monotone within
  each bin. A tag and one anchor per subject identify the first pair with
  3 ≤ distance < window. Overlaps leave the anchor unchanged. Both hits of
  that pair and the entire subsequent suffix of the same diagonal go into
  the subject bin. This guards the extension-dependent last-hit updates.
* Each retained event is replayed in (s, cell rank) order through the
  existing two-hit test and extension. Dead entries may hold different
  expired positions. A second true diagonal sharing a ring slot starts
  at least a window after the first one's maximum possible hit, since
  ring size ≥ query span + window. Subject boundaries also advance by
  sequence length + window. The result collector sees original OID order.
* The experiment uses ordinary scans for unsupported inputs. The regular
  bitset and two-hit gates apply. Query length, window and indexed subject
  length must fit u16. Limits of 2^20 on transposed lookup entries,
  pairs per sub-block, or retained events per reader block cause a full
  fallback before any callback. Index budget excludes transient bins.
  Original subject blocks are still read for validation and extension.
* Four-worker tests prime one shared index, then run four independent
  one-thread queries per worker, with one thread spawn and join per worker
  included in wall time. Each worker opens and verifies the DB view. This
  measures query parallelism, not a single query split over four threads.
  The paper's lockstep scheduling of workers within each block, a persistent
  disk index, and a full nr-scale run are outside this implementation.

## Verification and timing

Run the commands in [.github/workflows/db-skip-probe.yml](../.github/workflows/db-skip-probe.yml)
from LOSAT/. The test word_index_mu_active_vs_ncbi_sc4a exercises a warm
path against stored NCBI BLAST+ 2.17.0 output. The 22 separate CLI checks
exercise default behavior. scripts/bench_mu.py runs ordinary, direct bitmap,
mu (raw) and compact searches. One sample primes the file cache and is
excluded. Retain the next three, with rotating order, and report their median
and range. For each process the first API call includes the index build,
also timed separately. The remaining 16 calls use distinct queries. The
script checks full outcomes (the report, structured HSPs, statistics and
diagnostics), scan counts and a second workload of shuffled subjects. No
biological inference is intended.

MU_SAMPLE and M4_SAMPLE contain the one- and four-worker results, respectively,
using the MU_FORMAT columns. Divide warm_sum_ns by 16 for amortized wall
time per query. direct_positions counts matching subject starts in direct
mode and retained (q,s) events in the mu modes. pairs_visited and candidates
count all joined pairs and actual extension callbacks in the two mu modes.
RSS is the process high-water mark with outcomes held before serialization.
