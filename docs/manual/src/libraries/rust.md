<!-- description: Run BLAST searches and tools directly in Rust with the LOSAT crate (losat::api): FASTA or BLAST databases, streaming reports, query batches, and typed HSPs. -->

# Rust (`losat`)

The `losat` crate (Rust 1.92 or later, not 1.97.0) provides the `losat` CLI and the `losat::api` library (`losat::api` is the sole public compatibility surface; other modules are hidden internals). It searches in-memory FASTA records or BLAST databases with CLI options, returning byte-for-byte CLI reports, typed HSP records, and per-query statistics.

## Adding `losat` to your project

Add [losat from crates.io](https://crates.io/crates/losat) via `cargo add losat` or `Cargo.toml` (`cargo doc --no-deps --open` in the repository's `LOSAT/` directory shows the API):

```toml
[dependencies]
losat = "0.2"
# or, with a clone of the repository next to your project:
# losat = { path = "../LOSAT/LOSAT" }
```

### Features

| Feature | Default | Effect |
|:---|:---|:---|
| `parallel` | on | Multi-threaded searches (`-num_threads`) via Rayon |
| `wasm-threads` | off | Enables `parallel` on `wasm32-wasip1-threads` |
| `no-web-abi-v1` | off | Omits LOSAT Web ABI v1 (`losat_web_*`) on WebAssembly (used for the WASI CLI; no effect elsewhere) |

`default-features = false` omits Rayon for single-threaded builds (like serial WebAssembly); other features are internal diagnostics.

## Quick start

```rust
use std::io::Write as _;
use losat::api::{read_fasta, run_collect, validate, Inputs, Program, Role};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let query = read_fasta(Program::Blastp, Role::Query, &std::fs::read("query.faa")?)?;
    let subject = read_fasta(Program::Blastp, Role::Subject, &std::fs::read("subject.faa")?)?;

    let search = validate(Program::Blastp, &["-evalue", "1e-5", "-num_threads", "4"])?;
    let inputs = Inputs::new(&query, &subject).named("query.faa", "subject.faa");

    let outcome = run_collect(&search, inputs, &["6", "0"])?;
    std::io::stdout().write_all(&outcome.reports[0].bytes)?; // the -outfmt 6 report

    for hsp in &outcome.hsps {
        println!("query {} subject {}: {} bits, E = {:e}", hsp.q_idx, hsp.s_idx, hsp.bit_score, hsp.e_value);
    }
    Ok(())
}
```

[`LOSAT/examples/library_search.rs`](https://github.com/satoshikawato/LOSAT/blob/v0.2.0/LOSAT/examples/library_search.rs) does this for any search program except `rpsblast` and `rpstblastn`, which take no subject sequences, and prints the `-outfmt 6` report; run it from the `LOSAT/` directory:

```bash
cargo run --release --example library_search -- blastp query.faa subject.faa -evalue 1e-5
```

## Using less memory

- **Choosing a search call:** If the program needs only the report text (such as the `-outfmt 6` table), call `run`: it writes each report to the caller's writer and builds no HSP records. `run_collect` also returns an `HspRecord` for every HSP, with both aligned sequences (`query_aligned` and `subject_aligned`), whatever the formats. For typed records of many queries, `run_batches` hands them over one query batch at a time.
- **FASTA input bytes:** Each `FastaRecord` owns its letters, so drop the FASTA bytes once `read_fasta` has returned.
- **Reusing records:** Records can be searched more than once, so read each input once. Where query and subject are the same kind of sequence (`blastn`, `blastp`, `tblastx`, `psiblast`, `deltablast`), a search without `-parse_deflines` can take the subjects of the last search as its queries and the queries as its subjects (`Inputs::new(&a, &b)`, then `Inputs::new(&b, &a)`). Read one input as `Role::Query` and the other as `Role::Subject`. The tabular reports (`-outfmt 6`, `7`, `10`) are then the same as with inputs read for each role, if every record has a title. Most other formats print the generated ID (`Query_1`, `Subject_1`), which a record keeps from the role it was read for: read the inputs again for those.
- **Packed nucleotide records (`blastn`):** `PackedRecords` holds the letters of nucleotide records at about 2 bits per base instead of one byte. `PackedRecords::read(Program::Blastn, &bytes)` reads FASTA bytes, and `PackedRecords::new()` with `push(FastaRecord::new(id, title, letters))` takes a program's own sequences one by one (nucleotide letters and `-`; write `U` as `T`). `Inputs::packed(&query, &subject)` and `Inputs::packed_database(&query, name)` then take the place of `Inputs::new` and `Inputs::database` in every search call, with the same results. One set can be the queries of one search and the subjects of the next: the reports show a record that `read` gave as `Query_1` or `Subject_1` by its role in that search. A search with `-parse_deflines` cannot take packed records: use `read_input_records`. The gain is largest where the reports show no letters of the queries (`run` with the default columns of `-outfmt 6`). Other searches keep the unpacked letters of one query batch at a time, and some unpack more and hold it until they end:
  - all queries: `run_collect`; a call with several formats of which one shows query letters; `-query_loc`, except with `run_batches`; `-outfmt 5` against a database if the set holds records added with `push`;
  - all subjects: `-subject_loc` and `-outfmt 11`.

```rust
use losat::api::{read_fasta, run, validate, Error, FastaRecord, Inputs, Program, Role, Search};
fn outfmt6(search: &Search, query: &[FastaRecord], subject: &[FastaRecord]) -> Result<Vec<u8>, Error> {
    let mut table = Vec::new();
    run(search, Inputs::new(query, subject), &mut [("6", &mut table)], &mut Vec::<u8>::new())?;
    Ok(table)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = read_fasta(Program::Blastn, Role::Query, &std::fs::read("a.fna")?)?;
    let b = read_fasta(Program::Blastn, Role::Subject, &std::fs::read("b.fna")?)?;
    let search = validate(Program::Blastn, &["-num_threads", "12"])?;
    let (ab, ba) = (outfmt6(&search, &a, &b)?, outfmt6(&search, &b, &a)?);
    println!("{} and {} bytes", ab.len(), ba.len());
    Ok(())
}
```

With LOSAT v0.2.0 on Linux x86-64, two *Streptomyces* genomes, cut into 43,333 and 45,124 overlapping pieces of 1,000 bases, were searched against each other in both directions (`blastn -task blastn -dust no -max_target_seqs 1 -num_threads 12 -outfmt 6`). The whole program peaked at about 400 MiB with `run_collect`, 290 MiB with `run`, and 200 MiB with `run` when it also dropped the FASTA bytes and read each genome once. The reports were byte for byte the same.

Packed records were measured on the same pieces with a development build after v0.2.0 and `-task megablast` in place of `-task blastn`, each genome read once. With 12 threads, the peak was 218 MiB with packed records and 294 MiB with `read_fasta`'s records in `run`, and 280 and 307 MiB in `run_collect`. With one thread, it was 172 and 261 MiB in `run`, and 262 and 285 MiB in `run_collect`. The results were the same, and with 12 threads the search times did not differ measurably.

## What `losat::api` offers

- **Programs:** all nine search programs: `Program::Blastn`, `Blastp`, `Blastx`, `Tblastn`, `Tblastx`, `Psiblast`, `Deltablast`, `Rpsblast`, `Rpstblastn`. `Deltablast` searches protein queries against a database or subject sequences as `Psiblast` does, takes its domain database through `-rpsdb` (default `cdd_delta`) in `validate`, and its searches are refused where [those of the command line](../programs/deltablast.md#what-losat-refuses) are, with the same text (`validate` refuses `-import_search_strategy` in its own words). `Rpsblast` and `Rpstblastn` search a profile database such as CDD, not subject sequences, as on the command line; `Rpstblastn` translates nucleotide queries in six frames.
- **Options:** `validate(program, &argv)` checks CLI options with NCBI's argument reader (excluding `-query`, `-subject`, `-db`, `-in_pssm`, `-in_msa`, `-phi_pattern`, `-import_search_strategy`, `-out`, `-outfmt`) and returns a reusable `Search`; `describe(program)` lists options (kinds, defaults, choices).
- **Inputs:** `read_fasta(program, role, bytes)` reads FASTA bytes with the CLI's reader (`Role::Query`, `Role::Subject`); `Inputs::new(&query, &subject)` pairs the records, and `.named(query_name, subject_name)` sets the names the reports show where the CLI shows its file names. `Inputs::database(&query, name)` takes what `-db` takes: a name found as the CLI finds `-db` (`BLASTDB`, `.ncbirc`; [BLAST databases](../databases.md)), or a path (`/data/db/swissprot`), so with a path a program need not set `BLASTDB` or change it between searches, and searches of databases in different folders can run at the same time on several threads of a process (a search with `-num_threads` 2 or more cannot start inside a Rayon worker); `name` is a space-separated list as in NCBI BLAST+, so a path with a space needs double quotes inside the string (`Inputs::database(&query, "\"/data/my db/swissprot\"")`), or the search fails with `No alias or index file found for ... database [/data/my]`. `Inputs::packed` and `Inputs::packed_database` take `PackedRecords` instead (`blastn`; [Using less memory](#using-less-memory)). `Inputs::pssm` / `Inputs::pssm_database` take the `-in_pssm` file (`psiblast`, `tblastn`); `Inputs::msa` / `Inputs::msa_database` take `psiblast`'s `-in_msa` file, which the search reads as the CLI does, with the alignment's master as query `0` (`validate` accepts `-msa_master_idx` and `-ignore_msa_master`; a search of another query fails with the CLI's argument error); `Inputs::phi_pattern` takes `psiblast`'s `-phi_pattern` file as bytes; `Search::read_strategy` reads the bytes of an `-import_search_strategy` file, and `Inputs::strategy` takes the `Strategy` it returns (its queries and subjects, or its database).
- **Records read once:** `read_input_records(&search, query, subject)` reads the `-query` and `-subject` bytes as the CLI reads them for that search and returns `InputRecords`; search them with `.inputs()`, `.database(name)`, `.against(&other)` (these queries against the subjects of another reading), `.pssm(path)` or `.msa(path)`. The records carry the program, `-parse_deflines` and, with `-parse_deflines`, the query's `-strand` of their reading, and a search with other values refuses them with `Error::Argv` naming the option (a subject read under another `-strand` is searched, and so is a query without `-parse_deflines`). `Search::record_id(role, &record)` is the `Id` that the search's reports write for a record, except a database sequence and, under `-parse_deflines`, a query record whose ids repeat an earlier query's (its rows show the earlier query's id) and, outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, a subject record whose id the search finds as a query's with other contents (its rows show that query's id; in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, they show the subject's own id). Where a query record does not read, `query_end` is `QueryEnd::Error`: its `search_error()` is the error that a search of the records returns after the reports of the earlier query batches, and `warnings()` the reader's messages that the search writes before it.
- **Resolving a database:** `resolve_database(&search, inputs, &mut diagnostics)` tells which BLAST database a search will use, without a search, so a missing database shows before a long run. Pass `Inputs::database(&[], "name")` (the query is not read and may be empty; with a name alone, `psiblast` `-msa_master_idx` and `-ignore_msa_master` resolve too) or `Inputs::strategy` for a saved search strategy's database; inputs with subject records return `Error::Argv`. It opens the database with `search`'s options (`-taxids`, `-seqidlist`, `-db_soft_mask`, ...) and closes it again. Where the start or the database fails, the `Error` is the one of `run` (same kind and text). `diagnostics` gets the warnings about the configuration files and the database; with `-logfile`, those that the command line writes to that file go there instead (those about the database only in `tblastx`, `rpsblast` and `rpstblastn`).
  - **Returned `ResolvedDatabase`:** `search_path` holds the directories in which the search looks, in the form of `losat blastdbcmd -show_blastdb_search_path` (a `[BLAST] BLASTDB` entry of the search's `<program>.ini` or `-conffile` file takes the place of the one in `.ncbirc`), and `name` keeps its directories (unlike `blastdbcmd -metadata`'s `dbname`). `molecule` (`Molecule::Nucleotide` or `Molecule::Protein`), `files` (sorted existing filenames without directories), and the count of `volumes` (paths without extension, each once, including alias targets) match `-metadata`; `alias_files` lists `.nal`/`.pal` paths, including nested aliases.
  - **Limits:** only `-db` is resolved (not `-rpsdb`, `-filtering_db`, `-use_index`, window masker files, or taxonomy name files). Files that a search first opens to read a sequence, a header, or an ID (`.nsq`, `.nhr`, ID indexes, and their protein forms) are not checked: a missing one is absent from `files`, and a search that reads it fails. An index that a list of the search needs (`-seqidlist`, `-taxids`, ...) is read here too. Hit IDs are not looked up. In `rpsblast` and `rpstblastn`, the profile files of the database (`.aux`, `.loo`, `.rps`, `.freq`) are neither checked nor in `files`, and the warning about missing `.freq` files comes only with a search. With composition-based statistics (its default), `rpsblast` says `Cannot retrieve path to RPS database` for a database that it does not find, where `resolve_database` says what is missing, and refuses a path with a space in double quotes, which `resolve_database` finds. Errors from other options (`-matrix`, `-outfmt`, `-word_size`) and post-opening refusals (mask data, 0 sequences) appear only when searching. For an alias file that gives its counts (`NSEQ`, `LENGTH`) and names an ID or OID list (`OIDLIST`), messages and read errors for that list appear only when searching, unless the search has a list of its own (`-taxids`, `-seqidlist`, `-gilist`, ...). Nothing stays open (later changes on disk are seen by the search), and `-dryrun` still resolves the database. For title, date, or sequence count use `blastdbcmd` (`-info` or `-metadata`).
  ```rust
  use losat::api::{resolve_database, validate, Inputs, Program};

  fn check_db() -> Result<(), Box<dyn std::error::Error>> {
      let search = validate(Program::Blastp, &["-taxids", "9606"])?;
      let mut diagnostics = Vec::new();
      let db = resolve_database(&search, Inputs::database(&[], "swissprot"), &mut diagnostics)?;
      println!("{:?}: {} volumes, {} files", db.molecule, db.volumes.len(), db.files.len());
      Ok(())
  }
  ```
- **Searches:**
  - `run_collect(&search, inputs, &formats)`: returns `Outcome` (`reports[i].bytes`, `reports[i].spans` HSP byte ranges, `hsps`, `query_stats` [effective search space, length adjustment, lambda, K, H], `query_messages`, `rounds`, `diagnostics`); fails as a whole if any requested format is refused; ask for the other formats without it. In rare cases, a format that fails or is refused on its own command line is still written and the call succeeds, or a format's report differs from what its command line writes; to be sure of a format, run it alone on the command line.
  - `run_batches(&search, inputs)`: yields the same results one NCBI query batch at a time (`Batch`: `query_indices`, `hsps`, `query_stats`, `query_messages`, `rounds`, `diagnostics`; bounded memory, progress). With a database, one call opens it once for all its batches, and each further call to a free function (`run` included) opens it again, even while a session is open; the calls of a session share one opening (`open_session` below). Later batches do not see earlier batches' queries; outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`, they refuse a `-subject` record matched as an earlier query. A running search stops only between two query batches, when the program drops the `Batches` of `run_batches` or `run_batches_written` instead of asking for the next one (`run_collect` and `run_to_file` run to their end, and `run` too unless a writer returns an error). A program that must stop a search at any moment runs the `losat` executable as a child process and ends that process.
    - **Extra `-outfmt 6` columns (`with_columns` / `take_columns`):** Call `.with_columns(Columns::parse([...])?)` on a `Batches` iterator (from `run_batches`, `run_batches_written`, `Session::batches`, or `Session::batches_written`; `run` and `run_collect` take report format strings instead) to read `-outfmt 6` fields that `HspRecord` lacks, such as titles, taxonomy, query coverages, `btop`, `frames`, and the other ID forms. `Columns::parse` accepts the 50 field names of `-outfmt 6` ([Output formats](../output-formats.md#field-names)) and `std`; repeats count once, and unknown or `-`-prefixed names return `Error::Argv`. After each `next()` returns `Some(Ok(batch))`, call `batches.take_columns()` once for that batch's `Option<ColumnValues>` (index `n` matches `batch.hsps[n]`; a zero-HSP batch returns empty columns, an error or a second call returns `None`, and the next `next()` drops untaken columns). `Batch::diagnostics` also receives messages from those columns (such as a missing `taxdb` warning when plural taxonomy names are requested), and a batch fails if a requested column fails in the report (for example, `sallacc` on a subject defline without an ID).
    - **Fields already in `HspRecord`:** `HspRecord` already holds 24 `-outfmt 6` fields (`Column::in_record`): the 12 `std` columns (`qaccver`, `saccver`, `pident` via `percent_identity()`, `length`, `mismatch`, `gapopen`, `qstart`, `qend`, `sstart`, `send`, `evalue`, `bitscore`), `ppos` (via `percent_positives()`, unrounded), and `score`, `nident`, `positive`, `gaps`, `qlen`, `slen`, `qframe`, `sframe`, `sstrand`, `qseq`, `sseq`. `ColumnValues` holds the other 26, as far as you named them (`get` returns `None` for any other column): `ColumnData::Int(Vec<Option<i64>>)` (`None` for `N/A`) for `qgi`, `sgi`, `staxid`, `qcovhsp`, `qcovs`, and `qcovus`, and `ColumnData::Text(TextColumn)` (raw report bytes; `N/A` stays text; lists keep `;` or `<>` separators) for the remaining 20 (titles, taxonomy names and `staxids`, `frames`, `btop`, and the other ID forms). Titles and taxonomy come from a database: for subject records (`Inputs::new`) they are `N/A`.
    - **`qcovs` and `qcovus` across batches:** Because each batch searches only its own queries, a batch asking for `qcovs` or `qcovus` outside `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx` can be refused for a query that matches two sequences with matching IDs when only a later batch shows that they are copies of one record. Ask without those two columns, or write them in a `-outfmt 6` report with `run` or `run_collect`.
    ```rust
    use losat::api::{
        read_inputs, run_batches, validate, Column, ColumnData, Columns, Inputs, Program,
    };

    fn batch_titles() -> Result<(), Box<dyn std::error::Error>> {
        let search = validate(Program::Blastp, &[])?;
        let query = std::fs::read("query.faa")?;
        let (queries, _) = read_inputs(&search, &query, b"")?;
        let title = Column::from_name("stitle").expect("a column");
        let mut batches = run_batches(&search, Inputs::database(&queries, "swissprot"))?
            .with_columns(Columns::parse(["stitle"])?);
        while let Some(batch) = batches.next() {
            let batch = batch?;
            let columns = batches.take_columns().expect("asked for");
            if let Some(ColumnData::Text(titles)) = columns.get(title) {
                for (hsp, title) in batch.hsps.iter().zip(titles.iter()) {
                    println!("{:e} {}", hsp.e_value, String::from_utf8_lossy(title));
                }
            }
        }
        Ok(())
    }
    ```
  - `run(&search, inputs, &mut reports, &mut diagnostics)`: streams reports to writers.
  - `run_to_file(&search, inputs, outfmt, path, &mut diagnostics)`: writes `-out` (required for `-outfmt 13` and `14` side files).
  - `run_collect_written` / `run_batches_written`: `run_collect` / `run_batches` whose error is a `Failed` (`error`; `reports`, the bytes written to each requested format before it, empty for a format whose search did not start; `diagnostics`), what `run`'s writers hold at that error (`run_batches_written` writes no report, and its error of the query batch size from the environment, `BATCH_SIZE` or blastn's `CHUNK_SIZE`, comes without the run's warnings before it); a batch that fails leaves what it wrote before its error in `Batches::failed_diagnostics()`.
  - `open_session(&search, database, &mut diagnostics)`: opens a BLAST database once for searching other queries across calls. Returns a `Session` with `run`, `run_collect`, `run_to_file`, `batches`, `run_collect_written`, and `batches_written`, giving the same results and errors as the matching free functions; dropping it closes the database.
    - **Queries:** `Queries::new(&queries)`, `Queries::packed`, `Queries::pssm`, and `Queries::msa` (the query side of `Inputs`), or `records.queries()` for `InputRecords` from `read_input_records`; `Queries` also has `named(query_name)`, `phi_pattern`, `query_end`, and `subject_rows`.
    - **When to use it:** a session helps when the next query depends on the last result. When all queries are known at the start, make one call with all of them: for short queries it is much faster (1,000 `blastp` queries of 50 to 150 letters on a 10 MB database at 1 thread took 7.8 s in one call and 30 s one by one, with a session or without), and the longer the queries, the smaller the gain. In `deltablast` with `-num_iterations 0`, one call is not the same as one call per query: only the first query of each batch of up to 10,000 letters goes on after round 1 ([Rounds and PSSMs](../programs/deltablast.md#rounds-and-pssms)). Set `-num_iterations` above 1, or search the queries one by one, to give every query its rounds.

      A session saves only the opening (about 0.1 ms a call for a database of one volume, and about 7 ms for one of 256 volumes; in `deltablast`, also the opening of its domain database) and, in `rpsblast`, `rpstblastn` and `deltablast`, the check of the parts of the profile files that earlier calls have used. It does not speed up the search itself or keep threads between calls.
    - **State and disk changes:** options, database, configuration files, `BLASTDB`, and the working directory where the name is looked up are fixed at opening. Configuration-file messages go once to the opening's `diagnostics`, not to the calls. A relative directory in `BLASTDB` follows the working directory, so changing directories can stop a call from finding its files. If the database changes on disk, the next call opens it again; a call already running does not notice the change (but a running call of `rpsblast`, `rpstblastn`, or `deltablast` can read profile files that have changed). In `deltablast`, a session also keeps its domain database (`-rpsdb`) open between calls and opens it again when its files change on disk; a missing `-rpsdb` fails in the first call, not in `open_session`.
    - **Errors and threads:** a failed call leaves the session usable. A session runs one call at a time (`&mut self`); several sessions can search at the same time.
    ```rust
    use std::collections::HashSet;
    use std::io::Write as _;
    use losat::api::{open_session, read_fasta, validate, FastaRecord, Program, Queries, Role};

    fn walk_db() -> Result<(), Box<dyn std::error::Error>> {
        let search = validate(Program::Blastp, &["-evalue", "1e-5"])?;
        let mut queries = read_fasta(Program::Blastp, Role::Query, &std::fs::read("seed.faa")?)?;
        let mut seen = HashSet::new();
        let mut diagnostics = Vec::<u8>::new();
        let mut session = open_session(&search, "db", &mut diagnostics)?;
        for _ in 0..5 {
            let outcome = session.run_collect(Queries::new(&queries), &["6"])?;
            std::io::stdout().write_all(&outcome.reports[0].bytes)?;
            let Some(hit) = outcome.hsps.iter().find(|h| !seen.contains(&h.s_idx)) else { break };
            let Some(aligned) = hit.subject_aligned.as_deref() else { break };
            seen.insert(hit.s_idx);
            let seq: Vec<u8> = aligned.bytes().filter(|&b| b != b'-').collect();
            queries = vec![FastaRecord::new("Query_1", hit.subject_id.as_bytes(), &seq)];
        }
        Ok(())
    }
    ```
- **Messages of a query:** `query_messages` holds what the search says about single queries, whichever formats the call asks for. Each `QueryMessage` has `q_idx`, `round`, `severity` (`MessageSeverity`, so far always `Warning`) and `text` (without the query ID); `messages_of(&query)` of the `Outcome` or `Batch` returns one query's. `None` in `query_stats` means not searched (the message says why, if there is one); a searched query has statistics even without hits and may have messages too (an `O` of a protein query replaced by `X`, a database that an ID list left empty). In `deltablast`, a query without letters or of `X` only ends the search with an error instead.

  Some queries that were not searched have no message: a `blastx`, `tblastx` or `rpstblastn` query with nothing left after translation and masking (all `N`, shorter than 3 letters, or masked whole) when another query of its query batch was searched, and a record skipped where `-query_loc` starts more than one letter past its end. Against a profile database of several volumes, such as CDD, `Rpsblast` and `Rpstblastn` give no query messages, as in NCBI BLAST+. Other warnings, such as the reader's, are in `diagnostics` only.

  `psiblast` gives a query's messages again in each round (`messages_of(&round)` for a `round` of `QueryHits::rounds()`). `deltablast` gives messages in round 1 only: an `O` replaced by `X` has none there, and the reset of `-comp_based_stats` `2` or `3` has one, at the first query searched. In `psiblast`'s pattern search (`Inputs::phi_pattern`) the hits of a query that follows records without letters are under the first of these. Messages before an error are in `Failed::query_messages` (`run_collect_written`; empty on `run_batches_written`) and `Batches::failed_query_messages()` (the batch that failed).
  ```rust
  fn inspect_queries(outcome: &losat::api::Outcome) {
      for query in outcome.queries() {
          if query.stats.is_none() {
              println!("query {}: not searched", query.q_idx);
          } else if query.hsps.is_empty() {
              println!("query {}: searched, no hits", query.q_idx);
          }
          for m in outcome.messages_of(&query) {
              println!("  query {} round {} ({:?}): {}", m.q_idx, m.round, m.severity, m.text);
          }
      }
  }
  ```
- **Tools:** `run_makeblastdb`, `run_blastdbcmd`, `run_dustmasker`, `run_segmasker`, `run_windowmasker`, `run_convert2blastmask`, `run_makembindex`, `run_makeprofiledb`, `run_blastdb_aliastool`, `run_blastdbcheck`, `run_blast_formatter`, and `run_rpsbproc` take CLI words and caller streams (a reader for stdin, writers for output and messages) with the same results as the `losat` command, except that `-xmlhelp` is refused; `-h`/`-help` writes help to output and returns `Ok(())` (CLI exit `0`), whereas `validate` returns help as `Error::Argv`. The reader holds what the CLI takes on stdin, such as the profile file list of `makeprofiledb -in -` or, for `rpsbproc` without `-i`, an `rpsblast` or `rpstblastn` `-outfmt 11` archive (`-d` sets the domain data folder). If reading that archive fails, `run_rpsbproc` returns an error; the command line ends the input there. By default `run_blastdbcheck` checks a random sample of up to 200 sequences in each volume, and `-full` checks every sequence. A database that fails the check returns an error whose message can be empty, and your output writer holds the report.
- **Errors and output:** Never writes to process stdout/stderr; stderr bytes return in `Outcome::diagnostics` and `Batch::diagnostics`. `losat::api::Error` returns raw failure bytes in `message()` (excluding pre-failure warnings, which `run` and `run_to_file` write to `diagnostics` and a `Failed` holds; `Search::read_strategy`'s error holds an imported strategy's warnings before it) and `U+FFFD`-replaced text (one `U+FFFD` per maximal ill-formed subpart) in `to_string_lossy()` and `Display`: `Error::Argv` holds CLI stderr (NCBI short usage, 72 `=`, blank line, two error lines; with `-logfile`, a run returns usage, `Error in command-line arguments. See error logs for more details.`, and `=` while writing the two error lines to `-logfile`, whereas `validate` opens no file and returns the non-`-logfile` text); NCBI search errors keep trailing newlines; input, tool, and fatal startup (`Critical: ...`) errors strip trailing newlines; LOSAT refusals omit `Error: ` (kept after `read_strategy`'s warnings, as on the command line) and the trailing newline. `Error::exit_status()` returns an `i32`, the exit status with which the `losat` command ends for the same failure, so a program replacing a CLI call with the library can exit with that status; the `Error` variant does not tell it (an unknown option and an `-outfmt` number out of range both give `Error::Argv`, with 1 and 255). For a failure that NCBI BLAST+ reports too, the status is NCBI BLAST+'s and follows which part of NCBI BLAST+ reports the failure (for a tool, the tool's own); it is 1 for a search option's value or search input that the reader refuses (such as a line that is not sequence data) and for LOSAT's own refusals, including those only the library makes (such as an option the library does not take). For a search, 2 is for a database that does not open or a configuration file (`-conffile`) that does not parse, and 3 is for the engine (also for a `-query_loc` range not in the query, a query without letters, or a missing `rpsblast` database). A search gives 4 for running out of memory; 6 for output that is not written, including a message that the `-logfile` file does not take (where NCBI BLAST+ exits without error) and a report that the writer given to `run` does not take; and 255 for any other failure, such as an `-outfmt` number out of range or a `-conffile` that does not open. A negative value -N means the CLI is ended by signal N: a tabular report (`-outfmt` 6, 7, 10) that the file of `run_to_file` does not take (for example, on a full disk) gives -6 (SIGABRT). The help text that `-h`, `-help`, or `-help-full` gives as an error of a search has 0 (the CLI prints it and succeeds).
- **HSPs and IDs:** HSP numbers are unrounded engine values matching `-outfmt` columns (read formatted text from reports); in `rpsblast` and `rpstblastn`, `num_positives` counts identities (`num_ident`), as in their tables. `query_id` and `subject_id` (`Id`) hold raw `qaccver` and `saccver` bytes (when `saccver` lookup fails: query-rule ID, or first title word for database sequences); `Id` omits `Display` (`to_str()` for UTF-8, `to_string_lossy()` for `U+FFFD`).

  In `psiblast` and `deltablast`, each `HspRecord` carries its `round`, the rounds of a query follow one another in `hsps` (the reports of `deltablast -num_iterations 0` write round 1 of every query of a batch first), and `rounds` holds per-round statistics and convergence. In `deltablast`, domain hits added by `-show_domain_hits` (with a database only, as on the command line) are in the reports only, not in `hsps`, `query_stats`, or `rounds`.
- **Description table values:** with `Inputs::subject_rows(true)`, `run_collect` and `run_batches` give each subject of `QueryHits::subjects()` its row of NCBI's description table, which `Outcome::subject_row(&subject)` (`Batch::subject_row` for a batch's subject) looks up when called: a reference to a `TableRow` of the result, with the table's columns Max Score, Total Score, Query Cover, E value and Per. Ident (as NCBI's Web table names them; `-outfmt 0 -sorthits` writes them as "Score (Bits)", "Total Score", "Query cover", "E Value" and "Max Ident", the identity as a whole number): `max_score`, `total_score`, `e_value` and `percent_identity` unrounded, `query_cover` a whole percent (99 where the rounded value is above 100; `None`, with the text `N/A` that `-outfmt 6`'s `qcovs` has there without `-query_loc`, for a query record without letters, which the PHI-BLAST round names where such a record comes before the query it searched); `TableRow::text()` gives the others as NCBI writes them. They are the values that `-outfmt 0 -sorthits` writes for the same search, whatever the formats. Of two HSPs of one bit score, the row shows the one that `-sorthits` and `-sorthsps` put first in `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`; `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` sort nothing by them, and their rows show the first in hit-list order. Subjects that the table shows in one row each carry that row, whatever the formats: those whose HSPs follow each other in the order in which the table reads them (the search's, or that of `-sorthits` and `-sorthsps`), and whose Seq-align ids NCBI BLAST+ takes for one sequence (copies of one record in two databases, or `gb|X00001|` and `gb|X00001.1|`). In `blastn`, `blastp`, `blastx`, `rpsblast`, `rpstblastn`, `tblastn` and `tblastx`, only copies of one database record that follow each other share a row: `gb|X00001|` and `gb|X00001.1|`, and two `-subject` records, each have a row of their own. A subject whose HSPs are in more than one row has the first of them. Each `psiblast` or `deltablast` round's subject carries that round's values, and in `psiblast`'s PHI-BLAST round (`Inputs::phi_pattern`), which has a table per pattern occurrence, those of its occurrence (`HspRecord::occurrence`); `percent_identity` is 0 there, because NCBI's PHI-BLAST search counts no identities for the table to read (the HSP records count those of the alignment). The row is `None` where the call does not ask (`run` and `run_to_file` hand over no records), where NCBI's table has no row for the subject (its read of the subject's HSPs fails), and for a subject of another result. Query Cover divides by the length of the query record (the report's `Length=` line; with `-parse_deflines`, for an id that several records have, the first one's), not by the `-query_loc` range as `-outfmt 6`'s `qcovs` and `HspRecord::query_length` do (a 100-letter HSP of `-query_loc 1-100` on a 200-letter record: 50 here, 100 in `qcovs`); it is rounded, where `qcovs` adds 0.5 only below 99, so a cover from 99.5 % to below 100 % is 100 here and 99 there. Where the table shows in one row subjects whose Seq-ids match but which are not one FASTA id (`-subject` records under `-parse_deflines`, such as `emb||X` and `gb||X`, outside `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`), each of them has the row's cover, of the HSPs of all of them, where `qcovs` writes that cover on the rows of the first and `N/A` on those of the later ones.

## Differences from the command line

- Refuses `-export_search_strategy` (written by the CLI and LOSAT Web).
- `FastaRecord::new` carries no raw definition line, writing `>` and the title in `-outfmt 11`, unlike `read_fasta` ([Differences from NCBI BLAST+](../differences.md#the-library)).
