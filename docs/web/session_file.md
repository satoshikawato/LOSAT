# LOSAT Web session file (container 1, schema 1)

A session file saves the completed runs of a LOSAT Web working session, so that they can be opened again later, in
another tab or browser, **without searching again** (design §12.2). This document is the format's contract. In
`web/app/src`, `domain/saved-session.ts` has the types, the limits, the checks and the writer,
`domain/saved-session-reader.ts` reads a file, `domain/saved-hsp-records.ts` checks the HSP records of a run,
`infra/browser/compression.ts` does the gzip, and `SavedRunStore` of `ports/data.ts` reads and stores the runs' outputs.

## What it holds, and what it never holds

It holds, for each completed run:

- what was searched: the RunSnapshot (`domain/run.ts`) without the bytes of its inputs;
- what happened: the RunRecord fields that Run details shows;
- every stored output **byte for byte**: outfmt 0, 6 and 7, the output of the run's own `-outfmt`, the archive (from
  which other formats are made), the HSP records (ABI stream 1, `docs/web/abi_v2.md` §8) and the diagnostics (stream 3);
- the files that the run made besides its outputs (such as that of `-logfile`), and the text that it printed in place of
  a search (`-h`, `-help`, `-version`).

When the candidates and their notes are included, it also holds those of the saved runs.

It never holds the input FASTA, a database, a file of `-in_pssm` or `-in_msa`, a WindowMasker counts file or a registry
file. It names an input by its name, size and SHA-256, and the other files by what the run kept of them. It holds no
storage path, and no ID of a run, a group, a revision or a source: references inside the file are positions in it. The
number of the makeblastdb run that made a database (`madeBy`) is left out, because the file does not hold that run.
Queued, running, cancelled and failed runs are not saved.

The HSP records hold the aligned sequences, and argv and names are saved as they are: a session file is not free of the
user's data.

- File name: `losat-session-YYYYMMDD-HHMMSS.losat-session.gz` (local time of saving); it never names an input. Media type
  `application/gzip`.
- Compression: one gzip member, written with the browser's `CompressionStream('gzip')` and read with
  `DecompressionStream('gzip')`.

## The container (the bytes inside the gzip)

```
LOSAT-WEB-SESSION 1\n
manifest <n>\n <n bytes: the manifest, JSON, UTF-8> \n
run1.out0 <n>\n <n bytes> \n
run1.out6 <n>\n <n bytes> \n
run1.out7 <n>\n <n bytes> \n
run1.outcustom <n>\n <n bytes> \n        (only when the run's `blocks` has `outcustom`)
run1.arch <n>\n <n bytes> \n             (only when the run's `blocks` has `arch`)
run1.hits <n>\n <n bytes> \n
run1.diagnostics <n>\n <n bytes> \n
run1.printed <n>\n <n bytes> \n          (only when the run has `printed`)
run1.file1 <n>\n <n bytes> \n            (one for each item of the run's `files`: file1, file2, ...)
run2.out0 <n>\n ...                      (the runs in the manifest's order)
candidates <n>\n <n bytes: JSON> \n      (only when the manifest's `candidates` is true)
LOSAT-WEB-SESSION-END\n
```

- The first line names the container and its version.
- A block is a header line `<name> <length>` (a decimal length without leading zeros), then exactly `<length>` bytes,
  then one line feed. The blocks come in this order; one that the manifest gives is present even when it is empty
  (length 0), and its length must be the manifest's.
- The first line, the header lines and the end line are at most 64 bytes, without the line feed.
- `run<K>` is the 1-based position of the run in the manifest's `runs`.
- Nothing follows the end line.

| Block | Contents |
|---|---|
| `out0`, `out6`, `out7` | outfmt 0, 6 and 7, which every run writes |
| `outcustom` | the output of the argv's own `-outfmt` (stream 4) |
| `arch` | the archive (stream 13) |
| `hits` | the HSP records, one JSON object on each line (stream 1) |
| `diagnostics` | what the run wrote to the command line's standard error (stream 3) |
| `printed` | the text of the help or the version |
| `file<k>` | the bytes of the `k`th file of `files` |

## The manifest

A JSON object. Every field below is required unless it is marked optional, and an optional field without a value is left
out. **A field that is not listed is refused**: a later change takes a new schema. Numbers are whole numbers from 0 to
2^53 - 1 unless said otherwise; times are milliseconds since the epoch; a SHA-256 is 64 lower-case hex digits.

| Field | Value |
|---|---|
| `format` | `"losat-web-session"` |
| `schema` | `1` |
| `app` | `{ "version", "build" }`: the version of the LOSAT Web that saved the file, and the commit of its build |
| `savedAt` | when the file was saved |
| `candidates` | `true` when the file has a candidates block, else `false` |
| `runs` | 1 to 1,000 runs |

A run:

| Field | Value |
|---|---|
| `number` | the run's number in the session that saved it (1 or more) |
| `program` | `blastn`, `blastp`, or another program of `domain/programs.ts` |
| `task` | optional; the run's task: 1 to 64 letters, digits, `_` and `-`, beginning with a letter or a digit |
| `title` | optional; the Job Title (not empty) |
| `argv` | the run's argv: `[program, "-query", <name>, "-subject", <name>, options...]`, with `-in_pssm` or `-in_msa` in place of `-query` for a run with `queryFile`, and `-db` in place of `-subject` for one with `database`. The names are those of `query` (or `queryFile`) and `subject`; the word after `-db` is not compared with the database's name, which the argv may quote |
| `requestedThreads` | `"auto"`, or 1 or more |
| `queuedAt` | when it was queued |
| `dryRun` | optional; `true` for a run of `-dryrun` |
| `prints` | optional; `"help"` or `"version"` for a run that prints it in place of a search |
| `group` | optional; `{ "index", "position", "size" }`, each 1 or more: the runs with the same `index` were queued together as separate searches; `position` is at most `size` |
| `query`, `subject` | the inputs (below). The records of `query` are empty in a run with `queryFile`, and those of `subject` in a run with `database` |
| `queryFile` | optional; `{ "flag", "name", "size" }`: the file of `-in_pssm` or `-in_msa` |
| `database`, `filteringDb` | optional; the database of `-db`, and that of BLASTN's `-filtering_db` (below) |
| `windowMasker` | optional; the counts file of the run: `{ "name", "size", "lastModified" }`, and optionally `origin` (below) |
| `conffile` | optional; the file of `-conffile`: `{ "name", "fileName", "size", "sha256" }`: the name in the argv, and that of the chosen file |
| `record` | the RunRecord (below) |
| `result` | what the run's outputs hold (below) |
| `blocks` | the length of each stored output: `out0`, `out6`, `out7`, `hits` and `diagnostics`, and `outcustom` and `arch` where the run stored them |
| `files` | the files that the run made, each `{ "name", "size" }` and optionally `option`: `logfile`, `export_search_strategy`, `out_pssm` or `out_ascii_pssm` |
| `printed` | optional; the length of the text that the run printed, only with `prints` |

An input:

| Field | Value |
|---|---|
| `name` | the name in the argv |
| `sha256`, `size` | of the bytes that the engine searched |
| `records` | columns `{ "id", "length" }` of equal length: element `k` is the ID (it may be empty) and the length of the record at position `k`, the `q_idx` or `s_idx` of the HSP records |
| `assembled` | optional; `true` when the input was made of parts |
| `from` | optional; the parts, each `{ "name", "records", "leftOut", "leftOutCount" }`: the records that the input has of it, and of those that were left out the first IDs and the number. The `records` of the parts add up to the records of the input |

A database: `name`, `kind` (`nucleotide` or `protein`), `fileCount`, `totalBytes`, `taxdb` and `sqlite` (each `true` or
`false`), and optionally `folder`, `blastdbEnv` and `filterFiles` (each `{ "flag", "name", "size" }`).

An `origin` of a counts file: `{ "kind": "downloaded", "taxid", "url", "lastModified" }`, or
`{ "kind": "made", "taxid", "made" }` with `made` = `{ "run", "argv", "inputs", "engineBuild", "madeAt" }` and `inputs` a
list of `{ "name", "size" }`.

`record`, each field optional:

| Field | Value |
|---|---|
| `runtimePath` | `threaded`, `serial` or `fake` |
| `threads` | 1 or more |
| `fallbackReason`, `engineBuild` | text |
| `runtimeGeneration` | a number |
| `memory` | `{ "linearBytesBefore", "linearBytesAfter", "instanceRuns" }` |
| `subjectRetained` | `true` or `false` |
| `messages` | where the run's messages went: `diagnostics`, `logfile` or `nowhere` |
| `readRecords` | `query` and `subject`, each optional, as `records` of an input: the records as the engine read them, where that is not the input's table. The HSP records and the candidates then count these |
| `shownIds` | `{ "query", "subject" }`, the ID that the outputs show for each record, and optionally `subjectLengths`, an object from the position of a subject record to its length in the outputs |
| `windowMasker` | `{ "name", "size", "sha256", "retained", "loadMs" }` and optionally `origin`; `loadMs` need not be a whole number |
| `startedAt`, `endedAt` | times |
| `phaseTimes` | `preparing`, `running` and `finalizing`, each an optional time |

The `error` and `diagnostics` of a RunRecord belong to failed runs and are not fields of the file.

`result`:

| Field | Value |
|---|---|
| `hitCount` | the number of HSP records; at most 2^31 - 1, and no more than the block `hits` can hold (200 bytes for each) |
| `failed` | the outputs that the run could not write, each once as `{ "output", "error" }`: `output` is 0, 6, 7 or 4 (the argv's own `-outfmt`), whose block is there and empty; `error` says where its error is: `diagnostics`, `logfile`, `nowhere` or `run` |
| `archiveLost` | optional, only without a block `arch`: `{ "reason": "storage-full" }`, or `{ "reason": "failed", "error" }` |

## The candidates block

`{ "candidates": [...] }`. Each candidate has these fields, all required:

| Field | Value |
|---|---|
| `run` | the 1-based position of its run in the manifest's `runs` |
| `query`, `round`, `rank` | its HSP: the query record (`q_idx`), the round (0 for a run without rounds) and the rank within the two |
| `role` | `query` or `subject`: the record of the HSP that the candidate is of |
| `region` | `hit`, `flanked` or `whole` |
| `flanks` | `{ "left", "right" }` |
| `note` | the user's note; it may be empty |
| `order` | its place in the list of candidates: 0 to n - 1, each once |

One HSP is there at most once for each role. Whether the run has an HSP of that query, round and rank is known only from
its HSP records, so the reader of the file looks it up after the runs are stored.

## Limits

A file over a limit is refused, and a session over one is not saved: saving makes the same checks as opening.

| Item | Limit |
|---|---|
| manifest block, candidates block | 64 MiB each, refused from the header line, before the block is read |
| files that the runs made and texts that they printed | 256 MiB together, since the page holds them in memory |
| stored outputs | no fixed limit: they are compared with the free storage before the first is stored |
| first line, header lines, end line | 64 bytes |
| runs | 1,000 |
| argv | 1,000 words of at most 10,000 characters |
| title, record ID | 10,000 characters |
| versions, builds, fallback reason, URL, folders of a database | 10,000 characters |
| names of files, inputs and databases | 1,000 characters |
| parts of an input, filter files of a database, files that a run made | 10,000 each |
| candidates | 1,000,000; a note at most 100,000 characters |
| one HSP record | 2^29 - 24 bytes, the longest text that Chromium holds |

## Opening

The file is read in pieces, and only the manifest, the candidates and the `printed` and `file<k>` blocks are held in the
page. The stored outputs go to the Data worker piece by piece (`SavedRunStore`):

1. `openSavedRuns` compares the bytes of all the runs with the free storage, and refuses the file before anything is stored
   when they do not fit. Where the browser does not say how much is free, the load goes on, and a full storage ends it.
2. `appendSavedRun` stores the bytes of a run, and refuses another order of blocks or more bytes than the manifest gives. The
   page waits for each call before the next, so that the file does not pile up in memory.
3. `checkSavedRun` checks after the last block of a run that every block is whole, then its HSP records one by one, as the
   JSON of their lines, before anything makes typed arrays of them (which would wrap a number that is too large).
4. `takeSavedRuns` makes the runs readable, all in one step, once every run has passed and the end line was read.

**The load is all or nothing.** Until the last step no result of the file can be read; after a refusal, a failure or a
cancel, `discardSavedRuns` removes what was stored, and the runs that the session had are as they were.

**Nothing is searched.** The runs get new run IDs. The argv of a file is shown and copied, never run by itself.

### What is refused

The message says what is wrong and where, for example `runs[1].query.sha256`:

- a file that is not gzip, or whose gzip data is damaged, cut short or followed by other data;
- another first line, or a container or a schema of a newer LOSAT Web;
- a manifest or a candidates block that is not UTF-8 JSON, has a missing or an unknown field or a value of another type, or
  is over a limit;
- a block that is missing, repeated, out of order, or longer or shorter than the manifest gives (no more bytes are taken
  than it gives, whatever the gzip data would still inflate to), a file that ends before its end line, or bytes after it;
- HSP records that the run cannot have: another number than `hitCount`; a line that is not a JSON object; a field that is
  missing or of the wrong type; an `index` outside 0 to `hitCount` - 1, or repeated; a query or subject record that the run
  does not have (for a database, an OID over 2^31 - 1); a coordinate below 1; a frame other than null or -3 to 3 without 0;
  ranks of a query and round that are not exactly 0 to n - 1; a byte range outside its output. A field that a later ABI
  adds is left alone;
- candidates that name a run, a query record or a rank that the file does not have, or the same HSP twice.

Text of the file (names, IDs, titles, argv, notes) is untrusted: it is shown as text, never as HTML or as a link.

## The original files

The outputs and the HSP records need no other file. What reads the letters of the original records needs the original
FASTA again. The file does not hold the SHA-256 of each record, and of the records that were left out it names only the
first, so an original is told by the SHA-256 of the whole input: the input that is made again must have the `sha256` of
the saved one.
