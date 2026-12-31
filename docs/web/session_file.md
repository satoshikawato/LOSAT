# LOSAT Web session file (container 1, schema 1)

A session file saves the completed runs of a LOSAT Web working session, so that they can be opened again later, in
another tab or browser, **without searching again** (design §12.2). This document is the format's contract. In
`web/app/src`, `domain/saved-session.ts` has the types, the limits, the checks and the writer,
`domain/saved-session-blocks.ts` checks the blocks, `domain/saved-session-open.ts` opens a file (`openSession`) with
`domain/saved-session-reader.ts`, `domain/saved-session-parts.ts` holds what the page keeps of it,
`domain/saved-session-runs.ts` turns the runs of a session into a manifest and back (its tables of fields say of every field
of a run whether the file has it),
`infra/browser/compression.ts` does the gzip, and `SavedRunStore` of `ports/data.ts` reads and stores the runs' outputs.

On the page it is saved with "Save session" and opened with "Open session…", on the line of the heading "Results"
(`ui/SessionFileActions.vue`; `application/session-file.ts` has the state and Cancel, `application/session-file-work.ts` the
work, which loads when one of them starts, and `application/session-file-words.ts` what the page says of it). Opening adds the runs of the file after those of the page and replaces none; a run
whose number is taken gets the next free one, and the page says which. After both, the page lists what the file does not have:
runs that did not complete, runs of the tools, databases, files of options, and outputs that blast_formatter made. A search
that could not be saved is named with the reason. While a file is saved or opened, the page shows the per cent, the size of the
session and Cancel, which ends the wait at once, also for a call that does not answer: nothing is saved then, or no run is added,
and what was stored is removed.

## What it holds, and what it never holds

It holds, for each completed search:

- what was searched: the RunSnapshot (`domain/run.ts`) with **the text of its inputs**, exactly the bytes that the engine
  searched. The text can be left out when the file is saved; the file then names each input by its size and SHA-256;
- what happened: the RunRecord fields that Run details shows;
- every stored output **byte for byte**: outfmt 0, 6 and 7, the output of the run's own `-outfmt`, the archive, the HSP records (ABI stream 1, `docs/web/abi_v2.md` §8), the values of the subjects
  (stream 15) and the diagnostics (stream 3);
- the bytes of its `-conffile`, where the session still has them (for the formats made of the run);
- the files that the run made besides its outputs (such as that of `-logfile`), and the text that it printed in place of
  a search (`-h`, `-help`, `-version`).

An input that several runs searched, its table of records, and the list of the files of a database are in the file once.

What a run only names, the file only names too, by the marks that the run keeps: a database (names, sizes and times of its
files), a WindowMasker counts file, and the files of `-in_pssm`, `-in_msa`, `-phi_pattern`,
`-import_search_strategy` and the ID lists. It holds no storage path, and no ID of a run, a group, a revision or a source:
references inside the file are positions in it. The number of the makeblastdb run that made a database (`madeBy`) is left
out, because the file does not hold that run. Runs of the tools (makeblastdb, WindowMasker, blast_formatter, ...) and
queued, running, cancelled and failed runs are not saved.

**What an opened run is without** (`notInFile` gives it as data, for the page to say on saving and on opening):

- a run of `-db`: its database. No other formats are made of its archive, no letters of its sequences are read, and
  Descriptions gives no title for a subject past those of the stored outfmt 0;
- a run whose texts were left out: what reads the letters of its records. The same holds for a text in the file in which this
  LOSAT Web reads other records than the run searched ("Opening", step 5); `notInFile` then also says why;
- outputs that blast_formatter had made of it in the session: only their number is in the file (`madeOutputs`). Of a run
  whose sequences are in the file they can be made again; of a `-db` run only with its database;
- the files that its options name, which searching it again reads: `-in_pssm`, `-in_msa`, `-phi_pattern`, the ID lists,
  `-import_search_strategy`, the WindowMasker counts, the database of `-filtering_db`, and a `-conffile` that the session no
  longer had. "Edit Search" asks for them.

A database that a makeblastdb run of the page made is on no disk: on saving, the page says to download its files to keep it.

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
input1 <n>\n <n bytes> \n                (one for each item of `inputs` with `held`)
table1.ids <n>\n <n bytes> \n            (one for each item of `tables`)
table1.lengths <n>\n <n bytes> \n        (only when the table has `lengths`)
run1.out0 <n>\n <n bytes> \n
run1.out6 <n>\n <n bytes> \n
run1.out7 <n>\n <n bytes> \n
run1.outcustom <n>\n <n bytes> \n        (only when the run's `blocks` has `outcustom`)
run1.arch <n>\n <n bytes> \n             (only when the run's `blocks` has `arch`)
run1.hits <n>\n <n bytes> \n
run1.scores <n>\n <n bytes> \n
run1.diagnostics <n>\n <n bytes> \n
run1.found <n>\n <n bytes> \n            (only when the run's `shownIds` has `found`)
run1.conffile <n>\n <n bytes> \n         (only when the run's `conffile` has `held`: `true`)
run1.printed <n>\n <n bytes> \n          (only when the run has `printed`)
run1.file1 <n>\n <n bytes> \n            (one for each item of the run's `files`: file1, file2, ...)
run2.out0 <n>\n ...                      (the runs in the manifest's order)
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
| `input<k>` | the text of an input |
| `ids` | the ID of each record of a table as the engine wrote it, each followed by a line feed |
| `lengths` | the length of each record, a 64-bit little-endian floating-point number |
| `out0`, `out6`, `out7` | outfmt 0, 6 and 7, which every run writes |
| `outcustom` | the output of the argv's own `-outfmt` (stream 4) |
| `arch` | the archive (stream 13) |
| `hits` | the HSP records, one JSON object on each line (stream 1) |
| `scores` | the values of the subjects, one JSON object on each line (stream 15) |
| `diagnostics` | what the run wrote to the command line's standard error (stream 3) |
| `found` | the positions, from 0, of the subject records that the run found as queries, rising, each a 64-bit little-endian floating-point number |
| `conffile` | the bytes of the file of `-conffile` |
| `printed` | the text of the help or the version |
| `file<k>` | the bytes of the `k`th file of `files` |

## The manifest

A JSON object. Every field below is required unless it is marked optional, and an optional field without a value is left
out. **A field that is not listed is refused**: a later change takes a new schema. Numbers are whole numbers from 0 to
2^53 - 1 unless said otherwise; times are whole milliseconds since the epoch, negative before it, at most 8.64e15 either way
(what a Date holds); a SHA-256 is 64 lower-case hex digits.

| Field | Value |
|---|---|
| `format` | `"losat-web-session"` |
| `schema` | `1` |
| `app` | `{ "version", "build" }`: the version of the LOSAT Web that saved the file, and the commit of its build |
| `savedAt` | when the file was saved |
| `inputs` | the texts of the inputs, each `{ "sha256", "size", "held" }`; `held` is `true` when the file has the text |
| `tables` | the record tables, each `{ "records", "ids", "lengths" }`: the number of records, the bytes of the block of their IDs, and whether the table has their lengths |
| `databaseFiles` | the lists of the files of the databases, each a list of `{ "name", "size", "lastModified" }` |
| `runs` | the runs, one or more |

A run:

| Field | Value |
|---|---|
| `number` | the run's number in the session that saved it (1 or more), another one for each run. An opened run keeps it, or gets the next free one where the session has a run of that number |
| `program` | `blastn`, `blastp`, or another program of `domain/programs.ts` |
| `task` | optional; the run's task: 1 to 64 letters, digits, `_` and `-`, beginning with a letter or a digit |
| `title` | optional; the Job Title (not empty) |
| `argv` | the run's argv. Its first five words are those that `buildArgv` (`domain/argv.ts`) gives for the program and the names of the inputs: the program, `-query` (`-in_pssm`, `-in_msa`) and its file, `-subject` or `-db` and its name; without the option and the name of an input that `supplied` names |
| `requestedThreads` | `"auto"`, or 1 or more |
| `queuedAt` | when it was queued |
| `dryRun` | optional; `true` for a run of `-dryrun` |
| `prints` | optional; `"help"` or `"version"` for a run that prints it in place of a search |
| `group` | optional; `{ "index", "position", "size" }`, each 1 or more: the runs with the same `index` were queued together as separate searches; `position` is at most `size`, no two runs of a group have the same, and all have the same `size` |
| `query`, `subject` | the inputs (below). The records of `query` are empty in a run with `queryFile`, and those of `subject` in a run with `database` |
| `queryFile` | optional; `{ "flag", "name", "size", "sha256" }`: the file of `-in_pssm` or `-in_msa` |
| `optionFiles` | optional; the files of the program's own options, each as `queryFile` |
| `database`, `filteringDb` | optional; the database of `-db`, and that of BLASTN's `-filtering_db` (below) |
| `windowMasker` | optional; the counts file of the run: `{ "name", "size", "lastModified", "ends" }` (`ends`: the SHA-256 of its first and last 64 KiB), and optionally `origin` (below) |
| `conffile`, `strategy` | optional; the file of `-conffile` and that of `-import_search_strategy`: `{ "name", "fileName", "size", "sha256" }`: the name in the argv, and that of the chosen file; `conffile` also has `held`: whether the file has its bytes |
| `supplied` | optional; what the file of `strategy` gave the run: `{ "roles", "program" }`, the inputs that `argv` does not name (`"query"`, `"subject"`, both or none; a database counts as the subject) and the program of the file, which read all inputs of the run, and optionally `queryRange`: `{ "from", "to" }`, the letters of each query that were searched, from 1 (without `to`: to the end) |
| `record` | the RunRecord (below) |
| `result` | what the run's outputs hold (below) |
| `blocks` | the length of each stored output: `out0`, `out6`, `out7`, `hits`, `scores` and `diagnostics`, and `outcustom` and `arch` where the run stored them |
| `files` | the files that the run made, each `{ "name", "size" }` and optionally `option`: `logfile`, `export_search_strategy`, `out_pssm` or `out_ascii_pssm` |
| `printed` | optional; the length of the text that the run printed, only with `prints` |
| `madeOutputs` | optional; how many outputs blast_formatter had made of the run (1 or more) |

An input:

| Field | Value |
|---|---|
| `name` | the name in the argv |
| `plainName` | optional; the name of a compressed file's text |
| `text` | its position in `inputs`, from 1 |
| `records` | the position of its table in `tables`, from 1: record `k` of the table is the `q_idx` or `s_idx` `k` of the HSP records |
| `reader` | `{ "program", "role", "dataLoaders", "parseDeflines" }`: how the engine read the text. `program` is the run's and `role` is `query` or `subject`, as the input's place. Absent only for an input that the run did not have (of `-db`, `-in_pssm`, `-in_msa` or `prints`), whose text and table are empty |
| `assembled` | optional; `true` when the input was made of parts |
| `from` | optional; the parts, each `{ "name", "records", "leftOut", "leftOutCount" }`: the records that the input has of it, and of those that were left out the first IDs and the number. The `records` of the parts add up to the records of the input |

A database: `name`, `kind` (`nucleotide` or `protein`), `fileCount`, `totalBytes`, `files` (the position of the list of its files in
`databaseFiles`, from 1), `taxdb` and `sqlite` (each `true` or
`false`), and optionally `folder`, `blastdbEnv` and `filterFiles` (each `{ "flag", "name", "size", "sha256" }`).

An `origin` of a counts file: `{ "kind": "downloaded", "taxid", "url", "lastModified" }`, or
`{ "kind": "made", "taxid", "made" }` with `made` = `{ "run", "argv", "inputs", "engineBuild", "madeAt" }` and `inputs` a
list of `{ "name", "size" }`; both optionally with `sha256`.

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
| `program` | the program that a run of a search strategy file ran |
| `databaseListApplied` | `true` or `false`: whether an ID list restricted the database |
| `readRecords` | `query` and `subject`, each optional: the positions in `tables` of the records as the engine read them, where that is not the input's table. The HSP records then count these |
| `shownIds` | `{ "query", "subject" }`, the positions in `tables` of the IDs that the outputs show, one for each record that the run searched; and, where the run found subjects as queries, `found`: `{ "records", "count" }`, the position of the table of the IDs and lengths that the outputs show for these, and their number. The block `found` says which they are |
| `windowMasker` | `{ "name", "size", "sha256", "ends", "retained", "loadMs" }` and optionally `origin`; `loadMs` need not be a whole number |
| `startedAt`, `endedAt` | times |
| `phaseTimes` | `preparing`, `running` and `finalizing`, each an optional time |
| `fileWait` | `{ "from", "to" }`, two times: when the run, its engine ended, waited until its files were read again to see whether they had changed. The run's time leaves it out |
| `uncheckedFiles` | the names, one or more, of the files that could not be read again for that. The results name them |

The `error` and `diagnostics` of a RunRecord belong to failed runs and are not fields of the file.

`result`:

| Field | Value |
|---|---|
| `hitCount` | the number of HSP records; at most 2^31 - 1, and no more than the block `hits` can hold (200 bytes for each) |
| `failed` | the outputs that the run could not write, each once as `{ "output", "error" }`: `output` is 0, 6, 7 or 4 (the argv's own `-outfmt`), whose block is there and empty; `error` says where its error is: `diagnostics`, `logfile`, `nowhere` or `run` |
| `archiveLost` | optional, only without a block `arch`: `{ "reason": "storage-full" }`, or `{ "reason": "failed", "error" }` |

## Limits

The limits are what a search or a browser cannot have more of. Names, IDs, words and lists have none of their own.

| Item | Limit |
|---|---|
| manifest block | 16,777,216 bytes (16 MiB), refused from the header line, before the block is read. It is parsed before the browser is asked for the memory of the file; the most of a file made by hand takes some 0.6 GB then. What grows with the records of a run is in blocks: 100 runs of 10,000 records take 0.12 MB, and 100 runs on a database of 3,000 files 0.35 MB |
| the text of one input | 2,145,000,000 bytes, the most that the page searches |
| what the page keeps in memory (texts, record tables, `conffile`, `printed`, `file<k>`) | no fixed one: the browser must give all of it at once, before the first block; where it cannot, the file is refused in a plain sentence with the size. The page does not ask |
| stored outputs | no fixed limit: they are compared with the free storage before the first is stored |
| first line, header lines, end line | 64 bytes |
| one HSP record | 2^29 - 24 bytes, the longest text that Chromium holds |

## Opening

`openSession` reads the file in pieces. In this order:

1. The manifest is checked. The page then gets it (`begin`), and compares the stored outputs with the free storage. It asks the
   user nothing: it shows the size of the session, and Cancel.
2. The browser is asked at once for all the memory that the runs keep in the page, before the first block is read. A file of
   10 MB can state gigabytes: where the tab has no memory for them, the file is refused, and the message gives the size.
3. Each block is checked as its bytes pass (`BlockChecks`), a text against its SHA-256 when it ends. The texts, record tables and
   small files are put together once in the memory that the page keeps; the stored outputs go to the Data worker, one call at a time,
   which keeps those of a run in one file of the browser's storage (making a file takes Firefox some 26 ms).
4. The bytes are read to their end: the end line, and after it gzip's checksum, which alone covers outputs such as outfmt 0.
5. Each text is read by the engine's reader, which also finds the places of the records, which are not in the file. Where it
   does not give the records by which a run counts its hits, or the reader refuses it, that run opens as one whose text was left
   out, and `misread` and `notHeld.why` say why; the other runs are not touched. A later LOSAT that reads an odd FASTA otherwise
   does so, and so does a file made by hand that gives a run the text of another input. The hits and outputs of the run do not
   need the text. A reading that itself fails (no memory, a cancel) ends the opening.

Only then does `openSession` return, and only then may the page take the runs into the session (`takeSavedRuns`, in one step).

**The load is all or nothing.** Until the last step no result of the file can be read; after a refusal, a failure or a
cancel, `discardSavedRuns` (and `deleteRun`, where the runs were taken and the session did not get them) removes what was stored, and the runs that the session had are as they were.

**Nothing is searched.** The runs get new IDs. The argv of a file is shown and copied, never run by itself.

### What is refused

The message says what is wrong and where, for example `runs[1].query.sha256`:

- a file that is not gzip, or whose gzip data is damaged, cut short or followed by other data;
- another first line, or a container or a schema of a newer LOSAT Web;
- a manifest that is not UTF-8 JSON, has a missing or an unknown field or a value of another type, has fields that disagree,
  or is over a limit;
- a block that is missing, repeated, out of order, or longer or shorter than the manifest gives (no more bytes are taken
  than it gives, whatever the gzip data would still inflate to), a file that ends before its end line, or bytes after it;
- HSP records that the run cannot have: another number than `hitCount`; a line that is not a JSON object; a field that is
  missing or of the wrong type; an `index` that does not rise by 1 from 0; a query or subject record that the run
  does not have (for a database, an OID over 2^31 - 1); a coordinate below 0 or over 2^31 - 1 (0 is one that the engine writes), or a `round` or `occurrence` that is not 1 to 2^31 - 1; a frame other
  than null or -3 to 3 without 0; a `rank` that does not rise by 1 from 0 in its query and round; a byte range outside its
  output. A field that a later ABI adds is left alone;
- a line of the values of the subjects that names a record that the run does not have, or has a value of another type;
- the text of an input with another SHA-256, or a record table with another number of IDs or a length that is not a whole number;
- positions of found subjects that do not rise, or that the run's subject does not have.

Saving asks the same of the manifest and the outputs of each run before it writes (`sessionToSave`): a run that would be refused is
named with the reason and left out, and the others are saved. It does not read the texts again (step 5), since that refuses no
file. A session whose manifest is over its limit is not saved, and says so (`writeSession`).

Text of the file (names, IDs, titles, argv) is untrusted: it is shown as text, never as HTML or as a link.

## The sequences

With the texts of its inputs, an opened run of `-subject` gives its sequences, and the hits with what lies around them, as in the
session that saved it. The places of the records in a text are not in the file: a scan finds them (`indexInput`).

The size of the file is mostly that of the texts: gzip makes about 30 % of nucleotide FASTA and about half of protein FASTA. A session on an 800 MB
FASTA is therefore a file of some 200 to 300 MB, and the browser that opens it needs the 800 MB of memory that the search
needed. The page holds a text once, but the reading of its records (step 5) takes a Blob of the whole text for its time. Saved without the sequences, the same session has the size of its
results. The stored outputs are then all there, and what reads the letters of the records needs the FASTA again: the input that is
made of it must have the SHA-256 of the saved one, as a database is chosen again too.
