<!-- description: Reformat saved BLAST -outfmt 11 archives into pairwise, HTML, tabular, XML, JSON, SAM, or organism reports without re-running via LOSAT blast_formatter. -->

# blast_formatter

`losat blast_formatter` (`blast_formatter` with the NCBI names installed; see [Coming from NCBI BLAST+](../from-ncbi-blast.md)) formats reports from a saved BLAST archive (`-outfmt 11`). For `-subject` and `-db` archives of `blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, protein PHI-BLAST (`psiblast -phi_pattern`), `rpsblast`, `rpstblastn` and PSI-TBLASTN (saved by NCBI `blast_formatter -rid`), it writes NCBI `blast_formatter` 2.17.0's Seq-aligns, tabular, pairwise and query-anchored (also `-html`), structured XML and JSON (`5`, `13`–`16`) and organism reports, and SAM for `blastn`, apart from the differences below.

## Synopsis

```bash
losat blast_formatter -archive RESULTS.asn [-outfmt 0] [options]
```

## Common options

| Option | Meaning |
| --- | --- |
| `-archive` | BLAST archive written with `-outfmt 11` by LOSAT or NCBI BLAST+ (`-` reads standard input), in ASN.1 text (default of `-outfmt 11`), ASN.1 binary (`ARCHIVE_FORMAT=bin`) or XML (`ARCHIVE_FORMAT=xml`), formatted per query batch. |
| `-outfmt` / `-out` | `0` (default) to `18` or `20` (`6`, `7`, `10`, `20` take any field list and delimiter; `17` takes any tag list) / output file. |
| `-max_target_seqs`, `-num_descriptions`, `-num_alignments` | Subject, description and alignment limits. |
| `-sorthits`, `-sorthsps`, `-line_length`, `-show_gis`, `-html`, `-parse_deflines` | Formatting options, read as in NCBI. |

`-h`, `-help`, `-help-full`, `-version` (and full versions), `-xmlhelp` (CLI only), `-dryrun`, `-logfile` and `-conffile` work as in NCBI, except an unwritable `-logfile` (full disk or closed pipe) ends with `BLAST failed to write output` (exit status 6) instead of 0 ([Differences](../differences.md#a-write-that-fails-a-closed-pipe-memory)). For every option: `losat blast_formatter -help`.

## Output

Subjects of `-db` archives come from the named local database, and `-parse_deflines` location queries from that database or `-subject` sequences. Translated alignments show their frames and translated letters with the search's genetic codes; `0`–`4` also show masked letters by frame, and `5` and `13`–`16` the nucleotide positions.

| `-outfmt` | Output |
| --- | --- |
| `0` (default), `1`–`4` | Pairwise (`0`) and query-anchored (`1`–`4`, with and without identities, with and without the query anchored) reports; `-html` gives them in HTML with NCBI's links. As in NCBI, not always the search's own report: the archive does not keep everything the search printed, such as PSI-BLAST's sequences found in an earlier round. |
| `5`, `15`, `16` / `13`, `14` | One document spanning every archive object: BLAST XML (`5`, `BlastOutput`), JSON2 (`15`), XML2 (`16`) / multi-file JSON2 (`13`) and XML2 (`14`): one `<base>_<n>.json` or `.xml` side file per query report and a master file at `-out` (required). |
| `6`, `7`, `10`, `20` | Tabular (`6`), commented tabular (`7`), CSV (`10`) and CSV with header (`20`), any fields (`-outfmt "6 qaccver saccver pident qcovs"`). `BL2SEQ_LEGACY` adds `# Subject:` in `-outfmt 7`. |
| `8`, `9`, `12` | Seq-aligns in ASN.1 text (`8`), binary ASN.1 (`9`) or JSON (`12`). |
| `11` | BLAST archive (`Blast4-archive`) via `ARCHIVE_FORMAT` (default ASN.1 text; `xml`; `bin*`; other values write nothing), re-emitting resolved location queries (local and general ids included). |
| `17` / `18` | SAM (`blastn` only; one header per search; `-outfmt "17 SQ"` adds sequences, `SR` uses subjects as references) / organism report (the subjects of each query grouped by organism). |

## Differences from NCBI BLAST+

- **Version text and SAM `@PG` line**: the reports name LOSAT and its version where NCBI writes its version (`-outfmt` `0`–`4`, `5`, `7`, `13`–`16`, `VN:` of `17`, `ident` of `11`; [The version line](../differences.md#the-version-line-and-the-error-prefixes-name-losat)), and `-outfmt 17` records LOSAT's command line in `CL:` ([SAM output: the `CL:` tag](../differences.md#sam-output-the-cl-tag)).
- **Failed writes and closed standard error**: messages and exit statuses are NCBI's: `-out /dev/full` gives NCBI's messages and status, standard output on a full device or closed pipe aborts as NCBI's does (exit status 134), with NCBI's message in LOSAT's words (`Stopped on an error that was not caught: output stream error`), and after a full standard error the run exits 0, or 6 where a failed write ends the run; tabular `6`, `7`, `10`, `20` abort with exit status 134 on any failed write (`-out` and full standard error included). On a closed standard-error pipe, NCBI dies by signal (status 141, no report) on messages before the first search (stored first-search warnings, bad-character messages, or formatting warnings like `-max_target_seqs` below 5; later-search messages do not kill NCBI); LOSAT writes the whole report and exits as after a full standard error. See [Differences from NCBI BLAST+](../differences.md).

## What LOSAT refuses

- `-rid` (server search results, like `-remote`; empty `-rid`, other archive errors, and `-outfmt` errors match NCBI).
- An archive database that cannot be opened locally as NCBI opens it, or an alignment subject or row query Seq-id that the database does not hold (where NCBI queries its servers). Missing local or SRA (`gnl|SRA|...`) subject Seq-ids match NCBI: `0`–`5` and `13`–`18` write `"no longer exists in database ... alignment skipped"` (with `"Error pre-fetching sequence data"` on standard error for database searches, honoring `-sorthits`/`-sorthsps`), and `6`, `7`, `10`, `20` match NCBI (including exit status 255 when reading subject letters under the first archive's program rule across the file), refusing only undefined fields after preceding row bytes (`sacc`, `saccver`—in default fields—minus-strand `sframe`/`frames` of `tblastn`/`tblastx` rows whose other fields read the alignment, also in a file whose first archive is of another program, and `staxid` in a query's first row) plus `-outfmt` `0`–`4` `-show_gis` when the description table prints that subject.
- `PRE_FETCH_SEQS_LIMIT=2147483647` with `-outfmt` `0` to `5`, `8`, `9`, `12` or `13` to `16`.
- Archives where NCBI BLAST+ has no defined result, archives in a form that LOSAT does not read, a stored message of severity Fatal, archives of the mapper, or `-subject` sequences (`BL2SEQ_LEGACY` unset) whose letters LOSAT does not read as NCBI does when it sets up the subject sequences.
- Values not yet encoded in `-outfmt` `11` (request or results) or `12` (results), such as UTF8String, NULL or OCTET STRING.
- A `-subject` or query Bioseq whose title `makeblastdb` refuses, when used (shown hits in `0`–`5` and `13`–`16` within `-num_descriptions`/`-num_alignments`; tabular `sseqid`, `sgi`, `sacc` or `saccver` of `Subject_` or `gnl|BL_ORD_ID` subjects (the default fields include `saccver`); protein organism reports).
- Format-specific cases (each named in the error):
  - **structured XML and JSON output formats (`5`, `13`–`16`)**: location queries with a missing non-local, non-SRA Seq-id (missing local/SRA queries write hits without sequence), a query Std-seg interval starting past `2^31 - 1`, or a query Bioseq whose best Seq-id is no query's first Seq-id.
  - **SAM output format (`17`)**: location queries missing from database and `-subject` sequences (local/SRA included), non-BLAST+ Seq-aligns (Std-seg, one query under two ids), Bioseqs declaring `4294967295` letters, or unreadable Seq-align ids/segments (such as a Dense-seg without subject id).
  - **organism report (`18`)**: location queries missing from database and `-subject` sequences (local/SRA included), or non-BLAST+ Seq-aligns.
  - **tabular output formats (`6`, `7`, `10`, `20`)**: location queries with a missing non-local, non-SRA Seq-id (missing local/SRA queries work in `6`, `10`, `20` except `qcovs`, BLASTN `qcovus` and minus-strand `qframe`; `-outfmt 7` is refused), database sequences with repaired definition lines or damaged taxonomy lookups, or Seq-aligns whose sequences NCBI's scope resolves differently.
  - **pairwise and query-anchored output formats (`0`–`4`)**: location queries with a missing non-local, non-SRA Seq-id, `-subject` archives with `BL2SEQ_LEGACY` set, non-BLAST+ Seq-aligns or unreadable Seq-ids past the description table, and in `1`–`4` a query Bioseq among its subjects or an unmergeable cross-molecule query id; in `0`–`4`, a Std-seg Seq-align that NCBI cannot convert to a Dense-seg or whose ranges it cannot read gives NCBI's report up to the Seq-align its sort, description table or alignment display reads first, then NCBI's error.
  - **archive output formats (`11`)**: `seq-loc-list` queries with a location id missing from local database and subjects, or location queries with repaired database definition lines (details in [What LOSAT refuses](../refusals.md#blast_formatter)).

## Example and APIs

```bash
losat blastn -query query.fna -subject subject.fna -outfmt 11 -out results.asn
losat blast_formatter -archive results.asn -outfmt 8 -out results.seqalign.asn
```

Rust: `losat::api::run_blast_formatter(argv, input, output, diagnostics)` (like `run_convert2blastmask`). Python: `pylosat.blast_formatter(*words, input=b"") -> ToolOutput` (like `pylosat.convert2blastmask`; `input` feeds `-archive -`). Browser (`losat` npm): `engine.runTool(['blast_formatter', ...], { directory })` for `-subject` archives and local `-db` archives whose database files are in `directory`; LOSAT Web has the **Format Archive** tab and `"Format archive…"` on `-outfmt 11` outputs ([Using LOSAT as a library](../library.md), [LOSAT Web](../web.md)).

## See also

- [blastn](blastn.md), [Output formats](../output-formats.md)
