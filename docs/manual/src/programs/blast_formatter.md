# blast_formatter

`losat blast_formatter` writes the reports of a search again from its BLAST archive, without running the search again. Use it when you saved a search with `-outfmt 11` and want its pairwise, query-anchored, XML, XML2, JSON2, or tabular report later, or its Seq-aligns or a re-emitted BLAST archive in ASN.1, JSON or XML.

It writes the same bytes as NCBI's `blast_formatter` 2.17.0: the Seq-aligns, the tabular formats, the pairwise report and the query-anchored reports (also with `-html`) for archives of every search program (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, PHI-BLAST of a protein query (`psiblast -phi_pattern`), `rpsblast`, `rpstblastn`, and PSI-TBLASTN as NCBI BLAST+'s `blast_formatter -rid` saves it), the structured XML and JSON reports (`5`, `13` to `16`) and the organism report for archives of every search program too, and SAM for archives of `blastn`, with `-subject` or `-db`.

## Synopsis

```bash
losat blast_formatter -archive RESULTS.asn [-outfmt 0] [options]
```

With the NCBI names installed (see [Coming from NCBI BLAST+](../from-ncbi-blast.md)): `blast_formatter -archive RESULTS.asn [options]`.

## Input

- `-archive` names the BLAST archive: the file that a search wrote with `-outfmt 11`, from LOSAT or from NCBI BLAST+. `-archive -` reads the standard input.
- The archive may be in ASN.1 text (the default of `-outfmt 11`), ASN.1 binary (`ARCHIVE_FORMAT=bin`) or XML (`ARCHIVE_FORMAT=xml`).
- The reports are written for each query batch of the archive, one after another.

## Common options

| Option | Meaning |
| --- | --- |
| `-archive` | The BLAST archive to read. |
| `-outfmt` | `0` (the default) to `18` or `20` (`6`, `7`, `10`, `20` with any field list and delimiter, `17` with any tag list). |
| `-out` | Output file. |
| `-max_target_seqs`, `-num_descriptions`, `-num_alignments` | How many subject sequences, descriptions and alignments the reports keep, as in NCBI. |
| `-sorthits`, `-sorthsps`, `-line_length`, `-show_gis`, `-html`, `-parse_deflines` | Read as in NCBI. |

`-h`, `-help`, `-help-full`, `-version` (and the full versions), `-xmlhelp` (command line only), `-dryrun`, `-logfile` and `-conffile` work as in NCBI, except that a `-logfile` that cannot be written (a full disk, a pipe whose reader has closed) ends the run with `BLAST failed to write output` (exit status 6) where it would end with 0 (see [Differences from NCBI BLAST+](../differences.md#a-write-that-fails-a-closed-pipe-memory)). For every option: `losat blast_formatter -help`.

## Output

| `-outfmt` | What you get |
| --- | --- |
| `0` (the default) | The pairwise report: the description table, each alignment and the statistics that the archive keeps, as NCBI's `blast_formatter` writes them (`-html` gives it in HTML, with NCBI's links). Like NCBI's, it is not always the search program's own `-outfmt 0` report: the archive does not keep everything the search printed, such as PSI-BLAST's sequences found in an earlier round. The subjects of `-db` archives are read from the database the archive names, and the queries of a `-parse_deflines` search that the archive keeps as locations from that database or from the `-subject` sequences. The translated programs' alignments show their frames and translated rows with the search's genetic codes, and their masked letters by frame, as the search programs write them. |
| `1` to `4` | The query-anchored reports (with and without identities, with and without the query anchored), as for `0`. |
| `5` | BLAST XML (`BlastOutput`), one document spanning every object in the archive. The translated programs' HSPs show their frames, their nucleotide positions and their translated rows with the search's genetic codes, as the search programs write them; so do `13` to `16`. |
| `6`, `7`, `10`, `20` | The tabular report: tab-separated, with comment lines, comma-separated, comma-separated with a header line; any field list (`-outfmt "6 qaccver saccver pident qcovs"`). The subjects of `-db` archives are read from the database the archive names, and the queries of a `-parse_deflines` search that the archive keeps as locations from that database or from the `-subject` sequences. The translated programs' rows show their frames and translated letters with the search's genetic codes. With `BL2SEQ_LEGACY` set, `-outfmt 7` names each query's subject (`# Subject:`) as NCBI does. |
| `8` | The Seq-aligns as ASN.1 text. |
| `9` | The Seq-aligns as binary ASN.1. |
| `11` | The BLAST archive (`Blast4-archive`), controlled by `ARCHIVE_FORMAT` (default ASN.1 text; `xml` for XML; `bin*` for binary ASN.1; other values write nothing). Queries that a `-parse_deflines` search kept as locations are written again as NCBI writes them when the archive's database or `-subject` sequences hold their ids, local and general ids included. |
| `12` | The Seq-aligns as JSON. |
| `13`, `14` | Multi-file BLAST JSON2 (`13`) and XML2 (`14`): one `<base>_<n>.json` or `<base>_<n>.xml` side file per query report and a master file at `-out` (requires `-out`), spanning every object in the archive. |
| `15`, `16` | Single-file BLAST JSON2 (`15`) and XML2 (`16`), one document spanning every object in the archive. |
| `17` | SAM, with NCBI's tags (`-outfmt "17 SQ"` adds the sequences, `SR` takes the subjects as the references); one header for each search in the archive. NCBI BLAST+ writes it for `blastn` only, and so does LOSAT. |
| `18` | The organism report: the subjects of each query grouped by organism. |

## Differences from NCBI BLAST+

One in the output of a normal run: in SAM (`-outfmt 17`), the `CL:` tag of the `@PG` line holds LOSAT's command line, as in `blastn -outfmt 17` (see [SAM output: the `CL:` tag](../differences.md#sam-output-the-cl-tag)). The options, NCBI's help and usage texts, argument errors, messages and exit statuses are NCBI's, also where the output cannot be written: `-out /dev/full` gives NCBI's messages and exit status, and a standard output on a full device or a closed pipe ends the program as NCBI's does (`terminate called after throwing an instance of 'std::__ios_failure'`, exit status 134), or, after a full standard error, as NCBI's does too (exit status 0, or 6 where a failed write ends the run). In the tabular formats (`6`, `7`, `10`, `20`) every failed write ends the program with NCBI's abort and exit status 134, `-out` and a full standard error included. One difference: when the standard error is a pipe whose reader has closed, NCBI's `blast_formatter` is ended by the signal (exit status 141 in a shell, no report) at a message it writes before it starts on the first search in the archive: a warning stored with that search, a message on a bad character in it, or a warning on the formatting options (such as `-max_target_seqs` below 5). A message of a later search in the archive does not end it, and it then ends as LOSAT's does. LOSAT's writes the whole report and exits as NCBI's does after a full standard error (exit status 0, or 6 where a failed write ends the run), as LOSAT's search programs do. See [Differences from NCBI BLAST+](../differences.md).

## What LOSAT refuses

`blast_formatter` stops with its own error message in these cases:

- The structured XML and JSON formats (`5`, `13`, `14`, `15`, `16`) of an archive of queries given as locations with a Seq-id other than a local or SRA one (`gnl|SRA|...`) that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for them; for a local or SRA Seq-id LOSAT writes the query's hits without its sequence, as NCBI BLAST+ does), or with a Std-seg interval in the query's row that starts past 2^31 - 1 (NCBI BLAST+ then stops with an error of its own on the segment lengths), or with a query Bioseq whose best Seq-id is no query's first Seq-id (NCBI BLAST+ finds no query for that result: it crashes, or with a database stops with an error or writes the other results only); each with the case named.
- SAM (`-outfmt 17`) of an archive of queries given as locations with a Seq-id that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for one other than a local or SRA Seq-id, and for a local or SRA one follows a null pointer where the query's result has alignments), or whose Seq-aligns take a form that NCBI's search programs do not write (such as Std-seg Seq-aligns, or one query under two ids), or of a Bioseq declaring 4294967295 letters, or with a Seq-align whose ids or segments NCBI BLAST+'s SAM formatter does not read (such as a Dense-seg without its subject id, where NCBI BLAST+ ends with a report of memory addresses); each with the case named.
- The organism report (`-outfmt 18`) of an archive of queries given as locations with a Seq-id that neither the database nor the `-subject` sequences hold (NCBI BLAST+ asks NCBI's servers for one other than a local or SRA Seq-id and follows a null pointer for a local or SRA one), or whose Seq-aligns take a form that NCBI's search programs do not write; each with the case named.
- A `-subject` Bioseq, or a query Bioseq, whose title LOSAT's makeblastdb would not make either, where the report uses that title (a subject that the pairwise and structured formats show: its description line or alignment heading within `-num_descriptions` and `-num_alignments`, its XML or JSON hit; the `sseqid`, `sgi`, `sacc` or `saccver` field of the tabular formats (the default fields include `saccver`) of a subject with a `Subject_` local id or a `gnl|BL_ORD_ID` id; the organism report of a protein); with the case named.
- The tabular formats (`6`, `7`, `10`, `20`) of an archive of queries given as locations with a Seq-id other than a local or SRA one (`gnl|SRA|...`) that neither the database nor the `-subject` sequences hold (NCBI BLAST+ then asks NCBI's servers for them; for a local or SRA Seq-id, LOSAT writes `6`, `10` and `20` without the query's sequence and refuses only `-outfmt 7`, `qcovs`, BLASTN's `qcovus`, and minus-strand `qframe`, where NCBI BLAST+ follows a null pointer) or whose database sequences have a definition line that NCBI BLAST+ repairs (or taxids, where the taxonomy database is damaged so that NCBI BLAST+ stops at their lookup), and Seq-aligns whose sequences NCBI BLAST+'s scope may find otherwise; each with the case named.
- A database named in the archive that cannot be opened here as NCBI opens it. NCBI BLAST+ then asks NCBI's servers for its sequences.
- A Seq-id of the archive (a subject of its alignments, or a row's query id) that the database named in the archive does not hold, named in the message. NCBI BLAST+ then asks NCBI's servers for its sequence. A subject with a local or SRA Seq-id (`gnl|SRA|...`) that neither the archive's request nor the database holds is not refused: NCBI BLAST+ asks no server for it and writes its "no longer exists in database ... alignment skipped" report, which LOSAT writes the same way (formats 0 to 5, 13 to 18; the warning "Error pre-fetching sequence data" that NCBI BLAST+ writes to standard error for such a subject of a database search, and the `-sorthits` and `-sorthsps` sorts, follow NCBI's too). The tabular formats (6, 7, 10 and 20) are written as NCBI BLAST+ writes them, also its error (exit status 255) where such a row reads the subject's letters (which fields read them is the rule of the program of the file's first archive, for the rows of every archive in the file); refused are the fields where NCBI BLAST+ has no result in such a row (`sacc` and `saccver`, which the default fields contain, the minus-strand subject frame of a `tblastn` or `tblastx` row whose other fields read the alignment, also in a file whose first archive is of another program, and `staxid` in a query's first row), after the bytes before the field, and the description line of such a subject at `-outfmt` 0 to 4 with `-show_gis`, where NCBI BLAST+ prints a GI that it never sets (no defined result; an archive whose description table does not print that line is written as NCBI's).
- The pairwise and query-anchored reports (`-outfmt` `0` to `4`) of an archive of queries given as locations with a Seq-id other than a local or SRA one that neither the database nor the `-subject` sequences hold (NCBI BLAST+ then asks NCBI's servers for them), of `-subject` sequences with `BL2SEQ_LEGACY` set (NCBI BLAST+ then writes the legacy bl2seq report, which LOSAT's search programs refuse too), of Seq-aligns in a form that NCBI's search programs do not write or whose Seq-ids do not read past those that the description table reads, and in `-outfmt` `1` to `4` of a query Bioseq among its own subjects (NCBI BLAST+ aborts on it) or of a Seq-align whose query id names a query sequence of the other molecule than its subjects where NCBI BLAST+ cannot merge the query's alignments (it crashes, stops with an error or does not end there); each with the case named. Of a Std-seg Seq-align that NCBI BLAST+ cannot convert to a Dense-seg or whose ranges it cannot read, LOSAT writes NCBI BLAST+'s report up to the Seq-align that its sort, its description table or its alignment display reads first, then its error, as NCBI BLAST+ does.
- `PRE_FETCH_SEQS_LIMIT=2147483647` with `-outfmt` `0` to `5`, `8`, `9`, `12` or `13` to `16`: NCBI BLAST+ then loads every subject sequence ahead, from NCBI's servers where the database lacks one.
- Archives that NCBI's own programs do not write and on which NCBI BLAST+ has no defined result, a stored message of severity Fatal, and archives of the mapper.
- `-outfmt 11` of an archive whose queries are a list of sequence locations (`seq-loc-list`) when the id of a location is not in the local database or the subjects (NCBI BLAST+ then asks NCBI's servers for its sequence), and in the archive output formats a location whose database sequence has a definition line that NCBI BLAST+ repairs; each with the case named.
- A value in an archive's results that LOSAT does not yet write in the output format, such as an OCTET STRING in `-outfmt` `12`.
- `-rid`: the results of a search that NCBI's servers ran. The search programs refuse `-remote` in the same way.

An empty `-rid`, the archive's other errors and the errors of `-outfmt` come as in NCBI. See [What LOSAT refuses](../refusals.md).

## Example

Write the Seq-aligns of a search again from its archive:

```bash
losat blastn -query query.fna -subject subject.fna -outfmt 11 -out results.asn
losat blast_formatter -archive results.asn -outfmt 8 -out results.seqalign.asn
```

## Library, Python, and LOSAT Web

The library API runs it as `losat::api::run_blast_formatter(argv, input, output, diagnostics)`, like `run_convert2blastmask`. In Python: `pylosat.blast_formatter(*words, input=b"")` returns a `ToolOutput`, like `pylosat.convert2blastmask` (with `input` serving `-archive -`). In the browser, the `losat` npm package runs `blast_formatter` through `engine.runTool(['blast_formatter', ...], { directory })` (supporting both `-subject` archives and local `-db` archives whose database files are provided in `directory`), and LOSAT Web exposes it in the **Format Archive** tab (and via `"Format archive…"` on completed `-outfmt 11` search outputs). See [Using LOSAT as a library](../library.md) and [LOSAT Web](../web.md).

## See also

- [blastn](blastn.md) and the other search programs, which write the archive with `-outfmt 11`
- [Output formats](../output-formats.md)
