# Output formats

`-outfmt` chooses how a search writes its results. LOSAT reads `-outfmt` as NCBI BLAST+ 2.17.0 does, and writes the same bytes, apart from the places that name the program's version, where LOSAT writes its own name and version: `BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+` (the first line of `0` to `4`, the `# BLASTN` line of `7`, the version of `5` and of `13` to `16`), and `LOSAT 0.2.0` where NCBI writes `2.17.0+` alone (`ident` in `11`, `VN:` in `17`). See [Differences from NCBI BLAST+](differences.md#the-version-line-and-the-error-prefixes-name-losat). The default is `0`.

A value that NCBI rejects gets NCBI's error. A format that NCBI writes but a LOSAT program does not write is refused before the inputs are read, with `output format N is not supported by LOSAT's PROGRAM`. Numbers `19` and `21` belong to NCBI's `igblastn` and `magicblast` and give NCBI's error in every program.

## Which program writes which format

"The five programs" means `blastn`, `blastp`, `blastx`, `tblastn` and `tblastx`. Where a program writes a format, it writes it for both `-subject` and `-db` searches.

| `-outfmt` | Format | Written by |
| --- | --- | --- |
| `0` | Pairwise | all nine search programs |
| `1` | Query-anchored, showing identities | all nine search programs |
| `2` | Query-anchored, no identities | all nine search programs |
| `3` | Flat query-anchored, showing identities | all nine search programs |
| `4` | Flat query-anchored, no identities | all nine search programs |
| `5` | BLAST XML | all nine search programs |
| `6` | Tabular | all nine search programs |
| `7` | Tabular with comment lines | all nine search programs |
| `8` | Seqalign, ASN.1 text | all nine search programs |
| `9` | Seqalign, ASN.1 binary | all nine search programs |
| `10` | Comma-separated values | all nine search programs |
| `11` | BLAST archive (ASN.1 text, ASN.1 binary or XML) | all nine search programs |
| `12` | Seqalign, JSON | all nine search programs |
| `13` | Multiple-file BLAST JSON (needs `-out`) | all nine search programs |
| `14` | Multiple-file BLAST XML2 (needs `-out`) | all nine search programs |
| `15` | Single-file BLAST JSON | all nine search programs |
| `16` | Single-file BLAST XML2 | all nine search programs |
| `17` | SAM | `blastn` only |
| `18` | Organism report | all nine search programs |
| `20` | Comma-separated values with header lines | all nine search programs |

Some programs write fewer formats than the table shows:

- `psiblast` writes `0` to `16`, `18` and `20`, with a FASTA query, `-in_pssm` or `-in_msa`. Its XML report holds one `Iteration` per round, and so does each query's report in formats `13` to `16` (one `Search` per round with `-subject`); it writes one query-anchored report, Seq-annot, JSON Seq-align set, archive or organism report per round.
- `deltablast` writes `0` to `16`, `18` and `20`, with `6`, `7`, `10` and `20` taking a custom field list. Its report shows each round, as `psiblast`'s does, in formats `13` to `16` too (one `Iteration` per round in each query's report; with `-num_iterations 0` and several queries read together, the first query of a batch gets two reports, its round 1 among the others' and its later rounds last (where its Seq-id matches that of the first query of the batch's trailing run of queries whose Seq-ids match, its later rounds join that run's report)).
- `tblastn` with `-in_pssm` writes every format but `11`.

`rpsbproc` is not a search: it writes its own tab-delimited report (see [rpsbproc](programs/rpsbproc.md)). `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `cleanup-blastdb-volumes.py` have their own formats, listed on their pages. `blast_formatter` writes `-outfmt` `0` (its default) to `18` and `20` (`0` to `4` also with `-html`) from the `-outfmt 11` archive of a search of any search program, including `11` again, which writes the archive itself. `17` (SAM) is written for archives of `blastn` (see [blast_formatter](programs/blast_formatter.md)).

## Pairwise and query-anchored text (0 to 4)

`0` is the classic BLAST report: a header, a table of one-line descriptions, then the alignments. `1` to `4` are NCBI's query-anchored views: the alignments of all subjects are stacked under the query. `1` and `3` print a dot where a subject letter matches the query; `2` and `4` print the letters. `3` and `4` are NCBI's flat variants.

`-num_descriptions`, `-num_alignments`, `-line_length` and `-sorthits` shape these formats (`-sorthsps` shapes only format `0`; NCBI warns that it is ignored for the others). For formats above `4`, `-num_descriptions`, `-line_length` and `-sorthits` are ignored with a warning, as in NCBI, and `-num_alignments` sets the number of subject sequences kept (it cannot be given with `-max_target_seqs`). The search programs refuse `-num_alignments 0` there (`No hits are being saved`); `blast_formatter` at a hitlist size of 0 (`-num_alignments 0`, or the archive's own) writes the XML2 and JSON report (`13` to `16`) of a query with hits without its `hits` and with `No hits found` twice in its message, as NCBI does.

With `-html`, all nine search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn`) write formats `0` to `4` as the HTML page that NCBI BLAST+ writes: a sequence id with an accession links to its record at NCBI. Format `18` is written as NCBI's HTML too (see below); the other formats are the same as without `-html`.

## Tabular and custom fields (6, 7, 10, 20)

All four write one line per alignment. They differ only in layout:

| Format | Layout |
| --- | --- |
| `6` | Tab-separated, no header. |
| `7` | Tab-separated, with comment lines: the program, the query, the database, the field names, and the number of hits. |
| `10` | Comma-separated, no header. |
| `20` | Comma-separated, with one header line of field names. |

With no field list, the 12 default columns are written:

```text
qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore
```

`std` stands for these 12. To choose columns, put them after the number, separated by spaces:

```bash
losat blastn -query query.fna -subject genome.fna -outfmt "6 qseqid sseqid pident evalue"
```

To change the separator, add `delim=` right after the number (before the field names):

```bash
losat blastn -query query.fna -subject genome.fna -outfmt "10 delim=@ qacc sacc score"
```

As in NCBI BLAST+, `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` read and check `delim=` but keep the tab or comma. In every program, a separator that a listed field uses between its entries (`;` with `sallseqid`, `staxids`, `sscinames`, `scomnames`, `sblastnames` or `sskingdoms`, `/` with `frames`, `<>` with `salltitles`) gets NCBI's error.

LOSAT ignores a word that is not a field name; a list with no known field gives the default columns.

### Field names

| Field | Meaning |
| --- | --- |
| `qseqid`, `qgi`, `qacc`, `qaccver`, `qlen` | Query id, GI, accession, accession with version, length. |
| `sseqid`, `sallseqid`, `sgi`, `sallgi`, `sacc`, `saccver`, `sallacc`, `slen` | Subject id, all ids, GI, all GIs, accession, accession with version, all accessions, length. |
| `qstart`, `qend`, `sstart`, `send` | Start and end of the alignment on the query and the subject. |
| `qseq`, `sseq` | Aligned part of the query and the subject. |
| `evalue`, `bitscore`, `score` | E value, bit score, raw score. |
| `length`, `pident`, `nident`, `mismatch`, `positive`, `ppos` | Alignment length, percent identity, identical matches, mismatches, positive-scoring matches, percent positives. |
| `gapopen`, `gaps` | Gap openings, total gaps. |
| `frames`, `qframe`, `sframe` | Query and subject frames (separated by `/`), query frame, subject frame. |
| `btop` | Traceback operations (BTOP). |
| `staxid`, `ssciname`, `scomname`, `sblastname`, `sskingdom` | Subject tax id, scientific name, common name, BLAST name, super kingdom. |
| `staxids`, `sscinames`, `scomnames`, `sblastnames`, `sskingdoms` | The unique values for all tax ids of the subject, separated by `;`. |
| `stitle`, `salltitles` | Subject title, all subject titles (separated by `<>`). |
| `sstrand` | Subject strand. |
| `qcovs`, `qcovhsp`, `qcovus` | Query coverage per subject, per HSP, per unique subject (`qcovus` is for `blastn`). |

That is 50 field names. The GI fields print `0` where a sequence has no GI. The tax id fields come from the database (or print `N/A`); the name fields also need NCBI's `taxdb` files, otherwise they print `N/A` with a warning (see [BLAST databases](databases.md)). All the fields work with `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` too.

## XML, JSON and XML2 (5, 12 to 16)

- `5` is the older BLAST XML.
- `15` is BLAST JSON and `16` is BLAST XML2, one document for the whole run.
- `12` is the Seq-align in JSON (the alignments, not the report).
- `13` (JSON) and `14` (XML2) write one file per query and need `-out FILE`. LOSAT names the files as NCBI does: the report of query _n_ goes to `<base>_<n>.json` (13) or `<base>_<n>.xml` (14) next to `FILE`, where `<base>` is `FILE` without a `.json` (13) or `.xml` (14) extension. `FILE` itself is a master file that lists them. As in NCBI, the master file for format 13 names the side files by the `.xml` rule, so `-out o.json` lists `o.json_1.json` while the file written is `o_1.json`. Without `-out`, NCBI's error `Please provide a file name for outfmt 13` is shown.
- With `-db`, formats `13` to `16` write the scientific name of a sequence's tax id (`sciname`) when `taxdb.bti` is found as described in [BLAST databases](databases.md).

## ASN.1 and the archive (8, 9, 11)

- `8` and `9` write the alignments as an ASN.1 Seq-align, in text (`8`) and binary (`9`).
- `11` writes the BLAST archive, which holds the query, the search settings and the results. A message stored in it carries LOSAT's wording where LOSAT words that message as its own (the manual's name, the exception headers), as in the other formats' messages; its `ident` reads `LOSAT 0.2.0` where NCBI writes `2.17.0+`; the rest is NCBI's bytes. `rpsbproc` reads it for the CDD domain report. The environment variable `ARCHIVE_FORMAT` chooses the encoding as in NCBI: unset for ASN.1 text, a value starting with `bin` for ASN.1 binary, `xml` for XML.
- A title, id or database name with a byte that NCBI's stream replaces is written with `#` and NCBI's error message for each byte, as NCBI does.

## SAM (17)

`blastn` writes SAM with `-outfmt 17`. `-outfmt "17 SQ"` adds the target sequence in the SEQ column and `-outfmt "17 SR"` makes the subject the reference; other words are ignored, as in NCBI. With `-ungapped`, each subject has one line that joins all of its alignments with the query, as in NCBI: the CIGAR is the summed length of the alignments as one `M`, the position and clipping span all of them, `AS`, `EV` and `BS` are the best alignment's, and `PI` divides the best alignment's identities by the summed length. The document is NCBI's byte for byte except two things in the `@PG` line: the `CL:` tag holds LOSAT's own command line, and `VN:` reads `LOSAT 0.2.0` where NCBI writes `2.17.0+`. Like NCBI, LOSAT writes the document when the search ends.

`blastn -import_search_strategy` with a `tblastx` strategy writes SAM too, as NCBI's formatter does for translated alignments: one line per subject, whose CIGAR is the summed length of its alignments in bases as one `M`, with the position and clipping spanning all of them, `NM:i:0` as the only tag, and `PN:tblastx` in the `@PG` line. A subject whose alignments lie on different strands of the query or of the subject has no line: NCBI's formatter cannot convert it and posts an exception for it (one post for each such subject, as NCBI writes them), and a search in which that happens to every subject writes no document at all. `tblastx` and `blastx` give NCBI's own error for `-outfmt 17` (`SAM format is only applicable to blastn`).

## Organism report (18)

`-outfmt 18` is NCBI's "Tax BLAST report". It groups the subjects of each query by the tax id of each definition line, under the names of NCBI's `taxdb.bti` and `taxdb.btd`. A `-subject` record has tax id 0. Without a taxonomy database the report has its headers only. With `-html` it is written as NCBI's HTML. As in NCBI, a subject whose tax id the database does not know is left out of the report but still widens its columns.

## Differences from NCBI BLAST+

- `-outfmt 17`: the `CL:` tag of `@PG` holds LOSAT's command line.
- The version line of formats 0, 5, 7, 11, 13 to 17 names LOSAT, as described above.
- A few reports that NCBI cannot finish (it crashes or never ends) are refused after the part NCBI writes: see [What LOSAT refuses](refusals.md) under Output.

## Examples

<!-- example: output-formats-1 -->
```bash
losat blastn -query query.fna -subject genome.fna -outfmt "6 qseqid sseqid pident evalue"
```

<!-- example: output-formats-2 -->
```bash
losat blastn -query query.fna -subject genome.fna -outfmt 7
```

<!-- example: output-formats-3 -->
```bash
losat blastn -query query.fna -subject genome.fna -outfmt "10 delim=@ qacc sacc score"
```

<!-- example: output-formats-4 -->
```bash
losat blastn -query query.fna -subject genome.fna -outfmt 20
```

## See also

- [BLAST databases](databases.md)
- Each program's page lists the formats it writes.
