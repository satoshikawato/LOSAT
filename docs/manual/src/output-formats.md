<!-- description: Choose LOSAT BLAST -outfmt 0 to 18 and 20 formats: pairwise, HTML, XML, JSON, ASN.1 archives, SAM, organism reports, and all 50 custom tabular fields. -->

# Output formats

`-outfmt` (default `0`) selects the report format. Output matches NCBI BLAST+ 2.17.0 except version strings: `BLASTN (LOSAT 0.2.0)` where NCBI writes `BLASTN 2.17.0+` (line 1 of `0`–`4`, `# BLASTN` in `7`, version fields in `5`, `13`–`16`), and `LOSAT 0.2.0` where NCBI writes `2.17.0+` (`ident` in `11`, `VN:` in `17`; [Differences](differences.md#the-version-line-and-the-error-prefixes-name-losat)). Invalid values get NCBI's error (`19` and `21` belong to `igblastn`/`magicblast` and error everywhere); unsupported NCBI formats fail before reading inputs (`output format N is not supported by LOSAT's PROGRAM`).

## Which program writes which format

All nine search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`) write formats `0`–`16`, `18` and `20` for both `-subject` and `-db` searches where the program takes both (except `tblastn -in_pssm` omits `11`), while only `blastn` writes `17`:

| `-outfmt` | Format |
| --- | --- |
| `0` | Pairwise |
| `1` | Query-anchored, showing identities |
| `2` | Query-anchored, no identities |
| `3` | Flat query-anchored, showing identities |
| `4` | Flat query-anchored, no identities |
| `5` | BLAST XML |
| `6` | Tabular |
| `7` | Tabular with comment lines |
| `8` | Seqalign, ASN.1 text |
| `9` | Seqalign, ASN.1 binary |
| `10` | Comma-separated values |
| `11` | BLAST archive (ASN.1 text, ASN.1 binary or XML; except `tblastn -in_pssm`) |
| `12` | Seqalign, JSON |
| `13` | Multiple-file BLAST JSON (needs `-out`) |
| `14` | Multiple-file BLAST XML2 (needs `-out`) |
| `15` | Single-file BLAST JSON |
| `16` | Single-file BLAST XML2 |
| `17` | SAM (`blastn` only) |
| `18` | Organism report |
| `20` | Comma-separated values with header lines |

- **`psiblast`** (FASTA, `-in_pssm`, `-in_msa`, `-phi_pattern`; `8`, `9` and `12` hit NCBI's error, exit status 3, when `-phi_pattern` finds an alignment): emits one `Iteration` per round in `5` and `13`–`16` (`Search` per round in `13`–`16` with `-subject`), and one query-anchored report, Seq-annot, JSON Seq-align set, archive or organism report per round.
- **`deltablast`** (including custom fields in `6`, `7`, `10`, `20`): reports each round like `psiblast`; in `13`–`16` with `-num_iterations 0` on a multi-query batch, the first query of a batch gets two reports, round 1 among the others' and its later rounds last (joining the batch's trailing run of queries with the same whole ID if query 1 has that same whole ID).
- **`blast_formatter`** formats `-outfmt 11` archives from any search program into `0` (default)–`18` and `20` (`11` writes the archive itself; `0`–`4` and `18` with `-html`; `17` for `blastn` archives; [blast_formatter](programs/blast_formatter.md)). [rpsbproc](programs/rpsbproc.md) is not a search and writes its own tab-delimited report; `makeblastdb`, `blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`, `blastdb_aliastool`, `blastdbcheck` and `cleanup-blastdb-volumes.py` define their own formats on their pages.

## Pairwise and query-anchored text (0 to 4)

`0` writes header, descriptions and pairwise alignments; `1`–`4` stack subjects under the query (`1`, `3` mark identities with dots; `2`, `4` print letters; `3`, `4` are flat). `-num_descriptions`, `-num_alignments`, `-line_length` and `-sorthits` shape `0`–`4` (`-sorthsps` applies only to `0` and warns elsewhere). Above `4`, `-num_descriptions`, `-line_length` and `-sorthits` warn and are ignored, and `-num_alignments` caps kept subjects (mutually exclusive with `-max_target_seqs`; search programs reject `-num_alignments 0` with `No hits are being saved`, while `blast_formatter` at hitlist size `0` (`-num_alignments 0`, or the archive's own) writes `13`–`16` for queries with hits without `hits` and with `No hits found` twice in `message`). `-html` formats `0`–`4` (with NCBI accession links) and `18` as HTML in all nine search programs. Other formats (including `-outfmt 11` archives) are the same with and without `-html`, except that `-html` also formats the pairwise reports written in `-outfmt 11` output: round 1 of `psiblast -phi_pattern`, and the domain hits of `deltablast -show_domain_hits` with `-num_iterations` other than 1.

## Tabular and custom fields (6, 7, 10, 20)

All four write one line per alignment. `6` (TSV) and `10` (CSV) have no header; `7` adds `#` comment lines (program, query, database, fields, hit count); `20` adds one CSV field-name header line. Default columns (`std`): `qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore`. List fields after the number, separated by spaces.

Put `delim=<separator>` right after the number (before fields) to change the separator; `psiblast`, `deltablast`, `rpsblast` and `rpstblastn` validate `delim=` while keeping tab/comma, and every program gets NCBI's error if `delim=` matches an active field's internal separator (`;` in `sallseqid`, `staxids`, `sscinames`, `scomnames`, `sblastnames`, `sskingdoms`; `/` in `frames`; `<>` in `salltitles`). Unknown tokens are ignored (all-unknown falls back to `std`).

### Field names

All 50 fields work in all nine search programs:

| Field | Meaning |
| --- | --- |
| `qseqid`, `qgi`, `qacc`, `qaccver`, `qlen` | Query ID, GI, accession, accession.version, length. |
| `sseqid`, `sallseqid`, `sgi`, `sallgi`, `sacc`, `saccver`, `sallacc`, `slen` | Subject ID, all IDs, GI, all GIs, accession, accession.version, all accessions, length. |
| `qstart`, `qend`, `sstart`, `send`, `qseq`, `sseq` | Query/subject alignment coordinates and aligned segments. |
| `evalue`, `bitscore`, `score` | E-value, bit score, raw score. |
| `length`, `pident`, `nident`, `mismatch`, `positive`, `ppos` | Alignment length, % identity, identities, mismatches, positives, % positives. |
| `gapopen`, `gaps`, `frames`, `qframe`, `sframe`, `btop` | Gap opens, gap letters, `qframe/sframe`, query frame, subject frame, BTOP string. |
| `staxid`, `ssciname`, `scomname`, `sblastname`, `sskingdom` | Subject taxid, scientific, common and BLAST names, superkingdom. |
| `staxids`, `sscinames`, `scomnames`, `sblastnames`, `sskingdoms` | Unique `;`-separated values across all subject taxids. |
| `stitle`, `salltitles`, `sstrand`, `qcovs`, `qcovhsp`, `qcovus` | Subject title, `<>`-joined titles, strand, query coverage per subject/HSP/unique subject (`qcovus`: `blastn`). |

Absent GIs print `0`. Taxids come from `-db` (else `N/A`); tax names need `taxdb.bti`/`taxdb.btd` (else `N/A`, with a warning for the plural fields; [BLAST databases](databases.md#taxonomy)).

## XML, JSON and XML2 (5, 12 to 16)

`5` is BLAST XML; `12` is JSON Seq-align; `15` (JSON) and `16` (XML2) write one document per run. `13` (JSON) and `14` (XML2) require `-out FILE` (`Please provide a file name for outfmt 13` without `-out`), writing query _n_ to `<base>_<n>.json` (`13`) or `<base>_<n>.xml` (`14`) beside master index `FILE` (`<base>` is `FILE` without `.json` (`13`) or `.xml` (`14`); matching NCBI, format `13`'s master file lists entries using `.xml` stripping, so `-out o.json` lists `o.json_1.json` and writes `o_1.json`). With `-db` and `taxdb.bti`, `13`–`16` include `sciname`.

## ASN.1 and the archive (8, 9, 11)

`8` (text) and `9` (binary) write ASN.1 Seq-aligns. `11` writes the BLAST archive (read by `blast_formatter` and `rpsbproc`), encoded via [`ARCHIVE_FORMAT`](environment.md#variables-that-change-a-search-or-a-report), with `ident` `LOSAT 0.2.0`; it holds the query, the search settings and the results. A message stored in it uses LOSAT's wording where LOSAT words that message as its own (the manual's name, the exception headers); the rest is NCBI's bytes. Unencodable stream bytes in titles, IDs or DB names become `#` with an error per byte.

## SAM (17)

Written at search end by `blastn` (`tblastx`/`blastx` fail with `SAM format is only applicable to blastn`). `-outfmt "17 SQ"` includes target sequence in `SEQ`; `-outfmt "17 SR"` makes subjects references; other words are ignored. With `-ungapped`, a subject's HSPs merge into one line (summed-length `M` CIGAR, outer span position/clipping, best HSP's `AS`/`EV`/`BS`, `PI` = best identities / summed length). `@PG` sets LOSAT's `CL:` and `VN:LOSAT 0.2.0`. `blastn -import_search_strategy` with a `tblastx` strategy writes one merged line per subject (summed base-length `M` CIGAR, position and clipping spanning all alignments, `NM:i:0` only, `PN:tblastx` in `@PG`), omitting subjects with mixed-strand HSPs with one exception post per such subject (no document if every subject fails).

## Organism report (18)

`-outfmt 18` ("Tax BLAST report", HTML with `-html`) groups subjects per query by defline taxid via `taxdb.bti`/`taxdb.btd` (`-subject` taxid = `0`; headers only without `taxdb`; unknown taxids omitted from rows while widening columns).

## Differences from NCBI BLAST+

- `-outfmt 17` `@PG` `CL:` holds LOSAT's command line, and version fields in `0`–`5`, `7`, `11`, `13`–`17` name LOSAT.
- In every search program, every output format (`-outfmt 11` and, in `blastn`, SAM `-outfmt 17` included) writes each hit with the record of the sequence (or profile) that was hit, whereas NCBI BLAST+ looks the hit up again by its ID ([Each hit shows the sequence that was hit](differences.md#each-hit-shows-the-sequence-that-was-hit)).
- In `psiblast` and `deltablast` with `-db`, `-outfmt 13`–`16` head every query with its own ID, title and length and write each alignment with its coordinates and letters in every round, where NCBI BLAST+ 2.17.0 leaves them out (in `deltablast`, for the last query of a query batch) or substitutes another sequence under `-parse_deflines` ([`psiblast` and `deltablast` with `-db` in `-outfmt 13` to `16`](differences.md#psiblast-and-deltablast-with--db-in--outfmt-13-to-16), [exception #NNNN](https://github.com/satoshikawato/LOSAT/blob/dev/docs/product_decisions/PD-LOSAT-NCBI-DEFECTS.d/NNNN.md)).
- A few reports that NCBI cannot finish (it crashes or never ends) are refused after the part NCBI writes ([What LOSAT refuses](refusals.md), Output).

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

- [BLAST databases](databases.md) and each program's page.
