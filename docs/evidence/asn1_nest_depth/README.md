# ASN.1 inputs whose values nest deeper than NCBI's stack holds (PD-LOSAT-NCBI-DEFECTS exception 15)

2026-12-01. NCBI BLAST+ 2.17.0 and LOSAT, on every ASN.1 input of LOSAT's shared reader:
`blast_formatter -archive` (text and binary), `-import_search_strategy` of the search programs, `rpsbproc -i` (an
archive) and `makeblastdb` ASN.1 input (text and binary). Exception 15 covers all of them (`PD-LOSAT-NCBI-DEFECTS #1951`); before,
it covered the PSSM, and exception 28 the mask file (`docs/evidence/pssm_nest_depth/`, `docs/evidence/mask_nest_depth/`).

## The inputs

`gen_asn1_nests.py SEED KIND DEPTH` nests one recursive type of an input DEPTH levels deep (its docstring has the
exact ASN.1 of each kind; DEPTH 0 is the seed with the kind's frame). The seeds in `seeds/` are what NCBI wrote or
reads (`seeds/COMMANDS.txt`: the commands, from the test inputs of `LOSAT/tests/`).

| input (program, `input` column) | encoding | nest (`kind`) | seed |
|---|---|---|---|
| archive (`blast_formatter -archive`, `-outfmt 9` and `-outfmt 11`) | text, binary | Seq-aligns through `segs disc` (`align`) | `archive.asn`, `archive.ber` (`blastn -outfmt 11`) |
| strategy (`-import_search_strategy`: blastn, blastp, blastx, tblastn, tblastx, rpsblast, rpstblastn) | text | Bioseq-sets around the queries (`set`) | `strategy_<program>.asn` (`-export_search_strategy`) |
| rpsbproc (`rpsbproc -i`, an rpsblast archive) | text | Seq-aligns through `segs disc` (`align`), User-objects through `data objects` (`user`), Seq-loc mixes in a feature's location (`mix`) | `rpsblast_archive.asn` |
| makeblastdb (`-input_type asn1_txt`, `asn1_bin`) | text, binary | Bioseq-sets around the Seq-entry (`set`), Seq-loc mixes in a feature's location (`mix`) | `entry.asn`, `entry.ber` |

The case names of `results.tsv` are `<input>_<kind>_<encoding>[_f<outfmt>]_<depth>`; archive depths are 7,000 and
100,000, the others 20,000 and 100,000. The archive at `-outfmt 11` writes the whole nest back, a report that grows as
the square of the depth (589,791,405 bytes at 7,000 levels), so it has no 100,000-level row.

## What NCBI does

The reader of each encoding reads a value whose type holds values of its own type by recursion on the main thread's
stack: `ReadObject` (`c++/include/serial/impl/objistr.inl:93-96`), entered from each member
(`c++/src/serial/member.cpp:710-711`) and variant (`c++/src/serial/variant.cpp:471-472`), through the choice
(`ReadChoiceSimple`, `c++/src/serial/objistr.cpp:1482-1500`) and the container, which reads each element with
`ReadData` (text `c++/src/serial/objistrasn.cpp:1246-1274`, element at `:1259`; binary
`c++/src/serial/objistrasnb.cpp:956-1000`, element at `:979`). All the programs here read through it, so a nest of
some thousands of levels fills the 8 MiB stack and NCBI ends with SIGSEGV: exit status 139, no report (makeblastdb
only the first lines of its log, no database).

The depth at which it crashes depends on the input kind. NCBI with an 8 MiB stack (`ulimit -s 8192`) crashes from
these depths: `bisect.tsv` has the last depth that was read and the first that crashed, found by bisecting 500 to
20,000 levels in steps down to 50, one run per depth (a run can start the stack a few hundred bytes elsewhere, so
depths between the two values crash in some runs only, as in the PSSM and mask surveys).

| input and nest | last read / first crash |
|---|---|
| archive `align`, text (`blast_formatter -outfmt 9`) | 5,717 / 5,755 |
| archive `align`, binary | 5,679 / 5,717 |
| strategy `set` (blastp) | 5,070 / 5,108 |
| rpsbproc `align` | 5,603 / 5,641 |
| rpsbproc `user` | 2,898 / 2,937 |
| rpsbproc `mix` | 6,669 / 6,707 |
| makeblastdb `set`, text | 5,070 / 5,108 |
| makeblastdb `set`, binary | 5,031 / 5,070 |
| makeblastdb `mix`, text | 6,859 / 6,897 |
| makeblastdb `mix`, binary | 6,783 / 6,821 |

The rows are of NCBI's Linux x86-64 release of 2.17.0, and rpsbproc's of the bioconda package of rpsbproc 0.5.1. The
bioconda build of BLAST+ 2.17.0 crashes earlier on the archive: 5,565 / 5,603 in text and 5,451 / 5,489 in binary
(`bisect.tsv`, the rows ending in `_bio`).

The depths of `results.tsv` are deeper than every value of this table. NCBI with 8 MiB crashes (139) in all 3 runs of
each of the 18 rows at 7,000 and 20,000 levels (54 of 54 runs) and in the one run of each of the 10 rows at 100,000
levels. With no stack limit (`ulimit -s unlimited`) NCBI reads every one of them, up to 100,000 levels, exits 0 and
writes the normal report: for example 211,274 bytes (`-outfmt 9`, 7,000 levels) or 3,001,274 bytes (100,000 levels)
for an archive, 4,282 bytes for the blastp strategy, 393 bytes of log and a database for makeblastdb. At depths 0,
1 and 10 the run with 8 MiB and the run with no limit give the same exit status, stdout and stderr in all 49 cases
that were tried, so the crash is the depth's (`raw_sanity.tsv`; its LOSAT runs are of the build before this change's
rpsbproc fix, which does not touch these depths).

## What LOSAT does

LOSAT reads these inputs with its shared reader, which keeps the levels on the heap (`TypedReader::nest`,
`LOSAT/src/report/serial/asn_types/typed.rs`), so a nest takes memory and no stack, and it reads every depth as far as
memory allows. Under the same 8 MiB stack limit it writes the bytes of NCBI's run with no stack limit: `results.tsv`
has the exit status, the stdout and stderr sizes of the three runs and, in `losat = ncbi_unlimited`, whether LOSAT's
exit status, stdout (SHA-256 prefix) and stderr (SHA-256 prefix) are NCBI's of the run with no stack limit
(makeblastdb: its database files too). `ncbi_8MiB = ncbi_unlimited` says the same of NCBI's first 8 MiB run, and is `no`
in every row, as the crash shows.

Two kinds of rows are not equal, by documented refusals of LOSAT and not by depth (the `note` column):
- `ss_set_rpsblast`, `ss_set_rpstblastn`: LOSAT does not import a strategy of rpsblast and rpstblastn
  (`docs/manual/src/refusals.md:53`), at every depth, 0 included; exit status 1, nothing on stdout.
- `rpsbproc_align_text`: LOSAT refuses a Seq-align with `disc` segments in an rpsbproc archive
  (`docs/manual/src/refusals-edge-cases.md:278`), from depth 1; exit status 1. Only NCBI's rows are evidence here.

The rows `rpsbproc_user_text` are the next section.

LOSAT's words are mapped to NCBI's before the comparison (LOSAT writes its own version line and banner): the runs
replace, in stdout (first megabyte) and stderr,
`ident "LOSAT 0.2.0"` by `ident "2.17.0+"` (archive text), the length-prefixed `LOSAT 0.2.0` of a binary archive
by `2.17.0+`, rpsbproc's banner `Post-RPSBLAST Processing Utility (LOSAT 0.2.0)` by `... v0.5.1`, and in stdout line 1
`BLASTP (LOSAT 0.2.0)` by `BLASTP 2.17.0+`. The stdout and stderr sizes of `results.tsv` are the
bytes written, before this mapping, so they can differ by a few bytes where the hashes are equal (rpsbproc stderr 485
and 492 bytes).

makeblastdb: the log's `current time`, the seconds and the working directory are masked, and in the database files
the `last-updated` of the `.njs` and the date text of the `.nin` with its length prefix. `dbfiles` lists each file
as `name:bytes:SHA-256 prefix` of the masked file; LOSAT's equal NCBI's no-limit run. The log's size before masking
differs by 2 to 5 bytes (NCBI 392 to 398, LOSAT 389 to 393), all in the masked fields, since the masked logs are equal.

## rpsbproc nested User-objects and Bioseq-sets

Before this change LOSAT's rpsbproc read nested User-objects and Bioseq-sets with its own recursive grammar, outside
the shared reader, and overflowed its 8 MiB stack from 9,536 levels (last read / first overflow 9,497 / 9,536; NCBI's
8 MiB band for the same input is 2,898 / 2,937). This change reads every level below the first through the shared
reader, so the `rpsbproc_user_text` rows (and `rpsbproc set` at 20,000 levels: NCBI with no stack limit exits 3 with
`CSeq_entry::GetSeq(): Invalid choice selection: NCBI-Seqset::Seq-entry.set`, since rpsbproc takes each query entry
as a Bioseq) are LOSAT's result after the change.

With this change LOSAT's `rpsbproc_user_text` rows (20,000 and 100,000 levels of User-objects through `data objects`)
give the result of NCBI's run with no stack limit (`losat = ncbi_unlimited` is `yes`). The same holds, in runs outside
these tables, for User-objects nested 100,000 levels through a User-field's `data object`, through `data fields` and
through the three alternating, and for query Bioseq-sets nested 20,000 and 100,000 levels: exit status 3 and NCBI's
stdout, with stderr's messages in LOSAT's words (it does not name NCBI's exception class
`(CInvalidChoiceSelection::eFail)`; PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12). The build before the change
aborted on each of these runs and rows (exit status 134). The unit tests `user_values_nest_to_any_depth` and
`query_sets_nest_to_any_depth` (`LOSAT/src/rpsbproc/archive_tests.rs`) read these nests on a small stack.

## The runs

Each row of `results.tsv` is one case with NCBI's three runs with 8 MiB (`rc/rc/rc`, then stdout/stderr bytes of the
first; the 100,000-level rows have one run), NCBI's run with no stack limit and LOSAT's run with 8 MiB, each as
`rc/stdout bytes/stderr bytes`. `build_results.py` makes it from the raw tables (`raw_main.tsv`, `raw_big.tsv`: one
line per run):

```sh
python3 -I build_results.py raw_main.tsv raw_big.tsv > results.tsv
```

Commands. The seeds: `seeds/COMMANDS.txt` (`$NCBI`: NCBI's Linux x86-64 release of 2.17.0,
`ncbi-blast-2.17.0+-x64-linux.tar.gz`; `$BIOCONDA`: the bioconda build of 2.17.0; rpsbproc: the bioconda package of
0.5.1). The release has `blast_formatter` and `deltablast` too; the NCBI runs of `blast_formatter` in
`raw_sanity.tsv`, `raw_main.tsv` and `raw_big.tsv` are of the bioconda build. The release's `blast_formatter`, run on
the same inputs with the same wrapper (`raw_release.tsv`), gives the same exit status, stdout and stderr (bytes and
SHA-256 prefixes) in every one of those runs, at depths 1 and 10 and at 7,000 and 100,000 levels, so those rows are
the release's too. Each run, from `LOSAT/` (makeblastdb in an empty directory), with `$STACK` 8192 or `unlimited` (in
KiB):

```sh
python3 -I gen_asn1_nests.py seeds/archive.asn align 7000 > in.asn
bash -c 'ulimit -c 0; ulimit -s $STACK; exec env -i HOME=$EMPTY PATH=/usr/bin:/bin BLAST_USAGE_REPORT=false \
  timeout 60 unshare -cn prlimit --as=8589934592 -- "$@"' _ blast_formatter -archive in.asn -outfmt 9
```

The other programs: `$PROG -import_search_strategy in.asn`; `rpsbproc -i in.asn -d tests/fixtures/rpsbproc/data -t doms`;
`makeblastdb -in in.asn -input_type asn1_txt|asn1_bin -dbtype nucl -out db`. LOSAT's runs are `losat $PROG ...`
with the same wrapper, `losat blast_formatter -archive ...` included. The timeout is 900 s at 100,000 levels.

The tables come from four phases of these runs: `sanity` (depths 0, 1 and 10 of every case; NCBI 8 MiB, NCBI no
limit, LOSAT), `bisect` (`bisect.tsv`), `main` (18 rows: three NCBI 8 MiB runs, NCBI no limit, LOSAT; `raw_main.tsv`)
and `big` (100,000 levels: one NCBI 8 MiB run, NCBI no limit, LOSAT; `raw_big.tsv`). Every run had the network off
(`unshare -cn`). `raw_release.tsv` (2026-12-06) has NCBI's runs only, in the same phases and columns: the release's
`blast_formatter` on the archive cases and the deltablast strategy at depths 0, 1, 10, 20,000 and 100,000 in the
release (`deltablast`) and in the bioconda build (`deltablast_bio`).

## Cases dropped

After the sanity run at depths 0, 1 and 10 these are not rows, with the reason:
- archive `set` (Bioseq-sets around the queries): NCBI's blast_formatter ends with SIGSEGV (139, no output) at depth 1 and
  10 even with no stack limit, and LOSAT writes the report: not a depth case but another finding (the input at
  depth 1: `python3 -I gen_asn1_nests.py seeds/archive.asn set 1`, 6,423 bytes).
- strategy `mix` and `user`: LOSAT refuses a query Bioseq with annotations ("a query Bioseq with annotations is not
  supported") and a query's user object at every depth, depth 0 included, so they show nothing about depth (a
  documented refusal).
- strategy of psiblast and deltablast: their seeds fail in NCBI itself (exit status 3: psiblast "Could not calculate
  ungapped Karlin-Altschul parameters", deltablast "Missing options", in the release and the bioconda build alike),
  and LOSAT refuses their import by name (`docs/manual/src/refusals.md:53`). deltablast's reader still crashes on a
  deep strategy with 8 MiB, from 5,108 levels in the release (last without a crash 5,070) and from 4,955 in the
  bioconda build (4,917; `bisect.tsv`, `ss_set_deltablast` and `ss_set_deltablast_bio`); at 20,000 and 100,000
  levels both crash with 8 MiB and exit 3 with no stack limit (`raw_release.tsv`). rpsblast and rpstblastn stay,
  with LOSAT's refusal.
- rpsbproc, binary archive: rpsbproc 0.5.1 processes 0 queries of a binary archive at every depth ("All done, 0
  queries processed", no data), LOSAT the same (`LOSAT/tests/fixtures/rpsbproc/CASES.tsv:67`), so no nest is read.
- rpsbproc `set`: NCBI with no stack limit exits 3 at depth 1, 10 and 20,000 (the GetSeq error above), so its report
  is not a search result; it is the probe of the previous section, not a row.
