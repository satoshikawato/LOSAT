# rpsbproc fixtures (PS16a-PS16d, PS16-Q1)

Inputs and frozen NCBI outputs for `losat rpsbproc` (NCBI rpsbproc 0.5.1, the 2025-05-13 package).

## Provenance

- Archives (`arch/*.asn`): NCBI BLAST+ 2.17.0 `rpsblast -outfmt 11`, one thread, against CDD v3.22
  (`Cdd_LE.tar.gz` of 2026-10-27, run in its directory as `-db Cdd`), queries from E. coli K-12 MG1655
  (`GCF_000005845.2_ASM584v2_protein.faa`). The commands are in `ARCH_COMMANDS.tsv`. `lcl.asn` searches a profile
  database made by `makeprofiledb` whose ids are `lcl|` (LOSAT's rpsblast fixture `prof_rps`). `bin.asn` is the binary
  archive (`ARCHIVE_FORMAT=bin`), `one.xml` is `-outfmt 5`, `garbage.txt` is not an archive.
- `arch/bad/*.asn`: `one.asn` edited by hand (truncated, an unknown member, a duplicate member, a trailing comma, no
  `results`, no `alignments`, comments, CRLF line ends, two objects without a line end between them, and so on).
  Keep their bytes as they are (CRLF included).
- `data/`: the CDD v3.22 data files of NCBI's FTP site (taken 2026-11-11; `family_superfamily_links` as rewritten on
  2026-11-04), cut to the rows that the archives reach. `cdtrack.txt` is empty, as NCBI publishes it for v3.22.
  For every case, NCBI's output with this cut data equals its output with the full files.
- `oracle/<case>.{out,err,rc}` (and `.outfile` for `-o`): NCBI's rpsbproc 0.5.1 Linux x64 binary of the 2025-05-13
  package, run in a directory that holds `arch/` and `data/`, with the arguments of `CASES.tsv` and stdin from
  `/dev/null` unless the case names a file. Bioconda's `rpsbproc 0.5.1` (built on the BLAST+ 2.17.0 toolkit) gave the
  same bytes for every case.
- The cases of the PS16a review (2026-11-11; the same two NCBI binaries, same bytes), run as above:
  - `root/*.asn`, which the tests copy to the run directory itself (the report's header names the `-i` file as given):
    `bracket_member.asn`, `neg0_length.asn`, `org_descr.asn` and `nolength.asn` are `arch/one.asn`, an edited copy of
    it and `arch/one.asn` again (a member id in brackets, `length -0`, an `org` descriptor, no `inst.length`; oracle
    requests O3-2, O3-1, O3-6, O3-9 of the review's angle 3). `q_tab_utf8.asn` is NCBI rpsblast 2.17.0's own archive
    (`-db Cdd -evalue 0.01 -outfmt 11`, CDD v3.22) of two copies of `NP_414783.1` whose definition lines hold a TAB and
    a UTF-8 letter (O3-10).
  - `data_with/<dir>/`: the data files of `data/` that the case `d_<name>` edits; the tests make `<dir>/` from `data/`
    and these files (oracle request A4-1 of the review's angle 4): `d_acc0` adds a `cddid.tbl` row with an empty
    accession, `d_wsline` a line of one space, `d_annot10` a `cddannot.dat` line whose coordinates are its last
    field, `d_bs12` writes the threshold of `smart00421` as `0x10`, `d_bsnul` writes the bit score of `CHL00113` as
    `1x`, a 0 byte and `y` (NCBI quotes the string up to the 0 byte, exit 2), and `d_ct3`'s `cdtrack.txt` is the line
    `smart00421` alone.
  - `xml_missing_input`: `-i` names a missing file and the standard input is XML (oracle request M4 of the review).

- The rows `full_o_*`, `logstdout_mat` (`linux`) and the `device` rows (line RG item T8b, 2026-11-27): NCBI's rpsbproc
  0.5.1 Linux x64 binary (the one of `oracle/`, copied from ws with its `libstdc++` and `libbz2`; its 83 probe runs of
  the item gave Bioconda's bytes) on the local machine under `unshare -rn`, by
  `remaining-gaps-20261112/T/t8b/tools/freeze_rp.py` (a run as the test runs it; standard output on `/dev/full`, a
  pipe closed before the start, standard error so, standard error on `/dev/full`, standard error into the pipe of
  standard output). `rc` holds the exit status, or minus the signal that ended NCBI's process (`-13`: SIGPIPE).
  The `device` rows `closed.*.logstdout*` and `errclosed.missing.logstderr` (a post to `-logfile /dev/stdout` or
  `/dev/stderr` on a pipe whose reader has closed it; fix round 1 of line RG item T8b, 2026-11-27) are of the same
  binary, by the same script, on the same machine.

## CASES.tsv

`case`, `use` (`compare`: LOSAT must give the same stdout, stderr and exit code; `linux`: the same, on Linux only; `device`: the same on Linux with a stream on a device that fails, the mode the case's first word (`full`, `closed`, `errclosed`, `errfull`, `merged`; `tests/rpsbproc_fixtures.rs`, `rpsbproc_gives_ncbis_bytes_on_failed_and_closed_streams`); where NCBI's run ends with exit status 0 after a failed write of the report (the `linux` rows `full_o_*`, the `device` mode `full`) or NCBI's process is ended by SIGPIPE (`rc` `-13`), LOSAT's ends with `BLAST failed to write output` on standard error (not where standard error is the closed pipe) and exit status 6, and the rest is compared (PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 10); `refuse`: LOSAT refuses, exit 1, with
the bytes of `refused/<case>.{out,err,rc}`: the refusals of PS16b, PS16c and PS16d below; `widened` and `tied`: LOSAT's
bytes of `widened/` and `tied/`, below), `stdin` (`-` = empty), `setup`
(`data-without:<file>`: a directory `data_missing/` holding the data files except that one; `data-with:<dir>`: a
directory `<dir>/` holding the data files with those of `data_with/<dir>/` in their place; `data-with:<a>+<dir>`: the
same with those of `data_with/<a>/` first, then those of `data_with/<dir>/`), `arguments` (split on
spaces). PS16a's cases of `-t feats`, `-t both` and the default `-t` (named `refuse_*` until PS16b) are `t_feats`,
`t_both` and `t_default`.

Every file of `oracle/`, `refused/`, `tied/` and `widened/` is `<case>.<suffix>` of a row whose `use` reads it there, or
one of the tables `tied/CLASSES.tsv` and `widened/PAIRS.tsv`: the test `every_frozen_file_belongs_to_a_row` names each file
that no row reads, so a removed row's files go with it.

## Sites and motifs (PS16b)

- Archives added for PS16b (the same NCBI rpsblast 2.17.0 run, `-evalue 0.01`, commands in `ARCH_COMMANDS.tsv`):
  - `mstate.asn` (`BATCH_SIZE=1`: three sessions): NP_414781.1 and NP_416506.1 (cd08071, "Zn binding site", motif
    `HHD`), then NP_416542.1 (cd00438, "catalytic site", motif `HKY`). NCBI's `MotifCheck` keeps the positions of the
    first motif site it checks in the process (a function-static list) and checks every later motif site against them:
    the second query's `HHD` site prints, the third query's `HKY` site does not, across sessions.
  - `mfirst.asn`: NP_416542.1 alone; its `HKY` site prints.
  - `gen2.asn`: NP_416215.1 and NP_415978.1, whose hits have generic sites of hierarchy roots (with `ctprev`).
  - `motdom.asn`: NP_416435.1, a `MOTIFS` line of a curated domain (a source PSSM-ID other than 0).
  - `sdsite.asn`: NP_416698.1, sites and motifs of a structural domain (`sd`, source 0).
  - `sd2.asn` (PS16a): its second query NP_418053.1 has structural-domain hits and prints no `SITES` block.
- `data/` stays PS16a's. The PS16b archives read data sets of their own under `data_with/`, cut by the same rule
  (the rows the named archives reach), so that no file passes 64 KB:
  - `sites/`: the PS16b archives; `cdtrack.txt` empty (from `data/`), as NCBI publishes it for v3.22.
  - `ctprev/`: the PS16b archives and `three.asn`, with `cdtrack.txt` = their rows of the CDD v3.23 preview
    `cdtrack.txt` (`pub/mmdb/cdd/preview/cdtrack.txt`, 2026-11-04) and the `cddid.tbl` rows of the parents and roots
    those rows name: the `Generic` sites.
  - `rootpid/`: `gen2.asn` as `ctprev/`, but the parents and roots that `gen2.asn` does not hit (cd04410) are
    renumbered to PSSM-ID 100,000,000 + their own: a Generic site whose root has a PSSM-ID of 100,000,000 or more
    prints the root's accession instead of the number.
  - `badmotif/`: `mfirst.asn` as `sites/`, with the motif of cd00438 "catalytic site" written `K#R`, which NCBI's
    PROSITE parser refuses (exit 3, the output ends inside `SITES`).
- For every PS16b case, NCBI's output with the cut data equals its output with the full files (`ctprev/`: the full
  v3.22 files with the preview `cdtrack.txt`), and Bioconda's rpsbproc 0.5.1 gave the same bytes as NCBI's binary.
- The cases of the PS16b review (2026-11-12; oracle requests R1, R2, R5, R6, R20, R21; NCBI's binary and Bioconda's
  gave the same bytes), run as above. `data_with/rd1/`, `rd5/`, `rd4/`, `rd13/` and `rd14/` hold only `cddannot.dat`,
  that of `sites/` with the motif of cd00438 "catalytic site" (`HKY`) replaced; the cases lay them over `sites/`
  (`data-with:sites+rd1`):
  - `rd1` `Hx(0,10)K` and `rd5` `H{P}(0,10)K`: NCBI's match reads the residues `HKY` of the site beyond their end
    (the query has 185), but every byte there gives the same answer: the site prints.
  - `rd4` `K` 0xE9 `R`: a parse error whose message quotes the byte as it is (exit 3).
  - `rd13` `Hx(99999999999999999999)K` (`atol` gives `LONG_MAX`) and `rd14` `Hx(200000000000000)K`: the minimal map
    passes the string's `max_size()` (`basic_string::_M_replace_aux`) or needs 2e14 bytes (`std::bad_alloc`); exit 3,
    the report cut as for a parse error (NCBI run under `prlimit --as=4294967296`).
  - `arch/mfirst_delta.asn`: `mfirst.asn` with its query as `repr delta`, the residues in two `ext delta` literals
    (NCBIeaa, 100 and 85 residues); case `both.mfirst_delta` with `sites/`.
  - `arch/mfirst_stdaa28.asn`: `mfirst.asn` with its residues as NCBIstdaa codes, residue 49 the code 28 and
    residue 62 the code 255; `arch/mfirst_ncbi8aa.asn`: as NCBI8aa codes, residue 51 the code 200 (cases
    `both.mfirst_stdaa28` and `both.mfirst_ncbi8aa`, with `sites/`). NCBI converts both encodings with one table,
    which gives every code from 28 the byte 0xff: the site lines print that byte in place of the letter, and the
    `HKY` site of the NCBIstdaa query, whose `H` is residue 62, fails its motif and does not print.
- The cases of the second PS16b review (2026-11-12, oracle O2 on ws: NCBI's binary and Bioconda's 0.5.1, the same
  bytes), as above: `rd15` `Hx(4611686018427387903)K` and `rd18` `Hx(9223372036854775806)K`, minimal maps of 2^62 and
  2^63 - 1 letters, which NCBI's C++20 builds allocate (`max_size()` is 2^63 - 1) and fail with `std::bad_alloc`
  (exit 3, the report cut as for a parse error).
- `refused/<case>.{out,err,rc}`: LOSAT's own bytes (written from LOSAT's output and checked by hand: standard output is
  NCBI's up to the line before the refused site or query, standard error ends with the refusal; `(LOSAT {version})`
  stands for the version of the LOSAT under test). The refusals of
  PS16b (PD-LOSAT-NCBI-DEFECTS 1.15, explicit rejections):
  - `refuse_rd2.mfirst`: `data_with/rd2/` `Hx(0,10)W` (review oracle R4): NCBI's match reads beyond the residues
    `HKY` and its answer depends on the bytes there (NCBI's stack: the review's runs dropped the site, but no line of
    NCBI's code decides it).
  - `refuse_rd19.mfirst`: `data_with/rd19/` `H-{<}(0,67108863)-{<}(0,67108863)-K` (review 2 oracle O3): NCBI holds
    1.5 GiB of match records at once (exit 0 under a 4 GiB address space, `std::bad_alloc` under 1.5 GiB).
  - `refuse_rd20.mfirst`: `data_with/rd20/` `Hx(536870910)K` (O3): the minimal map's string of 512 MB grows to
    1 GiB while the old buffer lives (as rd19 on NCBI).
  - `refuse_nodata`: `arch/q_nodata.asn`, `mfirst.asn` without the query's `seq-data` (review oracle R19), with
    `sites/`: the site's positions are outside the (empty) residues, where NCBI reads memory outside the string
    (its two builds print different bytes). The same for a query whose `seq-data` is `gap`:
    `refuse_gap_query_sites` and `refuse_nt_gap_query_sites` (below).

## Nucleotide queries (PS16c)

- Archives added for PS16c: NCBI BLAST+ 2.17.0 `rpstblastn -outfmt 11`, one thread, against CDD v3.22 (run in its
  directory as `-db Cdd`), queries cut from the E. coli K-12 MG1655 genome (`NC_000913.3`) as 5 kb pieces named
  `mgNNNNN_<from>-<to>` (1-based genome positions); commands in `ARCH_COMMANDS.tsv`. They are stored gzip-compressed
  (`arch/*.asn.gz`, `gzip -9n`); the tests unpack each to `arch/<name>.asn` in the run directory before running, so the
  report's header names `arch/<name>.asn`.
  - `nt67.asn` (mg00067), `nt63.asn` (mg00063), `nt49.asn` (mg00049): hits in plus and minus frames, specific sites
    with codon ranges (minus strand descending), superfamilies, and Generic sites of hierarchy roots with `ntprev`.
  - `nt68.asn` (mg00068): `MOTIFS` lines of a structural domain (ANK repeats, source 0) on the plus strand;
    `nt68rc.asn`: the reverse complement of the same piece (title `..._rc`), the same motifs on the minus strand.
  - `nt60.asn`, `nt60t1.asn`, `nt60t2.asn`: mg00060 and the same piece 1 and 2 bases shorter at its end; its hits are
    on the minus strand, whose frame numbers follow the query length modulo 3.
  - `nt04amb.asn`: mg00004 with `N` at every 97th base from base 51, `R` at every 211th from 81 and `Y` at every 307th
    from 131 (`ncbi4na` Seq-data); a site codon with an ambiguous base prints `X`.
  - `nt67seg.asn` (`-seg yes`: `results.masks` with frames), `nt67e10.asn` (the default E-value).
  - `ntpair.asn`: mg00063 and mg00067 in one batch (one session, two queries).
  - `ntnohit.asn`: mg00001 to mg00010 with `-strand minus`, where NCBI's rpstblastn finds no hit: every query prints
    `DOMAINS` and `ENDDOMAINS` with nothing between.
  - `nt94had.asn`: bases 2,301-3,360 of mg00094 (genome 467,301-468,360): a HAD-domain hit whose "HAD signature
    motif I" site carries a motif.
  - `ntmix_p_n.asn` and `ntmix_n_p.asn`: PS16b's `mfirst.asn` (a protein query whose `HKY` catalytic site carries a
    motif) and `nt94had.asn` one after the other, in both orders. NCBI's motif state (`st_motif_pos`) is one per
    process, so it crosses from the protein session to the nucleotide one and back: the second session's motif site
    is dropped.
- `data_with/nt/`: the six data files cut to the rows these archives and `mfirst.asn` reach (the rule of `data/`);
  the description column of `cddid.tbl` (never printed) is cut to 24 characters to keep the file small.
  `data_with/ntprev/` (used as `data-with:nt+ntprev`): the rows of the v3.23 preview `cdtrack.txt` for those domains
  and `nt`'s `cddid.tbl` with the parents and roots those rows name. For every PS16c case, NCBI's output with these
  data equals its output with the full v3.22 files (with the preview `cdtrack.txt` for `ntprev`), and bioconda's
  rpsbproc 0.5.1 gives the same bytes.
- The cases of the PS16c review (2026-11-13; NCBI's binary and bioconda's 0.5.1 gave the same bytes, with these data
  and with the full v3.22 files), archives edited by hand as the review's oracles were (`gzip -9n`):
  - `ntnull1.asn`: `nt67.asn` with a second `Std-seg` in its first alignment whose only location is `null`
    (`loc { null NULL }`). NCBI's `seqlocs[0]->IsNull() || seqlocs[1]->IsNull()` skips it without reading a second
    location: the output is that of `nt67.asn`.
  - `ntshort2.asn`: `nt67.asn` with the Seq-data `iupacna "AC"` (its `length` stays 5000). With `-t doms` NCBI prints
    the hits (`ntshort2.doms`); where it translates the query for sites, see `refuse_ntshort2` below.
- `refused/` holds the refusals of PS16c (PD-LOSAT-NCBI-DEFECTS 1.16) too, each LOSAT's output cut where NCBI's goes on
  (checked against NCBI's output of the same case):
  - `refuse_ntshort2`: `ntshort2.asn` with `-t both`: NCBI's `TranslateAll` erases from an empty string after
    `ENDDOMAINS` (segmentation fault in both builds).
  - `refuse_natoprot`: `arch/natoprot.asn`, `three.asn` with `mol na` (the protein queries read as nucleotide ones:
    their Dense-seg hits in frame 1, their sites on the translation of their letters), `-t both -m std`: a site at
    residue 117 of a translation of 58 residues, where NCBI reads outside the string (NCBI's binary, bioconda's and
    NCBI's binary with the full data files print three different lines).
  - `refuse_ntnoids1`: `nt67.asn` whose first alignment has no ids in its segments (its query id comes from the
    first location): NCBI reads the hit id past the ids (segmentation fault after the `SESSION` line).
  (`refuse_ntplusmax` of PS16c is the `widened` row `ntplusmax.doms.std` since PS16-Q1, below.)

## The NCBI C++ Toolkit options (line RG, item E1c)

- The rows `e1c_*` (2026-11-13): `-dryrun` (rpsbproc's own `DryRun` after its `Init`), `-logfile log.txt` and
  `-conffile c.ini`. `oracle/<case>.{out,err,rc}` and `.outfile` / `.log` (the `out.txt` and `log.txt` the run
  made): NCBI's rpsbproc 0.5.1, the binary of the 2025-05-13 package and bioconda's (on the BLAST+ 2.17.0 toolkit),
  which gave the same bytes, run as the test runs LOSAT (the run directory above, no `LOSAT_` or `NCBI_` variable,
  `NCBI_CONFIG_PATH` = the run directory, stdin from `/dev/null` or the named file).
- `conf/`: the registry files of the setups `conf:<file>` (copied as `c.ini`), `ini:<file>` (as `rpsbproc.ini`) and
  `ncbirc:<file>` (as `.ncbirc`): `blast.ini` is `[BLAST]` alone; `garbage.ini` a line that is not an entry,
  `sec.ini` an unclosed section, `quote.ini` a value with a quote inside, `cont.ini` a continued value then a line
  that is not an entry (NCBI's report, exit 2); `bom2.ini` a UTF-8 byte order mark and one byte more (NCBI's
  `Error: (110.4) Error reading the registry after line 1: `, the run goes on); `bom1.ini` the first byte of one (as a
  `.ncbirc`: the same post; as a `.ini` NCBI posts nothing).
- The rows `i_ncbirc_*` (env parity item I, 2026-11-14): a `.ncbirc` with a syntax error (`ncbirc:garbage.ini`,
  `sec.ini`, `quote.ini`; not `cont.ini`, whose entry before the bad line LOSAT refuses as an entry it does not
  know). NCBI posts it once, at its configuration load (`Critical: (110.6) CNcbiRegistry:
  Syntax error in system-wide configuration file: ` and the exception, whose place names the build tree), then runs;
  with `-logfile` the post goes to the file. `oracle/i_ncbirc_*` is the binary of the 2025-05-13 package (its tree
  `/export/home/tomcat/TeamCity/Agent2/work/b895474bf74772ad/struct_tree`); bioconda's build names its own tree and
  is otherwise the same.
- `arch/bad/subj_sequences.asn`, `matrix_integer.asn`, `evalue_rawscore.asn` (the review of item E1c): `arch/one.asn`
  edited by hand: `subject sequences { }`, `MatrixName` `value integer 5`, `EvalueThreshold` `value cutoff raw-score
  5`. NCBI writes the `SESSION` line's tab before each getter throws; with `-o log.txt -logfile log.txt` its stream
  keeps the part of that line until the program ends, and writes it over the start of the exception's report.
  `matrix_integer_longdb.asn` is `matrix_integer.asn` with a database name of 5,000 bytes, which libstdc++'s buffer of
  8,192 bytes keeps (an insertion is written directly only when it does not fit in what is left);
  `matrix_integer_db8165.asn` one of 8,165 bytes, after which the buffer holds 8,190 bytes and takes the `char` of the
  next tab (`put`) without writing (the review 2 of item E1c).
- `use` `linux` (`linux_cout_longdb`): run only on Linux (`rpsbproc_gives_ncbis_bytes_through_a_pipe_on_linux`):
  `-logfile /dev/stdout` with the standard output a pipe, where glibc's buffer of `cout` (4,096 bytes) decides the
  order of the report and the diagnostics.
- With `-dryrun` NCBI reads no input and passes the XML input, and LOSAT gives its bytes (`e1c_dry_xml`).

## XML input (PS16d)

- XML added for PS16d: NCBI BLAST+ 2.17.0 `rpsblast -outfmt 5` and `rpstblastn -outfmt 5`, one thread, against CDD
  v3.22 (run in its directory as `-db Cdd`), on the queries of the PS16a-c archives (same options, so the same hits)
  and four new nucleotide queries; commands in `ARCH_COMMANDS.tsv`. They are stored gzip-compressed
  (`arch/x_*.xml.gz`, `gzip -9n`); the tests unpack each to `arch/x_<name>.xml` in the run directory before running,
  so the report's header names `arch/x_<name>.xml`. NCBI's rpsbproc posts `Warning: XML format support is deprecated!`
  and reads each `BlastOutput` document as one session (`SESSION 1 RPSBLAST 2.17.0+ Cdd BLOSUM62 0.01`: the version,
  the database, the matrix and `-evalue` of the document); unlike the archive path, `-e` drops the HSPs whose E-value
  is above it, and a query without a kept HSP prints as `Peptide` with no `DOMAINS` block, even a nucleotide one.
  - Protein (`data/`, `data-with:sites`): `x_three`, `x_one`, `x_tiny3` (`BATCH_SIZE=1`: still one document), `x_sd2`,
    `x_src2`, `x_qgap`, `x_dctr_e10` (the default E-value: the `-e` cases), `x_tie1`, `x_tie2`, `x_notitle`, `x_parsed`
    (`-parse_deflines`), `x_mfirst`, `x_gen2`, `x_motdom`, `x_sdsite`, `x_mstate` (the PS16b sites and motifs, the motif
    state across the queries of one document).
  - Nucleotide (`data-with:nt`): `x_ntr67`, `x_ntr67e10`, `x_ntr67seg`, `x_ntr68rc`, `x_ntr94had`, `x_ntr60`,
    `x_ntr60t1`, `x_ntr63`, `x_ntr04amb`, `x_ntpair`, `x_ntnohit` (the PS16c queries; NCBI builds a frame's residues
    from the HSP's query string, `-` where no HSP covers it, instead of translating the query).
  - New queries (`data_with/xnew/`, the rows their hits reach, the rule of `data_with/nt/`; `data_with/xnewprev/`
    the v3.23 preview `cdtrack.txt` rows, as `data-with:xnew+xnewprev`): `x_lcasem` (`three` with residues 21-60 lower
    case and `-lcase_masking`), `x_special` (deflines with `&`, `<`, `>`, quotes, `]]>`, `-->`; the second one holds
    `&amp;` and `&lt;x&gt;` as text, which NCBI's writer leaves unescaped and its reader decodes), `x_mix3` (no-hit
    queries around `one` and `three`), `x_nohit`, `x_lcl` (a profile DB with `lcl|` ids: `Hit_accession` `dom_rr1`
    gives PSSM-ID 0), `x_ntspec1` (mg00017 alone: its minus-strand PRK00915 hit is Specific here and Non-specific in
    the archive path), `x_ntspec2` (mg00006 with bases 1,001-1,600 lower case and `-lcase_masking`: the same for
    COG1047), `x_ntmix2` (a 600 nt polyA, mg00067 and a 6 nt query), `x_ntp` (`-parse_deflines`, an id without a
    title: `No definition line`).
  - Streams made by hand: `x_cat2` (`x_one` then `x_three`: two sessions), `x_cattrunc` (`x_one` then the first half
    of `x_three`: the cut document prints nothing), `x_lead` (white space before the document), `x_crlf`, `x_garbage`
    and `x_thenasn` (text or an ASN.1 archive after the document end the run), `x_emptyit` (no `Iteration`),
    `x_xml2` (`-outfmt 16`, BLAST XML2: no session), `x_mixpn` / `x_mixnp` (`x_mfirst` and `x_ntr94had` in both
    orders: the motif state crosses the two documents).
- For every PS16d case, NCBI's output with these data equals its output with the full v3.22 files (with the preview
  `cdtrack.txt` for the `*prev` sets), and bioconda's rpsbproc 0.5.1 gives the same bytes.
- Made by hand (PS16d's implementer, 2026-11-13): `arch/x_h_<name>.xml.gz`, edits of `x_one`, `x_three` and `x_ntr67`
  for the edges of NCBI's XML reader and of `ParseBlastOutput` (generator `PR/tmp/impl16d/scripts/gen_h1.py` and
  `gen_h2.py` of the task folder); `oracle/x.h_*` are NCBI's bytes in the fixture layout (both 0.5.1 builds the same,
  and the same with the full v3.22 files). The getters of OPTIONAL members that NCBI's code calls unguarded
  (`x.h_nomatrix`: the session line cut before the matrix; `x.h_noalen`, `x.h_noframe`; `x.h_noalen.e`: not reached for
  an HSP above `-e`), libstdc++'s `basic_string::replace` out of range (`x.h_from0`: a hit from residue 0; `x.h_qlen2`,
  `x.h_ntqlen2`: queries shorter than their hits), gaps and leading or trailing gaps in the alignment strings
  (`x.h_qgap`, `x.h_gaps2`, `x.h_lead`; `x.h_hshort1`: `Hsp_hseq` one letter short, its terminating 0 read as a
  residue), a query string that the alignments make longer (`x.h_qlen50`), entity and character references
  (`x.h_defent`: UTF-8 of `&#233;` and `&#x1F600;`, `&#0;` dropped; `x.h_defbigref`: a reference of 2^32 - 1 ends the
  text and a CDATA section follows), CDATA (`x.h_cdata`), NCBI's end-of-line handling (`x.h_defcr`), the declared
  encoding (`x.h_latin1`, `x.h_cp1252`: bytes from 0x80 converted to UTF-8; `x.h_ebcdic`: unsupported, no session),
  a comment between members (`x.h_comment`) and inside text (`x.h_defcomment`: the document fails), an unknown
  member, a missing mandatory member and two members out of order after a good document (`x.h_unknown`,
  `x.h_missmand`, `x.h_order`: one session), `<Iteration_hits/>` (`x.h_selfhits`), a byte order mark right after the
  first document's last `>` (`x.h_bom2`: skipped, two sessions; the PS16d review's `r_bom2tight`) and after a line end
  (`x.h_bom2nl`: not skipped, one session), `-2147483648` and `2147483648` as
  INTEGER values (`x.h_intmin`: read as INT_MIN, unused; `x.h_intover`: overflow, no session), an empty REAL
  (`x.h_evalempty`: 0), `Hit_accession` beyond `long` and with leading white space (`x.h_acchuge`, `x.h_acclead`),
  a score beyond `int` (`x.h_scorehuge`: NCBI's `(int)` of it is never read), frames on a protein query
  (`x.h_frame1`, `x.h_frame4`, `x.h_framem1`; `x.h_tframe2nd`: frame 1 on the first two HSPs of `x_three`) and frame
  0 and 4 on a nucleotide one (`x.h_ntframe0`, `x.h_ntframe4`), a query length below the hits' ends
  (`x.h_ntqlen1500`).
- NaN values (PS16d review S1-1 and S3-3; NCBI's `HUGE_VAL/HUGE_VAL`, printed `-nan`): `Parameters_expect` `nan`
  (`x.h_nanexpect`, the review's `x_nan`), an archive's E-value threshold `NOT-A-NUMBER` (`nan_threshold`,
  `arch/bad/a_nan.asn`, the review's `a_nan`) and a hit's `e_value` `NOT-A-NUMBER` (`nan_hit`,
  `arch/bad/a_nanhit.asn`, both edits of `arch/one.asn`), a kept `Hsp_evalue` or `Hsp_bit-score` `nan` (`x.h_evalnan`,
  `x.h_bitnan`), every third `Hsp_evalue` of `x_three` (`x.h_tnan3`), and in `x_ntr67e10` (47 HSPs, 18 and 22 in frames
  +1 and -1, so that NCBI sorts many hits with NaN keys) every third `Hsp_evalue` (`x.h_ntnanthird`), every one
  (`x.h_ntnanall`) and every fourth `Hsp_bit-score` (`x.h_ntbitnan`). NCBI's bytes in the fixture layout, both builds
  the same, cut data = full data.
- `refused/refuse_x*`: LOSAT's bytes for the hand-made XML that it refuses (PD-LOSAT-NCBI-DEFECTS 1.17): an
  attribute (`refuse_xattr`), a namespace prefix (`refuse_xns`), a control character (`refuse_xctrl`; NCBI replaces it
  and posts a warning), an `Hsp_hseq` two letters short (`refuse_xhshort2`),
  a protein query of length -3 (`refuse_xqlenneg`: NCBI's string of 2^32 - 3 bytes, `std::bad_alloc` by the address
  space), a nucleotide query of 1 base (`refuse_xntqlen1`: frames of 1,431,655,765 residues) and of 2 bases
  (`refuse_xntqlen2`: empty frames, whose residues NCBI writes over the strings' terminator, undefined). Each is NCBI's
  standard output cut at a line end (before the document's session for what the reader refuses, before the query
  for the rest) and its standard error up to the same point, then the refusal.
  (`refuse_xcoordmin` of PS16d is the `widened` row `x.h_qfmin.doms` since PS16-Q1, below.)

## Coordinates past NCBI's `int` (PS16-Q1, PD-LOSAT-NCBI-DEFECTS exception 12)

The Owner's Q1 = B (2026-11-14): where rpsbproc 0.5.1's signed `int` coordinate arithmetic overflows (undefined; its
two builds wrap it), LOSAT computes the value. Each case at the limit sits beside its nearby input, whose coordinates
are moved away from the limit by a known shift; the nearby row is a `compare` row (NCBI's bytes), and LOSAT's bytes of
the limit equal them moved back by that shift (the input file's name aside). Made 2026-11-14 by `gen_oracle.py` and
`gen_fixrows.py` of the task folder (`psiblast-20261025/PR/tmp/impl16q1/`, `oracle/INDEX.md` there); NCBI's binary and
bioconda's gave the same bytes in every case.

- `widened/<case>.{out,err,rc}`: LOSAT's bytes for the rows of `use` `widened`, where NCBI's builds print the wrap:
  - `ntplusmax.doms.std`, `ntplusmax.doms.rep.f` (`arch/ntplusmax.asn`: `nt67.asn` whose first alignment, plus strand,
    ends at base 2^31, `to 2147483647`; NCBI prints the end `-2147483648`, LOSAT 2147483648): nearby
    `ntplusmax3.*` (`to 2147483644`, end 2147483645; shift 3).
  - `ntminusmax.doms.std` (`nt67.asn` whose first minus-strand alignment ends at `to 2147483647`: `alignedLen` of
    715,827,882 codons, the end printed 2147483648, NCBI `-2147483648`): nearby `ntminusmax1.doms.std` (`to
    2147483646`, the same `alignedLen`, end 2147483647; shift 1).
  - `ntmotifmax.feats.std` (`nt68.asn` whose first sd00045 alignment is moved 2,147,483,047 bases, so that its first
    ANK motif starts at base 2^31; data `data_with/ntmot/`, `nt` without sd00045's `oligomer interface` site, so that
    the moved hit prints its motifs only; NCBI prints that motif's start `-2147483648`, LOSAT 2147483648): nearby
    `ntmotifmax3.feats.std` (moved 3 bases less: every number of the three motifs 3 lower).
  - `x.h_qfmin.doms` (`arch/x_h_p_coordmin.xml`, `Hsp_query-from` -2147483648; NCBI's `replace` throws at
    position 2147483647, LOSAT's at 18446744071562067967): nearby `x.h_qfmin1.doms` (`x_h_p_qfmin1.xml`,
    -2147483647: position 18446744071562067968; shift 1).
  - `x.h_qtmin.rep` (`x_h_p_qtmin.xml`, `Hsp_query-to` -2147483648: NCBI's wrapped range to 2^31 - 1 makes the hit a
    representative; LOSAT's ends below its start, so it prints no DOMAINS): nearby `x.h_qtmin1.rep` (-2147483647, the
    same bytes).
  - `x.h_hfmin.std` (`x_h_p_hfmin.xml`, `Hsp_hit-from` -2147483648: NCBI's wrapped domain start marks the hit `N`,
    LOSAT's -2^31 - 1 does not): nearby `x.h_hfmin1.std` (-2147483647, the same bytes).
  - `x.h_ntmqfmin.rep` (`x_h_n_mqfmin.xml`: `x_ntpair.xml` whose first minus-frame HSP has `Hsp_query-from`
    -2147483648; NCBI's wrapped range reclassifies the hit and drops its line, LOSAT prints it with start
    `-2147483648`): nearby `x.h_ntmqfmin1.rep` (-2147483647, start `-2147483647`; shift 1). `x.h_ntphfmin.rep`
    (`x_h_n_phfmin.xml`: the first plus-frame HSP's `Hsp_hit-from` -2147483648; NCBI marks the hit `N`, LOSAT does
    not): nearby `x.h_ntphfmin1.rep` (the same bytes). The PS16-Q1 review's oracle `nx` (both builds, full CDD v3.22
    data; the cut data `nt` gives the same bytes).
  - `widened/PAIRS.tsv` names each `widened` row's nearby row and its shift (the numbers that move, as `old=>new`);
    the test `widened_rows_are_their_nearby_rows_moved_back` makes each `widened` row from NCBI's bytes of its
    nearby row (`oracle/`) with that shift and the input's name, and compares.
- `compare` rows whose limit gives NCBI's bytes too (the overflow ends in an `unsigned int` or is not printed):
  `ntslen.both.std` / `ntslen1.both.std` (`nt67.asn` whose first subject interval runs from 2^32 - 5 to 2^31 - 2,
  `t - f + 1` = 2^31 + 4, and to 2^31 - 7, 2^31 - 1), `x.h_qtmin.full` / `x.h_qtmin1.full` (the hit of `x_h_p_qtmin.xml`
  in `-m full`: its end `-2147483648` in both), `x.h_hfmax.both` / `x.h_hfmax5.both` (`x_one.xml` with a query gap at
  column 11 and `Hsp_hit-from` 2147483638, so that `++hf` passes 2^31 - 1, and 2147483633), `x.h_span.doms` /
  `x.h_span1.doms` (a query of length 0, `Hsp_query-from` 0 and `Hsp_query-to` 2147483647: "see if NA"'s span 2^31,
  and 2147483646).
- `mse86.both`, `mse76.both` (`compare`, NCBI's bytes; PD-LOSAT-NCBI-DEFECTS rule 2): the PS16-Q1 review's oracle `mse`,
  `three.asn` whose three 199908 Dense-segs have their subject starts moved by K, with 199908's site positions moved
  by K in the layers `data_with/mse86` and `data_with/mse76` (`cddannot.dat`, `cddannot_generic.dat`). At K =
  2147483586 (`arch/mse86.asn`) the last segment passes model position 2^31 - 1: NCBI's `MapSegSet` end, an
  `unsigned int` sum stored in an `int`, wraps, two of the eight Zn sites stay unmapped and no SITES line is printed;
  at K = 2147483576 (`arch/mse76.asn`) the SITES line is printed. Both builds the same.

## Tied hits (line LIB, item S1, PD-LOSAT-NCBI-DEFECTS 1.67)

The Owner's decision of 2026-11-20: `losat rpsbproc` sorts with Rust's standard sort. Hits of one query with
equal E-value and bit score keep their input order, where NCBI's `std::sort` leaves them in an order of its own. A NaN
E-value or bit score sorts after every number of its key (Owner-delegated, 2026-11-20). The rows whose output this
changes are of `use` `tied`:

- `tied/<case>.{out,err,rc}`: LOSAT's bytes (written from LOSAT's output of 2026-11-20 and checked against NCBI's
  `oracle/` files, which stay): `tie1.std`, `tie1.std.f`, `tie1.full`, `tie1.full.f` and `x.tie1.doms.full` (two
  `smart00634` hits with E-value 3.15371e-14 and bit score 70.4332 change places), and `x.h_tnan3.full`,
  `x.h_tnan3.both`, `x.h_ntnanthird.full` and `x.h_ntnanthird.both` (NaN E-values, made by hand, above: the hits with
  NaN keys come last, and which hits are representative, `Specific` or a superfamily's, with their sites, follows).
- `tied/CLASSES.tsv`: for each row, the blocks and lines in which LOSAT's standard output differs from NCBI's. The test
  `tied_rows_differ_from_ncbi_only_in_the_order_of_tied_hits` recomputes them from `oracle/` and `tied/`: standard
  error and exit status are NCBI's; the standard output differs only inside query blocks, in a `tie` block (runs of
  DOMAINS lines of one query, E-value and bit score, with the same hit types on both sides) or in a `nan` block (a
  query with a NaN E-value or bit score), and the counts must equal the table's. Lines are counted as a diff counts
  them: the lines of each block that a longest common subsequence of NCBI's and LOSAT's block leaves out, NCBI's
  (`ncbi_lines`, removed) and LOSAT's (`losat_lines`, added), so that a changed line after a moved one counts too.

## Bytes outside 0x20..0x7E in an archive (line RG-KB, item 9(a))

NCBI's rpsbproc reads the archive with the toolkit's typed reader. In a VisibleString, each byte outside
0x20..0x7E is read as `#`, and NCBI posts `Error: (803.7) <stack path>`, `Bad char [0x<HEX>] in string at line <N>` and
the piece of the string being read. The posts come before the session, because the object is read whole first. A
UTF8String, such as a DefLine's title, keeps its bytes and posts nothing. The archives in `root/` are copies of
`q_tab_utf8.asn` with such bytes, made by `K/kb/i9a/mkin.py`, `K/kb/i9a/agent1/tools/mkin2.py`, and
`K/kb/i9a/review/mkrev6.py` of the task folder. NCBI's binary and Bioconda's 0.5.1 gave the
same bytes (2026-11-24), run as above:

- `vis_all.asn` (`vis_all.doms`, `vis_all.full`) puts such bytes in these places:
  - the `ident` (0x7F) and a query's `local str`;
  - a title with `""` and two bytes in one piece, and a `comment` across a line end;
  - a title whose byte is past the first 128 bytes of its run, and a `name`;
  - a `Seq-annot`'s `name` and its descriptor's `comment`, and a `string-list` of a `Blast4-value`;
  - a Dense-seg id, the search statistics and the archive's `messages`.
- `cm_bad.asn` (`cm_bad.doms`) has a `comment` with 0xE9, followed in the same `descr` by `nonesuch 5`, which is not a
  Seqdesc. The post comes first. Then NCBI's reader fails, and the run ends with no session and exit status 0.
- `two_e9.asn` (`two_e9.doms`) holds two archives, one after the other, with 0xE9 in a title of the second. Each object
  is read by a new stream, whose line 1 is the rest of the line on which the object before it ended. The title is on
  line 47 of the first object, so the post names line 48.
- `t_nul.asn` (`t_nul.doms`) has a 0 byte in a title. The piece is quoted with the byte as it is.
- `t_tab_title2.asn` (`t_tab_title2.doms`) has a TAB (0x09) at the start of a title, a second one after 130 more
  bytes and a 0xE9 after it. A TAB is a byte outside 0x20..0x7E too. Each of the three posts quotes the piece that
  holds the byte: the first 128 bytes of the string, then the rest.
- `t_tab_delayed.asn` (`t_tab_delayed.doms`) has a TAB in a `pub`'s author name, which NCBI's reader skips (the
  delayed member `Auth-list.names`: its post quotes no piece), and in the `pub`'s title.
- `t_cr_typed.asn` (`t_cr_typed.doms`) has a lone CR (0x0D) inside a `comment`, followed by 0xE9. The CR ends a line,
  so the post names the next line and quotes the piece after the CR.

## Title-less annotated queries (line RG-KB, item 9c)

When a query `Bioseq` has no `title` descriptor but has `annot`, NCBI's `GetDescrTitleFromBioseq` scans its `ftable`
annotations in order, taking `Gene-ref.desc` when `CBioseq::IsNa` (`dna`, `rna`, `na`) and the first `Prot-ref.name`
otherwise (`aa`, `not-set`, `other`). An explicit `title` descriptor (even empty `""`) takes precedence over `annot`,
and a `NULL` `Seq-annot` or `Seq-feat` reached before a matching feature throws `CCoreException::eNullPtr` with a
host-dependent stack trace (refused by LOSAT). NCBI's official 0.5.1 binary and Bioconda's 0.5.1 gave the same bytes
on the compare rows below (2026-11-26), run as above:

- `annot_title_prot.asn` (`annot_title_prot.doms`, `annot_title_prot.full`) holds 6 `aa` queries covering `Prot-ref.name`
  selection (skipping non-`ftable` annotations, non-`prot` features, `Prot-ref` without `name`, and empty `name {}`, with
  a 0xE9 byte in `Prot-ref.name` posting 803.7 and replaced by `#`), `:Seq-annot`/`:Seq-feat` pointer syntax with a
  `name` descriptor and ignored `Seq-feat.title`, empty first `Prot-ref.name` stopping before a later feature, empty
  `title ""` overriding `annot`, explicit `title` overriding `annot { NULL }`, and a match preceding `NULL` elements.
- `annot_title_na.asn` (`annot_title_na.doms`) holds 7 queries covering `dna` with `gene` lacking `desc` (empty title),
  `dna` taking `Gene-ref.desc` with 0x7F posting 803.7, empty `Gene-ref.desc ""` stopping before a later feature, `rna`
  and `na` taking `Gene-ref.desc`, and `not-set`/`other` printing `Nucleotide` while taking `Prot-ref.name`.
- `refuse_annot_null.asn` (`refuse_annot_null.doms`) and `refuse_ftable_null.asn` (`refuse_ftable_null.doms`) are
  title-less queries whose `annot` or `ftable` reaches `NULL` before a matching feature (refused).

## Type prefixes and `NULL` pointers in the archive's grammar

NCBI's text ASN.1 reader takes, where the grammar holds a pointer, `NULL` or a value with a `:Type` prefix. The prefix
may name the declared type or another one. A value of another type is read as that type when NCBI's process has built
that class by then (a class of a value read before in the run, the type of a member or variant read or skipped, the
type of the elements of a named list read or skipped, even empty, or the type of an absent OPTIONAL reference member passed,
before it): its posts (803.7 for a bad byte) are made, and the archive's reading ends there. Another type ends the
reading without a message. The rows below are `arch/one.asn` edited; NCBI's official 0.5.1 binary and Bioconda's
0.5.1 gave the same bytes on the compare rows, run as above:

- `first_level_type_prefixes.asn`: `:Type` prefixes with the declared types (`:Seq-entry`, `:Seq-id`, `:Seqdesc`,
  `:User-field`, ...).
- `first_level_optional_nulls.asn`: `NULL` for optional members (`descr NULL`, `format-options NULL`, `id NULL`).
- `first_level_ignored_list_nulls.asn`: `NULL` elements in lists the reader skips (`descr { NULL }`, `data { NULL }`,
  `program-options { NULL }`, a `NULL` archive element).
- `first_level_bad_type_stop.asn`: a second archive whose `seq-set` element is `:Bioseq seq { ... }`; NCBI's reading
  ends there without a message, after the first archive's query.
- `first_level_type_bad_char.asn`: a `:Seqdesc` title with a 0x01 byte (803.7).
- `first_level_other_type_seq_id.asn` and `first_level_other_type_seq_descr.asn`: a `descr` element given as
  `:Seq-id local str` and as `:Seq-descr { title ... }`, each string with a 0x01 byte. NCBI posts 803.7 with the path of
  the value read as that type and drops the element (no queries processed).
- `first_level_other_type_absent_member.asn`: a `descr` element given as `:Dbtag` with a 0x01 byte. No `Dbtag` was read
  before it, but the `Bioseq-set` that holds the query passed its absent `coll` (an OPTIONAL `Dbtag` reference), which
  builds the class: NCBI posts 803.7.
- `first_level_other_type_read_before.asn` and `first_level_other_type_not_built.asn`: `:Score` with a 0x01 byte as a
  `descr` element of a second archive, after a first archive whose alignment holds scores (NCBI posts 803.7 after the
  first archive's report), and as one of the first archive (no `Score` read yet: the reading ends without a message).
- `first_level_other_type_present_member.asn` and `first_level_other_type_absent_list.asn`: `:Seq-loc` with a 0x01 byte
  as a `descr` element of a second archive, after a first archive whose alignment has an empty `bounds` (a list of
  `Seq-loc`; NCBI posts 803.7), and after one whose alignment has none (an absent list builds nothing: no message).
- `first_level_other_type_skipped.asn` and `first_level_other_type_skipped_unknown.asn`: in a `pub` descriptor, an author
  list whose `names` NCBI skips holds `:Dbtag` with a 0x01 byte (the skip posts 803.7 and goes on) and `:Nope` (the
  reading ends without a message).
- `first_level_other_type_named_list.asn`: `:Seq-align` with a 0x01 byte as a `descr` element of a second archive,
  after a first archive whose `alignments` is empty: reading the empty `Seq-align-set` (a named list) builds the
  class of its elements though no `Seq-align` was read, and NCBI posts 803.7.
- `first_level_other_type_passed_at_end.asn`: `:Seq-hist` with a 0x01 byte as a `descr` element of a second archive.
  The first archive's `inst` ends after `seq-data`; its absent `hist` (an OPTIONAL `Seq-hist` reference) is passed at
  the closing brace, which builds the class: NCBI posts 803.7.
- `first_level_other_type_annot_variant.asn`, `first_level_other_type_annot_member.asn`,
  `first_level_other_type_annot_passed_before.asn`, `first_level_other_type_annot_passed_at_end.asn` and
  `first_level_other_type_annot_named_list.asn`: a first archive whose query (with a title) has an `annot` that holds
  one protein feature (`data prot { name { "p" } }`, a `whole` location), then, as a `descr` element of a second
  archive with a 0x01 byte: `:Prot-ref` (the type of the variant `prot` read), `:SeqFeatData` (of the member `data`
  read), `:Feat-id` (`Seq-feat.id`, an OPTIONAL reference passed before `data`), `:SeqFeatSupport` (`Seq-feat.support`,
  passed at the feature's end) and, with an empty `desc` in the `Seq-annot`, `:Annotdesc` (the element of the named
  list `Annot-descr`). NCBI posts 803.7 in each.
- `first_level_other_type_titleless_variant.asn` and `first_level_other_type_titleless_passed_at_end.asn`: the same
  `annot` on a query without a title, whose title NCBI takes from the feature (see "Title-less annotated queries"), then
  `:Prot-ref` and `:SeqFeatSupport` as above: NCBI posts 803.7.
- `first_level_other_type_variant.asn` and `first_level_other_type_root.asn`: a `descr` element given as
  `:Blast4-queue-search-request` (the type of the variant `queue-search` of the request body read before it) and as
  `:Blast4-archive` (the archive's own class), each with a 0x01 byte: NCBI posts 803.7.
- `first_level_descr_null_after_title_taxid.asn`: a `gi` query whose `descr` holds a title, a `source` whose organism
  gives a taxon id, then `NULL`. NCBI reads no descriptor after both for a query without a local id.
- `refuse_entry_null.asn` and `refuse_field_null.asn` (`refused/`): a `NULL` `Seq-entry` in `seq-set` and a `NULL`
  `User-field` in the defline `data`, which NCBI keeps and later stops on with a NULL pointer stack trace (refused by
  LOSAT).
- `refuse_descr_null_before_taxid.asn` and `refuse_descr_null_before_title.asn` (`refused/`): the query of
  `first_level_descr_null_after_title_taxid.asn` with the `NULL` between the title and the `source`, and between the
  `source` and the title (the title last). NCBI stops on it with a NULL pointer stack trace (refused by LOSAT).

## A `DefLine` that is not a string

For a query with a local id, rpsbproc asks for the `DefLine` field of each `CFastaReader` user object as a string. A
value of another kind ends the run with exit status 3 and NCBI's invalid choice selection
(`CUser_field::C_Data::GetStr()`, naming the kind). The rows below are `arch/one.asn` edited, with NCBI's 0.5.1 bytes:

- `defline_non_string_int.asn`, `defline_non_string_fields.asn`, `defline_non_string_object.asn` and
  `defline_non_string_objects.asn`: the `DefLine` value is an `int`, `fields`, `object` or `objects`.
- `defline_str_then_int.asn`: a `str` `DefLine` and then an `int` one in the same object; the second one ends the run.
- `defline_non_string_nonlocal.asn`: an `int` `DefLine` on a query whose id is `other` (not local): the query is
  processed (exit status 0).
- `defline_int_no_length.asn` (no `inst.length`) and `defline_int_ncbipaa.asn` (`seq-data ncbipaa`), each with an
  `int` `DefLine`: rpsbproc reads the residues and the length first, so the run ends with the error of the length
  (`CSeq_inst::GetLength()`) or of the conversion (`Requested conversion not implemented`).
- `defline_int_stdaa28.asn`: an `int` `DefLine` on a query whose `seq-data` is NCBIstdaa `'1C1C'H`: the codes from
  28 convert to the byte 0xff, and the `DefLine` ends the run.
- `defline_int_gap.asn`: an `int` `DefLine` on a query whose `seq-data` is `gap`: rpsbproc converts `gap` data to no
  residues without an error, so the `DefLine` ends the run (without such an error, the query is read as one without
  residues: "A query whose `seq-data` is `gap`", below).
- `defline_int_before_descr_null.asn`: the descriptors are a title, a `source` whose organism gives a taxon id, a
  `CFastaReader` object with an `int` `DefLine`, then `NULL`. rpsbproc reads every descriptor of a local-id query in
  order for its `DefLine`, and the `int` one ends the run before the `NULL`.
- `refuse_descr_null_before_defline_int.asn` and `refuse_descr_null_before_taxid_local.asn` (`refused/`): the query of
  `defline_int_before_descr_null.asn` with the `NULL` before the `CFastaReader` object, and without the `source`
  (rpsbproc's search for a taxon id reaches the `NULL` before the `DefLine`). NCBI stops on the `NULL` with a NULL
  pointer stack trace (refused by LOSAT).

## A Dense-seg without ids, and a score of the other value type

rpsbproc asks each alignment that it reads for its query's id (`CSeq_align::GetSeq_id` of row 0); a Dense-seg without
ids ends the run with exit status 3 and NCBI's `CSeqalignException` (`CDense_seg::GetSeq_id()`). It reads the scores
of a hit that it keeps in list order, `score` and `num_ident` as integers and `e_value` and `bit_score` as reals: the
first of them whose value is of the other kind (`real` or `int`) ends the run with exit status 3 and NCBI's invalid
choice selection (`CScore::C_Value::GetInt()` or `GetReal()`, naming the kind). The rows below are `arch/one.asn`
edited (`nt_e_value_int.asn.gz`: `arch/nt63.asn.gz`), with NCBI's 0.5.1 bytes:

- `denseg_no_ids.asn`: the alignment's `ids` is empty.
- `denseg_no_ids_second_align.asn` and `denseg_no_ids_before_score_type.asn`: the alignment without ids comes after
  one of the same query, which has right scores or a `score` of kind `real`: rpsbproc reads every alignment of the
  query for its id before it reads any scores, so the ids end the run.
- `denseg_no_ids_unreached.asn`: the alignment without ids comes after one of another query (`Query_2`), where
  rpsbproc stops reading the query's alignments: it is never read (exit status 0).
- `denseg_no_ids_query_without_ids.asn`: the query has no ids either: the alignment's ids end the run first.
- `score_real.asn`, `num_ident_real.asn`, `e_value_int.asn` and `bit_score_int.asn`: one score of the other kind.
  `nt_e_value_int.asn.gz`: a nucleotide query's first alignment (a Std-seg) has an `e_value` of kind `int`.
- `score_types_num_ident_first.asn`: a `num_ident` of kind `real` before an `e_value` of kind `int`: the first one in
  the list ends the run.
- `score_type_before_null.asn`: a `score` of kind `real` before a `NULL` `Score`: the score ends the run before
  rpsbproc reaches the `NULL`.
- `score_real_then_int.asn` and `score_int_then_real.asn`: `score` twice, of the other kind first and then of the
  right kind, and the reverse: either one ends the run.
- `score_type_unread_name.asn`: a score of a name rpsbproc does not read (`blast_score`) of the other kind: the query
  is processed (exit status 0).
- `score_type_pssm_id_0.asn`: a `score` of kind `real` on a hit whose PSSM-ID is 0: rpsbproc drops the hit without
  reading its scores (exit status 0).
- `score_type_hit_local.asn`: a `score` of kind `real` on a hit whose id is `local`: the id's error
  (`CSeq_id::GetGeneral()`) ends the run before the scores are read.
- `refuse_denseg_one_id.asn` and `refuse_score_null_before_type.asn` (`refused/`): a Dense-seg whose `ids` has only
  the query's id (rpsbproc reads past it), and a `NULL` `Score` before a `score` of kind `real`. NCBI stops with a NULL
  pointer stack trace (refused by LOSAT).

## A query whose `seq-data` is `gap`

rpsbproc converts the query's `seq-data`, or else the literals of its `ext delta`, to one-letter residues. `gap` data
has no conversion: it gives no residues and no error, and a literal of `gap` data is skipped. The query is then read as
one without residues whose length is its `inst.length`: its domain hits are printed; a site line, which reads the
residues (or the translations of the bases), and a protein query's motif line, which reads the residues, read outside
them; a nucleotide query's motif line prints only positions (`TranslateAll` translates no bases: six empty
translations). The rows below are `arch/one.asn`, `arch/mfirst.asn`, `arch/nt63.asn.gz`, `arch/nt67.asn.gz` and
`arch/nt68.asn.gz` with the query's `seq-data` replaced by `gap { type unknown }`, with NCBI's 0.5.1 bytes (each case
run twice, with the same bytes):

- `gap_query.asn` (`-t doms`, `-t both`, `-t feats -m full -f`): the hit of `one.asn` is printed.
- `gap_query_nohit.asn`: `gap_query.asn` without its alignment: the query is printed without domains.
- `gap_query_no_length.asn`: `gap_query.asn` without `inst.length`: the length's error (`CSeq_inst::GetLength()`) ends
  the run.
- `delta_gap_query.asn`: `one.asn` without `seq-data` and with an `ext delta` of two literals of `gap` data: the output
  is that of `gap_query.asn`.
- `gap_query_sites.asn` (`mfirst.asn`, with `sites/`, `-t doms`), `nt_gap_query.asn.gz` (`nt63.asn.gz`, whose hits
  have no sites, `-t both -m rep`) and `nt_gap_query_sites.asn.gz` (`nt67.asn.gz`, `-t doms -m rep`), with `nt/` for
  the nucleotide ones: the hits are printed.
- `nt_gap_query_motifs.asn.gz` (`nt68.asn.gz`, `-t feats -m std`, with `ntmot/` as `ntmotifmax.feats.std`: motifs
  and no sites): the MOTIFS lines are printed.
- `refuse_gap_query_sites` (`gap_query_sites.asn` with `-t both`) and `refuse_nt_gap_query_sites`
  (`nt_gap_query_sites.asn.gz` with `-t both -m rep`) (`refused/`): the sites' positions are outside the empty
  residues and the empty translations, where NCBI reads memory outside the string (its two runs printed different
  bytes), as in `refuse_nodata` (refused by LOSAT).
