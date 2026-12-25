# ASN.1 text files and their binary twins

The generic reader's tests (`src/report/serial/asn_types/read_ber_tests.rs`) read these: each `<name>.asn` is an ASN.1 text
document of a type of the reader's table (`Seq-entry`, `Bioseq-set`, `Bioseq`) and `<name>.asnb` its binary (BER) twin,
written by `datatool` 2.24.0 of the bioconda BLAST 2.17.0 package (`datatool -m all.asn -v <name>.asn -e <name>.asnb`;
`all.asn` is the `general`, `biblio`, `medline`, `pub`, `seq`, `seqloc`, `seqfeat`, `seqalign`, `seqres`, `seqblock`, `seqcode`,
`seqset`, `seqtable`, `variation` and `blastdb` modules of the NCBI C++ Toolkit 2.17.0, one after the other), so every length is
indefinite. `multi.asn` holds three `Seq-entry` documents, `multi.asnb` their three objects. `trunc.asn` (a text cut inside its
object), `e1.asn` (with its twin `e1.asnb`) and `f.fa` (a FASTA file) are the inputs of NCBI BLAST+ 2.17.0 makeblastdb probes
whose errors the tests compare (`-input_type asn1_txt` / `asn1_bin`). Made for line RG, D3c (probe directory
`remaining-gaps-20261112/D/d3/c/probe/asn2/in`, survey `D/d3/c/SURVEY_D3c.md` §3), copied for D3c-3a.

`ber/<case>.asnb` (20 files): the inputs of NCBI BLAST+ 2.17.0 makeblastdb probes of the binary reader's rules
(`makeblastdb -in input -input_type asn1_bin -dbtype nucl -out db -title T`, official build; line RG, D3c-3a, probe
directory `remaining-gaps-20261112/D/d3/c3a/probe/ber/<case>` with each run's status, standard error and description,
summary `SUMMARY.tsv`). `base` is datatool's binary of a small Seq-entry (`e1` with a user descriptor holding a REAL, an
INTEGER and a BOOLEAN; `D/d3/c3a/probe/ber_src/e1r.asn`); the others change its bytes (generator
`D/d3/c3a/tools/gen_seqentry.py`): definite lengths (`def*`, `len81*`), long tags (`tag_long`, `tag_app_int`), cuts
(`cut_1`, `cut_last`), members out of place (`member9`, `order`, `missing_inst`) and string bytes (`title_*`,
`store_ff`).

`makeblastdb/` (D3c-4): frozen official NCBI BLAST+ 2.17.0 (Linux x86-64, `makeblastdb 2.17.0+`, build `Jul 1 2025
08:59:18`, run under `TZ=UTC`) comparison fixtures for `losat makeblastdb -input_type asn1_txt` and
`-input_type asn1_bin`, read by `src/writedb/makeblastdb_asn1_tests.rs`. `in/` holds compact ASN.1 text/binary,
compressed (`.gz`, `.bz2`, `.zst`), mask and taxid-map inputs supplementing the top-level files above;
`ncbi_2_17_0_manifest.tsv` records 143 runs with their exit codes, normalized standard output, unmodified raw NCBI
standard error (mapped through `crate::wording::losat_bytes` by the test), and SHA-256 digests of every output
database file after masking only the creation timestamp in `.nin`/`.pin` and `"last-updated"` in `.njs`/`.pjs`.

`built_sets.tsv`: the classes of NCBI's registry of classes (`CClassTypeInfoBase::GetClassInfoByName`,
which the `:Name` of another type looks in, in ASN.1 text, binary and XML alike) at each point of the
programs that LOSAT keeps it for, measured with NCBI BLAST+ 2.17.0 (official Linux x86-64 build) by a log
of each `class not found` over a sweep of `:Name` values, one per class name of NCBI's: one row per
program, point and class (`(empty)` for a point with none). `start` / `import_start` / `in_pssm_start`
are the classes built before the program reads its input; `after_entry` (makeblastdb) is what the
registry held after the first entry; `after_archive` (blast_formatter) is what formatting one archive
whose queries are a Bioseq-set added, `after_archive_db_hits` what it added more when the hits came from
a database (`-outfmt` 0 and 6, `PRE_FETCH_SEQS_LIMIT` unset), `after_archive_outfmt5` what an `-outfmt 5`
archive added, and `after_archive_outfmt5_no_hits` what an `-outfmt 5` archive without a Seq-align added
(`Hit` and `Hsp` not among them). For the archives `<A>` below, `read_archive_<A>` is
what reading the archive `<A>` built (the `:Name` as the archive's own first message) and
`after_archive_<A>_outfmt<n>` what formatting it in `-outfmt <n>` added (the `:Name` in the message of an
error archive after it, less what reading `<A>` built and `Blast4-get-request-info-request`, which the
reading of that error archive builds; with `_no_alignments` at `-num_alignments 0`, with
`_no_descriptions` at `-num_descriptions 0`, with `_prefetch_0` at `PRE_FETCH_SEQS_LIMIT=0`, else with
the variable unset), for `P1` (psiblast `-in_pssm`, queries `pssm`, hits from a database), `P2` (the
same, no hit), `PB` and `P2B` (`P1` and `P2` with the queries' `pssm` added to their results, as the
results of a search done by the service carry it), `TPh` (`P1` as a tblastn search of a nucleotide
database), `L` (blastp, queries `seq-loc-list`, hits), `Ln` (the same with blastn), `L0` (`L` without a
hit), `Ln0` (`Ln` without a hit), `LPs` (`L` as a psiblast search, service `psi`), `LP` (`LPs` with a PSSM
added to its results) and `LPv` (`LP` whose PSSM's query has no sequence data), at `-outfmt 11` only, and
`DM` (`tests/blast_formatter/in/db.asn`, blastn of a Bioseq-set of 2 queries against a database, with
`MatchReward` 0 and `MismatchPenalty` 0) and `DGA` (`db.asn` with each Seq-align `type global`), at
`PRE_FETCH_SEQS_LIMIT=0` only; `-outfmt` 13 to 16 (blastxml2) are left out. Read by
`src/report/serial/asn_types/built_sets_tests.rs` and `src/blast_formatter/archive_tests.rs`.
