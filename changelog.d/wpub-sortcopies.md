- Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: copies of one database record (the same
  record in two databases searched together) that the sort puts next to each other now have one
  description line and one alignment heading, with the scores of all their alignments, as in NCBI
  BLAST+. Before, each copy had its own line and heading, and LOSAT Web's table had the values of
  one copy only. Reports without `-sorthits` already showed such copies so.
- Outside `tblastn` and `tblastx` (which show each hit as the sequence that was hit, and join only
  copies of one database record into one hit):
  - Pairwise reports (`-outfmt` 0 to 4) with `-sorthits`: a database sequence whose ID NCBI BLAST+
    finds as another sequence (such as `gb|X00001|`, found as `gb|X00001.1|` with the same
    letters), and that the sort puts next to that sequence, is now shown in one hit with it, as in
    NCBI BLAST+: one description line and, in `-outfmt` 0, one alignment heading, under that
    sequence's names. Before, LOSAT showed the two as two hits.
  - Pairwise reports (`-outfmt` 0 to 4) with `-sorthits` of a `-subject` search with
    `-parse_deflines`: two sequences whose IDs match (such as `pdb|1ABC|A` and `pdb|1ABC|`) and
    that the sort puts next to each other are now shown in one hit, as in NCBI BLAST+;
    `blast_formatter` shows them so too. Before, LOSAT showed the two as two hits.
  - BLASTP and BLASTX database searches: a database sequence whose ID NCBI BLAST+ finds as another
    sequence (such as `gb|X00001|` after `gb|X00001.1|` with the same letters), and that comes right
    after that sequence in the hits, is now shown as NCBI BLAST+ shows it: in one hit with that
    sequence, under that sequence's names (`-outfmt` 0 to 5 and 13 to 16), with its rows after that
    sequence's rows in the query-anchored reports (`-outfmt` 1 to 4) where the prefetch loads the
    sequences, and with `N/A` in `qcovs` on its rows in the tables (`-outfmt` 6, 7 and 10) with a
    field that reads the subject sequence (its IDs, title, length, letters or taxonomy, such as
    `sseqid`, also in `std`, `stitle`, `slen` or `sseq`; the coordinates `sstart` and `send` alone
    do not). Before, BLASTP and BLASTX refused these searches. BLASTN already showed such a
    sequence in one hit in `-outfmt` 0, 5 and 13 to 16.
  - Tabular reports (`-outfmt` 6, 7 and 10) with `qcovs` (and `qcovus` in BLASTN) and a field that
    reads the subject sequence (such as `sseqid`; `sstart` and `send` alone do not): a database
    sequence whose ID NCBI BLAST+ finds as another sequence (such as `gb|X00001|` after
    `gb|X00001.1|`), and that comes right after that sequence in the hits, now shows `N/A` in these
    columns on its rows, as in NCBI BLAST+; the rows of the first show the coverage of both.
    Before, BLASTN showed that coverage on the second sequence's rows too.
  - Query-anchored reports (`-outfmt` 1 to 4): two such database sequences shown in one hit (such
    as `gb|X00001.1|` and `gb|X00001|` with the same letters, right after each other in the hits or
    put next to each other by `-sorthits`) now show the first sequence's rows, then the second's,
    as in NCBI BLAST+. Before, BLASTN (where a sequence's alignments overlap on the query) mixed
    the rows of the two where they follow each other in the hits. With the prefetch of the
    sequences off (the environment variable `PRE_FETCH_SEQS_LIMIT`), NCBI BLAST+ reads two such
    sequences that follow each other in the hits as one and mixes their rows, and so does LOSAT;
    copies of one record keep sharing their rows there too.
  - `-outfmt` 5 and 13 to 16, and the tables with `qcovs` (and `qcovus` in BLASTN): NCBI BLAST+
    puts a database sequence in the hit before it where its ID matches that of the hit's first
    sequence. LOSAT asked the sequence right before it. Where three such sequences follow each
    other (such as `gb|X00001|`, `gb|X00001.1|` and `gb|X00001.2|`), so that the last is another
    sequence in the hit of the first, BLASTN wrote two hits where NCBI BLAST+ writes one. LOSAT now
    refuses such a search with a message that names the two sequences. Where the last matches the
    sequence right before it but not the first (`gb|X00001.1|`, `gb|X00001|`, `gb|X00001.2|`),
    LOSAT now writes two hits, as NCBI BLAST+ does, if the database has the first before the
    second; before, it refused the search. It still refuses it in PSIBLAST and DELTABLAST with
    `-outfmt` 13 to 16, and in tables without a field that reads the sequence (such as
    `6 qseqid sstart qcovs`).
  - `-subject` with `-parse_deflines`, `-outfmt` 5 and 13 to 16 and the tables with `qcovs` (and
    `qcovus` in BLASTN): three subject sequences that follow each other in the hits and whose IDs
    match in part (`pdb|1ABC|`, `pdb|1ABC|AA` and `pdb|1ABC|BB`: the ID without a chain matches
    both others) are now shown in the hits, and with the coverage, of NCBI BLAST+: all three in one
    hit where the ID without a chain comes first, chain `BB` in a hit of its own where chain `AA`
    does. Before, it was the other way round in BLASTN, BLASTP, BLASTX and PSIBLAST.
  - `-subject` or `-db` with `-parse_deflines` and `-sorthsps`, `-outfmt` 0: where a hit shows the
    alignments of two sequences whose IDs match (such as `pdb|1ABC|AA` and `pdb|1ABC|`), its
    description line and its heading now have the name of the sequence whose alignment the sort
    puts first, as in NCBI BLAST+. Before, they had the name of the sequence that the search found
    first.
  - A hit that shows a database sequence whose ID NCBI BLAST+ finds as a query (`-parse_deflines`)
    together with another sequence whose ID matches it: in the query-anchored reports (`-outfmt` 1
    to 4) the other sequence now has its own letters, as in NCBI BLAST+, and a report on which NCBI
    BLAST+ crashes is refused with a message before any of its alignments (exit status 1, also in
    `blastx`).
  - With the prefetch of the sequences off (`PRE_FETCH_SEQS_LIMIT`), a database ID that matches two
    sequences read before it (such as `gb|X00001|` after `gb|X00001.1|` and `gb|X00001.2|`) now
    shows the one with the higher version in every format, as NCBI BLAST+ does; LOSAT took the one
    read first. Where no version decides, so that NCBI BLAST+'s own choice changes from run to run
    or with the format, LOSAT refuses the search with a message that names the sequence.
- With the prefetch of the sequences off (`PRE_FETCH_SEQS_LIMIT`), the pairwise reports with
  `-sorthits` or `-sorthsps` now read the sequences in the order of the sorted hits.
