- A database whose index file (`.pin`, `.nin`) has a header that reaches past the last 4,096-byte page of the file (a
  title longer than the file) is now refused in the same words by every LOSAT program that opens it: "unsupported
  database: the index file ends inside its header (...): NCBI reads memory past its mapping there, whose bytes, or
  whether NCBI faults, depend on its memory map", the words `makeblastdb` already gave for the database it had just
  written. NCBI BLAST+ 2.17.0 reads memory past its mapping of the file there: it crashes (SIGSEGV) in most programs or
  prints values that are not in the file. Before, the searches, `blastdbcmd`, `blastdbcheck`, `blastdb_aliastool`, the
  maskers' `-infmt blastdb` and `makeblastdb -input_type blastdb` said "index file ends inside a field (...)". Exit
  statuses do not change.
- An index file whose title, date or LMDB file name has a length of 2^31 bytes or more now gives NCBI BLAST+'s error
  "Error: Could not construct all volumes." as NCBI does, where LOSAT refused the database before (exit status 1):
  `LOSAT database error: ...` with exit status 2 in the searches, `blastdbcmd`, `blastdb_aliastool` and `makeblastdb
  -input_type blastdb`, exit status 3 in `dustmasker`, and a failed volume in `blastdbcheck`'s report.
- A database whose index file (`.pin`, `.nin`) ends inside its first 4,096-byte page, with the header inside the page
  and the offset arrays past it, now opens in every LOSAT program as in NCBI BLAST+, which reads an entry of the arrays
  only when it reads that sequence or header. With no sequences every program now gives NCBI BLAST+'s result:
  `blastdbcmd -entry all`, `-info` (0 sequences, and the total length of the header) and `-list`, `makeblastdb
  -input_type blastdb` and the maskers' `-infmt blastdb` complete; the searches end with "LOSAT engine error: Database
  memory map file error" (exit status 3), `blastdb_aliastool -dblist` with "LOSAT database error: No seqs in GILIST were
  found in BLAST database" (exit status 2) and `blastdbcheck` reports an empty volume (exit status 1). With sequences,
  `blastdbcmd -info` and `-list` and `blastdb_aliastool -dblist` give NCBI BLAST+'s result, and a program refuses the
  database where it reads a sequence or title whose offsets lie past the page: "unsupported database: the index file
  ends inside its offset arrays (...): NCBI reads memory past its mapping there, whose bytes, or whether NCBI faults,
  depend on its memory map" (NCBI BLAST+ 2.17.0 crashes with SIGSEGV there in some runs and completes in others). A
  nucleotide volume whose only offset past the page is the ambiguity start after its last sequence, which NCBI BLAST+
  never reads, is read in full. Before, every LOSAT program refused these databases with "index file ends inside a field
  (...)".
- A version 4 database whose index file (`.pin`, `.nin`) states 2^31 sequences or more is now read as NCBI BLAST+ reads
  it, where LOSAT refused it before ("index file holds more sequences than a signed 32-bit count", exit status 1): the
  count is NCBI's signed 32-bit number (2^31 reads as -2,147,483,648, 2^32 - 1 as -1) and the volume holds no sequence.
  `blastdbcmd -info` prints the negative count, `-entry all` prints nothing, `-list` lists the database,
  `blastdb_aliastool` writes the negative `NSEQ`, `makeblastdb -input_type blastdb` says "No volumes were created.", the
  maskers' `-infmt blastdb` write an empty file, and the searches report the negative count and the effective search
  space NCBI computes from it (blastn with -2,147,483,648 ends with "LOSAT engine error: The average subject length is
  too short", exit status 3, as NCBI does). `blastdbcheck`, where NCBI draws OIDs without end, gives its refusal of a
  sample of a database that includes none of its OIDs. A database that has such a volume beside a volume that holds
  sequences stays refused (exit status 1). A count of 2^30 - 1 up to 2^31 - 1, where NCBI's 32-bit array offsets also
  wrap, is read where NCBI BLAST+ reads the arrays: with 2 sequences and a count of 2^30 + 2, `blastdbcmd -info` prints
  "1,073,741,826 sequences" and `-entry` prints each sequence as from the database as built, where LOSAT refused the
  database before.
