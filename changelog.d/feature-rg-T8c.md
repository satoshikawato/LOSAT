- `losat makeprofiledb` that stops at a closed standard output (a reader such as `head` gone before the end) leaves
  the files NCBI's makeprofiledb 2.17.0 leaves there, byte for byte: the `.rps` and `.freq` files hold the profiles
  added before that point, and `.aux`, `.loo` and the volume's files hold only what NCBI's had written (before,
  LOSAT wrote out everything it had, so a stopped build looked more complete than NCBI's). LMDB's lock files of the
  volume being built stay, as NCBI's do; `losat makeblastdb` stopped by a closed pipe of its log now leaves them too.
- `losat blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makeprofiledb` and
  `makembindex` with `-logfile /dev/stdout` or `-logfile /dev/stderr` on a pipe whose reader has gone now stop at the
  first message they write to that log, with exit status 6 and nothing more written, where NCBI's tools are ended by
  the signal there (a message of the configuration too, such as a malformed `-conffile`). Before, LOSAT lost the
  message and ran on to its usual end and exit status. `losat windowmasker -infmt seqids` runs on to exit status 1 as
  NCBI's does, whose network loader ignores the signal: before, its `maskinfo_*` output on a closed standard output
  ended it with 0.
- `losat blastdbcmd -outfmt %d` and `-outfmt %b` now pass each object to the output as soon as it is written, and a
  FASTA retrieval that stops at an error first passes on the records before it, as NCBI's blastdbcmd does: with
  `-logfile /dev/stdout` the messages now come between the entries where NCBI's do. Before, LOSAT passed the objects
  on a block at a time and put the error before the FASTA records.
- `losat blastdb_aliastool` and `losat blastdbcheck` with `-logfile /dev/stdout` or `-logfile /dev/stderr` on a pipe
  whose reader has gone now stop at their first message too, with exit status 6, as NCBI's tools are ended there (the
  Owner's answer 「Q-T8d-W=A」 of 2026-11-28). A GI list that `blastdb_aliastool` converts is left as NCBI's leaves it
  (empty for a short list) and no alias file is written after the message. Before, LOSAT lost the message and ran on.
- `losat blastdbcmd`, `dustmasker`, `segmasker`, `windowmasker`, `convert2blastmask`, `makembindex`, `makeprofiledb`,
  `blastdb_aliastool` and `blastdbcheck` whose standard error is a pipe whose reader has gone now stop at the first
  message they write there, with exit status 6, as NCBI's are ended there (a warning, an error, `makembindex`'s first
  progress line, or the message of a malformed `.ncbirc`). Before, LOSAT lost the messages and ran on to its end (for
  `makembindex`, a whole index where NCBI's makes none). An error in the arguments keeps exit status 1; the search
  programs and `blast_formatter` are unchanged.
- `losat makeblastdb` without `-logfile` whose standard error is a pipe whose reader has gone now stops at the first
  message it writes there, with exit status 0, as NCBI's makeblastdb 2.17.0 is ended there: the files written before
  that message stay as NCBI's leave them, and nothing is written after it. Before, LOSAT lost the messages and ran on:
  after a message that did not end its run (a malformed `.ncbirc`, a `-mask_data` file that does not exist, letters of
  the other molecule type or letters that are not residues, an accession warning with `-parse_seqids`, a title that is
  not ASCII) it made a whole database where NCBI's makes none, or more of one where the message comes later in the
  input, and after an error it ended with that error's exit status (1, 2 or 255) instead of 0. An error in the
  arguments and a refusal of LOSAT's own keep exit status 1.
- `losat makeblastdb` that ends with a refusal or a failed write of LOSAT's own writes no message of NCBI's
  `~CBuildDatabase` after it (such as `Error: [makeblastdb] No sequences matched any of the taxids provided.` for a
  `-taxid_map` that matched no sequence). Before, the message followed the refusal of a version 5 database with
  `-parse_seqids` whose GI-only sequence lies between sequences with other ids, where NCBI's makeblastdb 2.17.0 aborts
  before it writes the message (SIGABRT), LOSAT's other refusals of the build (`LOSAT database creation error:` and
  `Error:`), and a failed write of an LMDB file of the database (`Error: <file>: <the system's message>`), which LOSAT
  now ends as it ends its refusals. LOSAT's refusal of the database it built where NCBI's reader crashes (an index
  file that a full disk left empty) now keeps its words after an ASN.1 input whose annotation failed NCBI's diagnostic
  stream (`Failed to parse location of`), where before only a line feed was written.
