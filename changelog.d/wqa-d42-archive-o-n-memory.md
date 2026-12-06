- blast_formatter `-archive` writes an alignment nested to any depth with little memory in `-outfmt` 8, 11 and
  12 (in the browser too): one alignment nested 5,000 levels deep took about 600 MB (NCBI BLAST+ 2.17.0's
  Linux release: 37 MB) and now takes 12 MB; one of 13,000 levels failed for lack of memory under a 4 GB
  limit (the browser's). The output does not change.
- rpsbproc reads an archive whose query holds User-objects or Bioseq-sets nested to any depth: from about
  9,500 levels it overflowed its stack and stopped (exit status 134), where NCBI's rpsbproc with a stack large
  enough writes its report or its error.
- Where a write of an `-outfmt` 8, 9, 11 or 12 report object fails (a full disk), the rest of it is encoded with
  as little memory as when it is written: before, every byte of it after the failed write was held, and the
  whole object once more to end it as NCBI BLAST+ does. For psiblast and deltablast with `-db` and more than one
  iteration, that end of an `-outfmt 11` archive is now decided from the round's own archive; it was decided
  from one without the round's step number and composition-based statistics setting.
