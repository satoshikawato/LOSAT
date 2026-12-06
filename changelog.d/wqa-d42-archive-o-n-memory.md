- blast_formatter `-archive` writes an alignment nested to any depth with little memory in `-outfmt` 8, 11 and
  12 (in the browser too): one alignment nested 5,000 levels deep took 108 MiB and now takes 12 MiB (NCBI BLAST+
  2.17.0's Linux release: 36 MiB); one of 20,000 levels took 1,553 MiB (3,462 MiB in `-outfmt` 12) and now takes
  26 MiB (NCBI's: 72 MiB); one of 100,000 levels took 38,254 MiB (`-outfmt` 8) and now takes 101 MiB (NCBI's,
  with no stack limit: 311 MiB). From 5,000 levels on, the output is written in about a quarter less time. The
  output does not change. The request values of an `-outfmt` 11 archive (query and
  subject Bioseqs, Seq-locs, a PSSM), a list of numbers or texts and a member read late are written as they are
  encoded, in the search programs too, so a large one is not held whole; a real that NCBI cannot write in JSON
  ends the output where NCBI's stream throws, as before, without holding every byte up to it.
- rpsbproc reads an archive whose query holds User-objects or Bioseq-sets nested to any depth: on deep archives it
  overflowed its stack and stopped (exit status 134), where NCBI's rpsbproc with a stack large
  enough writes its report or its error.
- Where a write of an `-outfmt` 8, 9, 11 or 12 report object fails (a full disk), the rest of it is encoded with
  as little memory as when it is written: before, every byte of it after the failed write was held, and the
  whole object once more to end it as NCBI BLAST+ does. For psiblast and deltablast with `-db` and more than one
  iteration, that end of an `-outfmt 11` archive is now decided from the round's own archive; it was decided
  from one without the round's step number and composition-based statistics setting, so the close of the failed
  object could differ from the bytes that were being written.
