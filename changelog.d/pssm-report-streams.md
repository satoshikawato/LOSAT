- psiblast and deltablast: an `-out_pssm` file that cannot be opened or written (a folder that does not exist,
  `/dev/full`, `-save_each_pssm` into `/dev/stdout`) now gives NCBI BLAST+ 2.17.0's messages for it and ends the run
  with `BLAST failed to write output`, exit status 6, where LOSAT stopped with a message of its own and exit status 1
  (NCBI ends with exit status 0): after the report so far where NCBI's run stops there, and after the run's reports
  where the file opens and fails only when NCBI closes it (a short PSSM on `/dev/full`). The command line, the library
  and LOSAT Web end it the same way. A PSSM file (`-out_pssm`, `-out_ascii_pssm`) that is also the standard output,
  the standard error or the `-out` file now runs and gives NCBI BLAST+ 2.17.0's bytes, where LOSAT refused it. In
  LOSAT Web, a PSSM file named `/dev/stdout` or `/dev/stderr` comes as a run file of that name, as
  `-logfile /dev/stdout` does.

- psiblast and `tblastn -in_pssm`: a value of an `-in_pssm` PSSM that LOSAT does not search and that NCBI BLAST+ 2.17.0
  reads only after its search strategy's request is now refused after that request (exit status 1), not when the file is
  read. After the prolog and the request that `-export_search_strategy` asks for, `psiblast` refuses, for a PSSM of
  frequency ratios only, the query's Seq-data coding, Seq-inst, letters and sizes and a PSSM written by row or without
  scaled scores; after round 1's `-out_pssm` and `-out_ascii_pssm` files it refuses those query values of a PSSM with
  scores, the query's Seq-ids and titles that NCBI's reports show differently, the XML and JSON reports' definition
  line of an untitled query whose annotations hold features (refused before the request until now), a score outside
  -32,768 to 32,767 and column sums of 2^30 or more; `tblastn -in_pssm` writes the prolog and the request, then
  refuses. `psiblast -in_msa` refuses a master sequence's `gim|` or `gnl|BL_ORD_ID|n` Seq-id at that stage too, after
  the request and round 1's files, where it refused the alignment at its read. With `-out_ascii_pssm`, `psiblast` refuses the Seq-data coding, letters or sizes of a PSSM with scores
  before any output (NCBI's file reads them first), and now writes that file of a query in ncbi8aa, as NCBI does. A query that NCBI's query set-up stops at ends with
  NCBI's error there instead (exit status 3): a nucleotide query, and now also a Seq-inst that is not `raw`, a Seq-inst without Seq-data, and letters
  in a coding that NCBI does not convert to a protein one (iupacna, ncbi2na, ncbi4na, ncbi8na, ncbipna, ncbi8aa, ncbipaa, a gap),
  which LOSAT refused. A run whose search strategy's request NCBI's stream cannot write ends
  there with NCBI's error (exit status 255), with no PSSM file, `-outfmt 11` included for `tblastn -in_pssm`, where LOSAT
  refused the PSSM or the format before; with `-export_search_strategy -` on the report's standard output, NCBI's post of
  a character that its writer replaced in that request now comes before the request's bytes, as in NCBI's output.
