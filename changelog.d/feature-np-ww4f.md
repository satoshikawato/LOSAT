- LOSAT Web's check of a tool's command line now ends as the run ends for the files that the run
  opens before it reads one: an `-out` that cannot be opened (`nosub/m.asnb` in a folder that the run's
  folder does not have, `input.fa/../m.asnb`, `m.asnb/`, a folder) shows NCBI's
  `File is not accessible` error in the form for dustmasker, segmasker, convert2blastmask and
  windowmasker's masking, a missing or unreadable `-in` shows the run's error in the form for the
  same four, and so does dustmasker's `-hard_masking` with an output format other than FASTA.
  Before, the check accepted these command lines and the run then failed. makeblastdb's check shows the error
  of a `-logfile` that cannot be opened, and of the database's name and title, before the run.
- `losat makeblastdb -in in.fa/` (a file's name with a trailing `/`) runs as NCBI BLAST+ 2.17.0 runs
  it: for FASTA, the warning that the input does not appear to be FASTA, no sequences, "No volumes
  were created." and exit status 0; for ASN.1 (`asn1_txt`/`asn1_bin`), and for unreadable ASN.1
  files, the build ends before `EndBuild` with exit status 0 and no metadata file (closing volumes
  written from earlier `-in` files), where LOSAT previously refused trailing `/` as missing or
  emitted `No sequences written`.
- `losat dustmasker`, `segmasker`, `windowmasker` and `convert2blastmask` with a `maskinfo_*` output
  that cannot be written (`-out /dev/full`) now report the failed write as NCBI BLAST+ 2.17.0 does
  for an output of fewer than 8,191 bytes to an `-out` file, or to the standard output of fewer bytes
  than its buffer (4,096 on `/dev/full` and in a library or LOSAT Web run; 4,097 for
  `maskinfo_asn1_text`): after a valid input the run ends with exit status 0, as
  NCBI's, where LOSAT refused; where the input then fails (an `-in` that does not open, a record
  that fails) the report comes before the input's error, where LOSAT reported the error only. A
  larger output, which makes NCBI abort, is refused, also where the input then fails.
