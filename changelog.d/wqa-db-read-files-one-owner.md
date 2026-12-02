- `-logfile` and the files of a BLAST database: the command line and LOSAT Web now refuse the same
  files, the ones that reading the database of `-db` / `-filtering_db` checks or opens. The command
  line now also refuses the names that it looks up on the way (a missing alias `.nal` / `.pal`,
  `index.alx`, the files tried for a database name that does not resolve), which it used to create
  and then read as a database, and every volume of an `-index_name base,,first,last` range; it no
  longer refuses the MegaBLAST index files of a search without `-use_index true` (or without a
  strategy's forced MegaBLAST index), the copy of an `OIDLIST` file beside the first volume when the
  file the alias names exists, or GI-mask data files that the run does not read. A database's files
  that a run cannot open are no longer refused on the command line either: the masks of a search
  without `-db_soft_mask` / `-db_hard_mask` (and of `-filtering_db` or `deltablast`'s `-rpsdb`),
  which are the GI-mask files and each volume's `.nog` for a database whose alias files name GI
  masks and the mask column files for any other database (a search reads the GI index
  `.nni` / `.nnd` where the volume has one), the id indexes (string, GI, trace id) that a volume
  does not have, unless an id list or an option looks ids up in them, the LMDB lookup files of a
  search without a seqid list or taxonomy option, the IPG index without `-ipglist`, the RPS files
  of every search but `rpsblast`, `rpstblastn` and `deltablast`'s `-rpsdb`, the LMDB names of a
  version 4 volume; for
  `dustmasker`, `segmasker`, `windowmasker`, `makembindex` and a `makeblastdb -input_type blastdb`
  copy, which read the sequences in order, a volume's id-lookup files other than those that the
  database's alias files' id lists read, its metadata files, and the mask files except for
  `makeblastdb` and `makembindex -db_mask`, which read them. Now refused: the LMDB file that a
  version 5 volume's index file names (`big.ndb` for `-db big.00` of a database split by
  `-max_file_sz`), the files of the databases that a `blast_formatter -archive` file names, the
  alias files that `blastdb_aliastool` writes and opens (`-dblist`, `-dblist_file`, or `-db` with a
  list or `-oid_masks`; one that the run cannot write is read as it is on the disk, but outside Unix
  a new one in a folder that the run cannot write is read as the run writes it), whatever their
  lists name, the GI list that it converts a text `-gilist` to where the run reads it back, the
  files of the databases that they name, found from their folder as the run finds them, and the
  volumes that `-num_volumes` opens (an archive read from the standard input or a pipe, and the
  databases of a list read from the standard input, a pipe or a device, are not checked), and the
  RPS and CDD delta files with `blastdbcheck -cdd_delta` (and `deltablast`'s `-rpsdb`).
  `blastdbcmd`, `blastdb_aliastool`, `blastdbcheck` and `blast_formatter` refuse the files of a
  database that their options read: `blastdbcmd` by its mode, `-outfmt` and
  `-mask_sequence_with`, `blastdb_aliastool` the lookups of its id lists (not `-seqidlist` or
  `-taxidlist` without `-db`, which they restrict: neither the list nor its lookups), `blastdbcheck`
  the sequences and, without `-no_isam`, their id lookups, `blast_formatter` the sequences for the
  formats that show them and the masks and taxonomy files that the archive's options ask for. LOSAT Web
  now refuses the same files as the command line, from the same function, and a volume's component
  files.
- `blastdb_aliastool` with `-gi_file_in`, or with a text `-gilist` whose binary list the run does
  not read back, and a `-logfile` that names the binary GI list that it writes: the list's last
  bytes are now written over the start of the log, as NCBI BLAST+ does (the file held the whole
  list, then the whole log).
- `blast_formatter -archive`: an archive is read with 24-26 % fewer instructions (a 10 MB archive,
  text or binary, `-outfmt 6`: -24.3 % text, -25.8 % binary) and slightly lower peak memory
  (42.6 to 42.4 MB text, 42.2 to 42.1 MB binary; 1.2-2.5 % lower on large PSSM archives); the
  output does not change. With `-logfile`, the archive is pre-scanned to find the databases whose
  files `-logfile` must not name, which takes 4-13 % more instructions (+13.4 % text, +4.2 %
  binary) while keeping peak memory below baseline (42.6 to 42.3 MB text, 42.2 to 42.1 MB binary).
