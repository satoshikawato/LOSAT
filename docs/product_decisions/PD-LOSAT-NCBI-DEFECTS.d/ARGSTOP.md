- Date: 2026-12-24
- Entry: the explicit rejection of version 1.117 (a `-logfile` pointing to any input file read by the
  run) narrowed to what a run reads before its first stop: a search that stops at an error of its
  options before it reads (an `-outfmt` out of range; `blastn -window_masker_taxid` with `-db` and a
  taxid list) and `blastdbcmd` stopped on a version 4 volume by an id whose lookup throws
  (`gnl|BL_ORD_ID|0`) read none of the files that they would read after the stop, and a `-logfile`
  naming one is the run's log (no new exception, and the exception is not widened; line WQA-LOG rows
  D35-ARGSTOP and D35-ORD0, decision 269 of line WQA-LOG's record; Owner-delegated, standing
  instruction 2026-09-29, restated 2026-10-07; `PD-LOSAT-NCBI-DEFECTS #ARGSTOP`)

## Explicit rejections (rule 3)

- 1.117 narrowed: a run that stops before it reads (`PD-LOSAT-NCBI-DEFECTS #ARGSTOP`, 2026-12-24,
  line WQA-LOG rows D35-ARGSTOP and D35-ORD0, Owner-delegated). The files that `-logfile` may not name
  are the files that the run reads before its first stop (one owner: the read set of the `-logfile`
  check, `report::log_inputs::collect_run_inputs`), now also at these stops, each asked from the
  predicate that the run raises its error from:
  - A search (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`, `psiblast`, `deltablast`,
    `rpsblast`, `rpstblastn`) whose `-outfmt` is one that NCBI refuses at the start of its options
    (`ArchiveFormatRequested`, `blast_args.cpp:3624-3627`, before every option handler: "Formatting
    choice is out of range", exit status 255; LOSAT's `blastinput::app::early_format_choice`), and
    `blastn` with `-db`, a taxid list (`-taxids`, `-taxidlist` or their negative forms) and
    `-window_masker_taxid`, where NCBI reads the excluded `-no_taxid_expansion` before it reads the
    list (`blast_args.cpp:2492-2504`; exit status 1; LOSAT's `DbFilterArgs::excluded_flag_read`).
    Such a run reads its configuration files and, with `-import_search_strategy`, the strategy file
    and the queries that the import opens before the database arguments (`blast_args.cpp:3810-3820`);
    no database, list, taxonomy file (`taxdb.bti`, `taxonomy4blast.sqlite3`), WindowMasker counts or
    MegaBLAST index.
  - `blastdbcmd` on a version 4 volume with an id whose lookup throws (`gnl|BL_ORD_ID|0`:
    `CObject_id::GetId()`, "Invalid choice selection", exit status 1). An `-entry_batch` without
    `-get_dups` looks every id up before it writes one (`blastdbcmd.cpp:375-407`), so where an id
    throws it writes no sequence and reads no `taxdb.bti`, header or sequence file; `-entry` and
    `-entry_batch -get_dups` look up and write the ids before the throwing one, line by line
    (`blastdbcmd.cpp:233-247`, `441-485`). The ids after it are never looked up, so only the index
    files of the ids before it count. On a version 5 volume that id is a key that is not found, and
    every id is looked up as before.
  - The log takes the error where the program's run messages go to it (`tblastx`, `rpsblast`,
    `rpstblastn`: `ncbi_environment::run_messages_follow_log`); the other searches write it on the
    standard error and leave the log empty (NCBI BLAST+ 2.17.0: line RG `E/SURVEY_E1.md`, and line
    WQA-LOG's probe of these command lines, 2026-12-24); `blastdbcmd` writes its error into the log.
    A file that is there and that `-logfile` names in such a run is not refused: NCBI opens it to
    append (the error goes after its bytes, or nothing is added where the error goes to the standard
    error), with NCBI's exit status, as for a run that its configuration load ends (`-conffile`,
    `tests/logfile_self_ref.rs`); the run does not read it (decision 269 (4) of line WQA-LOG's
    record). Not taken: refusing it there, a LOSAT-only difference from NCBI's bytes and exit status
    where no input is at risk.
  - Not taken: a flag for each case inside the database's use (`DbUse`), which would be a second copy
    of each rule. Left for row D35-ARGSTOP-SETOPT (decision 269 (2), Q1 = A): the later errors of
    NCBI's options and of its `Validate` (`blast_args.cpp:3629-3639`, the handlers after the database
    arguments), which stop after the lists and `taxonomy4blast.sqlite3` are read and before the query
    and the database; each needs its own stop point in each program's reader of its arguments.
  - Not modelled, each refusing more than NCBI reads, never less: in a version 4 batch without
    `-get_dups`, a bare number before the throwing id still counts the string index that a number
    missing the GI index falls back to (`.pni`/`.pnd`); the GI lookup that decides that fallback
    (decision 166 of line WQA-LOG's record) reads every number of `-entry` or `-entry_batch`, also
    those after the throwing id; an id that overflows NCBI's version 4 lookup is not a stop of the
    check (it needs the volume's lookup).
