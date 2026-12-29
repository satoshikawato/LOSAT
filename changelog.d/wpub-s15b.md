- LOSAT Web: "Save settings" writes the search conditions of the form (program, task, options) to a
  file, and "Load settings" puts them back, also in another browser or on another day. The file holds
  no sequences and no names of FASTA files. What the form cannot take is listed under "Not applied",
  what is not complete and so is not in the file under "Not saved", and a file that is not a settings
  file changes nothing.
- LOSAT Web: "Edit Search" in the results puts a run's program, options and FASTA sequences back in
  the form, so that a search can be changed and run again. A database, an alignment, a PSSM, a list
  file (`-taxidlist` and others) or a PHI pattern file (`-phi_pattern`) that the form no longer has,
  or has another one of that name, is named, and so is a WindowMasker counts file
  (`-window_masker_db`) that is not the one of the run, or a `-window_masker_taxid` whose downloaded
  counts are no longer kept. "Run LOSAT" waits until the file is chosen again or removed, or the
  taxonomy ID is typed. Before it replaces a query or a subject in the form that was not searched,
  it asks.
- LOSAT Web: `-import_search_strategy NAME` in Additional options asks for the file, as `-conffile`
  does, and the search takes its program and its options from it. The query and the subject are those
  of the form; the ones in the file are used by the command line only.
