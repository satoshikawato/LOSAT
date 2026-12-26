- BLASTN searches of many subject sequences start sooner with more threads: before the search, the subject sequences
  are now prepared on all of the run's threads instead of one. This helps LOSAT Web and the library, and on the
  command line `-subject` together with `-subject_loc`, `-outfmt 11` or `-export_search_strategy`. Reports do not
  change.
