- BLASTN searches of many subject sequences start sooner with more threads: before the search, the subject sequences
  are now prepared on all of the run's threads instead of one. This helps LOSAT Web and the library, and on the
  command line `-subject` together with `-subject_loc`, `-outfmt 11` or `-export_search_strategy`. Reports do not
  change.
- BLASTN with `-subject` and many short sequences is faster than before at 8 and 16 threads: 300,000 sequences of
  120 nt take 0.39 instead of 0.47 s at 16 threads. Reports do not change.
