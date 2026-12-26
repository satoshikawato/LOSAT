- ci: the two processes of the V-ABI job share the native command line's outputs of each search instead of each
  running it for itself, and the job now fails when an output differs from NCBI's frozen hash (it only printed the
  difference). LOSAT itself does not change.
