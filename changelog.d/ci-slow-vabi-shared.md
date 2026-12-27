- ci: the two processes of the V-ABI job share the native command line's outputs of the searches, so most of them are
  run once instead of twice, and the job now fails when an output differs from NCBI's frozen hash (it only printed the
  difference). LOSAT itself does not change.
