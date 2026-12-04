- A failed write of the report (a full disk, a file size limit, a closed pipe) now always ends
  with an error. Before, SAM output, and other formats when only the end of the report failed,
  ended with exit status 0.
