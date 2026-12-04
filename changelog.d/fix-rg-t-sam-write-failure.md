- A failed write of the report (a full disk, a file size limit, a closed pipe) now ends with
  an error in SAM output, and in the other formats when only the end of the report failed.
  Before, these ended with exit status 0.
