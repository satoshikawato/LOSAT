- `rpsblast`, `rpstblastn` and `deltablast -rpsdb`: a profile database's `.aux` file is now read as
  NCBI BLAST+ reads it when a value has extra characters after its number, where LOSAT refused the
  database before: each number is read up to the first character that cannot continue it, and the
  rest is read as the next value (a length written `190.5` is the length 190 followed by the K value
  0.5, so the later K values move one profile on, as in NCBI's search; a K value written `4.16e-02x`
  is 0.0416). Bytes after the values of the database's profiles, also bytes that are not UTF-8, no
  longer make LOSAT refuse the database. A K value beyond the range of numbers (such as `1e400`) is
  read as the largest number, as in NCBI's search, where LOSAT refused the database. A matrix name
  ends at its first NUL byte, as in NCBI's search (`BLOSUM62` followed by a NUL byte is BLOSUM62),
  where LOSAT refused the database; a file whose first word begins with a NUL byte has no matrix
  name, and each query gets NCBI's error, as for an empty `.aux` file (exit status 3), where LOSAT
  refused the database. A K value of 0 (what NCBI reads for a K value that is not a number) is still
  refused. Newly refused: a database whose ungapped K or H at the start of the file is beyond the
  range of numbers or written as infinity or NaN (`1e400`, `inf`, `nan`), where LOSAT searched it
  before; NCBI's search then reads no scale and no K values (undefined behavior).
