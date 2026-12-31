- TBLASTN with a `-window_size` that, with the length of the query, is over 2^30 (NCBI BLAST+ never ends there, or wraps
  a 32-bit integer) says so and stops, as the other programs do. It asked for tens of gigabytes of memory, and ended the
  engine of LOSAT Web.
