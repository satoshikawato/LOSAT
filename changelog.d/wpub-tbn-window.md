- TBLASTN with a `-window_size` that, with the length of the query batch, is over 2^30 (NCBI BLAST+ never ends there, or
  wraps a 32-bit integer and finds nothing) says so and stops, after the reports of the query batches before, as BLASTN and
  TBLASTX do. It asked for tens of gigabytes of memory, which ended the engine of LOSAT Web.
