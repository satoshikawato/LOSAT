- `blastn` and `tblastn` refuse a `-window_size` over 1,068,741,823. There, NCBI BLAST+ loses hits without a message, and
  LOSAT lost others: `tblastn` from the second search of a run on, `blastn` far into a long subject.
