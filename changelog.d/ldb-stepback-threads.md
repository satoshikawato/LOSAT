- `blastn -db NAME -db_soft_mask ID` on a database whose masks are stored out of order (hand-made mask data; the
  masking tools store them in order) gives the rows of one thread, which are NCBI BLAST+ 2.17.0's, at any
  `-num_threads`. With a window above 0 (`-task dc-megablast`, or `-window_size`) and a query of more than 8,000
  letters, both strands counted, two or more threads could report other rows, which changed from run to run, when the
  database has several sequences or one of more than 5,000,000 letters. Such a search now takes its sequences one
  after another in its first stage, so it gains less from threads; searches with masks in order are as fast as before.
