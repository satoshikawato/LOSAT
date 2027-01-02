- `blastn -db NAME -db_soft_mask ID` on a database whose masks are stored out of order (hand-made mask data; the
  masking tools store them in order) gives the rows of one thread, which are NCBI BLAST+ 2.17.0's, at any
  `-num_threads`. With a window above 0 (`-task dc-megablast`, or `-window_size`) and queries of more than 8,000
  letters together, both strands counted, two or more threads could report other rows, which changed from run to run,
  when the database has several sequences or one of more than 5,000,000 letters. The first stage of such a search now
  takes the sequences one after another, and more threads shorten it only where the sequences are long enough to
  share; searches with masks in order are as fast as before.
