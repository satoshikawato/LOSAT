- `blastn -task megablast` with many queries takes less time at many threads and less memory: an array of each batch
  of queries comes from the system already cleared and goes back to it after the batch. The results do not change.
