- deltablast with `-subject` takes far less memory and time with several queries or many subjects.
  Its first round makes one result for each query and subject, and each held a copy of the whole
  search's state until the batch's reports; what belongs to the query is now held once a query, what
  belongs to the subject once a batch, and a result holds only its own. 20 yeast proteins against
  23,879 human proteins took 6,589 MiB of private memory and take 322 MiB (NCBI BLAST+ 2.17.0: 412 MiB).
  The output does not change.
