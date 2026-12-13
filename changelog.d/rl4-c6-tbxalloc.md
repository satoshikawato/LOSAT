- TBLASTX: the lookup tables of a query batch no longer lie in the main heap; they are returned to
  the system together when the batch's seeds are done, wherever other memory lies around them. With
  many tables (a long query cut into slices: Sakai x MG1655 with `-subject` at 16 threads) the peak
  memory was 190-240 MiB higher in some runs, depending on the threads' timing, because a block left
  above the freed tables kept them resident; the tables can no longer be held that way.
