- TBLASTX: the lookup tables of a query batch are returned to the system together when the batch's
  seeds are done, wherever other memory lies around them. With many tables (a long query cut into
  slices: Sakai x MG1655 with `-subject` at 16 threads) the peak memory could stay 190-240 MiB higher
  in some runs, depending on the threads' timing; it is now the same in every run.
