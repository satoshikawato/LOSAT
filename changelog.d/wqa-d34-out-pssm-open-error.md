- LOSAT Web: when `-out_pssm` names a file that cannot be opened (a folder that does not exist, a file used as a
  folder, a directory or a name ending in `/`, a name that is too long, a place the user cannot write), the error
  now gives the command line's reason, for example `No such file or directory (os error 2)` for `sub/x.asn`, where
  it said `cannot open file`. A PSSM file written to `/dev/full` now says `No space left on device (os error 28)`.
  For these names the exit code and the kept output are unchanged. A few names now end as on the command line:
  `-out_pssm /proc/net/../cwd/x.asn` writes `x.asn` (LOSAT Web refused it), `-logfile /proc/1/attr/current`,
  `/proc/1/timerslack_ns` and `/proc/sys/kernel/ns_last_pid` no longer show the messages on the standard error (the
  command line opens that file, and the messages go nowhere), and the page no longer takes a name that the engine
  refuses, such as `/x/../dev/stdout`, for the run's standard output (the mask data it offers to makeblastdb).
  `-out_pssm /proc/2/../self/cwd/x.asn` now fails, as on a Linux without a process 2 (LOSAT Web wrote it, as a Linux
  with one does). makeblastdb `-out /sys/fs/fuse/connections/db`
  now says `You do not have write permissions on 'connections'`, as the command line, where it said
  `Failed to create directory 'connections'`.

- `losat psiblast -save_pssm_after_last_round` with an `-out_pssm` name that ends in `/`, `.` or `..` (`nosuch/`,
  `nodir/..`) now stops after the query's report, where NCBI BLAST+ stops, and names the system's reason for that
  name. Before, it wrote every report and then refused, and said `not a file name` or `Not a directory` where the
  system says `No such file or directory` or `Is a directory`.
