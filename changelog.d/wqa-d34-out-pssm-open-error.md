- LOSAT Web: a few names now end as on the command line:
  `-out_pssm /proc/net/../cwd/x.asn` writes `x.asn` (LOSAT Web refused it), `-logfile /proc/1/attr/current`,
  `/proc/1/timerslack_ns` and `/proc/sys/kernel/ns_last_pid` no longer show the messages on the standard error (the
  command line opens that file, and the messages go nowhere), and the page no longer takes a name that the engine
  refuses, such as `/x/../dev/stdout`, for the run's standard output (the mask data it offers to makeblastdb).
  `-out_pssm /proc/2/../self/cwd/x.asn` now fails, as on a Linux without a process 2 (LOSAT Web wrote it, as a Linux
  with one does). makeblastdb `-out /sys/fs/fuse/connections/db`
  now says `You do not have write permissions on 'connections'`, as the command line, where it said
  `Failed to create directory 'connections'`.
