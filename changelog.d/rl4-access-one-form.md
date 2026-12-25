- `-logfile`: the check that refuses a log file which the run also reads now judges whether the run can write its output and
  alias files as the run's own writes do, with one rule for both. On Linux 5.8 and later (where no system-call filter refuses
  faccessat2) and on macOS, it no longer misjudges runs started set-user-ID or set-group-ID or with capabilities; in a container
  whose system-call filter predates Linux 5.8, it no longer takes new output files for files the run cannot make; an alias file
  that the run cannot write (a socket, or on Linux another user's FIFO in a shared folder such as /tmp, where the system
  protects FIFOs in shared folders, as most systemd systems do) is no longer taken as written.
