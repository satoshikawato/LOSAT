- `-logfile`: the check that refuses a log file which the run also reads now judges whether the run can write its output and
  alias files as the run's own writes do. It no longer misjudges runs started set-user-ID or set-group-ID or with capabilities,
  nor, in a container whose system-call filter predates Linux 5.8, new output files (taken there for files the run cannot make).
