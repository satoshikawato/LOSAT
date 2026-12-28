- CI: the jobs that build the Python wheels and the release binaries may run for 150 minutes (before:
  90 and 120). On a slow Intel macOS runner the wheel's build alone took 86 minutes, and the job was
  cancelled.
