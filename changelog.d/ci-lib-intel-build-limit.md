- CI: the jobs that build the Python wheels and the native release binaries may run for 150 minutes
  (before: 90 and 120). On a slow Intel macOS runner the wheel's build alone took 86 minutes, and the
  job was cancelled. In the platform checks, the outputs jobs may run for 150 minutes (before: 90) and
  the `cargo test` jobs for 240 (before: 150).
