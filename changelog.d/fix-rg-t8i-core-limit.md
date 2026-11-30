- Tests: the blast_formatter failed-stream fixture rows that end in an abort run under an RLIMIT_CORE
  of 1 byte, so a crash handler that takes cores through a pipe (`|` in core_pattern) is not started
  for each of them (at a limit of 0 the kernel still pipes the core). Outputs do not change.
