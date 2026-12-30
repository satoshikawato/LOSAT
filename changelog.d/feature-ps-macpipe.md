- On macOS, `losat psiblast` and `losat deltablast` write the PSSM of `-out_pssm /dev/stdout` (or
  `/dev/stderr`, `/dev/fd/1`) into the run's own pipe, as in `losat psiblast ... -out_pssm
  /dev/stdout | cat`, as they do on Linux. Until now they refused it on macOS as "a named pipe".
