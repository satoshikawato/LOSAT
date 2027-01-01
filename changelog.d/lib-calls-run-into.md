- Python (`pylosat`): `Search.run_into(query, subject, outfmt=, output=)` writes a report to a
  file-like object of the caller's (a gzip file, a socket's file, a pipe, an `io.BytesIO`, any
  object with a `write` method that takes bytes) while the search makes it, in chunks of up to
  1 MiB: `Search.run` returns a report whole, here pylosat never holds a large one. The bytes are
  those of `-out`, and the call returns what the command line writes to its standard error
  (`FileOutcome`). An exception that the object raises stops the search at its next write and comes back as it is,
  with the count of the bytes that the object had taken (`bytes_written`); a failure of the search
  raises `LosatError` with that count too, which is `None` for every other call. The object is
  flushed at the end (not where a FASTA input cannot be read) and never closed, only the calling thread calls it, and it may call pylosat
  itself. Outfmt 13 and 14, which write side files, need `Search.run_to_file`.
  `Session.run_into(query, outfmt=, output=)` does the same against the session's open database;
  its object may not use that session, nor wait for a thread that does.
