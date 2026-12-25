- LOSAT Web and the npm package `losat`: when the download of an engine file stops (no data for 30 seconds, or a broken
  connection), the rest of the file is asked again, until three requests in a row bring nothing new. Then the search ends with
  a message that names the file. Before, the page stayed at "Preparing" without end.
- LOSAT Web: while an engine file downloads for more than a second, the page says how much of it came, beside "Preparing" of
  the run and in place of "Loading the engine…"; also that no data came yet, and that the file was asked again.
