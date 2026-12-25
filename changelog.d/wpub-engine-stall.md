- LOSAT Web and the npm package `losat`: when the download of an engine file stops (no data for 20 seconds, or a broken
  connection), the rest of the file is asked again, at most twice. If that does not help, the search ends with a message that
  names the file. Before, the page stayed at "Preparing" without end.
