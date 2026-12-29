- LOSAT Web and the npm package `losat`: when the download of an engine file stops (no data for 30 seconds, a broken connection,
  or an end before the end of the file), the rest of the file is asked again, until three requests in a row bring nothing new.
  Requests that fail at once follow each other after 2 and 8 seconds, so a connection that is gone for a few seconds does not
  end the download. Then the search ends with a message that names the file. Before, the page stayed at "Preparing" without end.
- LOSAT Web and the npm package `losat`: an engine file that the site does not give (HTTP 404, for one) is asked once more
  past the browser's cache. Before, a browser could keep the 404 of a file that was missing for a moment, and the engine then
  did not load in it, also after a reload of the page.
- LOSAT Web: while an engine file downloads for more than a second, the page says how much of it came: beside "Preparing" of
  the run, and in the search form and the tool tabs while they wait for the engine. It also says that no data came yet, and
  that the file was asked again.
- The npm package `losat`: the `onDownload` option of `WasmEngine` tells how much of each engine file came.
