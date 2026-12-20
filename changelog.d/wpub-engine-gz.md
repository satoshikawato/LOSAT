- LOSAT Web keeps its search engine as compressed (gzip) files that the browser unpacks while it
  downloads them: 9.7 MB for the multi-threaded engine and 8.8 MB for the single-threaded one,
  instead of 32.9 MB and 28.3 MB. Each now fits the 25 MiB that Cloudflare's static hosting allows
  for one file, so the site can be published there. Searches and their results are unchanged.
  Firefox 89 to 112, which cannot unpack gzip in a page, now shows a message that says so instead
  of loading the engine; Chrome, Edge and Safari lose nothing.
