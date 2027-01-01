- LOSAT Web keeps its search engine as compressed (gzip) files that the browser unpacks while it
  downloads them: 10.4 MB for the multi-threaded engine and 9.6 MB for the single-threaded one,
  instead of 36.8 MB and 32.2 MB. Each now fits the 25 MiB that Cloudflare's static hosting allows
  for one file, so the site can be published there. Searches and their results are unchanged.
  Firefox releases before 113, which cannot unpack gzip in a page, cannot load the engine; Chrome,
  Edge and Safari lose nothing.
- Web engine (npm package `losat`): the package carries the two engine modules compressed with gzip
  (`losat/reactors/losat-web-<serial|threads>.wasm.gzip`, which `ENGINE_ASSETS` names), and
  `loadReactor` unpacks them while they download. Serve the files as stored, without
  `Content-Encoding`: a file that arrives already unpacked, because a server marked the stored file
  `Content-Encoding`, fails with a message that names that header; a server that compresses it again
  for the transfer does no harm.
  In Node, unpack a file with `gunzipSync` (`node:zlib`) before `compileReactor`.
