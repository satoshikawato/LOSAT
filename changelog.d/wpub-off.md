- LOSAT Web works without a network after the first visit: the browser keeps the whole site (about 20 MB, the engine
  included), checked against its list of SHA-256 digests, and opens it from there, with searches, tools and outputs;
  only accession numbers and the Examples that are downloaded still need the network. The version of LOSAT that a
  browser opens changes only when its user presses `Update` in the notice of a new version, which downloads only the
  files that changed; an update that fails or is cancelled leaves the present version. A new footer shows the version
  and its release id, `Works offline` or the reason why not, and the licenses. Where the browser does not let the site
  store files, LOSAT Web works from the network as before; in a private window of WebKit it works offline only while
  one of its tabs is open.
- LOSAT Web in WebKit (the engine of Safari): a page that works offline takes both files of the search engine from what the
  browser keeps. Before, a first search on more than one thread, as large inputs get by default, asked the network for
  one of them and did not start while the network did not answer.
