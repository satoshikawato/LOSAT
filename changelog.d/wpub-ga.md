- LOSAT Web can count visits after the visitor allows it, without a Google script or cookie in its pages:
  the page sends its own site one event (that LOSAT Web was opened, and which release, with a random ID
  that the browser keeps), and a small program there passes it on to Google Analytics. Google never gets
  sequences, file names, results or the visitor's address. It is off: only a site built for it asks, and
  the parts of the page that ask come with a later change
  ([usage statistics](docs/web/analytics.md)).
