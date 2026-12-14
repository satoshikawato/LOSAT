- LOSAT Web: on a return visit the browser takes the page's JavaScript and style sheet from its
  cache without asking the server again, since their file names change with every build
  (`Cache-Control: immutable` on `/assets/*`); fonts and the other files that keep their names are
  still checked with the server.
