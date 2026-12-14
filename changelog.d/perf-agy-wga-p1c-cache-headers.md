- LOSAT Web: on a return visit the browser takes the page's JavaScript and style sheet from its
  cache without asking the server again: such a file gets a new name whenever its content changes
  (`Cache-Control: immutable` on `/assets/*`). In Chromium on a 5 Mbit/s connection with 100 ms
  round trips, a return visit began to draw the page about 0.1 s sooner (about 25 ms sooner at
  50 Mbit/s). Fonts and the other files that keep their names are still checked with the server.
