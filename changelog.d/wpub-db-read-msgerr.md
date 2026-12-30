- LOSAT Web: when the browser cannot pass a message between the page and its workers (it can happen when memory runs out), the
  input or the search says so. Before, it waited without end.
- npm package `losat`: the `end` and `fail` messages of `RunOutputMessage` also carry `discards`, the number of `discard`
  messages before them. `RunOutputReceiver` checks it.
