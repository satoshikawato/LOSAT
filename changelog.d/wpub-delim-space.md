- LOSAT Web: the Outputs' Delimiter box no longer passes the words after a space to the command as columns: with `, foo`
  typed, the box showed `,` and the command had `-outfmt '10 delim=, foo'`. A delimiter with a space, which `-outfmt`
  cannot hold, is not used, and the page says so beside the box. A pasted tab is kept as the delimiter; it was dropped.
