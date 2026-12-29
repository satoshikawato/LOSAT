- LOSAT Web: reading an input takes about half the memory it took. The search engine now reads the text from the page as it needs
  it, instead of holding a copy of it beside its records: for a subject of 2.1 GB, @@ GB while the input is checked (before:
  @@ GB) and @@ GB for the BLASTN search (before: @@ GB). An input with many short records left out, one after another, is
  checked and searched far sooner: @@ s for @@ records of @@ MB (before: @@ s).
- LOSAT Web: the rest of the page goes on answering while a large file is checked: a short query typed meanwhile is checked at
  once, and removing the file ends its check. The memory of a check comes back as soon as the check ends.
