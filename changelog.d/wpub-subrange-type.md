- LOSAT Web: the From and To fields of a query or subject subrange stay on the page while the sequence
  is read again, for example after `-parse_deflines` is set or cleared or the program is changed (for a
  program that reads the other kind of sequence they start empty). They left the page until the reading
  ended, and digits typed at that moment were lost: 10 to 300 became 10 to 30, and the search took that
  range. "Load settings", and "Edit Search" for inputs that the form still has, show their subrange at once
  and keep one typed meanwhile. A search started during "Load settings" on a subrange that the
  record is too short for, or that then has no single record, is refused; it searched the records whole.
- LOSAT Web: the subrange fields go as soon as a second file is opened. They stayed until it was read,
  and a search started meanwhile took both files whole. "Save settings" says then that the subrange is not
  saved.
