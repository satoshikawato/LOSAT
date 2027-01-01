- Python (`pylosat`): some damaged pickles of an `HspTable` raised `PanicException`, which
  `except Exception` does not catch. They now raise `ValueError`, as other damaged tables do.
