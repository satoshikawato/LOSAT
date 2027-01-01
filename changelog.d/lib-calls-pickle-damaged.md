- Python (`pylosat`): reading a damaged pickle of an `HspTable` raises `ValueError`. Some damaged
  pickles raised `PanicException`, which `except Exception` does not catch.
