- `makeprofiledb` with a `-logfile` that names a profile of its `-in` list is now refused before the
  log is opened, as for its other input files: the run emptied the profile and then failed to read
  it. A name in the list that is not there counts too, since the log would be made there and read.
  Files that the run does not come to, after a profile that is missing or does not read, are not
  counted.
