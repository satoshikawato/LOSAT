- `losat --install-shims` on Windows makes hard links instead of copies: the 22 program names and `losat.exe`
  are one file on the disk (37 MB with v0.2.0's `losat.exe`, where it and its 22 copies took 845 MB).
  Where Windows makes no hard link (another drive, an exFAT drive, a `losat.exe` that you may not change), the names
  are copies as before. An upgrade while a LOSAT program runs no longer removes names.
- Windows: on a drive that gives files no identifier (some network drives), `-logfile` is no longer taken for one of
  the input files.
