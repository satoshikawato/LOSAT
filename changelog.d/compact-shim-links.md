- `losat --install-shims` on Windows makes hard links instead of copies: the 22 program names and `losat.exe`
  are one file on the disk (37 MB with v0.2.0's `losat.exe`, where 23 copies took 845 MB). Where Windows cannot make
  hard links (another drive, an exFAT drive), the names are copies as before.
