- makeblastdb, makeprofiledb and blastdb_aliastool: on Linux, macOS and WASI (the Web), the local dates they write
  (such as a database's creation date) now equal glibc's (NCBI's Linux build) also for a POSIX `TZ` rule whose
  daylight-time change falls in another year in UTC than in local time (for example `AAA-9BBB,0/0,J365/25`; before,
  another time than glibc's for up to a day around the turn of the year), and for a zone file whose footer disagrees
  with its last transition (for example `America/Ojinaga` built with `zic -b slim`; before, UTC). The dates no longer
  depend on the version of the crate jiff-core that cargo picks: `cargo install losat` without `--locked` gave other
  dates than glibc's for rules with daylight time all year, such as `XXX5YYY,0/0,J365/25`. Windows is unchanged.
