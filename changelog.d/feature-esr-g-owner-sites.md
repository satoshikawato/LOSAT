- CI: a ratchet (`LOSAT/tests/check_owner_sites.py`, run by `rust lint`) freezes, per family, source file and key,
  the sites that go around a concept's one owner, listed in `LOSAT/tests/owner_sites.tsv`: NCBI environment
  variables read outside `blastinput/ncbi_environment.rs`, file and OS names turned into text outside
  `utils/os_bytes.rs`, output written or a closed pipe judged outside the output owners, `as u32`/`as i32` in the
  database readers and writers, and fixed waits and copied settle helpers in the Web tests. A count above its row
  fails the check unless its row is raised with the pull request named in its case; a count below it is printed
  and does not fail. The Web unit tests get one `settle` and `until` in `web/app/tests/unit/support/wait.ts`. No
  change of any output.
