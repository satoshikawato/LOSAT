- Web tests: a contract case that needs the storage quota (the storage-full cases of the block store and of the run
  output) is skipped where the spec gives the page no way to set the quota, and the run prints `skip [label] name:
  reason` for it. Before, `engine.spec.ts` and `browsers.spec.ts` ran it against a quota setter that did nothing and
  left it out afterwards, so every Web run printed `FAIL [run output, Engine worker] storage full ...` (and `FAIL
  [opfs] ...`, `FAIL [run output] ...` in Firefox and WebKit) for a case that could not pass there. The memory block
  store's storage-full case, which fills the store by its capacity, now runs in Firefox and WebKit too.
- Web tests: the test of `-conffile`'s registry file on an instance of its own measures the shared instance across the
  validations with a file only, and counts the uses of the shared instance (none may come from them). Before, it also
  measured a validation without a file, which runs on the shared instance, and a build whose heap had to grow by one
  page for it failed the test in every run (PR #1806).
