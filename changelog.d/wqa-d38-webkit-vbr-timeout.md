- Web tests: a search of the engine harness, or a wait of its own, that has not ended after 120 s now fails its test at
  once, saying which search or wait it was, how far its run got (input files fetched, queued, started, taken by the
  Engine worker, inside the engine's search, outputs stored), the last messages between the page and each of its
  workers, and what the browser's threads were doing. This covers the harness calls that run searches in
  `engine.spec.ts` (not its contract suites, which time out per case), `database.spec.ts`, `engine-memory.spec.ts` and the database test of `makeblastdb.spec.ts`. Before,
  one WebKit search that never ended (dev 4795982730) failed only at the test's 900 s timeout, with no word of where it
  stopped.
