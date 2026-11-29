- Web tests: a search of the engine harness's lists (V-BR and the other searches through the application) that has not
  ended after 120 s now fails its test at once, saying which search it was, how far its run got (input files fetched,
  queued, taken by the Engine worker, inside the engine's search, outputs stored), the last messages between the page
  and each of its workers, and what the browser's threads were doing. Before, one WebKit search that never ended
  (dev 4795982730) failed only at the test's 900 s timeout, with no word of where it stopped.
