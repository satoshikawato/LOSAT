- Web tests: a test that runs out of its time, or fails with a page that does not answer, now also fails saying whether
  each of its pages answers a call and what the browser's threads do, with the main thread of each of the browser's
  processes named by its process id and its state (working, or waiting and where). This holds for every test, with
  the pages of every browser it starts; only the pages that a test closes itself before it ends, when it fails other
  than by running out of its time, are not read. The checks of a run that does not end and of the engine harness's
  calls name these main threads too. Before, a Chromium page of `press-stays.spec.ts` that stopped answering on CI
  failed with only "Test timeout of 120000ms exceeded", and a renderer that waited was only counted.
