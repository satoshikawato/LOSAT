- Web tests: a test that runs out of its time, or fails with a page that does not answer, now also fails saying whether
  each of its pages answers a call and what the browser's threads do, with the main thread of each of the browser's
  processes named by its state (working, or waiting and where). The checks of a run that does not end and of the
  engine harness's calls name these main threads too. Before, a Chromium page of `press-stays.spec.ts` that stopped
  answering on CI failed with only "Test timeout of 120000ms exceeded", and a renderer that waited was only counted.
