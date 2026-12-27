- ci: the browser tests on the FakeEngine build (the `app` jobs of `.github/workflows/web.yml`) are only those that need
  the FakeEngine, 30 for each browser; every other browser test runs on the build with the engine, which the site
  ships, as before. A test that needs the FakeEngine says so with `fakeEngineOnly`, and the lint refuses a test that
  would run on neither build. LOSAT Web itself does not change.
