- ci: the browser tests on the FakeEngine build (the `app` jobs of `.github/workflows/web.yml`) are only those that need
  the FakeEngine, 31 for each browser; every other browser test runs on the build with the engine, which the site
  ships, as before. A test that needs the FakeEngine says so with `fakeEngineOnly`, and the lint refuses the
  usual ways to leave a test out on the build with the engine instead. LOSAT Web itself does not change.
