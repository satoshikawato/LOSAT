- ci: for pull requests, those into main left out, at most five of each long job of `CI` and `Web` run at once (a job
  queue of GitHub in `.github/workflows/ci.yml` and `web.yml`); the others wait without holding a runner. Every test
  runs as before.
