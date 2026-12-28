- ci: at most five pull request runs of `CI`, and five of `Web`, work at once (a job queue of GitHub in
  `.github/workflows/ci.yml` and `web.yml`); the others wait without holding a runner. Every test runs as before.
