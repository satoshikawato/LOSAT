- Security: the Web build's lint tooling uses minimatch 11.0.25 (npm `overrides` in `web/package.json`; dev-only) instead of
  11.0.10, which has a known moderate advisory (GHSA-p9q2-3w37-w9wr). No change to LOSAT's output or to the Web application.
