- Security: the Web build's lint tooling uses minimatch 11.0.10 (npm `overrides` in `web/package.json`; dev-only)
  instead of 11.0.5, which has three known high-severity advisories (GHSA-cf2h-pxjq-68xw, GHSA-c859-jr93-m5j4,
  GHSA-hqmv-qgp3-jx75). No change to LOSAT's output or to the Web application.
