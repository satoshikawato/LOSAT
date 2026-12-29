- LOSAT Web: the `Web deploy` workflow and the deploys that were started there by hand are gone. Cloudflare Workers Builds
  publishes https://losat.app at each push to `main` (`web/deploy/README.md`).
- CI: Dev head (`dev-head.yml`) starts the Web workflow on `dev` when the release `web-engine` has no engine for the
  newest commit of `dev`: a merge that Auto-merge makes starts no push run, which would have built it.
