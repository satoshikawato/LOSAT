- LOSAT Web: each push to `main` publishes https://losat.app through Cloudflare Workers Builds, with the search
  engine that GitHub built (`web/deploy/README.md`). The deploys that were started by hand in the `Web deploy`
  workflow are gone; it only tests the tools that publish the site.
