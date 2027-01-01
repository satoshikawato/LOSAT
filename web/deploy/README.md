# Publishing LOSAT Web

A push to `main` publishes https://losat.app. Cloudflare Workers Builds is connected to this repository
and runs two scripts of this folder at each push to `main`:

1. `npm run build` (`build.mjs`) downloads the search engine of that commit, builds the site into
   `web/app/dist` and checks the files (`web/tools/check_web_dist.mjs`).
2. `npm run deploy` (`deploy.mjs`) puts the build on a Worker Preview and checks it there
   (`web/tools/check_deploy_headers.mjs`), then publishes it at losat.app and checks that too.

When a step before the publishing fails, losat.app stays as it is: press Retry build in Cloudflare, on
the newest failed build. Only the newest commit of `main` is published. The build of an older one, when two
pushes come close together or when somebody retries it, ends green and publishes nothing; its log names the
newer commit. Each push to `main` must therefore be built: set no build watch paths in Cloudflare.

Pull requests and other branches publish nothing. The job `deploy-tools` of `.github/workflows/web.yml`
tests these scripts and checks.

`site.ts` holds the Worker's name, the domain and the Google Analytics ID
([docs/web/analytics.md](../../docs/web/analytics.md)); `cloudflare.config.ts` is the host's configuration.

Search engines, AI assistants and link previews read the head and the `<noscript>` text of `web/app/index.html`, and
`robots.txt`, `sitemap.xml`, `llms.txt` and `card.png` of `web/app/public`. `node scripts/card.mjs` in `web/app` draws
`card.png` from a build with the engine.

`package.json` replaces the `ws` that `cf` brings (its `miniflare` asks for exactly 8.23.1) with 8.23.4 or later, which
has the fixes for GHSA-rx28-c24h-x234, GHSA-w7p6-25gg-jppr, GHSA-8862-65x6-997w and GHSA-25qv-j4h4-x525. The site
does not contain `ws`. Remove the override once `cf` brings a fixed version itself.

## The search engine

Cloudflare does not compile the engine: that takes Rust and more than half of the 20 minutes that a build
may last. GitHub's Web workflow (`.github/workflows/web.yml`, job `engine-archive`) does it after a push to
`dev` or `main`, and puts the engine into the release
[`web-engine`](https://github.com/satoshikawato/LOSAT/releases/tag/web-engine). That is a pre-release for
engine files only, not a LOSAT release; without it no build of the site works.

It holds one archive for each version of the engine's source files (`engine.mjs` lists them and names
the archive after their Git object IDs). A push to `main` that brings the engine files of `dev` therefore
finds the archive that was made on `dev`, once the Web workflow's run on `dev` has finished. No open pull
request should have `dev` itself as its head: the workflow then skips the pushes to `dev`, and the archive
waits for Dev head (below). Old archives are deleted; that of `main` and the newest 500 stay.

GitHub starts no run for a merge that Auto-merge made. Dev head (`.github/workflows/dev-head.yml`, job
`engine`) therefore looks at the newest commit of `dev`, every four hours at most (GitHub drops many of these
starts), and starts the Web workflow on `dev` when the engine of that commit has no archive. It fails instead
when a run on that commit has failed and left none. An engine that came and went between two looks may have
no archive.

The release was made by hand, once; the job only adds to it and fails when it is missing. To make it again
(its text says that it is not a LOSAT release), then fill it with a run of the Web workflow on `main` with
the input `engine_archive` ticked:

    gh release create web-engine --prerelease --latest=false --target main --title '<title>' --notes '<text>'

### A build that says that the engine is not built yet

The engine files of that commit were never built on GitHub, or their build has not finished. losat.app
stays as it is.

1. On GitHub, open Actions > Web and wait until the run of that commit has finished its job
   `engine-archive`. If a job of it failed, press Re-run failed jobs. If there is no such run, start one:
   Run workflow, the branch `main`, and the input `engine_archive` ticked.
2. In the Cloudflare dashboard, open the newest failed build of the Worker `losat-web` and press Retry
   build.

### Before a merge into `main`

In a checkout of the commit, the first line prints the name of the archive that it needs; the second prints
the name again if the release has it:

    name=engine-$(node web/deploy/engine.mjs key | cut -c1-32).tar.gz; echo "$name"
    gh release view web-engine --json assets --jq '.assets[] | select(.state == "uploaded").name' | grep -Fx "$name"

If it is missing, start the Web workflow on the branch that goes into `main`, with the input
`engine_archive` ticked, and merge when its job `engine-archive` has passed.

## A deploy by hand

For a day on which Cloudflare Workers Builds does not work. The scripts need Node.js 24, and the engine
in the release `web-engine`. In a clean checkout of the newest commit of `main` (the site is built from the
files as they are, and `deploy.mjs` publishes no other commit):

    cd web/deploy
    npm ci
    npx cf auth login
    export WORKERS_CI_BRANCH=main
    npm run build
    npm run deploy
    npx cf auth logout

Cloudflare sets `WORKERS_CI_BRANCH` in its own builds. With another value, or without it, `deploy.mjs`
refuses.

## Taking browsers off a release that they keep

A browser that has opened LOSAT Web keeps that release and opens it until its user presses `Update`
(`docs/losat_web_gui_plan.md`, 5.9). Another deploy does not change that. Two cases need
`remove-service-worker.js`, published as `/sw.js`:

- a kept release has a defect that keeps its page from offering an update;
- the site goes back to a build that has no `release.json`: browsers are not told of it.

To publish it, add this line to `build.mjs`, between the build of the site and the check of its files
(`copyFileSync` is from `node:fs`), and bring the change to `main`:

    copyFileSync(new URL('remove-service-worker.js', import.meta.url), new URL('../app/dist/sw.js', import.meta.url));

Cloudflare builds what `main` holds. If `main` goes back to sources from before this folder's scripts, take
the folder from a newer commit into the commit that adds the line:

    git checkout <newer commit> -- web/deploy

At its next visit a browser still opens the release that it keeps, and finds the script; the visit
after that opens the site's page. While the script is published, LOSAT works from the network and the
page says `Not available offline`.

A tab that was open before the script came loses the files that it has not loaded yet, and its `Update`
may fail; a reload opens the site's page. Such a tab goes on saying `Works offline`, and in Chromium the
tabs opened beside it say so too, but none of them opens without a network. This ends when these tabs
are closed and the site's own `/sw.js` is back.

A browser that does not visit during that time keeps its release, so leave the script there long
enough. Then take the line out of `main`: browsers keep the site's release again. A browser that could
delete nothing of what it keeps (its storage is broken) opens the withdrawn release again at the second
visit after that.

### A kept `/sw.js` that does not answer a visit

A browser takes a new `/sw.js`, the script as well as a repaired one, much later when the one that it has
never answers. In Playwright's browsers the page stayed blank, and:

- Firefox and WebKit did not ask for a new `/sw.js` before they gave up the visit, after about a minute
  (64 s and 74 s). In tabs closed after 10 s they never asked, also after a restart of the browser.
- Chromium asked at each visit, but took the new one only after a restart of the browser or about five
  minutes.

The site's `/sw.js` can wait without end only for the browser's storage. After a change in
`web/app/src/infra/service-worker/`, run `web/app/tests/e2e/offline.spec.ts` in the three browsers
before it goes to `main`.
