# Deploying LOSAT Web

`.github/workflows/web-deploy.yml` builds, checks and publishes the site; its head comment says how.
`cloudflare.config.ts` is the host's configuration.

## Taking browsers off a release that they keep

A browser that has opened LOSAT Web keeps that release and opens it until its user presses `Update`
(`docs/losat_web_gui_plan.md`, 5.9). Another deploy does not change that. Two cases need
`remove-service-worker.js`, published as `/sw.js`:

- a kept release has a defect that keeps its page from offering an update;
- the site goes back to a build that has no `release.json`: browsers are not told of it.

To publish it, add this line after `npm run build` in the step "Build LOSAT Web static assets" of the
workflow, and deploy:

    cp deploy/remove-service-worker.js app/dist/sw.js

A commit from before this file does not have the script. The workflow checks out that commit alone, so
take the script from a newer one into the commit that adds the line:

    git checkout <newer commit> -- web/deploy/remove-service-worker.js

At its next visit a browser still opens the release that it keeps, and finds the script; the visit
after that opens the site's page. While the script is published, LOSAT works from the network and the
page says `Not available offline`.

A tab that was open before the script came loses the files that it has not loaded yet, and its `Update`
may fail; a reload opens the site's page. Such a tab goes on saying `Works offline`, and in Chromium the
tabs opened beside it say so too, but none of them opens without a network. This ends when these tabs
are closed and the site's own `/sw.js` is back.

A browser that does not visit during that time keeps its release, so leave the script there long
enough. Then remove the line and deploy: browsers keep the site's release again. A browser that could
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
before a deploy.
