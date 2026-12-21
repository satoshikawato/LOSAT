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

A commit from before this file does not have the script: add it there too.

At its next visit a browser still opens the release that it keeps, and finds the script; the visit
after that opens the site's page. Open tabs lose the files that they have not loaded yet. While the
script is published, LOSAT works from the network and the page says `Not available offline`.

A browser that does not visit during that time keeps its release, so leave the script there long
enough. Then remove the line and deploy: browsers keep the site's release again.
