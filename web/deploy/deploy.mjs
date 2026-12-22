// `npm run deploy` in web/deploy: what Cloudflare Workers Builds runs after build.mjs. It puts web/app/dist on a Worker
// Preview and checks it there as the host serves it, then publishes it at the site's domain and checks that too. The first
// failure ends it: a build that the host serves wrongly does not reach the domain.

import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { run } from './run.mjs';
import { SITE } from './site.ts';

const WEB = resolve(import.meta.dirname, '..');
const SITE_URL = `https://${SITE.domain}`;

/** Runs `cf` with this folder's cloudflare.config.ts. */
function cf(args, stdout) {
  return run(join(import.meta.dirname, 'node_modules', '.bin', 'cf'), args, {
    cwd: import.meta.dirname,
    env: { ...process.env, CF_SEND_TELEMETRY: 'false', CLOUDFLARE_DEPENDENCIES_INSTRUMENTATION: 'false' },
    stdio: ['ignore', stdout, 'inherit'],
  });
}

/** Compares what the host serves with web/app/dist. */
function check(...site) {
  run(process.execPath, [
    join(WEB, 'tools', 'check_deploy_headers.mjs'),
    ...site,
    '--dist', join(WEB, 'app', 'dist'),
    '--headers', join(WEB, 'app', 'public', '_headers'),
  ]);
}

const temporary = mkdtempSync(join(tmpdir(), 'losat-deploy-'));
let outcome = `Nothing was published at ${SITE_URL}.`;
try {
  const branch = process.env.WORKERS_CI_BRANCH;
  if (branch !== 'main') throw new Error(`Only the branch main is published at ${SITE_URL}: WORKERS_CI_BRANCH is ${JSON.stringify(branch)}.`);

  const preview = join(temporary, 'preview.json');
  writeFileSync(preview, cf(['previews', 'deploy', '../app/dist', '--preview-name', 'check'], 'pipe'));
  check('--cf-json', preview, '--expect-noindex');

  const dashboard = `the Cloudflare dashboard (the Worker ${SITE.worker}, Deployments)`;
  outcome = `See in ${dashboard} whether ${SITE_URL} has the new release.`;
  // It writes no JSON.
  cf(['deploy', '../app/dist'], 'inherit');
  outcome = `${SITE_URL} has the new release, but the check of it failed. The version before it can be brought back in ${dashboard}.`;
  check('--url', SITE_URL);
  console.log(`\n${SITE_URL} is published and checked.`);
} catch (error) {
  console.error(`\n${error.message}\n${outcome}`);
  process.exitCode = 1;
} finally {
  rmSync(temporary, { recursive: true, force: true });
}
