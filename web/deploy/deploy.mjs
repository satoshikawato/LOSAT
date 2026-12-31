// `npm run deploy` in web/deploy: what Cloudflare Workers Builds runs after build.mjs. It puts web/app/dist on a Worker
// Preview and checks it there as the host serves it, then publishes it at the site's domain and checks that too. The first
// failure ends it: a build that the host serves wrongly does not reach the domain. Only the newest commit of main is
// published: a build of an older one that ends late, or that somebody retries, would bring the old site back.

import { mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { setTimeout as sleep } from 'node:timers/promises';
import { ENGINE_REPOSITORY } from './engine.mjs';
import { writeOutput } from './output.mjs';
import { run } from './run.mjs';
import { SITE } from './site.ts';

const WEB = resolve(import.meta.dirname, '..');
const DIST = join(WEB, 'app', 'dist');
const SITE_URL = `https://${SITE.domain}`;

/** Runs a `cf` command that publishes web/app/dist, as output.mjs prepares it. */
function cf(args, stdout) {
  writeOutput({ root: import.meta.dirname, dist: DIST, isPreview: args[0] === 'previews' });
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
    '--dist', DIST,
    '--headers', join(WEB, 'app', 'public', '_headers'),
  ]);
}

const git = (...args) => run('git', args, { cwd: import.meta.dirname, stdio: ['ignore', 'pipe', 'inherit'], timeout: 30_000 });

/** The commit that the branch main has on GitHub now. */
async function newestCommit() {
  for (let attempt = 1; ; attempt += 1) {
    let problem = 'it names no branch main';
    try {
      const [, commit] = /^([0-9a-f]+)\trefs\/heads\/main$/m.exec(git('ls-remote', `https://github.com/${ENGINE_REPOSITORY}.git`, 'refs/heads/main')) ?? [];
      if (commit) return commit;
    } catch (error) {
      problem = error.message;
    }
    if (attempt === 4) {
      throw new Error(`GitHub does not say which commit of main is the newest: ${problem}\nIs GitHub down (https://www.githubstatus.com)? Press "Retry build" in Cloudflare later.`);
    }
    console.error(`question ${attempt} for the newest commit of main: ${problem}; asking again`);
    await sleep(attempt * 3_000);
  }
}

/** Whether main is at another commit than this checkout by now. */
async function isOutdated() {
  const commit = git('rev-parse', 'HEAD').trim();
  const newest = await newestCommit();
  if (newest === commit) return false;
  console.log(`\nNothing is published from this build of ${commit}: main is at ${newest}, and only that commit is published at ${SITE_URL}.`);
  return true;
}

const temporary = mkdtempSync(join(tmpdir(), 'losat-deploy-'));
let outcome = `Nothing was published at ${SITE_URL}.`;

async function publish() {
  const branch = process.env.WORKERS_CI_BRANCH;
  if (branch !== 'main') throw new Error(`Only the branch main is published at ${SITE_URL}: WORKERS_CI_BRANCH is ${JSON.stringify(branch)}.`);

  if (await isOutdated()) return;
  const preview = join(temporary, 'preview.json');
  try {
    writeFileSync(preview, cf(['previews', 'deploy', '--prebuilt', '--preview-name', 'check'], 'pipe'));
    check('--cf-json', preview, '--expect-noindex');
  } catch (error) {
    // The build of a newer commit may have put its own preview in the place of this one: no failure of this build.
    if (await isOutdated().catch(() => false)) return;
    throw error;
  }

  // The preview and its check take minutes: main may have moved on.
  if (await isOutdated()) return;
  const dashboard = `the Cloudflare dashboard (the Worker ${SITE.worker}, Deployments)`;
  outcome = `See in ${dashboard} whether ${SITE_URL} has the new release.`;
  // It writes no JSON.
  cf(['deploy', '--prebuilt'], 'inherit');
  outcome = `${SITE_URL} has the new release, but the check of it failed. The version before it can be brought back in ${dashboard}.`;
  check('--url', SITE_URL);
  console.log(`\n${SITE_URL} is published and checked.`);
}

try {
  await publish();
} catch (error) {
  console.error(`\n${error.message}\n${outcome}`);
  process.exitCode = 1;
} finally {
  rmSync(temporary, { recursive: true, force: true });
}
