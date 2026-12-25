// `npm run build` in web/deploy: what Cloudflare Workers Builds runs first. It downloads the search engine of this commit
// (engine.mjs), builds the site into web/app/dist and checks the files. After a failure there is no web/app/dist, so that
// deploy.mjs has nothing to publish.

import { rmSync } from 'node:fs';
import { homedir } from 'node:os';
import { join, resolve } from 'node:path';
import { fetchEngine } from './engine.mjs';
import { run } from './run.mjs';
import { SITE } from './site.ts';

const ROOT = resolve(import.meta.dirname, '..', '..');
const WEB = join(ROOT, 'web');
const DIST = join(WEB, 'app', 'dist');

/** The paths of the computers that made the engine and the site: no file of the site may hold one. */
function buildPaths(engine) {
  const ofEngine = Object.values(engine.record.artifacts).flatMap(({ checkout, cargo_home, argv }) => [
    checkout, cargo_home, argv[argv.indexOf('--target-dir') + 1],
  ]);
  return [...new Set([ROOT, homedir(), engine.dir, ...ofEngine])];
}

let engine;
try {
  rmSync(DIST, { recursive: true, force: true });
  engine = await fetchEngine(ROOT);

  const env = { ...process.env, LOSAT_WEB_REACTORS: engine.dir };
  // Only the site itself counts visits (docs/web/analytics.md). Cloudflare names the branch that it builds.
  if (process.env.WORKERS_CI_BRANCH === 'main') env.LOSAT_WEB_GA_MEASUREMENT_ID = SITE.analyticsId;
  else delete env.LOSAT_WEB_GA_MEASUREMENT_ID;
  run('npm', ['ci'], { cwd: WEB });
  run('npm', ['run', 'build', '-w', 'losat-web'], { cwd: WEB, env });

  run(process.execPath, [
    join(WEB, 'tools', 'check_web_dist.mjs'),
    '--dist', DIST,
    '--headers', join(WEB, 'app', 'public', '_headers'),
    ...buildPaths(engine).flatMap((path) => ['--forbid-path', path]),
  ]);
} catch (error) {
  console.error(`\nThe site was not built. ${error.message}`);
  rmSync(DIST, { recursive: true, force: true });
  process.exitCode = 1;
} finally {
  if (engine) rmSync(engine.dir, { recursive: true, force: true });
}
