#!/usr/bin/env node
// Checks the deployed visit counter (web/visit/worker.ts) on its route, right after a deployment
// (.github/workflows/web-visit-deploy.yml):
//   - `GET` answers 405 with `Allow: POST`: the visit counter answers the route, and not the site, whose
//     answer to a path that is no file is 404;
//   - `POST` of `{}`, sent as the page sends its event, answers 400.
// It never posts a valid event, so a check never counts as a visit. Whether the two secrets are set cannot be seen from
// outside: an event is answered 204 either way.
//
// A new route takes a while to reach the host's edge, so the two requests are repeated until both answers are right:
// `retries` attempts with waits of 2, 4, 6, ... s, 90 s in all, as check_deploy_headers.mjs waits for a new site.

import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const CONFIG = fileURLToPath(new URL('../visit/wrangler.json', import.meta.url));

/** The URL of the route that the visit counter's configuration names. */
export function visitUrl(configPath = CONFIG) {
  return `https://${JSON.parse(readFileSync(configPath, 'utf8')).routes[0].pattern}`;
}

/** What is wrong with the answers at `url` now: none when the visit counter answers as it should. */
async function visitCounterErrors(url, timeoutMs) {
  const wrongBody = {
    method: 'POST',
    headers: { Origin: new URL(url).origin, 'Content-Type': 'application/json' },
    body: '{}',
  };
  const errors = [];
  for (const [what, init, status, allow] of [
    ['GET', {}, 405, 'POST'],
    ['POST of a body that is no event', wrongBody, 400, null],
  ]) {
    try {
      const response = await fetch(url, { ...init, redirect: 'manual', signal: AbortSignal.timeout(timeoutMs) });
      await response.body?.cancel();
      const got = response.headers.get('Allow');
      if (response.status !== status) errors.push(`${what}: status ${response.status}, expected ${status}`);
      else if (got !== allow) errors.push(`${what}: Allow is ${JSON.stringify(got)}, expected ${JSON.stringify(allow)}`);
    } catch (error) {
      errors.push(`${what}: no answer (${error instanceof Error ? (error.cause?.message ?? error.message) : String(error)})`);
    }
  }
  return errors;
}

/** The errors of the last attempt, [] as soon as an attempt has none. */
export async function checkVisitCounter(url, { retries = 10, retryDelayMs = 2000, timeoutMs = 10_000 } = {}) {
  for (let attempt = 1; ; attempt += 1) {
    const errors = await visitCounterErrors(url, timeoutMs);
    if (errors.length === 0 || attempt >= retries) return errors;
    await new Promise((done) => setTimeout(done, retryDelayMs * attempt));
  }
}

if (process.argv[1] && import.meta.url === pathToFileURL(resolve(process.argv[1])).href) {
  const url = visitUrl();
  const errors = await checkVisitCounter(url);
  for (const error of errors) console.error(`ERROR: ${url}: ${error}`);
  if (errors.length > 0) process.exit(1);
  console.log(`OK: ${url} answers 405 to GET and 400 to a body that is no event`);
}
