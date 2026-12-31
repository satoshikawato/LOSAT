// What `cf deploy --prebuilt` and `cf previews deploy --prebuilt` publish: Cloudflare's Build Output, a folder with the files
// of the site, the code of the Worker and its configuration. `cf` makes one itself from a folder of files, but not for a
// Worker that has code: for that it wants a bundler, which missing-file.mjs does not need.

import { cpSync, mkdirSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import config from './cloudflare.config.ts';

const CODE = 'missing-file.mjs';

/** Writes the Build Output of the site in the folder `dist` to `<root>/.cloudflare/output`, where `cf` started in `root` looks for it. */
export function writeOutput({ root, dist, isPreview }) {
  const output = join(root, '.cloudflare', 'output');
  rmSync(output, { recursive: true, force: true });
  const worker = join(output, 'v1', 'workers', 'default');
  cpSync(dist, join(worker, 'assets'), { recursive: true });
  mkdirSync(join(worker, 'bundle'));
  cpSync(join(import.meta.dirname, CODE), join(worker, 'bundle', CODE));
  writeFileSync(join(output, 'v1', 'config.json'), JSON.stringify({ buildContext: { isPreview } }));
  writeFileSync(join(worker, 'worker.config.json'), JSON.stringify({
    ...config({ isPreview }).worker,
    env: { ASSETS: { type: 'assets' } },
    manifest: { type: 'complete', mainModule: CODE, modules: { [CODE]: { type: 'esm' } } },
  }));
}
