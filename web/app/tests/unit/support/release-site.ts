// A small site built with the release plugin (build/release.ts), for the tests of the release and of the service worker.
import { mkdirSync, mkdtempSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { build, type Plugin } from 'vite';
import { losatRelease } from '../../../build/release';

const folders: string[] = [];

/** A new empty folder, until removeFolders. */
export function newFolder(): string {
  const made = mkdtempSync(join(tmpdir(), 'losat-release-'));
  folders.push(made);
  return made;
}

export function removeFolders(): void {
  for (const folder of folders.splice(0)) rmSync(folder, { recursive: true, force: true });
}

/** Writes `files` (relative name: text) under `folder`. */
export function writeFiles(folder: string, files: Readonly<Record<string, string>>): void {
  for (const [rel, text] of Object.entries(files)) {
    mkdirSync(dirname(join(folder, rel)), { recursive: true });
    writeFileSync(join(folder, rel), text);
  }
}

const SITE = {
  'index.html':
    '<!doctype html><html lang="en"><head><meta name="losat-release" content="" /><title>t</title></head>' +
    '<body><script type="module" src="/main.js"></script></body></html>',
  'main.js': "import './style.css';\ndocument.title = 'site';\nvoid import('./later.js');\n",
  'later.js': 'export const later = document.location.href;\n',
  'style.css': 'body { color: #123456; }\n',
  'public/_headers': '/*\n  X-Test: 1\n',
  'public/robots.txt': 'User-agent: *\n',
  'public/sitemap.xml': '<urlset/>\n',
  'public/llms.txt': '# t\n',
  'public/card.png': 'a picture',
  'public/icons/a b.svg': '<svg xmlns="http://www.w3.org/2000/svg"/>\n',
};

/** Builds the small site, with `files` over its own and `plugins` after the release plugin; the folder of the build. */
export async function buildSite(files: Readonly<Record<string, string>> = {}, plugins: Plugin[] = []): Promise<string> {
  const root = newFolder();
  writeFiles(root, { ...SITE, ...files });
  await build({ root, configFile: false, logLevel: 'silent', plugins: [losatRelease(), ...plugins] });
  return join(root, 'dist');
}
