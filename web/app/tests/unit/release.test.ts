// The release of a build (build/release.ts, build/release-list.ts; requirement REQ-17): /release.json lists every file of
// the site, its id follows from them, and a build whose folder is not exactly what it wrote fails.
import { readFileSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import type { Plugin } from 'vite';
import { afterEach, describe, expect, it } from 'vitest';
import { filesUnder, OUTSIDE_THE_LIST, releaseErrors, releaseOfPage, sha256Hex, sitePath, writeRelease } from '../../build/release-list';
import { engineVersion } from '../../../packages/losat/build/build';
import { isNamedByContent, parseRelease, type Release } from '../../src/domain/release';
import { buildSite, newFolder, removeFolders, writeFiles } from './support/release-site';

afterEach(removeFolders);

const PAGE = '<head><meta charset="utf-8" /><meta name="losat-release" content="" /></head>\n';

/** A folder that holds a built site, without a release unless `written`. */
function site(files: Readonly<Record<string, string>> = {}): string {
  const dist = newFolder();
  writeFiles(dist, { 'index.html': PAGE, 'assets/a-01234567.js': 'a', 'icon.svg': '<svg/>', 'sw.js': '0', _headers: '/*\n', ...files });
  return dist;
}

function releaseOf(dist: string): Release {
  return JSON.parse(readFileSync(join(dist, 'release.json'), 'utf8')) as Release;
}

/** Changes release.json as `change` says. */
function rewrite(dist: string, change: (release: Release) => object): void {
  writeFileSync(join(dist, 'release.json'), JSON.stringify(change(releaseOf(dist))));
}

describe('the list of a release', () => {
  it('has every file but the host configuration, the service worker, itself and those for crawlers, sorted, with the digests of the final bytes', () => {
    const dist = site({ 'assets/B-01234567.js': 'b', 'names/a b%.txt': 'n', 'robots.txt': 'r', 'sitemap.xml': 's', 'llms.txt': 'l', 'card.png': 'c' });
    const release = writeRelease(dist, '1.2.3');
    expect(releaseOf(dist)).toEqual(release);
    expect(release).toMatchObject({ format: 1, version: '1.2.3' });
    // By code unit, so that no machine's language changes the order.
    expect(release.files.map((file) => file.path)).toEqual(['/', '/assets/B-01234567.js', '/assets/a-01234567.js', '/icon.svg', '/names/a%20b%25.txt']);
    const page = readFileSync(join(dist, 'index.html'));
    expect(release.files[0]).toEqual({ path: '/', sha256: sha256Hex(page), size: page.length });
    expect(release.files[2]).toEqual({ path: '/assets/a-01234567.js', sha256: sha256Hex('a'), size: 1 });
    expect(releaseErrors(dist)).toEqual([]);
  });

  it('gives an id of 16 hex digits, which index.html names and which follows from the files and their headers alone', () => {
    const [one, two] = [site(), site()];
    const { id } = writeRelease(one, '1.0.0');
    expect(id).toMatch(/^[0-9a-f]{16}$/);
    expect(releaseOfPage(readFileSync(join(one, 'index.html'), 'utf8'))).toBe(id);
    expect(writeRelease(two, '1.0.0').id).toBe(id);
    // An id that the page has already does not count.
    expect(writeRelease(one, '1.0.0').id).toBe(id);
    // The service worker and a comment of `_headers` do not count either; another page, name, content or header does.
    expect(writeRelease(site({ 'sw.js': '1', _headers: '# a comment\n/*\n' }), '1.0.0').id).toBe(id);
    const others = [{ 'index.html': `${PAGE}<p>` }, { 'icon.svg': '<svg />' }, { 'more.txt': '' }, { _headers: '/*\n  X-Test: 1\n' }].map((files) => writeRelease(site(files), '1.0.0').id);
    expect(new Set([id, ...others]).size).toBe(5);
  });

  it('needs the tag in index.html', () => {
    expect(() => writeRelease(site({ 'index.html': '<head></head>' }), '1.0.0')).toThrow('losat-release');
    expect(releaseOfPage('<head></head>')).toBeUndefined();
    expect(releaseOfPage(PAGE)).toBe('');
  });

  it('names the files as the host serves them', () => {
    expect(['index.html', 'a/index.html', 'a/é #.txt'].map(sitePath)).toEqual(['/', '/a/index.html', '/a/%C3%A9%20%23.txt']);
  });
});

describe('releaseErrors', () => {
  /** What releaseErrors says of a right site after `spoil`. */
  function errorsAfter(spoil: (dist: string) => void): string {
    const dist = site();
    writeRelease(dist, '1.0.0');
    expect(releaseErrors(dist)).toEqual([]);
    spoil(dist);
    return releaseErrors(dist).join('\n');
  }

  it.each<[string, (dist: string) => void, string | RegExp]>([
    ['no list', (dist) => rmSync(join(dist, 'release.json')), 'missing required file in dist: release.json'],
    ['a list that is not JSON', (dist) => writeFileSync(join(dist, 'release.json'), '<html>'), 'release.json is not JSON'],
    ['null for a list', (dist) => writeFileSync(join(dist, 'release.json'), 'null'), 'release.json holds no list of a release'],
    ['null for a file', (dist) => rewrite(dist, (release) => ({ ...release, files: [null, ...release.files] })), 'release.json names files that are not a list of files'],
    ['another format', (dist) => rewrite(dist, (release) => ({ ...release, format: 2 })), 'release.json has format 2, not 1'],
    ['no version', (dist) => rewrite(dist, (release) => ({ ...release, version: '' })), 'release.json names no engine version'],
    ['no files', (dist) => rewrite(dist, (release) => ({ ...release, files: undefined })), '/icon.svg is missing from release.json'],
    ['another order', (dist) => rewrite(dist, (release) => ({ ...release, files: [...release.files].reverse() })), 'release.json is not sorted by path'],
    ['a file twice', (dist) => rewrite(dist, (release) => ({ ...release, files: [release.files[0], ...release.files] })), 'lists a path twice'],
    ['a file that is gone', (dist) => rmSync(join(dist, 'icon.svg')), 'release.json lists /icon.svg, which the site does not have'],
    ['a new file', (dist) => writeFileSync(join(dist, 'new.txt'), ''), '/new.txt is missing from release.json'],
    ['changed bytes', (dist) => writeFileSync(join(dist, 'icon.svg'), '<svg?>'), /lists \/icon\.svg as 6 bytes with SHA-256 \w+, but the file has 6 with/],
    ['another size in the list', (dist) => rewrite(dist, (release) => ({ ...release, files: release.files.map((file) => ({ ...file, size: 9 })) })), 'as 9 bytes'],
    ['another id in the list', (dist) => rewrite(dist, (release) => ({ ...release, id: '0'.repeat(16) })), 'release.json has the id "0000000000000000", but'],
    ['another id in the page', (dist) => writeFileSync(join(dist, 'index.html'), PAGE), 'index.html names the release "", and release.json "'],
    ['other headers', (dist) => writeFileSync(join(dist, '_headers'), '/*\n  X-Test: 1\n'), 'release.json has other headers than _headers'],
    ['a rule for a host', (dist) => writeFileSync(join(dist, '_headers'), 'https://losat.example/*\n  X-Test: 1\n'), '_headers has the rule https://losat.example/*, but'],
    ['a rule with a placeholder', (dist) => writeFileSync(join(dist, '_headers'), '/assets/:name\n  X-Test: 1\n'), '_headers has the rule /assets/:name, but'],
    ['a rule with "*" inside', (dist) => writeFileSync(join(dist, '_headers'), '/assets/*.js\n  X-Test: 1\n'), '_headers has the rule /assets/*.js, but'],
    [
      'a header that two rules give one path',
      (dist) => writeFileSync(join(dist, '_headers'), '/*\n  X-Test: 1\n/icon.svg\n  x-test: 2\n'),
      '_headers gives X-Test in the rules /* and /icon.svg, which match the same paths',
    ],
    ['a header twice in one rule', (dist) => writeFileSync(join(dist, '_headers'), '/*\n  X-Test: 1\n  x-test: 2\n'), 'duplicate _headers header in one rule: x-test'],
    ['a page without the tag', (dist) => writeFileSync(join(dist, 'index.html'), '<head></head>'), 'index.html has no <meta name="losat-release">'],
    ['no page', (dist) => rmSync(join(dist, 'index.html')), 'release.json lists /, which the site does not have'],
  ])('finds %s', (_, spoil, message) => {
    expect(errorsAfter(spoil)).toMatch(message);
  });
});

describe('the release plugin', () => {
  it('lists what the build and public/ put into the site, the same from two builds of one tree, wherever that is', async () => {
    const [one, two] = [await buildSite(), await buildSite()];
    const release = releaseOf(one);
    expect(releaseErrors(one)).toEqual([]);
    expect(release.version).toBe(engineVersion());
    const names = filesUnder(one).map((file) => file.rel);
    for (const outside of OUTSIDE_THE_LIST) expect(names).toContain(outside);
    expect(release.files.map((file) => file.path).sort()).toEqual(names.filter((name) => !OUTSIDE_THE_LIST.includes(name)).map(sitePath).sort());
    expect(release.files.map((file) => file.path)).toContain('/icons/a%20b.svg');
    expect(release.files.filter((file) => file.path.startsWith('/assets/')).length).toBe(3);

    expect(filesUnder(two).map((file) => file.rel)).toEqual(names);
    for (const name of names) expect(readFileSync(join(two, name)), name).toEqual(readFileSync(join(one, name)));
    expect(releaseOf(await buildSite({ 'style.css': 'body { color: #654321; }\n' })).id).not.toBe(release.id);
  }, 60_000);

  it('makes the service worker one classic script', async () => {
    const script = readFileSync(join(await buildSite(), 'sw.js'), 'utf8');
    // Function takes a script's text, and refuses import, export and import.meta.
    expect(() => new Function(script)).not.toThrow();
    expect(script).not.toMatch(/\bimport\(|importScripts/);
  }, 60_000);

  /** A plugin that does `work` on the written site at `hook`, and the folder of the site. */
  function after(hook: 'writeBundle' | 'closeBundle', work: (dist: string) => void): Plugin {
    let dist = '';
    return {
      name: 'test-after',
      configResolved(config) {
        dist = join(config.root, config.build.outDir);
      },
      [hook]: () => work(dist),
    };
  }

  it('fails a build with a file that is not of the build, also one that a later plugin writes at the end', async () => {
    for (const hook of ['writeBundle', 'closeBundle'] as const) {
      const extra = after(hook, (dist) => writeFileSync(join(dist, 'late.txt'), 'late'));
      await expect(buildSite({}, [extra]), hook).rejects.toThrow('late.txt is in the site, but this build did not write it');
    }
  }, 60_000);

  it('fails a build whose site lacks a file of the bundle or of public/', async () => {
    const lost = after('writeBundle', (dist) => {
      rmSync(join(dist, 'icons/a b.svg'));
      rmSync(join(dist, 'sw.js'));
    });
    const failed = buildSite({}, [lost]);
    await expect(failed).rejects.toThrow('icons/a b.svg is not in the site');
    await expect(failed).rejects.toThrow('sw.js is not in the site');
  }, 60_000);

  it('fails a build whose index.html has no tag for the id', async () => {
    await expect(buildSite({ 'index.html': '<!doctype html><script type="module" src="/main.js"></script>' })).rejects.toThrow('losat-release');
  }, 60_000);

  it('leaves the error of a build that failed before it wrote the site', async () => {
    const broken: Plugin = {
      name: 'test-broken',
      generateBundle() {
        throw new Error('the bundle is broken');
      },
    };
    await expect(buildSite({}, [broken])).rejects.toThrow('the bundle is broken');
  }, 60_000);
});

describe('parseRelease', () => {
  const FILE = { path: '/', sha256: 'a'.repeat(64), size: 1 };
  const LIST = { format: 1, id: '0123456789abcdef', version: '0.2.0', files: [FILE, { ...FILE, path: '/assets/a-01234567.js' }], headers: [['/*', { 'X-Test': '1' }]] };

  it('reads what the build writes, and leaves out what it does not know', () => {
    const dist = site();
    writeRelease(dist, engineVersion());
    expect(parseRelease(releaseOf(dist))).toEqual(releaseOf(dist));
    expect(parseRelease({ ...LIST, later: true })).toEqual(LIST);
  });

  it.each<[string, unknown]>([
    ['no object', 'x'],
    ['null', null],
    ['another format', { ...LIST, format: 2 }],
    ['no id', { ...LIST, id: undefined }],
    ['an id of another form', { ...LIST, id: '../../losat-pin' }],
    ['no version', { ...LIST, version: 1 }],
    ['no files', { ...LIST, files: undefined }],
    ['no page', { ...LIST, files: LIST.files.slice(1) }],
    ['a file that is none', { ...LIST, files: [FILE, null] }],
    ['a relative path', { ...LIST, files: [FILE, { ...FILE, path: 'a.js' }] }],
    ['a path on another host', { ...LIST, files: [FILE, { ...FILE, path: '//example.org/a.js' }] }],
    ['a digest of another form', { ...LIST, files: [{ ...FILE, sha256: 'A'.repeat(64) }] }],
    ['a size below zero', { ...LIST, files: [{ ...FILE, size: -1 }] }],
    ['no headers', { ...LIST, headers: undefined }],
    ['a rule of headers that is none', { ...LIST, headers: [['/*', { 'X-Test': 1 }]] }],
    ['a size that is no number', { ...LIST, files: [{ ...FILE, size: '1' }] }],
  ])('refuses %s', (_, value) => {
    expect(parseRelease(value)).toBeUndefined();
  });

  it('takes the names of Vite and of the engine as those of their content, and no other', () => {
    expect(['/entry/index-01234567.js', '/assets/a-01234567.js', '/engine/losat-web-serial-0123456789abcdef.wasm.gzip'].map(isNamedByContent)).toEqual([true, true, true]);
    expect(['/', '/favicon.svg', '/LICENSE.txt', '/assets.txt'].map(isNamedByContent)).toEqual([false, false, false, false]);
  });
});
