// The search engine of LOSAT Web, built once by GitHub and taken from there by every build of the
// site. The `reactors` job of .github/workflows/web.yml builds it (12 minutes); its archive goes to
// the GitHub release `web-engine`; build.mjs downloads it. An archive is named after the engine's
// source files, so a commit finds the engine of its own sources or none at all.
//
//   node web/deploy/engine.mjs key [commit]                 the key of a commit (HEAD)
//   node web/deploy/engine.mjs check-sources <dep-info>...  HEAD has a key, and the files that Cargo read are in it
//   node web/deploy/engine.mjs publish <reactors dir>       upload the archive of HEAD (needs gh)
//   node web/deploy/engine.mjs request                      HEAD is dev's: start the workflow if its archive is missing (needs gh)
//
// The commands work on the repository of the current directory. This file imports nothing of the
// repository: `publish` also runs the copy that the branch main has.

import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { existsSync, lstatSync, mkdtempSync, readFileSync, realpathSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve, sep } from 'node:path';
import { setTimeout as sleep } from 'node:timers/promises';
import { pathToFileURL } from 'node:url';

/**
 * Everything of the repository that the build of the engine reads. `check-sources` holds it to what Cargo read; it cannot
 * see that web/adapter/tools/build_reactors.py runs LOSAT/tests/wasi_artifact.js, which writes the record in artifacts.json.
 */
export const ENGINE_SOURCES = [
  'LOSAT/.cargo',
  'LOSAT/Cargo.lock',
  'LOSAT/Cargo.toml',
  'LOSAT/build',
  'LOSAT/build.rs',
  'LOSAT/src',
  'LOSAT/tests/wasi_artifact.js',
  'rust-toolchain.toml',
  'web/adapter',
];
/** The files of an archive: what web/adapter/tools/build_reactors.py writes and the site's build reads. */
export const ENGINE_FILES = ['artifacts.json', 'losat-web-serial.wasm', 'losat-web-threads.wasm'];
export const ENGINE_REPOSITORY = 'satoshikawato/LOSAT';
export const ENGINE_RELEASE = 'web-engine';
/** A GitHub release holds 1000 files at most. */
export const KEPT_ARCHIVES = 500;

const ARCHIVE_NAME = /^engine-[0-9a-f]{32}\.tar\.gz$/;
const WEB_WORKFLOW = `https://github.com/${ENGINE_REPOSITORY}/actions/workflows/web.yml`;

function git(root, ...args) {
  return execFileSync('git', ['-C', root, ...args], { encoding: 'utf8', maxBuffer: 1 << 26, stdio: ['ignore', 'pipe', 'pipe'] });
}

/** The key of a commit's engine: SHA-256 over a line `<path> <git object id>` for each of ENGINE_SOURCES. */
export function engineKey(root, commit = 'HEAD') {
  const id = git(root, 'rev-parse', '--verify', '--end-of-options', `${commit}^{commit}`).trim();
  const objects = new Map();
  for (const entry of git(root, 'ls-tree', '--full-tree', '-z', id, '--', ...ENGINE_SOURCES).split('\0')) {
    const [, object, path] = /^\d+ \w+ ([0-9a-f]+)\t(.+)$/s.exec(entry) ?? [];
    if (path !== undefined) objects.set(path, object);
  }
  const hash = createHash('sha256');
  for (const path of ENGINE_SOURCES) {
    if (!objects.has(path)) throw new Error(`${path} is not in commit ${id}: the engine's key needs it (ENGINE_SOURCES in web/deploy/engine.mjs)`);
    hash.update(`${path} ${objects.get(path)}\n`);
  }
  return hash.digest('hex');
}

export function archiveName(key) {
  return `engine-${key.slice(0, 32)}.tar.gz`;
}

const isUnder = (path, dir) => path === dir || path.startsWith(dir.endsWith(sep) ? dir : dir + sep);

/** The rules of a dep-info file of Cargo: `<output>: <file> <file> ...`, with `\ ` for a space in a path. */
function depInfoRules(text) {
  return text.split('\n').filter((line) => line.trim() !== '').map((line) => {
    const [target, ...files] = (line.match(/(?:\\ |[^ ])+/g) ?? []).map((word) => word.replaceAll('\\ ', ' '));
    if (!target?.endsWith(':')) throw new Error(`not a rule of Cargo's dep-info: ${line.slice(0, 200)}`);
    return { target: target.slice(0, -1), files };
  });
}

/**
 * Throws unless every file that the dep-info files name is one of ENGINE_SOURCES. What the engine's build script
 * generated (`build/` beside the module) counts with the sources that it is made from.
 */
export function checkSources(root, depInfos) {
  if (depInfos.length === 0) throw new Error('check-sources: give the dep-info files of the engine build (losat_web_adapter.d)');
  const top = realpathSync(root);
  const sources = ENGINE_SOURCES.map((path) => join(top, path));
  const inKey = (file) => sources.some((source) => isUnder(file, source));
  const outside = new Set();
  const covered = new Set();
  for (const depInfo of depInfos) {
    const seen = [];
    const others = [];
    for (const { target, files } of depInfoRules(readFileSync(depInfo, 'utf8'))) {
      const generated = join(dirname(resolve(top, target)), 'build');
      for (const name of files) {
        const file = resolve(top, name);
        if (isUnder(file, generated)) continue;
        // Git keeps a symbolic link as its text: the file that it names must be in the key itself.
        (inKey(file) && (!existsSync(file) || inKey(realpathSync(file))) ? seen : others).push(file);
      }
    }
    for (const needed of ['LOSAT/src', 'web/adapter']) {
      if (!seen.some((file) => isUnder(file, join(top, needed)))) {
        throw new Error(`${depInfo} names no file of ${needed} in ${top}: it is not the dep-info of this checkout's engine`);
      }
    }
    seen.forEach((file) => covered.add(file));
    others.forEach((file) => outside.add(file));
  }
  if (outside.size > 0) {
    throw new Error(
      `the build of the engine reads files that its key does not cover:\n${[...outside].map((file) => `  ${file}`).join('\n')}\n` +
        'Add them to ENGINE_SOURCES in web/deploy/engine.mjs: without that, a change of them would publish the site with an old engine.',
    );
  }
  return covered.size;
}

/** Throws unless `dir` holds the three files and each module is the one that artifacts.json records. Returns that record. */
export function checkEngineFiles(dir) {
  for (const name of ENGINE_FILES) {
    if (!lstatSync(join(dir, name), { throwIfNoEntry: false })?.isFile()) throw new Error(`the engine has no file ${name} (${dir})`);
  }
  const record = JSON.parse(readFileSync(join(dir, 'artifacts.json'), 'utf8'));
  for (const kind of ['serial', 'threads']) {
    const name = `losat-web-${kind}.wasm`;
    const sha256 = createHash('sha256').update(readFileSync(join(dir, name))).digest('hex');
    const recorded = record.artifacts?.[kind]?.sha256;
    if (sha256 !== recorded) throw new Error(`${name}: its SHA-256 ${sha256} is not the one in artifacts.json (${String(recorded)})`);
  }
  return record;
}

/** Writes the archive of an engine that `checkEngineFiles` accepts. It names no user of this computer. */
export function packEngine(dir, archive) {
  checkEngineFiles(dir);
  execFileSync('tar', ['--owner=0', '--group=0', '--numeric-owner', '-czf', archive, '-C', dir, ...ENGINE_FILES], { stdio: ['ignore', 'inherit', 'inherit'] });
}

/** The archives to delete: all but the newest KEPT_ARCHIVES and those named in `keep`. Other files are left alone. */
export function archivesToPrune(assets, keep) {
  return assets
    .filter(({ name }) => ARCHIVE_NAME.test(name))
    .sort((a, b) => Date.parse(b.created_at) - Date.parse(a.created_at) || b.id - a.id)
    .slice(KEPT_ARCHIVES)
    .filter(({ name }) => !keep.includes(name));
}

/** What `gh` prints. An error of GitHub's has its HTTP status as `status`. */
function gh(...args) {
  try {
    return execFileSync('gh', args, { encoding: 'utf8', maxBuffer: 1 << 28, stdio: ['ignore', 'pipe', 'pipe'] });
  } catch (error) {
    const stderr = String(error.stderr ?? '').trim();
    const failure = new Error(`gh ${args.slice(0, 3).join(' ')}: ${stderr || error.message}`);
    failure.status = Number(/\(HTTP (\d{3})\)/.exec(stderr)?.[1]);
    throw failure;
  }
}

function releaseId() {
  try {
    return JSON.parse(gh('api', `repos/${ENGINE_REPOSITORY}/releases/tags/${ENGINE_RELEASE}`)).id;
  } catch (error) {
    if (error.status !== 404) throw error;
    throw new Error(
      `${ENGINE_REPOSITORY} has no release ${ENGINE_RELEASE}, which holds the engine archives. Make it by hand, then re-run the failed jobs of this run:\n` +
        `  gh release create ${ENGINE_RELEASE} --prerelease --latest=false --target main --title '<title>' --notes '<text>'\n` +
        'More about it: web/deploy/README.md on the branch dev.',
    );
  }
}

const listAssets = (release) =>
  JSON.parse(gh('api', '--paginate', '--slurp', `repos/${ENGINE_REPOSITORY}/releases/${release}/assets?per_page=100`)).flat();

function deleteAsset({ id, name }) {
  try {
    gh('api', '--method', 'DELETE', `repos/${ENGINE_REPOSITORY}/releases/assets/${id}`);
    console.log(`deleted ${name}`);
  } catch (error) {
    // Another run was faster.
    if (error.status !== 404) throw error;
  }
}

/** The archive of main's engine, by the list of sources that main itself has; undefined while main has no engine.mjs. */
function mainArchive(root) {
  // A full clone stays one: --depth would make it shallow.
  const depth = git(root, 'rev-parse', '--is-shallow-repository').trim() === 'true' ? ['--depth=1'] : [];
  git(root, 'fetch', ...depth, '--no-tags', `https://github.com/${ENGINE_REPOSITORY}.git`, 'refs/heads/main');
  const main = git(root, 'rev-parse', 'FETCH_HEAD').trim();
  if (git(root, 'ls-tree', '--full-tree', main, '--', 'web/deploy/engine.mjs') === '') return undefined;
  const dir = mkdtempSync(join(tmpdir(), 'losat-main-engine-'));
  try {
    const script = join(dir, 'engine.mjs');
    writeFileSync(script, git(root, 'show', `${main}:web/deploy/engine.mjs`));
    const key = execFileSync(process.execPath, [script, 'key', main], { cwd: root, encoding: 'utf8' }).trim();
    if (!/^[0-9a-f]{64}$/.test(key)) throw new Error(`main's engine.mjs gave no key: ${key}`);
    return archiveName(key);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
}

/** Uploads the archive of HEAD's engine, which is in `dir`, unless the release has it. */
export async function publishEngine(root, dir, { wait = 20_000 } = {}) {
  const name = archiveName(engineKey(root));
  const release = releaseId();
  // GitHub lists an upload that is not complete too, in another state than `uploaded`.
  const present = () => listAssets(release).filter((asset) => asset.name === name);
  const isThere = (assets) => assets.some(({ state }) => state === 'uploaded');
  if (isThere(present())) {
    console.log(`${name} is in the release ${ENGINE_RELEASE} already`);
    return name;
  }
  const temporary = mkdtempSync(join(tmpdir(), 'losat-engine-archive-'));
  try {
    const archive = join(temporary, name);
    packEngine(dir, archive);
    for (let attempt = 1; ; attempt += 1) {
      try {
        gh('release', 'upload', ENGINE_RELEASE, archive, '--repo', ENGINE_REPOSITORY);
        break;
      } catch (error) {
        // Another run may be uploading the same archive: give it time before its file counts as left over.
        console.error(`upload ${attempt} of ${name}: ${error.message}`);
        await sleep(wait);
        const assets = present();
        if (isThere(assets)) break;
        if (attempt === 3) throw new Error(`${name} could not be uploaded to the release ${ENGINE_RELEASE}`);
        if (attempt === 2) assets.forEach(deleteAsset);
      }
    }
  } finally {
    rmSync(temporary, { recursive: true, force: true });
  }
  console.log(`${name} is in the release ${ENGINE_RELEASE}`);
  const ofMain = mainArchive(root);
  if (ofMain === undefined) console.log('main has no web/deploy/engine.mjs yet: no old archive is deleted');
  else archivesToPrune(listAssets(release), [ofMain, name]).forEach(deleteAsset);
  return name;
}

/**
 * Starts the Web workflow on dev when the release has no archive of the engine of HEAD, dev's newest commit, and no run
 * of that commit is under way. A push to dev leaves the archive, but GitHub starts no run for a merge that Auto-merge made.
 */
export function requestEngine(root) {
  const name = archiveName(engineKey(root));
  const head = git(root, 'rev-parse', 'HEAD').trim();
  // The runs before the files: a run that ends between the two questions has left its archive by the second one.
  const runs = JSON.parse(
    gh('run', 'list', '--repo', ENGINE_REPOSITORY, '--workflow', 'web.yml', '--branch', 'dev', '--limit', '100', '--json', 'conclusion,event,headSha,status,url'),
  ).filter(({ event, headSha }) => headSha === head && (event === 'push' || event === 'workflow_dispatch'));
  if (listAssets(releaseId()).some((asset) => asset.name === name && asset.state === 'uploaded')) {
    console.log(`${name} is in the release ${ENGINE_RELEASE} already`);
    return;
  }
  // A run of an older commit does not count: its engine may be another one.
  const underWay = runs.find(({ status }) => status !== 'completed');
  if (underWay) {
    console.log(`${name} is missing; the Web workflow is under way on dev (${head.slice(0, 9)}): ${underWay.url}`);
    return;
  }
  // A run that passed without leaving the archive did not make one: started by hand without the input, or skipped by the
  // job `changes`.
  const failed = runs.find(({ conclusion }) => conclusion !== 'success');
  if (failed) {
    throw new Error(
      `The Web workflow ended '${failed.conclusion}' on dev (${head.slice(0, 9)}) and left no ${name} in the release ${ENGINE_RELEASE}: ${failed.url}\n` +
        'It is not started again. Re-run its failed jobs, or run it by hand on dev with the input engine_archive.',
    );
  }
  gh('workflow', 'run', 'web.yml', '--repo', ENGINE_REPOSITORY, '--ref', 'dev', '-f', 'engine_archive=true');
  console.log(`${name} is missing: started the Web workflow on dev (${head.slice(0, 9)})`);
}

/** The archive's bytes. Tries again after an error of the network or the server, but not when the archive does not exist. */
async function download(url, wait) {
  for (let attempt = 1; ; attempt += 1) {
    let problem;
    try {
      const response = await fetch(url, { signal: AbortSignal.timeout(120_000) });
      if (response.ok) return Buffer.from(await response.arrayBuffer());
      problem = `HTTP ${response.status}`;
    } catch (error) {
      problem = error.cause?.message ?? error.message;
    }
    if (problem === 'HTTP 404') {
      throw new Error(
        `The search engine of this commit is not built yet (${url} gives HTTP 404).\n` +
          `GitHub's Web workflow builds it after a push to dev or main: ${WEB_WORKFLOW}\n` +
          'For another branch, run that workflow by hand with the input engine_archive.\n' +
          'When its job engine-archive has passed, press "Retry build" in Cloudflare.',
      );
    }
    if (attempt === 4) throw new Error(`${url} could not be downloaded (${problem}). Is GitHub down (https://www.githubstatus.com)? Press "Retry build" in Cloudflare later.`);
    console.error(`download ${attempt} of ${url}: ${problem}; trying again`);
    await sleep(attempt * wait);
  }
}

/** Downloads the engine of HEAD into a new temporary directory, which the caller deletes. Returns it with the engine's record. */
export async function fetchEngine(root, { wait = 3_000 } = {}) {
  const name = archiveName(engineKey(root));
  const url = `https://github.com/${ENGINE_REPOSITORY}/releases/download/${ENGINE_RELEASE}/${name}`;
  const bytes = await download(url, wait);
  const dir = mkdtempSync(join(tmpdir(), 'losat-engine-'));
  try {
    const archive = join(dir, name);
    writeFileSync(archive, bytes);
    execFileSync('tar', ['-xzf', archive, '-C', dir, ...ENGINE_FILES], { stdio: ['ignore', 'inherit', 'inherit'] });
    rmSync(archive);
    return { dir, record: checkEngineFiles(dir) };
  } catch (error) {
    rmSync(dir, { recursive: true, force: true });
    throw new Error(
      `The engine archive ${url} is damaged (${error.message}).\n` +
        `Retry the build. If that does not help, delete ${name} from the release ${ENGINE_RELEASE}, run the Web workflow by hand with the input\n` +
        `engine_archive (${WEB_WORKFLOW}), and press "Retry build" in Cloudflare.`,
    );
  }
}

async function main([command, ...args]) {
  const root = git(process.cwd(), 'rev-parse', '--show-toplevel').trim();
  if (command === 'key' && args.length <= 1) {
    console.log(engineKey(root, args[0]));
  } else if (command === 'check-sources') {
    // The key first: a listed source that is gone has to fail in the pull request that removes it.
    const key = engineKey(root);
    console.log(`the engine's key ${key} covers the ${checkSources(root, args)} files of the repository that Cargo read`);
  } else if (command === 'publish' && args.length === 1) {
    await publishEngine(root, resolve(args[0]));
  } else if (command === 'request' && args.length === 0) {
    requestEngine(root);
  } else {
    throw new Error('usage: node web/deploy/engine.mjs key [commit] | check-sources <dep-info>... | publish <reactors dir> | request');
  }
}

if (process.argv[1] && import.meta.url === pathToFileURL(realpathSync(process.argv[1])).href) {
  try {
    await main(process.argv.slice(2));
  } catch (error) {
    console.error(error.message);
    process.exitCode = 1;
  }
}
