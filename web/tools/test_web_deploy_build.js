'use strict';
// Tests of what Cloudflare Workers Builds runs, and of the engine archives that it downloads:
//   - web/deploy/engine.mjs
//   - web/deploy/build.mjs
//   - web/deploy/deploy.mjs
//   - the jobs `engine-archive` and `site-from-archive` of .github/workflows/web.yml
//   - the job `engine` of .github/workflows/dev-head.yml
//
// The scripts run unchanged, in a small repository of their own with stand-ins for `gh`, `npm`, `cf` and the check
// tools. Nothing here needs the network, credentials or an installed package.
//
// Run with: node --test web/tools/test_web_deploy_build.js

const assert = require('node:assert/strict');
const { execFileSync, spawnSync } = require('node:child_process');
const { createHash } = require('node:crypto');
const { appendFileSync, copyFileSync, existsSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, realpathSync, rmSync, statSync, symlinkSync, writeFileSync } = require('node:fs');
const { isBuiltin } = require('node:module');
const { tmpdir } = require('node:os');
const { delimiter, dirname, join, matchesGlob, resolve } = require('node:path');
const test = require('node:test');
const { pathToFileURL } = require('node:url');
const { gunzipSync } = require('node:zlib');

const REPO_ROOT = resolve(__dirname, '..', '..');
const DEPLOY = join(REPO_ROOT, 'web', 'deploy');
const WORKFLOWS = join(REPO_ROOT, '.github', 'workflows');
const enginePromise = import('../deploy/engine.mjs');

const sha256 = (bytes) => createHash('sha256').update(bytes).digest('hex');

/** A temporary directory of the test `t`. */
function temporary(t) {
  const dir = realpathSync(mkdtempSync(join(tmpdir(), 'losat-web-build-test-')));
  t.after(() => rmSync(dir, { recursive: true, force: true }));
  return dir;
}

function write(root, path, text) {
  mkdirSync(dirname(join(root, path)), { recursive: true });
  writeFileSync(join(root, path), text);
}

const GIT_ENV = {
  GIT_AUTHOR_NAME: 'test', GIT_AUTHOR_EMAIL: 'test@example.org', GIT_COMMITTER_NAME: 'test', GIT_COMMITTER_EMAIL: 'test@example.org',
  GIT_CONFIG_GLOBAL: '/dev/null', GIT_CONFIG_SYSTEM: '/dev/null',
};
const git = (root, ...args) => execFileSync('git', ['-C', root, ...args], { encoding: 'utf8', env: { ...process.env, ...GIT_ENV } }).trim();

function commit(root) {
  git(root, 'add', '-A');
  git(root, 'commit', '-q', '--allow-empty', '-m', 'test');
}

/** A repository with a file for each engine source, one other file, and the deploy scripts. */
async function repository(t) {
  const { ENGINE_SOURCES } = await enginePromise;
  const root = join(temporary(t), 'checkout');
  for (const source of ENGINE_SOURCES) write(root, /\.\w+$/.test(source) && !source.endsWith('.cargo') ? source : `${source}/file.rs`, source);
  write(root, 'docs/readme.md', 'not a source of the engine');
  for (const name of readdirSync(DEPLOY)) if (/\.(mjs|ts)$/.test(name)) write(root, `web/deploy/${name}`, readFileSync(join(DEPLOY, name)));
  git(dirname(root), 'init', '-q', '-b', 'main', root);
  commit(root);
  return root;
}

/** An engine as build_reactors.py leaves it. */
function engineDir(t, serial = 'serial module') {
  const dir = temporary(t);
  const record = { artifacts: {} };
  for (const [kind, bytes] of [['serial', serial], ['threads', 'threaded module']]) {
    writeFileSync(join(dir, `losat-web-${kind}.wasm`), bytes);
    record.artifacts[kind] = {
      sha256: sha256(bytes), checkout: '/home/runner/work/LOSAT/LOSAT', cargo_home: '/home/runner/.cargo',
      argv: ['cargo', 'build', '--target-dir', `/home/runner/work/_temp/adapter-target/${kind}`],
    };
  }
  writeFileSync(join(dir, 'artifacts.json'), JSON.stringify(record));
  return dir;
}

/** Sets variables of the environment for the rest of the test. */
function setEnv(t, values) {
  const saved = Object.fromEntries(Object.keys(values).map((name) => [name, process.env[name]]));
  Object.assign(process.env, values);
  t.after(() => {
    for (const [name, value] of Object.entries(saved)) {
      if (value === undefined) delete process.env[name];
      else process.env[name] = value;
    }
  });
}

/** Writes an executable Node script `name` into `dir`. */
function command(dir, name, source) {
  mkdirSync(dir, { recursive: true });
  writeFileSync(join(dir, name), `#!${process.execPath}\n${source}`, { mode: 0o755 });
}

const callsIn = (file) => (existsSync(file) ? readFileSync(file, 'utf8').trim().split('\n').map((line) => JSON.parse(line)) : []);

/** Replaces `fetch` of this process for the rest of the test by one that gives `answers` in turn. Returns the URLs asked for. */
function answerFetch(t, answers) {
  const urls = [];
  t.mock.method(globalThis, 'fetch', async (url) => {
    urls.push(String(url));
    const answer = answers[Math.min(urls.length, answers.length) - 1];
    if (answer instanceof Error) throw answer;
    return typeof answer === 'number' ? new Response('', { status: answer }) : new Response(answer);
  });
  return urls;
}

// ---- the key

test('the key changes with each engine source of a commit, and with nothing else', async (t) => {
  const { engineKey, archiveName, ENGINE_SOURCES } = await enginePromise;
  const root = await repository(t);
  const first = engineKey(root);
  assert.match(first, /^[0-9a-f]{64}$/);
  assert.equal(archiveName(first), `engine-${first.slice(0, 32)}.tar.gz`);
  const lines = ENGINE_SOURCES.map((path) => `${path} ${git(root, 'rev-parse', `HEAD:${path}`)}\n`);
  assert.equal(first, sha256(lines.join('')), 'SHA-256 over "<path> <git object id>" lines');

  write(root, 'docs/readme.md', 'changed');
  commit(root);
  assert.equal(engineKey(root), first, 'another file');
  write(root, 'LOSAT/src/file.rs', 'changed, not committed');
  write(root, 'LOSAT/src/new.rs', 'not committed');
  git(root, 'add', 'LOSAT/src/new.rs');
  assert.equal(engineKey(root), first, 'the working tree and the index');
  git(root, 'reset', '-q', '--hard');

  const keys = new Set([first]);
  for (const source of ENGINE_SOURCES) {
    const file = git(root, 'ls-files', source).split('\n')[0];
    appendFileSync(join(root, file), 'x');
    commit(root);
    keys.add(engineKey(root));
  }
  assert.equal(keys.size, 1 + ENGINE_SOURCES.length, 'each source');
  const command = spawnSync(process.execPath, [join(root, 'web/deploy/engine.mjs'), 'key', `HEAD~${ENGINE_SOURCES.length}`], { cwd: join(root, 'docs'), encoding: 'utf8' });
  assert.equal(command.stdout, `${first}\n`, 'the command, for another commit, in a subdirectory');
});

test('a commit without one of the engine sources has no key', async (t) => {
  const { engineKey } = await enginePromise;
  const root = await repository(t);
  git(root, 'rm', '-q', 'LOSAT/build.rs');
  commit(root);
  assert.throws(() => engineKey(root), /LOSAT\/build\.rs is not in commit/);
  assert.match(engineKey(root, 'HEAD~1'), /^[0-9a-f]{64}$/);
});

// check-sources finds a source that is missing in the list, but not Cargo's own files and what build_reactors.py takes
// from the engine: Cargo does not name them.
test('the key has the engine, the adapter, the toolchain, Cargo\'s files and the tool that writes the record, and this commit has them all', async () => {
  const { engineKey, ENGINE_SOURCES } = await enginePromise;
  assert.deepEqual(ENGINE_SOURCES, [
    'LOSAT/.cargo', 'LOSAT/Cargo.lock', 'LOSAT/Cargo.toml', 'LOSAT/build', 'LOSAT/build.rs', 'LOSAT/src', 'LOSAT/tests/wasi_artifact.js',
    'rust-toolchain.toml', 'web/adapter',
  ]);
  assert.match(engineKey(REPO_ROOT), /^[0-9a-f]{64}$/);

  const builder = readFileSync(join(REPO_ROOT, 'web/adapter/tools/build_reactors.py'), 'utf8');
  const taken = [...builder.matchAll(/\bENGINE \/ "(.+?)"/g)].map(([, path]) => `LOSAT/${path}`);
  assert.ok(taken.includes('LOSAT/tests/wasi_artifact.js'), taken.join(' '));
  assert.deepEqual(taken.filter((path) => !ENGINE_SOURCES.includes(path)), []);
  const tool = readFileSync(join(REPO_ROOT, 'LOSAT/tests/wasi_artifact.js'), 'utf8');
  const required = [...tool.matchAll(/\b(?:require|import)\((.*?)\)/g)].map(([, name]) => name.replaceAll(/["']/g, ''));
  assert.ok(required.length > 0);
  assert.deepEqual(required.filter((name) => !isBuiltin(name)), [], 'the tool reads no other file of the repository');
});

// ---- check-sources

test('check-sources accepts what lies in the key and what the build script generated, and names any other file', async (t) => {
  const { checkSources } = await enginePromise;
  const parent = temporary(t);
  const root = join(parent, 'with space');
  for (const path of ['LOSAT/src/lib.rs', 'web/adapter/src/lib.rs', 'docs/table.txt', 'LOSAT/src-other/a.rs']) write(root, path, '');
  const target = join(parent, 'target dir/wasm32-wasip1/release');
  const depInfo = join(parent, 'losat_web_adapter.d');
  const names = (files, output = `${target}/losat_web_adapter.wasm`) => {
    const escaped = files.map((file) => file.replaceAll(' ', '\\ '));
    writeFileSync(depInfo, `${output.replaceAll(' ', '\\ ')}: ${escaped.join(' ')}\n`);
    return [depInfo];
  };
  const good = [`${root}/LOSAT/build.rs`, `${root}/LOSAT/src/lib.rs`, `${root}/web/adapter/src/lib.rs`];
  const generated = `${target}/build/losat-0123456789abcdef/out/ncbi_args.rs`;

  assert.equal(checkSources(root, names([...good, generated])), 3);
  assert.equal(checkSources(root, names([...good, `${root}/web/adapter/../../LOSAT/src/lib.rs`])), 3);
  for (const outside of [`${root}/docs/table.txt`, `${root}/LOSAT/src/../../docs/table.txt`, `${root}/LOSAT/src-other/a.rs`, `${root}/LOSAT/build.rs.bak`, `${target}/other/a.rs`, `${root}/docs/build/a.rs`, '/etc/hosts']) {
    assert.throws(() => checkSources(root, names([...good, outside])), (error) => {
      assert.match(error.message, /its key does not cover:/);
      assert.ok(error.message.includes(`\n  ${resolve(outside)}\n`), error.message);
      return true;
    });
  }
  symlinkSync('../../docs/table.txt', join(root, 'LOSAT/src/table.txt'));
  assert.throws(() => checkSources(root, names([...good, `${root}/LOSAT/src/table.txt`])), /does not cover/, 'a link to a file outside');
  // One bad file among two dep-info files is enough.
  const [clean] = names(good);
  const second = join(parent, 'second.d');
  copyFileSync(clean, second);
  names([...good, '/etc/hosts']);
  assert.throws(() => checkSources(root, [second, depInfo]), /does not cover/);
  assert.throws(() => checkSources(root, [depInfo, second]), /does not cover/);
});

test('check-sources fails when HEAD lacks a source of the list, which Cargo may never have read', async (t) => {
  const { engineKey } = await enginePromise;
  const root = await repository(t);
  const depInfo = join(temporary(t), 'losat_web_adapter.d');
  writeFileSync(depInfo, `/t/losat_web_adapter.wasm: ${root}/LOSAT/src/file.rs ${root}/web/adapter/file.rs\n`);
  const check = () => spawnSync(process.execPath, [join(root, 'web/deploy/engine.mjs'), 'check-sources', depInfo], { cwd: root, encoding: 'utf8' });
  const whole = check();
  assert.equal(whole.status, 0, whole.stderr);
  assert.equal(whole.stdout, `the engine's key ${engineKey(root)} covers the 2 files of the repository that Cargo read\n`);
  git(root, 'mv', 'LOSAT/tests/wasi_artifact.js', 'LOSAT/tests/artifact.js');
  commit(root);
  const gone = check();
  assert.equal(gone.status, 1);
  assert.match(gone.stderr, /^LOSAT\/tests\/wasi_artifact\.js is not in commit /);
});

test('check-sources never passes for want of something to check', async (t) => {
  const { checkSources } = await enginePromise;
  const root = temporary(t);
  const depInfo = join(root, 'a.d');
  const checks = (text) => () => {
    writeFileSync(depInfo, text);
    checkSources(root, [depInfo]);
  };
  assert.throws(() => checkSources(root, []), /give the dep-info files/);
  assert.throws(() => checkSources(root, [join(root, 'none.d')]), /ENOENT/);
  assert.throws(checks(''), /names no file of LOSAT\/src/);
  assert.throws(checks('/t/a.wasm:\n'), /names no file of LOSAT\/src/);
  assert.throws(checks(`/t/a.wasm: ${root}/web/adapter/src/lib.rs\n`), /names no file of LOSAT\/src/);
  assert.throws(checks(`/t/a.wasm: ${root}/LOSAT/src/lib.rs\n`), /names no file of web\/adapter/);
  assert.throws(checks('/another/LOSAT/src/lib.rs /another/web/adapter/src/lib.rs\n'), /not a rule/);
  assert.throws(checks('/t/a.wasm: /another/LOSAT/src/lib.rs /another/web/adapter/src/lib.rs\n'), /not the dep-info of this checkout/);
});

// ---- publish

/**
 * A stand-in for `gh` with the release's files in `<dir>/state.json` and its calls in `<dir>/calls`. `errors` gives what
 * GitHub answers in place of deleting the file with an id, of telling of the release (`release`) or of starting a
 * workflow (`start`); `runs` are the runs of the Web workflow on dev, the newest first.
 */
function standInGh(t, { assets = [], release = true, uploads = [], errors = {}, runs = [] } = {}) {
  const dir = temporary(t);
  writeFileSync(join(dir, 'state.json'), JSON.stringify({ assets, uploads, release, errors, runs }));
  command(join(dir, 'bin'), 'gh', `
    const fs = require('node:fs');
    const path = require('node:path');
    const dir = ${JSON.stringify(dir)};
    const args = process.argv.slice(2);
    const state = JSON.parse(fs.readFileSync(dir + '/state.json', 'utf8'));
    const save = () => fs.writeFileSync(dir + '/state.json', JSON.stringify(state));
    const fail = (text) => { process.stderr.write(text + '\\n'); process.exit(1); };
    fs.appendFileSync(dir + '/calls', JSON.stringify(args) + '\\n');
    const add = (name, state_) => state.assets.push({ id: 1e6 + state.assets.length, name, state: state_, created_at: '2027-01-01T00:00:00Z' });
    if (args[0] === 'release' && args[1] === 'upload') {
      const name = path.basename(args[3]);
      // What this upload does: 'ok' (also when none is told), 'fail', 'leftover' (fails and leaves a part), 'other' (another run uploaded it).
      const how = state.assets.some((asset) => asset.name === name) ? 'exists' : state.uploads.shift() ?? 'ok';
      if (how === 'ok') { add(name, 'uploaded'); fs.copyFileSync(args[3], dir + '/' + name); }
      if (how === 'leftover') add(name, 'starter');
      if (how === 'other') add(name, 'uploaded');
      save();
      if (how !== 'ok') fail('upload failed: ' + how);
    } else if (args.includes('DELETE')) {
      const id = Number(args.at(-1).split('/').at(-1));
      if (state.errors[id]) fail(state.errors[id]);
      if (!state.assets.some((asset) => asset.id === id)) fail('unexpected: no file ' + id);
      state.assets = state.assets.filter((asset) => asset.id !== id);
      save();
    } else if (args.at(-1) === 'repos/satoshikawato/LOSAT/releases/tags/web-engine') {
      if (state.errors.release) fail(state.errors.release);
      if (!state.release) fail('gh: Not Found (HTTP 404)');
      process.stdout.write('{"id":7}');
    } else if (args.join(' ') === 'api --paginate --slurp repos/satoshikawato/LOSAT/releases/7/assets?per_page=100') {
      const pages = [];
      for (let at = 0; at === 0 || at < state.assets.length; at += 100) pages.push(state.assets.slice(at, at + 100));
      process.stdout.write(JSON.stringify(pages));
    } else if (args.join(' ').startsWith('run list --repo satoshikawato/LOSAT --workflow web.yml --branch dev ')) {
      const option = (flag) => args[args.indexOf(flag) + 1];
      const fields = option('--json').split(',');
      process.stdout.write(JSON.stringify(state.runs.slice(0, Number(args.includes('--limit') ? option('--limit') : 20)).map((run) => Object.fromEntries(fields.map((field) => [field, run[field]])))));
    } else if (args[0] === 'workflow' && args[1] === 'run') {
      if (state.errors.start) fail(state.errors.start);
    } else fail('unexpected: gh ' + args.join(' '));
  `);
  setEnv(t, { PATH: join(dir, 'bin') + delimiter + process.env.PATH });
  return {
    dir,
    assets: () => JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8')).assets,
    names: () => JSON.parse(readFileSync(join(dir, 'state.json'), 'utf8')).assets.map(({ name }) => name),
    calls: () => callsIn(join(dir, 'calls')),
  };
}

/** Makes `main` the main branch of the repository on GitHub, for the git commands of the test. */
function setMain(t, main) {
  setEnv(t, {
    ...GIT_ENV, GIT_CONFIG_COUNT: '1', GIT_CONFIG_KEY_0: `url.${pathToFileURL(main).href}.insteadOf`,
    GIT_CONFIG_VALUE_0: 'https://github.com/satoshikawato/LOSAT.git',
  });
}

function quiet(t) {
  const lines = [];
  for (const name of ['log', 'error']) t.mock.method(console, name, (line) => lines.push(line));
  return lines;
}

const archive = (number) => ({
  id: number, name: `engine-${String(number).padStart(32, '0')}.tar.gz`, state: 'uploaded',
  created_at: new Date(Date.UTC(2026, 0, 1) + number * 60_000).toISOString(),
});

/** So many archives stay: a release holds 1000 files at most. */
const KEPT = 500;
/** `count` archives, the oldest first. */
const manyArchives = (count) => Array.from({ length: count }, (_, number) => archive(number));

test('pruning keeps the newest 500 archives, those it is told to keep, and every other file', async () => {
  const { archivesToPrune } = await enginePromise;
  const all = manyArchives(KEPT + 5);
  const others = ['notes.txt', 'engine-0.tar.gz', `${archive(0).name}.sig`, `old-${archive(0).name}`].map((name, id) => ({ ...archive(0), id: 1000 + id, name }));
  const pruned = (assets, keep = []) => archivesToPrune(assets, keep).map(({ id }) => id).sort((a, b) => a - b);
  assert.deepEqual(pruned([...others, ...all]), [0, 1, 2, 3, 4]);
  assert.deepEqual(pruned([...all].reverse()), [0, 1, 2, 3, 4], 'the order of the list does not matter');
  assert.deepEqual(pruned([...others, ...all], [archive(1).name, archive(4).name, archive(50).name]), [0, 2, 3]);
  assert.deepEqual(pruned([...others, ...manyArchives(KEPT)]), []);
});

test('publish uploads the three files once, and says when the archive is there already', async (t) => {
  const { publishEngine, engineKey, archiveName, ENGINE_FILES } = await enginePromise;
  const root = await repository(t);
  const dir = engineDir(t);
  writeFileSync(join(dir, 'another.txt'), 'not for the archive');
  const release = standInGh(t);
  setMain(t, root);
  const said = quiet(t);
  const name = archiveName(engineKey(root));
  assert.equal(await publishEngine(root, dir), name);
  assert.deepEqual(release.names(), [name]);
  assert.deepEqual(execFileSync('tar', ['-tzf', join(release.dir, name)], { encoding: 'utf8' }).trim().split('\n').sort(), [...ENGINE_FILES].sort());
  assert.deepEqual(release.calls().filter(([first]) => first === 'release'), [['release', 'upload', 'web-engine', release.calls().find(([first]) => first === 'release')[3], '--repo', 'satoshikawato/LOSAT']]);

  assert.equal(await publishEngine(root, dir), name);
  assert.equal(release.calls().filter(([first]) => first === 'release').length, 1, 'one upload');
  assert.ok(said.includes(`${name} is in the release web-engine already`), said.join('\n'));
});

/** Name, user ID, group ID, user name and group name of each entry of a tar file. */
function tarOwners(bytes) {
  const entries = [];
  for (let at = 0; bytes[at] !== undefined && bytes[at] !== 0;) {
    const field = (start, length) => bytes.toString('latin1', at + start, at + start + length).replace(/\0[^]*$/, '');
    entries.push([field(0, 100), parseInt(field(108, 8), 8), parseInt(field(116, 8), 8), field(265, 32), field(297, 32)]);
    at += 512 + Math.ceil(parseInt(field(124, 12), 8) / 512) * 512;
  }
  return entries;
}

test('an archive names no user of the computer that packed it', async (t) => {
  const { ENGINE_FILES } = await enginePromise;
  assert.deepEqual(tarOwners(gunzipSync(await archiveOf(t, engineDir(t)))), ENGINE_FILES.map((name) => [name, 0, 0, '', '']));
});

test('publish prunes old archives but never the one of main, by the list of sources that main has', async (t) => {
  const { publishEngine, engineKey, archiveName } = await enginePromise;
  const main = await repository(t);
  // Main's engine.mjs has another list than this one: its archive has the name that main's gives.
  const script = join(main, 'web/deploy/engine.mjs');
  writeFileSync(script, readFileSync(script, 'utf8').replace("  'rust-toolchain.toml',\n", ''));
  commit(main);
  const ofMain = archiveName(execFileSync(process.execPath, [script, 'key'], { cwd: main, encoding: 'utf8' }).trim());
  assert.notEqual(ofMain, archiveName(engineKey(main)));
  const root = await repository(t);
  write(root, 'LOSAT/src/file.rs', 'a newer engine');
  commit(root);
  const old = manyArchives(KEPT + 3);
  old[1].name = ofMain;
  const notes = { ...archive(0), id: 999, name: 'notes.txt' };
  const release = standInGh(t, { assets: [notes, ...old] });
  setMain(t, main);
  quiet(t);
  const name = await publishEngine(root, engineDir(t));
  const left = release.names();
  assert.deepEqual([...old.map((asset) => asset.name), notes.name, name].filter((each) => !left.includes(each)), [0, 2, 3].map((number) => old[number].name));
});

test('publish does not mind an old archive that another run deleted first, but any other error', async (t) => {
  const { publishEngine } = await enginePromise;
  const root = await repository(t);
  setMain(t, root);
  quiet(t);
  const assets = manyArchives(KEPT + 1);
  const gone = standInGh(t, { assets, errors: { 0: 'gh: Not Found (HTTP 404)' } });
  await publishEngine(root, engineDir(t));
  assert.ok(!gone.names().includes(archive(1).name), 'the next one is still deleted');
  standInGh(t, { assets, errors: { 0: 'gh: Resource not accessible by integration (HTTP 403)' } });
  await assert.rejects(publishEngine(root, engineDir(t)), /not accessible by integration/);
});

test('publish deletes nothing while main has no engine.mjs, and leaves a full clone full', async (t) => {
  const { publishEngine } = await enginePromise;
  const main = await repository(t);
  git(main, 'rm', '-q', 'web/deploy/engine.mjs');
  commit(main);
  const root = await repository(t);
  const release = standInGh(t, { assets: manyArchives(KEPT + 3) });
  setMain(t, main);
  quiet(t);
  await publishEngine(root, engineDir(t));
  assert.equal(release.assets().length, KEPT + 4);
  assert.equal(git(root, 'rev-parse', '--is-shallow-repository'), 'false');

  const shallow = join(temporary(t), 'shallow');
  git(root, 'clone', '-q', '--depth=1', pathToFileURL(root).href, shallow);
  write(shallow, 'LOSAT/src/file.rs', 'another engine');
  commit(shallow);
  await publishEngine(shallow, engineDir(t));
  assert.equal(git(shallow, 'rev-list', '--count', 'FETCH_HEAD'), '1', 'a shallow clone gets one commit of main');
});

test('publish sees a failed upload through: another run, a left-over part, a release that takes nothing', async (t) => {
  const { publishEngine, engineKey, archiveName } = await enginePromise;
  const root = await repository(t);
  const dir = engineDir(t);
  setMain(t, root);
  quiet(t);
  const name = archiveName(engineKey(root));
  const uploadsOf = (release) => release.calls().filter(([first]) => first === 'release').length;

  const other = standInGh(t, { uploads: ['other'] });
  await publishEngine(root, dir, { wait: 0 });
  assert.equal(uploadsOf(other), 1, 'another run uploaded it');

  const part = standInGh(t, { uploads: ['leftover'] });
  await publishEngine(root, dir, { wait: 0 });
  assert.equal(uploadsOf(part), 3, 'the part is deleted after the second failure only');
  assert.deepEqual(part.assets().map(({ name: file, state }) => [file, state]), [[name, 'uploaded']]);

  const broken = standInGh(t, { uploads: ['fail', 'fail', 'fail', 'ok'] });
  await assert.rejects(publishEngine(root, dir, { wait: 0 }), /could not be uploaded to the release web-engine/);
  assert.equal(uploadsOf(broken), 3);
});

test('publish refuses a missing release and an engine that is not whole, before any upload', async (t) => {
  const { publishEngine } = await enginePromise;
  const root = await repository(t);
  setMain(t, root);
  quiet(t);
  const missing = standInGh(t, { release: false });
  await assert.rejects(publishEngine(root, engineDir(t)), /satoshikawato\/LOSAT has no release web-engine[^]*re-run the failed jobs[^]*gh release create web-engine --prerelease --latest=false /);
  const refused = standInGh(t, { errors: { release: 'gh: Bad credentials (HTTP 401)' } });
  await assert.rejects(publishEngine(root, engineDir(t)), /Bad credentials/);
  const release = standInGh(t);
  const changed = engineDir(t);
  appendFileSync(join(changed, 'losat-web-threads.wasm'), 'x');
  await assert.rejects(publishEngine(root, changed), /losat-web-threads\.wasm: its SHA-256 [0-9a-f]{64} is not the one in artifacts\.json/);
  const partial = engineDir(t);
  rmSync(join(partial, 'losat-web-serial.wasm'));
  await assert.rejects(publishEngine(root, partial), /the engine has no file losat-web-serial\.wasm/);
  for (const { calls } of [missing, refused, release]) assert.equal(calls().filter(([first]) => first === 'release').length, 0);
});

// ---- request

const STARTED = ['workflow', 'run', 'web.yml', '--repo', 'satoshikawato/LOSAT', '--ref', 'dev', '-f', 'engine_archive=true'];

test('request starts the Web workflow on dev when the archive of its head is missing and no run of that head is under way', async (t) => {
  const { archiveName, engineKey } = await enginePromise;
  const root = await repository(t);
  const name = archiveName(engineKey(root));
  const head = git(root, 'rev-parse', 'HEAD');
  const run = (event, headSha, status, number, conclusion = status === 'completed' ? 'success' : '') => ({ event, headSha, status, conclusion, url: `https://github.com/run/${number}` });
  const older = 'a'.repeat(40);
  const request = (state) => {
    const stand = standInGh(t, state);
    const { status, stdout, stderr } = spawnSync(process.execPath, [join(root, 'web/deploy/engine.mjs'), 'request'], { cwd: root, encoding: 'utf8' });
    return { status, stdout, stderr, calls: stand.calls(), started: stand.calls().filter(([first]) => first === 'workflow') };
  };
  const starts = (state, why) => {
    const { status, stdout, stderr, started } = request(state);
    assert.deepEqual([status, started], [0, [STARTED]], `${why}: ${stderr}`);
    assert.equal(stdout, `${name} is missing: started the Web workflow on dev (${head.slice(0, 9)})\n`);
  };
  starts({}, 'no run yet');
  starts({ assets: [archive(1)] }, 'the archive of another engine');
  starts({ assets: [{ ...archive(1), name, state: 'starter' }] }, 'an upload that is not complete');
  starts({ runs: [run('push', older, 'completed', 1, 'failure')] }, 'a run of an older commit has failed');
  starts({ runs: [run('push', older, 'queued', 1), run('workflow_dispatch', older, 'in_progress', 2)] }, 'a run of an older commit may bring another engine');
  starts({ runs: [run('workflow_dispatch', head, 'completed', 1)] }, 'a run by hand that was not asked for the archive has passed');
  starts({ runs: [run('pull_request', head, 'completed', 1, 'failure'), run('pull_request', head, 'in_progress', 2)] }, 'a run of a pull request makes no archive');

  const there = request({ assets: [archive(1), { ...archive(2), name }], runs: [run('push', head, 'completed', 1), run('push', older, 'queued', 2)] });
  assert.deepEqual([there.status, there.stdout, there.started], [0, `${name} is in the release web-engine already\n`, []]);
  const kinds = there.calls.map(([first, second]) => (first === 'run' ? 'runs' : second === '--paginate' ? 'files' : 'release'));
  assert.deepEqual(kinds, ['runs', 'release', 'files'], 'a run that ends in between has left its archive');

  const pullRequests = Array.from({ length: 60 }, (_, number) => run('pull_request', older, 'completed', 100 + number));
  for (const [event, status] of [['push', 'in_progress'], ['workflow_dispatch', 'queued'], ['push', 'waiting']]) {
    const { status: code, stdout, started } = request({ runs: [...pullRequests, run('push', head, 'completed', 1, 'failure'), run(event, head, status, 2)] });
    assert.deepEqual([code, stdout, started], [0, `${name} is missing; the Web workflow is under way on dev (${head.slice(0, 9)}): https://github.com/run/2\n`, []]);
  }
});

test('request fails, and starts nothing, when a run of the head failed or GitHub does not answer', async (t) => {
  const { requestEngine, archiveName, engineKey } = await enginePromise;
  const root = await repository(t);
  const head = git(root, 'rev-parse', 'HEAD');
  const quietly = (state, error) => {
    const stand = standInGh(t, state);
    assert.throws(() => requestEngine(root), error);
    return stand.calls().filter(([first]) => first === 'workflow');
  };
  quiet(t);
  for (const [event, conclusion] of [['push', 'failure'], ['workflow_dispatch', 'cancelled'], ['push', 'timed_out']]) {
    const run = (number, rest) => ({ event: 'push', headSha: head, status: 'completed', conclusion: 'success', url: `https://github.com/run/${number}`, ...rest });
    const runs = [run(1, { headSha: 'a'.repeat(40), conclusion: 'failure' }), run(3, { event: 'workflow_dispatch' }), run(2, { event, conclusion })];
    assert.deepEqual(quietly({ runs }, new RegExp(`ended '${conclusion}' on dev \\(${head.slice(0, 9)}\\) and left no ${archiveName(engineKey(root))} in the release web-engine: https://github\\.com/run/2\\n.*Re-run its failed jobs`)), []);
  }
  assert.deepEqual(quietly({ release: false }, /has no release web-engine/), []);
  assert.deepEqual(quietly({ errors: { release: 'gh: Server Error (HTTP 502)' } }, /HTTP 502/), []);
  assert.deepEqual(quietly({ errors: { start: 'HTTP 403: Resource not accessible' } }, /gh workflow run web\.yml: HTTP 403/), [STARTED]);
});

// ---- the download

/** The bytes of an archive that `publish` would upload. */
async function archiveOf(t, dir) {
  const { packEngine } = await enginePromise;
  const file = join(temporary(t), 'engine.tar.gz');
  packEngine(dir, file);
  return readFileSync(file);
}

test('fetchEngine downloads the archive of HEAD, and tries again after errors of the network and the server', async (t) => {
  const { fetchEngine, engineKey, archiveName, ENGINE_FILES } = await enginePromise;
  const root = await repository(t);
  const dir = engineDir(t);
  quiet(t);
  const urls = answerFetch(t, [new TypeError('fetch failed'), 503, await archiveOf(t, dir)]);
  const engine = await fetchEngine(root, { wait: 0 });
  t.after(() => rmSync(engine.dir, { recursive: true, force: true }));
  assert.deepEqual(urls, Array(3).fill(`https://github.com/satoshikawato/LOSAT/releases/download/web-engine/${archiveName(engineKey(root))}`));
  assert.deepEqual(readdirSync(engine.dir).sort(), [...ENGINE_FILES].sort());
  for (const name of ENGINE_FILES) assert.deepEqual(readFileSync(join(engine.dir, name)), readFileSync(join(dir, name)));
  assert.deepEqual(engine.record, JSON.parse(readFileSync(join(dir, 'artifacts.json'), 'utf8')));
});

test('fetchEngine ends with what to do: no archive, a server that stays down, a damaged archive, another module', async (t) => {
  const { fetchEngine } = await enginePromise;
  const root = await repository(t);
  quiet(t);
  const good = await archiveOf(t, engineDir(t));
  const wrong = engineDir(t);
  writeFileSync(join(wrong, 'losat-web-serial.wasm'), 'another module');
  const wrongArchive = join(temporary(t), 'wrong.tar.gz');
  execFileSync('tar', ['-czf', wrongArchive, '-C', wrong, ...readdirSync(wrong)]);
  const cases = [
    [404, 1, /not built yet[^]*Web workflow[^]*engine_archive[^]*Retry build/],
    [503, 4, /could not be downloaded \(HTTP 503\)/],
    [new TypeError('fetch failed'), 4, /could not be downloaded \(fetch failed\)/],
    [good.subarray(0, good.length - 40), 1, /is damaged[^]*Retry the build/],
    ['<html>not an archive</html>', 1, /is damaged/],
    [readFileSync(wrongArchive), 1, /is damaged \(losat-web-serial\.wasm: its SHA-256/],
  ];
  const own = temporary(t);
  setEnv(t, { TMPDIR: own });
  for (const [answer, asked, message] of cases) {
    const urls = answerFetch(t, [answer]);
    await assert.rejects(fetchEngine(root, { wait: 0 }), message);
    assert.equal(urls.length, asked, String(message));
    t.mock.restoreAll();
    quiet(t);
  }
  assert.deepEqual(readdirSync(own), [], 'nothing is left');
});

// ---- build.mjs and deploy.mjs

/** What the stand-ins have in common: each notes its call, and fails if FAIL names it. */
const NOTE = (name, extra = '{}') => `
  const fs = require('node:fs');
  const args = process.argv.slice(2);
  const name = ${name};
  fs.appendFileSync(process.env.CALLS, JSON.stringify({ name, args, cwd: process.cwd(), ...${extra} }) + '\\n');
  const fails = process.env.FAIL === name;
`;

/**
 * A checkout with stand-ins for all that build.mjs and deploy.mjs start. `run` gives the exit status, the output and the
 * calls. `github` is the repository on GitHub: its main is the commit of the checkout, until PUSH_DURING names a step
 * of deploy.mjs during which another commit comes.
 */
async function checkout(t) {
  const root = await repository(t);
  const github = join(temporary(t), 'github');
  git(root, 'clone', '-q', root, github);
  setMain(t, github);
  const dir = temporary(t);
  const calls = join(dir, 'calls');
  const dist = join(root, 'web/app/dist');
  write(dist, 'index.html', 'the site');
  command(join(dir, 'bin'), 'npm', `${NOTE("args.slice(0, 2).join(' ')", `{
    reactors: process.env.LOSAT_WEB_REACTORS, analytics: process.env.LOSAT_WEB_GA_MEASUREMENT_ID,
    engine: fs.existsSync(process.env.LOSAT_WEB_REACTORS ?? '') ? fs.readdirSync(process.env.LOSAT_WEB_REACTORS).sort() : undefined,
  }`)}
    if (name === 'run build') { fs.mkdirSync('app/dist', { recursive: true }); fs.writeFileSync('app/dist/index.html', 'new'); }
    process.exit(fails ? 1 : 0);`);
  command(join(root, 'web/deploy/node_modules/.bin'), 'cf', `${NOTE("args[0] === 'deploy' ? 'production' : 'preview'", `{
    telemetry: process.env.CF_SEND_TELEMETRY,
    isPreview: JSON.parse(fs.readFileSync('.cloudflare/output/v1/config.json', 'utf8')).buildContext.isPreview,
    worker: fs.readdirSync('.cloudflare/output/v1/workers/default').sort(),
    page: fs.readFileSync('.cloudflare/output/v1/workers/default/assets/index.html', 'utf8'),
  }`)}
    process.stdout.write(name === 'preview' ? '{"preview":"url"}' : 'progress');
    if (process.env.PUSH_DURING === name) {
      require('node:child_process').execFileSync('git', ['-C', ${JSON.stringify(github)}, 'commit', '-q', '--allow-empty', '-m', 'a push']);
    }
    process.exit(fails ? 1 : 0);`);
  for (const tool of ['check_web_dist.mjs', 'check_deploy_headers.mjs']) {
    write(root, `web/tools/${tool}`, `import { createRequire } from 'node:module';
      const require = createRequire(import.meta.url);
      ${NOTE(`args.includes('--cf-json') ? 'check preview' : args.includes('--url') ? 'check production' : 'check dist'`, `{
        json: args.includes('--cf-json') ? fs.readFileSync(args[args.indexOf('--cf-json') + 1], 'utf8') : undefined,
      }`)}
      process.exit(fails ? 1 : 0);`);
  }
  // The scripts' fetch: the archive in the file, or 404 without one. Their waits before another try take no time.
  const engine = join(dir, 'engine.tar.gz');
  write(dir, 'fetch.mjs', `import { existsSync, readFileSync } from 'node:fs';
    import { syncBuiltinESMExports } from 'node:module';
    import timers from 'node:timers/promises';
    timers.setTimeout = async () => {};
    syncBuiltinESMExports();
    globalThis.fetch = async () => existsSync(${JSON.stringify(engine)}) ? new Response(readFileSync(${JSON.stringify(engine)})) : new Response('', { status: 404 });`);
  writeFileSync(engine, await archiveOf(t, engineDir(t)));
  const tmp = join(dir, 'tmp');
  mkdirSync(tmp);
  const run = (script, env = {}) => {
    rmSync(calls, { force: true });
    const { WORKERS_CI_BRANCH, LOSAT_WEB_GA_MEASUREMENT_ID, ...rest } = process.env;
    const { status, stdout, stderr } = spawnSync(process.execPath, [join(root, 'web/deploy', script)], {
      cwd: dir, encoding: 'utf8',
      env: { ...rest, CALLS: calls, TMPDIR: tmp, NODE_OPTIONS: `--import=${pathToFileURL(join(dir, 'fetch.mjs')).href}`, PATH: join(dir, 'bin') + delimiter + process.env.PATH, ...env },
    });
    assert.deepEqual(readdirSync(tmp), [], 'no temporary directory is left');
    return { status, output: stdout + stderr, calls: callsIn(calls) };
  };
  return { root, github, dist, engine, run };
}

const names = (calls) => calls.map(({ name }) => name);
/** The values of a flag among the arguments of a call. */
const valuesOf = (args, flag) => args.flatMap((arg, at) => (args[at - 1] === flag ? [arg] : []));

test('build.mjs installs, builds with the engine of the commit, and checks the site for the paths of both computers', async (t) => {
  const { ENGINE_FILES } = await enginePromise;
  const { root, dist, run } = await checkout(t);
  write(dist, 'old.html', 'of another build');
  const { status, output, calls } = run('build.mjs', { LOSAT_WEB_REACTORS: '/another/engine' });
  assert.equal(status, 0, output);
  assert.deepEqual(calls.map(({ name, args }) => (name === 'check dist' ? name : args.join(' '))), ['ci', 'run build -w losat-web', 'check dist']);
  const [install, build, check] = calls;
  for (const { cwd } of [install, build]) assert.equal(cwd, join(root, 'web'));
  assert.deepEqual(build.engine, [...ENGINE_FILES].sort());
  assert.deepEqual(valuesOf(check.args, '--dist'), [dist]);
  assert.deepEqual(valuesOf(check.args, '--headers'), [join(root, 'web/app/public/_headers')]);
  assert.deepEqual(valuesOf(check.args, '--forbid-path'), [
    root, require('node:os').homedir(), build.reactors, '/home/runner/work/LOSAT/LOSAT', '/home/runner/.cargo',
    '/home/runner/work/_temp/adapter-target/serial', '/home/runner/work/_temp/adapter-target/threads',
  ]);
  assert.deepEqual(readdirSync(dist), ['index.html'], 'nothing of the old dist');
});

test('build.mjs gives the measurement ID of site.ts to the build of main alone', async (t) => {
  const { SITE } = await import('../deploy/site.ts');
  const { run } = await checkout(t);
  const given = (env) => run('build.mjs', env).calls.find(({ name }) => name === 'run build').analytics;
  const stale = { LOSAT_WEB_GA_MEASUREMENT_ID: 'G-STALE00000' };
  assert.equal(given({ WORKERS_CI_BRANCH: 'main' }), SITE.analyticsId);
  assert.equal(given({ WORKERS_CI_BRANCH: 'main', ...stale }), SITE.analyticsId);
  for (const env of [{}, { WORKERS_CI_BRANCH: 'dev' }, { WORKERS_CI_BRANCH: 'maintenance' }]) assert.equal(given({ ...env, ...stale }), undefined, JSON.stringify(env));
});

test('build.mjs leaves no dist after a failure of any step', async (t) => {
  const { dist, engine, run } = await checkout(t);
  const failure = (message, called, env) => {
    write(dist, 'index.html', 'of another build');
    const { status, output, calls } = run('build.mjs', env);
    assert.notEqual(status, 0);
    assert.match(output, message);
    assert.deepEqual(names(calls), called);
    assert.equal(existsSync(dist), false, String(message));
  };
  failure(/failed \(exit status 1\): npm ci/, ['ci'], { FAIL: 'ci' });
  failure(/failed \(exit status 1\): npm run build/, ['ci', 'run build'], { FAIL: 'run build' });
  failure(/failed \(exit status 1\): .*check_web_dist/, ['ci', 'run build', 'check dist'], { FAIL: 'check dist' });
  const good = readFileSync(engine);
  writeFileSync(engine, good.subarray(0, good.length - 40));
  failure(/is damaged/, []);
  rmSync(engine);
  failure(/not built yet[^]*Retry build/, []);
});

test('deploy.mjs: preview, check, production, check, and the first failure stops the rest', async (t) => {
  const { SITE } = await import('../deploy/site.ts');
  const { root, dist, run } = await checkout(t);
  const main = { WORKERS_CI_BRANCH: 'main' };
  const steps = ['preview', 'check preview', 'production', 'check production'];
  const { status, output, calls } = run('deploy.mjs', main);
  assert.equal(status, 0, output);
  assert.deepEqual(names(calls), steps);
  const [preview, checkPreview, production, checkProduction] = calls;
  assert.deepEqual(preview.args, ['previews', 'deploy', '--prebuilt', '--preview-name', 'check']);
  assert.deepEqual(production.args, ['deploy', '--prebuilt']);
  // What each publishes (output.mjs): `cf` refuses the output of the other kind.
  assert.deepEqual([preview.isPreview, production.isPreview], [true, false]);
  for (const { worker, page } of [preview, production]) assert.deepEqual([worker, page], [['assets', 'bundle', 'worker.config.json'], 'the site']);
  for (const { cwd, telemetry } of [preview, production]) assert.deepEqual([cwd, telemetry], [join(root, 'web/deploy'), 'false']);
  assert.equal(checkPreview.json, '{"preview":"url"}');
  assert.ok(checkPreview.args.includes('--expect-noindex'));
  assert.deepEqual(valuesOf(checkProduction.args, '--url'), [`https://${SITE.domain}`]);
  assert.ok(!checkProduction.args.includes('--expect-noindex'));
  for (const { args } of [checkPreview, checkProduction]) {
    assert.deepEqual([valuesOf(args, '--dist'), valuesOf(args, '--headers')], [[dist], [join(root, 'web/app/public/_headers')]]);
  }
  for (const [at, step] of steps.entries()) {
    const failed = run('deploy.mjs', { ...main, FAIL: step });
    assert.notEqual(failed.status, 0, step);
    assert.deepEqual(names(failed.calls), steps.slice(0, at + 1));
    assert.match(failed.output, [/Nothing was published at/, /Nothing was published at/, /See in .* whether .* has the new release/, /has the new release, but the check of it failed/][at]);
  }
  rmSync(join(root, 'web/deploy/node_modules'), { recursive: true });
  const withoutCf = run('deploy.mjs', main);
  assert.notEqual(withoutCf.status, 0, 'cf is not installed');
  assert.deepEqual(withoutCf.calls, []);
});

test('deploy.mjs publishes the branch main only', async (t) => {
  const { run } = await checkout(t);
  for (const env of [{}, { WORKERS_CI_BRANCH: '' }, { WORKERS_CI_BRANCH: 'dev' }, { WORKERS_CI_BRANCH: 'main2' }]) {
    const { status, output, calls } = run('deploy.mjs', env);
    assert.notEqual(status, 0);
    assert.match(output, /Only the branch main is published at https:\/\//);
    assert.deepEqual(calls, []);
  }
});

test('deploy.mjs publishes the newest commit of main only, and an older one is no failure', async (t) => {
  const { root, github, run } = await checkout(t);
  const main = { WORKERS_CI_BRANCH: 'main' };
  const commitOf = (repo) => git(repo, 'rev-parse', 'HEAD');
  const refused = (env, called) => {
    const { status, output, calls } = run('deploy.mjs', { ...main, ...env });
    assert.equal(status, 0, output);
    assert.deepEqual(names(calls), called);
    assert.ok(output.includes(`Nothing is published from this build of ${commitOf(root)}: main is at ${commitOf(github)}, and only that commit is published at https://`), output);
    assert.doesNotMatch(output, /is published and checked/);
  };
  refused({ PUSH_DURING: 'preview' }, ['preview', 'check preview']);
  refused({}, []);
  // The newer build's preview takes the place of this one, whose check then fails.
  git(root, 'pull', '-q', '--ff-only', github, 'main');
  refused({ PUSH_DURING: 'preview', FAIL: 'check preview' }, ['preview', 'check preview']);

  // A push that comes after the last look does not stop the publishing; the build of that push follows.
  git(root, 'pull', '-q', '--ff-only', github, 'main');
  const { status, output, calls } = run('deploy.mjs', { ...main, PUSH_DURING: 'production' });
  assert.equal(status, 0, output);
  assert.deepEqual(names(calls), ['preview', 'check preview', 'production', 'check production']);
});

test('deploy.mjs publishes nothing when GitHub does not tell the newest commit of main', async (t) => {
  const { github, run } = await checkout(t);
  const refused = (message) => {
    const { status, output, calls } = run('deploy.mjs', { WORKERS_CI_BRANCH: 'main' });
    assert.equal(status, 1);
    assert.deepEqual(calls, []);
    assert.match(output, message);
    assert.match(output, /Nothing was published at https:\/\//);
    assert.equal(output.match(/^\$ git ls-remote https:\/\/github\.com\/satoshikawato\/LOSAT\.git refs\/heads\/main$/gm).length, 4, 'asked four times');
  };
  // A branch and a tag whose names end like it are not main.
  git(github, 'branch', '-m', 'main', 'refs/heads/main');
  git(github, 'tag', 'refs/heads/main');
  refused(/which commit of main is the newest: it names no branch main/);
  rmSync(github, { recursive: true });
  refused(/which commit of main is the newest: failed \(exit status 128\): git ls-remote/);
});

// ---- .github/workflows/web.yml and dev-head.yml
// (web.yml's credentials and the pins of its actions: test_web_deploy_tools.js, for every job.)

const workflow = (file = 'web.yml') => readFileSync(join(WORKFLOWS, file), 'utf8');
/** The text of a job. */
const job = (name, file) => new RegExp(`^  ${name}:\\n(?:(?:    .*)?\\n)+`, 'm').exec(workflow(file))[0];

test('web.yml runs after a push that changes any engine source', async () => {
  const { ENGINE_SOURCES } = await enginePromise;
  const [, paths] = /^  push:\n    branches: \[main, dev\]\n    paths:\n((?:      - .*\n)+)/m.exec(workflow());
  const listed = [...paths.matchAll(/- '(.+)'/g)].map(([, path]) => path);
  const files = ENGINE_SOURCES.map((source) => (statSync(join(REPO_ROOT, source)).isDirectory() ? `${source}/dir/file` : source));
  assert.deepEqual(files.filter((file) => !listed.some((path) => matchesGlob(file, path))), []);
});

/** The scripts that a job runs. */
const scriptsOf = (text) => [...text.matchAll(/^ +(?:- )?run: (.*)$/gm)].map(([, script]) => script);
const conditionOf = (text) => /^    if: >-\n((?:      .*\n)+)/m.exec(text)[1];

test('web.yml publishes the engine of `reactors`, then builds the site from the release in a job that may not write', () => {
  const archives = job('engine-archive');
  assert.match(archives, /^    needs: \[reactors\]$/m);
  assert.deepEqual(scriptsOf(archives), ['node web/deploy/engine.mjs publish "$RUNNER_TEMP/reactors"'], 'no npm package runs here');
  assert.match(archives, /actions\/download-artifact@.*\n        with:\n          name: reactors\n          path: \$\{\{ runner\.temp \}\}\/reactors\n/);

  const site = job('site-from-archive');
  assert.match(site, /^    needs: \[engine-archive\]$/m);
  assert.equal(conditionOf(site), conditionOf(archives));
  assert.match(site, /^    permissions:\n      contents: read\n    steps:/m);
  assert.match(site, /persist-credentials: false/);
  assert.match(site, /^        working-directory: web\/deploy\n        run: npm run build$/m);
  assert.deepEqual(scriptsOf(site), ['npm run build']);
  assert.doesNotMatch(site, /\$\{\{|download-artifact/, 'no token, and the engine comes from the release');
});

test('web.yml gives the right to write to engine-archive alone, and never in a pull request or a fork', () => {
  const text = workflow();
  assert.match(text, /^permissions:\n  contents: read\n/m);
  assert.equal(text.match(/^\s*[\w-]+: write\b/gm).length, 1);
  const archives = job('engine-archive');
  assert.match(archives, /^    permissions:\n      contents: write\n    steps:/m);
  assert.match(archives, /persist-credentials: false/);
  assert.doesNotMatch(archives.replaceAll(/^ +(path|GH_TOKEN): \$\{\{ .*$/gm, ''), /\$\{\{/, 'no expression in a script');

  // The expression gives the same in JavaScript as in GitHub Actions.
  const runs = (event_name, ref, inputs = {}, repository = 'satoshikawato/LOSAT') =>
    Boolean(new Function('github', 'inputs', `return ${conditionOf(archives).trim()};`)({ event_name, ref: `refs/heads/${ref}`, repository }, inputs));
  assert.ok(runs('push', 'dev') && runs('push', 'main') && runs('workflow_dispatch', 'promote/x', { engine_archive: true }));
  assert.ok(!runs('push', 'other') && !runs('workflow_dispatch', 'main', { engine_archive: false }));
  assert.ok(!runs('pull_request', 'dev') && !runs('pull_request', 'main', { engine_archive: true }) && !runs('push', 'main', {}, 'somebody/LOSAT'));
});

test('web.yml checks the sources of both modules before it keeps them', () => {
  const reactors = job('reactors');
  assert.match(reactors, /engine\.mjs check-sources\n +"\$RUNNER_TEMP\/adapter-target\/serial\/wasm32-wasip1\/release\/losat_web_adapter\.d"\n +"\$RUNNER_TEMP\/adapter-target\/threads\/wasm32-wasip1-threads\/release\/losat_web_adapter\.d"\n/);
  assert.ok(reactors.indexOf('check-sources') < reactors.indexOf('actions/upload-artifact@'));
});

test('dev-head.yml asks for the engine of dev after its look at ci.yml, whatever that found, and before the last job', () => {
  const engine = job('engine', 'dev-head.yml');
  assert.deepEqual(scriptsOf(engine), ['node web/deploy/engine.mjs request']);
  assert.match(engine, /^          ref: dev\n          persist-credentials: false$/m);
  assert.match(engine, /^    permissions:\n      actions: write\n      contents: read\n    steps:/m);
  for (const [, action] of engine.matchAll(/uses: (\S+)/g)) assert.match(action, /@[0-9a-f]{40}$/);
  assert.doesNotMatch(engine, /continue-on-error|^      +(?:- )?if:/m, 'the request is made, and its failure is the job\'s');
  assert.match(engine, /^          GH_TOKEN: \$\{\{ github\.token \}\}$/m);
  assert.ok(existsSync(join(REPO_ROOT, /^          node-version-file: (.*)$/m.exec(engine)[1])));
  const [, input] = /^      engine_archive:\n((?:        .*\n)+)/m.exec(workflow());
  assert.match(input, /^        type: boolean$/m, 'the input that the request gives');

  // The expressions give the same in JavaScript as in GitHub Actions.
  const holds = (text, github, needs = {}, cancelled = false) =>
    new Function('github', 'needs', 'cancelled', `return ${/^\$\{\{ (.*) \}\}$/s.exec(conditionOf(text).trim())[1]};`)(github, needs, () => cancelled);
  const asks = (result, repository = 'satoshikawato/LOSAT', cancelled = false) => holds(engine, { repository }, { ci: { result } }, cancelled);
  assert.match(engine, /^    needs: ci$/m);
  assert.ok(asks('success') && asks('failure') && asks('cancelled'));
  assert.ok(!asks('skipped') && !asks('success', 'somebody/LOSAT') && !asks('success', undefined, true));

  const quick = job('quick', 'dev-head.yml');
  assert.match(quick, /^    needs: \[ci, engine\]$/m);
  assert.match(conditionOf(quick), /!cancelled\(\)/, 'without it, a red `engine` would skip the job');
  const after = (login) => ({ event_name: 'workflow_run', event: { workflow_run: { actor: { login } } } });
  assert.ok(holds(quick, { event_name: 'schedule' }) && holds(quick, after('somebody')));
  assert.ok(!holds(quick, after('dependabot[bot]')) && !holds(quick, { event_name: 'schedule' }, {}, true));
});

test('a pull request that changes a file which these tests read runs them', () => {
  const pattern = new RegExp(/^ +deploy_tools_inputs='(.*)'$/m.exec(workflow())[1]);
  const read = ['.github/workflows/web.yml', '.github/workflows/dev-head.yml', 'web/deploy/engine.mjs', 'web/tools/test_web_deploy_build.js', 'web/app/package.json', 'LOSAT/tests/wasi_artifact.js'];
  assert.deepEqual(read.filter((file) => !pattern.test(file)), []);
  assert.ok(!pattern.test('LOSAT/src/lib.rs') && !pattern.test('.github/workflows/ci.yml'));
});
