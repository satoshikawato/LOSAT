// LOSAT Web makes no MessageChannel and moves no MessagePort between its threads (line WQA's D49, DECISIONS 117,
// 2026-12-01). A port that one thread transfers to another leaves a neutered port in the sender with the same identifier
// as the receiver's new port. When the sender's collector frees the neutered port while the receiver drops its last
// reference to the live one, WebKit's MessagePort destructor takes its lock of all ports, drops there the last reference
// to the live port, and that port's destructor waits on the same lock for good (MessagePort.cpp, `allMessagePortsLock`).
// Then every thread that ends or frees a port waits too, and the page stops answering: the "preparing" hangs of WebKit
// in CI, about once in 1,000 switches between a threaded and a serial search (WebKit 27.2; the stacks and the lock byte
// of the core: losat-baselines/web-qa-20261119/fix-d49/REPORT.md, I-D49h). The workers talk over their own
// `postMessage` and over shared memory instead. A test or a harness is a page of its own too, so the rule holds for the
// tests as well; this file alone names the two words in its code, to show what it finds.
import { readdirSync, readFileSync } from 'node:fs';
import { join, relative, resolve } from 'node:path';
import { describe, expect, it } from 'vitest';

const WEB = resolve(import.meta.dirname, '../../..');
const SELF = resolve(import.meta.dirname, 'message-ports.test.ts');
/** The folders of web/ that hold the sources of pages, workers, their tests and their build. */
const SOURCES = ['app/src', 'app/tests', 'app/build', 'app/scripts', 'packages/losat/src', 'packages/losat/tests', 'tools', 'deploy'];
const EXTENSIONS = /\.(?:ts|mts|cts|js|mjs|cjs|vue|html)$/;
const PORTS = /\b(?:MessageChannel|MessagePort)\b/g;

function files(dir: string): string[] {
  return readdirSync(dir, { withFileTypes: true }).flatMap((entry) => {
    if (entry.name === 'node_modules' || entry.name === 'dist') return [];
    const path = join(dir, entry.name);
    return entry.isDirectory() ? files(path) : EXTENSIONS.test(entry.name) ? [path] : [];
  });
}

/**
 * `text` with its comments blanked (each character of a comment but its line ends becomes a space, so that the lines keep
 * their numbers). Quoted strings and templates are read past, so that `//` in a URL does not start a comment.
 */
function withoutComments(text: string): string {
  let out = '';
  let i = 0;
  while (i < text.length) {
    const c = text[i]!;
    const next = text[i + 1];
    if (c === '/' && next === '/') {
      const end = text.indexOf('\n', i);
      const stop = end < 0 ? text.length : end;
      out += ' '.repeat(stop - i);
      i = stop;
    } else if (c === '/' && next === '*') {
      const end = text.indexOf('*/', i + 2);
      const stop = end < 0 ? text.length : end + 2;
      out += text.slice(i, stop).replace(/[^\n]/g, ' ');
      i = stop;
    } else if (c === "'" || c === '"' || c === '`') {
      let j = i + 1;
      while (j < text.length && text[j] !== c) j += text[j] === '\\' ? 2 : 1;
      out += text.slice(i, j + 1);
      i = j + 1;
    } else {
      out += c;
      i++;
    }
  }
  return out;
}

/** Where the code of `text` names a MessageChannel or a MessagePort, as `line: text of the line`. */
function portsIn(text: string): string[] {
  const code = withoutComments(text);
  const lines = text.split('\n');
  const found: string[] = [];
  for (const match of code.matchAll(PORTS)) {
    const line = code.slice(0, match.index).split('\n').length;
    found.push(`${line}: ${lines[line - 1]!.trim()}`);
  }
  return found;
}

describe('MessageChannels and MessagePorts in LOSAT Web', () => {
  it('are found in code, and not in comments or in words that only contain them', () => {
    const found = [
      'const channel = new MessageChannel();',
      'worker.postMessage({ port: channel.port2 }, [channel.port2]);\nfunction f(port: MessagePort) {}',
      "if (item instanceof MessagePort) found.push(item);",
      'const url = "https://example.org/"; const c = new MessageChannel();',
      '/* a note */ let p: MessagePort | undefined;',
    ];
    expect(found.map((text) => portsIn(text).length)).toEqual([1, 1, 1, 1, 1]);
    const kept = [
      '// A MessagePort that one thread transfers to another (MessageChannel) ...',
      '/**\n * The run output used to arrive over a MessagePort.\n */\nconst x = 1;',
      'const name = "MessagePorts"; const MyMessageChannel = 1;',
      'worker.postMessage(event, [event.bytes.buffer]);',
    ];
    expect(kept.flatMap(portsIn)).toEqual([]);
  });

  it('are made and moved nowhere in the sources of web/', () => {
    const all = SOURCES.flatMap((dir) => files(join(WEB, dir)));
    expect(all.length).toBeGreaterThan(300);
    const named = all
      .filter((file) => file !== SELF)
      .flatMap((file) => portsIn(readFileSync(file, 'utf8')).map((place) => `${relative(WEB, file)}:${place}`));
    expect(named).toEqual([]);
  });
});
