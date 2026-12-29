import { describe, expect, it } from 'vitest';
import { NOTICE_FILES, NPM_LICENSES_FILE } from '../../build/notices.ts';
import { RELEASE_FAILURES } from '../../src/application/release';
import { NBSP } from '../../src/domain/units';
import { LICENSE_LINKS } from '../../src/ui/licenses';
import { offlineText, updateText } from '../../src/ui/release-text';

const offered = { release: '0123456789abcdef', bytes: 1_200_000 };
const idle = { busy: false, selfTest: false, workOpen: false, candidatesHeld: false };

describe('the words of use without a network', () => {
  it('says nothing until something is known', () => {
    expect(offlineText({ kind: 'waiting' })).toBe('');
  });

  it('says how much is saved, never 100% before it is', () => {
    expect(offlineText({ kind: 'preparing', share: 0 })).toBe('Saving for offline use… 0%');
    expect(offlineText({ kind: 'preparing', share: 0.999 })).toBe('Saving for offline use… 99%');
    expect(offlineText({ kind: 'ready' })).toBe('Works offline');
  });

  it.each(Object.values(RELEASE_FAILURES))('makes one sentence with the reason: %s', (reason) => {
    expect(offlineText({ kind: 'unavailable', reason, retry: true })).toBe(`Not available offline: ${reason}.`);
    expect(updateText({ kind: 'failed', ...offered, reason }, idle)).toBe(`LOSAT was not updated: ${reason}.`);
    expect(reason).not.toMatch(/[.:]$/);
  });
});

describe('the words of an update', () => {
  it('says how much of the download has arrived', () => {
    const at = (bytes: number, total: number) => updateText({ kind: 'downloading', ...offered, progress: { bytes, total } }, idle);
    expect(at(0, 1_200_000)).toBe(`Downloading 1.2${NBSP}MB…`);
    expect(at(600_000, 1_200_000)).toBe(`Downloading 600.0${NBSP}kB of 1.2${NBSP}MB…`);
    expect(at(0, 0)).toBe('Updating…');
  });

  it('says what a reload ends and loses, only when this tab holds something', () => {
    const ready = (work: Partial<typeof idle>) => updateText({ kind: 'downloaded', release: offered.release }, { ...idle, ...work });
    expect(ready({})).toBe('The new version is ready.');
    expect(ready({ workOpen: true })).toBe('The new version is ready. Reloading clears the inputs, options and results of this tab.');
    expect(ready({ busy: true, workOpen: true })).toBe(
      'The new version is ready. Reloading ends the running search and clears the inputs, options and results of this tab.',
    );
    expect(ready({ selfTest: true, workOpen: true })).toBe(
      'The new version is ready. Reloading ends the self-test and clears the inputs, options and results of this tab.',
    );
    expect(ready({ workOpen: true, candidatesHeld: true })).toBe(
      'The new version is ready. Reloading clears the inputs, options, results, candidates and notes of this tab.',
    );
    // A search asked for during the self-test waits for it.
    expect(ready({ selfTest: true, busy: true, workOpen: true })).toBe(
      'The new version is ready. Reloading ends the self-test and the waiting search, and clears the inputs, options and results of this tab.',
    );
  });
});

it('the footer links every license file that the build writes', () => {
  expect(LICENSE_LINKS.map((link) => link.path).sort()).toEqual([...NOTICE_FILES.map((file) => file.name), NPM_LICENSES_FILE].map((name) => `/${name}`).sort());
});
