import { afterEach, describe, expect, it, vi } from 'vitest';
import { browserCountsChanges } from '../../src/infra/browser/counts-changes';
import { browserExampleDeletions } from '../../src/infra/browser/example-deletions';
import type { CountsChangeMessage } from '../../src/ports/counts';
import type { ExampleDeletionMessage } from '../../src/ports/example';

// Review of line WQA's sweep, D5 (2026-11-19): Firefox, where the site's data is blocked (cookies
// blocked), refuses `new BroadcastChannel()` with SecurityError ("The operation is insecure."). The
// composition root opens the channels of the deletions, so the page did not start at all.
describe("the changes told to the site's other tabs", () => {
  afterEach(() => {
    vi.unstubAllGlobals();
  });

  const refusing = class {
    constructor() {
      throw new DOMException('The operation is insecure.', 'SecurityError');
    }
  };

  it.each([
    ['a browser that refuses BroadcastChannel', refusing],
    ['a browser without BroadcastChannel', undefined],
  ])('%s: told to no other tab, and nothing throws', (_case, channel) => {
    vi.stubGlobal('BroadcastChannel', channel);
    const examples = browserExampleDeletions();
    const counts = browserCountsChanges();
    examples.announce('pdbaa');
    examples.deleting('pdbaa');
    counts.announce(9606);
    counts.deleting(9606);
    examples.subscribe(() => undefined)();
    counts.subscribe(() => undefined)();
  });

  it('a browser that opens the channel tells the other tabs', async () => {
    const heard = new Promise<ExampleDeletionMessage>((resolve) => browserExampleDeletions().subscribe(resolve));
    browserExampleDeletions().announce('pdbaa');
    expect(await heard).toEqual({ kind: 'deleted', id: 'pdbaa' });

    const heardCounts = new Promise<CountsChangeMessage>((resolve) => browserCountsChanges().subscribe(resolve));
    browserCountsChanges().announce(562);
    expect(await heardCounts).toEqual({ kind: 'changed', taxid: 562 });
  });

  // WUX-WMF-XTAB (review 4 (a) of #2023): a tab whose Delete holds the copy tells the others, on the same channel, under
  // a key that older tabs do not read; they read only `deleted`, and nothing else is taken as a message.
  it("a Delete that holds the copy is told under its own key, which an older tab's listener ignores", async () => {
    const examples: ExampleDeletionMessage[] = [];
    const counts: CountsChangeMessage[] = [];
    const older: unknown[] = [];
    browserExampleDeletions().subscribe((message) => examples.push(message));
    let countsHeard = () => {};
    const heardCounts = new Promise<void>((resolve) => (countsHeard = resolve));
    browserCountsChanges().subscribe((message) => {
      counts.push(message);
      countsHeard();
    });
    const raw = new BroadcastChannel('losat-web:examples');
    const ended = new Promise<void>((resolve) =>
      raw.addEventListener('message', ({ data }: MessageEvent) => {
        // The listener of a tab of an earlier release (it read `.deleted` only).
        const id = (data as { deleted?: unknown } | null)?.deleted;
        if (typeof id === 'string') older.push(id);
        if (data === 'end') resolve();
      }),
    );
    const tab = browserExampleDeletions();
    tab.deleting('pdbaa');
    tab.announce('pdbaa');
    browserCountsChanges().deleting(562);
    const other = new BroadcastChannel('losat-web:examples');
    other.postMessage({ deleting: 7 });
    other.postMessage(null);
    other.postMessage('end');
    await ended;
    await heardCounts;
    expect(examples).toEqual([
      { kind: 'deleting', id: 'pdbaa' },
      { kind: 'deleted', id: 'pdbaa' },
    ]);
    expect(older).toEqual(['pdbaa']);
    expect(counts).toEqual([{ kind: 'deleting', taxid: 562 }]);
    raw.close();
    other.close();
  });

  // Review 1 L2 of #2197: the wait asked for the store's lock of the counts, so its grant, held until the tab ran it, was a
  // run that reads the copy to the store's checks, and a Delete, download or save of the ID was refused as in use.
  it("settled waits for the removal's own Web Lock in shared mode, and resolves at once without Web Locks or when refused", async () => {
    const requests: Array<{ readonly name: string; readonly mode: unknown }> = [];
    vi.stubGlobal('navigator', {
      locks: {
        request: async (name: string, options: { mode?: unknown }, callback: () => unknown) => {
          requests.push({ name, mode: options.mode });
          return callback();
        },
      },
    });
    await browserExampleDeletions().settled('pdbaa');
    await browserCountsChanges().settled(9606);
    expect(requests).toEqual([
      { name: 'losat-web:example:pdbaa:removal', mode: 'shared' },
      { name: 'losat-web:windowmasker:9606:removal', mode: 'shared' },
    ]);

    vi.stubGlobal('navigator', { locks: { request: () => Promise.reject(new DOMException('refused', 'SecurityError')) } });
    await browserExampleDeletions().settled('pdbaa');
    vi.stubGlobal('navigator', {
      locks: {
        request: () => {
          throw new DOMException('refused', 'SecurityError');
        },
      },
    });
    await browserCountsChanges().settled(9606);
    vi.stubGlobal('navigator', {});
    await browserExampleDeletions().settled('pdbaa');
    await browserCountsChanges().settled(9606);
  });
});
