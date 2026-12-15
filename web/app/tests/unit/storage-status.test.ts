import { createSSRApp, h } from 'vue';
import { renderToString } from 'vue/server-renderer';
import { describe, expect, it } from 'vitest';
import type { StorageInfo } from '../../src/ports/data';
import StorageStatus, { hasStorageNotice } from '../../src/ui/StorageStatus.vue';

describe('StorageStatus', () => {
  it('says whether the storage has a warning to show (hasStorageNotice)', () => {
    expect(hasStorageNotice(undefined)).toBe(false);
    expect(hasStorageNotice({ backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 0 } })).toBe(false);
    expect(hasStorageNotice({ backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 3 } })).toBe(false);
    expect(
      hasStorageNotice({
        backend: 'memory',
        sessionBytes: 0,
        fallbackReason: 'OPFS is unavailable',
        cleanup: { state: 'done', removedSessions: 0 },
      }),
    ).toBe(true);
    expect(
      hasStorageNotice({
        backend: 'opfs',
        sessionBytes: 0,
        cleanup: { state: 'unavailable', reason: 'Web Locks unavailable' },
      }),
    ).toBe(true);
  });

  it('keeps its test id and data attributes, with and without a warning', async () => {
    const quiet: StorageInfo = { backend: 'opfs', sessionBytes: 0, cleanup: { state: 'done', removedSessions: 2 } };
    const quietHtml = await renderToString(createSSRApp({ render: () => h(StorageStatus, { storage: quiet }) }));
    expect(quietHtml).toContain('data-testid="storage-status"');
    expect(quietHtml).toContain('data-backend="opfs"');
    expect(quietHtml).toContain('data-cleanup="done"');
    expect(quietHtml).toContain('data-removed-sessions="2"');
    expect(quietHtml).not.toContain('data-testid="storage-memory-note"');
    expect(quietHtml).not.toContain('data-testid="storage-cleanup-note"');

    const warned: StorageInfo = {
      backend: 'memory',
      sessionBytes: 0,
      fallbackReason: 'private window blocks OPFS',
      cleanup: { state: 'unavailable', reason: 'locks disabled' },
    };
    const warnedHtml = await renderToString(createSSRApp({ render: () => h(StorageStatus, { storage: warned }) }));
    expect(warnedHtml).toContain('data-testid="storage-status"');
    expect(warnedHtml).toContain('data-backend="memory"');
    expect(warnedHtml).toContain('data-testid="storage-memory-note"');
    expect(warnedHtml).toContain('data-testid="storage-cleanup-note"');
  });
});
