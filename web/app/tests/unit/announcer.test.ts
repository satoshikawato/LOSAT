// What a screen reader is told of a form's message (ui/announcer.ts): the Search form and the four tool tabs tell it
// through announceMessages, which also tells the message that a draft held before its form went into the page (the
// code of the tool tabs loads after the page's first paint, AppView's lazyPanel).
import { effectScope, nextTick, shallowRef } from 'vue';
import { describe, expect, it } from 'vitest';
import type { FormMessage } from '../../src/application/draft';
import { announceMessages, told } from '../../src/ui/announcer';

/** The texts told since `clear`, once the form's watcher and the announcer's turn have run. */
async function toldNow(): Promise<{ alert: string; status: string }> {
  await nextTick();
  await Promise.resolve();
  return { alert: told.alert.value.text, status: told.status.value.text };
}

function clear(): void {
  for (const kind of ['alert', 'status'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
}

describe('announceMessages', () => {
  it('tells the message that a form holds when it goes into the page, then each new one: an error as an alert, other words as a status', async () => {
    clear();
    const message = shallowRef<FormMessage | undefined>({ kind: 'error', text: 'Add a query sequence.' });
    const scope = effectScope();
    scope.run(() => announceMessages(() => message.value));
    expect(await toldNow()).toEqual({ alert: 'Add a query sequence.', status: '' });
    clear();
    message.value = { kind: 'info', text: 'Run 2 queued.' };
    expect(await toldNow()).toEqual({ alert: '', status: 'Run 2 queued.' });
    clear();
    message.value = undefined;
    expect(await toldNow()).toEqual({ alert: '', status: '' });
    scope.stop();
  });

  it('tells nothing for a form that holds no message when it goes into the page', async () => {
    clear();
    const scope = effectScope();
    scope.run(() => announceMessages(() => undefined));
    expect(await toldNow()).toEqual({ alert: '', status: '' });
    scope.stop();
  });
});
