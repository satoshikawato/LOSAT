// What a screen reader is told of "Save session" and "Open session…": the start, and what came of it, each once, wherever the
// user is on the page. The buttons and their message (SessionFileActions.vue) leave the page with the Results tab.
import { watch, type Ref } from 'vue';
import type { SessionFileState } from '../application/session-file';
import { announce, announceMessages } from './announcer';

export function announceSessionFile(state: Readonly<Ref<SessionFileState>>): void {
  watch(
    () => state.value.work?.text,
    (text) => {
      if (text !== undefined) announce(`${text}…`);
    },
  );
  announceMessages(() => {
    const { message } = state.value;
    if (message === undefined) return undefined;
    const lists = message.lists.map(({ title, items }) => `${title} ${items.join('; ')}.`);
    return { kind: message.kind === 'error' ? 'error' : 'info', text: [message.text, ...lists].join(' ') };
  });
}
