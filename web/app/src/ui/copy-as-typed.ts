// What is copied from a name, a command or a value shown as it is typed (the class `as-typed`) has its characters. The
// browsers write a no-break space (U+00A0) of the page into the clipboard as a plain space, so a command whose file has one
// in its name, or that has one as its delimiter, named another file as it was pasted, and nothing showed it.
import { NBSP } from '../domain/units';

const plain = (text: string): string => text.replaceAll(NBSP, ' ');

/** The parts of the selection in the elements shown as typed, in the page's order. */
function typedParts(selection: Selection): string[] {
  const parts: string[] = [];
  for (let i = 0; i < selection.rangeCount; i++) {
    const range = selection.getRangeAt(i);
    for (const element of document.querySelectorAll('.as-typed')) {
      if (!range.intersectsNode(element)) continue;
      const texts = document.createTreeWalker(element, NodeFilter.SHOW_TEXT);
      for (let node = texts.nextNode(); node !== null; node = texts.nextNode()) {
        if (!range.intersectsNode(node)) continue;
        const from = node === range.startContainer ? range.startOffset : 0;
        const to = node === range.endContainer ? range.endOffset : undefined;
        parts.push((node as Text).data.slice(from, to));
      }
    }
  }
  return parts;
}

/** `text`, a selection as the browser writes it, with the no-break spaces of its `parts` (typedParts). */
export function withTyped(text: string, parts: readonly string[]): string {
  const where = plain(text);
  let out = '';
  let done = 0;
  for (const part of parts) {
    const at = part === '' ? -1 : where.indexOf(plain(part), done);
    if (at < 0) continue;
    out += where.slice(done, at) + part;
    done = at + part.length;
  }
  return out + where.slice(done);
}

/** The page's `copy`: a selection with a no-break space in a text shown as typed is copied with it. */
export function copyAsTyped(event: ClipboardEvent): void {
  const selection = document.getSelection();
  if (event.clipboardData === null || selection === null || event.target instanceof HTMLInputElement || event.target instanceof HTMLTextAreaElement) return;
  const parts = typedParts(selection);
  if (!parts.some((part) => part.includes(NBSP))) return;
  event.clipboardData.setData('text/plain', withTyped(selection.toString(), parts));
  event.preventDefault();
}
