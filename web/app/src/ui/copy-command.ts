// A command copied from the page has the no-break spaces (U+00A0) of its file names and its delimiter. The browsers write
// those of a page into the clipboard as plain spaces, so the command pasted named another file, and nothing showed it.
import { NBSP } from '../domain/units';

const isShown = (element: Element): boolean => element.getClientRects().length > 0;

/**
 * The page's `copy`: of a selection in one command (an element `code`, as a file's name alone is in places) with a no-break
 * space, or in the line that the command stands in ("Command: losat ..."), the text as the page has it, with no-break
 * spaces in the command only (a file's size beside it has one between the number and its unit, for the line's break). A
 * line with a line break or a button in it is no such line: the browser parts its words. What is not shown is not
 * selected, though Chromium's triple click ends past it (the hidden Tools after Run details' last command). Every other
 * copy is the browser's.
 */
export function copyCommand(event: ClipboardEvent): void {
  const selection = document.getSelection();
  if (event.clipboardData === null || selection?.rangeCount !== 1 || event.target instanceof HTMLInputElement || event.target instanceof HTMLTextAreaElement) return;
  const range = selection.getRangeAt(0);
  const commands = [...document.querySelectorAll('code')].filter((code) => range.intersectsNode(code) && isShown(code) && code.textContent.includes(NBSP));
  const command = commands[0];
  if (command === undefined || commands.length > 1) return;
  const line = command.parentElement!;
  const plainLine = line.querySelector('br, button') === null;
  let copied = '';
  const texts = document.createNodeIterator(range.commonAncestorContainer, NodeFilter.SHOW_TEXT);
  for (let node = texts.nextNode(); node !== null; node = texts.nextNode()) {
    if (!range.intersectsNode(node) || !isShown(node.parentElement!)) continue;
    const { data } = node as Text;
    const text = data.slice(node === range.startContainer ? range.startOffset : 0, node === range.endContainer ? range.endOffset : data.length);
    if (command.contains(node)) copied += text;
    else if (plainLine && line.contains(node)) copied += text.replaceAll(NBSP, ' ');
    else if (text.trim() !== '') return;
  }
  // The page's source has a space at the line's ends, which the browser does not show.
  if (!command.contains(range.startContainer)) copied = copied.replace(/^[ \n]+/, '');
  if (!command.contains(range.endContainer)) copied = copied.replace(/[ \n]+$/, '');
  if (!copied.includes(NBSP)) return;
  event.clipboardData.setData('text/plain', copied);
  event.preventDefault();
}
