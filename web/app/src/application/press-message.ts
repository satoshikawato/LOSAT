// The message that a press of Run LOSAT leaves on a form (`FormMessage`), when it names something that ends by itself: a
// file being read, a fetch, a part of LOSAT that could not be loaded. Every change that the user makes removes the form's
// message; what the page's own work changes does not, so such a message stayed on the form after it had ended.
import type { FormMessage } from './draft';

/**
 * `next`, the state that follows `before`, without its message when that is one of the sentences that are true only for a
 * while (`passing`: those of a state) and no longer is; every other message stays until the user changes the form or
 * presses again.
 */
export function withoutEndedMessage<S extends { readonly message?: FormMessage }>(
  before: S,
  next: S,
  passing: (state: S) => readonly (string | undefined)[],
): S {
  const text = next.message?.text;
  if (text === undefined || text !== before.message?.text) return next;
  if (!passing(before).includes(text) || passing(next).includes(text)) return next;
  const { message: _ended, ...rest } = next;
  void _ended;
  return rest as S;
}
