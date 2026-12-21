// The message that a press of Run LOSAT leaves on a form (`FormMessage`), when it names something that ends by itself: a
// file being read, a fetch, a part of LOSAT that could not be loaded. Every change that the user makes removes the form's
// message; what the page's own work changes does not, so such a message stayed on the form after it had ended.
import { failureText } from 'losat/domain';
import { unavailableAfter, unavailableOf, withRemedy, type FormAvailability, type Question } from './availability';
import type { FormMessage, Validation } from './draft';

export interface PressState extends FormAvailability {
  readonly message?: FormMessage;
}

/** What a form tells of a state, for `afterChange`. */
export interface PressRules<S> {
  /** What the form asks LOSAT. */
  questions(state: S): readonly Question[];
  /** What a press says that is true only while something goes on: files being read, accessions to fetch. */
  waits(state: S): readonly (string | undefined)[];
}

/**
 * `next`, the state that follows `before`, with what of LOSAT is unavailable to the form, and without its message when that
 * has ended: one of LOSAT unavailable (`FormMessage.unavailable`) once LOSAT has answered all that the form asks, not when
 * it is asked again; one of the sentences of `waits` once it is no longer true. Every other message stays until the user
 * changes the form or presses again.
 */
export function afterChange<S extends PressState>(before: S, next: S, rules: PressRules<S>): S {
  const { unavailable: _old, message, ...rest } = next;
  void _old;
  const unavailable = unavailableAfter(before.unavailable, rules.questions(next));
  const kept = message !== undefined && !(message.unavailable === true ? unavailable === undefined : waitEnded(message.text, before, next, rules));
  return { ...rest, ...(unavailable === undefined ? {} : { unavailable }), ...(kept ? { message } : {}) } as S;
}

function waitEnded<S extends PressState>(text: string, before: S, next: S, { waits }: PressRules<S>): boolean {
  return before.message?.text === text && waits(before).includes(text) && !waits(next).includes(text);
}

/**
 * What a press that LOSAT could not answer (an UnavailableError) leaves on the form: what the page says, as the message. With
 * no question of the form left unanswered (a failure of the queue's own check), the form's check is the one: the page says it
 * too, and the message goes once the check, asked again, is answered.
 */
export function unansweredPress(state: FormAvailability, error: Error): { readonly message: FormMessage; readonly validation?: Validation } {
  const known = unavailableOf(state);
  const problem = known ?? failureText(error).message;
  return {
    message: { kind: 'error', text: withRemedy(problem), unavailable: true },
    ...(known === undefined ? { validation: { state: 'unavailable', message: problem } } : {}),
  };
}
