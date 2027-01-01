// The text that a copy of names and commands shown as typed writes (src/ui/copy-as-typed.ts); the copy itself:
// tests/e2e/compressed-names.spec.ts.
import { expect, it } from 'vitest';
import { withTyped } from '../../src/ui/copy-as-typed';

const N = '\u00a0';

it.each([
  ['the browser wrote plain spaces', "Command: losat -query 'a b.fa'\n12 MB", ['losat', '-query', `'a${N}b.fa'`], `Command: losat -query 'a${N}b.fa'\n12 MB`],
  ['the browser kept them; those outside the parts are plain, as it copies them', `'a${N}b.fa' 12${N}MB`, [`'a${N}b.fa'`], `'a${N}b.fa' 12 MB`],
  ['two names that differ in the kind of their space only, each its own', 'a b.fa and a b.fa', ['a b.fa', `a${N}b.fa`], `a b.fa and a${N}b.fa`],
  ['a part cut by the selection, an empty one and one that the browser left out', 'b.fa x', [`${N}hidden`, '', 'b.fa', `${N}x`], `b.fa${N}x`],
])('%s', (_what, text, parts, written) => {
  expect(withTyped(text, parts)).toBe(written);
});
