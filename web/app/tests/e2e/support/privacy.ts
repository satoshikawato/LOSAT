// The `test` of V-PRIV's spec files (the head of privacy.spec.ts names them): every request of the test's context goes
// into `net` (network-log.ts). A test reads what is wrong with them with `net.take()`; what it has not read when it ends,
// and what comes until its context has closed, fails it.
import { expect } from '@playwright/test';
import { Markers, NetworkLog } from './network-log';
import { test as base } from './test';

/** The strings that the tests plant in all that a user can give the app, and that no request may hold in any form. */
export const MARKER = {
  /** For titles, IDs, file names, options and invalid input. */
  word: 'zqxjkv',
  /** For sequences: `net` looks for the reverse complement of the nucleotides too. */
  nucleotide: 'GATTCGCACCATGTTCGAAGCTTAGGCATCCA',
  protein: 'MWHKCYFWDEQNRTHWPYGKVCIL',
  /** For options that take a number. */
  number: '17.391739',
} as const;

export const test = base.extend<{ net: NetworkLog }>({
  net: async ({}, use) => {
    const net = await NetworkLog.start(new Markers(Object.values(MARKER)));
    await use(net);
    await net.stop();
    expect(net.take(), 'requests that V-PRIV does not allow').toEqual([]);
  },
  proxy: async ({ net }, use) => use(net.proxy),
  context: async ({ context, net }, use) => {
    await net.watch(context);
    await use(context);
  },
});
