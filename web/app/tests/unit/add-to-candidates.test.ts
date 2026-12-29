// "Add to candidates" of a view (ui/add-to-candidates.ts): why the candidates did not take the HSPs stands at the button that
// was pressed, until the view shows something else. No run that a page shows is known to be refused, so no browser test does it.
import { effectScope, nextTick, ref } from 'vue';
import { beforeEach, describe, expect, it } from 'vitest';
import type { AddResult, Candidates } from '../../src/application/candidates';
import type { ResultsBrowser } from '../../src/application/results';
import { useAddToCandidates } from '../../src/ui/add-to-candidates';
import { told } from '../../src/ui/announcer';

const IDS = [{ runId: 'r1', qIdx: 0, round: 0, rank: 0 }];
const REASON = 'The results of run 1 are gone.';

function view() {
  const answer: { result: AddResult } = { result: { ok: false, message: REASON } };
  const shown = ref('s1');
  const candidates = { add: () => answer.result } as unknown as Candidates;
  const results = { candidateSources: () => [] } as unknown as ResultsBrowser;
  const buttons = effectScope(true).run(() => useAddToCandidates({ candidates, results }, shown))!;
  return { answer, shown, ...buttons };
}

beforeEach(() => {
  for (const kind of ['status', 'alert'] as const) told[kind].value = { key: told[kind].value.key, text: '' };
});

describe('"Add to candidates"', () => {
  it('shows the reason at the button that was pressed, and tells it', async () => {
    const { add, refusedAt } = view();
    add(IDS, '0/0/1');
    await nextTick();
    expect([refusedAt('0/0/1'), refusedAt('0/0/2'), refusedAt()]).toEqual([REASON, undefined, undefined]);
    expect(told.alert.value.text).toBe(REASON);
    add(IDS);
    expect([refusedAt('0/0/1'), refusedAt()]).toEqual([undefined, REASON]);
  });

  it('takes the reason away once HSPs are added, or the view shows something else', async () => {
    const { add, refusedAt, answer, shown } = view();
    add(IDS);
    shown.value = 's2';
    await nextTick();
    expect(refusedAt()).toBeUndefined();
    add(IDS);
    answer.result = { ok: true, added: 1 } as AddResult;
    add(IDS);
    await nextTick();
    expect(refusedAt()).toBeUndefined();
    expect(told.status.value.text).toBe('1 HSP added to the candidates');
  });
});
