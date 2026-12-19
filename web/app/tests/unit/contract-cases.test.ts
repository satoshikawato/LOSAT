// The contract runner's skip (line WQA's D47, 2026-12-01): a case that needs what its environment cannot give does not
// run, and its result and line say so. Until then, a page that could not set the storage quota ran the storage-full case
// against a quota setter that did nothing, and every Web run printed `FAIL [run output, Engine worker] storage full ...`
// (and `FAIL [opfs] ...` and `FAIL [run output] ...` in Firefox and WebKit) for a case that the spec then left out.
import { describe, expect, it } from 'vitest';
import { expectedOutcomes, outcomes, resultLine, runCases, type CaseResult, type ContractCase } from '../contract/contract';

describe('runCases with what the environment cannot give', () => {
  const ran: string[] = [];
  const cases: ContractCase<{ quota: boolean }>[] = [
    { name: 'plain', run: async () => void ran.push('plain') },
    {
      name: 'storage full',
      needs: 'quota',
      run: async (env) => {
        ran.push('storage full');
        if (!env.quota) throw new Error('expected a rejection, but it resolved');
      },
    },
    { name: 'broken', run: async () => Promise.reject(new Error('it broke')) },
  ];

  it('skips a case that needs what is unavailable, with the reason, and runs the others', async () => {
    ran.length = 0;
    const lines: string[] = [];
    const results = await runCases(cases, () => ({ quota: false }), {
      unavailable: { quota: 'this page cannot set the quota' },
      onResult: (result) => lines.push(resultLine('run output', result)),
    });
    expect(ran).toEqual(['plain']);
    expect(results).toEqual<CaseResult[]>([
      { name: 'plain', ok: true },
      { name: 'storage full', ok: false, skipped: 'this page cannot set the quota' },
      { name: 'broken', ok: false, error: 'Error: it broke' },
    ]);
    expect(lines).toEqual([
      'pass [run output] plain',
      'skip [run output] storage full: this page cannot set the quota',
      'FAIL [run output] broken: Error: it broke',
    ]);
    expect(outcomes(results)).toEqual([
      ['plain', 'pass'],
      ['storage full', 'skip'],
      ['broken', 'Error: it broke'],
    ]);
    expect(expectedOutcomes(cases, ['quota'])).toEqual([
      ['plain', 'pass'],
      ['storage full', 'skip'],
      ['broken', 'pass'],
    ]);
  });

  it('runs a case whose need the environment gives', async () => {
    ran.length = 0;
    const results = await runCases(cases.slice(0, 2), () => ({ quota: true }));
    expect(ran).toEqual(['plain', 'storage full']);
    expect(outcomes(results)).toEqual(expectedOutcomes(cases.slice(0, 2)));
  });
});
