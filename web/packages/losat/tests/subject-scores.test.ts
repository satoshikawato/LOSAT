// The values of NCBI's description table (stream 15, ABI version 21): an output of the run that no `discard` may name, read
// line by line as the engine writes it. The values themselves are the engine's (web/adapter/src/run_subject_scores_tests.rs).
import { describe, expect, it } from 'vitest';

import { isStoredOutput, OUTPUT_STREAMS, parseHitLines, parseSubjectScores, SUBJECT_SCORES_STREAM } from '../src/ports/run-output.js';

const FOUND =
  '{"q_idx":0,"s_idx":3,"max_score":1845.25,"total_score":2011.5,"e_value":0,"percent_identity":99.8998998998999,"query_cover":100,' +
  '"text":{"max_score":"1845","total_score":"2011","query_cover":"100%","e_value":"0.0","percent_identity":"99.90%"}}';
const WITHOUT_A_ROW =
  '{"q_idx":0,"s_idx":4,"round":2,"max_score":null,"total_score":null,"e_value":null,"percent_identity":null,"query_cover":null,"text":null}';

describe('the values of the subjects (stream 15)', () => {
  it('is a stream of a run that the host keeps and that the engine never discards', () => {
    expect(SUBJECT_SCORES_STREAM).toBe(15);
    expect(OUTPUT_STREAMS).toContain(SUBJECT_SCORES_STREAM);
    expect(isStoredOutput(SUBJECT_SCORES_STREAM)).toBe(false);
  });

  it('gives one object per line, with the numbers and what NCBI writes, or null where NCBI has no row', () => {
    const rows = parseSubjectScores(`${FOUND}\n${WITHOUT_A_ROW}\n`);
    expect(rows).toEqual([JSON.parse(FOUND), JSON.parse(WITHOUT_A_ROW)]);
    expect(rows[0]!.text?.percent_identity).toBe('99.90%');
    expect(rows[1]!.text).toBeNull();
    expect(rows[1]!.round).toBe(2);
  });

  it('reads the empty text of a run without hits as no rows, as the HSP records are read', () => {
    expect(parseSubjectScores('')).toEqual([]);
    expect(parseHitLines('\n')).toEqual([]);
  });
});
