// Whether each subject of a run has one definition line or several, as blast_formatter writes it from the run's archive
// with `-outfmt "6 sseqid sallseqid"` (DECISIONS 54 form (1): the engine's own formatter gives the fact; line
// WPUB-COLTITLE step I3F). For each HSP, in the order of the records (FINDINGS (b)), sallseqid writes the Seq-ids of
// every definition line of the subject's entry, one line's after another with a ';' between them, and sseqid those of
// the line that the search shows, so the two are the same text only where the entry has one line. Comparing them, not
// counting the ';'s, keeps one line one where a Seq-id holds a ';' (a database without IDs shows each title's first word:
// "otu2;size=3<TAB>otu2;size=3"). Only a run with a negative list asks (`negativeList`), also a run of a search strategy,
// which may hold one: only there may the search's heading leave out lines that blast_formatter writes (FINDINGS (d)); the
// made heading of an entry of one line is then shown as blast_formatter writes it, its lines after the first being the
// wrap of one title.
import { flagGiven, type ResultIndex } from './result-index';

/** blast_formatter's -outfmt whose rows give each HSP's subject Seq-ids (`SeqIdsReader`). */
export const SEQIDS_OUTFMT = '6 sseqid sallseqid';

/**
 * The database lists of a search that leave sequences out, whose made headings may not be the search's: every negative
 * list that NCBI BLAST+ 2.17.0's search programs and LOSAT's take (`blastp -help`; -negative_ipglist in blastp, blastx and
 * psiblast). The one list of them: the Database options' exclude fields (blast-db.ts) are each one of these.
 */
const NEGATIVE_LISTS: readonly string[] = ['-negative_seqidlist', '-negative_gilist', '-negative_taxids', '-negative_taxidlist', '-negative_ipglist'];

/**
 * The search strategy file of a run (review MAIN round 2, R2-1): NCBI keeps -negative_taxids and -negative_gilist in the
 * strategy that -export_search_strategy writes (NegativeTaxidList, NegativeGiList), and the search of
 * -import_search_strategy applies them and ignores the argv's own lists (abi_v2 §7). The file is not read here: a run of a
 * strategy is taken as a run of a negative list.
 */
const STRATEGY = '-import_search_strategy';

/**
 * The option that gives the run's search a negative list, or may give it one (-import_search_strategy, before the argv's
 * own lists, which its search ignores; then -negative_seqidlist, ...), under which its made headings of several definition
 * lines are not shown.
 */
export function negativeList(argv: readonly string[]): string | undefined {
  if (flagGiven(argv, STRATEGY)) return STRATEGY;
  return NEGATIVE_LISTS.find((flag) => flagGiven(argv, flag));
}

/** A table row's subject has one definition line (`mapSeqIds`). */
export const ONE_LINE = 1;
/** A table row's subject has several definition lines (`mapSeqIds`). */
export const SEVERAL_LINES = 2;

const TAB = 0x09;
const NEWLINE = 0x0a;

/**
 * Reads blast_formatter's `SEQIDS_OUTFMT` rows in pieces of any size, keeping of each only whether its sallseqid is
 * other than its sseqid (several definition lines): an entry of many lines writes a long sallseqid on each of its rows.
 */
export class SeqIdsReader {
  private readonly several: boolean[] = [];
  /** The bytes of the row's sseqid. */
  private readonly shown: number[] = [];
  /** The column of the row being read: 0 sseqid, 1 sallseqid, 2 or more a column that these rows do not have. */
  private column = 0;
  /** The bytes of the row's sallseqid so far, all the same as its sseqid's (`same`). */
  private matched = 0;
  private same = true;
  private broken = false;

  push(bytes: Uint8Array): void {
    for (let i = 0; i < bytes.length; i++) {
      const byte = bytes[i]!;
      if (byte === NEWLINE) this.endRow();
      else if (byte === TAB) this.column++;
      else if (this.column === 0) this.shown.push(byte);
      else if (this.column === 1) {
        if (this.same && this.shown[this.matched] === byte) this.matched++;
        else this.same = false;
      }
    }
  }

  /** Each row's answer, true where its subject has several definition lines; undefined where the text is not rows of two columns that end with a line break. */
  end(): readonly boolean[] | undefined {
    if (this.column > 0 || this.shown.length > 0) this.broken = true;
    return this.broken ? undefined : this.several;
  }

  private endRow(): void {
    if (this.column !== 1) this.broken = true;
    this.several.push(!(this.same && this.matched === this.shown.length));
    this.shown.length = 0;
    this.column = 0;
    this.matched = 0;
    this.same = true;
  }
}

/**
 * Per table row of the records, `ONE_LINE` or `SEVERAL_LINES` of its subject, from the reader's rows in the records'
 * order: the queries by record index, their rounds, subjects and HSPs, as blast_formatter lists them (FINDINGS (b), (e);
 * `mapMadeOutfmt0`). Undefined where the rows do not fit the records: not one row per HSP, or a subject whose rows
 * differ (each of its rows writes its entry's Seq-ids).
 */
export function mapSeqIds(several: readonly boolean[], index: ResultIndex): Uint8Array | undefined {
  if (several.length !== index.table.count) return undefined;
  const lines = new Uint8Array(index.table.count);
  let next = 0;
  const recorded = [...index.queries.values()].sort((a, b) => a.qIdx - b.qIdx);
  for (const group of recorded) {
    for (const round of group.rounds) {
      for (const subject of round.subjects) {
        const first = several[next];
        for (const row of subject.rows) {
          if (several[next] !== first) return undefined;
          lines[row] = first ? SEVERAL_LINES : ONE_LINE;
          next++;
        }
      }
    }
  }
  return next === several.length ? lines : undefined;
}
