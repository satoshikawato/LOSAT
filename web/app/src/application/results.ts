// The results screen's state (plan §5.7, design §11.1): which run, query, subject and HSP
// are selected, the view filters and sort orders (ViewState, never a new search), and what
// the screen shows for them. The selection is held by the HSP's identity (run, query,
// rank), never by a row number of a table, and a detail that arrives after the selection
// moved on is dropped. Values shown come from the stored outputs and the HSP records
// (docs/web/results_columns.md); the domain functions group, sort and filter them.
import { failureText, recordId, runFileOption, type MessagePlace, type OutputPlace, type ProgramId, type RecordKey, type SequenceKind, type ToolDescription } from 'losat/domain';
import { RunCancelledError, type ProgramDescription } from 'losat/ports';
import { foundQueries, queriesWithText, recordName, subjectLength } from '../domain/dataset';
import { frame, hspLabel, out0Range, out0SubjectRange, out6Range, subjectSpan, translates, type HspTable } from '../domain/hsp-table';
import { largestHitList, MadeOutfmt0Indexer, mapMadeOutfmt0, type MadeMap } from '../domain/made-outfmt0';
import { mapSeqIds, negativeList, SeqIdsReader, SEVERAL_LINES } from '../domain/made-seqids';
import { headingLine } from '../domain/outfmt0';
import { shownScores, splitOutfmt6Row, type Outfmt6Row } from '../domain/outfmt6';
import { programById, residueUnit } from '../domain/programs';
import {
  buildResultIndex,
  filterQuery,
  flagGiven,
  hitLimits,
  hitLimitsOverStrategy,
  NO_FILTERS,
  orientation,
  queryRound,
  sortHsps,
  sortSubjects,
  type HitLimits,
  type HspSortKey,
  type Orientation,
  type FilteredQuery,
  type ResultIndex,
  type RoundGroup,
  type SortSpec,
  type SubjectGroup,
  type SubjectSortKey,
  type ViewFilters,
} from '../domain/result-index';
import { isTerminal, runInputRecord, runInputRecords, searchedProgram } from '../domain/run';
import { subjectValues, type SubjectTable, type SubjectValues } from '../domain/subject-values';
import { toolTakesValue } from '../domain/tools';
import type { RunStore, ToolRunStore } from '../ports/data';
import { NotMadeError, type AnyRunView, type AppState, type MadeOutput, type RunView, type ToolRunView } from './coordinator';
import { archiveOf, failedOutput, isToolRun, keptOutputsWritten } from './run-kept';
import type { DescriptionsSource, DescriptionTitle, HitRecord, HitRun, HitSource } from './sequence-files';
import { Store } from './store';

/** The identity of an HSP: its run, its query record, its round (0 without rounds), and its rank within that (query, round). */
export interface HspId {
  readonly runId: string;
  readonly qIdx: number;
  readonly round: number;
  readonly rank: number;
}

export const sameHsp = (a: HspId | undefined, b: HspId | undefined): boolean =>
  a !== undefined && b !== undefined && a.runId === b.runId && a.qIdx === b.qIdx && a.round === b.round && a.rank === b.rank;

export interface QueryEntry {
  readonly qIdx: number;
  readonly id: string;
  readonly length: number;
  readonly subjects: number;
  readonly hsps: number;
}

/**
 * Where the outfmt 0 text of a subject or an HSP comes from (line WPUB's DECISIONS 66, Owner 2026-12-22): the run's
 * stored outfmt 0; the outfmt 0 text that blast_formatter made from the run's archive (`ResultsState.made`); that text
 * while it is being made, or before it is first needed; or nowhere (`missing`: it could not be made,
 * `ResultsState.made`, or it does not show the subject's HSPs as the records hold them, `ResultsState.madeUnmatched`).
 */
export type TextSource = 'stored' | 'made' | 'making' | 'missing';

/** The outfmt 0 text made from the run's archive: being made, made, or not made and why (`final`: a later request gives the same answer). */
export type MadeTextState =
  | { readonly phase: 'making' }
  | { readonly phase: 'ready' }
  | { readonly phase: 'failed'; readonly reason: string; readonly final: boolean };

export interface SubjectEntry {
  readonly sIdx: number;
  /** The subject's ID in the run's record table. */
  readonly recordId: string;
  readonly length: number;
  /** Position of the subject in the engine's order for this query (1-based). */
  readonly order: number;
  /** The outfmt 6 row of the subject's first HSP. */
  readonly first: Outfmt6Row;
  /** The subject's row of NCBI's description table; undefined where the run has none for it. */
  readonly values: SubjectValues | undefined;
  /** HSPs of the subject in this query (before the view filters). */
  readonly hspCount: number;
  /** HSPs that pass the view filters, in the HSP sort order. */
  readonly rows: readonly number[];
  /** Where the subject's heading (its description) and its alignments come from. */
  readonly text: TextSource;
  /**
   * Why the subject's heading is not shown, as a sentence for its Description's title and its Alignments: its text is
   * `missing` (why), or the made heading has several definition lines in a run with a negative list, which may hold lines
   * that the search left out (FINDINGS (d)); undefined otherwise.
   */
  readonly noHeading?: string;
  /** The subject has as many HSPs as -max_hsps keeps. */
  readonly atHspLimit: boolean;
}

/** A pattern occurrence of psiblast's PHI-BLAST round, whose description table is its own (NCBI's outfmt 0). */
export interface OccurrenceEntry {
  /** 1-based pattern occurrence in the query. */
  readonly occurrence: number;
  /** 1-based position of the occurrence in the query, as outfmt 0 writes it. */
  readonly position?: number;
  /** The occurrence's subjects that pass the view filters, in the subject sort order, with their rows of the occurrence's table (stream 15). */
  readonly subjects: readonly SubjectEntry[];
  /** The occurrence's subjects before the view filters (0: the occurrence has no HSPs). */
  readonly total: number;
}

export interface HspEntry {
  readonly row: number;
  readonly id: HspId;
  readonly fields: Outfmt6Row;
  readonly orientation: Orientation;
  readonly queryFrame?: number;
  readonly subjectFrame?: number;
}

/** An HSP of the selected subject as the Alignments show it: NCBI's "Range n: a to b". */
export interface RangeEntry {
  readonly id: HspId;
  readonly row: number;
  /** The HSP's position among its subject's HSPs in the engine's order (1-based), whatever the view filters hide. */
  readonly n: number;
  /** The smaller and the larger subject coordinate of the HSP record. */
  readonly from: number;
  readonly to: number;
  /** Where the HSP's section (its score lines and alignment) comes from. */
  readonly text: TextSource;
}

export interface Detail {
  readonly id: HspId;
  readonly state: 'loading' | 'ready' | 'failed';
  /** The outfmt 6 row, as written. */
  readonly row?: string;
  /** The subject heading of outfmt 0 (defline and Length=), as written (with -html: the text that the HTML shows). */
  readonly heading?: string;
  /** The HSP's section of outfmt 0 (score lines and alignment), as written. */
  readonly section?: string;
  readonly error?: string;
}

export interface Units {
  readonly query: string;
  readonly subject: string;
}

export interface LoadedRun {
  readonly run: RunView;
  readonly index: ResultIndex;
  readonly out6: Uint8Array;
  readonly subjectTable: SubjectTable;
  readonly description: ProgramDescription;
  readonly limits: HitLimits;
  /**
   * Where the error of outfmt 0 is when the run could not write it, as the engine said (`failedOutput`): its report
   * failed alone in the search of the other formats, or its search of its own (-num_descriptions / -num_alignments)
   * failed (abi_v2.md §5, §7). Undefined where outfmt 0 was written (line WQA's sweep, D7, 2026-11-19 and 2026-11-20).
   */
  readonly outfmt0Error: OutputPlace | undefined;
  /**
   * Where the error of outfmt 6 is when the run could not write it, as the engine said (`failedOutput`), so that it
   * has no HSP records (they point into outfmt 6, abi_v2.md §8); outfmt 7 stops at the same row. Undefined where
   * outfmt 6 was written.
   */
  readonly tabularError: OutputPlace | undefined;
  /** The run's diagnostics (stream 3): the lines that the CLI writes to its standard error. */
  readonly diagnostics: string;
  /**
   * Where the run's messages went, as the engine said (`RunRecord.messages`): to the diagnostics, or, for TBLASTX with
   * -logfile, to the file of -logfile or nowhere, so that empty diagnostics are not taken for a run without warnings
   * (line WQA's sweep, D7, 2026-11-20).
   */
  readonly messages: MessagePlace;
  readonly kinds: { readonly query: SequenceKind; readonly subject: SequenceKind };
  readonly units: Units;
  /** The task that the search used: the run's (`RunSnapshot.task`, resolved when it was queued); undefined for none. */
  readonly task?: string;
}

export interface ResultsState {
  readonly runId?: string;
  readonly phase: 'none' | 'loading' | 'ready' | 'unavailable' | 'failed';
  /** Why the run has no results to show (not completed, cancelled, failed, or a read error). */
  readonly message?: string;
  readonly loaded?: LoadedRun;
  /** The selected tool run (WindowMasker), when a tool run is open in Results. */
  readonly toolRun?: ToolRunView;
  /**
   * Which options of the run's mode or tool take a value (the engine's `describe` or `-xmlhelp`), for its command; also
   * for a run without results. Undefined until the engine has described them.
   */
  readonly takesValue?: TakesValue;
  readonly filters: ViewFilters;
  readonly subjectSort: SortSpec<SubjectSortKey>;
  readonly hspSort: SortSpec<HspSortKey>;
  /** The queries listed, after the query filters. */
  readonly queries: readonly QueryEntry[];
  readonly qIdx?: number;
  /** 1-based PSI-BLAST iteration rounds available for the selected query (empty for searches without rounds). */
  readonly rounds: readonly number[];
  /** Selected round of the selected query (1-based for PSI-BLAST, 0 for searches without rounds). */
  readonly round?: number;
  /** Subjects of the query that pass the view filters, in the subject sort order. */
  readonly subjects: readonly SubjectEntry[];
  /**
   * psiblast's PHI-BLAST round: a description table per occurrence of the pattern in the query, in the query's order,
   * as NCBI's outfmt 0 writes them (a subject can be in more than one; an occurrence without HSPs has an empty one);
   * empty in other rounds and searches.
   */
  readonly occurrences: readonly OccurrenceEntry[];
  /** The selected query's subjects and HSPs before the view filters. */
  readonly queryTotals?: { readonly subjects: number; readonly hsps: number };
  readonly hidden: { readonly subjects: number; readonly hsps: number };
  /** The query has as many subjects as the hit list keeps. */
  readonly atSubjectLimit: boolean;
  /** Subjects of the query that outfmt 0 shows alignments for. */
  readonly outfmt0Subjects: number;
  readonly sIdx?: number;
  readonly hsps: readonly HspEntry[];
  /** The selected subject's HSPs that pass the view filters, in the engine's order (the Ranges of the Alignments). */
  readonly ranges: readonly RangeEntry[];
  readonly hsp?: HspId;
  readonly detail?: Detail;
  /** Subject headings of outfmt 0 read so far, by subject record index (the same in every query). */
  readonly headings: ReadonlyMap<number, string>;
  /**
   * The outfmt 0 text that blast_formatter makes from the run's archive (`ResultsDeps.alignments`;
   * line WPUB's DECISIONS 66, Owner 2026-12-22), from which the headings and sections that the run's stored outfmt 0
   * does not hold are read: undefined until a subject or an HSP without them first needs its text (`requestHeadings`,
   * `readSection`, the selected HSP's detail). A run whose archive blast_formatter cannot
   * read (`archiveOf`: a PHI-BLAST search's) has none, from its opening on.
   */
  readonly made?: MadeTextState;
  /** Subjects of the selected query (its round) without stored text whose made text does not show their HSPs: they have none. */
  readonly madeUnmatched: number;
  /** Subjects of the selected query (its round) whose made heading is not shown for the run's negative list (`SubjectEntry.noHeading`). */
  readonly withheldHeadings: number;
}

export interface ResultsDeps {
  readonly data: Pick<RunStore, 'readHitTable' | 'readSubjectTable' | 'readOutput' | 'readOutputRange' | 'readDiagnostics'> &
    Pick<ToolRunStore, 'readToolOutputRange'>;
  /**
   * blast_formatter's outfmt 0 text of every subject of a run, from its archive (`Coordinator.alignments`, with
   * `-num_alignments alignments`): made once per run; rejects with the run's answer (`NotMadeError`) or a failure that a
   * later request tries again.
   */
  readonly alignments: (runId: string, alignments: number) => Promise<MadeOutput>;
  readonly describe: (program: ProgramId) => Promise<ProgramDescription>;
  readonly describeTool?: (tool: string) => Promise<ToolDescription>;
  readonly runs: Store<AppState>;
}

const INITIAL: ResultsState = Object.freeze<ResultsState>({
  phase: 'none',
  filters: NO_FILTERS,
  subjectSort: { key: 'order', descending: false },
  hspSort: { key: 'rank', descending: false },
  queries: [],
  rounds: [],
  subjects: [],
  occurrences: [],
  hidden: { subjects: 0, hsps: 0 },
  atSubjectLimit: false,
  outfmt0Subjects: 0,
  hsps: [],
  ranges: [],
  headings: new Map(),
  madeUnmatched: 0,
  withheldHeadings: 0,
});

const decoder = new TextDecoder();

/**
 * The pieces in which the made text is read into its index (`MadeOutfmt0Indexer`): no copy of the whole text is kept,
 * and indexing one piece is a main-thread task far under 50 ms (16 ms at most in Chromium at 5,000 subjects, load 48-61;
 * review MAIN N3).
 */
const MADE_PIECE = 512 * 1024;

/** The made outfmt 0 text of the loaded run: its tool output, and where it holds each record's heading and section. */
interface MadeText {
  readonly id: string;
  readonly map: MadeMap;
  /**
   * Under a negative list, `ONE_LINE` or `SEVERAL_LINES` of each table row's subject, from blast_formatter's Seq-id rows
   * (`MadeOutput.seqIds`, `mapSeqIds`); undefined where there are none or they do not fit the records (`withheld`).
   */
  readonly seqIds: Uint8Array | undefined;
}

export class ResultsBrowser {
  readonly state = new Store<ResultsState>(INITIAL);
  /** Outfmt 6 rows already split, by table row, for the loaded run. */
  private rows = new Map<number, Outfmt6Row>();
  /**
   * Table rows of the loaded run by rank, per `${qIdx}:${round}`, made when an HSP of the query
   * round is first looked up: a map of every HSP built at each opening cost about 20 ms for
   * 150,000 HSPs (W4b F1).
   */
  private rowsByRank = new Map<string, Int32Array>();
  /** The E values and bit scores that the outfmt 6 rows of the loaded run show, made at the first filter on them. */
  private scores: Pick<HspTable, 'eValue' | 'bitScore'> | undefined;
  /** The subjects' values of the query rounds (and PHI-BLAST occurrences) shown so far, by `${qIdx}:${round}:${occurrence}`; another run drops them. */
  private values = new Map<string, ReadonlyMap<number, SubjectValues>>();
  private loadToken = 0;
  /** Subjects of the loaded run whose heading waits to be read. */
  private readonly headingQueue: number[] = [];
  /** The load token of the heading reader that runs, if one does. */
  private headingReader: number | undefined;
  /**
   * Subjects of the loaded run (and a table row of each) whose heading the made text holds: read by their own reader
   * once it is made (`readMadeHeadings`), so that no stored heading waits for it.
   */
  private readonly madeHeadingQueue: Array<readonly [number, number]> = [];
  /** The load token of the made headings' reader that runs, if one does. */
  private madeHeadingReader: number | undefined;
  /** Outfmt 0 sections of the loaded run read or being read, by `${qIdx}:${round}:${rank}`; another run drops them. */
  private sections = new Map<string, Promise<string | undefined>>();
  /** Outfmt 0 subject headings of the loaded run read or being read, by subject record index. */
  private headingReads = new Map<number, Promise<string>>();
  /** The made text of the loaded run (`madeText`): asked once, and again after a failure that is not the run's answer. */
  private madeRead: Promise<MadeText | undefined> | undefined;
  /** Its map, once made (the lists' `text`, `refresh`). */
  private madeMap: MadeMap | undefined;
  /** Its subjects' definition lines under a negative list, once made (`MadeText.seqIds`). */
  private madeSeqIds: Uint8Array | undefined;
  /** Which options take a value, of each mode and tool that the engine has described (one engine build: it does not change). */
  private readonly searchOptions = new Map<ProgramId, TakesValue>();
  private readonly toolOptions = new Map<string, TakesValue>();

  constructor(private readonly deps: ResultsDeps) {
    // A run that the screen shows may finish, or be cancelled, while it is selected. A completed
    // run whose results could not be read ('failed') is not read again at each change of the runs.
    deps.runs.subscribe((app) => {
      const { runId, phase } = this.state.get();
      if (runId === undefined) return;
      const run = app.runs.find((r) => r.snapshot.runId === runId);
      if (run === undefined) return;
      if (isToolRun(run)) {
        const hasOutputs = run.status === 'completed' || (run.status === 'failed' && run.record.exitStatus !== undefined);
        if (phase === 'unavailable' && hasOutputs) void this.open(runId);
        else if (phase === 'unavailable') this.set({ toolRun: run, message: unavailableMessage(run) });
        else if (phase === 'ready') this.set({ toolRun: run });
        return;
      }
      if (phase !== 'unavailable') return;
      if (run.status === 'completed') void this.open(runId);
      else this.set({ message: unavailableMessage(run) });
    });
  }

  /**
   * Shows the results of a run: the run's HSP records and outfmt 6 text are read once. Another
   * run starts without view filters, as with the selection and the sort orders; the same run
   * (opened again, or completing while it is shown) keeps them.
   */
  async open(runId: string): Promise<void> {
    const token = ++this.loadToken;
    const run = this.deps.runs.get().runs.find((r) => r.snapshot.runId === runId);
    this.rows = new Map();
    this.rowsByRank = new Map();
    this.scores = undefined;
    this.values = new Map();
    this.sections = new Map();
    this.headingReads = new Map();
    this.headingQueue.length = 0;
    this.madeHeadingQueue.length = 0;
    this.madeRead = undefined;
    this.madeMap = undefined;
    this.madeSeqIds = undefined;
    if (run === undefined) return;
    const filters = this.state.get().runId === runId ? this.state.get().filters : NO_FILTERS;
    if (isToolRun(run)) {
      const takesValue = this.toolOptions.get(run.snapshot.tool);
      const ready =
        isTerminal(run.status) &&
        (run.status === 'completed' || (run.status === 'failed' && run.record.exitStatus !== undefined));
      this.state.set({
        ...INITIAL,
        filters,
        runId,
        phase: ready ? 'ready' : 'unavailable',
        toolRun: run,
        ...(ready ? {} : { message: unavailableMessage(run) }),
        ...(takesValue === undefined ? {} : { takesValue }),
      });
      if (takesValue === undefined) this.describeToolOptions(token, run.snapshot.tool);
      return;
    }
    const takesValue = this.searchOptions.get(run.snapshot.program);
    if (run.status !== 'completed') {
      this.state.set({ ...INITIAL, filters, runId, phase: 'unavailable', message: unavailableMessage(run), ...(takesValue === undefined ? {} : { takesValue }) });
      if (takesValue === undefined) this.describeSearchOptions(token, run.snapshot.program);
      return;
    }
    this.state.set({ ...INITIAL, filters, runId, phase: 'loading', ...(takesValue === undefined ? {} : { takesValue }) });
    try {
      const [table, subjects, out6, description, diagnostics] = await Promise.all([
        this.deps.data.readHitTable(runId),
        this.deps.data.readSubjectTable(runId),
        this.deps.data.readOutput(runId, 6),
        this.deps.describe(run.snapshot.program),
        this.deps.data.readDiagnostics(runId),
      ]);
      if (token !== this.loadToken) return;
      const messages = run.record.messages;
      if (messages === undefined) throw new Error('the record of the run does not say where its messages went');
      const searched = searchedProgram(run) ?? run.snapshot.program;
      const program = programById(searched);
      const kinds = { query: program.query, subject: program.subject };
      const { argv, task, strategy } = run.snapshot;
      const limits = strategy === undefined ? hitLimits(argv, description.parameters, task) : hitLimitsOverStrategy(argv);
      const loaded: LoadedRun = {
        run,
        index: buildResultIndex(table),
        out6,
        subjectTable: subjects,
        description,
        limits,
        outfmt0Error: failedOutput(run, 0),
        tabularError: failedOutput(run, 6),
        diagnostics,
        messages,
        kinds,
        units: { query: residueUnit(kinds.query), subject: residueUnit(kinds.subject) },
        ...(run.snapshot.task === undefined ? {} : { task: run.snapshot.task }),
      };
      const queries = this.queryEntries(loaded, this.state.get().filters);
      const first = queries.find((q) => q.hsps > 0) ?? queries[0];
      const archive = archiveOf(run);
      this.state.set({
        ...this.state.get(),
        phase: 'ready',
        loaded,
        queries,
        takesValue: this.searchOptionsOf(run.snapshot.program, description),
        ...(archive !== undefined && 'unreadable' in archive ? { made: { phase: 'failed', reason: archive.unreadable, final: true } } : {}),
      });
      if (first !== undefined) this.selectQuery(first.qIdx);
    } catch (error) {
      if (token !== this.loadToken) return;
      this.set({ phase: 'failed', message: unreadableResults(run, error) });
      if (this.state.get().takesValue === undefined) this.describeSearchOptions(token, run.snapshot.program);
    }
  }

  /** Which options of a mode take a value, from its description, kept for the next run of the mode. */
  private searchOptionsOf(program: ProgramId, description: ProgramDescription): TakesValue {
    let takesValue = this.searchOptions.get(program);
    if (takesValue === undefined) {
      takesValue = searchTakesValue(description);
      this.searchOptions.set(program, takesValue);
    }
    return takesValue;
  }

  /** Sets which options of the mode of a run shown without results take a value (`token`), once the engine describes it. */
  private describeSearchOptions(token: number, program: ProgramId): void {
    this.deps.describe(program).then(
      (description) => {
        const takesValue = this.searchOptionsOf(program, description);
        if (token === this.loadToken) this.set({ takesValue });
      },
      // The results report the engine's errors; the command keeps its words.
      () => undefined,
    );
  }

  /** Sets which options of the tool of a run take a value (`token`): those of every tool when the engine cannot describe it. */
  private describeToolOptions(token: number, tool: string): void {
    const apply = (takesValue: TakesValue): void => {
      if (token === this.loadToken) this.set({ takesValue });
    };
    if (this.deps.describeTool === undefined) {
      apply(toolTakesValue(undefined));
      return;
    }
    this.deps.describeTool(tool).then(
      (description) => {
        const takesValue = toolTakesValue(description);
        this.toolOptions.set(tool, takesValue);
        apply(takesValue);
      },
      () => apply(toolTakesValue(undefined)),
    );
  }

  selectQuery(qIdx: number): void {
    const state = this.state.get();
    if (state.loaded === undefined) return;
    const group = state.loaded.index.queries.get(qIdx);
    const rounds = group === undefined ? [] : group.rounds.map((entry) => entry.round).filter((round) => round > 0);
    const round = group?.rounds[group.rounds.length - 1]?.round;
    this.set({ qIdx, rounds, round, sIdx: undefined, hsp: undefined, detail: undefined });
    this.refresh();
    const subject = this.state.get().subjects[0];
    if (subject !== undefined) this.selectSubject(subject.sIdx);
  }

  /** Switches the shown PSI-BLAST iteration round for the selected query. */
  selectRound(round: number): void {
    const state = this.state.get();
    if (state.loaded === undefined || state.qIdx === undefined) return;
    const group = state.loaded.index.queries.get(state.qIdx);
    if (group === undefined || !group.rounds.some((entry) => entry.round === round)) return;
    if (state.round === round) return;
    this.set({ round, sIdx: undefined, hsp: undefined, detail: undefined });
    this.refresh();
    const subject = this.state.get().subjects[0];
    if (subject !== undefined) this.selectSubject(subject.sIdx);
  }

  selectSubject(sIdx: number): void {
    this.set({ sIdx });
    this.refresh();
    const first = this.state.get().hsps[0];
    this.selectHsp(first?.id);
  }

  /** Selects an HSP of the loaded run; its query, round, and subject follow. */
  selectHsp(id: HspId | undefined): void {
    const state = this.state.get();
    if (id === undefined || state.loaded === undefined || id.runId !== state.runId) {
      this.set({ hsp: undefined, detail: undefined });
      return;
    }
    const row = this.rowOf(state.loaded, id.qIdx, id.round, id.rank);
    if (row === undefined) return;
    const table = state.loaded.index.table;
    const sIdx = table.sIdx[row]!;
    if (state.qIdx !== id.qIdx || state.round !== id.round || state.sIdx !== sIdx) {
      const group = state.loaded.index.queries.get(id.qIdx);
      const rounds = group === undefined ? [] : group.rounds.map((entry) => entry.round).filter((round) => round > 0);
      this.set({ qIdx: id.qIdx, rounds, round: id.round, sIdx });
      this.refresh();
    }
    if (sameHsp(this.state.get().hsp, id) && this.state.get().detail !== undefined) return;
    this.set({ hsp: id });
    void this.loadDetail(state.loaded, id, row);
  }

  /**
   * Applies the view filters. A query filter that hides the selected query moves the selection
   * to the first query listed (as a subject filter does for subjects); none listed, none selected.
   */
  setFilters(filters: ViewFilters): void {
    const state = this.state.get();
    if (state.loaded === undefined) {
      this.set({ filters });
      return;
    }
    const queries = this.queryEntries(state.loaded, filters);
    this.set({ filters, queries });
    if (!queries.some((query) => query.qIdx === state.qIdx)) {
      const first = queries[0];
      if (first !== undefined) this.selectQuery(first.qIdx);
      else {
        this.set({ qIdx: undefined, rounds: [], round: undefined, sIdx: undefined, hsp: undefined, detail: undefined });
        this.refresh();
      }
      return;
    }
    this.refresh();
    this.keepSelection();
  }

  setSubjectSort(subjectSort: SortSpec<SubjectSortKey>): void {
    this.set({ subjectSort });
    this.refresh();
  }

  setHspSort(hspSort: SortSpec<HspSortKey>): void {
    const state = this.state.get();
    const loaded = state.loaded;
    if (loaded === undefined || state.qIdx === undefined || state.hsps.length === 0) {
      this.set({ hspSort });
      return;
    }
    const byRow = new Map(state.hsps.map((entry) => [entry.row, entry]));
    const rows = state.ranges.map((range) => range.row);
    const hsps = sortHsps(rows, hspSort, loaded.index.table).map((row) => byRow.get(row) ?? this.hspEntry(loaded, row));
    this.set({ hspSort, hsps });
  }

  /** The outfmt 6 row of a table row of the loaded run, split into its fields. */
  row(row: number, loaded: LoadedRun = this.state.get().loaded!): Outfmt6Row {
    let fields = this.rows.get(row);
    if (fields === undefined) {
      const range = out6Range(loaded.index.table, row);
      if (range === undefined) throw new Error(`HSP row ${row} has no outfmt 6 row`);
      fields = splitOutfmt6Row(decoder.decode(loaded.out6.subarray(range[0], range[1])));
      this.rows.set(row, fields);
    }
    return fields;
  }

  /**
   * What the FASTA files of HSPs of the loaded run take of them (application/sequence-files.ts), without reading anything:
   * their subjects as the results show them, and their coordinates on them. Throws for an HSP that it does not have.
   */
  hitSources(ids: readonly HspId[]): readonly HitSource[] {
    const { loaded } = this.state.get();
    if (loaded === undefined) throw new Error('no run is shown, so it has no HSPs to take');
    const { snapshot, record } = loaded.run;
    const { table } = loaded.index;
    const run = hitRun(loaded.run);
    const foundAs = foundQueries(runInputRecords(loaded.run, 'query'), record.shownIds);
    const unit = residueUnit(loaded.kinds.subject);
    // One object for each subject, which its HSPs share.
    const made = new Map<number, HitRecord>();
    const subjectOf = (position: number, row: number): HitRecord => {
      let found = made.get(position);
      if (found === undefined) {
        const own = runInputRecord(loaded.run, 'subject', position);
        if (own === undefined) {
          // The subject of a database: as the outputs show it.
          found = { position, id: this.row(row, loaded).sseqid, length: table.subjectLength[row]!, unit };
        } else {
          const id = recordName(own.id, 'subject', position, record.shownIds);
          const query = foundAs(position);
          found =
            query === undefined
              ? { position, id, length: own.length, unit }
              : { position, id, length: subjectLength(own.length, position, record.shownIds), unit, foundAs: query };
        }
        made.set(position, found);
      }
      return found;
    };
    return ids.map((id) => {
      const row = id.runId === snapshot.runId ? this.rowOf(loaded, id.qIdx, id.round, id.rank) : undefined;
      if (row === undefined) throw new RangeError(`run ${snapshot.number} has no HSP ${hspLabel(id.qIdx, id.rank)}${id.round === 0 ? '' : ` in round ${id.round}`}`);
      return {
        id: { runId: id.runId, qIdx: id.qIdx, round: id.round, rank: id.rank },
        run,
        subject: subjectOf(table.sIdx[row]!, row),
        coordinates: { s_start: table.sStart[row]!, s_end: table.sEnd[row]! },
      };
    });
  }

  /**
   * What the CSV file of the Descriptions takes of subjects of the shown list, or of the table of a pattern occurrence
   * (`occurrence`), in the order given (application/sequence-files.ts): the texts of their cells as they are now, and their
   * descriptions, each read when it is asked (`title`), whatever is shown meanwhile, also another run. One that cannot be
   * read, or not made for a reason that is not the run's answer (`NotMadeError`: a cancel), rejects.
   */
  descriptions(sIdxs: readonly number[], occurrence?: number): DescriptionsSource {
    const { loaded, qIdx, round, subjects, occurrences } = this.state.get();
    if (loaded === undefined) throw new Error('no run is shown, so it has no Descriptions to take');
    const listed = occurrence === undefined ? subjects : occurrences.find((one) => one.occurrence === occurrence)?.subjects;
    const entries = new Map(listed?.map((entry) => [entry.sIdx, entry]));
    // A subject's heading is the round's, whichever occurrence's table it is in (`listSubjects`).
    const groups = new Map(queryRound(loaded.index.queries.get(qIdx ?? -1), round)?.subjects.map((group) => [group.sIdx, group]));
    const token = this.loadToken;
    const reads = this.headingReads;
    let made: Promise<MadeText | { readonly failed: string }> | undefined;
    // The shown run's, which a request makes again after a failure that is not the run's answer, as a section's; the file has
    // its own of a run that is left before it is made.
    const make = async () => (token === this.loadToken ? await this.madeText(loaded, true) : undefined) ?? (await this.makeText(undefined, loaded))!;
    // Asked once for the file.
    const madeOnce = () =>
      (made ??= make().catch((error: unknown) => {
        if (error instanceof NotMadeError) return { failed: failureText(error).message };
        throw error;
      }));
    const title = async (sIdx: number, row: number): Promise<DescriptionTitle> => {
      const stored = out0SubjectRange(loaded.index.table, row);
      if (stored !== undefined) return { title: stored[1] > stored[0] ? headingLine(await this.headingRead(loaded, sIdx, stored, undefined, reads)) : '' };
      const text = await madeOnce();
      if ('failed' in text) return { missing: notShown(text.failed) };
      const missing = noMadeHeading(loaded, text.map, text.seqIds, row);
      if (missing !== undefined) return { missing };
      return { title: headingLine(await this.headingRead(loaded, sIdx, [text.map.headingStart[row]!, text.map.headingEnd[row]!], text.id, reads)) };
    };
    return {
      run: hitRun(loaded.run),
      rows: sIdxs.map((sIdx) => {
        const [entry, group] = [entries.get(sIdx), groups.get(sIdx)];
        if (entry === undefined || group === undefined) throw new RangeError(`the Descriptions of run ${loaded.run.snapshot.number} do not list subject ${sIdx}`);
        const row = headingRow(loaded.index.table, group);
        return { id: entry.first.sseqid, length: entry.length, values: entry.values?.text, title: () => title(sIdx, row) };
      }),
    };
  }

  /**
   * Every HSP of the subjects in the selected query and round, whatever the view filters show: a subject's file has all of
   * its HSPs; with `occurrence`, those of that pattern occurrence of a PHI-BLAST round alone. The subjects in the order
   * given, the HSPs of each in the engine's order; none for a subject without HSPs there.
   * One pass over the query's subjects, however many are asked for.
   */
  hspIdsOfSubjects(sIdxs: readonly number[], occurrence?: number): readonly HspId[] {
    const { loaded, qIdx, round } = this.state.get();
    if (loaded === undefined || qIdx === undefined) return [];
    const { table } = loaded.index;
    const { runId } = loaded.run.snapshot;
    const shown = queryRound(loaded.index.queries.get(qIdx), round);
    const group = occurrence === undefined ? shown : shown?.occurrences.find((one) => one.occurrence === occurrence);
    const groups = new Map(group?.subjects.map((subject) => [subject.sIdx, subject.rows]));
    return sIdxs.flatMap((sIdx) => (groups.get(sIdx) ?? []).map((row) => ({ runId, qIdx, round: table.round[row]!, rank: table.rank[row]! })));
  }

  /**
   * The outfmt 0 section of an HSP of the loaded run (its score lines and alignment), as written (a run
   * made with `-html`: the text that the HTML shows, `readOutfmt0`): the stored outfmt 0's, else the made text's
   * (`madeText`); undefined for an HSP that neither shows, or of another run. It rejects where the made text could
   * not be made (`ResultsState.made`), and makes it again after a failure that is not the run's answer (`madeText`). Each
   * section is read once per run (the Alignments read the Ranges that come into view); a read that fails is tried again
   * at the next request.
   */
  readSection(id: HspId): Promise<string | undefined> {
    const state = this.state.get();
    const loaded = state.loaded;
    if (loaded === undefined || id.runId !== state.runId) return Promise.resolve(undefined);
    const key = `${id.qIdx}:${id.round}:${id.rank}`;
    let read = this.sections.get(key);
    if (read === undefined) {
      const sections = this.sections;
      const row = this.rowOf(loaded, id.qIdx, id.round, id.rank);
      const range = row === undefined ? undefined : out0Range(loaded.index.table, row);
      read =
        range !== undefined
          ? this.readOutfmt0(loaded, range)
          : row === undefined
            ? Promise.resolve(undefined)
            : this.madeRange(loaded, row, 'section', true).then((made) => (made === undefined ? undefined : this.readOutfmt0(loaded, made.range, made.id)));
      sections.set(key, read);
      read.catch(() => {
        if (sections.get(key) === read) sections.delete(key);
      });
    }
    return read;
  }

  /**
   * Reads the outfmt 0 headings of subjects of the selected query (the rows in view of the
   * subject list), once per subject: the stored outfmt 0's at once, else the made text's (`madeText`, asked by the
   * first subject that the stored one does not show), by their own reader (`readMadeHeadings`).
   */
  requestHeadings(sIdxs: readonly number[]): void {
    const state = this.state.get();
    if (state.loaded === undefined) return;
    for (const sIdx of sIdxs) {
      if (!state.headings.get(sIdx) && !this.headingQueue.includes(sIdx) && !this.madeHeadingQueue.some(([made]) => made === sIdx)) {
        this.headingQueue.push(sIdx);
      }
    }
    // A reader of a run shown before stops at its next read, and leaves the queue to this one.
    if (this.headingReader !== this.loadToken) void this.readHeadings(this.loadToken);
  }

  /**
   * Makes the made text of the loaded run again after a failure that is not the run's answer (`MadeTextState.final`): a
   * cancel of its job, or a failure of the page's side (the notice's Try again); the lists then read the headings in view.
   * Nothing while the text is made or being made, before it is first asked, or after the run's answer.
   */
  retryMade(): void {
    const { loaded, made } = this.state.get();
    if (loaded === undefined || made?.phase !== 'failed' || made.final) return;
    this.madeText(loaded, true).catch(() => undefined);
  }

  private async readHeadings(token: number): Promise<void> {
    this.headingReader = token;
    try {
      while (this.headingQueue.length > 0 && token === this.loadToken) {
        const batch = this.headingQueue.splice(0, 40);
        const state = this.state.get();
        const loaded = state.loaded;
        const roundGroup = state.qIdx === undefined ? undefined : queryRound(loaded?.index.queries.get(state.qIdx), state.round);
        if (loaded === undefined || roundGroup === undefined) break;
        const rows = new Map<number, number>();
        for (const sIdx of batch) {
          const subject = roundGroup.subjects.find((s) => s.sIdx === sIdx);
          if (subject !== undefined) rows.set(sIdx, headingRow(loaded.index.table, subject));
        }
        // The stored outfmt 0's headings are read here; those that the made text holds wait for it on their own.
        const read = new Map<number, string>();
        for (const [sIdx, row] of rows) {
          if (token !== this.loadToken) break;
          if (out0SubjectRange(loaded.index.table, row) === undefined) {
            if (!this.madeHeadingQueue.some(([made]) => made === sIdx)) this.madeHeadingQueue.push([sIdx, row]);
            continue;
          }
          // A heading that cannot be read leaves its description empty; the others are read.
          const heading = await this.readHeading(loaded, sIdx, row).catch(() => undefined);
          if (heading !== undefined && heading !== state.headings.get(sIdx)) read.set(sIdx, heading);
        }
        if (token !== this.loadToken) break;
        if (read.size > 0) this.set({ headings: new Map([...this.state.get().headings, ...read]) });
        if (this.madeHeadingQueue.length > 0 && this.madeHeadingReader !== token) void this.readMadeHeadings(token);
      }
    } catch {
      // A heading that cannot be read leaves the description empty; the detail reports read errors.
    } finally {
      if (this.headingReader === token) {
        this.headingReader = undefined;
        this.headingQueue.length = 0;
      }
    }
  }

  /**
   * Reads the headings that the made text holds (`madeHeadingQueue`), once it is made (`madeText`, asked by the first):
   * only this reader waits for it. A heading that cannot be read leaves its description empty (the made text's failure
   * is `made`).
   */
  private async readMadeHeadings(token: number): Promise<void> {
    this.madeHeadingReader = token;
    try {
      while (this.madeHeadingQueue.length > 0 && token === this.loadToken) {
        const loaded = this.state.get().loaded;
        if (loaded === undefined) break;
        const read = new Map<number, string>();
        for (const [sIdx, row] of this.madeHeadingQueue.splice(0, 40)) {
          if (token !== this.loadToken) break;
          const heading = await this.readHeading(loaded, sIdx, row).catch(() => undefined);
          if (heading !== undefined) read.set(sIdx, heading);
        }
        if (token !== this.loadToken) break;
        if (read.size > 0) this.set({ headings: new Map([...this.state.get().headings, ...read]) });
      }
    } finally {
      if (this.madeHeadingReader === token) {
        this.madeHeadingReader = undefined;
        this.madeHeadingQueue.length = 0;
      }
    }
  }

  /** The table row of an HSP of the loaded run (its query round's rows by rank, made once), or undefined. */
  private rowOf(loaded: LoadedRun, qIdx: number, round: number, rank: number): number | undefined {
    const table = loaded.index.table;
    const key = `${qIdx}:${round}`;
    let rows = this.rowsByRank.get(key);
    if (rows === undefined) {
      const roundGroup = loaded.index.queries.get(qIdx)?.rounds.find((entry) => entry.round === round);
      if (roundGroup === undefined) return undefined;
      rows = new Int32Array(roundGroup.hspCount).fill(-1);
      for (const subject of roundGroup.subjects) {
        for (const row of subject.rows) if (table.rank[row]! >= 0 && table.rank[row]! < rows.length) rows[table.rank[row]!] = row;
      }
      this.rowsByRank.set(key, rows);
    }
    const row = rank >= 0 && rank < rows.length ? rows[rank]! : -1;
    return row >= 0 && table.qIdx[row] === qIdx && table.round[row] === round && table.rank[row] === rank ? row : undefined;
  }

  /**
   * The outfmt 0 bytes of a range of the loaded run as text, of its stored outfmt 0 or of the made text (`made`). A run
   * made with `-html` has NCBI's HTML there;
   * the viewer shows the text that a browser displays (as its HTML tokenizer reads it: `htmlShownText`), the
   * one place that reads outfmt 0 ranges. The stored bytes and the export stay as written. `htmlShownText`
   * and its table of named character references are loaded here, while the range is read, so that only a
   * run made with `-html` loads them (domain/outfmt0-html.ts).
   */
  private readOutfmt0(loaded: LoadedRun, range: readonly [number, number], made?: string): Promise<string> {
    // The stored outfmt 0, or the made text (`made`: its tool output's id), whose ranges are of the same kind.
    const bytes =
      made === undefined
        ? this.deps.data.readOutputRange(loaded.run.snapshot.runId, 0, range[0], range[1])
        : this.deps.data.readToolOutputRange(made, 'stdout', range[0], range[1]);
    const read = bytes.then((bytes) => decoder.decode(bytes));
    if (!flagGiven(loaded.run.snapshot.argv, '-html')) return read;
    return Promise.all([read, import('../domain/outfmt0-html')]).then(([text, { htmlShownText }]) => htmlShownText(text));
  }

  /**
   * A subject's outfmt 0 heading (the same in every query), read once per run from the heading
   * before `row`'s section (`headingRow`'s in the lists): the selected HSP's detail and the lists that show headings share it.
   * The stored outfmt 0's, else the made text's (`madeText`); undefined where neither shows the
   * subject for that row's query, or where the made one is not shown (a negative list, `madeRange`). It does not make the
   * text again after a failure: the lists ask for the headings in view at every change of the state.
   */
  private readHeading(loaded: LoadedRun, sIdx: number, row: number): Promise<string | undefined> {
    const known = this.state.get().headings.get(sIdx);
    if (known) return Promise.resolve(known);
    const range = out0SubjectRange(loaded.index.table, row);
    // The empty heading of a skipped alignment is that row's alone: another row can have the subject's.
    if (range !== undefined) return range[1] > range[0] ? this.headingRead(loaded, sIdx, range) : Promise.resolve('');
    const token = this.loadToken;
    return this.madeRange(loaded, row, 'heading', false).then((made) =>
      made === undefined || token !== this.loadToken ? undefined : this.headingRead(loaded, sIdx, made.range, made.id),
    );
  }

  /** Reads a subject's heading from a range of outfmt 0 (stored, or the made text's `made`), once per run (`reads`: the run's). */
  private headingRead(loaded: LoadedRun, sIdx: number, range: readonly [number, number], made?: string, reads = this.headingReads): Promise<string> {
    let read = reads.get(sIdx);
    if (read === undefined) {
      read = this.readOutfmt0(loaded, range, made);
      reads.set(sIdx, read);
      // A read that fails is tried again at the next request.
      read.catch(() => {
        if (reads.get(sIdx) === read) reads.delete(sIdx);
      });
    }
    return read;
  }

  /**
   * The outfmt 0 text that blast_formatter makes from the loaded run's archive (`ResultsDeps.alignments`, with the largest
   * hit list of one query or round of its records, `largestHitList`), read in pieces into its index (`MadeOutfmt0Indexer`)
   * and matched to the records once (`mapMadeOutfmt0`); no copy of it stays on the page. Asked once per run: a failure
   * that is the run's answer (`NotMadeError`) stays, another is asked again at the next request that may make it again
   * (`again`: a section's read, not a heading's). A run whose archive blast_formatter cannot
   * read has its answer when it is opened (`archiveOf`): no job is asked. Undefined for a run left meanwhile (`loadToken`):
   * it gets nothing of this one's text.
   */
  private madeText(loaded: LoadedRun, again: boolean): Promise<MadeText | undefined> {
    if (this.madeRead !== undefined) return this.madeRead;
    const before = this.state.get().made;
    if (before?.phase === 'failed' && (!again || before.final)) return Promise.reject(new (before.final ? NotMadeError : Error)(before.reason));
    const token = this.loadToken;
    const read = this.makeText(token, loaded);
    this.madeRead = read;
    this.set({ made: { phase: 'making' } });
    if (before?.phase === 'failed') this.refresh();
    read.then(
      (made) => {
        if (made === undefined || token !== this.loadToken) return;
        this.madeMap = made.map;
        this.madeSeqIds = made.seqIds;
        this.set({ made: { phase: 'ready' } });
        this.refresh();
        // The selected HSP's detail that failed with the text before is read again.
        const { hsp, detail } = this.state.get();
        const row = hsp === undefined ? undefined : this.rowOf(loaded, hsp.qIdx, hsp.round, hsp.rank);
        if (hsp !== undefined && row !== undefined && detail?.state === 'failed' && sameHsp(detail.id, hsp)) void this.loadDetail(loaded, hsp, row);
      },
      (error: unknown) => {
        if (token !== this.loadToken) return;
        const final = error instanceof NotMadeError;
        if (!final && this.madeRead === read) this.madeRead = undefined;
        this.set({ made: { phase: 'failed', reason: failureText(error).message, final } });
        this.refresh();
      },
    );
    return read;
  }

  /** Whether the run that `token` was given for is no longer the loaded one; never without a token. */
  private isLeft(token: number | undefined): boolean {
    return token !== undefined && token !== this.loadToken;
  }

  /** Has the text made and maps it; with `token`, undefined once the run is left. */
  private async makeText(token: number | undefined, loaded: LoadedRun): Promise<MadeText | undefined> {
    // A cancel of its job (`Coordinator.cancelFormat`: the Cancel of the notice or the Alignments) is said in words of its
    // own, not in those of the job's run id (review MAIN N2); it is not the run's answer, so a later request makes it again.
    const made = await this.deps.alignments(loaded.run.snapshot.runId, largestHitList(loaded.index)).catch((error: unknown) => {
      throw error instanceof RunCancelledError ? new Error(MADE_CANCELLED) : error;
    });
    const indexer = new MadeOutfmt0Indexer(flagGiven(loaded.run.snapshot.argv, '-html'));
    const read = (start: number) =>
      start < made.stdoutSize ? this.deps.data.readToolOutputRange(made.id, 'stdout', start, Math.min(made.stdoutSize, start + MADE_PIECE)) : undefined;
    // The Data worker reads the next piece while this one is indexed; every read asked is awaited.
    let next = this.isLeft(token) ? undefined : read(0);
    for (let start = 0; next !== undefined; start += MADE_PIECE) {
      const piece = await next;
      if (this.isLeft(token)) return undefined;
      next = read(start + MADE_PIECE);
      indexer.push(piece);
    }
    if (this.isLeft(token)) return undefined;
    const map = mapMadeOutfmt0(indexer.end(), loaded.index);
    const seqIds = made.seqIds === undefined ? undefined : await this.readSeqIds(token, loaded, made.seqIds);
    if (this.isLeft(token)) return undefined;
    return { id: made.id, map, seqIds };
  }

  /** Each table row's definition lines from blast_formatter's Seq-id rows (`MadeOutput.seqIds`), read in pieces as the text is. */
  private async readSeqIds(token: number | undefined, loaded: LoadedRun, seqIds: NonNullable<MadeOutput['seqIds']>): Promise<Uint8Array | undefined> {
    const reader = new SeqIdsReader();
    for (let start = 0; start < seqIds.stdoutSize; start += MADE_PIECE) {
      if (this.isLeft(token)) return undefined;
      reader.push(await this.deps.data.readToolOutputRange(seqIds.id, 'stdout', start, Math.min(seqIds.stdoutSize, start + MADE_PIECE)));
    }
    const rows = reader.end();
    return rows === undefined ? undefined : mapSeqIds(rows, loaded.index);
  }

  /**
   * Where the made text holds the heading or the section of `row` (`madeText`), or undefined: it holds none (it does not
   * match the subject's records), the run was left, or the heading is not shown (`withheld`).
   */
  private async madeRange(
    loaded: LoadedRun,
    row: number,
    part: 'heading' | 'section',
    again: boolean,
  ): Promise<{ readonly id: string; readonly range: readonly [number, number] } | undefined> {
    const made = await this.madeText(loaded, again);
    if (made === undefined) return undefined;
    const { map } = made;
    const [start, end] = part === 'heading' ? [map.headingStart[row]!, map.headingEnd[row]!] : [map.sectionStart[row]!, map.sectionEnd[row]!];
    if (start < 0 || (part === 'heading' && noMadeHeading(loaded, map, made.seqIds, row) !== undefined)) return undefined;
    return { id: made.id, range: [start, end] };
  }

  /** Where the text of `row`'s section, or of its subject's heading (`heading`), comes from, and why there is none. */
  private textOf(loaded: LoadedRun, row: number, heading: boolean): { readonly text: TextSource; readonly noHeading?: string } {
    const table = loaded.index.table;
    if ((heading ? out0SubjectRange(table, row) : out0Range(table, row)) !== undefined) return { text: 'stored' };
    const map = this.madeMap;
    if (map !== undefined) {
      if (!heading) return map.sectionStart[row]! < 0 ? { text: 'missing', noHeading: notShown(UNMATCHED) } : { text: 'made' };
      const noHeading = noMadeHeading(loaded, map, this.madeSeqIds, row);
      return { text: map.headingStart[row]! < 0 ? 'missing' : 'made', ...(noHeading === undefined ? {} : { noHeading }) };
    }
    const made = this.state.get().made;
    return made?.phase === 'failed' ? { text: 'missing', noHeading: notShown(made.reason) } : { text: 'making' };
  }

  /**
   * The subjects' values of a query round (or of a PHI-BLAST pattern occurrence of it) of the loaded run, by subject
   * record index, read from its lines once.
   */
  private valuesOf(loaded: LoadedRun, qIdx: number, round: number, occurrence = 0): ReadonlyMap<number, SubjectValues> {
    const key = `${qIdx}:${round}:${occurrence}`;
    let values = this.values.get(key);
    if (values === undefined) {
      values = subjectValues(loaded.subjectTable, qIdx, round, occurrence);
      this.values.set(key, values);
    }
    return values;
  }

  /** Recomputes the lists from the selection, the filters and the sort orders. */
  private refresh(): void {
    const state = this.state.get();
    const loaded = state.loaded;
    if (loaded === undefined || state.qIdx === undefined) {
      this.set({
        subjects: [],
        occurrences: [],
        hsps: [],
        ranges: [],
        hidden: { subjects: 0, hsps: 0 },
        queryTotals: undefined,
        atSubjectLimit: false,
        outfmt0Subjects: 0,
        madeUnmatched: 0,
        withheldHeadings: 0,
      });
      return;
    }
    const { table } = loaded.index;
    const query = queryRound(loaded.index.queries.get(state.qIdx), state.round);
    if (query === undefined) {
      this.set({
        subjects: [],
        occurrences: [],
        hsps: [],
        ranges: [],
        hidden: { subjects: 0, hsps: 0 },
        queryTotals: { subjects: 0, hsps: 0 },
        atSubjectLimit: false,
        outfmt0Subjects: 0,
        madeUnmatched: 0,
        withheldHeadings: 0,
      });
      return;
    }
    const qIdx = state.qIdx;
    const unfiltered = new Map(query.subjects.map((subject) => [subject.sIdx, subject]));
    const { subjects, filtered } = this.listSubjects(loaded, query, unfiltered, this.valuesOf(loaded, qIdx, query.round), state);
    // PHI-BLAST's round: each pattern occurrence's table lists its own subjects, their rows of NCBI's table for the
    // occurrence (stream 15, the engine's), and their order in it (NCBI's outfmt 0 has a table per occurrence).
    const occurrences = query.occurrences.map((group) => ({
      occurrence: group.occurrence,
      ...(group.position === undefined ? {} : { position: group.position }),
      subjects: this.listSubjects(loaded, group, unfiltered, this.valuesOf(loaded, qIdx, query.round, group.occurrence), state).subjects,
      total: group.subjects.length,
    }));
    const selected = subjects.find((s) => s.sIdx === state.sIdx);
    const hsps = selected === undefined ? [] : selected.rows.map((row) => this.hspEntry(loaded, row));
    const ranges = selected === undefined ? [] : this.rangeEntries(loaded, unfiltered.get(selected.sIdx)!, new Set(selected.rows));
    const limit = loaded.limits.maxTargetSeqs;
    // What the notice says of the made text: the query's subjects that it could not be matched to, or whose heading it withholds.
    let madeUnmatched = 0;
    let withheldHeadings = 0;
    if (this.madeMap !== undefined) {
      for (const subject of query.subjects) {
        const { text, noHeading } = this.textOf(loaded, headingRow(table, subject), true);
        if (text === 'missing') madeUnmatched++;
        else if (text === 'made' && noHeading !== undefined) withheldHeadings++;
      }
    }
    this.set({
      madeUnmatched,
      withheldHeadings,
      subjects,
      occurrences,
      hsps,
      ranges,
      hidden: { subjects: filtered.hiddenSubjects, hsps: filtered.hiddenHsps },
      queryTotals: { subjects: query.subjects.length, hsps: query.hspCount },
      // The hit list limit is the round's, a PHI-BLAST round's too: NCBI cuts the query's one hit list at the limit and only
      // then splits it by pattern occurrence (NCBI's `PHIBlast_HSPResultsSplit`, blast_hits.c:3571-3632).
      atSubjectLimit: limit !== undefined && query.subjects.length > 0 && query.subjects.length >= limit,
      outfmt0Subjects: query.subjects.filter((s) => out0SubjectRange(table, headingRow(table, s)) !== undefined).length,
    });
  }

  /** After a filter change, keeps the selected HSP if it is still shown, else selects the first shown. */
  private keepSelection(): void {
    const state = this.state.get();
    if (state.hsps.some((hsp) => sameHsp(hsp.id, state.hsp))) return;
    const subject = state.subjects.find((s) => s.sIdx === state.sIdx) ?? state.subjects[0];
    if (subject === undefined) {
      this.set({ sIdx: undefined, hsps: [], ranges: [], hsp: undefined, detail: undefined });
      return;
    }
    this.selectSubject(subject.sIdx);
  }

  /**
   * The subjects of `group` (a round, or a PHI-BLAST occurrence of one) that pass the view filters, in the subject
   * sort order, each with its row of NCBI's table for `group` (`values`) and its place in the group's engine order. Its
   * heading is the subject's, whichever occurrence of the round (`round`: its subjects) outfmt 0 shows it in.
   */
  private listSubjects(
    loaded: LoadedRun,
    query: Pick<RoundGroup, 'subjects'>,
    round: ReadonlyMap<number, SubjectGroup>,
    values: ReadonlyMap<number, SubjectValues>,
    state: ResultsState,
  ): { subjects: SubjectEntry[]; filtered: FilteredQuery } {
    const { table } = loaded.index;
    const subjectRecords = runInputRecords(loaded.run, 'subject');
    const byScore = state.filters.maxEValue !== undefined || state.filters.minBitScore !== undefined;
    if (byScore) this.scores ??= shownScores(table, loaded.out6);
    const filtered = filterQuery(query, state.filters, this.scores ?? table, ({ sIdx, rows }) => {
      const { sseqid } = this.row(rows[0]!);
      // A database's subject is no record of the run's input: its row shows only the sseqid, no name made from its number.
      return sIdx < subjectRecords.count ? [recordName(recordId(subjectRecords, sIdx), 'subject', sIdx, loaded.run.record.shownIds), sseqid] : [sseqid];
    });
    const order = new Map(query.subjects.map((subject, i) => [subject.sIdx, i + 1]));
    // The list shows the values of all HSPs of a subject, whatever the filters hide, and sorts by them.
    const unfiltered = new Map(query.subjects.map((subject) => [subject.sIdx, subject]));
    const shown = new Map(filtered.subjects.map((subject) => [subject.sIdx, subject]));
    const sorted = sortSubjects(
      filtered.subjects.map((subject) => unfiltered.get(subject.sIdx)!),
      state.subjectSort,
      table,
      (sIdx) => {
        const recordLength = sIdx < subjectRecords.count ? subjectRecords.lengths[sIdx] : undefined;
        if (recordLength !== undefined) return subjectLength(recordLength, sIdx, loaded.run.record.shownIds);
        const first = unfiltered.get(sIdx)?.rows[0];
        return first === undefined ? 0 : (table.subjectLength[first] ?? 0);
      },
      values,
    );
    const subjects = sorted.map((all) =>
      this.subjectEntry(loaded, shown.get(all.sIdx)!, all, round.get(all.sIdx)!, order.get(all.sIdx)!, values.get(all.sIdx), state.hspSort),
    );
    return { subjects, filtered };
  }

  private subjectEntry(
    loaded: LoadedRun,
    shown: SubjectGroup,
    all: SubjectGroup,
    round: SubjectGroup,
    order: number,
    values: SubjectValues | undefined,
    hspSort: SortSpec<HspSortKey>,
  ): SubjectEntry {
    const record: RecordKey | undefined = runInputRecord(loaded.run, 'subject', shown.sIdx);
    const first = all.rows[0]!;
    const firstRow = this.row(first);
    return {
      sIdx: shown.sIdx,
      recordId: record?.id ?? firstRow.sseqid,
      length: record === undefined ? (loaded.index.table.subjectLength[first] ?? 0) : subjectLength(record.length, shown.sIdx, loaded.run.record.shownIds),
      order,
      first: firstRow,
      values,
      hspCount: all.rows.length,
      rows: sortHsps(shown.rows, hspSort, loaded.index.table),
      ...this.textOf(loaded, headingRow(loaded.index.table, round), true),
      atHspLimit: loaded.limits.maxHsps !== undefined && all.rows.length >= loaded.limits.maxHsps,
    };
  }

  /** The subject's HSPs in the engine's order, numbered among all of them, that the view filters show. */
  private rangeEntries(loaded: LoadedRun, subject: SubjectGroup, shown: ReadonlySet<number>): readonly RangeEntry[] {
    const { table } = loaded.index;
    const runId = loaded.run.snapshot.runId;
    return subject.rows.flatMap((row, i) => {
      if (!shown.has(row)) return [];
      const [from, to] = subjectSpan(table, row);
      return [
        {
          id: { runId, qIdx: table.qIdx[row]!, round: table.round[row]!, rank: table.rank[row]! },
          row,
          n: i + 1,
          from,
          to,
          text: this.textOf(loaded, row, false).text,
        },
      ];
    });
  }

  private hspEntry(loaded: LoadedRun, row: number): HspEntry {
    const { table } = loaded.index;
    // Frames belong to the translated roles only (docs/web/results_columns.md "Frames": TBLASTN
    // and TBLASTX): the engine's BLASTP records carry frame 1 for both sequences.
    const program = searchedProgram(loaded.run);
    const queryFrame = translates(program, loaded.kinds.query) ? frame(table.queryFrame, row) : undefined;
    const subjectFrame = translates(program, loaded.kinds.subject) ? frame(table.subjectFrame, row) : undefined;
    return {
      row,
      id: { runId: loaded.run.snapshot.runId, qIdx: table.qIdx[row]!, round: table.round[row]!, rank: table.rank[row]! },
      fields: this.row(row),
      orientation: orientation(table, row, loaded.kinds),
      ...(queryFrame === undefined ? {} : { queryFrame }),
      ...(subjectFrame === undefined ? {} : { subjectFrame }),
    };
  }

  private queryEntries(loaded: LoadedRun, filters: ViewFilters): readonly QueryEntry[] {
    const text = (filters.queryText ?? '').toLowerCase();
    const entries: QueryEntry[] = [];
    const records = runInputRecords(loaded.run, 'query');
    if (records.count > 0) {
      const { shownIds } = loaded.run.record;
      // All names in one search; only the names of the queries with hits, one by one, where those alone are listed.
      const found = text === '' || filters.queriesWithHitsOnly ? undefined : queriesWithText(records, text, shownIds);
      for (let qIdx = 0; qIdx < records.count; qIdx++) {
        const group = loaded.index.queries.get(qIdx);
        if (filters.queriesWithHitsOnly && group === undefined) continue;
        if (found !== undefined && found[qIdx] !== 1) continue;
        const id = recordName(recordId(records, qIdx), 'query', qIdx, shownIds);
        if (found === undefined && text !== '' && !id.toLowerCase().includes(text)) continue;
        entries.push({ qIdx, id, length: records.lengths[qIdx]!, subjects: group?.subjects.length ?? 0, hsps: group?.hspCount ?? 0 });
      }
      return entries;
    }
    const queryFile = loaded.run.snapshot.queryFile;
    if (queryFile === undefined) return entries;
    if (loaded.index.queries.size === 0) {
      if (filters.queriesWithHitsOnly) return entries;
      const id = queryFile.name;
      if (text !== '' && !id.toLowerCase().includes(text)) return entries;
      entries.push({ qIdx: 0, id, length: 0, subjects: 0, hsps: 0 });
      return entries;
    }
    for (const [qIdx, group] of loaded.index.queries) {
      const first = group.subjects[0]?.rows[0];
      const id = first === undefined ? queryFile.name : this.row(first, loaded).qseqid;
      if (text !== '' && !id.toLowerCase().includes(text)) continue;
      const length = first === undefined ? 0 : (loaded.index.table.queryLength[first] ?? 0);
      entries.push({ qIdx, id, length, subjects: group.subjects.length, hsps: group.hspCount });
    }
    return entries;
  }

  /** Reads the HSP's row, subject heading and section; drops the answer if the selection moved on. */
  private async loadDetail(loaded: LoadedRun, id: HspId, row: number): Promise<void> {
    const table = loaded.index.table;
    const range6 = out6Range(table, row);
    const rowText = range6 === undefined ? undefined : decoder.decode(loaded.out6.subarray(range6[0], range6[1]));
    this.set({ detail: { id, state: 'loading', ...(rowText === undefined ? {} : { row: rowText }) } });
    try {
      // The section first: its read may make the made text again, which the heading's then waits for.
      const section = this.readSection(id);
      const [heading, text] = await Promise.all([this.readHeading(loaded, table.sIdx[row]!, row), section]);
      if (!sameHsp(this.state.get().hsp, id)) return;
      this.set({
        detail: {
          id,
          state: 'ready',
          ...(rowText === undefined ? {} : { row: rowText }),
          ...(heading === undefined ? {} : { heading }),
          ...(text === undefined ? {} : { section: text }),
        },
      });
    } catch (error) {
      if (!sameHsp(this.state.get().hsp, id)) return;
      this.set({ detail: { id, state: 'failed', ...(rowText === undefined ? {} : { row: rowText }), error: failureText(error).message } });
    }
  }

  private set(change: { [K in keyof ResultsState]?: ResultsState[K] | undefined }): void {
    const next = { ...this.state.get() } as Record<string, unknown>;
    for (const [key, value] of Object.entries(change)) {
      if (value === undefined) delete next[key];
      else next[key] = value;
    }
    this.state.set(next as unknown as ResultsState);
  }
}

/** Why a subject has no made text: it does not show the subject's HSPs as the records hold them (`mapMadeOutfmt0`). */
const UNMATCHED = "its alignments in blast_formatter's text are not those of the run's HSPs";
/**
 * The table row from which a subject of a round has its heading, which is the same before each of its HSPs: one that the
 * stored outfmt 0 shows, else its first. Outfmt 0 shows all of a subject's HSPs or none, except in a PHI-BLAST round,
 * where -num_alignments cuts each pattern occurrence's alignments: a subject cut in one can be shown in another.
 * An alignment that outfmt 0 skips has an empty heading: a row with text goes first.
 */
function headingRow(table: HspTable, subject: SubjectGroup): number {
  const { out0SubjectStart: start, out0SubjectEnd: end } = table;
  return (
    subject.rows.find((row) => start[row]! >= 0 && end[row]! > start[row]!) ??
    subject.rows.find((row) => out0SubjectRange(table, row) !== undefined) ??
    subject.rows[0]!
  );
}

/** Why the made text is not shown after a cancel of its job (`madeText`). */
const MADE_CANCELLED = "making blast_formatter's text from the run's archive was cancelled";

/** The title of a subject's Description, and its Alignments' notice, where its text is `missing`. */
function notShown(reason: string): string {
  return sentence(`The description and alignments of this subject are not shown: ${reason}`);
}

/** Text that ends with a full stop (an engine's words may end with one). */
export function sentence(text: string): string {
  const trimmed = text.trimEnd();
  return trimmed.endsWith('.') ? trimmed : `${trimmed}.`;
}

export { negativeList };

/**
 * The negative list of the run (its option; -import_search_strategy for a strategy, which may hold one: `negativeList`),
 * where the made heading of `row` has several definition lines: blast_formatter writes every line of the entry, the search
 * left out those that its list excludes (FINDINGS (d)), so it is not shown.
 * Whether the list excludes a line of this entry is the engine's to know (DECISIONS 54), so the reason says "may". The
 * number of lines is blast_formatter's Seq-id rows' (`seqIds`, made-seqids.ts): a heading of one line may still wrap
 * onto lines that start with a space. Where those rows are unknown (refused, or not fitting the records), every heading
 * of more than one line is withheld, and one of one line is surely of one definition line.
 */
function withheld(loaded: LoadedRun, map: MadeMap, seqIds: Uint8Array | undefined, row: number): string | undefined {
  const flag = negativeList(loaded.run.snapshot.argv);
  if (flag === undefined) return undefined;
  const lines = seqIds?.[row];
  if (lines !== undefined && lines !== 0) return lines === SEVERAL_LINES ? flag : undefined;
  return map.definitionLines[row]! > 1 ? flag : undefined;
}

/** A run as the files of its hits name it (application/sequence-files.ts). */
function hitRun({ snapshot, record }: RunView): HitRun {
  return {
    runId: snapshot.runId,
    number: snapshot.number,
    // The frames and the letters are of the program that searched, which a search strategy file can name.
    program: searchedProgram({ snapshot, record }) ?? snapshot.program,
    ...(snapshot.database === undefined ? {} : { database: true }),
  };
}

/** Why the heading of `row`'s subject is not shown from the made text; undefined where it is. */
function noMadeHeading(loaded: LoadedRun, map: MadeMap, seqIds: Uint8Array | undefined, row: number): string | undefined {
  if (map.headingStart[row]! < 0) return notShown(UNMATCHED);
  const flag = withheld(loaded, map, seqIds, row);
  return flag === undefined ? undefined : withheldReason(flag);
}

function withheldReason(flag: string): string {
  return `The definition lines of this subject are not shown: with ${flag} the search's output may leave some of them out, and blast_formatter writes them all.`;
}

/** Why the selected query shows no HSP, in the order of the notices of the results (ResultNotices). */
export type NoHspReason =
  | 'printed-help'
  | 'printed-version'
  | 'dry-run'
  | 'empty-query'
  | 'no-tabular-hits'
  | 'no-tabular-output'
  | 'no-queries'
  | 'no-hits'
  | 'filtered-out';

/**
 * Why the loaded run's selected query shows no HSP; undefined while it shows some, or nothing is
 * loaded. A run that printed the command line's help or version (line WQA's D14, 2026-11-20) and a
 * dry run (-dryrun; line RG E1w-3b) searched nothing. A run that could not write outfmt 6
 * (`LoadedRun.tabularError`) has no HSP records, whatever its queries found.
 */
export function noHspReason(state: ResultsState): NoHspReason | undefined {
  const loaded = state.loaded;
  if (loaded === undefined) return undefined;
  if (loaded.run.snapshot.prints !== undefined) return `printed-${loaded.run.snapshot.prints}`;
  if (loaded.run.snapshot.dryRun === true) return 'dry-run';
  if (loaded.run.snapshot.queryFile === undefined && runInputRecords(loaded.run, 'query').count === 0) return 'empty-query';
  if (loaded.limits.maxTargetSeqs === 0) return 'no-tabular-hits';
  if (loaded.tabularError !== undefined) return 'no-tabular-output';
  if (state.queries.length === 0) return 'no-queries';
  if (state.queryTotals === undefined) return undefined;
  if (state.queryTotals.hsps === 0) return 'no-hits';
  return state.subjects.length === 0 ? 'filtered-out' : undefined;
}

/** Whether an option takes a value, for its words in a command. */
export type TakesValue = (flag: string) => boolean;

/** Which options of a search program take a value (`describe`), as `toolTakesValue` says it of a tool. */
export function searchTakesValue(description: ProgramDescription): TakesValue {
  const valued = new Set(description.parameters.filter((p) => p.takesValue).map((p) => p.flag));
  return (flag) => valued.has(flag);
}

/**
 * What the page says of the outputs of a completed run of the development build (the fake engine, src/infra/fake).
 * Undefined for a run of the engine, and for a run that printed the command line's help or version.
 */
export function developmentBuildNote(run: AnyRunView): string | undefined {
  if (run.status !== 'completed' || run.snapshot.prints !== undefined || run.record.runtimePath !== 'fake') return undefined;
  return `The fake engine wrote these outputs. They are not ${isToolRun(run) ? 'tool' : 'search'} results.`;
}

/**
 * Why the stored results of a completed run could not be read: opening the results, and reading
 * one of its outputs in the Outputs, say it alike (WA2-BR-01).
 */
export function unreadableResults(run: AnyRunView, error: unknown): string {
  return `The results of run ${run.snapshot.number} could not be read: ${failureText(error).message}`;
}

/**
 * Why a run that has not completed has no results: the results page's sentence, also told to a
 * screen reader as the run ends. A failed run keeps the outputs that the CLI leaves before its error (line WQA's
 * sweep, D15, 2026-11-20), the warnings that it wrote before it (D3, 2026-11-19) and the file of its `-logfile` (line
 * RG E1w-3b), and the page shows them under the sentence (ResultsPanel, OutputsView, RunFiles).
 */
export function unavailableMessage(run: AnyRunView): string {
  const n = run.snapshot.number;
  if (isToolRun(run)) {
    switch (run.status) {
      case 'cancelled':
        return `Run ${n} was cancelled. A cancelled run keeps no results.`;
      case 'failed':
        if (run.record.exitStatus !== undefined) {
          return `Run ${n} failed with exit status ${run.record.exitStatus}.`;
        }
        return `Run ${n} failed: ${endSentence(run.record.error?.trim() ? run.record.error : 'no reason was recorded')} It keeps no outputs.`;
      case 'completed':
        return '';
      default:
        return `Run ${n} has not finished yet. Its outputs appear when it completes.`;
    }
  }
  switch (run.status) {
    case 'cancelled':
      return `Run ${n} was cancelled. A cancelled run keeps no results.`;
    case 'failed': {
      const files = run.record.runFiles ?? [];
      const written = keptOutputsWritten(run) ? ' It keeps the outputs written before the error.' : '';
      const warned = run.record.diagnostics?.trim() ? ' It keeps the warnings written before the error.' : '';
      const kept = files.map((file) => ` It keeps the file of its -${runFileOption(file)}, ${file.name}.`).join('');
      const nothing = `${written}${warned}${kept}` === '' ? ' It keeps no outputs.' : '';
      return `Run ${n} failed: ${endSentence(run.record.error?.trim() ? run.record.error : 'no reason was recorded')}${written}${warned}${kept}${nothing}`;
    }
    case 'completed':
      return '';
    default:
      return `Run ${n} has not finished yet. Its results appear when it completes.`;
  }
}

/** A message as a sentence of its own: no trailing space or line break, and one full stop at most. */
function endSentence(message: string): string {
  const text = message.trimEnd();
  return /[.!?]["')\]]*$/.test(text) ? text : `${text}.`;
}

