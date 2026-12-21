// The results screen's state (plan §5.7, design §11.1): which run, query, subject and HSP
// are selected, the view filters and sort orders (ViewState, never a new search), and what
// the screen shows for them. The selection is held by the HSP's identity (run, query,
// rank), never by a row number of a table, and a detail that arrives after the selection
// moved on is dropped. Values shown come from the stored outputs and the HSP records
// (docs/web/results_columns.md); the domain functions group, sort and filter them.
import { failureText, runFileOption, type MessagePlace, type OutputPlace, type ProgramId, type RecordKey, type SequenceKind, type ToolDescription } from 'losat/domain';
import type { ProgramDescription } from 'losat/ports';
import { recordName, subjectLength } from '../domain/dataset';
import { frame, out0Range, out0SubjectRange, out6Range, subjectSpan, type HspTable } from '../domain/hsp-table';
import { shownScores, splitOutfmt6Row, type Outfmt6Row } from '../domain/outfmt6';
import { translates } from '../domain/coordinates';
import { foundQueries, hspLabel } from '../domain/extraction';
import { programById, residueUnit } from '../domain/programs';
import {
  buildResultIndex,
  filterQuery,
  flagGiven,
  hitLimits,
  NO_FILTERS,
  orientation,
  queryRound,
  sortHsps,
  sortSubjects,
  type HitLimits,
  type HspSortKey,
  type Orientation,
  type ResultIndex,
  type SortSpec,
  type SubjectGroup,
  type SubjectSortKey,
  type ViewFilters,
} from '../domain/result-index';
import { isTerminal, runInputRecords } from '../domain/run';
import { toolTakesValue } from '../domain/tools';
import type { RunStore } from '../ports/data';
import type { AnyRunView, AppState, RunView, ToolRunView } from './coordinator';
import type { CandidateRecord, CandidateRun, CandidateSource } from './candidates';
import { failedOutput, isToolRun, keptOutputsWritten } from './run-kept';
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

export interface SubjectEntry {
  readonly sIdx: number;
  /** The subject's ID in the run's record table. */
  readonly recordId: string;
  readonly length: number;
  /** Position of the subject in the engine's order for this query (1-based). */
  readonly order: number;
  /** The outfmt 6 row of the subject's first HSP. */
  readonly first: Outfmt6Row;
  /** HSPs of the subject in this query (before the view filters). */
  readonly hspCount: number;
  /** HSPs that pass the view filters, in the HSP sort order. */
  readonly rows: readonly number[];
  readonly inOutfmt0: boolean;
  /** The subject has as many HSPs as -max_hsps keeps. */
  readonly atHspLimit: boolean;
}

export interface HspEntry {
  readonly row: number;
  readonly id: HspId;
  readonly fields: Outfmt6Row;
  readonly orientation: Orientation;
  readonly queryFrame?: number;
  readonly subjectFrame?: number;
  readonly inOutfmt0: boolean;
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
  readonly inOutfmt0: boolean;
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
}

export interface ResultsDeps {
  readonly data: Pick<RunStore, 'readHitTable' | 'readOutput' | 'readOutputRange' | 'readDiagnostics'>;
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
  hidden: { subjects: 0, hsps: 0 },
  atSubjectLimit: false,
  outfmt0Subjects: 0,
  hsps: [],
  ranges: [],
  headings: new Map(),
});

const decoder = new TextDecoder();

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
  private loadToken = 0;
  /** Subjects of the loaded run whose heading waits to be read. */
  private readonly headingQueue: number[] = [];
  /** The load token of the heading reader that runs, if one does. */
  private headingReader: number | undefined;
  /** Outfmt 0 sections of the loaded run read or being read, by `${qIdx}:${round}:${rank}`; another run drops them. */
  private sections = new Map<string, Promise<string | undefined>>();
  /** Outfmt 0 subject headings of the loaded run read or being read, by subject record index. */
  private headingReads = new Map<number, Promise<string | undefined>>();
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
    this.sections = new Map();
    this.headingReads = new Map();
    this.headingQueue.length = 0;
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
      const [table, out6, description, diagnostics] = await Promise.all([
        this.deps.data.readHitTable(runId),
        this.deps.data.readOutput(runId, 6),
        this.deps.describe(run.snapshot.program),
        this.deps.data.readDiagnostics(runId),
      ]);
      if (token !== this.loadToken) return;
      const messages = run.record.messages;
      if (messages === undefined) throw new Error('the record of the run does not say where its messages went');
      const program = programById(run.snapshot.program);
      const kinds = { query: program.query, subject: program.subject };
      const limits = hitLimits(run.snapshot.argv, description.parameters, run.snapshot.task);
      const loaded: LoadedRun = {
        run,
        index: buildResultIndex(table),
        out6,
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
      this.state.set({ ...this.state.get(), phase: 'ready', loaded, queries, takesValue: this.searchOptionsOf(run.snapshot.program, description) });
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
   * What the candidates take of HSPs of the loaded run (application/candidates.ts), without reading anything: their
   * records as the results show them, their coordinates and their outfmt 6 rows. Throws for an HSP that it does not have.
   */
  candidateSources(ids: readonly HspId[]): readonly CandidateSource[] {
    const { loaded } = this.state.get();
    if (loaded === undefined) throw new Error('no run is shown, so it has no HSPs to take');
    const { snapshot, record } = loaded.run;
    const { table } = loaded.index;
    const run: CandidateRun = {
      runId: snapshot.runId,
      number: snapshot.number,
      ...(snapshot.title === undefined ? {} : { title: snapshot.title }),
      program: snapshot.program,
      ...(snapshot.database === undefined ? {} : { database: true }),
      ...(snapshot.queryFile === undefined ? {} : { queryFile: snapshot.queryFile.flag }),
    };
    const inputs = { query: runInputRecords(loaded.run, 'query'), subject: runInputRecords(loaded.run, 'subject') };
    const foundAs = foundQueries(inputs.query, record.shownIds);
    // One object for each record, which its HSPs share (a subject of thousands of HSPs is one record).
    const made = { query: new Map<number, CandidateRecord>(), subject: new Map<number, CandidateRecord>() };
    const recordOf = (role: 'query' | 'subject', position: number, row: number): CandidateRecord => {
      let found = made[role].get(position);
      if (found === undefined) {
        const own = inputs[role][position];
        const unit = residueUnit(loaded.kinds[role]);
        if (own === undefined) {
          // The query of a PSSM or alignment file, and the subject of a database: as the outputs show them.
          const length = role === 'query' ? table.queryLength[row]! : table.subjectLength[row]!;
          found = { position, id: this.row(row, loaded)[role === 'query' ? 'qseqid' : 'sseqid'], length, unit };
        } else {
          const id = recordName(own.id, role, position, record.shownIds);
          const query = role === 'subject' ? foundAs(position) : undefined;
          found =
            query === undefined
              ? { position, id, length: own.length, unit }
              : { position, id, length: subjectLength(own.length, position, record.shownIds), unit, foundAs: query };
        }
        made[role].set(position, found);
      }
      return found;
    };
    return ids.map((id) => {
      const row = id.runId === snapshot.runId ? this.rowOf(loaded, id.qIdx, id.round, id.rank) : undefined;
      if (row === undefined) throw new RangeError(`run ${snapshot.number} has no HSP ${hspLabel(id.qIdx, id.rank)}${id.round === 0 ? '' : ` in round ${id.round}`}`);
      return {
        id: { runId: id.runId, qIdx: id.qIdx, round: id.round, rank: id.rank },
        index: table.index[row]!,
        run,
        query: recordOf('query', table.qIdx[row]!, row),
        subject: recordOf('subject', table.sIdx[row]!, row),
        coordinates: {
          q_start: table.qStart[row]!,
          q_end: table.qEnd[row]!,
          s_start: table.sStart[row]!,
          s_end: table.sEnd[row]!,
          query_frame: frame(table.queryFrame, row) ?? null,
          subject_frame: frame(table.subjectFrame, row) ?? null,
        },
        row: this.row(row, loaded),
      };
    });
  }

  /**
   * Every HSP of the subjects in the selected query and round, whatever the view filters show: a subject taken as
   * candidates is taken whole. The subjects in the order given, the HSPs of each in the engine's order; none for a
   * subject without HSPs there. One pass over the query's subjects, however many are asked for.
   */
  hspIdsOfSubjects(sIdxs: readonly number[]): readonly HspId[] {
    const { loaded, qIdx, round } = this.state.get();
    if (loaded === undefined || qIdx === undefined) return [];
    const { table } = loaded.index;
    const { runId } = loaded.run.snapshot;
    const groups = new Map(queryRound(loaded.index.queries.get(qIdx), round)?.subjects.map((subject) => [subject.sIdx, subject.rows]));
    return sIdxs.flatMap((sIdx) => (groups.get(sIdx) ?? []).map((row) => ({ runId, qIdx, round: table.round[row]!, rank: table.rank[row]! })));
  }

  /** `hspIdsOfSubjects` of one subject. */
  hspIdsOfSubject(sIdx: number): readonly HspId[] {
    return this.hspIdsOfSubjects([sIdx]);
  }

  /**
   * The outfmt 0 section of an HSP of the loaded run (its score lines and alignment), as written (a run
   * made with `-html`: the text that the HTML shows, `readOutfmt0`);
   * undefined for an HSP that outfmt 0 does not show, or of another run. Each section is read once
   * per run (the Alignments read the Ranges that come into view); a read that fails is tried again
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
        range === undefined
          ? Promise.resolve(undefined)
          : this.readOutfmt0(loaded, range);
      sections.set(key, read);
      read.catch(() => {
        if (sections.get(key) === read) sections.delete(key);
      });
    }
    return read;
  }

  /**
   * Reads the outfmt 0 headings of subjects of the selected query (the rows in view of the
   * subject list), once per subject. Subjects that outfmt 0 does not show have none.
   */
  requestHeadings(sIdxs: readonly number[]): void {
    const state = this.state.get();
    if (state.loaded === undefined) return;
    for (const sIdx of sIdxs) {
      if (!state.headings.has(sIdx) && !this.headingQueue.includes(sIdx)) this.headingQueue.push(sIdx);
    }
    // A reader of a run shown before stops at its next read, and leaves the queue to this one.
    if (this.headingReader !== this.loadToken) void this.readHeadings(this.loadToken);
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
        const read = new Map<number, string>();
        for (const sIdx of batch) {
          if (token !== this.loadToken) break;
          const subject = roundGroup.subjects.find((s) => s.sIdx === sIdx);
          const heading = subject === undefined ? undefined : await this.readHeading(loaded, sIdx, subject.rows[0]!);
          if (heading !== undefined) read.set(sIdx, heading);
        }
        if (token !== this.loadToken) break;
        if (read.size > 0) this.set({ headings: new Map([...this.state.get().headings, ...read]) });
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
   * The outfmt 0 bytes of a range of the loaded run as text. A run made with `-html` has NCBI's HTML there;
   * the viewer shows the text that a browser displays (as its HTML tokenizer reads it: `htmlShownText`), the
   * one place that reads outfmt 0 ranges. The stored bytes and the export stay as written. `htmlShownText`
   * and its table of named character references are loaded here, while the range is read, so that only a
   * run made with `-html` loads them (domain/outfmt0-html.ts).
   */
  private readOutfmt0(loaded: LoadedRun, range: readonly [number, number]): Promise<string> {
    const read = this.deps.data.readOutputRange(loaded.run.snapshot.runId, 0, range[0], range[1]).then((bytes) => decoder.decode(bytes));
    if (!flagGiven(loaded.run.snapshot.argv, '-html')) return read;
    return Promise.all([read, import('../domain/outfmt0-html')]).then(([text, { htmlShownText }]) => htmlShownText(text));
  }

  /**
   * A subject's outfmt 0 heading (the same in every query), read once per run from the heading
   * before `row`'s section: the selected HSP's detail and the lists that show headings share it.
   * Undefined where outfmt 0 does not show the subject for that row's query.
   */
  private readHeading(loaded: LoadedRun, sIdx: number, row: number): Promise<string | undefined> {
    const range = out0SubjectRange(loaded.index.table, row);
    if (range === undefined) return Promise.resolve(undefined);
    const known = this.state.get().headings.get(sIdx);
    if (known !== undefined) return Promise.resolve(known);
    let read = this.headingReads.get(sIdx);
    if (read === undefined) {
      const reads = this.headingReads;
      read = this.readOutfmt0(loaded, range);
      reads.set(sIdx, read);
      // A read that fails is tried again at the next request.
      read.catch(() => {
        if (reads.get(sIdx) === read) reads.delete(sIdx);
      });
    }
    return read;
  }

  /** Recomputes the lists from the selection, the filters and the sort orders. */
  private refresh(): void {
    const state = this.state.get();
    const loaded = state.loaded;
    if (loaded === undefined || state.qIdx === undefined) {
      this.set({ subjects: [], hsps: [], ranges: [], hidden: { subjects: 0, hsps: 0 }, queryTotals: undefined, atSubjectLimit: false, outfmt0Subjects: 0 });
      return;
    }
    const { table } = loaded.index;
    const query = queryRound(loaded.index.queries.get(state.qIdx), state.round);
    if (query === undefined) {
      this.set({
        subjects: [],
        hsps: [],
        ranges: [],
        hidden: { subjects: 0, hsps: 0 },
        queryTotals: { subjects: 0, hsps: 0 },
        atSubjectLimit: false,
        outfmt0Subjects: 0,
      });
      return;
    }
    const subjectRecords = runInputRecords(loaded.run, 'subject');
    const byScore = state.filters.maxEValue !== undefined || state.filters.minBitScore !== undefined;
    if (byScore) this.scores ??= shownScores(table, loaded.out6);
    const filtered = filterQuery(query, state.filters, this.scores ?? table, (subject) => [
      recordName(subjectRecords[subject.sIdx]?.id ?? '', 'subject', subject.sIdx, loaded.run.record.shownIds),
      this.row(subject.rows[0]!).sseqid,
    ]);
    const order = new Map(query.subjects.map((subject, i) => [subject.sIdx, i + 1]));
    // The list shows each subject's first HSP and HSP count before the filters, and sorts by them.
    const unfiltered = new Map(query.subjects.map((subject) => [subject.sIdx, subject]));
    const shown = new Map(filtered.subjects.map((subject) => [subject.sIdx, subject]));
    const sorted = sortSubjects(
      filtered.subjects.map((subject) => unfiltered.get(subject.sIdx)!),
      state.subjectSort,
      table,
      (sIdx) => {
        const recordLength = subjectRecords[sIdx]?.length;
        if (recordLength !== undefined) return subjectLength(recordLength, sIdx, loaded.run.record.shownIds);
        const first = unfiltered.get(sIdx)?.rows[0];
        return first === undefined ? 0 : (table.subjectLength[first] ?? 0);
      },
    );
    const subjects = sorted.map((all) => this.subjectEntry(loaded, shown.get(all.sIdx)!, all, order.get(all.sIdx)!, state.hspSort));
    const selected = subjects.find((s) => s.sIdx === state.sIdx);
    const hsps = selected === undefined ? [] : selected.rows.map((row) => this.hspEntry(loaded, row));
    const ranges = selected === undefined ? [] : this.rangeEntries(loaded, unfiltered.get(selected.sIdx)!, new Set(selected.rows));
    this.set({
      subjects,
      hsps,
      ranges,
      hidden: { subjects: filtered.hiddenSubjects, hsps: filtered.hiddenHsps },
      queryTotals: { subjects: query.subjects.length, hsps: query.hspCount },
      atSubjectLimit: loaded.limits.maxTargetSeqs !== undefined && query.subjects.length > 0 && query.subjects.length >= loaded.limits.maxTargetSeqs,
      outfmt0Subjects: query.subjects.filter((s) => out0SubjectRange(table, s.rows[0]!) !== undefined).length,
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

  private subjectEntry(
    loaded: LoadedRun,
    shown: SubjectGroup,
    all: SubjectGroup,
    order: number,
    hspSort: SortSpec<HspSortKey>,
  ): SubjectEntry {
    const record: RecordKey | undefined = runInputRecords(loaded.run, 'subject')[shown.sIdx];
    const first = all.rows[0]!;
    const firstRow = this.row(first);
    return {
      sIdx: shown.sIdx,
      recordId: record?.id ?? firstRow.sseqid,
      length: record === undefined ? (loaded.index.table.subjectLength[first] ?? 0) : subjectLength(record.length, shown.sIdx, loaded.run.record.shownIds),
      order,
      first: firstRow,
      hspCount: all.rows.length,
      rows: sortHsps(shown.rows, hspSort, loaded.index.table),
      inOutfmt0: out0SubjectRange(loaded.index.table, first) !== undefined,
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
          inOutfmt0: out0Range(table, row) !== undefined,
        },
      ];
    });
  }

  private hspEntry(loaded: LoadedRun, row: number): HspEntry {
    const { table } = loaded.index;
    // Frames belong to the translated roles only (docs/web/results_columns.md "Frames": TBLASTN
    // and TBLASTX): the engine's BLASTP records carry frame 1 for both sequences.
    const { program } = loaded.run.snapshot;
    const queryFrame = translates(program, loaded.kinds.query) ? frame(table.queryFrame, row) : undefined;
    const subjectFrame = translates(program, loaded.kinds.subject) ? frame(table.subjectFrame, row) : undefined;
    return {
      row,
      id: { runId: loaded.run.snapshot.runId, qIdx: table.qIdx[row]!, round: table.round[row]!, rank: table.rank[row]! },
      fields: this.row(row),
      orientation: orientation(table, row, loaded.kinds),
      ...(queryFrame === undefined ? {} : { queryFrame }),
      ...(subjectFrame === undefined ? {} : { subjectFrame }),
      inOutfmt0: out0Range(table, row) !== undefined,
    };
  }

  private queryEntries(loaded: LoadedRun, filters: ViewFilters): readonly QueryEntry[] {
    const text = (filters.queryText ?? '').toLowerCase();
    const entries: QueryEntry[] = [];
    const records = runInputRecords(loaded.run, 'query');
    if (records.length > 0) {
      records.forEach((record, qIdx) => {
        const group = loaded.index.queries.get(qIdx);
        if (filters.queriesWithHitsOnly && group === undefined) return;
        const id = recordName(record.id, 'query', qIdx, loaded.run.record.shownIds);
        if (text !== '' && !id.toLowerCase().includes(text)) return;
        entries.push({ qIdx, id, length: record.length, subjects: group?.subjects.length ?? 0, hsps: group?.hspCount ?? 0 });
      });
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
      const [heading, section] = await Promise.all([this.readHeading(loaded, table.sIdx[row]!, row), this.readSection(id)]);
      if (!sameHsp(this.state.get().hsp, id)) return;
      this.set({
        detail: {
          id,
          state: 'ready',
          ...(rowText === undefined ? {} : { row: rowText }),
          ...(heading === undefined ? {} : { heading }),
          ...(section === undefined ? {} : { section }),
        },
      });
    } catch (error) {
      if (!sameHsp(this.state.get().hsp, id)) return;
      this.set({ detail: { id, state: 'failed', error: failureText(error).message } });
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
  if (loaded.run.snapshot.queryFile === undefined && runInputRecords(loaded.run, 'query').length === 0) return 'empty-query';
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

