// The Format Archive (`blast_formatter`) form draft (RG-F3p7): independent of queued and completed
// runs, on the tool drafts' shared core (`ToolDraftCore`: `-xmlhelp`, files of the run, check, submit).
// What is its own: the archive of `-archive` (a file, pasted ASN.1 text, or the `-outfmt 11` output
// of a search of this session) and `-outfmt` / `-out`.
import type { DirectoryFile } from 'losat/domain';
import { splitOptions, type CommandEnv } from '../domain/argv';
import { normalizeRunPath } from '../domain/blast-db';
import type { FieldValue, FormValues } from '../domain/parameters';
import { buildBlastFormatterArgv, runFileNames, toolOptionsSet } from '../domain/tool-argv';
import { BLAST_FORMATTER_DEFAULT_OUTFMT, blastFormatterOptionParameters } from '../domain/tools';
import type { ArchiveReads, SessionArchiveEntry, ToolDirectoryFile, ToolRequest } from './coordinator';
import { ToolDraftCore, type ToolDraftCoreDeps, type ToolFormState } from './tool-draft-core';

export type ArchiveSourceKind = 'file' | 'paste' | 'session';

export interface ArchivePickedFile {
  readonly file: File;
  readonly name: string;
  readonly size: number;
}

export interface BlastFormatterDraftState extends ToolFormState {
  readonly archiveSource: ArchiveSourceKind;
  readonly archiveFile?: ArchivePickedFile;
  readonly archivePaste: string;
  readonly sessionArchive?: SessionArchiveEntry;
  /** Output format string (`-outfmt`), e.g. `'8'`, `'9'`, `'12'`, `'6 qseqid sseqid'`. */
  readonly outfmt: string;
  /** Output file name (`-out`), empty or `'-'` for standard output. */
  readonly outName: string;
  /** Formatting option values keyed by `-flag` (`-max_target_seqs`, `-parse_deflines`, etc.). */
  readonly values: FormValues;
  /** Words typed in "Additional options". */
  readonly extra: string;
}

export interface BlastFormatterDraftDeps extends ToolDraftCoreDeps {
  /** Reads the archive of a search of this session (`Coordinator.getArchiveFile`) as the archive file. */
  readonly getSessionArchiveFile: (runId: string, fileName: string) => Promise<File>;
  /**
   * What blast_formatter is given beside the archive of a search of this session (`Coordinator.archiveReadsOf`): the
   * files given to the search and its BLASTDB; undefined for a run that is not a search of this session.
   */
  readonly getSessionArchiveReads: (runId: string) => ArchiveReads | undefined;
}

const PASTED_ARCHIVE_NAME = 'archive.asn';
const SEARCH_GONE = 'The search run of the archive is no longer in this session.';

/** The archive that `-archive` names, as the run directory holds it; the bytes of a session's archive are read at the run only. */
type ArchiveInput = { readonly name: string; readonly origin: ToolDirectoryFile['origin'] } & (
  | { readonly file: Blob }
  | { readonly runId: string; readonly runNumber: number }
);

export class BlastFormatterDraft extends ToolDraftCore<BlastFormatterDraftState> {
  constructor(private readonly deps: BlastFormatterDraftDeps) {
    super('blast_formatter', deps, {
      archiveSource: 'file',
      archivePaste: '',
      outfmt: BLAST_FORMATTER_DEFAULT_OUTFMT,
      outName: '',
      values: {},
      extra: '',
      runFiles: Object.freeze([]),
      validation: { state: 'idle' },
      submitting: false,
    });
  }

  // --- the archive and the output -------------------------------------------------------------

  setArchiveSource(source: ArchiveSourceKind): void {
    if (this.state.get().archiveSource === source) return;
    this.set({ archiveSource: source, message: undefined });
    this.scheduleValidation();
  }

  setArchiveFile(file: File | undefined): void {
    if (file === undefined) {
      this.set({ archiveFile: undefined, message: undefined });
      this.scheduleValidation();
      return;
    }
    const name = normalizeRunPath(file.name);
    if (name === undefined) {
      this.reportError(`Invalid file name: "${file.name}".`);
      return;
    }
    this.set({ archiveSource: 'file', archiveFile: { file, name, size: file.size }, message: undefined });
    this.scheduleValidation();
  }

  setArchivePaste(text: string): void {
    this.set({ archiveSource: 'paste', archivePaste: text, message: undefined });
    this.scheduleValidation();
  }

  selectSessionArchive(entry: SessionArchiveEntry | undefined): void {
    this.set({ sessionArchive: entry, message: undefined });
    this.scheduleValidation();
  }

  /** "Format archive…" on the `-outfmt 11` output of a completed search: that output becomes the archive. */
  useSessionArchive(entry: SessionArchiveEntry): void {
    this.set({ archiveSource: 'session', sessionArchive: entry, message: undefined });
    this.ensureLoaded();
    this.scheduleValidation();
  }

  setOutfmt(value: string): void {
    this.set({ outfmt: value, message: undefined });
    this.scheduleValidation();
  }

  setOutName(value: string): void {
    this.set({ outName: value, message: undefined });
    this.scheduleValidation();
  }

  setField(flag: string, value: FieldValue): void {
    const next: Record<string, FieldValue> = { ...this.state.get().values };
    if (value === undefined || value === false) delete next[flag];
    else next[flag] = value;
    this.set({ values: Object.freeze(next), message: undefined });
    this.scheduleValidation();
  }

  setExtra(text: string): void {
    this.set({ extra: text, message: undefined });
    this.scheduleValidation();
  }

  /** Resets the options of "Formatting options" and Additional options. */
  resetOptions(): void {
    const { values, description } = this.state.get();
    const next: Record<string, FieldValue> = { ...values };
    for (const param of blastFormatterOptionParameters(description)) delete next[param.flag];
    this.set({ values: Object.freeze(next), extra: '', message: undefined });
    this.scheduleValidation();
  }

  // --- the command line -----------------------------------------------------------------------

  /** The argv shown beside Run LOSAT; a quote left open in Additional options leaves their words out (the check reports it). */
  previewArgv(state: BlastFormatterDraftState = this.state.get()): readonly string[] {
    let extra: readonly string[];
    try {
      extra = this.parseExtra(state);
    } catch {
      extra = [];
    }
    try {
      return this.argvOf(state, extra);
    } catch {
      return this.argvOf(state, []);
    }
  }

  holdsInputs(state: BlastFormatterDraftState = this.state.get()): boolean {
    return state.archiveFile !== undefined || state.archivePaste.trim() !== '' || state.runFiles.length > 0;
  }

  holdsOptions({ outfmt, outName, values, extra, description }: BlastFormatterDraftState = this.state.get()): boolean {
    return outfmt !== BLAST_FORMATTER_DEFAULT_OUTFMT || outName.trim() !== '' || toolOptionsSet(values, extra, description);
  }

  // --- what the core asks -------------------------------------------------------------------

  protected parseExtra(state: BlastFormatterDraftState): readonly string[] {
    return splitOptions(state.extra);
  }

  protected optionValue(state: BlastFormatterDraftState, flag: string): FieldValue | undefined {
    return state.values[flag];
  }

  /**
   * The argv of the check; none before an archive is chosen, unless the words name `-archive` or
   * `-rid` themselves or print help or the version (NCBI's error then would be `-rid`'s missing value).
   */
  protected validationArgv(state: BlastFormatterDraftState, extra: readonly string[]): readonly string[] | undefined {
    const argv = this.argvOf(state, extra);
    if (this.archiveInput(state) !== undefined || this.printsKindOf(state, extra) !== null) return argv;
    return namesArchive(argv) ? argv : undefined;
  }

  /** The run directory of the run's check: that of the run (`buildRequests`), with a stand-in for a session's archive. */
  protected override validationInputs(state: BlastFormatterDraftState): readonly DirectoryFile[] {
    // Words that print help or the version run with the files of the run only, as `buildRequests` gives them.
    const archive = this.printsKindOf(state, this.parseExtra(state)) === null ? this.archiveInput(state) : undefined;
    // The check does not open -archive: a session's archive stands in by its name.
    return archive === undefined ? [] : this.archiveInputs(state, archive, 'file' in archive ? archive.file : new Blob([]));
  }

  protected async buildRequests(state: BlastFormatterDraftState, extra: readonly string[]): Promise<readonly ToolRequest[]> {
    const argv = this.argvOf(state, extra);
    const prints = this.printsKindOf(state, extra);
    if (prints !== null) {
      return [{ tool: 'blast_formatter', stage: 'format', argv, directory: this.runDirectoryOf(state, []), prints }];
    }
    const archive = this.archiveInput(state);
    // Words that name `-archive` (or `-rid`) themselves run as the CLI runs them, by the same rule as the check:
    // the engine opens the archive from the run directory, or refuses as the CLI does.
    if (archive === undefined && namesArchive(argv)) {
      return [{ tool: 'blast_formatter', stage: 'format', argv, directory: this.runDirectoryOf(state, []) }];
    }
    if (archive === undefined) throw new Error(MISSING_ARCHIVE[state.archiveSource]);
    const reads = 'runId' in archive ? this.archiveReads(archive.runId) : undefined;
    const file = 'file' in archive ? archive.file : await this.deps.getSessionArchiveFile(archive.runId, archive.name);
    const directory = this.runDirectoryOf(state, this.archiveInputs(state, archive, file));
    return [{ tool: 'blast_formatter', stage: 'format', argv, directory, ...(reads?.blastdb === undefined ? {} : { blastdb: reads.blastdb }) }];
  }

  /** The BLASTDB of the search whose archive of this session the run formats (`ArchiveReads.blastdb`), as the run has it. */
  protected override commandEnv(state: BlastFormatterDraftState): CommandEnv | undefined {
    let extra: readonly string[];
    try {
      extra = this.parseExtra(state);
    } catch {
      extra = [];
    }
    if (state.archiveSource !== 'session' || state.sessionArchive === undefined || this.printsKindOf(state, extra) !== null) return undefined;
    const blastdb = this.deps.getSessionArchiveReads(state.sessionArchive.runId)?.blastdb;
    return blastdb === undefined ? undefined : { blastdb };
  }

  // --- internals ----------------------------------------------------------------------------

  private argvOf(state: BlastFormatterDraftState, extra: readonly string[]): readonly string[] {
    const archive = this.printsKindOf(state, extra) === null ? this.archiveInput(state) : undefined;
    return buildBlastFormatterArgv({
      ...(archive === undefined ? {} : { archiveName: archive.name }),
      outfmt: state.outfmt,
      outName: state.outName,
      values: state.values,
      ...(state.description === undefined ? {} : { description: state.description }),
      extra,
      fileNames: runFileNames(state.runFiles),
    });
  }

  /**
   * The run directory's files beside the files of the run (`runFiles`), for the check and for the run alike: the archive
   * (`file`: the check's stand-in or the archive's bytes), and for a search's archive of this session the files given to
   * that search (`ArchiveReads`), as a format made from the archive is given them, but those that the archive or a file of
   * the run names: the run's own file of a name is the one that the run reads. A file of the run under the name of a folder
   * of them, or in a folder under the name of one, is refused by the run directory (`runDirectory`), as two picks are.
   */
  private archiveInputs(state: BlastFormatterDraftState, archive: ArchiveInput, file: Blob): readonly ToolDirectoryFile[] {
    const own: ToolDirectoryFile = { name: archive.name, file, origin: archive.origin };
    if (!('runId' in archive)) return [own];
    const origin: ToolDirectoryFile['origin'] = { kind: 'given', runNumber: archive.runNumber };
    const named = new Set([archive.name, ...state.runFiles.map((entry) => entry.name)]);
    const given = this.archiveReads(archive.runId)
      .files.filter((entry) => !named.has(entry.name))
      .map((entry): ToolDirectoryFile => ({ name: entry.name, file: entry.file, origin }));
    return [...given, own];
  }

  /** What blast_formatter is given beside the archive of search `runId`; throws when the search is not in this session. */
  private archiveReads(runId: string): ArchiveReads {
    const reads = this.deps.getSessionArchiveReads(runId);
    if (reads === undefined) throw new Error(SEARCH_GONE);
    return reads;
  }

  /** The archive of the source chosen, if there is one. */
  private archiveInput(state: BlastFormatterDraftState): ArchiveInput | undefined {
    switch (state.archiveSource) {
      case 'file':
        return state.archiveFile === undefined
          ? undefined
          : { name: state.archiveFile.name, file: state.archiveFile.file, origin: { kind: 'picked' } };
      case 'paste':
        return state.archivePaste.trim() === ''
          ? undefined
          : { name: PASTED_ARCHIVE_NAME, file: new Blob([state.archivePaste], { type: 'text/plain' }), origin: { kind: 'pasted' } };
      case 'session':
        return state.sessionArchive === undefined
          ? undefined
          : {
              name: state.sessionArchive.name,
              runId: state.sessionArchive.runId,
              runNumber: state.sessionArchive.runNumber,
              origin: { kind: 'archive', runNumber: state.sessionArchive.runNumber },
            };
    }
  }
}

/** Whether the words name the archive themselves (`-archive` or `-rid`). */
function namesArchive(argv: readonly string[]): boolean {
  return argv.some((word) => /^-(?:archive|rid)(?:=|$)/.test(word));
}

/** What Run LOSAT says when the chosen source has no archive yet. */
const MISSING_ARCHIVE: Readonly<Record<ArchiveSourceKind, string>> = {
  file: 'Choose an archive file.',
  paste: 'Paste an archive.',
  session: 'Choose a search run.',
};
