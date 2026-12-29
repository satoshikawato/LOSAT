// Where messages of a run are, in the words of the results (line WQA's sweep, D7, 2026-11-20): the error of an output
// that the run could not write (`ResultSetRef.failed`), and the run's warnings (`LoadedRun.messages`), each at the place
// that the engine gave, never one guessed from the program or the argv. The run's diagnostics are its Warnings in Run
// details; the file of its -logfile is a tab of the Outputs (TBLASTX writes the messages of its run there); a -logfile
// that names no file writes them nowhere. A -logfile whose file is also the file of another option of the run
// (`-logfile L -export_search_strategy L`, line WQA D37) is shown under Outputs as that option (the run-file table's
// label): the words name it so and say nothing of which messages the file still holds (DECISIONS 66, 2026-11-29).
import { runFileOption, type MessagePlace, type OutputPlace, type RunFile } from 'losat/domain';
import type { RunView } from '../application/coordinator';
import type { ArchiveProblem } from '../application/run-kept';
import { optionValue } from '../domain/argv';
import { runFileName } from '../domain/tool-argv';

/**
 * A piece of the words of a place: an option name, which the page shows unbroken (`option-name`, as other option names
 * in the results: the narrow screen broke "-logfile" after its hyphen), or plain words (`PlaceWords.vue` shows them).
 */
export interface PlacePart {
  readonly text: string;
  readonly option?: true;
}

/**
 * A sentence of the page in parts, with each option name in it (a word that starts with a hyphen and a letter,
 * `-db_gencode`) a part of its own, so that the page shows it unbroken: the approved difference of Run details broke
 * "-db_gencode" after its hyphen at 390 px. Values that start with a hyphen (`-3`) stay words.
 */
export function sentenceParts(text: string): readonly PlacePart[] {
  const parts: PlacePart[] = [];
  let at = 0;
  for (const match of text.matchAll(/(^|\s)(-[A-Za-z][\w-]*)/g)) {
    const start = match.index + match[1]!.length;
    if (start > at) parts.push({ text: text.slice(at, start) });
    parts.push({ text: match[2]!, option: true });
    at = start + match[2]!.length;
  }
  if (at < text.length) parts.push({ text: text.slice(at) });
  return parts;
}

/**
 * Why the formats made from a run's archive cannot be had (`archiveOf`; WUX-3 design §5.2), in parts: the storage was full,
 * or the engine could not write the archive, with where its error is (`placeParts`), so that 11 cannot be had either; or
 * blast_formatter cannot read it, a PHI-BLAST search's, whose own -outfmt psiblast writes in every format but NCBI's 8, 9
 * and 12 (they end in its engine error). The archive of such a search can be lost too: that is told first, for 11.
 */
export function archiveProblemParts(problem: ArchiveProblem, run: RunView): readonly PlacePart[] {
  const { lost } = problem;
  const parts: PlacePart[] = [];
  if (lost?.reason === 'storage-full') parts.push({ text: 'The archive of this run was not stored (storage full)' });
  else if (lost !== undefined) parts.push({ text: 'The archive of this run was not written (its error is ' }, ...placeParts(lost.error, run), { text: ')' });
  if ('unreadable' in problem) {
    if (lost !== undefined) parts.push({ text: '. ' });
    parts.push(
      ...sentenceParts(
        `Other formats cannot be made from this run: ${problem.unreadable}. To get another format, run the search again with that -outfmt in Additional options (psiblast writes no 8, 9 or 12 for a PHI-BLAST search).`,
      ),
    );
  } else {
    parts.push({ text: lost?.reason === 'storage-full' ? '; run the search again to make other formats.' : ', so other formats cannot be made.' });
  }
  return parts;
}

/** What follows "its error is" (or "their error is"): where an error of `run` is, in parts (`placeText` joins them). */
export function placeParts(place: OutputPlace, run: RunView): readonly PlacePart[] {
  switch (place) {
    // An output that a failed run does not keep (line WQA's sweep, D15, 2026-11-20): the Outputs of a run do not list it.
    case 'run':
      return [{ text: 'the error that ended the run' }];
    case 'diagnostics':
      return [{ text: 'under Warnings in Run details' }];
    case 'logfile': {
      const shared = sharedLogFile(run);
      if (shared !== undefined) {
        const option: PlacePart = { text: `-${runFileOption(shared)}`, option: true };
        return [
          { text: "sent to the file of the run's " },
          LOGFILE,
          { text: ', the same file as its ' },
          option,
          { text: ', shown under Outputs as ' },
          option,
          { text: ` ${shared.name}` },
        ];
      }
      const names = logFiles(run)
        .map((file) => file.name)
        .join(', ');
      return [{ text: "in the file of the run's " }, LOGFILE, { text: `${names === '' ? '' : `, ${names},`} under Outputs` }];
    }
    case 'nowhere':
      return [{ text: "not kept, as the run's " }, LOGFILE, { text: ' writes its messages nowhere' }];
  }
}

const LOGFILE: PlacePart = { text: '-logfile', option: true };

/** The words of `placeParts` as one text. */
export function placeText(place: OutputPlace, run: RunView): string {
  return joined(placeParts(place, run));
}

/** What Run details says under Warnings where the engine wrote none to the diagnostics and they are where its messages go. */
export const NO_WARNINGS = 'The engine wrote no warnings.';

/**
 * What Run details says under Warnings besides the run's diagnostics (`diagnostics`, stream 3), from where the run's
 * messages went (`messages`, the engine's word): where its warnings are when they did not go to the diagnostics (the
 * file of its -logfile, or nowhere), said also when the diagnostics hold lines; that the engine wrote none where the
 * place holds nothing (the diagnostics, or the file of the -logfile, empty) and the diagnostics are empty; else nothing.
 * A place of nowhere may have taken warnings or none: its words say only that none is kept.
 */
export function warningsPlaceParts(messages: MessagePlace, diagnostics: string, run: RunView): readonly PlacePart[] | undefined {
  if (messages === 'diagnostics' || (messages === 'logfile' && emptyFile(run))) {
    return diagnostics === '' ? [{ text: NO_WARNINGS }] : undefined;
  }
  return [{ text: `${diagnostics === '' ? "The run's warnings are" : "The run's other warnings are"} ` }, ...placeParts(messages, run), { text: '.' }];
}

/**
 * Whether the file of the run's -logfile is kept and holds nothing: a TBLASTX search without warnings leaves the file
 * empty, as the CLI's (line WQA's sweep, D7, 2026-11-20). A file that is not kept says nothing, and so does the file
 * of another option that is also the -logfile's (`sharedLogFile`): its bytes are that option's.
 */
function emptyFile(run: RunView): boolean {
  const files = logFiles(run);
  return files.length > 0 && files.every((file) => file.bytes.length === 0);
}

/** The kept file of the run's -logfile (none or one), of the files that the run made (`RunRecord.runFiles`). */
function logFiles(run: RunView): readonly RunFile[] {
  return (run.record.runFiles ?? []).filter((file) => runFileOption(file) === 'logfile');
}

/**
 * The file of another option that is also the file of the run's -logfile (`-logfile L -export_search_strategy L`,
 * `-logfile L -out_pssm L`; line WQA D37): of the files that the run made, the one of the name that the argv's
 * -logfile opens (`runFileName`), where the engine labeled it another option's (the option whose opening made or last
 * emptied the file). Undefined where the run kept a file of its -logfile, and where no file has that name.
 */
function sharedLogFile(run: RunView): RunFile | undefined {
  const files = run.record.runFiles ?? [];
  if (files.some((file) => runFileOption(file) === 'logfile')) return undefined;
  const value = optionValue(run.snapshot.argv, '-logfile');
  const name = value === undefined ? undefined : runFileName('-logfile', value);
  return name === undefined ? undefined : files.find((file) => file.name === name);
}

/** The words of `warningsPlaceParts` as one text, or undefined where Warnings says nothing besides the diagnostics. */
export function warningsPlaceText(messages: MessagePlace, diagnostics: string, run: RunView): string | undefined {
  const parts = warningsPlaceParts(messages, diagnostics, run);
  return parts === undefined ? undefined : joined(parts);
}

function joined(parts: readonly PlacePart[]): string {
  return parts.map((part) => part.text).join('');
}
