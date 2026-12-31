// What the page says of a session file that was saved or opened: the runs, and what the file does not have (`notInFile`).
import type { NotInFile } from '../domain/saved-session-runs';
import type { SessionMessage } from './session-file';

/** Lines of one kind that a message shows one by one; more of them are counted in one line. */
const MOST_LINES = 5;

type Lists = SessionMessage['lists'];
/** The lists that have an item. */
const filled = (lists: Lists): Lists => lists.filter(({ items }) => items.length > 0);

/** The completed searches of the page that the file could not have, and the runs that no file has. */
export interface NotSaved {
  /** The runs that were to be saved, with the reason: each is named. */
  readonly refused: readonly { readonly number: number; readonly problem: string }[];
  readonly without: readonly ('cancelled' | 'failed' | 'unfinished' | 'tool')[];
}

const notSaved = ({ refused, without }: NotSaved): Lists => [
  { title: 'Could not be saved:', items: refused.toSorted((a, b) => a.number - b.number).map(({ number, problem }) => `Run ${number}: ${problem}`) },
  { title: 'Not saved:', items: [...new Set(without)].map((kind) => aside(without.filter((one) => one === kind).length, kind)) },
];

const aside = (count: number, kind: NotSaved['without'][number]): string => (kind === 'tool' ? `${count} ${count === 1 ? 'run of a tool' : 'runs of tools'}` : counted(count, `${kind} run`));
const counted = (count: number, what: string): string => `${count} ${what}${count === 1 ? '' : 's'}`;

/** What is missing of run `number`. */
export interface Lack {
  readonly number: number;
  readonly item: NotInFile;
}

export function savedMessage(text: string, runs: NotSaved, lacks: readonly Lack[]): SessionMessage {
  const lists = filled([...notSaved(runs), { title: 'Not in the file:', items: lackLines(lacks) }]);
  return { kind: lists.length === 0 ? 'info' : 'partial', text, lists };
}

export const noneSavedMessage = (runs: NotSaved): SessionMessage => ({
  kind: 'error',
  text: 'The session was not saved: no run of it can be in a session file.',
  lists: filled(notSaved(runs)),
});

/** `numbers`: of each run of the file, in its order, the number in the file and the one on the page. */
export function openedMessage(name: string, numbers: readonly (readonly [inFile: number, here: number])[], lacks: readonly Lack[]): SessionMessage {
  // The numbers of both rise together (`loadedRuns`).
  const changed = numbers.filter(([inFile, here]) => inFile !== here);
  const renumbered = changed.length === 0 ? '' : ` ${runsText(changed.map(([inFile]) => inFile))} of the file ${changed.length === 1 ? 'is' : 'are'} ${runsText(changed.map(([, here]) => here))} here.`;
  const misread = ({ item }: Lack): boolean => item.what === 'sequences' && item.why !== undefined;
  const lists = filled([
    { title: 'Not in the file:', items: lackLines(lacks.filter((lack) => !misread(lack))) },
    { title: 'In the file, but this LOSAT Web does not read them as the run did:', items: lackLines(lacks.filter(misread)) },
  ]);
  return { kind: lists.length === 0 ? 'info' : 'partial', text: `Opened ${runsText(numbers.map(([, here]) => here))} from ${name}.${renumbered}`, lists };
}

/** "Run 2", "Runs 1 and 2", "Runs 1 to 3, 5 and 7". */
export function runsText(numbers: readonly number[]): string {
  const ranges: [number, number][] = [];
  for (const number of new Set(numbers.toSorted((a, b) => a - b))) {
    const last = ranges.at(-1);
    if (last !== undefined && number === last[1] + 1) last[1] = number;
    else ranges.push([number, number]);
  }
  const items = ranges.flatMap(([from, to]) => (to - from > 1 ? [`${from} to ${to}`] : from === to ? [`${from}`] : [`${from}`, `${to}`]));
  return `Run${items.length === 1 && ranges[0]![0] === ranges[0]![1] ? '' : 's'} ${items.length === 1 ? items[0] : `${items.slice(0, -1).join(', ')} and ${items.at(-1)}`}`;
}

/** One line for each thing that is missing, with all the runs that lack it; of more than MOST_LINES of a kind, one line. */
export function lackLines(lacks: readonly Lack[]): readonly string[] {
  const kinds = new Map<string, Map<string, { readonly item: NotInFile; readonly numbers: number[] }>>();
  for (const { number, item } of lacks) {
    const kind = kindOf(item);
    const things = kinds.get(kind) ?? new Map<string, { readonly item: NotInFile; readonly numbers: number[] }>();
    kinds.set(kind, things);
    // The outputs made of the runs are one thing: their number.
    const key = item.what === 'made-outputs' ? '' : JSON.stringify(item);
    const thing = things.get(key);
    if (thing === undefined) things.set(key, { item, numbers: [number] });
    else thing.numbers.push(number);
  }
  return [...kinds].flatMap(([kind, things]) => {
    const all = [...things.values()];
    const runs = runsText(all.flatMap(({ numbers }) => numbers));
    if (kind === 'made-outputs') return [`${counted(lacks.reduce((sum, { item }) => sum + (item.what === 'made-outputs' ? item.count : 0), 0), 'output')} that blast_formatter made of ${runs}`];
    if (all.length > MOST_LINES) return [manyText(all.map(({ item }) => item), runs)];
    return all.map(({ item, numbers }) => lackText(item, runsText(numbers)));
  });
}

const kindOf = (item: NotInFile): string => (item.what === 'database' ? `database ${item.repeats === true} ${item.madeBy !== undefined}` : item.what);

const DATABASE_NEED = 'which other output formats and the letters of the sequences need';

function lackText(item: NotInFile, runs: string): string {
  switch (item.what) {
    case 'sequences':
      return `the sequences of the ${item.role} ${item.name} of ${runs}${item.why === undefined ? '' : `: ${item.why}`}`;
    case 'database': {
      const made = item.madeBy === undefined ? '' : ` (made by Run ${item.madeBy} on this page: download its files to keep it)`;
      return item.repeats === true ? `the repeats database ${item.name} of ${runs}${made}, which searching again needs` : `the database ${item.name} of ${runs}${made}, ${DATABASE_NEED}`;
    }
    case 'files':
      return `${item.files.length === 1 ? 'the file' : 'the files'} of ${runs} that searching again needs: ${item.files.map(({ flag, name }) => `${flag} ${name}`).join(', ')}`;
    case 'made-outputs':
      return `${counted(item.count, 'output')} that blast_formatter made of ${runs}`;
  }
}

/** `items`: the things of one kind. */
function manyText(items: readonly NotInFile[], runs: string): string {
  const count = items.length;
  const item = items[0]!;
  switch (item.what) {
    case 'sequences':
      return `the sequences of ${count} inputs of ${runs}${item.why === undefined ? '' : `, the first of them: ${item.why}`}`;
    case 'database': {
      const made = item.madeBy === undefined ? '' : ' (made on this page: download their files to keep them)';
      return item.repeats === true ? `the ${count} repeats databases of ${runs}${made}, which searching again needs` : `the ${count} databases of ${runs}${made}, ${DATABASE_NEED}`;
    }
    default: {
      const flags = [...new Set(items.flatMap((one) => (one.what === 'files' ? one.files.map(({ flag }) => flag) : [])))];
      return `the files of ${runs} that searching again needs: those of ${flags.length === 1 ? flags[0] : `${flags.slice(0, -1).join(', ')} and ${flags.at(-1)}`}`;
    }
  }
}
