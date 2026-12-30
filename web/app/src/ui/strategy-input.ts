// What the form says, in the Query and in the Subject, of the search strategy file that the search takes its options from: which
// sequences or which database of the file are searched, or that the form's own take their place (NCBI: "Overriding query in
// saved strategy", "Overriding database/subject in saved strategy", which the results' warnings say).
import type { InputRole } from 'losat/domain';
import type { SearchDraft } from '../application/draft';
import { chooseDatabaseText, databaseOf, databasesText, WITHOUT_LISTS, type StrategySupply, type SuppliedInput } from '../application/strategy-supply';
import type { SuppliedInputs } from '../domain/run';
import { cutText } from '../domain/settings-file';
import { formatCount } from './format';

type Draft = Pick<SearchDraft, 'state' | 'supply' | 'giver' | 'otherKindOfDatabase'>;

export function strategyInputText(draft: Draft, role: InputRole): string | undefined {
  const supply = draft.supply();
  if (supply === undefined) return undefined;
  if (role === 'subject') {
    const text = draft.otherKindOfDatabase() ?? (supply.databases.length === 0 ? undefined : databaseText(draft, supply));
    if (text !== undefined) return text;
  }
  const input = supply[role];
  if (input === undefined) return undefined;
  const count = input.source.base!.records.count;
  const sequences = `${formatCount(count)} ${count === 1 ? 'sequence' : 'sequences'}`;
  const giver = draft.giver(role);
  if (giver === 'strategy') return `From the search strategy file: ${sequences}${role === 'query' ? rangeText(supply.queryRange, count) : ''}: ${titlesText(input, count)}`;
  if (giver !== undefined) return `The search strategy file has ${sequences} for the ${role} too: the ${role} chosen here is searched instead.`;
  // The Subject waits for a database, or the Query for a file.
  return `The search strategy file has ${sequences} for the ${role} too: choose FASTA sequences to search ${count === 1 ? 'it' : 'them'}.`;
}

function databaseText(draft: Draft, supply: StrategySupply): string {
  const { database } = draft.state.get();
  const { selected, remembered, discovery } = database;
  const names = `The search strategy file names ${databasesText(supply)}`;
  const giver = draft.giver('subject');
  if (giver === 'strategy') return `${names}: it is searched, with the lists and masks that the file may have for it.`;
  if (giver === 'sequences') return `${names}: the subject chosen here is searched instead.`;
  if (giver === 'database') {
    if (selected === databaseOf(supply)) return `${names}: it is searched with the lists and masks set here, not with those of the file.`;
    const there = supply.databases.length > 1 || discovery?.databases.some(({ name }) => name === databaseOf(supply)) === true;
    return `${names}${there ? '' : ', which is not in the files chosen'}: ${selected!} is searched instead, ${WITHOUT_LISTS}.`;
  }
  // The form asks for a database of the user's or of a run again.
  if (remembered !== undefined && remembered.name !== databaseOf(supply)) return `${names}: ${remembered.name} is searched instead once it is chosen again, ${WITHOUT_LISTS}.`;
  return `${names}: ${chooseDatabaseText(supply)}`;
}

/** The part of the queries that the file has searched (`-query_loc`), as the engine searches it. */
export function rangeText(range: SuppliedInputs['queryRange'], count: number): string {
  if (range === undefined) return '';
  const of = count === 1 ? '' : ' of each';
  return range.to === undefined ? `, letters ${formatCount(range.from)} to the end${of}` : `, letters ${formatCount(range.from)} to ${formatCount(range.to)}${of}`;
}

function titlesText({ titles }: SuppliedInput, count: number): string {
  const more = count - titles.length;
  return `${titles.map((title) => cutText(title)).join('; ')}${more > 0 ? `; and ${formatCount(more)} more` : ''}`;
}
