// What the form says, in the Query and in the Subject, of the search strategy file that the search takes its options from: which
// sequences or which database of the file are searched, or that the form's own take their place (NCBI: "Overriding query in
// saved strategy", "Overriding database/subject in saved strategy", which the results' warnings say).
import type { InputRole } from 'losat/domain';
import type { SearchDraft } from '../application/draft';
import type { StrategySupply, SuppliedInput } from '../application/strategy-supply';
import { cutText } from '../domain/settings-file';
import { formatCount } from './format';

export function strategyInputText(draft: Pick<SearchDraft, 'state' | 'supply' | 'supplied' | 'otherKindOfDatabase'>, role: InputRole): string | undefined {
  const supply = draft.supply();
  if (supply === undefined) return undefined;
  const used = draft.supplied().includes(role);
  if (role === 'subject' && supply.database !== undefined) return databaseText(draft, supply.database, used);
  const input = supply[role];
  if (input === undefined) return undefined;
  const count = input.source.base!.records.count;
  const sequences = `${formatCount(count)} ${count === 1 ? 'sequence' : 'sequences'}`;
  if (!used) return hasOwn(draft, role) ? `The search strategy file has ${sequences} for the ${role} too: the ${role} chosen here is searched instead.` : undefined;
  return `From the search strategy file: ${sequences}${role === 'query' ? rangeText(supply, count) : ''}: ${titlesText(input, count)}`;
}

function databaseText(draft: Pick<SearchDraft, 'state' | 'otherKindOfDatabase'>, name: string, used: boolean): string {
  const { subjectSource, database } = draft.state.get();
  const names = `The search strategy file names the database ${name}`;
  if (used) return `${names}: it is searched.`;
  if (hasOwn(draft, 'subject')) {
    if (subjectSource === 'fasta') return `${names}: the subject chosen here is searched instead.`;
    if (database.selected === name) return `${names}: it is searched with the masking and filters set here.`;
    const there = database.discovery?.databases.some((each) => each.name === name) === true;
    return `${names}${there ? '' : ', which is not in the files chosen'}: ${database.selected!} is searched instead.`;
  }
  const other = draft.otherKindOfDatabase();
  if (other !== undefined) return other;
  if (subjectSource === 'database' && database.discovery !== undefined) return `${names}, which is not in the files chosen.`;
  return subjectSource === 'database' ? `${names}: choose its folder or files.` : `${names}: choose it under Database.`;
}

/** Whether the form gives the role an input of its own. */
function hasOwn(draft: Pick<SearchDraft, 'state'>, role: InputRole): boolean {
  const state = draft.state.get();
  if (role === 'query' && state.querySource !== 'fasta') return state.queryFile.file !== undefined;
  if (role === 'subject' && state.subjectSource === 'database') return state.database.selected !== undefined;
  return state[role].sources.length > 0;
}

/** The part of the queries that the file has searched (`-query_loc`), as the engine searches it. */
function rangeText({ queryRange: range }: StrategySupply, count: number): string {
  if (range === undefined) return '';
  const of = count === 1 ? '' : ' of each';
  return range.to === undefined ? `, letters ${formatCount(range.from)} to the end${of}` : `, letters ${formatCount(range.from)} to ${formatCount(range.to)}${of}`;
}

function titlesText({ titles }: SuppliedInput, count: number): string {
  const more = count - titles.length;
  return `${titles.map((title) => cutText(title)).join('; ')}${more > 0 ? `; and ${formatCount(more)} more` : ''}`;
}
