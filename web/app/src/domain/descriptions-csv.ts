// The Descriptions as a CSV file (NCBI's "Descriptions Table (CSV)"): the columns of the table that the page shows, in its
// words and order, and the lines of the file as RFC 4180 writes them. The values are the engine's texts as the cells show them,
// so without the space that NCBI's tables pad a score below 10 with; nothing else is altered: a spreadsheet may read an ID that
// begins with "=" as a formula.
import type { SubjectValues } from './subject-values';

/** The values of a subject's row of NCBI's table, in the order of the columns, with the words of their headers. */
export const VALUE_COLUMNS = [
  { key: 'max_score', label: 'Max Score' },
  { key: 'total_score', label: 'Total Score' },
  { key: 'query_cover', label: 'Query Cover' },
  { key: 'e_value', label: 'E value' },
  { key: 'percent_identity', label: 'Per. Ident' },
] as const satisfies readonly { readonly key: keyof NonNullable<SubjectValues['text']>; readonly label: string }[];

/** What the table shows of a subject. */
export interface DescriptionsRow {
  /** The ID that the results show. */
  readonly id: string;
  readonly length: number;
  /** The texts of its row of NCBI's table, or none (null, undefined): NCBI's table has no row for it, and the cells are empty. */
  readonly values: SubjectValues['text'] | undefined;
}

/** A field as RFC 4180 writes it: in quotes, its quotes doubled, when it holds `,` `"` CR or LF. */
const csvField = (text: string): string => (/[",\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text);

/** A record of the file, which ends with CR LF, as every one does (RFC 4180). */
const csvRecord = (fields: readonly string[]): string => `${fields.map(csvField).join(',')}\r\n`;

/** The words of the columns. */
export const DESCRIPTIONS_CSV_HEADER = csvRecord(['Description', ...VALUE_COLUMNS.map(({ label }) => label), 'Length', 'Subject ID']);

/** The record of a subject, with its description. */
export const descriptionsCsvRecord = (title: string, { id, length, values }: DescriptionsRow): string =>
  csvRecord([title, ...VALUE_COLUMNS.map(({ key }) => values?.[key]?.trimStart() ?? ''), String(length), id]);
