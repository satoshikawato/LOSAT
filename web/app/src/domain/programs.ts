import { PROGRAM_INPUTS, WINDOW_MASKER_FLAG, WINDOW_MASKER_TAXID_FLAG, type FastaParserKind, type InputRole, type PrintedKind, type ProgramId, type SequenceKind } from 'losat/domain';
import { FILTERING_DB_FLAG } from './blast-db';
// Program descriptors: the only place that lists what differs between programs in the UI
// (plan §2.1 "O"). A descriptor says which engine options the search form shows, in which
// section, where on the screen and under which label; the sections and labels are those of
// NCBI BLAST's two-sequence page (docs/web/ncbi_ui_mapping.md §1). Defaults, choices and
// help text come from the engine (`describe`), not from here (plan §5.3, DW-4); a field whose
// flag the engine does not describe is not shown.

/**
 * How the form edits an option's value. Every kind writes the text as the user chose it
 * (the engine's parser reads it, as on the command line); none checks BLAST's rules.
 * - `text`: free text (numbers too: the engine's parser decides what it accepts).
 * - `choice`: a list; the choices are `describe`'s, or the field's own `choices` where
 *   `describe` writes them only in the help text.
 * - `radio`: a choice shown as radio buttons (the task, in "Task Selection"); the
 *   engine's default is checked while nothing is set.
 * - `boolean`: an option that takes `true` or `false`.
 * - `flag`: an option without a value, written alone.
 * - `gencode`: a genetic code; the engine's list (`describe` `query_gencodes` /
 *   `subject_gencodes`) gives the choices.
 * - `filter`: a low complexity filter (`no`, `yes` or the filter's arguments): NCBI's "Low
 *   complexity regions" checkbox, with the value in a text box while it is checked.
 * - `file`: an option whose value is the name of a file that the user chooses (BLASTN's
 *   WindowMasker counts, PSIBLAST's PHI pattern): a checkbox, as NCBI's "Species-specific
 *   repeats" has, with the file chosen beside it. The value is `true` while the box is checked
 *   and no file is chosen (the argv writes nothing, and the search cannot start), and the file's
 *   name once it is. The run reads the file under the name that the argv gives it: the counts
 *   through their own path (the counts that LOSAT keeps), every other file in the run's directory
 *   (`assembleSearchDirectory`). The counts' row may offer the other way to name the counts, a
 *   taxonomy ID (`file.taxid`, line WW2).
 * - `taxid`: the taxonomy ID of a `file` field's row (BLASTN's `-window_masker_taxid`), shown in
 *   the row of its `file` field and not as a field of its own. The value is `true` while the
 *   box is checked and the ID is not typed (the argv writes nothing, and the search cannot start),
 *   and the ID as typed once it is.
 * - `database`: an option whose value is a local BLAST database chosen from a folder or files
 *   (BLASTN's `-filtering_db` repeats database). The value is `true` while enabled with no
 *   matching database chosen (nothing written to argv, and the search cannot start), and the
 *   database path once chosen.
 * - `file-text`: a tool option whose value is a file name typed in a text box or picked with
 *   "Choose file…" (`-ids`, `-exclude_ids`).
 */
export type FieldKind = 'text' | 'choice' | 'radio' | 'boolean' | 'flag' | 'gencode' | 'filter' | 'file' | 'taxid' | 'database' | 'file-text';

export interface ParameterField {
  readonly flag: string;
  readonly label: string;
  readonly kind: FieldKind;
  /** For `boolean` fields: show as a select with NCBI's default spelling (`F`, `T`, `false`), writing `true`/`false`, instead of a checkbox. */
  readonly select?: true;
  /** For `choice` and `radio` fields whose choices `describe` gives only in its help text. */
  readonly choices?: readonly string[];
  /** Names shown for choices (NCBI's words); the value written is the choice itself. */
  readonly choiceLabels?: Readonly<Record<string, string>>;
  /** For `text` fields: a hint for the on-screen keyboard. */
  readonly inputMode?: 'numeric' | 'decimal' | 'text';
  /**
   * For `text` fields: the values of NCBI's select, offered in a select (one list, or a list per
   * task); its "Other" takes any other value in a text box, which the engine's parser reads.
   */
  readonly list?: readonly string[] | Readonly<Record<string, readonly string[]>>;
  /** NCBI's sentence beside the control ("Select the maximum number of aligned sequences to display"). */
  readonly hint?: string;
  /**
   * For `file` fields: the name of the file ("WindowMasker counts"), and the sentence that asks for it
   * while the box is checked without one; and the `taxid` field that names the counts by a taxonomy
   * ID instead (its flag, and the sentence that asks for the ID).
   */
  readonly file?: { readonly label: string; readonly missing: string; readonly taxid?: { readonly flag: string; readonly missing: string } };
  /** For `database` fields (BLASTN `-filtering_db`): required molecule type and prompt when none is chosen. */
  readonly database?: { readonly kind: SequenceKind; readonly missing: string };
  /**
   * The name of a row that shows this field with its neighbours of the same row (NCBI's
   * "Match/Mismatch Scores", "Gap Costs", "Filter" and "Mask").
   */
  readonly row?: string;
}

/**
 * NCBI's select of a row of two fields, in NCBI's order: "Match/Mismatch Scores" (1,-2 writes
 * -reward 1 -penalty -2) and "Gap Costs" ("Existence: 11 Extension: 1" writes -gapopen 11
 * -gapextend 1). Its "Other" shows the two fields. The values are those of NCBI's page; which
 * pairs the engine reads is still its `validate`'s and its search's to say.
 */
export interface PairSelect {
  /** NCBI's id of the select (`matchscores`, `gapcosts`). */
  readonly id: string;
  /** What separates the two values in NCBI's values ("1,-2", "11 1"). */
  readonly separator: ',' | ' ';
  /**
   * The options whose values (as the search uses them, joined with ",") choose the list: the
   * matrix, or BLASTN's scores. One list (key '') without.
   */
  readonly by?: readonly string[];
  readonly lists: Readonly<Record<string, readonly string[]>>;
  /** NCBI's default of each list (its "Deflt"), which a change of the list chooses. */
  readonly defaults?: Readonly<Record<string, string>>;
  /** Values offered for these tasks only, and then the default of their list (NCBI's "Linear" gap costs of megablast). */
  readonly only?: { readonly tasks: readonly string[]; readonly values: readonly string[] };
  /** NCBI's words for a value ("Existence: 11 Extension: 1"); the value itself without. */
  readonly labels?: (value: string) => string;
}

/**
 * Where a section is shown: in "Task Selection", in the query's or the subject's block
 * (the genetic codes), or under "Algorithm parameters".
 */
export type SectionPlacement = 'program' | 'query' | 'subject' | 'algorithm';

export interface ParameterSection {
  readonly title: string;
  readonly placement: SectionPlacement;
  readonly fields: readonly ParameterField[];
  /**
   * A section shown only while this option's value (set, or else the engine's default) is
   * one of `values`, or while one of the section's own fields has a value, so that a value
   * is never written to the argv from a hidden field (NCBI's "Discontiguous Word Options").
   */
  readonly shownFor?: { readonly flag: string; readonly values: readonly string[] };
  /** NCBI's selects of the section's rows of two fields, by row name. */
  readonly pairs?: Readonly<Record<string, PairSelect>>;
  /**
   * Options that BLAST reads only together (each requires the others: NCBI's "Discontiguous
   * Word Options"), with the values of NCBI's page, which are the engine's for the task that
   * shows the section: a value set in one writes the others too, at their values set or else
   * these, so that the argv never holds one alone.
   */
  readonly together?: Readonly<Record<string, string>>;
}

export interface ProgramDescriptor {
  readonly id: ProgramId;
  /** Tab label (the maintainer's decision before S12: the NCBI program names). */
  readonly label: string;
  /** The sentence under the tabs (NCBI's "BLASTN programs search ..."). */
  readonly summary: string;
  /** What the program searches, for the line beside the "Run LOSAT" button ("nucleotide subjects"). */
  readonly searches: string;
  /** The query, where the line beside the "Run LOSAT" button names it ("protein query"). */
  readonly queryNote?: string;
  /** What each task is for, after the task's name in the line beside the "Run LOSAT" button. */
  readonly taskNotes?: Readonly<Record<string, string>>;
  readonly query: SequenceKind;
  readonly subject: SequenceKind;
  /**
   * The search form. The order of the sections and fields is the order of the argv: the
   * task first, as on a command line, then the genetic codes and the algorithm parameters
   * in the order of the page.
   */
  readonly sections: readonly ParameterSection[];
}

const integer = { kind: 'text', inputMode: 'numeric' } as const;
const decimal = { kind: 'text', inputMode: 'decimal' } as const;
/** NCBI's matrix select, in its order; "Other" takes the other names that the engine reads. */
export const MATRICES: readonly string[] = ['PAM30', 'PAM70', 'BLOSUM90', 'BLOSUM80', 'BLOSUM62', 'BLOSUM50', 'BLOSUM45', 'PAM250'];
/** NCBI's word size selects of the protein programs. */
export const PROTEIN_WORD_SIZES: readonly string[] = ['2', '3', '5', '6'];
/** NCBI's compositional adjustments. */
export const COMPOSITION_MODES: readonly string[] = ['0', '1', '2', '3'];

// General Parameters.
const maxTargetSeqs: ParameterField = {
  flag: '-max_target_seqs',
  label: 'Max target sequences',
  ...integer,
  list: ['10', '50', '100', '250', '500', '1000', '5000'],
  hint: 'Select the maximum number of aligned sequences to display',
};
const evalue: ParameterField = { flag: '-evalue', label: 'Expect threshold', ...decimal };
const wordSize: ParameterField = { flag: '-word_size', label: 'Word size', ...integer, list: PROTEIN_WORD_SIZES };
// NCBI's "Max matches in a query range" (HSP_RANGE_MAX) is BLAST+'s -culling_limit.
const cullingLimit: ParameterField = { flag: '-culling_limit', label: 'Max matches in a query range', ...integer };
// Scoring Parameters: NCBI's "Gap Costs" select writes the two costs of its row.
const matrix: ParameterField = { flag: '-matrix', label: 'Matrix', kind: 'text', list: MATRICES };
const gapOpen: ParameterField = { flag: '-gapopen', label: 'Existence', row: 'Gap Costs', ...integer };
const gapExtend: ParameterField = { flag: '-gapextend', label: 'Extension', row: 'Gap Costs', ...integer };
const gapCostsLabel = (value: string): string => {
  const [existence, extension] = value.split(' ');
  return value === '0 0' ? 'Linear' : `Existence: ${existence} Extension: ${extension}`;
};
// NCBI's lists of BLASTN's two-sequence page (gapcosts_1-2 ...): each pair of scores has its own,
// and megablast's "Linear" (0 0) is the default where it is listed.
// 0,0 is rmblastn's matrix-only scoring, which NCBI's page does not offer: LOSAT offers it with that task only.
const MATCH_SCORES: PairSelect = {
  id: 'matchscores',
  separator: ',',
  lists: { '': ['1,-2', '1,-3', '1,-4', '2,-3', '4,-5', '1,-1', '0,0'] },
  only: { tasks: ['rmblastn'], values: ['0,0'] },
};
const NUCLEOTIDE_GAP_COSTS: PairSelect = {
  id: 'gapcosts',
  separator: ' ',
  by: ['-reward', '-penalty'],
  lists: {
    '1,-2': ['0 0', '5 2', '2 2', '1 2', '0 2', '3 1', '2 1', '1 1'],
    '1,-3': ['0 0', '5 2', '2 2', '1 2', '0 2', '2 1', '1 1'],
    '1,-4': ['0 0', '5 2', '1 2', '0 2', '2 1', '1 1'],
    '2,-3': ['0 0', '4 4', '2 4', '0 4', '3 3', '6 2', '5 2', '4 2', '2 2'],
    '4,-5': ['0 0', '12 8', '6 5', '5 5', '4 5', '3 5'],
    '1,-1': ['5 2', '3 2', '2 2', '1 2', '0 2', '4 1', '3 1', '2 1'],
    // Matrix-only scoring checks the gap costs against the matrix of reward 1 and penalty -3
    // (NCBI's blast_setup.c:352-367), so it takes the list of 1,-3.
    '0,0': ['0 0', '5 2', '2 2', '1 2', '0 2', '2 1', '1 1'],
  },
  defaults: { '1,-2': '5 2', '1,-3': '5 2', '1,-4': '5 2', '2,-3': '5 2', '4,-5': '12 8', '1,-1': '5 2', '0,0': '5 2' },
  only: { tasks: ['megablast'], values: ['0 0'] },
  labels: gapCostsLabel,
};
// NCBI's gap costs of BLOSUM62, all of which LOSAT's BLASTP, BLASTX and TBLASTN read.
const BLOSUM62_GAP_COSTS = ['11 2', '10 2', '9 2', '8 2', '7 2', '6 2', '13 1', '12 1', '11 1', '10 1', '9 1'];
// NCBI's lists of the protein programs' pages (the same on BLASTP's, BLASTX's, TBLASTN's and TBLASTX's), by matrix.
export const PROTEIN_GAP_COSTS: PairSelect = {
  id: 'gapcosts',
  separator: ' ',
  by: ['-matrix'],
  lists: {
    BLOSUM62: BLOSUM62_GAP_COSTS,
    PAM30: ['7 2', '6 2', '5 2', '10 1', '9 1', '8 1', '13 3', '15 3', '14 1', '14 2'],
    PAM70: ['8 2', '7 2', '6 2', '11 1', '10 1', '9 1', '12 3', '11 2'],
    BLOSUM80: ['8 2', '7 2', '6 2', '11 1', '10 1', '9 1'],
    BLOSUM45: ['13 3', '12 3', '11 3', '10 3', '15 2', '14 2', '13 2', '12 2', '19 1', '18 1', '17 1', '16 1'],
    BLOSUM50: ['13 3', '12 3', '11 3', '10 3', '9 3', '16 2', '15 2', '14 2', '13 2', '12 2', '19 1', '18 1', '17 1', '16 1', '15 1'],
    PAM250: ['15 3', '14 3', '13 3', '12 3', '11 3', '17 2', '16 2', '15 2', '14 2', '13 2', '21 1', '20 1', '19 1', '18 1', '17 1'],
    BLOSUM90: ['9 2', '8 2', '7 2', '6 2', '11 1', '10 1', '9 1'],
  },
  defaults: {
    BLOSUM62: '11 1',
    PAM30: '9 1',
    PAM70: '10 1',
    BLOSUM80: '10 1',
    BLOSUM45: '14 2',
    BLOSUM50: '13 2',
    PAM250: '15 2',
    BLOSUM90: '10 1',
  },
  labels: gapCostsLabel,
};
const PROTEIN_SCORING: Pick<ParameterSection, 'pairs'> = { pairs: { 'Gap Costs': PROTEIN_GAP_COSTS } };
// LOSAT's BLASTP and BLASTX score with NCBI's matrices and the gap costs of their lists and adjust
// with every mode. BLASTP also takes IDENTITY, which NCBI's page does not list ("Other"; its modes
// reset to 0 with NCBI's warning); BLASTX's gapped search stops at IDENTITY with NCBI BLAST+'s own
// error, as NCBI's does (the adapter's tests of the runs check it; the engine's e2e of the selects
// checks NCBI's matrices).
// `describe` explains the values of -comp_based_stats only in its help text; the names are NCBI's.
const compBasedStats: ParameterField = {
  flag: '-comp_based_stats',
  label: 'Compositional adjustments',
  kind: 'choice',
  choices: COMPOSITION_MODES,
  choiceLabels: {
    '0': '0: No adjustment',
    '1': '1: Composition-based statistics',
    '2': '2: Conditional compositional score matrix adjustment',
    '3': '3: Universal compositional score matrix adjustment',
  },
};
// Filters and Masking: NCBI's "Filter" row, its "Low complexity regions" checkbox.
const seg: ParameterField = { flag: '-seg', label: 'Low complexity regions', kind: 'filter', row: 'Filter' };
// NCBI's "Mask" row: two checkboxes.
const softMasking: ParameterField = { flag: '-soft_masking', label: 'Mask for lookup table only', kind: 'boolean', row: 'Mask' };
// NCBI's "Species-specific repeats filter for:" (a select of organisms) is, here, the WindowMasker counts of
// a taxonomy ID (-window_masker_taxid, downloaded from NCBI when the user asks) or a counts file of the
// user's own (-window_masker_db); NCBI's list of organisms is not offered.
const windowMasker: ParameterField = {
  flag: WINDOW_MASKER_FLAG,
  label: 'Species-specific repeats filter for:',
  kind: 'file',
  row: 'Filter',
  file: {
    label: 'WindowMasker counts',
    missing: 'Choose the WindowMasker counts file.',
    taxid: { flag: WINDOW_MASKER_TAXID_FLAG, missing: 'Enter a taxonomy ID.' },
  },
  hint: "wmasker.obinary from NCBI's windowmasker_files, or an obinary or binary file made by windowmasker -mk_counts",
};
// The taxonomy ID of the same row: it names the counts that the user downloads from NCBI (WW2).
// Its label is the row's: "Additional options" refuses the flag as set in the form under that name.
const windowMaskerTaxid: ParameterField = {
  flag: WINDOW_MASKER_TAXID_FLAG,
  label: 'Species-specific repeats filter for:',
  kind: 'taxid',
  row: 'Filter',
  inputMode: 'numeric',
};
const filteringDb: ParameterField = {
  flag: FILTERING_DB_FLAG,
  label: 'Repeats database',
  kind: 'database',
  database: { kind: 'nucleotide', missing: 'Choose a repeats database folder or files.' },
  hint: 'Local nucleotide BLAST database of repeats for query masking',
};
const lcaseMasking: ParameterField = { flag: '-lcase_masking', label: 'Mask lower case letters', kind: 'flag', row: 'Mask' };
// Other Parameters: LOSAT's options that NCBI's page does not show.
const maxHsps: ParameterField = { flag: '-max_hsps', label: 'Max HSPs per subject', ...integer };
const subjectBestHit: ParameterField = { flag: '-subject_besthit', label: 'Subject best hit', kind: 'flag' };
// BLAST+'s Best Hit algorithm (-best_hit_overhang, -best_hit_score_edge): either turns it on, the other is then 0.1.
const bestHitOverhang: ParameterField = { flag: '-best_hit_overhang', label: 'Best hit overhang', ...decimal };
const bestHitScoreEdge: ParameterField = { flag: '-best_hit_score_edge', label: 'Best hit score edge', ...decimal };
const threshold: ParameterField = { flag: '-threshold', label: 'Neighboring words threshold', ...decimal };
const windowSize: ParameterField = { flag: '-window_size', label: 'Two-hit window size', ...integer };
const xdropUngap: ParameterField = { flag: '-xdrop_ungap', label: 'X-dropoff, ungapped (bits)', ...decimal };
const xdropGap: ParameterField = { flag: '-xdrop_gap', label: 'X-dropoff, preliminary gapped (bits)', ...decimal };
const xdropGapFinal: ParameterField = { flag: '-xdrop_gap_final', label: 'X-dropoff, final gapped (bits)', ...decimal };
// BLASTX, TBLASTN and TBLASTX: -sum_stats (NCBI's page does not show it).
const sumStats: ParameterField = { flag: '-sum_stats', label: 'Sum statistics', kind: 'boolean' };

// BLAST+'s -num_descriptions / -num_alignments (NCBI's page has them as "Descriptions" / "Alignments" of its
// display settings; they also set the hit list sizes, so a run may search twice, abi_v2.md §7).
const numDescriptions: ParameterField = { flag: '-num_descriptions', label: 'Number of descriptions', ...integer };
const numAlignments: ParameterField = { flag: '-num_alignments', label: 'Number of alignments', ...integer };
// BLAST+'s options of the pairwise report (outfmt 0), which NCBI's page offers among the formatting
// options of its results. `describe` lists the sort orders only in its help text; the names are its words.
const lineLength: ParameterField = { flag: '-line_length', label: 'Alignment line length', ...integer };
const SORT_ORDERS: readonly string[] = ['0', '1', '2', '3', '4'];
const sortHits: ParameterField = {
  flag: '-sorthits',
  label: 'Sort hits by',
  kind: 'choice',
  choices: SORT_ORDERS,
  choiceLabels: {
    '0': '0: Sort by evalue',
    '1': '1: Sort by bit score',
    '2': '2: Sort by total score',
    '3': '3: Sort by percent identity',
    '4': '4: Sort by query coverage',
  },
};
const sortHsps: ParameterField = {
  flag: '-sorthsps',
  label: 'Sort HSPs by',
  kind: 'choice',
  choices: SORT_ORDERS,
  choiceLabels: {
    '0': '0: Sort by hsp evalue',
    '1': '1: Sort by hsp score',
    '2': '2: Sort by hsp query start',
    '3': '3: Sort by hsp percent identity',
    '4': '4: Sort by hsp subject start',
  },
};

const OTHER = 'Other Parameters';

export const PROGRAMS: readonly ProgramDescriptor[] = Object.freeze([
  {
    id: 'blastn',
    label: 'BLASTN',
    summary: 'BLASTN mode searches nucleotide subjects using a nucleotide query.',
    searches: 'nucleotide subjects',
    taskNotes: {
      megablast: 'optimized for highly similar sequences',
      'dc-megablast': 'optimized for more dissimilar sequences',
      blastn: 'optimized for somewhat similar sequences',
      'blastn-short': 'optimized for short sequences',
      rmblastn: 'scores from the matrix alone',
    },
    ...PROGRAM_INPUTS.blastn,
    sections: [
      {
        title: 'Task Selection',
        placement: 'program',
        fields: [
          // `describe` lists the tasks in the order of NCBI's page. LOSAT adds blastn-short,
          // which NCBI's page replaces with its "Short queries" adjustment, and rmblastn, a task
          // of NCBI's command line that its page does not offer.
          {
            flag: '-task',
            label: 'Optimize for',
            kind: 'radio',
            choiceLabels: {
              megablast: 'Highly similar sequences (megablast)',
              'dc-megablast': 'More dissimilar sequences (discontiguous megablast)',
              blastn: 'Somewhat similar sequences (blastn)',
              'blastn-short': 'Short sequences (blastn-short)',
              rmblastn: 'Scores from the matrix alone (rmblastn)',
            },
          },
        ],
      },
      {
        title: 'General Parameters',
        placement: 'algorithm',
        fields: [
          maxTargetSeqs,
          evalue,
          {
            ...wordSize,
            list: {
              megablast: ['16', '20', '24', '28', '32', '48', '64'],
              'dc-megablast': ['11', '12'],
              blastn: ['7', '11', '15'],
              'blastn-short': ['7', '11', '15'],
              rmblastn: ['7', '11', '15'],
            },
          },
          cullingLimit,
        ],
      },
      {
        title: 'Scoring Parameters',
        placement: 'algorithm',
        fields: [
          { flag: '-reward', label: 'Match', row: 'Match/Mismatch Scores', ...integer },
          { flag: '-penalty', label: 'Mismatch', row: 'Match/Mismatch Scores', ...integer },
          gapOpen,
          gapExtend,
        ],
        pairs: { 'Match/Mismatch Scores': MATCH_SCORES, 'Gap Costs': NUCLEOTIDE_GAP_COSTS },
      },
      {
        title: 'Filters and Masking',
        placement: 'algorithm',
        fields: [
          { flag: '-dust', label: 'Low complexity regions', kind: 'filter', row: 'Filter' },
          windowMasker,
          windowMaskerTaxid,
          filteringDb,
          softMasking,
          lcaseMasking,
        ],
      },
      {
        title: 'Discontiguous Word Options',
        placement: 'algorithm',
        shownFor: { flag: '-task', values: ['dc-megablast'] },
        // BLAST+ requires the two together; dc-megablast's template is 18, coding.
        together: { '-template_length': '18', '-template_type': 'coding' },
        // `describe` lists the template values (NCBI's reader's sets).
        fields: [
          { flag: '-template_length', label: 'Template length', kind: 'choice' },
          { flag: '-template_type', label: 'Template type', kind: 'choice' },
        ],
      },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          maxHsps,
          { flag: '-perc_identity', label: 'Percent identity', ...decimal },
          subjectBestHit,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
  {
    id: 'blastp',
    label: 'BLASTP',
    summary: 'BLASTP mode searches protein subjects using a protein query.',
    searches: 'protein subjects',
    taskNotes: { blastp: 'protein-protein BLAST', 'blastp-fast': 'Quick BLASTP', 'blastp-short': 'optimized for short sequences' },
    ...PROGRAM_INPUTS.blastp,
    sections: [
      {
        title: 'Task Selection',
        placement: 'program',
        fields: [
          {
            flag: '-task',
            label: 'Algorithm',
            kind: 'radio',
            choiceLabels: {
              blastp: 'blastp (protein-protein BLAST)',
              'blastp-fast': 'Quick BLASTP (blastp-fast)',
              'blastp-short': 'Short sequences (blastp-short)',
            },
          },
        ],
      },
      // LOSAT's BLASTP reads word sizes 2 to 7 (4 and 7, which NCBI's select lacks, through "Other").
      { title: 'General Parameters', placement: 'algorithm', fields: [maxTargetSeqs, evalue, wordSize, cullingLimit] },
      {
        title: 'Scoring Parameters',
        placement: 'algorithm',
        fields: [matrix, gapOpen, gapExtend, compBasedStats],
        ...PROTEIN_SCORING,
      },
      { title: 'Filters and Masking', placement: 'algorithm', fields: [seg, softMasking, lcaseMasking] },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          threshold,
          windowSize,
          xdropUngap,
          xdropGap,
          xdropGapFinal,
          maxHsps,
          subjectBestHit,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
  {
    id: 'blastx',
    label: 'BLASTX',
    summary: 'BLASTX mode searches protein subjects using a translated nucleotide query.',
    searches: 'protein subjects',
    queryNote: 'translated nucleotide query',
    ...PROGRAM_INPUTS.blastx,
    sections: [
      { title: 'Task Selection', placement: 'program', fields: [{ flag: '-task', label: 'Algorithm', kind: 'radio' }] },
      { title: 'Genetic code', placement: 'query', fields: [{ flag: '-query_gencode', label: 'Genetic code', kind: 'gencode' }] },
      {
        title: 'General Parameters',
        placement: 'algorithm',
        fields: [maxTargetSeqs, evalue, wordSize, cullingLimit],
      },
      {
        title: 'Scoring Parameters',
        placement: 'algorithm',
        fields: [matrix, gapOpen, gapExtend, compBasedStats],
        ...PROTEIN_SCORING,
      },
      { title: 'Filters and Masking', placement: 'algorithm', fields: [seg, softMasking, lcaseMasking] },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          threshold,
          windowSize,
          xdropUngap,
          xdropGap,
          xdropGapFinal,
          maxHsps,
          { flag: '-strand', label: 'Query strand', kind: 'choice' },
          sumStats,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
  {
    id: 'tblastn',
    label: 'TBLASTN',
    summary: 'TBLASTN mode searches translated nucleotide subjects using a protein query.',
    searches: 'translated nucleotide subjects',
    queryNote: 'protein query',
    ...PROGRAM_INPUTS.tblastn,
    sections: [
      { title: 'Task Selection', placement: 'program', fields: [{ flag: '-task', label: 'Algorithm', kind: 'radio' }] },
      { title: 'Genetic code', placement: 'subject', fields: [{ flag: '-db_gencode', label: 'Genetic code', kind: 'gencode' }] },
      { title: 'General Parameters', placement: 'algorithm', fields: [maxTargetSeqs, evalue, wordSize, cullingLimit] },
      {
        title: 'Scoring Parameters',
        placement: 'algorithm',
        fields: [matrix, gapOpen, gapExtend, compBasedStats],
        ...PROTEIN_SCORING,
      },
      {
        title: 'Filters and Masking',
        placement: 'algorithm',
        fields: [seg, softMasking, lcaseMasking],
      },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          threshold,
          windowSize,
          xdropUngap,
          xdropGap,
          xdropGapFinal,
          sumStats,
          subjectBestHit,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
  {
    id: 'tblastx',
    label: 'TBLASTX',
    summary: 'TBLASTX mode searches translated nucleotide subjects using a translated nucleotide query.',
    searches: 'translated nucleotide subjects',
    queryNote: 'translated nucleotide query',
    ...PROGRAM_INPUTS.tblastx,
    sections: [
      { title: 'Genetic code', placement: 'query', fields: [{ flag: '-query_gencode', label: 'Genetic code', kind: 'gencode' }] },
      { title: 'Genetic code', placement: 'subject', fields: [{ flag: '-db_gencode', label: 'Genetic code', kind: 'gencode' }] },
      {
        title: 'General Parameters',
        placement: 'algorithm',
        // NCBI's select (2 and 3); LOSAT's TBLASTX reads word sizes 2 to 4, as NCBI's (4 after "Other").
        fields: [
          maxTargetSeqs,
          evalue,
          { ...wordSize, list: ['2', '3'] },
          cullingLimit,
        ],
      },
      // TBLASTX is ungapped: NCBI's page has the matrix and no gap costs.
      { title: 'Scoring Parameters', placement: 'algorithm', fields: [matrix] },
      { title: 'Filters and Masking', placement: 'algorithm', fields: [seg, softMasking, lcaseMasking] },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          threshold,
          windowSize,
          xdropUngap,
          { flag: '-strand', label: 'Query strand', kind: 'choice' },
          sumStats,
          subjectBestHit,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
  {
    id: 'psiblast',
    label: 'PSIBLAST',
    summary: 'PSI-BLAST iteratively searches protein subjects using a protein query, MSA, or PSSM.',
    searches: 'protein subjects',
    ...PROGRAM_INPUTS.psiblast,
    sections: [
      { title: 'General Parameters', placement: 'algorithm', fields: [maxTargetSeqs, evalue, wordSize, cullingLimit] },
      {
        title: 'Scoring Parameters',
        placement: 'algorithm',
        fields: [matrix, gapOpen, gapExtend, compBasedStats],
        ...PROTEIN_SCORING,
      },
      { title: 'Filters and Masking', placement: 'algorithm', fields: [seg, softMasking, lcaseMasking] },
      // The number of iterations decides what PSI-BLAST does, so it sits in Task Selection under the
      // Algorithm radios, not in the closed "Algorithm parameters" (one round is an ordinary BLASTP search).
      // The placement decides where it is drawn; this order is the command line's, -num_iterations
      // after the scoring and masking options and before the other PSI-BLAST options.
      // The PHI pattern makes the search a PHI-BLAST search, so it sits there too: NCBI's page has the pattern box at
      // BLASTP's Algorithm radios ("PHI-BLAST"). The engine reads the file of -phi_pattern from the run's directory.
      {
        title: 'Task Selection',
        placement: 'program',
        fields: [
          { flag: '-num_iterations', label: 'Iterations', ...integer },
          {
            flag: '-phi_pattern',
            label: 'PHI pattern',
            kind: 'file',
            file: { label: 'PHI pattern file', missing: 'Choose the PHI pattern file.' },
            hint: 'A file whose line starting with PA holds the pattern, as in PA  [AG]-x(4)-G-K-[ST]',
          },
        ],
      },
      {
        title: 'PSI-BLAST Parameters',
        placement: 'algorithm',
        fields: [
          { flag: '-inclusion_ethresh', label: 'PSI-BLAST threshold', ...decimal },
          { flag: '-pseudocount', label: 'Pseudocount constant', ...integer },
          { flag: '-gap_trigger', label: 'Gap trigger', ...decimal },
          {
            flag: '-out_pssm',
            label: 'Save PSSM checkpoint file',
            kind: 'text',
            hint: 'File name for ASN.1 PSSM output (downloadable after the run)',
          },
          {
            flag: '-out_ascii_pssm',
            label: 'Save ASCII PSSM file',
            kind: 'text',
            hint: 'File name for ASCII PSSM output (downloadable after the run)',
          },
          { flag: '-save_pssm_after_last_round', label: 'Save PSSM after last round', kind: 'flag' },
          { flag: '-save_each_pssm', label: 'Save each iteration PSSM', kind: 'flag' },
        ],
      },
      {
        title: OTHER,
        placement: 'algorithm',
        fields: [
          numDescriptions,
          numAlignments,
          lineLength,
          sortHits,
          sortHsps,
          threshold,
          windowSize,
          xdropUngap,
          xdropGap,
          xdropGapFinal,
          maxHsps,
          sumStats,
          subjectBestHit,
          bestHitOverhang,
          bestHitScoreEdge,
        ],
      },
    ],
  },
] satisfies ProgramDescriptor[]);

/** Top-level mode tabs matching NCBI's five program tabs; PSI-BLAST lives under BLASTP's Algorithm radios. */
export const MODE_TABS: readonly ProgramDescriptor[] = Object.freeze(PROGRAMS.filter((p) => p.id !== 'psiblast'));

/** The top-level mode tab that owns `program` (`psiblast` lives under `blastp`, as on NCBI BLAST). */
export function modeTabOf(program: ProgramId): ProgramId {
  return program === 'psiblast' ? 'blastp' : program;
}

/** Label of the PSI-BLAST choice inside BLASTP's Algorithm radiogroup (NCBI's wording). */
export const PSIBLAST_ALGORITHM_LABEL = 'PSI-BLAST (Position-Specific Iterated BLAST)';

/** BLASTP's task choices shown alongside PSI-BLAST when PSI-BLAST is active. */
export const BLASTP_TASK_CHOICES: readonly string[] = Object.freeze(['blastp', 'blastp-fast', 'blastp-short']);

export type QuerySource = 'fasta' | 'pssm' | 'msa';

/** Query input sources supported by a program (`-query`, `-in_msa`, `-in_pssm`). */
export function querySourcesOf(program: ProgramId): readonly QuerySource[] {
  if (program === 'psiblast') return ['fasta', 'msa', 'pssm'];
  if (program === 'tblastn') return ['fasta', 'pssm'];
  return ['fasta'];
}

/**
 * The program that a report of a search names at its start: outfmt 7 in its first line (`# TBLASTX (LOSAT 0.2.0)`), outfmt 0
 * in a line of its own (`TBLASTX (LOSAT 0.2.0)`, with `<b>` around it under -html). Undefined where the text names none.
 */
export function programOfReport(start: string): ProgramId | undefined {
  const name = /^(?:# |<b>)?(BLASTN|BLASTP|BLASTX|TBLASTN|TBLASTX|PSIBLAST) /m.exec(start)?.[1]?.toLowerCase();
  return PROGRAMS.find((program) => program.id === name)?.id;
}

export function programById(id: ProgramId): ProgramDescriptor {
  const program = PROGRAMS.find((p) => p.id === id);
  if (program === undefined) throw new Error(`unknown program: ${id}`);
  return program;
}

/** The program that a database of each kind is searched with when the program chosen searches the other kind. */
const DATABASE_PROGRAMS: Readonly<Record<SequenceKind, ProgramId>> = Object.freeze({ nucleotide: 'blastn', protein: 'blastp' });

/**
 * The program that searches a database of `kind` handed to Search ("Use as Database (-db)" on a makeblastdb run): the
 * program chosen (`current`) when its subjects are of that kind (PROGRAM_INPUTS), else BLASTN for a nucleotide database
 * and BLASTP for a protein one.
 */
export function programForDatabase(current: ProgramId, kind: SequenceKind): ProgramId {
  return PROGRAM_INPUTS[current].subject === kind ? current : DATABASE_PROGRAMS[kind];
}

/** The program's sequence kind for an input role. */
export function sequenceKind(program: ProgramDescriptor, role: InputRole): SequenceKind {
  return role === 'query' ? program.query : program.subject;
}

/**
 * The FASTA reader kind of the program's input (abi_v2.md §9, plan TD-8): the engine reads a
 * nucleotide input with NCBI's reader and the nucleotide flags (kind 1), a protein input with
 * the protein flags (kind 2), and the index scan reads it with the same kind.
 */
export function fastaParser(program: ProgramDescriptor, role: InputRole): FastaParserKind {
  return sequenceKind(program, role) === 'nucleotide' ? 1 : 2;
}

/** The unit of a record's letters and of every position on it. */
export type ResidueUnit = 'nt' | 'aa';

/** The unit of a position in an input of this kind. */
export function residueUnit(kind: SequenceKind): ResidueUnit {
  return kind === 'nucleotide' ? 'nt' : 'aa';
}

/**
 * The line beside the "Run LOSAT" button (NCBI's "Search nucleotide sequence using Megablast
 * (Optimize for highly similar sequences)"): what is searched, with which program and task,
 * and where. `task` is the task the search uses (set, or the engine's default), if known.
 */
export function searchSummary(program: ProgramDescriptor, task: string | undefined): string {
  return searchSummaryParts(program, task)
    .map((part) => part.text)
    .join('');
}

/**
 * The line beside "Run LOSAT" for a draft whose argv prints the command line's help or version in place of a search (line
 * WQA's D20, 2026-11-23): what is printed and for which program, and that no search runs.
 */
export function printSummaryParts(
  program: ProgramDescriptor,
  kind: PrintedKind,
): ReadonlyArray<{ readonly text: string; readonly strong?: true }> {
  return [
    { text: "Print the command line's " },
    { text: kind, strong: true },
    { text: ' for ' },
    { text: program.label, strong: true },
    { text: '. No search runs.' },
  ];
}

/**
 * The line beside the "Run LOSAT" button in parts: what is searched and the program with its
 * task are set off (`strong`), as NCBI sets off "database core_nt" and "Megablast (Optimize for
 * highly similar sequences)".
 */
export function searchSummaryParts(
  program: ProgramDescriptor,
  task: string | undefined,
  database?: SummaryDatabase,
  queryFile?: SummaryQueryFile,
): SummaryParts {
  return [...summaryStart(program, task, database, queryFile), { text: '.' }];
}

/** The same line for a search with a search strategy file, whose `program` it is, with the file's options, the task among them. */
export function strategySummaryParts(program: ProgramDescriptor, database?: SummaryDatabase, queryFile?: SummaryQueryFile): SummaryParts {
  return [...summaryStart(program, undefined, database, queryFile), { text: ', the program of the search strategy file.' }];
}

type SummaryDatabase = { readonly name?: string };
type SummaryQueryFile = { readonly flag: '-in_pssm' | '-in_msa'; readonly name?: string };
type SummaryParts = ReadonlyArray<{ readonly text: string; readonly strong?: true }>;

function summaryStart(program: ProgramDescriptor, task: string | undefined, database?: SummaryDatabase, queryFile?: SummaryQueryFile): SummaryParts {
  const queryLabel =
    queryFile === undefined
      ? program.queryNote
      : `${queryFile.flag === '-in_pssm' ? 'PSSM' : 'MSA'}${queryFile.name ? ` ${queryFile.name}` : ''}`;
  const query = queryLabel === undefined ? '' : ` (${queryLabel})`;
  const note = task === undefined ? undefined : program.taskNotes?.[task];
  const taskText = task === undefined ? '' : `, task ${task}${note === undefined ? '' : ` (${note})`}`;
  const target =
    database === undefined
      ? program.searches
      : database.name !== undefined && database.name !== ''
        ? `database ${database.name}`
        : `${program.subject} database`;
  return [
    { text: 'Search ' },
    { text: target, strong: true },
    { text: ' with ' },
    { text: `${program.label}${query}${taskText}`, strong: true },
  ];
}
