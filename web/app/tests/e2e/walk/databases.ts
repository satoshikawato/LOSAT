// The local BLAST databases that the walk's `database` step searches (walk/steps.ts), made when a worker first needs them by the
// native LOSAT of the same commit (LOSAT_WEB_NATIVE): makeblastdb, dustmasker, segmasker and blastdb_aliastool on synthetic
// sequences of a fixed seed, in a temporary folder that the worker removes when it ends. Nothing is checked in but the taxonomy
// files that LOSAT's own tests keep (LOSAT/tests/seqdb/taxdb/good, LOSAT/tests/db_search/taxfilter).
//
// The forms: a version 5 database with a taxonomy ID map and the taxonomy files beside it, the same without the taxonomy files,
// a version 4 database of one taxonomy ID, two databases and an alias of both in one folder (the picker offers the three), a
// database with DUST masks (algorithm 11), and of proteins a version 5 database with a taxonomy ID map and the taxonomy files
// and one with SEG masks (algorithm 21). Queries of each kind that hit them, and a -seqidlist file of each kind.
import { spawnSync } from 'node:child_process';
import { copyFileSync, mkdirSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';
import { REPOSITORY } from '../support/harness-server';
import { NATIVE, nativeFolder } from '../support/native';
import { createRandom, type Random } from './plan';

export type Molecule = 'nucleotide' | 'protein';

export interface WalkDatabase {
  /** The folder's name, which the walk notes. */
  readonly label: string;
  readonly kind: Molecule;
  /** Every file of the folder, by its absolute path: what the walk picks with "Choose files…". */
  readonly files: readonly string[];
  /** The algorithm ID of the masks it holds (`-db_soft_mask`, `-db_hard_mask`); undefined where it holds none. */
  readonly maskAlgorithm?: string;
}

export interface WalkData {
  readonly databases: Readonly<Record<Molecule, readonly WalkDatabase[]>>;
  /** Queries (FASTA text) that hit the databases of each kind. */
  readonly queries: Readonly<Record<Molecule, string>>;
  /** A -seqidlist file of each kind, by its absolute path. */
  readonly seqidLists: Readonly<Record<Molecule, string>>;
}

/** The seed of the sequences: the databases are the same for every walk and every seed of the plan. */
const DATA_SEED = 20261127;
const AA = 'ACDEFGHIKLMNPQRSTVWY';
const TAXA = [9606, 10090, 7227, 7955, 9606, 10090, 7227, 9606];

let made: WalkData | undefined;

/** The walk's databases, made on the first call of a worker. */
export function walkData(): WalkData {
  made ??= makeData();
  return made;
}

function letters(random: Random, alphabet: string, length: number): string {
  let text = '';
  for (let i = 0; i < length; i++) text += alphabet[random.int(alphabet.length)];
  return text;
}

/** `text` with each letter replaced by a drawn one at the given rate. */
function mutated(random: Random, alphabet: string, text: string, rate: number): string {
  return [...text].map((letter) => (random.next() < rate ? alphabet[random.int(alphabet.length)]! : letter)).join('');
}

function fasta(records: ReadonlyArray<readonly [string, string]>): string {
  return records.map(([title, sequence]) => `>${title}\n${sequence.replace(/(.{60})(?=.)/g, '$1\n')}\n`).join('');
}

/** Runs a program of the native LOSAT in `directory`; a database that it cannot make ends the walk. */
function native(directory: string, ...args: string[]): void {
  const result = spawnSync(NATIVE!, args, { cwd: directory, maxBuffer: 1 << 24, timeout: 120_000 });
  if (result.status !== 0) {
    throw new Error(`the walk's databases: losat ${args.join(' ')} ended ${result.status ?? result.signal}: ${String(result.stderr).slice(0, 400)}`);
  }
}

function makeData(): WalkData {
  if (NATIVE === undefined) throw new Error("the walk's databases are made by the native LOSAT: LOSAT_WEB_NATIVE is not set");
  const root = nativeFolder('losat-walk-databases-');
  process.once('exit', () => rmSync(root, { recursive: true, force: true }));
  const random = createRandom(DATA_SEED);
  // Eight nucleotide records, every other one with a low-complexity stretch that DUST masks; six proteins, every other one with
  // a stretch that SEG masks. The queries are mutated pieces of some of them.
  const nucleotides = Array.from({ length: 8 }, (_, i): [string, string] => {
    const sequence = letters(random, 'ACGT', 1200 + 97 * i);
    return [`AB${100001 + i}.1 synthetic nucleotide ${i + 1}`, i % 2 === 0 ? `${sequence.slice(0, 300)}${'CA'.repeat(60)}${sequence.slice(300)}` : sequence];
  });
  const proteins = Array.from({ length: 6 }, (_, i): [string, string] => {
    const sequence = letters(random, AA, 260 + 31 * i);
    return [`XP_${900001 + i}.1 synthetic protein ${i + 1}`, i % 2 === 0 ? `${sequence.slice(0, 100)}${'Q'.repeat(30)}${'PS'.repeat(15)}${sequence.slice(100)}` : sequence];
  });
  const queries: Record<Molecule, string> = {
    nucleotide: fasta([
      ['qn1 first query', mutated(random, 'ACGT', nucleotides[0]![1].slice(100, 900), 0.05)],
      ['qn2 second', mutated(random, 'ACGT', nucleotides[4]![1].slice(200, 1100), 0.08)],
      ['qn3 third', mutated(random, 'ACGT', nucleotides[6]![1].slice(50, 700), 0.03)],
    ]),
    protein: fasta([
      ['qp1 first', mutated(random, AA, proteins[0]![1].slice(10, 250), 0.25)],
      ['qp2 second', mutated(random, AA, proteins[3]![1].slice(30, 300), 0.35)],
    ]),
  };
  writeFileSync(join(root, 'nuc.fa'), fasta(nucleotides));
  writeFileSync(join(root, 'nuc.taxmap'), nucleotides.map(([title], i) => `${title.split(' ')[0]} ${TAXA[i]}\n`).join(''));
  writeFileSync(join(root, 'prot.fa'), fasta(proteins));
  writeFileSync(join(root, 'prot.taxmap'), proteins.map(([title], i) => `${title.split(' ')[0]} ${TAXA[i]}\n`).join(''));
  const seqidLists: Record<Molecule, string> = { nucleotide: join(root, 'ids.txt'), protein: join(root, 'pids.txt') };
  writeFileSync(seqidLists.nucleotide, 'AB100001.1\nAB100005.1\nAB100007.1\n');
  writeFileSync(seqidLists.protein, 'XP_900001.1\nXP_900004.1\n');

  const taxonomy = [
    join(REPOSITORY, 'LOSAT/tests/seqdb/taxdb/good/taxdb.bti'),
    join(REPOSITORY, 'LOSAT/tests/seqdb/taxdb/good/taxdb.btd'),
    join(REPOSITORY, 'LOSAT/tests/db_search/taxfilter/taxonomy4blast.sqlite3'),
  ];
  const folder = (label: string): string => {
    const directory = join(root, label);
    mkdirSync(directory);
    return directory;
  };
  const withTaxonomy = (directory: string): void => {
    for (const file of taxonomy) copyFileSync(file, join(directory, file.split('/').pop()!));
  };

  let directory = folder('nuc5');
  native(directory, 'makeblastdb', '-in', '../nuc.fa', '-dbtype', 'nucl', '-parse_seqids', '-taxid_map', '../nuc.taxmap', '-out', 'nuc5', '-title', 'Synthetic nucleotide v5');
  withTaxonomy(directory);
  directory = folder('nuc5notax');
  native(directory, 'makeblastdb', '-in', '../nuc.fa', '-dbtype', 'nucl', '-parse_seqids', '-taxid_map', '../nuc.taxmap', '-out', 'nuc5', '-title', 'Synthetic nucleotide v5');
  directory = folder('nuc4');
  native(directory, 'makeblastdb', '-in', '../nuc.fa', '-dbtype', 'nucl', '-parse_seqids', '-taxid', '9606', '-blastdb_version', '4', '-out', 'nuc4', '-title', 'Synthetic nucleotide v4');
  directory = folder('alias');
  writeFileSync(join(directory, 'a.fa'), fasta(nucleotides.slice(0, 4)));
  writeFileSync(join(directory, 'b.fa'), fasta(nucleotides.slice(4)));
  native(directory, 'makeblastdb', '-in', 'a.fa', '-dbtype', 'nucl', '-parse_seqids', '-out', 'na', '-title', 'Synthetic nucleotide a');
  native(directory, 'makeblastdb', '-in', 'b.fa', '-dbtype', 'nucl', '-parse_seqids', '-out', 'nb', '-title', 'Synthetic nucleotide b');
  native(directory, 'blastdb_aliastool', '-dblist', 'na nb', '-dbtype', 'nucl', '-out', 'nab', '-title', 'Alias of na and nb');
  for (const name of ['a.fa', 'b.fa']) rmSync(join(directory, name));
  directory = folder('masked');
  native(directory, 'dustmasker', '-in', '../nuc.fa', '-outfmt', 'maskinfo_asn1_bin', '-parse_seqids', '-out', 'nuc.dust.asnb');
  native(directory, 'makeblastdb', '-in', '../nuc.fa', '-dbtype', 'nucl', '-parse_seqids', '-mask_data', 'nuc.dust.asnb', '-out', 'nucm', '-title', 'Synthetic nucleotide, DUST masks');
  rmSync(join(directory, 'nuc.dust.asnb'));
  directory = folder('prot5');
  native(directory, 'makeblastdb', '-in', '../prot.fa', '-dbtype', 'prot', '-parse_seqids', '-taxid_map', '../prot.taxmap', '-out', 'prot5', '-title', 'Synthetic protein v5');
  withTaxonomy(directory);
  directory = folder('protmasked');
  native(directory, 'segmasker', '-in', '../prot.fa', '-outfmt', 'maskinfo_asn1_bin', '-parse_seqids', '-out', 'prot.seg.asnb');
  native(directory, 'makeblastdb', '-in', '../prot.fa', '-dbtype', 'prot', '-parse_seqids', '-mask_data', 'prot.seg.asnb', '-out', 'protm', '-title', 'Synthetic protein, SEG masks');
  rmSync(join(directory, 'prot.seg.asnb'));

  const database = (label: string, kind: Molecule, maskAlgorithm?: string): WalkDatabase => {
    const files = readdirSync(join(root, label))
      .sort()
      .map((name) => join(root, label, name));
    return Object.freeze({ label, kind, files, ...(maskAlgorithm === undefined ? {} : { maskAlgorithm }) });
  };
  return Object.freeze({
    databases: Object.freeze({
      nucleotide: [database('nuc5', 'nucleotide'), database('nuc5notax', 'nucleotide'), database('nuc4', 'nucleotide'), database('alias', 'nucleotide'), database('masked', 'nucleotide', '11')],
      protein: [database('prot5', 'protein'), database('protmasked', 'protein', '21')],
    }),
    queries,
    seqidLists,
  });
}
