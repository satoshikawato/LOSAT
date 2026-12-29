import { describe, expect, it } from 'vitest';
import { sha256Hex } from 'losat';
import type { EngineRunRequest } from 'losat/ports';
import { Coordinator, type MadeDatabase } from '../../src/application/coordinator';
import { holdsInputs, SearchDraft } from '../../src/application/draft';
import { ResultsBrowser } from '../../src/application/results';
import { WINDOW_MASKER_FLAG, WINDOW_MASKER_TAXID_FLAG, type SequenceKind } from 'losat/domain';
import {
  assembleSearchDirectory,
  chooseAgainMessage,
  clearingNoTaxidExpansionHelps,
  databaseFilesHaveIds,
  databasePickKind,
  databaseTaxonomy,
  DB_HARD_MASK_FLAG,
  DB_ID_LIST_FILE_FIELDS,
  DB_TAXONOMY_FILE_FIELDS,
  defaultDatabase,
  DB_SOFT_MASK_FLAG,
  dbMaskMissingMessage,
  dbMaskPlaceholder,
  dbMaskState,
  discoverBlastDatabaseNames,
  discoverBlastDatabases,
  duplicateRunFileMessage,
  FILTERING_DB_FLAG,
  isDatabaseFilterSet,
  isWindowMaskerTaxidActive,
  matchingDatabases,
  NO_TAXID_EXPANSION_FLAG,
  noMatchingDatabaseMessage,
  noTaxidExpansionConflicts,
  normalizeRunPath,
  parseAliasMetadata,
  pickedFilePath,
  pickedFolder,
  primaryBlastDbName,
  readingDatabaseMessage,
  rememberedPickKind,
  windowMaskerTaxidBlockers,
  windowMaskerTaxidConflictMessage,
} from '../../src/domain/blast-db';
import { commandWords, toShellCommand, userArgv } from '../../src/domain/argv';
import { countsUrl } from '../../src/domain/counts';
import { hspTable } from '../../src/domain/hsp-table';
import { approvedDifference } from '../../src/domain/ncbi-difference';
import { outfmtOption } from '../../src/domain/output-format';
import { DataService } from '../../src/infra/data/data-service';
import { MemoryBlockStore } from '../../src/infra/data/memory-block-store';
import { FakeEngine } from '../../src/infra/fake/fake-engine';
import { FakeInputChecker, FakeLetterReader, FakeScanner } from '../../src/infra/fake/fake-fasta';
import type { DatabaseMemory, DatabaseSlot, RememberedDatabase } from '../../src/ports/db-memory';
import { NodeInflater } from './support/node-inflater';
import { runEnd } from './support/run-end';
import { servedBlockDigests } from './support/hashing';

const TEST_MTIME = 1_764_100_000_000;

function diskFile(name: string, content: BlobPart, lastModified = TEST_MTIME): File {
  return new File([content], name, { lastModified });
}

function fileWithRelPath(relPath: string, content: BlobPart = 'data', lastModified = TEST_MTIME): File {
  const base = relPath.slice(relPath.lastIndexOf('/') + 1);
  const f = new File([content], base, { type: 'application/octet-stream', lastModified });
  Object.defineProperty(f, 'webkitRelativePath', { value: relPath, configurable: true });
  return f;
}

function memoryStore(initial: Partial<Record<DatabaseSlot, RememberedDatabase>> = {}): DatabaseMemory & {
  readonly data: Partial<Record<DatabaseSlot, RememberedDatabase>>;
} {
  const data: Partial<Record<DatabaseSlot, RememberedDatabase>> = { ...initial };
  return {
    data,
    read: (slot) => data[slot],
    write: (slot, value) => {
      if (value === undefined) delete data[slot];
      else data[slot] = value;
    },
  };
}


/**
 * Makes the read of `file` that discovery does (its bytes: an alias file is read with its byte order mark) wait; the
 * function returned gives the file's text.
 */
function delayRead(file: File): (text: string) => void {
  let give: ((text: string) => void) | undefined;
  let given: string | undefined;
  file.arrayBuffer = () =>
    new Promise<ArrayBuffer>((resolve) => {
      give = (text) => resolve(new TextEncoder().encode(text).buffer as ArrayBuffer);
      if (given !== undefined) give(given);
    });
  return (text) => {
    given = text;
    give?.(text);
  };
}
describe('blast-db domain discovery & directory assembly', () => {
  it('normalizes safe relative paths and rejects unsafe segments', () => {
    expect(pickedFilePath(fileWithRelPath('mydb/nt.nin'))).toBe('mydb/nt.nin');
    expect(pickedFilePath(fileWithRelPath('mydb\\sub\\nt.nin'))).toBe('mydb/sub/nt.nin');
    expect(pickedFilePath(new File(['x'], 'plain.nin'))).toBe('plain.nin');
    expect(normalizeRunPath('./sub/nt.nin')).toBe('sub/nt.nin');
    expect(normalizeRunPath('/leading/nt.nin')).toBe('leading/nt.nin');
    expect(pickedFilePath(fileWithRelPath('../escape.nin'))).toBeUndefined();
    expect(pickedFilePath(fileWithRelPath('a/../b.nin'))).toBeUndefined();
    expect(pickedFilePath(fileWithRelPath('a/./b.nin'))).toBeUndefined();
    expect(pickedFilePath(fileWithRelPath('bad\0name.nin'))).toBeUndefined();
  });

  it('keeps spaces at the start and the end of a name: the file is mounted and named as it is called (S4-3)', () => {
    expect(normalizeRunPath('ids.txt ')).toBe('ids.txt ');
    expect(normalizeRunPath(' ids.txt')).toBe(' ids.txt');
    expect(normalizeRunPath('./ my db / nt.nin ')).toBe(' my db / nt.nin ');
    expect(normalizeRunPath('')).toBeUndefined();
    expect(pickedFilePath(fileWithRelPath(' db/nt.nin '))).toBe(' db/nt.nin ');
  });

  it('uses case-sensitive NCBI FindBlastDBs extensions in sync discovery and primaryBlastDbName', () => {
    expect(discoverBlastDatabaseNames(['db/nt.nin', 'db/NT.NIN', 'db/prot.pin', 'db/PROT.PIN'])).toEqual([
      { name: 'db/nt', kind: 'nucleotide', entry: 'volume' },
      { name: 'db/prot', kind: 'protein', entry: 'volume' },
    ]);
    expect(primaryBlastDbName(['db/vol.00.nin', 'db/vol.01.nin', 'db/all.nal'])).toBe('db/all');
    expect(primaryBlastDbName(['db/ONLY.NIN'])).toBeUndefined();
  });

  it('tells a database made with -parse_seqids by its files of IDs, of the kind asked for, as makeblastdb 2.17.0 writes them', () => {
    // The files of each database that NCBI makeblastdb 2.17.0 wrote of one FASTA, without (`np`) and with -parse_seqids (`ps`, of
    // IDs with GIs), as version 4 and 5.
    const written = (name: string, extensions: string): string[] => extensions.split(' ').map((extension) => `${name}.${extension}`);
    const sets = {
      p4np: written('p4np', 'phr pin pjs psq'),
      p4ps: written('p4ps', 'phr pin pjs pog psd psi psq'),
      p5np: written('p5np', 'pdb phr pin pjs pot psq ptf pto'),
      p5ps: written('p5ps', 'pdb phr pin pjs pog pos pot psq ptf pto'),
      n4np: written('n4np', 'nhr nin njs nsq'),
      n4ps: written('n4ps', 'nhr nin njs nnd nni nog nsd nsi nsq'),
      n5np: written('n5np', 'ndb nhr nin njs not nsq ntf nto'),
      n5ps: written('n5ps', 'ndb nhr nin njs nnd nni nog nos not nsq ntf nto'),
    };
    const kinds: Array<[keyof typeof sets, SequenceKind, boolean]> = [
      ['p4np', 'protein', false],
      ['p4ps', 'protein', true],
      ['p5np', 'protein', false],
      ['p5ps', 'protein', true],
      ['n4np', 'nucleotide', false],
      ['n4ps', 'nucleotide', true],
      ['n5np', 'nucleotide', false],
      ['n5ps', 'nucleotide', true],
    ];
    for (const [set, kind, ids] of kinds) expect(databaseFilesHaveIds(sets[set], kind), set).toBe(ids);
    // The files of IDs of the other kind are not the database's.
    expect(databaseFilesHaveIds([...sets.p4ps, ...sets.n5np], 'nucleotide')).toBe(false);
    expect(databaseFilesHaveIds([...sets.n5ps, ...sets.p4np], 'protein')).toBe(false);
    // A volume of a database in a folder, of several volumes, has them as one alone.
    expect(databaseFilesHaveIds(['my dbs/nr.pal', 'my dbs/nr.00.pin', 'my dbs/nr.00.psq', 'my dbs/nr.00.pos'], 'protein')).toBe(true);
    expect(databaseFilesHaveIds(['my dbs/nt.nal', 'my dbs/nt.00.nin', 'my dbs/nt.01.nsi'], 'nucleotide')).toBe(true);
    // The LMDB file and the taxonomy files of version 5 are written without -parse_seqids too: none of them is a file of IDs.
    expect(databaseFilesHaveIds(['p.pdb', 'p.pot', 'p.ptf', 'p.pto', 'p.pin'], 'protein')).toBe(false);
    // Another database's file of IDs in the run's directory counts: blastdbcmd is asked for the IDs, as before (only a cost).
    expect(databaseFilesHaveIds([...sets.p4np, ...sets.p4ps], 'protein')).toBe(true);
    expect(databaseFilesHaveIds([], 'protein')).toBe(false);
  });

  it('parses TITLE and quoted/unquoted DBLIST from alias files', () => {
    const meta = parseAliasMetadata('# comment\nTITLE Test Multi Volume DB\nDBLIST "vol 00" vol_01\n');
    expect(meta).toEqual({ title: 'Test Multi Volume DB', dblist: ['vol 00', 'vol_01'] });
  });

  // Line WW, WW4d R1 (review finding 2): the lines of an alias file as NCBI's SeqDB reads them (LOSAT seqdb/alias.rs
  // read_values: a key is the line's first word exactly, a tab is a space, a key given again replaces its value), and
  // DBLIST's value as the one reader of a SeqDB name list (seqdbNames: only a space separates, a double quote quotes).
  it('reads an alias file as SeqDB does: DBLIST split at spaces only, quotes inside a word, the last line of a key, the key exactly (line WW, WW4d R1)', () => {
    expect(parseAliasMetadata('DBLIST vol\u3000a.00 vol\u3000a.01\n').dblist).toEqual(['vol\u3000a.00', 'vol\u3000a.01']);
    expect(parseAliasMetadata('DBLIST a"b c"\n').dblist).toEqual(['a', 'b c']);
    expect(parseAliasMetadata('DBLIST a\nDBLIST b\n').dblist).toEqual(['b']);
    expect(parseAliasMetadata('DBLISTX a\n').dblist).toEqual([]);
    expect(parseAliasMetadata('DBLIST\ta\tb \r\n').dblist).toEqual(['a', 'b']);
    expect(parseAliasMetadata('  # DBLIST a\n  DBLIST "my vol.00" "my vol.01"\n').dblist).toEqual(['my vol.00', 'my vol.01']);
    expect(parseAliasMetadata('DBLIST sub\\x\n').dblist).toEqual(['sub/x']);
    expect(parseAliasMetadata('TITLE one\nTITLEX two\nDBLIST a\n')).toEqual({ title: 'one', dblist: ['a'] });
    expect(parseAliasMetadata('TITLE one\nTITLE  two  words \n')).toEqual({ title: 'two  words', dblist: [] });
  });

  // Line WW, WW4d R2 (review N4): SeqDB reads an alias file's bytes as they are: a UTF-8 byte order mark is part of the
  // first line's key, which is then no key it knows (NCBI BLAST+ 2.17.0 and native LOSAT, blastdbcmd -info, probe
  // alias-r2: a first line `<BOM>TITLE t` gives no title, `<BOM>DBLIST a` no database list).
  it('reads an alias file that starts with a byte order mark as SeqDB does: the mark is part of the first key (line WW, WW4d R2)', async () => {
    const files = [
      fileWithRelPath('db/t.nal', '﻿TITLE t\nDBLIST a\n'),
      fileWithRelPath('db/m.nal', '﻿DBLIST m.00 m.01\n'),
      ...['a', 'm.00', 'm.01'].flatMap((stem) => ['nin', 'nhr', 'nsq'].map((ext) => fileWithRelPath(`db/${stem}.${ext}`, ext))),
    ];
    const discovery = await discoverBlastDatabases(files);
    const t = discovery.databases.find((db) => db.name === 'db/t');
    expect(t).toBeDefined();
    expect(t!.title).toBeUndefined();
    // No DBLIST: the volumes of `m` are not hidden behind it (the alias lists nothing).
    expect(discovery.databases.map((db) => db.name)).toEqual(['db/a', 'db/m', 'db/m.00', 'db/m.01', 'db/t']);
  });

  // Line WW (dev defect found by the WW4d R2 review): the database that an option reads is of one molecule kind.
  it('names the primary database of the kind asked for, and of either kind when none is asked for (line WW, WW4d R2)', () => {
    const names = ['db/p.pin', 'db/p.psq', 'db/nuc.nin', 'db/nuc.nsq'];
    expect(primaryBlastDbName(names)).toBe('db/p');
    expect(primaryBlastDbName(names, 'nucleotide')).toBe('db/nuc');
    expect(primaryBlastDbName(names, 'protein')).toBe('db/p');
    expect(primaryBlastDbName(['db/p.pin'], 'nucleotide')).toBeUndefined();
  });

  it('offers a multi-volume database whose volume names hold a non-ASCII space as one alias of its volumes (line WW, WW4d R1)', async () => {
    const files = [
      fileWithRelPath('db/vol\u3000a.nal', 'TITLE wide\nDBLIST vol\u3000a.00 vol\u3000a.01\n'),
      ...['00', '01'].flatMap((n) => ['nin', 'nhr', 'nsq'].map((ext) => fileWithRelPath(`db/vol\u3000a.${n}.${ext}`, ext))),
    ];
    const discovery = await discoverBlastDatabases(files);
    expect(discovery.databases).toEqual([
      { name: 'db/vol\u3000a', kind: 'nucleotide', entry: 'alias', title: 'wide', volumes: ['vol\u3000a.00', 'vol\u3000a.01'] },
    ]);
  });

  it('discovers single-volume, multi-volume aliases, molecule types, and folder-scoped taxonomy aux files without reading binary volumes', async () => {
    let nsqReads = 0;
    const nsq = fileWithRelPath('dbdir/multi.00.nsq', 'BINARY');
    nsq.text = () => {
      nsqReads++;
      return Promise.resolve('BINARY');
    };
    nsq.arrayBuffer = () => {
      nsqReads++;
      return Promise.resolve(new ArrayBuffer(0));
    };
    const files = [
      fileWithRelPath('dbdir/multi.nal', 'TITLE Multi Nuc\nDBLIST multi.00 multi.01\n'),
      fileWithRelPath('dbdir/multi.00.nin', 'idx0'),
      fileWithRelPath('dbdir/multi.00.nhr', 'hdr0'),
      nsq,
      fileWithRelPath('dbdir/multi.01.nin', 'idx1'),
      fileWithRelPath('dbdir/multi.01.nhr', 'hdr1'),
      fileWithRelPath('dbdir/multi.01.nsq', 'seq1'),
      fileWithRelPath('dbdir/prot.pin', 'pidx'),
      fileWithRelPath('dbdir/prot.phr', 'phdr'),
      fileWithRelPath('dbdir/prot.psq', 'pseq'),
      fileWithRelPath('dbdir/taxdb.bti', 'bti'),
      fileWithRelPath('dbdir/taxdb.btd', 'btd'),
      fileWithRelPath('dbdir/taxonomy4blast.sqlite3', 'sql'),
    ];

    const discovery = await discoverBlastDatabases(files);
    expect(nsqReads).toBe(0);
    expect(discovery.folder).toBe('dbdir');
    expect(databaseTaxonomy(discovery, 'dbdir/multi')).toMatchObject({ taxdb: true, sqlite: true });
    expect(discovery.databases).toEqual([
      { name: 'dbdir/multi', kind: 'nucleotide', entry: 'alias', title: 'Multi Nuc', volumes: ['multi.00', 'multi.01'] },
      { name: 'dbdir/prot', kind: 'protein', entry: 'volume' },
    ]);
    expect(matchingDatabases(discovery, 'nucleotide').map((d) => d.name)).toEqual(['dbdir/multi']);
    expect(matchingDatabases(discovery, 'protein').map((d) => d.name)).toEqual(['dbdir/prot']);
  });

  it('offers every database an alias lists in its DBLIST, and hides only the numbered volumes of one database (S4-1)', async () => {
    const files = [
      fileWithRelPath('alias/na.nin', 'x'),
      fileWithRelPath('alias/nb.nin', 'x'),
      fileWithRelPath('alias/nab.nal', 'TITLE both\nDBLIST na nb\n'),
      fileWithRelPath('alias/multi.00.nin', 'x'),
      fileWithRelPath('alias/multi.01.nin', 'x'),
      fileWithRelPath('alias/multi.nal', 'TITLE m\nDBLIST multi.00 multi.01\n'),
    ];
    const discovery = await discoverBlastDatabases(files);
    expect(discovery.databases.map((db) => db.name)).toEqual(['alias/multi', 'alias/na', 'alias/nab', 'alias/nb']);
    expect(discovery.databases.find((db) => db.name === 'alias/nab')).toMatchObject({ entry: 'alias', volumes: ['na', 'nb'] });
    expect(matchingDatabases(discovery, 'nucleotide').map((db) => db.name)).toEqual(['alias/multi', 'alias/na', 'alias/nab', 'alias/nb']);
    // The alias, not a database it lists, is what the pick starts with (as before the members were choices).
    expect(defaultDatabase(matchingDatabases(discovery, 'nucleotide'))?.name).toBe('alias/multi');
    expect(discovery.databases.filter((db) => db.listed).map((db) => db.name)).toEqual(['alias/na', 'alias/nb']);
    // A files pick (no folder in the paths) gives the same choices.
    const flat = await discoverBlastDatabases([
      diskFile('na.nin', 'x'),
      diskFile('nb.nin', 'x'),
      diskFile('nab.nal', 'DBLIST na nb\n'),
    ]);
    expect(flat.databases.map((db) => db.name)).toEqual(['na', 'nab', 'nb']);
    expect(defaultDatabase(flat.databases)?.name).toBe('nab');
    // A database an alias lists by a path in another folder stays a choice as well.
    const nested = await discoverBlastDatabases([
      fileWithRelPath('d/sub/na.nin', 'x'),
      fileWithRelPath('d/top.nal', 'DBLIST sub/na\n'),
    ]);
    expect(nested.databases.map((db) => db.name)).toEqual(['d/sub/na', 'd/top']);
  });

  it('hides only the volumes makeblastdb writes: a DBLIST of A.00 ... A.(n-1) (S4-1 R2)', async () => {
    const nin = (path: string) => fileWithRelPath(path, 'x');
    const discovery = await discoverBlastDatabases([
      // makeblastdb's own output (losat makeblastdb -max_file_sz): `DBLIST mv.00 mv.01 mv.02`, with the header lines.
      fileWithRelPath('d/mv.nal', '#\n# Alias file created: Nov 28, 2026  1:50 AM\n#\nTITLE big.fa\nDBLIST mv.00 mv.01 mv.02\n'),
      nin('d/mv.00.nin'),
      nin('d/mv.01.nin'),
      nin('d/mv.02.nin'),
      // three digits, as core_nt.000 shows
      fileWithRelPath('d/core_nt.nal', 'DBLIST core_nt.000 core_nt.001\n'),
      nin('d/core_nt.000.nin'),
      nin('d/core_nt.001.nin'),
      // years are not volumes: not consecutive from 0
      fileWithRelPath('d/refseq.nal', 'DBLIST refseq.2023 refseq.2024\n'),
      nin('d/refseq.2023.nin'),
      nin('d/refseq.2024.nin'),
      // a gap, a mixed width, and other names among the numbered ones: choices
      fileWithRelPath('d/gap.nal', 'DBLIST gap.00 gap.02\n'),
      nin('d/gap.00.nin'),
      nin('d/gap.02.nin'),
      fileWithRelPath('d/wide.nal', 'DBLIST wide.00 wide.001\n'),
      nin('d/wide.00.nin'),
      nin('d/wide.001.nin'),
      fileWithRelPath('d/mixed.nal', 'DBLIST mixed.00 mixed.01 other\n'),
      nin('d/mixed.00.nin'),
      nin('d/mixed.01.nin'),
      nin('d/other.nin'),
    ]);
    expect(discovery.databases.map((db) => db.name)).toEqual([
      'd/core_nt',
      'd/gap',
      'd/gap.00',
      'd/gap.02',
      'd/mixed',
      'd/mixed.00',
      'd/mixed.01',
      'd/mv',
      'd/other',
      'd/refseq',
      'd/refseq.2023',
      'd/refseq.2024',
      'd/wide',
      'd/wide.00',
      'd/wide.001',
    ]);
    expect(defaultDatabase(discovery.databases)?.name).toBe('d/core_nt');
  });

  it('hides a numbered volume only when its alias lists it; unlisted foo.NN and databases other aliases list stay choices (S4-1 R1)', async () => {
    const discovery = await discoverBlastDatabases([
      fileWithRelPath('d/foo.nal', 'DBLIST bar\n'),
      fileWithRelPath('d/bar.nin', 'x'),
      fileWithRelPath('d/foo.01.nin', 'x'),
      fileWithRelPath('d/other.nal', 'DBLIST bar.07 foo.01\n'),
      fileWithRelPath('d/bar.07.nin', 'x'),
    ]);
    expect(discovery.databases.map((db) => db.name)).toEqual(['d/bar', 'd/bar.07', 'd/foo', 'd/foo.01', 'd/other']);
    expect(discovery.databases.filter((db) => db.listed).map((db) => db.name)).toEqual(['d/bar', 'd/bar.07', 'd/foo.01']);
    expect(defaultDatabase(discovery.databases)?.name).toBe('d/foo');
  });

  it('keeps dev\'s default for an alias that another alias lists (S4-1 R1)', async () => {
    const discovery = await discoverBlastDatabases([
      diskFile('a.nin', 'x'),
      diskFile('b.nin', 'x'),
      diskFile('ab.nal', 'DBLIST a b\n'),
      diskFile('zall.nal', 'DBLIST ab\n'),
    ]);
    expect(discovery.databases.map((db) => db.name)).toEqual(['a', 'ab', 'b', 'zall']);
    expect(defaultDatabase(discovery.databases)?.name).toBe('ab');
  });

  it('starts on the database chosen before a reload when the pick has it', () => {
    const matches = [
      { name: 'x/a', kind: 'nucleotide' as const, entry: 'volume' as const },
      { name: 'x/b', kind: 'nucleotide' as const, entry: 'volume' as const, listed: true as const },
    ];
    expect(defaultDatabase(matches, 'x/b')?.name).toBe('x/b');
    expect(defaultDatabase(matches, 'x/zzz')?.name).toBe('x/a');
    expect(defaultDatabase(matches)?.name).toBe('x/a');
  });

  it('says what the user picked: a folder or files (S4-5)', () => {
    expect(pickedFolder([fileWithRelPath('nuc5/a.nin'), fileWithRelPath('nuc5/b.nhr')])).toBe('nuc5');
    expect(pickedFolder([fileWithRelPath('nuc5/a.nin'), fileWithRelPath('other/b.nhr')])).toBeUndefined();
    expect(pickedFolder([diskFile('a.nin', 'x')])).toBeUndefined();
    expect(databasePickKind([fileWithRelPath('nuc5/a.nin')])).toBe('folder');
    expect(databasePickKind([diskFile('a.nin', 'x')])).toBe('files');
    expect(rememberedPickKind({ folder: 'nuc5' })).toBe('folder');
    expect(rememberedPickKind({})).toBe('files');
    expect(chooseAgainMessage('folder')).toBe('Choose the folder again.');
    expect(chooseAgainMessage('files')).toBe('Choose the files again.');
    expect(readingDatabaseMessage('database', 'files')).toBe('Reading the database files.');
    expect(readingDatabaseMessage('repeats database', 'folder')).toBe('Reading the repeats database folder.');
  });

  it('reports clear molecule-type mismatch or missing database messages', async () => {
    const protOnly = await discoverBlastDatabases([fileWithRelPath('pdir/p.pin', 'x')]);
    expect(noMatchingDatabaseMessage(protOnly, 'nucleotide', 'BLASTN')).toBe(
      'Found protein database (pdir/p), not a nucleotide database for BLASTN.',
    );

    const empty = await discoverBlastDatabases([fileWithRelPath('notes/readme.txt', 'hello')]);
    expect(noMatchingDatabaseMessage(empty, 'protein', 'BLASTP')).toBe(
      'No protein BLAST database (.pal or .pin) was found in the chosen files.',
    );
  });

  it('mounts DB files at their paths, records the folder of its taxonomy files as blastdbEnv, filter lists by name, and deduplicates identical Files', async () => {
    const dbFiles = [
      fileWithRelPath('mydb/nt.nin', 'nin'),
      fileWithRelPath('mydb/nt.nhr', 'nhr'),
      fileWithRelPath('mydb/nt.nsq', 'nsq'),
      fileWithRelPath('mydb/taxdb.bti', 'bti'),
      fileWithRelPath('mydb/taxdb.btd', 'btd'),
      fileWithRelPath('mydb/taxonomy4blast.sqlite3', 'sqlite'),
    ];
    const discovery = await discoverBlastDatabases(dbFiles);
    const seqidList = new File(['seq1\n'], 'keep.ids', { type: 'text/plain' });

    const assembled = assembleSearchDirectory({
      subjectDb: { discovery, selectedName: 'mydb/nt', kind: 'nucleotide' },
      filteringDb: { discovery, selectedName: 'mydb/nt' },
      filterFiles: { '-seqidlist': seqidList, '-negative_seqidlist': seqidList },
    });
    expect(assembled.blastdbEnv).toBe('mydb');
    const names = assembled.files.map((entry) => entry.name).sort();
    expect(names).toEqual([
      'keep.ids',
      'mydb/nt.nhr',
      'mydb/nt.nin',
      'mydb/nt.nsq',
      'mydb/taxdb.btd',
      'mydb/taxdb.bti',
      'mydb/taxonomy4blast.sqlite3',
    ]);
  });

  it("mounts the files of the form's options (psiblast -phi_pattern) at root by name, as the filter lists, and refuses a second file of the same name", () => {
    const pattern = new File(['ID  PLOOP\nPA  [AG]-x(4)-G-K-[ST]\n'], 'ploop.pat');
    const seqidList = new File(['seq1\n'], 'keep.ids', { type: 'text/plain' });
    const assembled = assembleSearchDirectory({ filterFiles: { '-seqidlist': seqidList }, optionFiles: { '-phi_pattern': pattern } });
    expect(assembled.files.map((entry) => [entry.name, entry.file])).toEqual([
      ['keep.ids', seqidList],
      ['ploop.pat', pattern],
    ]);
    // A name that is not a path of the run's directory, and two different files under one name.
    expect(() => assembleSearchDirectory({ optionFiles: { '-phi_pattern': new File(['x'], '..') } })).toThrow('Invalid file name: "..".');
    const other = new File(['PA  G-K-[ST]\n'], 'keep.ids');
    expect(() => assembleSearchDirectory({ filterFiles: { '-seqidlist': seqidList }, optionFiles: { '-phi_pattern': other } })).toThrow(/keep\.ids/);
  });

  it("finds taxonomy files in the selected DB's folder (and the folders above it), never a sibling folder's, and omits blastdbEnv for root picks or folders without taxonomy files (F1)", async () => {
    const nested = await discoverBlastDatabases([
      fileWithRelPath('root/subA/a.pin', 'a'),
      fileWithRelPath('root/subB/b.pin', 'b'),
      fileWithRelPath('root/subB/taxdb.bti', 'bti'),
      fileWithRelPath('root/subB/taxdb.btd', 'btd'),
      fileWithRelPath('root/subB/taxonomy4blast.sqlite3', 'sql'),
    ]);
    // Selecting subA/a must NOT pick up subB's taxonomy files.
    const forA = assembleSearchDirectory({ subjectDb: { discovery: nested, selectedName: 'root/subA/a', kind: 'protein' } });
    expect(forA.blastdbEnv).toBeUndefined();
    expect(forA.files.some((f) => f.name === 'taxonomy4blast.sqlite3' || f.name === 'taxdb.bti')).toBe(false);
    expect(databaseTaxonomy(nested, 'root/subA/a')).toMatchObject({ taxdb: false, sqlite: false });

    // Selecting subB/b finds subB's taxonomy files and sets blastdbEnv = 'root/subB'; the files stay at their paths.
    const forB = assembleSearchDirectory({ subjectDb: { discovery: nested, selectedName: 'root/subB/b', kind: 'protein' } });
    expect(forB.blastdbEnv).toBe('root/subB');
    expect(forB.files.map((f) => f.name).sort()).toEqual(['root/subA/a.pin', 'root/subB/b.pin', 'root/subB/taxdb.btd', 'root/subB/taxdb.bti', 'root/subB/taxonomy4blast.sqlite3']);

    // Multi-file root pick already has taxonomy files at root, so blastdbEnv is omitted.
    const rootPick = await discoverBlastDatabases([
      new File(['p'], 'tfp.pin'),
      new File(['s'], 'taxonomy4blast.sqlite3'),
    ]);
    const forRoot = assembleSearchDirectory({ subjectDb: { discovery: rootPick, selectedName: 'tfp', kind: 'protein' } });
    expect(forRoot.blastdbEnv).toBeUndefined();
  });

  // Line NP WW4l: NCBI looks for a GI-indexed mask's files (MASKLIST of the database's own alias file) along its search
  // path (the current directory, BLASTDB, the registry), never beside the alias file; makeblastdb names them from its
  // current directory. The run directory's root is the command's current directory, and the folders of the database's
  // path where the search finds them, its own first, are the command's BLASTDB, which the run's engine is given too
  // (line NP WW4l R2: the files stay at their paths, nothing is aliased to the root).
  it('reads MASKLIST, the GI-indexed masks of an alias file, as a SeqDB name list (line NP WW4l)', async () => {
    expect(parseAliasMetadata('TITLE t\nDBLIST db\nMASKLIST gm1 \n')).toEqual({ title: 't', dblist: ['db'], masklist: ['gm1'] });
    expect(parseAliasMetadata('MASKLIST gm1 "my mask" sub/gm2\n').masklist).toEqual(['gm1', 'my mask', 'sub/gm2']);
    expect(parseAliasMetadata('MASKLIST\n')).toEqual({ dblist: [] });
    const discovery = await discoverBlastDatabases([
      fileWithRelPath('dbs/mydb.nal', 'TITLE t\nDBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('dbs/mydb.nin', 'nin'),
    ]);
    expect(discovery.databases).toEqual([
      { name: 'dbs/mydb', kind: 'nucleotide', entry: 'alias', title: 't', volumes: ['mydb'], giMasks: ['gm1'] },
    ]);
  });

  it("finds the GI mask files of the database's MASKLIST in its folder and sets blastdbEnv to it, the files at their paths (line NP WW4l)", async () => {
    const discovery = await discoverBlastDatabases([
      fileWithRelPath('dbs/mydb.nal', 'TITLE t\nDBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('dbs/mydb.nin', 'nin'),
      fileWithRelPath('dbs/mydb.nsq', 'nsq'),
      ...['gni', 'gno', 'gnd', 'gmi', 'gmo', 'gmd'].map((ext) => fileWithRelPath(`dbs/gm1.${ext}`, ext)),
      fileWithRelPath('dbs/other.gni', 'other'),
    ]);
    const assembled = assembleSearchDirectory({ subjectDb: { discovery, selectedName: 'dbs/mydb', kind: 'nucleotide' } });
    expect(assembled.blastdbEnv).toBe('dbs');
    // The files of the folder stay at their paths; nothing is added at the root.
    expect(assembled.files.map((entry) => entry.name).every((name) => name.startsWith('dbs/'))).toBe(true);
    expect(assembled.files).toHaveLength(10);
    // Only the big-endian files of the mask (`.gmi`), which a little-endian search does not read: no BLASTDB.
    const bigEndian = await discoverBlastDatabases([
      fileWithRelPath('dbs/mydb.nal', 'TITLE t\nDBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('dbs/mydb.nin', 'nin'),
      fileWithRelPath('dbs/gm1.gmi', 'gmi'),
    ]);
    expect(assembleSearchDirectory({ subjectDb: { discovery: bigEndian, selectedName: 'dbs/mydb', kind: 'nucleotide' } }).blastdbEnv).toBeUndefined();
    // A volume chosen alone (no alias file, no MASKLIST) has no GI masks: no BLASTDB.
    const volumes = await discoverBlastDatabases([fileWithRelPath('dbs/v.nin', 'nin'), fileWithRelPath('dbs/gm1.gni', 'gni')]);
    expect(assembleSearchDirectory({ subjectDb: { discovery: volumes, selectedName: 'dbs/v', kind: 'nucleotide' } }).blastdbEnv).toBeUndefined();
    // A pick of files is at the root, which the search looks in first: no BLASTDB.
    const flat = await discoverBlastDatabases([
      new File(['TITLE t\nDBLIST mydb\nMASKLIST gm1 \n'], 'mydb.nal'),
      new File(['nin'], 'mydb.nin'),
      new File(['gni'], 'gm1.gni'),
    ]);
    const atRoot = assembleSearchDirectory({ subjectDb: { discovery: flat, selectedName: 'mydb', kind: 'nucleotide' } });
    expect(atRoot.blastdbEnv).toBeUndefined();
    expect(atRoot.files.map((entry) => entry.name).sort()).toEqual(['gm1.gni', 'mydb.nal', 'mydb.nin']);
  });

  it("finds a search's files in the folders above the database's up to the pick's top, nearest first, as BLASTDB of those folders does (line NP WW4l)", async () => {
    // makeblastdb -out dbs/mydb -gi_mask_name gm1 in `proj` (the command line's current directory): the GI mask's files
    // at the top, the database below.
    const above = await discoverBlastDatabases([
      fileWithRelPath('proj/dbs/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('proj/dbs/mydb.nin', 'nin'),
      ...['gni', 'gno', 'gnd'].map((ext) => fileWithRelPath(`proj/gm1.${ext}`, ext)),
    ]);
    const fromTop = assembleSearchDirectory({ subjectDb: { discovery: above, selectedName: 'proj/dbs/mydb', kind: 'nucleotide' } });
    expect(fromTop.blastdbEnv).toBe('proj');
    expect(fromTop.files.every((entry) => entry.name.startsWith('proj/'))).toBe(true);

    // Each name from the nearest folder that has it; the folders used, nearest first, are BLASTDB. taxdb.btd is read
    // beside the taxdb.bti found (seqdb/taxdb.rs), so it comes from that folder or not at all.
    const mixed = await discoverBlastDatabases([
      fileWithRelPath('top/a/b/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 sub/gm2\n'),
      fileWithRelPath('top/a/b/mydb.nin', 'nin'),
      fileWithRelPath('top/a/b/gm1.gni', 'near-gni'),
      fileWithRelPath('top/a/b/taxdb.bti', 'near-bti'),
      fileWithRelPath('top/gm1.gni', 'far-gni'),
      fileWithRelPath('top/gm1.gno', 'far-gno'),
      fileWithRelPath('top/gm1.00.gnd', 'vol0'),
      fileWithRelPath('top/gm1.01.gnd', 'vol1'),
      fileWithRelPath('top/a/sub/gm2.gni', 'gm2-gni'),
      fileWithRelPath('top/taxdb.bti', 'far-bti'),
      fileWithRelPath('top/taxdb.btd', 'far-btd'),
      fileWithRelPath('top/a/taxonomy4blast.sqlite3', 'sql'),
      fileWithRelPath('top/side/taxdb.btd', 'sibling'),
    ]);
    const near = assembleSearchDirectory({ subjectDb: { discovery: mixed, selectedName: 'top/a/b/mydb', kind: 'nucleotide' } });
    // top/a/b: gm1.gni, taxdb.bti (and no taxdb.btd beside it); top/a: sub/gm2.gni, taxonomy4blast.sqlite3; top: gm1.gno,
    // gm1.00.gnd and gm1.01.gnd.
    expect(near.blastdbEnv).toBe('top/a/b:top/a:top');
    expect(near.files.every((entry) => entry.name.startsWith('top/'))).toBe(true);
    // Only the volumes found make `top` a folder of the search path.
    const volumesOnly = await discoverBlastDatabases([
      fileWithRelPath('top/a/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('top/a/mydb.nin', 'nin'),
      fileWithRelPath('top/gm1.00.gnd', 'vol0'),
    ]);
    expect(assembleSearchDirectory({ subjectDb: { discovery: volumesOnly, selectedName: 'top/a/mydb', kind: 'nucleotide' } }).blastdbEnv).toBe('top');
    expect(databaseTaxonomy(mixed, 'top/a/b/mydb')).toMatchObject({ taxdb: false, sqlite: true });
    expect(databaseTaxonomy(mixed, 'top/side/x')).toMatchObject({ taxdb: true, sqlite: false });

    // A folder whose path has a ':' cannot be a BLASTDB entry (NCBI splits BLASTDB at ':'): it is not on BLASTDB.
    const colon = await discoverBlastDatabases([
      fileWithRelPath('my:dbs/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('my:dbs/mydb.nin', 'nin'),
      fileWithRelPath('my:dbs/gm1.gni', 'gni'),
      fileWithRelPath('my:dbs/taxdb.bti', 'bti'),
      fileWithRelPath('my:dbs/taxdb.btd', 'btd'),
    ]);
    const colonRun = assembleSearchDirectory({ subjectDb: { discovery: colon, selectedName: 'my:dbs/mydb', kind: 'nucleotide' } });
    expect(colonRun.blastdbEnv).toBeUndefined();
    expect(colonRun.files.every((entry) => entry.name.startsWith('my:dbs/'))).toBe(true);
    expect(databaseTaxonomy(colon, 'my:dbs/mydb')).toMatchObject({ taxdb: false, sqlite: false });
  });

  it('takes the GI masks of the alias file of the kind searched, and finds a GI mask named with ".." from the folder below the one it names (line NP WW4l R2, B1)', async () => {
    const kinds = await discoverBlastDatabases([
      fileWithRelPath('dbs/x.nal', 'DBLIST x\nMASKLIST gm1 \n'),
      fileWithRelPath('dbs/x.nin', 'nin'),
      fileWithRelPath('dbs/x.pal', 'DBLIST x\nMASKLIST gp1 \n'),
      fileWithRelPath('dbs/x.pin', 'pin'),
      fileWithRelPath('dbs/gm1.gni', 'gm1'),
    ]);
    const blastdbOf = (kind: 'nucleotide' | 'protein') => assembleSearchDirectory({ subjectDb: { discovery: kinds, selectedName: 'dbs/x', kind } }).blastdbEnv;
    expect(blastdbOf('nucleotide')).toBe('dbs');
    expect(blastdbOf('protein')).toBeUndefined();

    // `makeblastdb -gi_mask_name gm1,../gm2 -out mydb` in `proj/dbs`: `../gm2` from the folder on BLASTDB (`proj/dbs`) is
    // `proj/gm2.gni`, which the command finds, and so does the run, whose engine has the same BLASTDB and opens
    // `proj/dbs/../gm2.gni` in the run directory. Nothing is refused, whatever mask the run reads (none, id 0, id 1).
    const escaping = [
      fileWithRelPath('proj/dbs/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 ../gm2\n'),
      fileWithRelPath('proj/dbs/mydb.nin', 'nin'),
      fileWithRelPath('proj/gm2.gni', 'gm2'),
    ];
    const both = await discoverBlastDatabases([...escaping, fileWithRelPath('proj/dbs/gm1.gni', 'gm1')]);
    const run = assembleSearchDirectory({ subjectDb: { discovery: both, selectedName: 'proj/dbs/mydb', kind: 'nucleotide' } });
    expect(run.blastdbEnv).toBe('proj/dbs');
    expect(run.files.map((entry) => entry.name).sort()).toEqual(['proj/dbs/gm1.gni', 'proj/dbs/mydb.nal', 'proj/dbs/mydb.nin', 'proj/gm2.gni']);
    // `../gm2` alone also makes its folder one of BLASTDB's.
    const gm2Only = await discoverBlastDatabases(escaping);
    expect(assembleSearchDirectory({ subjectDb: { discovery: gm2Only, selectedName: 'proj/dbs/mydb', kind: 'nucleotide' } }).blastdbEnv).toBe('proj/dbs');
    // `sub/../gm1` reads through `sub`, as the file system reads it: without that folder, the name is not found there.
    const through = (files: File[]) =>
      discoverBlastDatabases([fileWithRelPath('dbs/mydb.nal', 'DBLIST mydb\nMASKLIST sub/../gm1\n'), fileWithRelPath('dbs/mydb.nin', 'nin'), fileWithRelPath('dbs/gm1.gni', 'gm1'), ...files]);
    expect(assembleSearchDirectory({ subjectDb: { discovery: await through([]), selectedName: 'dbs/mydb', kind: 'nucleotide' } }).blastdbEnv).toBeUndefined();
    expect(
      assembleSearchDirectory({ subjectDb: { discovery: await through([fileWithRelPath('dbs/sub/x', 'x')]), selectedName: 'dbs/mydb', kind: 'nucleotide' } }).blastdbEnv,
    ).toBe('dbs');

    // A file of the root named as a GI mask's file is the root's: the command and the run look there first, alike.
    const db = await discoverBlastDatabases([
      fileWithRelPath('dbs/mydb.nal', 'DBLIST mydb\nMASKLIST gm1 \n'),
      fileWithRelPath('dbs/mydb.nin', 'nin'),
      fileWithRelPath('dbs/gm1.gni', 'gni'),
    ]);
    const clash = assembleSearchDirectory({
      subjectDb: { discovery: db, selectedName: 'dbs/mydb', kind: 'nucleotide' },
      filterFiles: { '-seqidlist': diskFile('gm1.gni', 'other ids') },
    });
    expect(clash.files.map((entry) => entry.name).sort()).toEqual(['dbs/gm1.gni', 'dbs/mydb.nal', 'dbs/mydb.nin', 'gm1.gni']);
    expect(clash.blastdbEnv).toBe('dbs');
  });

  it('refuses when two different files claim the same mount path (F2 / G1)', async () => {
    const db = await discoverBlastDatabases([fileWithRelPath('mydb/nt.nin', 'nin')]);
    const subjectDb = { discovery: db, selectedName: 'mydb/nt', kind: 'nucleotide' as const };
    const listA = diskFile('ids.txt', 'seq1\n');
    const listDiffMtime = diskFile('ids.txt', 'seq2\n', TEST_MTIME + 1);
    const listDiffSize = diskFile('ids.txt', 'seq11\n');
    const expectDup = (fn: () => unknown, name: string) => expect(fn).toThrow(duplicateRunFileMessage(name));

    // Same name and size, different lastModified -> refused.
    expectDup(
      () => assembleSearchDirectory({ subjectDb, filterFiles: { '-seqidlist': listA, '-negative_seqidlist': listDiffMtime } }),
      'ids.txt',
    );

    // Same name and lastModified, different size -> refused.
    expectDup(
      () => assembleSearchDirectory({ subjectDb, filterFiles: { '-seqidlist': listA, '-negative_seqidlist': listDiffSize } }),
      'ids.txt',
    );

    // Filter file colliding with a multi-file root DB file of different size.
    const flatDb = await discoverBlastDatabases([diskFile('nt.nin', 'nin'), diskFile('ids.txt', 'old')]);
    expectDup(
      () => assembleSearchDirectory({ subjectDb: { discovery: flatDb, selectedName: 'nt', kind: 'nucleotide' }, filterFiles: { '-seqidlist': listA } }),
      'ids.txt',
    );

    // -db and -filtering_db having the same path with different sizes.
    const otherDb = await discoverBlastDatabases([fileWithRelPath('mydb/nt.nin', 'different')]);
    expectDup(
      () => assembleSearchDirectory({ subjectDb, filteringDb: { discovery: otherDb, selectedName: 'mydb/nt' } }),
      'mydb/nt.nin',
    );

    // Filter list file named like the DB folder (file vs. directory collision).
    expectDup(
      () => assembleSearchDirectory({ subjectDb, filterFiles: { '-seqidlist': diskFile('mydb', 's1\n') } }),
      'mydb',
    );
  });

  it('resolves database masking state, placeholders, and -no_taxid_expansion conflicts (WW4)', () => {
    expect(dbMaskState({})).toEqual({ mode: 'none', value: '' });
    expect(dbMaskState({ [DB_SOFT_MASK_FLAG]: true })).toEqual({ mode: 'soft', flag: DB_SOFT_MASK_FLAG, value: '' });
    expect(dbMaskState({ [DB_SOFT_MASK_FLAG]: '' })).toEqual({ mode: 'soft', flag: DB_SOFT_MASK_FLAG, value: '' });
    expect(dbMaskState({ [DB_SOFT_MASK_FLAG]: ' ' })).toEqual({ mode: 'soft', flag: DB_SOFT_MASK_FLAG, value: ' ' });
    expect(dbMaskState({ [DB_SOFT_MASK_FLAG]: '11' })).toEqual({ mode: 'soft', flag: DB_SOFT_MASK_FLAG, value: '11' });
    expect(dbMaskState({ [DB_HARD_MASK_FLAG]: 'seg' })).toEqual({ mode: 'hard', flag: DB_HARD_MASK_FLAG, value: 'seg' });
    // Soft takes precedence if both were somehow present (matching NCBI DbMaskArgs::option).
    expect(dbMaskState({ [DB_SOFT_MASK_FLAG]: 'dust', [DB_HARD_MASK_FLAG]: '11' })).toEqual({
      mode: 'soft',
      flag: DB_SOFT_MASK_FLAG,
      value: 'dust',
    });
    expect(dbMaskPlaceholder('nucleotide')).toBe('11 or dust');
    expect(dbMaskPlaceholder('protein')).toBe('21 or seg');
    expect(dbMaskMissingMessage('soft')).toBe('Enter a database soft mask algorithm ID or name.');
    expect(dbMaskMissingMessage('hard')).toBe('Enter a database hard mask algorithm ID or name.');

    expect(isWindowMaskerTaxidActive('blastn', {})).toBe(false);
    expect(isWindowMaskerTaxidActive('blastn', { [WINDOW_MASKER_TAXID_FLAG]: true })).toBe(true);
    expect(isWindowMaskerTaxidActive('blastn', { [WINDOW_MASKER_TAXID_FLAG]: '562' })).toBe(true);
    expect(isWindowMaskerTaxidActive('blastn', { [WINDOW_MASKER_FLAG]: 'counts.obinary' })).toBe(false);
    expect(isWindowMaskerTaxidActive('blastp', { [WINDOW_MASKER_TAXID_FLAG]: '562' })).toBe(false);

    expect(
      noTaxidExpansionConflicts({ program: 'blastn', values: { [WINDOW_MASKER_TAXID_FLAG]: '562' }, filterFiles: {} }),
    ).toEqual([WINDOW_MASKER_TAXID_FLAG]);
    expect(
      noTaxidExpansionConflicts({ program: 'blastp', values: { [WINDOW_MASKER_TAXID_FLAG]: '562' }, filterFiles: {} }),
    ).toEqual([]);
    expect(
      noTaxidExpansionConflicts({
        program: 'blastn',
        values: {},
        filterFiles: { '-seqidlist': diskFile('s.txt', '1'), '-taxidlist': diskFile('t.txt', '9606'), '-ipglist': diskFile('i.txt', '1') },
      }),
    ).toEqual(['-seqidlist']);
  });

  it('names the database filters that -window_masker_taxid cannot stand beside, and offers to clear the flag only where that helps', () => {
    const form = (
      filterValues: Record<string, string | boolean>,
      filterFiles: Record<string, unknown> = {},
      over: { program?: 'blastn' | 'blastp'; subjectSource?: 'fasta' | 'database' } = {},
    ) => windowMaskerTaxidBlockers({ program: 'blastn', subjectSource: 'database', ...over, database: { filterValues, filterFiles } });
    const list = diskFile('t.txt', '9606');

    expect(form({})).toEqual([]);
    expect(form({ '-taxids': '9606' })).toEqual(['-taxids']);
    expect(form({ '-negative_taxids': '9606' })).toEqual(['-negative_taxids']);
    expect(form({}, { '-taxidlist': list })).toEqual(['-taxidlist']);
    expect(form({}, { '-negative_taxidlist': list })).toEqual(['-negative_taxidlist']);
    expect(form({ [NO_TAXID_EXPANSION_FLAG]: true })).toEqual([NO_TAXID_EXPANSION_FLAG]);
    expect(form({ '-taxids': '9606', [NO_TAXID_EXPANSION_FLAG]: true })).toEqual(['-taxids', NO_TAXID_EXPANSION_FLAG]);
    // Blank text is not on the command line; the other lists do not read the flag.
    expect(form({ '-taxids': ' ', [NO_TAXID_EXPANSION_FLAG]: false }, { '-gilist': list, '-seqidlist': list, '-ipglist': list })).toEqual([]);
    // The filters of the Database source stay in the form while a FASTA subject is searched, and other programs have no -window_masker_taxid.
    expect(form({ '-taxids': '9606' }, {}, { subjectSource: 'fasta' })).toEqual([]);
    expect(form({ '-taxids': '9606' }, {}, { program: 'blastp' })).toEqual([]);

    expect(clearingNoTaxidExpansionHelps([NO_TAXID_EXPANSION_FLAG])).toBe(true);
    expect(clearingNoTaxidExpansionHelps(['-taxids'])).toBe(false);
    expect(clearingNoTaxidExpansionHelps(['-taxids', NO_TAXID_EXPANSION_FLAG])).toBe(false);
    expect(windowMaskerTaxidConflictMessage([NO_TAXID_EXPANSION_FLAG])).toBe(
      '-window_masker_taxid is incompatible with -no_taxid_expansion. Switch WindowMasker to Counts file (-window_masker_db) or clear -no_taxid_expansion.',
    );
    expect(windowMaskerTaxidConflictMessage(['-taxids', NO_TAXID_EXPANSION_FLAG])).toBe(
      '-window_masker_taxid is incompatible with -taxids, -no_taxid_expansion. Switch WindowMasker to Counts file (-window_masker_db).',
    );
  });

  it('takes a list file that "Edit Search" asks to be chosen again as set: no search starts without it', () => {
    const taxidlist = DB_TAXONOMY_FILE_FIELDS.find((field) => field.flag === '-taxidlist')!;
    const seqidlist = DB_ID_LIST_FILE_FIELDS.find((field) => field.flag === '-seqidlist')!;
    const asked = { filterValues: {}, filterFiles: {}, filterFilesAsked: { '-taxidlist': 't.txt' } };
    expect(isDatabaseFilterSet(taxidlist, asked)).toBe(true);
    expect(isDatabaseFilterSet(seqidlist, asked)).toBe(false);
    expect(isDatabaseFilterSet(taxidlist, { filterValues: {}, filterFiles: {} })).toBe(false);
    // The run read the list, so -window_masker_taxid cannot stand beside it while the form waits for the file.
    expect(windowMaskerTaxidBlockers({ program: 'blastn', subjectSource: 'database', database: asked })).toEqual(['-taxidlist']);
  });
});

describe('SearchDraft, Coordinator & ResultsBrowser with -db and -filtering_db', () => {
  function setup(memory?: DatabaseMemory) {
    const engine = new FakeEngine();
    const runCalls: EngineRunRequest[] = [];
    const origRun = engine.run.bind(engine);
    engine.run = (req, out, onPhase) => {
      runCalls.push(req);
      return origRun(req, out, onPhase);
    };
    let token = 0;
    const data = new DataService({
      session: { store: new MemoryBlockStore(), cleanup: Promise.resolve({ state: 'done', removedSessions: 0 }) },
      scanner: new FakeScanner(),
      inflater: new NodeInflater(),
      checker: new FakeInputChecker(),
      letters: new FakeLetterReader(),
      digest: sha256Hex,
      blockDigests: servedBlockDigests,
      newToken: () => `token-${++token}`,
    });
    const coordinator = new Coordinator({
      engine,
      data,
      downloader: { save: () => undefined },
      now: () => 1_700_000_000_000,
      newRunId: (() => {
        let n = 1;
        return () => `run-${n++}`;
      })(),
      digest: sha256Hex,
    });
    const draft = new SearchDraft({
      engine,
      data,
      enqueueAll: (requests) => coordinator.enqueueAll(requests),
      runInput: (revisionIds) => coordinator.runInput(revisionIds),
      digest: sha256Hex,
      fetcher: { fetch: async () => ({ ok: false, reason: 'not-found' }) },
      ...(memory === undefined ? {} : { databaseMemory: memory }),
      now: () => 0,
      debounceMs: 0,
    });
    const results = new ResultsBrowser({
      data,
      alignments: (runId, alignments) => coordinator.alignments(runId, alignments),
      describe: (program) => engine.describe(program),
      runs: coordinator.state,
    });
    return { draft, coordinator, results, runCalls, engine };
  }

  const pasteQuery = (draft: SearchDraft) => draft.setPaste('query', '>q1\nACGTACGTACGTACGTACGTACGT\n');
  const pasteSubject = (draft: SearchDraft) => draft.setPaste('subject', '>s1\nACGTACGTACGTACGTACGTACGT\n');
  const expectReady = (draft: SearchDraft) => expect(draft.readiness()).toBeUndefined();
  const pickNucDb = (draft: SearchDraft) => draft.setSubjectDatabaseFiles([fileWithRelPath('nucdb/nt.nin', 'nin')]);
  const submitAndWait = async (draft: SearchDraft, coordinator: Coordinator): Promise<string> => {
    const submitted = await draft.submit();
    expect(submitted.ok).toBe(true);
    const runId = submitted.runIds![0]!;
    await runEnd(coordinator, runId);
    return runId;
  };
  const mountedNames = (req: EngineRunRequest) => req.files?.map((f) => f.name).sort();
  const expectBlastnTail = (req: EngineRunRequest, tail: readonly string[]) => {
    expect(req.argv[0]).toBe('blastn');
    expect(req.argv.slice(3)).toEqual(tail);
  };
  const submitSingle = async (ctx: ReturnType<typeof setup>): Promise<EngineRunRequest> => {
    await submitAndWait(ctx.draft, ctx.coordinator);
    expect(ctx.runCalls).toHaveLength(1);
    return ctx.runCalls[0]!;
  };

  it('runs a local -db search with filter list files, mounts directory read-only, records blastdbEnv, omits FASTA subject, and reads subjectLength in ResultsBrowser', async () => {
    const memory = memoryStore();
    const { draft, coordinator, results, runCalls } = setup(memory);
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([
      fileWithRelPath('nucdb/nt.nin', 'nin'),
      fileWithRelPath('nucdb/nt.nhr', 'nhr'),
      fileWithRelPath('nucdb/nt.nsq', 'nsq'),
      fileWithRelPath('nucdb/taxdb.bti', 'bti'),
      fileWithRelPath('nucdb/taxdb.btd', 'btd'),
    ]);
    draft.setDatabaseFilter('-taxids', '9606');
    draft.setDatabaseFilter('-no_taxid_expansion', true);
    draft.setDatabaseFilterFile('-seqidlist', new File(['s1\n'], 'subset.ids'));
    await draft.idle();

    expect(holdsInputs(draft.state.get())).toBe(true);
    expectReady(draft);
    expect(memory.data.subject).toEqual({ name: 'nucdb/nt', folder: 'nucdb' });

    const runId = await submitAndWait(draft, coordinator);

    const runView = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!;
    expect(runView.snapshot.kind !== 'tool' && runView.snapshot.database?.blastdbEnv).toBe('nucdb');

    expect(runCalls).toHaveLength(1);
    const req = runCalls[0]!;
    expect(req.subject).toBeUndefined();
    expect(req.argv[0]).toBe('blastn');
    expect(req.argv[3]).toBe('-db');
    expect(req.argv[4]).toBe('nucdb/nt');
    expect(req.argv.slice(5)).toEqual(['-taxids', '9606', '-no_taxid_expansion', '-seqidlist', 'subset.ids']);
    expect(req.files?.map((f) => f.name).sort()).toEqual([
      'nucdb/nt.nhr',
      'nucdb/nt.nin',
      'nucdb/nt.nsq',
      'nucdb/taxdb.btd',
      'nucdb/taxdb.bti',
      'subset.ids',
    ]);
    // The engine has the command's BLASTDB, where it finds the taxonomy files (line NP WW4l R2: nothing aliased at the root).
    expect(req.blastdb).toBe('nucdb');

    // ResultsBrowser reads subject lengths from HspTable even though snapshot.subject has 0 FASTA records.
    await results.open(runId);
    const rs = results.state.get();
    expect(rs.phase).toBe('ready');
    expect(rs.subjects.length).toBeGreaterThan(0);
    expect(rs.subjects[0]!.length).toBe(500);
    expect(rs.subjects[0]!.recordId).toBe('db_seq_1');
  });

  it("runs -db with -db_soft_mask 0 on a folder's database with GI masks with the BLASTDB=<folder> of its command (line NP WW4l)", async () => {
    const { draft, coordinator, runCalls } = setup();
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([
      fileWithRelPath('gidb/nt.nal', 'TITLE t\nDBLIST nt\nMASKLIST gm1 \n'),
      fileWithRelPath('gidb/nt.nin', 'nin'),
      fileWithRelPath('gidb/nt.nhr', 'nhr'),
      fileWithRelPath('gidb/nt.nsq', 'nsq'),
      fileWithRelPath('gidb/gm1.gni', 'gni'),
      fileWithRelPath('gidb/gm1.gno', 'gno'),
      fileWithRelPath('gidb/gm1.gnd', 'gnd'),
    ]);
    draft.setDatabaseFilter(DB_SOFT_MASK_FLAG, '0');
    await draft.idle();
    expectReady(draft);
    const runId = await submitAndWait(draft, coordinator);
    const runView = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!;
    const blastdb = runView.snapshot.kind !== 'tool' ? runView.snapshot.database?.blastdbEnv : undefined;
    expect(blastdb).toBe('gidb');
    const req = runCalls[0]!;
    expect(req.argv.slice(3)).toEqual(['-db', 'gidb/nt', DB_SOFT_MASK_FLAG, '0']);
    // The run's files are the pick's at their paths, and the engine has the BLASTDB of the shown command.
    expect(req.files?.every((f) => f.name.startsWith('gidb/'))).toBe(true);
    expect(req.blastdb).toBe('gidb');
    expect(commandWords(req.argv, 6, { blastdb: blastdb! }).slice(0, 2)).toEqual(['BLASTDB=gidb', 'losat']);
  });

  // B1 of the review of R1: `MASKLIST gm1 ../gm2` (makeblastdb -gi_mask_name gm1,../gm2 in `proj/dbs`). The command
  // (`BLASTDB=proj/dbs`) runs with no mask, id 0 and id 1 alike; so does the run, which has that BLASTDB.
  it('runs a database whose MASKLIST names a GI mask with "..", unmasked, with id 0 and with id 1, with the BLASTDB of its command (line NP WW4l R2, B1)', async () => {
    const { draft, coordinator, runCalls } = setup();
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([
      fileWithRelPath('proj/dbs/mydb.nal', 'TITLE t\nDBLIST mydb\nMASKLIST gm1 ../gm2\n'),
      fileWithRelPath('proj/dbs/mydb.nin', 'nin'),
      fileWithRelPath('proj/dbs/mydb.nhr', 'nhr'),
      fileWithRelPath('proj/dbs/mydb.nsq', 'nsq'),
      ...['gni', 'gno', 'gnd'].map((ext) => fileWithRelPath(`proj/dbs/gm1.${ext}`, ext)),
      ...['gni', 'gno', 'gnd'].map((ext) => fileWithRelPath(`proj/gm2.${ext}`, ext)),
    ]);
    for (const mask of [undefined, '0', '1']) {
      draft.setDatabaseFilter(DB_SOFT_MASK_FLAG, mask ?? '');
      await draft.idle();
      expectReady(draft);
      await submitAndWait(draft, coordinator);
      const req = runCalls.at(-1)!;
      expect(req.argv.slice(3), `mask ${mask}`).toEqual(['-db', 'proj/dbs/mydb', ...(mask === undefined ? [] : [DB_SOFT_MASK_FLAG, mask])]);
      expect(req.blastdb).toBe('proj/dbs');
      expect(req.files?.map((f) => f.name)).toContain('proj/gm2.gni');
    }
    expect(runCalls).toHaveLength(3);
  });

  // B2 of the review of R1 (its probe `probe_r1/f1`): NCBI's own layout, taxdb beside nt in the BLASTDB folder and an
  // alias below it whose DBLIST names nt. The command is `BLASTDB=blast losat blastn -db blast/custom/my`, which finds
  // `nt` along BLASTDB; the run's engine has that BLASTDB and the files of `blast/` at their paths, so it finds it too.
  it("gives the engine the command's BLASTDB, where an alias's DBLIST member is found (line NP WW4l R2, B2)", async () => {
    const { draft, coordinator, runCalls } = setup();
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([
      ...['nin', 'nhr', 'nsq'].map((ext) => fileWithRelPath(`blast/nt.${ext}`, ext)),
      fileWithRelPath('blast/taxdb.bti', 'bti'),
      fileWithRelPath('blast/taxdb.btd', 'btd'),
      fileWithRelPath('blast/custom/my.nal', 'TITLE my\nDBLIST nt\n'),
    ]);
    draft.selectSubjectDatabase('blast/custom/my');
    await draft.idle();
    expectReady(draft);
    const runId = await submitAndWait(draft, coordinator);
    const runView = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!;
    const shown = runView.snapshot.kind !== 'tool' ? runView.snapshot.database?.blastdbEnv : undefined;
    expect(shown).toBe('blast');
    const req = runCalls[0]!;
    expect(req.argv.slice(3)).toEqual(['-db', 'blast/custom/my']);
    expect(commandWords(req.argv, 6, { blastdb: shown! }).slice(0, 2)).toEqual(['BLASTDB=blast', 'losat']);
    expect(req.blastdb).toBe(shown);
    expect(req.files?.map((f) => f.name).sort()).toEqual([
      'blast/custom/my.nal',
      'blast/nt.nhr',
      'blast/nt.nin',
      'blast/nt.nsq',
      'blast/taxdb.btd',
      'blast/taxdb.bti',
    ]);
  });

  it('refuses submit when two filter list flags pick different files with the same name (F2 / G1)', async () => {
    const { draft } = setup();
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await pickNucDb(draft);
    draft.setDatabaseFilterFile('-seqidlist', diskFile('ids.txt', 's1\n'));
    draft.setDatabaseFilterFile('-negative_seqidlist', diskFile('ids.txt', 's2\n', TEST_MTIME + 1));
    await draft.idle();

    expect(draft.readiness()).toBe(duplicateRunFileMessage('ids.txt'));
    const submitted = await draft.submit();
    expect(submitted).toEqual({ ok: false, message: duplicateRunFileMessage('ids.txt') });
  });

  it('allows picking the same folder twice for -db and -filtering_db and mounts each file once (G1)', async () => {
    const ctx = setup();
    const pickSharedFolder = () =>
      ['nt.nin', 'nt.nhr', 'nt.nsq', 'repeats.nin', 'repeats.nhr', 'repeats.nsq'].map((name) =>
        fileWithRelPath(`blastdb/${name}`, name, TEST_MTIME),
      );
    pasteQuery(ctx.draft);
    ctx.draft.setSubjectSource('database');
    await ctx.draft.setSubjectDatabaseFiles(pickSharedFolder());
    ctx.draft.selectSubjectDatabase('blastdb/nt');
    ctx.draft.setFilteringDbEnabled(true);
    await ctx.draft.setFilteringDbFiles(pickSharedFolder());
    ctx.draft.selectFilteringDb('blastdb/repeats');
    await ctx.draft.idle();

    expectReady(ctx.draft);
    const req = await submitSingle(ctx);
    expectBlastnTail(req, ['-db', 'blastdb/nt', FILTERING_DB_FLAG, 'blastdb/repeats']);
    expect(mountedNames(req)).toEqual([
      'blastdb/nt.nhr',
      'blastdb/nt.nin',
      'blastdb/nt.nsq',
      'blastdb/repeats.nhr',
      'blastdb/repeats.nin',
      'blastdb/repeats.nsq',
    ]);
  });

  it('allows picking the same disk file in a multi-file DB and a -seqidlist filter (G1)', async () => {
    const runCtx = setup();
    pasteQuery(runCtx.draft);
    runCtx.draft.setSubjectSource('database');
    await runCtx.draft.setSubjectDatabaseFiles([diskFile('nt.nin', 'nin'), diskFile('ids.txt', 's1\n')]);
    runCtx.draft.setDatabaseFilterFile('-seqidlist', diskFile('ids.txt', 's1\n'));
    await runCtx.draft.idle();

    expectReady(runCtx.draft);
    const req = await submitSingle(runCtx);
    expectBlastnTail(req, ['-db', 'nt', '-seqidlist', 'ids.txt']);
    expect(mountedNames(req)).toEqual(['ids.txt', 'nt.nin']);
  });

  it('writes -filtering_db explicitly to BLASTN when the user switches program during folder scan (F4)', async () => {
    const env = setup();
    const { draft, coordinator, runCalls } = env;
    pasteQuery(draft);
    pasteSubject(draft);

    const delayedAlias = fileWithRelPath('rep/repeats.nal', 'TITLE Delayed\nDBLIST repeats.00\n');
    const resolveAlias = delayRead(delayedAlias);
    const vol = fileWithRelPath('rep/repeats.00.nin', 'nin');

    const scanPromise = draft.setFilteringDbFiles([delayedAlias, vol]);
    // Switch to BLASTP while the repeats DB alias is still being read.
    draft.setProgram('blastp');
    resolveAlias('TITLE Delayed\nDBLIST repeats.00\n');
    await scanPromise;

    expect(draft.state.get().values.blastp[FILTERING_DB_FLAG]).toBeUndefined();
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe('rep/repeats');

    // Switching back to BLASTN must allow Run immediately.
    draft.setProgram('blastn');
    await draft.idle();
    expectReady(draft);
    const f4RunId = await submitAndWait(draft, coordinator);
    expect(f4RunId).toMatch(/^run-/);
    expect(runCalls[0]!.argv.slice(-2)).toEqual([FILTERING_DB_FLAG, 'rep/repeats']);
  });

  it('clears remembered subject DB when switching back to FASTA or loading an example so reload opens in FASTA mode (F5)', async () => {
    const memory = memoryStore();
    const { draft } = setup(memory);
    const expectReloadedFasta = async () => {
      expect(memory.data.subject).toBeUndefined();
      const fresh = setup(memory).draft;
      await fresh.idle();
      expect(fresh.state.get().subjectSource).toBe('fasta');
      expect(fresh.state.get().database.remembered).toBeUndefined();
    };
    const nucFile = fileWithRelPath('nucdb/nt.nin', 'nin');
    const remembered = { name: 'nucdb/nt', folder: 'nucdb' };

    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([nucFile]);
    await draft.idle();
    expect(memory.data.subject).toEqual(remembered);

    // Switch back to FASTA -> memory clears -> a fresh draft (simulating reload) opens in FASTA mode.
    draft.setSubjectSource('fasta');
    await expectReloadedFasta();

    // Also verify useExample clears remembered subject DB.
    draft.setSubjectSource('database');
    expect(memory.data.subject).toStrictEqual(remembered);
    draft.useExample('ecoli-k12-genome', '>q\nACGT\n', new File(['>s\nACGT\n'], 'subject.fa'));
    await expectReloadedFasta();
  });

  it('re-validates molecule type on program switch and restores reload prompt from DatabaseMemory', async () => {
    const memory = memoryStore({ subject: { name: 'nucdb/nt', folder: 'nucdb' } });
    const { draft } = setup(memory);
    await draft.idle();
    expect(draft.state.get().subjectSource).toBe('database');
    expect(draft.state.get().database.remembered).toEqual({ name: 'nucdb/nt', folder: 'nucdb' });
    pasteQuery(draft);
    await draft.idle();
    expect(draft.readiness()).toBe('Choose the folder again.');

    await pickNucDb(draft);
    await draft.idle();
    expect(draft.state.get().database.remembered).toBeUndefined();
    expect(draft.state.get().database.selected).toBe('nucdb/nt');

    // Switching to BLASTP requires a protein database: nucleotide selection clears with clear mismatch.
    draft.setProgram('blastp');
    await draft.idle();
    expect(draft.state.get().database.selected).toBeUndefined();
    expect(draft.readiness()).toBe('Found nucleotide database (nucdb/nt), not a protein database for BLASTP.');
  });

  it("searches two makeblastdb runs' databases of one name as -db and -filtering_db, each in its run's folder, and remembers neither (line WW, WW4b2 R1 findings 3 and 5)", async () => {
    const memory = memoryStore({ subject: { name: 'nucdb/nt', folder: 'nucdb' }, filtering: { name: 'rep/repeats', folder: 'rep' } });
    const { draft, coordinator, runCalls } = setup(memory);
    // A made database's files: the File's own name is the base name; the run's folder comes in the names given.
    const made = (run: number) => ({
      files: ['nin', 'nhr', 'nsq'].map((ext) => diskFile(`input.fa.${ext}`, `${ext}${run}`)),
      names: ['nin', 'nhr', 'nsq'].map((ext) => `run${run}/input.fa.${ext}`),
    });
    pasteQuery(draft);
    draft.setSubjectSource('database');
    const first = made(1);
    const second = made(2);
    await draft.setSubjectDatabaseFiles(first.files, first.names, { madeBy: 1 });
    draft.setFilteringDbEnabled(true);
    await draft.setFilteringDbFiles(second.files, second.names, { madeBy: 2 });
    await draft.idle();
    expect(draft.state.get().database.selected).toBe('run1/input.fa');
    expect(draft.state.get().filteringDb.selected).toBe('run2/input.fa');
    expect(memory.data).toEqual({});
    draft.selectSubjectDatabase('run1/input.fa');
    draft.selectFilteringDb('run2/input.fa');
    expect(memory.data).toEqual({});
    expectReady(draft);

    const runId = await submitAndWait(draft, coordinator);
    const req = runCalls[0]!;
    expect(req.argv).toEqual(expect.arrayContaining(['-db', 'run1/input.fa', FILTERING_DB_FLAG, 'run2/input.fa']));
    expect(mountedNames(req)).toEqual([...first.names, ...second.names].sort());
    expect(memory.data).toEqual({});
    // The search's snapshot names the runs that made its databases (Run details: "made by run 1").
    const snapshot = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!.snapshot;
    expect(snapshot.kind !== 'tool' && snapshot.database?.madeBy).toBe(1);
    expect(snapshot.kind !== 'tool' && snapshot.filteringDb?.madeBy).toBe(2);

    // A folder that the user picks is remembered again.
    await pickNucDb(draft);
    await draft.idle();
    expect(memory.data.subject).toEqual({ name: 'nucdb/nt', folder: 'nucdb' });
  });

  it('remembers no made database after the subject source goes to FASTA and back, and a reload offers none (line WW, WW4b2 R3 F1)', async () => {
    const memory = memoryStore({ subject: { name: 'nucdb/nt', folder: 'nucdb' } });
    const { draft } = setup(memory);
    const files = ['nin', 'nhr', 'nsq'].map((ext) => diskFile(`mydb.${ext}`, ext));
    const names = ['nin', 'nhr', 'nsq'].map((ext) => `run1/db/mydb.${ext}`);
    // "Use as Database (-db)": the made database replaces the remembered folder's.
    await draft.setSubjectDatabaseFiles(files, names, { madeBy: 1 });
    await draft.idle();
    expect(draft.state.get().database.selected).toBe('run1/db/mydb');
    expect(memory.data.subject).toBeUndefined();
    // "FASTA sequences", then "Database -db" again, then the made database chosen in the list.
    draft.setSubjectSource('fasta');
    draft.setSubjectSource('database');
    draft.selectSubjectDatabase('run1/db/mydb');
    expect(draft.state.get().database.selected).toBe('run1/db/mydb');
    expect(memory.data.subject).toBeUndefined();

    const reloaded = setup(memory).draft;
    await reloaded.idle();
    expect(reloaded.state.get().subjectSource).toBe('fasta');
    expect(reloaded.state.get().database.remembered).toBeUndefined();
  });

  it('"Use as Database (-db)" keeps the program when it searches that kind of database, with its options, and else switches to BLASTN or BLASTP', async () => {
    const memory = memoryStore();
    const { draft, coordinator, runCalls } = setup(memory);
    /** The files of makeblastdb run `run`'s database `db/mydb` of `kind`, as the coordinator hands them over. */
    const made = (kind: SequenceKind, run: number): MadeDatabase => {
      const exts = kind === 'nucleotide' ? ['nin', 'nhr', 'nsq'] : ['pin', 'phr', 'psq'];
      return {
        kind,
        files: exts.map((ext) => diskFile(`mydb.${ext}`, `${ext}${run}`)),
        names: exts.map((ext) => `run${run}/db/mydb.${ext}`),
        runNumber: run,
      };
    };
    const expectSearch = (program: string, db: string, run: number) => {
      const { program: shown, subjectSource, database } = draft.state.get();
      expect(shown).toBe(program);
      expect(subjectSource).toBe('database');
      expect(database.selected).toBe(db);
      expect(database.madeBy).toBe(run);
    };

    // TBLASTN searches nucleotide databases: it stays, with its E-value, and a search sends them with -db.
    draft.setProgram('tblastn');
    draft.setField('-evalue', '1e-5');
    draft.setPaste('query', '>q1\nMKVLAAGIVGLLLAAACSSQ\n');
    await draft.useMadeDatabase(made('nucleotide', 1));
    await draft.idle();
    expectSearch('tblastn', 'run1/db/mydb', 1);
    expect(draft.state.get().values.tblastn['-evalue']).toBe('1e-5');
    expectReady(draft);
    await submitAndWait(draft, coordinator);
    expect(runCalls[0]!.argv[0]).toBe('tblastn');
    expect(runCalls[0]!.argv).toEqual(expect.arrayContaining(['-db', 'run1/db/mydb', '-evalue', '1e-5']));

    // A protein database: TBLASTN searches nucleotide ones, so Search switches to BLASTP, as before.
    await draft.useMadeDatabase(made('protein', 2));
    await draft.idle();
    expectSearch('blastp', 'run2/db/mydb', 2);
    // BLASTX and PSI-BLAST search protein databases: each stays.
    draft.setProgram('blastx');
    await draft.useMadeDatabase(made('protein', 3));
    await draft.idle();
    expectSearch('blastx', 'run3/db/mydb', 3);
    draft.setProgram('psiblast');
    await draft.useMadeDatabase(made('protein', 4));
    await draft.idle();
    expectSearch('psiblast', 'run4/db/mydb', 4);
    // A nucleotide database from PSI-BLAST: BLASTN, as before; TBLASTX stays.
    await draft.useMadeDatabase(made('nucleotide', 5));
    await draft.idle();
    expectSearch('blastn', 'run5/db/mydb', 5);
    draft.setProgram('tblastx');
    await draft.useMadeDatabase(made('nucleotide', 6));
    await draft.idle();
    expectSearch('tblastx', 'run6/db/mydb', 6);

    // A made database is never remembered: a reload offers none, in BLASTN, as it always starts.
    expect(memory.data.subject).toBeUndefined();
    const reloaded = setup(memory).draft;
    await reloaded.idle();
    expect(reloaded.state.get().program).toBe('blastn');
    expect(reloaded.state.get().subjectSource).toBe('fasta');
  });

  it('asks for the files again after a reload when files were chosen, in Run LOSAT and while reading (S4-5)', async () => {
    const memory = memoryStore({ subject: { name: 'nuc5' } });
    const { draft } = setup(memory);
    await draft.idle();
    pasteQuery(draft);
    await draft.idle();
    expect(draft.state.get().database.remembered).toEqual({ name: 'nuc5' });
    expect(draft.readiness()).toBe('Choose the files again.');

    const alias = diskFile('nuc5.nal', 'DBLIST nuc5\n');
    const release = delayRead(alias);
    const picking = draft.setSubjectDatabaseFiles([diskFile('nuc5.nin', 'x'), alias]);
    expect(draft.state.get().database.scanning).toBe('files');
    expect(draft.readiness()).toBe('Reading the database files.');
    release('DBLIST nuc5\n');
    await picking;
  });

  it('selects the database chosen before the reload again after the re-pick (S4-5 R1)', async () => {
    const memory = memoryStore({ subject: { name: 'alias/nb', folder: 'alias' } });
    const { draft } = setup(memory);
    await draft.idle();
    await draft.setSubjectDatabaseFiles([
      fileWithRelPath('alias/na.nin', 'x'),
      fileWithRelPath('alias/nb.nin', 'x'),
      fileWithRelPath('alias/nab.nal', 'DBLIST na nb\n'),
    ]);
    await draft.idle();
    expect(draft.state.get().database.selected).toBe('alias/nb');
    expect(memory.data.subject).toEqual({ name: 'alias/nb', folder: 'alias' });
    // A pick without the remembered name starts on the default.
    await draft.setSubjectDatabaseFiles([diskFile('na.nin', 'x'), diskFile('other.nin', 'x')]);
    await draft.idle();
    expect(draft.state.get().database.selected).toBe('na');
  });

  it('says files or folder for the repeats database after a reload and while it is read (S4-5 R1)', async () => {
    const cases = [
      { remembered: { name: 'rep' }, again: 'Choose the files again.', reading: 'Reading the repeats database files.', pick: [diskFile('rep.nin', 'x'), diskFile('rep.nal', 'DBLIST x\n')] },
      {
        remembered: { name: 'rep/r', folder: 'rep' },
        again: 'Choose the folder again.',
        reading: 'Reading the repeats database folder.',
        pick: [fileWithRelPath('rep/r.nin', 'x'), fileWithRelPath('rep/r.nal', 'DBLIST x\n')],
      },
    ];
    for (const { remembered, again, reading, pick } of cases) {
      const { draft } = setup(memoryStore({ filtering: remembered }));
      pasteQuery(draft);
      pasteSubject(draft);
      await draft.idle();
      expect(draft.state.get().filteringDb.remembered).toEqual(remembered);
      expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe(true);
      expect(draft.readiness()).toBe(again);

      const release = delayRead(pick[1]!);
      const picking = draft.setFilteringDbFiles(pick);
      expect(draft.readiness()).toBe(reading);
      release('DBLIST x\n');
      await picking;
    }
  });

  it('selects the repeats database chosen before the reload again after the re-pick (S4-5 R2)', async () => {
    const memory = memoryStore({ filtering: { name: 'rep/b', folder: 'rep' } });
    const { draft } = setup(memory);
    pasteQuery(draft);
    pasteSubject(draft);
    await draft.idle();
    await draft.setFilteringDbFiles([
      fileWithRelPath('rep/a.nin', 'x'),
      fileWithRelPath('rep/b.nin', 'x'),
      fileWithRelPath('rep/ab.nal', 'DBLIST a b\n'),
    ]);
    await draft.idle();
    expect(draft.state.get().filteringDb.selected).toBe('rep/b');
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe('rep/b');
    expect(memory.data.filtering).toEqual({ name: 'rep/b', folder: 'rep' });
  });

  it('says folder in the same places when a folder was chosen (S4-5)', async () => {
    const memory = memoryStore({ subject: { name: 'nuc5/nuc5', folder: 'nuc5' }, filtering: { name: 'rep/r', folder: 'rep' } });
    const { draft } = setup(memory);
    await draft.idle();
    pasteQuery(draft);
    await draft.idle();
    expect(draft.readiness()).toBe('Choose the folder again.');
  });

  it('supports BLASTN -filtering_db with both -subject and -db and clears on resetFields', async () => {
    const { draft, coordinator, runCalls } = setup();
    pasteQuery(draft);
    pasteSubject(draft);
    draft.setFilteringDbEnabled(true);
    await draft.idle();
    expect(draft.readiness()).toBe('Choose a repeats database folder or files.');

    await draft.setFilteringDbFiles([
      fileWithRelPath('rep/repeats.nin', 'nin'),
      fileWithRelPath('rep/repeats.nhr', 'nhr'),
      fileWithRelPath('rep/repeats.nsq', 'nsq'),
    ]);
    await draft.idle();
    expectReady(draft);

    await submitAndWait(draft, coordinator);
    expect(runCalls[0]!.argv).toContain(FILTERING_DB_FLAG);
    expect(runCalls[0]!.argv).toContain('rep/repeats');
    expect(runCalls[0]!.files?.map((f) => f.name).sort()).toEqual(['rep/repeats.nhr', 'rep/repeats.nin', 'rep/repeats.nsq']);

    draft.resetFields([FILTERING_DB_FLAG]);
    expect(draft.state.get().filteringDb.discovery).toBeUndefined();
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBeUndefined();
  });

  it('stores subject_length in HspTable and omits local -subject -db_gencode exception for -db runs', () => {
    const table = hspTable([
      {
        index: 0,
        q_idx: 0,
        s_idx: 0,
        rank: 0,
        raw_score: 50,
        bit_score: 25,
        e_value: 1e-3,
        q_start: 1,
        q_end: 20,
        s_start: 1,
        s_end: 20,
        query_frame: null,
        subject_frame: null,
        subject_length: 12345,
        out6: [0, 10],
        out0: null,
        out0_subject: null,
      },
    ]);
    expect(table.subjectLength[0]).toBe(12345);
    expect(approvedDifference('tblastx', ['tblastx', '-query', 'q.fa', '-subject', 's.fa', '-db_gencode', '4'])).toBeDefined();
    expect(approvedDifference('tblastx', ['tblastx', '-query', 'q.fa', '-db', 'mydb/nt', '-db_gencode', '4'])).toBeUndefined();
  });

  it('wires -db_soft_mask and -db_hard_mask exclusively and preserves algorithm across mode switch (WW4)', async () => {
    const { draft, coordinator, runCalls } = setup();
    const maskPair = () => {
      const fv = draft.state.get().database.filterValues;
      return [fv[DB_SOFT_MASK_FLAG], fv[DB_HARD_MASK_FLAG]] as const;
    };
    pasteQuery(draft);
    await pickNucDb(draft);
    await draft.idle();
    expectReady(draft);

    // Turning on soft mask without an algorithm blocks run until filled.
    const expectSoftMissing = () => expect(draft.readiness()).toBe(dbMaskMissingMessage('soft'));
    draft.setDatabaseMask('soft');
    await draft.idle();
    expect(maskPair()).toEqual(['', undefined]);
    expectSoftMissing();

    // Typing a leading space keeps the raw text in the draft while still blocking run and omitting argv.
    draft.setDatabaseMaskAlgorithm(' ');
    await draft.idle();
    expect(maskPair()).toEqual([' ', undefined]);
    expect(dbMaskState(draft.state.get().database.filterValues).value).toBe(' ');
    expectSoftMissing();
    expect(draft.parameters().some(([flag]) => flag === DB_SOFT_MASK_FLAG)).toBe(false);

    draft.setDatabaseMaskAlgorithm(' 11 ');
    await draft.idle();
    expectReady(draft);
    expect(maskPair()).toEqual([' 11 ', undefined]);
    expect(draft.parameters()).toContainEqual([DB_SOFT_MASK_FLAG, '11']);

    // Switching to hard mask moves the value and removes -db_soft_mask.
    draft.setDatabaseMask('hard');
    await draft.idle();
    expectReady(draft);
    expect(maskPair()).toEqual([undefined, ' 11 ']);

    // Submitting passes -db_hard_mask 11 (trimmed) in argv and never -db_soft_mask.
    const runSearch = () => submitAndWait(draft, coordinator);
    await runSearch();
    expect(runCalls[0]!.argv).toContain(DB_HARD_MASK_FLAG);
    expect(runCalls[0]!.argv).toContain('11');
    expect(runCalls[0]!.argv).not.toContain(' 11 ');
    expect(runCalls[0]!.argv).not.toContain(DB_SOFT_MASK_FLAG);

    // Switching to FASTA mode omits DB masking flags from argv while keeping draft values.
    draft.setSubjectSource('fasta');
    pasteSubject(draft);
    await draft.idle();
    expectReady(draft);
    await runSearch();
    expect(runCalls[1]!.argv).not.toContain(DB_HARD_MASK_FLAG);
    expect(runCalls[1]!.argv).not.toContain(DB_SOFT_MASK_FLAG);

    // Returning to database mode restores -db_hard_mask; setting mode 'none' clears both.
    draft.setSubjectSource('database');
    draft.setDatabaseMask('none');
    await draft.idle();
    expectReady(draft);
    expect(maskPair()).toEqual([undefined, undefined]);
  });

  it('handles BLASTN -db with -window_masker_db + -no_taxid_expansion and blocks -window_masker_taxid + -no_taxid_expansion (WW4)', async () => {
    const ctx = setup();
    const { draft, coordinator } = ctx;
    const setNoExp = (on: boolean) => draft.setDatabaseFilter(NO_TAXID_EXPANSION_FLAG, on);
    pasteQuery(draft);
    await pickNucDb(draft);
    setNoExp(true);
    await draft.idle();
    expectReady(draft);

    // Compatible: -window_masker_db (file) + -no_taxid_expansion with -db.
    draft.setFile(WINDOW_MASKER_FLAG, diskFile('mg1655_u9.obinary', 'WM'));
    await draft.idle();
    expectReady(draft);
    await submitAndWait(draft, coordinator);
    expect(ctx.runCalls[0]!.argv.slice(3)).toEqual([
      '-db',
      'nucdb/nt',
      '-window_masker_db',
      'mg1655_u9.obinary',
      '-no_taxid_expansion',
    ]);
    expect(ctx.runCalls[0]!.windowMasker?.name).toBe('mg1655_u9.obinary');

    // Incompatible: -window_masker_taxid + -no_taxid_expansion in -db mode.
    draft.setFile(WINDOW_MASKER_FLAG, undefined);
    draft.setField(WINDOW_MASKER_TAXID_FLAG, '562');
    await draft.idle();
    expect(draft.readiness()).toBe(windowMaskerTaxidConflictMessage([NO_TAXID_EXPANSION_FLAG]));

    // Clearing -no_taxid_expansion restores the normal WindowMasker taxid readiness check.
    setNoExp(false);
    await draft.idle();
    expect(draft.readiness()).toBe('Download the counts for 562.');
  });

  it.each(['-taxids', '-negative_taxids', '-taxidlist', '-negative_taxidlist'])(
    'does not run BLASTN -db with -window_masker_taxid beside %s, also with its counts, and runs with -window_masker_db',
    async (flag) => {
      const ctx = setup();
      const { draft, coordinator } = ctx;
      const setList = (on: boolean) =>
        flag.endsWith('list')
          ? draft.setDatabaseFilterFile(flag, on ? diskFile('t.txt', '9606\n') : undefined)
          : draft.setDatabaseFilter(flag, on ? '9606' : '');
      pasteQuery(draft);
      await pickNucDb(draft);
      draft.setField(WINDOW_MASKER_TAXID_FLAG, '562');
      await draft.idle();
      expect(draft.readiness()).toBe('Download the counts for 562.');
      draft.setCounts(562, {
        file: diskFile('wmasker.obinary', 'WM'),
        origin: { kind: 'downloaded', taxid: 562, url: countsUrl(562), lastModified: 'Thu, 01 Oct 2026 08:00:00 GMT' },
      });
      await draft.idle();
      expectReady(draft);

      setList(true);
      await draft.idle();
      const message = `-window_masker_taxid is incompatible with ${flag}. Switch WindowMasker to Counts file (-window_masker_db).`;
      expect(draft.readiness()).toBe(message);
      expect(await draft.submit()).toEqual({ ok: false, message });
      expect(ctx.runCalls).toHaveLength(0);

      // -no_taxid_expansion beside the list changes neither: clearing it would not help.
      draft.setDatabaseFilter(NO_TAXID_EXPANSION_FLAG, true);
      await draft.idle();
      expect(draft.readiness()).toBe(windowMaskerTaxidConflictMessage([flag, NO_TAXID_EXPANSION_FLAG]));
      draft.setDatabaseFilter(NO_TAXID_EXPANSION_FLAG, false);
      await draft.idle();
      expect(draft.readiness()).toBe(message);

      // Without the list the ID searches again; with it, the counts are named by their file.
      setList(false);
      await draft.idle();
      expectReady(draft);
      setList(true);
      draft.setRepeats('file');
      draft.setFile(WINDOW_MASKER_FLAG, diskFile('mg1655_u9.obinary', 'WM'));
      await draft.idle();
      expectReady(draft);
      await submitAndWait(draft, coordinator);
      expect(ctx.runCalls[0]!.argv).toEqual(expect.arrayContaining(['-window_masker_db', 'mg1655_u9.obinary', flag]));
      expect(ctx.runCalls[0]!.argv).not.toContain(WINDOW_MASKER_TAXID_FLAG);
    },
  );

  it('lets engine validation refusal take precedence over missing counts when -window_masker_taxid conflicts with -no_taxid_expansion (WW4)', async () => {
    const { draft, engine } = setup();
    // Simulate a real-engine incompatibility refusal from validate().
    const origValidate = engine.validate.bind(engine);
    engine.validate = async (argv) => {
      if (argv.includes(WINDOW_MASKER_TAXID_FLAG) && argv.includes(NO_TAXID_EXPANSION_FLAG)) {
        return {
          ok: false,
          message: 'Error: Argument "window_masker_taxid". Incompatible with argument:  \'no_taxid_expansion\'',
        };
      }
      return origValidate(argv);
    };
    pasteQuery(draft);
    await pickNucDb(draft);
    draft.setField(WINDOW_MASKER_TAXID_FLAG, '9606');
    draft.setDatabaseFilter(NO_TAXID_EXPANSION_FLAG, true);
    await draft.idle();
    const validation = draft.state.get().validation;
    expect(validation.state).toBe('invalid');
    if (validation.state === 'invalid') {
      expect(validation.message).toContain("Incompatible with argument:  'no_taxid_expansion'");
    }
    // readiness() does not hijack the engine refusal with "Download the counts for 562."
    expect(draft.readiness()).toBeUndefined();
    const submitted = await draft.submit();
    expect(submitted.ok).toBe(false);
    if (!submitted.ok) {
      expect(submitted.message).toContain("Incompatible with argument:  'no_taxid_expansion'");
    }
    expect(draft.state.get().message?.text).toContain("Incompatible with argument:  'no_taxid_expansion'");
  });

  it('names every list file as the file is called, also with a space at its start or end, in the argv and in the run directory (S4-3)', async () => {
    const names = new Map<string, string>([
      ['-seqidlist', 'seq.txt '],
      ['-negative_seqidlist', ' neg seq.txt'],
      ['-taxidlist', ' tax.txt '],
      ['-negative_taxidlist', 'neg_tax.txt '],
      ['-gilist', ' gi.txt'],
      ['-negative_gilist', 'neg_gi.txt '],
      ['-ipglist', ' ipg.txt'],
      ['-negative_ipglist', 'neg_ipg.txt '],
    ]);
    const { draft, runCalls, coordinator } = setup();
    draft.setProgram('blastp');
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([fileWithRelPath('protdb/p.pin', 'pin'), fileWithRelPath('protdb/p.phr', 'phr'), fileWithRelPath('protdb/p.psq', 'psq')]);
    for (const [flag, name] of names) draft.setDatabaseFilterFile(flag, diskFile(name, `${name}\n`));
    await draft.idle();
    for (const [flag, name] of names) expect(draft.parameters(), flag).toContainEqual([flag, name]);
    draft.setPaste('query', '>q1\nMKVLAAGIVGLLLAQPSWA\n');
    await submitAndWait(draft, coordinator);
    const request = runCalls[0]!;
    for (const [flag, name] of names) {
      const at = request.argv.indexOf(flag);
      expect(request.argv[at + 1], flag).toBe(name);
      expect(request.files?.map((f) => f.name), flag).toContain(name);
    }
  });

  it('pins explicit argv order of all database filter text, boolean, and list-file flags in parameters() (WW4)', async () => {
    const { draft } = setup();
    draft.setProgram('blastp');
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([fileWithRelPath('protdb/p.pin', 'pin')]);
    for (const [flag, val] of [
      ['-taxids', '9606'],
      ['-negative_taxids', '10090'],
      [NO_TAXID_EXPANSION_FLAG, true],
    ] as const) {
      draft.setDatabaseFilter(flag, val);
    }
    draft.setDatabaseMask('soft', '21');
    for (const [flag, name] of [
      ['-negative_ipglist', 'neg_ipg.txt'],
      ['-ipglist', 'ipg.txt'],
      ['-negative_gilist', 'neg_gi.txt'],
      ['-gilist', 'gi.txt'],
      ['-negative_taxidlist', 'neg_tax.txt'],
      ['-taxidlist', 'tax.txt'],
      ['-negative_seqidlist', 'neg_seq.txt'],
      ['-seqidlist', 'seq.txt'],
    ] as const) {
      draft.setDatabaseFilterFile(flag, diskFile(name, `${name}\n`));
    }
    await draft.idle();

    expect(draft.parameters()).toEqual([
      ['-taxids', '9606'],
      ['-negative_taxids', '10090'],
      ['-db_soft_mask', '21'],
      ['-no_taxid_expansion', true],
      ['-seqidlist', 'seq.txt'],
      ['-negative_seqidlist', 'neg_seq.txt'],
      ['-taxidlist', 'tax.txt'],
      ['-negative_taxidlist', 'neg_tax.txt'],
      ['-gilist', 'gi.txt'],
      ['-negative_gilist', 'neg_gi.txt'],
      ['-ipglist', 'ipg.txt'],
      ['-negative_ipglist', 'neg_ipg.txt'],
    ]);
  });

  // Line WW, WW4d: a database whose path holds a space is written as the command line reads it ("my dbs/ndb", what
  // NCBI BLAST+ 2.17.0 and native LOSAT search; unquoted they look for "my"), and found by its real name everywhere else.
  it('searches a picked folder with a space as -db "my dbs/ndb", mounts and records it by its real name, and shows a command that pastes (line WW, WW4d)', async () => {
    const memory = memoryStore();
    const { draft, coordinator, results, runCalls } = setup(memory);
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([
      fileWithRelPath('my dbs/ndb.nin', 'nin'),
      fileWithRelPath('my dbs/ndb.nhr', 'nhr'),
      fileWithRelPath('my dbs/ndb.nsq', 'nsq'),
      fileWithRelPath('my dbs/taxdb.bti', 'bti'),
    ]);
    await draft.idle();
    expect(draft.state.get().database.selected).toBe('my dbs/ndb');
    expect(draft.state.get().validation.state).toBe('ok');
    expectReady(draft);
    expect(memory.data.subject).toEqual({ name: 'my dbs/ndb', folder: 'my dbs' });

    const runId = await submitAndWait(draft, coordinator);
    const req = runCalls[0]!;
    expect(req.argv.slice(3, 5)).toEqual(['-db', '"my dbs/ndb"']);
    expect(mountedNames(req)).toEqual(['my dbs/ndb.nhr', 'my dbs/ndb.nin', 'my dbs/ndb.nsq', 'my dbs/taxdb.bti']);
    expect(req.blastdb).toBe('my dbs');
    const run = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!;
    expect(run.status).toBe('completed');
    const snapshot = run.snapshot.kind === 'tool' ? undefined : run.snapshot;
    expect(snapshot?.database?.name).toBe('my dbs/ndb');
    expect(snapshot?.database?.blastdbEnv).toBe('my dbs');
    // Run details and the outputs' command: the CLI command that works when pasted.
    const argv = userArgv(snapshot!);
    expect(toShellCommand(argv, 0)).toContain(`-db '"my dbs/ndb"'`);
    expect(commandWords(argv, 6, { blastdb: 'my dbs' }).slice(0, 7)).toEqual(['BLASTDB=my dbs', 'losat', 'blastn', '-query', argv[2], '-db', '"my dbs/ndb"']);
    expect(outfmtOption([...argv, '-outfmt', '7'])).toEqual({ at: argv.length, words: 2, value: '7' });
    expect(approvedDifference('tblastn', ['tblastn', '-query', 'q.fa', '-db', '"my dbs/ndb"', '-db_gencode', '4'])).toBeUndefined();
    await results.open(runId);
    expect(results.state.get().phase).toBe('ready');
  });

  it('searches a repeats database with a space as -filtering_db "rep dbs/repeats" and keeps its real name (line WW, WW4d)', async () => {
    const { draft, coordinator, runCalls } = setup();
    pasteQuery(draft);
    pasteSubject(draft);
    draft.setFilteringDbEnabled(true);
    await draft.setFilteringDbFiles([
      fileWithRelPath('rep dbs/repeats.nin', 'nin'),
      fileWithRelPath('rep dbs/repeats.nhr', 'nhr'),
      fileWithRelPath('rep dbs/repeats.nsq', 'nsq'),
    ]);
    await draft.idle();
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe('rep dbs/repeats');
    expect(draft.parameters()).toEqual([[FILTERING_DB_FLAG, '"rep dbs/repeats"']]);
    expectReady(draft);

    const runId = await submitAndWait(draft, coordinator);
    const req = runCalls[0]!;
    expect(req.argv.slice(-2)).toEqual([FILTERING_DB_FLAG, '"rep dbs/repeats"']);
    expect(mountedNames(req)).toEqual(['rep dbs/repeats.nhr', 'rep dbs/repeats.nin', 'rep dbs/repeats.nsq']);
    const run = coordinator.state.get().runs.find((r) => r.snapshot.runId === runId)!;
    expect(run.snapshot.kind !== 'tool' && run.snapshot.filteringDb?.name).toBe('rep dbs/repeats');
  });

  it('refuses a database named with a double quote, picked or handed over, for -db and -filtering_db, with the reason (line WW, WW4d)', async () => {
    const reason = 'a double quote there starts or ends a name';
    const { draft, runCalls } = setup();
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([fileWithRelPath('q"d/ndb.nin', 'nin'), fileWithRelPath('q"d/ndb.nsq', 'nsq')]);
    await draft.idle();
    const refused = `A database named "q"d/ndb" cannot be in -db: ${reason}.`;
    expect(draft.state.get().database.selected).toBe('q"d/ndb');
    expect(draft.readiness()).toBe(refused);
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused });
    expect(await draft.submit()).toEqual({ ok: false, message: refused });

    // A made database handed over ("Use as Database"): its run's folder and the -out name.
    const names = ['nin', 'nhr', 'nsq'].map((ext) => `run3/q"new.${ext}`);
    await draft.setSubjectDatabaseFiles(names.map((name) => diskFile(name.slice(5), name)), names, { madeBy: 3 });
    await draft.idle();
    expect(draft.readiness()).toBe(`A database named "run3/q"new" cannot be in -db: ${reason}.`);

    // The repeats database: the option stays on without a database, and Run LOSAT says why.
    pasteSubject(draft);
    draft.setSubjectSource('fasta');
    draft.setFilteringDbEnabled(true);
    await draft.setFilteringDbFiles([fileWithRelPath('q"r/rep.nin', 'nin'), fileWithRelPath('q"r/rep.nsq', 'nsq')]);
    await draft.idle();
    expect(draft.state.get().filteringDb.selected).toBe('q"r/rep');
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe(true);
    expect(draft.parameters()).toEqual([]);
    const refusedRepeats = `A database named "q"r/rep" cannot be in -filtering_db: ${reason}.`;
    expect(draft.readiness()).toBe(refusedRepeats);
    // The check says it too, as it says -db's (line WW, WW4d R1, review finding 1).
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refusedRepeats });
    expect(await draft.submit()).toEqual({ ok: false, message: refusedRepeats });
    draft.selectFilteringDb('q"r/rep');
    expect(draft.state.get().values.blastn[FILTERING_DB_FLAG]).toBe(true);
    expect(runCalls).toHaveLength(0);
  });

  // Line WW, WW4d R2 (review L1): words that print help or the version read no database, so a database name that its
  // list cannot carry refuses nothing, as in the tool tabs and on the command line (NCBI BLAST+ 2.17.0 prints its help
  // for `blastn -db 'q"d/ndb' -help`). The argv that the check asks about leaves the refused name out; the run prints.
  it('runs help or the version with a refused -db or Repeats database, as the command line prints them (line WW, WW4d R2)', async () => {
    const reason = 'a double quote there starts or ends a name';
    const { draft, coordinator, runCalls, engine } = setup();
    const asked: (readonly string[])[] = [];
    const start = engine.start.bind(engine);
    engine.start = async (argv: readonly string[] = []) => {
      asked.push(argv);
      const started = await start(argv);
      return started.ok && argv.includes('-help') ? { ok: true, start: { ...started.start, prints: 'help' } } : started;
    };
    // The engine's check of an argv that prints help, as the real engine answers it (the fake knows no -help of a search).
    const validate = engine.validate.bind(engine);
    engine.validate = async (argv: readonly string[]) => (argv.includes('-help') ? { ok: true, dataLoaders: false, parseDeflines: false } : validate(argv));
    pasteQuery(draft);
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([fileWithRelPath('q"d/ndb.nin', 'nin'), fileWithRelPath('q"d/ndb.nsq', 'nsq')]);
    await draft.idle();
    const refused = `A database named "q"d/ndb" cannot be in -db: ${reason}.`;
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused });
    draft.setExtra('-help');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.printsKind()).toBe('help');
    expect(draft.readiness()).toBeUndefined();
    expect(asked.every((argv) => !argv.join(' ').includes('q"'))).toBe(true);
    const first = await draft.submit();
    expect(first).toMatchObject({ ok: true });
    await runEnd(coordinator, (first as { runIds: readonly string[] }).runIds[0]!);
    expect(runCalls[0]!.argv).toContain('-help');
    expect(runCalls[0]!.argv.join(' ')).not.toContain('q"');
    // Without the words, the search reads the database again: refused.
    draft.setExtra('');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused });
    expect(await draft.submit()).toEqual({ ok: false, message: refused });

    // The Repeats database (-filtering_db).
    draft.setSubjectSource('fasta');
    pasteSubject(draft);
    draft.setFilteringDbEnabled(true);
    await draft.setFilteringDbFiles([fileWithRelPath('q"r/rep.nin', 'nin'), fileWithRelPath('q"r/rep.nsq', 'nsq')]);
    await draft.idle();
    const refusedRepeats = `A database named "q"r/rep" cannot be in -filtering_db: ${reason}.`;
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refusedRepeats });
    draft.setExtra('-help');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect(draft.readiness()).toBeUndefined();
    const second = await draft.submit();
    expect(second).toMatchObject({ ok: true });
    await runEnd(coordinator, (second as { runIds: readonly string[] }).runIds[0]!);
    expect(runCalls[1]!.argv).toContain('-help');
    expect(runCalls[1]!.argv.join(' ')).not.toContain('q"');
  });

  it('counts and runs one version print with a refused -db and two queries Separate, and the line says it (line WQA, D33 with WW4d)', async () => {
    const reason = 'a double quote there starts or ends a name';
    const { draft, coordinator, runCalls, engine } = setup();
    const asked: (readonly string[])[] = [];
    const start = engine.start.bind(engine);
    engine.start = async (argv: readonly string[] = []) => {
      asked.push(argv);
      const started = await start(argv);
      return started.ok && argv.includes('-version') ? { ok: true, start: { ...started.start, prints: 'version' } } : started;
    };
    // The engine's check of an argv that prints the version, as the real engine answers it (the fake knows no -version of a search).
    const validate = engine.validate.bind(engine);
    engine.validate = async (argv: readonly string[]) =>
      argv.includes('-version') ? { ok: true, dataLoaders: false, parseDeflines: false } : validate(argv);
    const fasta = (name: string, text: string) => new File([text], name, { type: 'text/plain' });
    draft.addFiles('query', [fasta('a.fa', '>a\nACGTACGTACGTACGT\n'), fasta('b.fa', '>b\nACGTACGTACGTACGT\n')]);
    draft.setMode('query', 'separate');
    draft.setSubjectSource('database');
    await draft.setSubjectDatabaseFiles([fileWithRelPath('q"d/ndb.nin', 'nin'), fileWithRelPath('q"d/ndb.nsq', 'nsq')]);
    await draft.idle();
    const refused = `A database named "q"d/ndb" cannot be in -db: ${reason}.`;
    // The start answers for the argv with the refused name left out: a search of each query, refused by the check.
    expect(draft.state.get().validation).toEqual({ state: 'invalid', message: refused });
    expect([draft.runCount(), draft.shownPrintsKind()]).toEqual([2, null]);
    draft.setExtra('-version');
    await draft.idle();
    expect(draft.state.get().validation).toEqual({ state: 'ok' });
    expect([draft.runCount(), draft.shownPrintsKind(), draft.printsKind()]).toEqual([1, 'version', 'version']);
    expect(asked.every((argv) => !argv.join(' ').includes('q"'))).toBe(true);
    const submitted = await draft.submit();
    expect(submitted).toMatchObject({ ok: true });
    expect((submitted as { runIds: readonly string[] }).runIds).toHaveLength(1);
    await runEnd(coordinator, (submitted as { runIds: readonly string[] }).runIds[0]!);
    expect(runCalls).toHaveLength(1);
    expect(runCalls[0]!.argv).toContain('-version');
    expect(runCalls[0]!.argv.join(' ')).not.toContain('q"');
  });
});
