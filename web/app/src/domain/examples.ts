// Example sets (line WF-2, docs/web/fetch_design.md §3, §9): for each mode, public subject sets
// that the user asks for ("Example"), and a query that is part of the table. The first set of each
// mode, the small example, is part of the site (kind 'bundled', domain/small-examples.ts): it needs
// no download. The others are downloaded (kind 'download'): one click sends one request, for the
// file's URL, to the host that the in-place sentence names; nothing of the user's is sent
// (web/AGENTS.md rule 4). Their files change with the sources' releases, so the table holds no hash:
// the saved copy records what came (ports/example.ts). The queries tell one story: Bacillus subtilis
// 168 against RefSeq and Escherichia coli K-12 (fetched once from NCBI and UniProt on 2026-11-03; the
// recA CDS translates to P16971).
import type { ProgramId, SequenceKind } from 'losat/domain';
import { programById, sequenceKind } from './programs';

/** The sets that are downloaded when the user asks. */
export type DownloadId = 'refseq-16s-bacteria' | 'refseq-its-fungi' | 'uniprot-ecoli-k12' | 'pdbaa' | 'ecoli-k12-genome';
/** The sets that are part of the site: the small example of each mode. */
export type BundledId = 'small-16s' | 'small-proteins' | 'small-reca-regions';
export type ExampleId = DownloadId | BundledId;

/** Web Lock name prefix for the saved copies of the sets; shared by every release. */
export const EXAMPLE_LOCK_PREFIX = 'losat-web:example:';

/** The Web Lock name of a set's saved copy: its saves and removals hold it (infra/data/example-store.ts). */
export function exampleLockName(id: DownloadId): string {
  return EXAMPLE_LOCK_PREFIX + id;
}

/**
 * The Web Lock that a Delete of a set's saved copy holds beside the set's lock, from the moment it holds the copy to the
 * removal's end: the other tabs wait for it (infra/browser/example-deletions.ts `settled`), as for the counts
 * (domain/counts.ts countsRemovalLockName), and their wait holds no lock that a save asks for.
 */
export function exampleRemovalLockName(id: DownloadId): string {
  return `${exampleLockName(id)}:removal`;
}

interface ExampleCommon {
  /** The words of the set's button. */
  readonly label: string;
  /** The modes that the set serves, in the order of the mode tabs. */
  readonly programs: readonly ProgramId[];
  /** The name of the subject source (of a set downloaded, the file's name without ".gz"). */
  readonly fileName: string;
  /** Where the set comes from, for the help, with its terms if no other source shares them. */
  readonly provenance: string;
  /** The terms of a source that several sets come from: the help says them once (exampleTerms). */
  readonly terms?: string;
  /** The query of each kind that the set's modes search with, as FASTA. */
  readonly queries: Readonly<Partial<Record<SequenceKind, string>>>;
}

/** A set whose subjects are a public file (gzip), downloaded only when the user asks. */
export interface DownloadExample extends ExampleCommon {
  readonly kind: 'download';
  readonly id: DownloadId;
  readonly url: string;
  /** Bytes downloaded, as measured on 2026-11-03, for the in-place sentence (a release may change it). */
  readonly downloadBytes: number;
}

/** A set whose subjects are part of the site: SMALL_EXAMPLES (domain/small-examples.ts) holds them, by the set's id. */
export interface BundledExample extends ExampleCommon {
  readonly kind: 'bundled';
  readonly id: BundledId;
  /** The number of its subject sequences, for the in-place sentence. */
  readonly sequences: number;
}

export type ExampleSet = DownloadExample | BundledExample;

/** Bytes that one Example keeps at most once decompressed (pdbaa, the largest, is 101 MB). */
export const EXAMPLE_BYTE_LIMIT = 256 * 1024 * 1024;

const BSU_16S = [
  '>NR_102783.2 Bacillus subtilis subsp. subtilis strain 168 16S ribosomal RNA, complete sequence',
  'TTATCGGAGAGTTTGATCCTGGCTCAGGACGAACGCTGGCGGCGTGCCTAATACATGCAAGTCGAGCGGA',
  'CAGATGGGAGCTTGCTCCCTGATGTTAGCGGCGGACGGGTGAGTAACACGTGGGTAACCTGCCTGTAAGA',
  'CTGGGATAACTCCGGGAAACCGGGGCTAATACCGGATGGTTGTTTGAACCGCATGGTTCAAACATAAAAG',
  'GTGGCTTCGGCTACCACTTACAGATGGACCCGCGGCGCATTAGCTAGTTGGTGAGGTAACGGCTCACCAA',
  'GGCGACGATGCGTAGCCGACCTGAGAGGGTGATCGGCCACACTGGGACTGAGACACGGCCCAGACTCCTA',
  'CGGGAGGCAGCAGTAGGGAATCTTCCGCAATGGACGAAAGTCTGACGGAGCAACGCCGCGTGAGTGATGA',
  'AGGTTTTCGGATCGTAAAGCTCTGTTGTTAGGGAAGAACAAGTGCCGTTCGAATAGGGCGGTACCTTGAC',
  'GGTACCTAACCAGAAAGCCACGGCTAACTACGTGCCAGCAGCCGCGGTAATACGTAGGTGGCAAGCGTTG',
  'TCCGGAATTATTGGGCGTAAAGGGCTCGCAGGCGGTTTCTTAAGTCTGATGTGAAAGCCCCCGGCTCAAC',
  'CGGGGAGGGTCATTGGAAACTGGGGAACTTGAGTGCAGAAGAGGAGAGTGGAATTCCACGTGTAGCGGTG',
  'AAATGCGTAGAGATGTGGAGGAACACCAGTGGCGAAGGCGACTCTCTGGTCTGTAACTGACGCTGAGGAG',
  'CGAAAGCGTGGGGAGCGAACAGGATTAGATACCCTGGTAGTCCACGCCGTAAACGATGAGTGCTAAGTGT',
  'TAGGGGGTTTCCGCCCCTTAGTGCTGCAGCTAACGCATTAAGCACTCCGCCTGGGGAGTACGGTCGCAAG',
  'ACTGAAACTCAAAGGAATTGACGGGGGCCCGCACAAGCGGTGGAGCATGTGGTTTAATTCGAAGCAACGC',
  'GAAGAACCTTACCAGGTCTTGACATCCTCTGACAATCCTAGAGATAGGACGTCCCCTTCGGGGGCAGAGT',
  'GACAGGTGGTGCATGGTTGTCGTCAGCTCGTGTCGTGAGATGTTGGGTTAAGTCCCGCAACGAGCGCAAC',
  'CCTTGATCTTAGTTGCCAGCATTCAGTTGGGCACTCTAAGGTGACTGCCGGTGACAAACCGGAGGAAGGT',
  'GGGGATGACGTCAAATCATCATGCCCCTTATGACCTGGGCTACACACGTGCTACAATGGACAGAACAAAG',
  'GGCAGCGAAACCGCGAGGTTAAGCCAATCCCACAAATCTGTTCTCAGTTCGGATCGCAGTCTGCAACTCG',
  'ACTGCGTGAAGCTGGAATCGCTAGTAATCGCGGATCAGCATGCCGCGGTGAATACGTTCCCGGGCCTTGT',
  'ACACACCGCCCGTCACACCACGAGAGTTTGTAACACCCGAAGTCGGTGAGGTAACCTTTTAGGAGCCAGC',
  'CGCCGAAGGTGGGACAGATGATTGGGGTGAAGTCGTAACAAGGTAGCCGTATCGGAAGGTGCGGCTGGAT',
  'CACCTCCTTT',
].join('\n') + '\n';

const SCE_ITS = [
  '>NR_111007.1 Saccharomyces cerevisiae CBS 1171 ITS region; from TYPE material',
  'AAAGAAATTTAATAATTTTGAAAATGGATTTTTTTGTTTTGGCAAGAGCATGAGAGCTTTTACTGGGCAA',
  'GAAGACAAGAGATGGAGAGTCCAGCCGGGCCTGCGCTTAAGTGCGCGGTCTTGCTAGGCTTGTAAGTTTC',
  'TTTCTTGCTATTCCAAACGGTGAGAGATTTCTGTGCTTTTGTTATAGGACAATTAAAACCGTTTCAATAC',
  'AACACACTGTGGAGTTTTCATATCTTTGCAACTTTTTCTTTGGGCATTCGAGCAATCGGGGCCCAGAGGT',
  'AACAAACACAAACAATTTTATCTATTCATTAAATTTTTGTCAAAAACAAGAATTTTCGTAACTGGAAATT',
  'TTAAAAATATTAAAAACTTTCAACAACGGATCTCTTGGTTCTCGCATCGATGAAGAACGCAGCGAAATGC',
  'GATACGTAATGTGAATTGCAGAATTCCGTGAATCATCGAATCTTTGAACGCACATTGCCCCCTTGGTATT',
  'CCAGGGGGCATGCCTGTTTGAGCGTCATTTCCTTCTCAAACATTCTGTTTGGTAGTGAGTGATACTCTTT',
  'GGAGTTAACTTGAAATTGCTGGCCTTTTCATTGGATGTTTTTTTTCCAAAGAGAGGTTTCTCTGCGTGCT',
  'TGAGGTATAATGCAAGTACGGTCGTTTTAGGTTTTACCAACTGCGGCTAATCTTTTTTATACTGAGCGTA',
  'TTGGAACGTTATCGATAAGAAGAGAGCGTCTAGGCAACAATGTTCTTAAAGT',
].join('\n') + '\n';

const BSU_RECA_PROTEIN = [
  '>sp|P16971|RECA_BACSU Protein RecA OS=Bacillus subtilis (strain 168) OX=224308 GN=recA PE=1 SV=2',
  'MSDRQAALDMALKQIEKQFGKGSIMKLGEKTDTRISTVPSGSLALDTALGIGGYPRGRII',
  'EVYGPESSGKTTVALHAIAEVQQQGGQAAFIDAEHALDPVYAQKLGVNIEELLLSQPDTG',
  'EQALEIAEALVRSGAVDIVVVDSVAALVPKAEIEGDMGDSHVGLQARLMSQALRKLSGAI',
  'NKSKTIAIFINQIREKVGVMFGNPETTPGGRALKFYSSVRLEVRRAEQLKQGNDVMGNKT',
  'KIKVVKNKVAPPFRTAEVDIMYGEGISKEGEIIDLGTELDIVQKSGSWYSYEEERLGQGR',
  'ENAKQFLKENKDIMLMIQEQIREHYGLDNNGVVQQQAEETQEELEFEE',
].join('\n') + '\n';

const BSU_RECA_CDS = [
  '>AL009126.3:1764645-1765691 Bacillus subtilis subsp. subtilis str. 168 genome assembly, chromosome: 1',
  'ATGAGTGATCGTCAGGCAGCCTTAGATATGGCTCTTAAACAAATAGAAAAACAGTTCGGCAAAGGTTCCA',
  'TTATGAAACTGGGAGAAAAGACAGATACAAGAATTTCTACTGTACCAAGCGGCTCCCTCGCTCTTGATAC',
  'AGCACTGGGAATTGGCGGATATCCTCGCGGACGGATTATTGAAGTATACGGTCCTGAAAGCTCAGGTAAA',
  'ACAACTGTGGCGCTTCATGCGATTGCTGAAGTTCAGCAGCAGGGCGGACAAGCCGCGTTTATCGATGCGG',
  'AGCATGCGTTAGATCCGGTATACGCGCAAAAGCTCGGTGTTAACATCGAAGAGCTTTTACTGTCTCAGCC',
  'TGACACAGGCGAGCAGGCGCTTGAAATTGCGGAAGCATTGGTTCGAAGCGGGGCAGTTGACATTGTCGTT',
  'GTCGACTCTGTAGCCGCTCTCGTTCCGAAAGCGGAAATTGAAGGCGACATGGGAGATTCGCATGTCGGTT',
  'TACAAGCACGCTTAATGTCTCAAGCGCTTCGTAAGCTTTCAGGGGCCATTAACAAATCGAAGACAATCGC',
  'GATTTTCATTAACCAAATTCGTGAAAAAGTCGGTGTTATGTTCGGGAACCCGGAAACAACACCTGGCGGC',
  'CGTGCGTTGAAATTCTATTCTTCCGTGCGTCTTGAAGTGCGCCGTGCTGAACAGCTGAAACAAGGCAACG',
  'ACGTAATGGGGAACAAAACGAAAATCAAAGTCGTGAAAAACAAGGTGGCTCCGCCGTTCCGTACAGCCGA',
  'GGTTGACATTATGTACGGAGAAGGCATTTCAAAAGAAGGCGAAATCATTGATCTAGGAACTGAACTTGAT',
  'ATCGTGCAAAAAAGCGGTTCATGGTACTCTTATGAAGAAGAGCGTCTTGGCCAAGGCCGTGAAAATGCAA',
  'AACAATTCCTGAAAGAAAATAAAGATATCATGCTGATGATCCAGGAGCAAATTCGCGAACATTACGGCTT',
  'GGATAATAACGGAGTAGTGCAGCAGCAAGCTGAAGAGACACAAGAAGAACTCGAATTTGAAGAATAA',
].join('\n') + '\n';

/** Where each example query comes from, as the help says it (UniProt's CC BY 4.0 asks for the credit). */
const QUERY_SOURCES: ReadonlyMap<string, string> = new Map([
  [BSU_16S, 'RefSeq NR_102783.2 (NCBI)'],
  [SCE_ITS, 'RefSeq NR_111007.1 (NCBI)'],
  [BSU_RECA_PROTEIN, 'UniProtKB P16971 (UniProt, CC BY 4.0)'],
  [BSU_RECA_CDS, 'AL009126.3:1764645-1765691 (ENA)'],
]);

const NCBI_FTP = 'https://ftp.ncbi.nlm.nih.gov';
const REFSEQ_TERMS = 'NCBI places no restrictions on the use of RefSeq (ncbi.nlm.nih.gov/home/about/policies).';

/** The words of the button of each mode's set that is part of the site. */
const SMALL_EXAMPLE = 'Small example';

/** The sets, in the order of their buttons within a mode. */
export const EXAMPLE_SETS: readonly ExampleSet[] = Object.freeze([
  {
    kind: 'bundled',
    id: 'small-16s',
    label: SMALL_EXAMPLE,
    programs: ['blastn'],
    fileName: '16S_rRNA.fasta',
    sequences: 6,
    provenance:
      'RefSeq 16S rRNA (NCBI) of Bacillus licheniformis (NR_118996.1), Staphylococcus aureus (NR_118997.2), ' +
      'Streptococcus pneumoniae (NR_028665.1), Clostridium botulinum (NR_036786.1), Escherichia coli (NR_024570.1) and ' +
      'Blastopirellula marina (NR_029226.2).',
    terms: REFSEQ_TERMS,
    queries: { nucleotide: BSU_16S },
  },
  {
    kind: 'bundled',
    id: 'small-proteins',
    label: SMALL_EXAMPLE,
    programs: ['blastp', 'blastx', 'psiblast'],
    fileName: 'recA_proteins.fasta',
    sequences: 7,
    provenance:
      'UniProtKB/Swiss-Prot entries of RecA (P68844, P0A7G6, P74737), RadA (O74036), RAD51 (P94102), DMC1 (Q14565) and ' +
      'lysozyme C (P61626), UniProt, CC BY 4.0.',
    queries: { protein: BSU_RECA_PROTEIN, nucleotide: BSU_RECA_CDS },
  },
  {
    kind: 'bundled',
    id: 'small-reca-regions',
    label: SMALL_EXAMPLE,
    programs: ['tblastn', 'tblastx'],
    fileName: 'recA_regions.fasta',
    sequences: 4,
    provenance:
      'The recA gene with about 500 nt on each side from the RefSeq genomes (NCBI) of Staphylococcus aureus (NC_007795.1), ' +
      'Escherichia coli K-12 (NC_000913.3) and Synechocystis sp. PCC 6803 (NC_000911.1), and the thyA gene of E. coli K-12.',
    terms: REFSEQ_TERMS,
    queries: { protein: BSU_RECA_PROTEIN, nucleotide: BSU_RECA_CDS },
  },
  {
    kind: 'download',
    id: 'refseq-16s-bacteria',
    label: '16S rRNA (bacteria)',
    programs: ['blastn'],
    url: `${NCBI_FTP}/refseq/TargetedLoci/Bacteria/bacteria.16SrRNA.fna.gz`,
    fileName: 'bacteria.16SrRNA.fna',
    downloadBytes: 8_038_469,
    provenance: 'RefSeq Targeted Loci, bacterial 16S rRNA (NCBI).',
    terms: REFSEQ_TERMS,
    queries: { nucleotide: BSU_16S },
  },
  {
    kind: 'download',
    id: 'refseq-its-fungi',
    label: 'ITS (fungi)',
    programs: ['blastn'],
    url: `${NCBI_FTP}/refseq/TargetedLoci/Fungi/fungi.ITS.fna.gz`,
    fileName: 'fungi.ITS.fna',
    downloadBytes: 2_956_620,
    provenance: 'RefSeq Targeted Loci, fungal ITS (NCBI).',
    terms: REFSEQ_TERMS,
    queries: { nucleotide: SCE_ITS },
  },
  {
    kind: 'download',
    id: 'uniprot-ecoli-k12',
    label: 'E. coli K-12 proteins (UniProt reviewed)',
    programs: ['blastp', 'blastx', 'psiblast'],
    url: 'https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:83333&format=fasta&compressed=true',
    fileName: 'uniprot_reviewed_ecoli_k12.fasta',
    downloadBytes: 981_194,
    provenance: 'UniProtKB/Swiss-Prot entries of Escherichia coli K-12 (taxon 83333), UniProt, CC BY 4.0.',
    queries: { protein: BSU_RECA_PROTEIN, nucleotide: BSU_RECA_CDS },
  },
  {
    kind: 'download',
    id: 'pdbaa',
    label: 'PDB proteins (pdbaa)',
    programs: ['blastp', 'blastx', 'psiblast'],
    url: `${NCBI_FTP}/blast/db/FASTA/pdbaa.gz`,
    fileName: 'pdbaa',
    downloadBytes: 36_755_745,
    provenance: 'Protein chains of the Protein Data Bank, as NCBI BLAST\'s pdbaa (NCBI). PDB data are CC0.',
    queries: { protein: BSU_RECA_PROTEIN, nucleotide: BSU_RECA_CDS },
  },
  {
    kind: 'download',
    id: 'ecoli-k12-genome',
    label: 'E. coli K-12 genome',
    programs: ['tblastn', 'tblastx'],
    url: `${NCBI_FTP}/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz`,
    fileName: 'GCF_000005845.2_ASM584v2_genomic.fna',
    downloadBytes: 1_379_902,
    provenance: 'Escherichia coli K-12 MG1655, RefSeq assembly GCF_000005845.2 (NCBI).',
    terms: REFSEQ_TERMS,
    queries: { protein: BSU_RECA_PROTEIN, nucleotide: BSU_RECA_CDS },
  },
] satisfies ExampleSet[]);

export function exampleById(id: DownloadId): DownloadExample;
export function exampleById(id: BundledId): BundledExample;
export function exampleById(id: ExampleId): ExampleSet;
export function exampleById(id: ExampleId): ExampleSet {
  const set = EXAMPLE_SETS.find((candidate) => candidate.id === id);
  if (set === undefined) throw new Error(`unknown example ${id}`);
  return set;
}

/** The sets of a mode. */
export function examplesFor(program: ProgramId): readonly ExampleSet[] {
  return EXAMPLE_SETS.filter((set) => set.programs.includes(program));
}

/** The query of a set for a mode: the FASTA of the mode's query kind. */
export function exampleQuery(set: ExampleSet, program: ProgramId): string {
  const query = set.queries[sequenceKind(programById(program), 'query')];
  if (query === undefined) throw new Error(`example ${set.id} has no query for ${program}`);
  return query;
}

/** Where the queries of a mode's sets come from, once each, in the order of the sets. */
export function exampleQuerySources(program: ProgramId): readonly string[] {
  const sources = examplesFor(program).map((set) => {
    const source = QUERY_SOURCES.get(exampleQuery(set, program));
    if (source === undefined) throw new Error(`example ${set.id} has a query of no source for ${program}`);
    return source;
  });
  return [...new Set(sources)];
}

/** The terms of the sources that a mode's sets share, once each. */
export function exampleTerms(program: ProgramId): readonly string[] {
  return [...new Set(examplesFor(program).flatMap((set) => set.terms ?? []))];
}

/** The host that a set is downloaded from, as the in-place sentence names it. */
export function exampleHost(set: DownloadExample): string {
  return new URL(set.url).host;
}

/** A set's name in a sentence, as "Example 16S rRNA (bacteria)" or "Small example", whose label is a name by itself. */
export function exampleName(set: ExampleSet): string {
  return set.kind === 'bundled' ? set.label : `Example ${set.label}`;
}
