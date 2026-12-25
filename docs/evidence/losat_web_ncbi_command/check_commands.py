#!/usr/bin/env python3
"""Runs the two commands that Run details of LOSAT Web show for a search, LOSAT's and NCBI BLAST+'s.

The commands are those of the fixed searches of web/app/tests/unit/ncbi-command.test.ts, which writes them as the page does
(`commandWords` and `ncbiCommandWords`, web/app/src/domain/argv.ts). Each command runs with `bash -c` in a folder of its own
that holds the small files named in FILES as the user has them (a `.gz` one compressed); in each folder, each file that its
command reads under a name of its own (`named`, `renamedInputs` of argv.ts) is then made under that name as the page says it:
decompressed (for BLAST+'s command), or copied. Each folder gets the files of both commands, in the order of the line that
says to make them, as a user who makes them in one folder has them. The subject of two files of one name is copied from its own file (SUBJECTS):
the folder's file of that name is the query.

1. Options: every option that the engine describes to the page (web/app/src/infra/fake/describe.json, the engine's answer) is
   in `<program> -xmlhelp` of NCBI BLAST+ 2.17.0, so that no option of the page has to be left out of its command.
2. Commands: for each search, NCBI BLAST+ accepts the command of the run's own output (exit status 0) and writes the same
   files, the first file of an -outfmt 13 or 14 (`<-out>_1.json` or `.xml`) included, neither command writes a file that it
   reads, and its -outfmt 6 lines equal LOSAT's byte for byte (those of an own -outfmt 6 too).

Statuses: `same`; `accepted` (an own output that is not tabular: LOSAT writes its own name and version there); `approved
exception` (a local subject with a genetic code other than 1, AGENTS.md: the lines may differ); `refused` (the page shows no
NCBI command: BLAST+ must refuse the words and LOSAT must search); `UNEXPECTED` for everything else, with exit status 1.

Usage, from the repository root:
  (cd web/app && LOSAT_WEB_COMMANDS_OUT=<commands.json> npx vitest run tests/unit/ncbi-command.test.ts)
  python3 docs/evidence/losat_web_ncbi_command/check_commands.py --losat <native losat> --ncbi-bin <BLAST+ 2.17.0 bin> \\
      --commands <commands.json> --work <new folder> --out <results.tsv>
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import shlex
import shutil
import subprocess
import xml.etree.ElementTree as ElementTree
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[3]
TESTS = REPOSITORY / 'LOSAT' / 'tests'
DESCRIBE = REPOSITORY / 'web' / 'app' / 'src' / 'infra' / 'fake' / 'describe.json'

MADE = 'losat-run3-blastn-megablast-20261123T101530Z'
MULTI = ('fasta/outfmt0/multi_query.fasta', 'fasta/outfmt0/multi_subject.fasta')
MASKED = {'q.fa': 'fixtures/blastn_regression/inputs/wm_query.fa', 's.fa': 'fixtures/blastn_regression/inputs/s60k.fa'}
PROTEINS = {'q.faa': 'fasta/outfmt0/e2d_p_q.faa', 's.faa': 'fasta/outfmt0/e2d_p_s3.faa'}
TRANSLATED_SUBJECT = {'q.faa': 'fasta/outfmt0/e2d_t_pq.faa', 's.fa': 'fasta/outfmt0/e2d_t_ts.fa'}
TRANSLATED_QUERY = {'q.fa': 'fasta/outfmt0/twidth_s.fna', 's.faa': 'fasta/outfmt0/twidth_q.faa'}
BOTH_TRANSLATED = {'q.fa': 'fasta/outfmt0/e2d_x_q.fa', 's.fa': 'fasta/outfmt0/e2d_t_ts.fa'}
TAXONOMY = {
    'tfp.*': 'db_search/taxfilter/tfp.*',
    'taxonomy4blast.sqlite3': 'db_search/taxfilter/taxonomy4blast.sqlite3',
    'taxdb.bti': 'seqdb/taxdb/good/taxdb.bti',
    'taxdb.btd': 'seqdb/taxdb/good/taxdb.btd',
}

# The files of each case: the name in the command's folder, and the file under LOSAT/tests (`*`: all of a database).
FILES: dict[str, dict[str, str]] = {
    'blastn.default': {'my query.fa': MULTI[0], "it's.fa": MULTI[1]},
    'blastn.options': {f'{MADE}.query.fa': MULTI[0], f'{MADE}.subject.fa': MULTI[1]},
    'blastn.compressed': {'q.fa.gz': MULTI[0], 's.fa': MULTI[1]},
    'blastn.clash': {'x.fa.gz': MULTI[0], 'x.fa': MULTI[1]},
    'blastn.flag_value': {'x.fa.gz': MULTI[0], 'x.fa': MULTI[1]},
    'blastn.samename': {'x.fa': MULTI[0]},
    'blastn.results': {'results': MULTI[0], 's.fa': MULTI[1]},
    'blastn.results_gz': {'results.gz': MULTI[0], 's.fa': MULTI[1]},
    'blastn.flag_dot': {'x.fa.gz': MULTI[0], 'x.fa': MULTI[1]},
    'blastn.one_line': {'results.gz': MULTI[0], 'results': MULTI[1]},
    'blastn.report_name': {'results_1.json': MULTI[0], 's.fa': MULTI[1]},
    'blastn.flag_path': {'x.fa.gz': MULTI[0], 'x.fa': MULTI[1]},
    'blastn.report_zero': {'results_1.xml': MULTI[0], 's.fa': MULTI[1]},
    'blastn.sam': {'q.fa': MULTI[0], 's.fa': MULTI[1]},
    'blastn.window_masker_db': {**MASKED, 'my counts.obinary': 'winmask/counts/mg1655_u9.obinary'},
    'blastn.window_masker_taxid': {**MASKED, '562/wmasker.obinary': 'winmask/counts/mg1655_u9.obinary'},
    'blastp.default': PROTEINS,
    'blastp.options': PROTEINS,
    'blastp.taxids': {'q.faa': 'db_search/taxfilter/q.faa', **{f'protdb/{name}': file for name, file in TAXONOMY.items()}},
    'blastp.negative_taxidlist': {
        'q.faa': 'db_search/taxfilter/q.faa',
        'taxids.txt': 'db_search/taxfilter/tl_neg.txt',
        **{f'my dbs/{name}': file for name, file in TAXONOMY.items()},
    },
    'blastx.default': TRANSLATED_QUERY,
    'blastx.files': TRANSLATED_QUERY,
    'tblastn.default': TRANSLATED_SUBJECT,
    'tblastn.in_pssm': {'q.asn': 'fixtures/db_search/db.ps.asn.rnd.6.asn', 's.fa': 'fasta/outfmt0/e2d_t_ts.fa'},
    'tblastn.db_gencode4': TRANSLATED_SUBJECT,
    'tblastn.db_gencode32': TRANSLATED_SUBJECT,
    'tblastx.default': BOTH_TRANSLATED,
    'tblastx.db_gencode5': BOTH_TRANSLATED,
    'psiblast.in_msa': {'q.aln': 'fixtures/msa/ps6_b_db_0.aln', 'my dbs/paja.*': 'db_search/paja.*'},
}
# The subject of a case of two files of one name: the user's other file of the query's name, under LOSAT/tests.
SUBJECTS = {'blastn.samename': MULTI[1]}
APPROVED = {'tblastn.db_gencode4', 'tblastx.db_gencode5'}
COLUMNS = ['case', 'output', 'status', 'detail', 'losat_exit', 'ncbi_exit', 'lines', 'losat_sha256', 'ncbi_sha256', 'losat_command', 'ncbi_command']
TIMEOUT_S = 300


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def stage(case: str, folder: Path, named: list[dict]) -> None:
    """Puts the case's files in the folder as the user has them, then makes each file of `named` under its name, as the page says."""
    for name, file in FILES[case].items():
        sources = sorted(TESTS.glob(file))
        if not sources:
            raise SystemExit(f'{case}: no file {file}')
        for source in sources:
            target = folder / (name if len(sources) == 1 else str(Path(name).parent / source.name))
            target.parent.mkdir(parents=True, exist_ok=True)
            if name.endswith('.gz'):
                target.write_bytes(gzip.compress(source.read_bytes(), mtime=0))
            else:
                shutil.copyfile(source, target)
    for file in named:
        other = SUBJECTS.get(case) if file['role'] == 'subject' else None
        given = (TESTS / other if other is not None else folder / file['name']).read_bytes()
        (folder / file['to']).write_bytes(gzip.decompress(given) if file['decompress'] else given)


def contents(folder: Path) -> dict[str, str]:
    """The SHA-256 of each file in the folder, by its name there."""
    return {str(file.relative_to(folder)): sha256(file.read_bytes()) for file in folder.rglob('*') if file.is_file()}


def run(command: str, folder: Path, path: str) -> tuple[int, bytes, bytes, list[str]]:
    """The command's exit status, standard output, standard error and the files that it wrote: new ones, and those whose
    bytes it changed (a user's file of the name of a report, REV-NCBICMD3 N1)."""
    before = contents(folder)
    env = {'PATH': path, 'HOME': str(folder), 'LC_ALL': 'C', 'BLAST_USAGE_REPORT': 'false'}
    done = subprocess.run(['bash', '-c', command], cwd=folder, env=env, capture_output=True, timeout=TIMEOUT_S, check=False)
    made = sorted(name for name, digest in contents(folder).items() if before.get(name) != digest)
    return done.returncode, done.stdout, done.stderr, made


def last_line(text: bytes) -> str:
    lines = [line for line in text.decode('utf-8', 'replace').splitlines() if line.strip()]
    return lines[-1].strip() if lines else ''


def first_file(command: str) -> str | None:
    """The start of the name of the first file that an -outfmt 13 or 14 command writes (`<-out>_1.`); None for other outputs.
    The number is read as BLAST+ reads it: the first word of the value, `014` and `+14` as 14."""
    words = shlex.split(command)
    values = {word: words[i + 1] for i, word in enumerate(words[:-1]) if word in ('-outfmt', '-out')}
    values.update((word.split('=', 1)[0], word.split('=', 1)[1]) for word in words if word.startswith(('-outfmt=', '-out=')))
    head = values.get('-outfmt', '').strip().split(' ', 1)[0]
    number = int(head) if re.fullmatch(r'\+?[0-9]+', head) else None
    return f"{values['-out']}_1." if number in (13, 14) and '-out' in values else None


def line_files(named: dict[str, list[dict]]) -> list[dict]:
    """The files that the one line under both commands says to make, in its order: the decompressed ones, then the copies."""
    files = [file for file in named['ncbi'] if file['decompress']]
    for file in named['losat'] + named['ncbi']:
        if not file['decompress'] and file not in files:
            files.append(file)
    return files


def read_files(command: str) -> set[str]:
    """The files that a command reads as its inputs: the values of -query, -subject, -in_pssm and -in_msa."""
    words = shlex.split(command)
    return {words[i + 1] for i, word in enumerate(words[:-1]) if word in ('-query', '-subject', '-in_pssm', '-in_msa')}


def check(case: dict, output: str, work: Path, path: str) -> dict:
    commands = case[output]
    folders = {program: work / case['id'] / output / program for program in ('losat', 'ncbi', 'ncbi_as_given')}
    # Each folder holds every file of the line, as a user who makes them in one folder has them (REV-NCBICMD3 SF2).
    stage(case['id'], folders['losat'], line_files(commands['named']))
    stage(case['id'], folders['ncbi'], line_files(commands['named']))
    losat = run(commands['losat'], folders['losat'], path)
    ncbi = run(commands['ncbi'], folders['ncbi'], path)
    tabular = output == 'tabular' or '-outfmt \'6 ' in commands['ncbi']
    first = first_file(commands['ncbi'])
    wrote = first is None or any(name.startswith(first) for name in ncbi[3])
    # No command writes over a file that it reads (REV-NCBICMD3 N1: a query named as the first report of -outfmt 13).
    kept = not read_files(commands['losat']) & set(losat[3]) and not read_files(commands['ncbi']) & set(ncbi[3])
    accepted = losat[0] == 0 and ncbi[0] == 0 and losat[3] == ncbi[3] and wrote and kept
    same = losat[1] == ncbi[1]
    detail = f"files: {', '.join(ncbi[3])}" if ncbi[3] else ''
    if case['refused']:
        status = 'refused' if losat[0] == 0 and ncbi[0] != 0 else 'UNEXPECTED'
        detail = last_line(ncbi[2])
    elif not accepted or losat[2] != ncbi[2] and tabular:
        wrote_over = '' if kept else 'a command wrote over a file that it reads; '
        status, detail = 'UNEXPECTED', f'{wrote_over}LOSAT: {last_line(losat[2])} {losat[3]}; NCBI: {last_line(ncbi[2])} {ncbi[3]}'
    elif case['id'] in APPROVED:
        status, detail = 'approved exception', 'the same lines' if same else 'other lines' if tabular else 'accepted'
    elif tabular:
        status = 'same' if same and losat[1] else 'UNEXPECTED'
        detail = detail if losat[1] else 'no line to compare'
    else:
        status = 'accepted'
    if case['id'] == 'blastn.compressed':
        # What the page says of the file: BLAST+ does not read it as it is.
        stage(case['id'], folders['ncbi_as_given'], [])
        given = run(commands['losat'].replace('losat ', '', 1), folders['ncbi_as_given'], path)
        detail = f'the compressed file as given: NCBI exit status {given[0]}'
        if given[0] == 0 and given[1] == ncbi[1]:
            status = 'UNEXPECTED'
    return {
        'case': case['id'], 'output': output, 'status': status, 'detail': detail, 'losat_exit': losat[0], 'ncbi_exit': ncbi[0],
        'lines': losat[1].count(b'\n'), 'losat_sha256': sha256(losat[1]), 'ncbi_sha256': sha256(ncbi[1]),
        'losat_command': commands['losat'], 'ncbi_command': commands['ncbi'],
    }


def options(ncbi_bin: Path) -> tuple[list[str], bool]:
    """One line for each program: how many of the options that the page knows are options of BLAST+, and which are not."""
    lines, good = [], True
    for program, description in json.loads(DESCRIBE.read_text()).items():
        flags = {parameter['flag'].lstrip('-') for parameter in description['parameters']}
        help_text = subprocess.run([str(ncbi_bin / program), '-xmlhelp'], capture_output=True, check=True).stdout
        known = {element.attrib['name'] for element in ElementTree.fromstring(help_text).iter() if 'name' in element.attrib}
        unknown = sorted(flags - known)
        good = good and not unknown and bool(flags)
        lines.append(f"{program}: {len(flags)} options, not in BLAST+: {', '.join(unknown) if unknown else 'none'}")
    return lines, good


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('--losat', required=True, type=Path, help='the native LOSAT')
    parser.add_argument('--ncbi-bin', required=True, type=Path, help='the bin folder of NCBI BLAST+ 2.17.0')
    parser.add_argument('--commands', required=True, type=Path, help='the JSON of tests/unit/ncbi-command.test.ts')
    parser.add_argument('--work', required=True, type=Path, help='a new folder for the runs')
    parser.add_argument('--out', required=True, type=Path, help='the TSV of the results')
    args = parser.parse_args()

    work = args.work.resolve()
    work.mkdir(parents=True)
    (work / 'bin').mkdir()
    (work / 'bin' / 'losat').symlink_to(args.losat.resolve())
    path = f"{work / 'bin'}:{args.ncbi_bin.resolve()}:/usr/bin:/bin"
    version = subprocess.run([str(args.ncbi_bin / 'blastn'), '-version'], capture_output=True, text=True, check=True).stdout.splitlines()[0]
    if '2.17.0' not in version:
        raise SystemExit(f'NCBI BLAST+ 2.17.0 expected, found {version!r}')
    lines, good = options(args.ncbi_bin)
    cases = json.loads(args.commands.read_text())
    if sorted(case['id'] for case in cases) != sorted(FILES):
        raise SystemExit('the cases of the JSON are not those of FILES')
    rows = [check(case, output, work, path) for case in cases for output in ('own', 'tabular')]
    with args.out.open('w', encoding='utf-8') as out:
        out.write(f'# NCBI {version}\n# LOSAT sha256 {sha256(args.losat.read_bytes())}\n')
        out.writelines(f'# {line}\n' for line in lines)
        out.write('\t'.join(COLUMNS) + '\n')
        out.writelines('\t'.join(str(row[column]) for column in COLUMNS) + '\n' for row in rows)
    print('\n'.join(lines))
    for row in rows:
        print(f"{row['case']}\t{row['output']}\t{row['status']}\t{row['lines']} lines\t{row['detail']}")
    unexpected = sum(row['status'] == 'UNEXPECTED' for row in rows)
    print(f"{len(rows)} commands of {len(cases)} searches, {unexpected} unexpected")
    return 0 if good and unexpected == 0 else 1


if __name__ == '__main__':
    raise SystemExit(main())
