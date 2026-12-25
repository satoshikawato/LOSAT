#!/usr/bin/env python3
"""rerun.py: run losat-hlbpx2 and losat-hlbpx3 on round-1 cells (commands reconstructed); check that hlbpx2
reproduces round 1's saved L2 bytes (rvpx/probe/runs/<cell>/L2.*: the command is right) and that hlbpx3 equals hlbpx2."""
import os, subprocess, sys
R = '/home/kawato/losat-baselines/blastdb-ids-20261021/R'
W = R + '/ad-DBID-HLB-20/rvpx/wt2/LOSAT'
P = R + '/ad-DBID-HLB-20/rvpx/probe'
OUT = R + '/ad-DBID-HLB-20/rvpx/r2/probe/out'
BIN = R + '/pfoff/bin/losat-hlbpx'
H = 'tests/db_search/hlbpx/'
NG = 'tests/fixtures/phi/nglst.pat'
cells = {}
for f in ['0', '1', '2', '3', '4']:
    cells[f'qxydql66_{f}'] = ['psiblast', '-query', H + 'qxyd.faa', '-query_loc', '66-130', '-subject', H + 'qxyd.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f]
cells['qxydql66_0h'] = cells['qxydql66_0'] + ['-html']
cells['qxydql66ll32_0'] = cells['qxydql66_0'] + ['-line_length', '32']
for f in ['0', '1', '3']:
    cells[f'q65ll32_{f}'] = ['psiblast', '-query', H + 'q65.faa', '-subject', H + 'q65.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f, '-line_length', '32']
    cells[f'two_{f}'] = ['psiblast', '-query', P + '/two.faa', '-subject', P + '/two.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f]
    cells[f'qxydself_{f}'] = ['psiblast', '-query', H + 'qxyd.faa', '-subject', H + 'qxyd.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f]
    cells[f'qxy2self_{f}'] = ['psiblast', '-query', H + 'qxy2.faa', '-subject', H + 'qxy2.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f]
for f in ['0', '1']:
    cells[f'tworev_{f}'] = ['psiblast', '-query', P + '/tworev.faa', '-subject', P + '/tworev.faa', '-parse_deflines', '-phi_pattern', NG, '-outfmt', f]
for f in ['1', '3']:
    cells[f'tkql_{f}'] = ['psiblast', '-query', 'tests/fasta/psiblast/tk.faa', '-db', 'tests/db_search/paja', '-query_loc', '100-300', '-phi_pattern', 'tests/fixtures/phi/ploop.pat', '-outfmt', f]
os.makedirs(OUT, exist_ok=True)
env = {k: v for k, v in os.environ.items() if not k.startswith('LOSAT_') and k not in ('BATCH_SIZE', 'PRE_FETCH_SEQS_LIMIT', 'BLASTDB')}
for name in sys.argv[1:] or cells:
    cmd = cells[name]
    got = {}
    for b in ('2', '3'):
        p = subprocess.run(['prlimit', '--core=0', '--as=8000000000', '--', 'timeout', '300', BIN + b] + cmd, cwd=W, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        got[b] = (str(p.returncode).encode(), p.stdout, p.stderr)
        for k, v in zip(('rc', 'stdout', 'stderr'), got[b]):
            open(f'{OUT}/{name}.L{b}.{k}', 'wb').write(v)
    saved = None
    sd = f'{P}/runs/{name}'
    if os.path.exists(sd + '/L2.stdout'):
        saved = (None, open(sd + '/L2.stdout', 'rb').read(), open(sd + '/L2.stderr', 'rb').read())
    cmd_ok = 'n/a' if saved is None else ('cmd-ok' if saved[1:] == got['2'][1:] else 'CMD-MISMATCH')
    same = 'SAME' if got['2'] == got['3'] else 'DIFF'
    print(f'{name}: hlbpx3 vs hlbpx2 {same} (rc {got["2"][0].decode()}/{got["3"][0].decode()}, stdout {len(got["3"][1])} B); hlbpx2 vs round-1 L2 {cmd_ok}')
