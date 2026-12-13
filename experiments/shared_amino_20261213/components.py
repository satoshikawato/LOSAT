"""Run after check_program_edges.py to compare reachable components in the verified edge lists."""
from pathlib import Path
import subprocess
import sys

BASE = 'fd47e58f81c1485761f3e5b8a8edeafca5358e62'
EDGES = 'LOSAT/tests/program_edges.tsv'


def components(data):
    links = [line.split('\t')[:2] for line in data.splitlines()
             if line and not line.startswith(('#', 'src\t'))]
    nodes = sorted({v for edge in links for v in edge})
    reach = {v: {v} for v in nodes}
    for src, dst in links:
        reach[src].add(dst)
    for k in nodes:
        for v in nodes:
            if k in reach[v]:
                reach[v].update(reach[k])
    parts = {tuple(w for w in nodes if w in reach[v] and v in reach[w]) for v in nodes}
    return len(nodes), len(links), len(parts), sorted(p for p in parts if len(p) > 1)


def main():
    if len(sys.argv) == 3:
        snapshots = [Path(arg).read_text() for arg in sys.argv[1:]]
    else:
        repo = Path(__file__).resolve().parents[2]
        subprocess.run([sys.executable, repo / 'LOSAT/tests/check_program_edges.py',
                        '--root', repo], check=True)
        snapshots = [subprocess.check_output(['git', 'show', f'{BASE}:{EDGES}'],
                                              cwd=repo, text=True), (repo / EDGES).read_text()]
    for name, text in zip(['before', 'after'], snapshots):
        nodes, edges, groups, cycles = components(text)
        print(f'{name}  nodes={nodes}  edges={edges}  SCCs={groups}  nontrivial={cycles}')
    if cycles:
        raise SystemExit('Cycle between algorithm modules')


if __name__ == '__main__':
    main()
