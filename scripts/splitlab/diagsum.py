"""Parse diagnostic events. For CLI usage supply one or more stderr paths."""
import csv
from pathlib import Path
import re
import sys


def counts(stderr_bytes):
    by = {k: [] for k in 'input block prefetch report cap adapt replay prelim scan open formatter pool batchapi'.split()}
    for kind, numbers in re.findall(rb'@@SL (\w+)((?: \d+)*)', stderr_bytes):
        by[kind.decode()].append(tuple(map(int, numbers.split())))
    def mx(k, i):
        return max((x[i] for x in by[k]), default=0)
    def total(k, i):
        return sum(x[i] for x in by[k])
    def ordered(rows):
        start = 0
        for offset, n, _ in rows:
            if offset != start:
                return False
            start += n
        return True
    block = by['block']
    report = by['report']
    return dict(
        input_n=max(mx('batchapi',0),mx('input',0)),
        input_aa=max(mx('batchapi',1),mx('input',1)),
        input_calls=len(by['input']), ncbi_batches=total('input',2),
        batch_api=len(by['batchapi']), hit_sink_calls=total('input',3),
        observer_calls=total('input',4),
        caps= len(by['cap']), cap_n=mx('cap',0), cap_aa=mx('cap',1),
        adaptive_cuts=len(by['adapt']),
        blocks=len(block), max_block_n=mx('block',1), max_block_aa=mx('block',2),
        prelim_blocks=len(by['prelim']), max_prelim_n=mx('prelim',1), max_prelim_aa=mx('prelim',2),
        scans=len(by['scan']), max_scan_n=mx('scan',0), max_scan_aa=mx('scan',1),
        prefetch_calls=len(by['prefetch']), max_alignments=mx('prefetch',2),
        reports=len(report), report_n=total('report',1), max_report_n=mx('report',1),
        max_report_aa=mx('report',2),
        ordered_block_reports=int(bool(block) and block==report and ordered(block)),
        replays=len(by['replay']), db_open=len(by['open']),
        db_reopens=max(0,len(by['open'])-1), formatter_open=len(by['formatter']),
        pools=len(by['pool']), pool_threads=mx('pool',0))


if __name__=='__main__':
    fields = ['log', *counts(b'')]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields)
    writer.writeheader()
    for path in sys.argv[1:]:
        writer.writerow(dict(log=path, **counts(Path(path).read_bytes())))
