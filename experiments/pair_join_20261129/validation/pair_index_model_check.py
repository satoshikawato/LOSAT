#!/usr/bin/env python3
"""Check the occupied-trie design against full enumeration, never time it.

This is a Python transcription of the Rust index algorithm, not execution of
Rust. Native/WASI unit and full-engine gates remain mandatory. Full H exists
only in this comparison oracle. The independent original-C consumer gate is
kept separately in isolation-c/.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import random
import re

ROOT = Path(__file__).resolve().parents[1]
REF = ROOT.parent / "tile_join_prototype" / "matrix28.h"


def matrix():
    source = REF.read_text()
    body = source.split("TJ_BLOSUM[28][28]", 1)[1].split("{", 1)[1].split("};", 1)[0]
    body = re.sub(r"/\*.*?\*/", "", body, flags=re.DOTALL)
    values = [int(v) for v in re.findall(r"-?\d+", body)]
    assert len(values) == 784, len(values)
    return [values[i:i + 28] for i in range(0, 784, 28)]


M = matrix()
COLMAX = [max(M[q][s] for q in range(28)) for s in range(28)]


def letters(w):
    return (w >> 10, (w >> 5) & 31, w & 31)


def words(seq):
    return [(a << 10) | (b << 5) | c for a, b, c in zip(seq, seq[1:], seq[2:])]


def key(a, b):
    x, y = letters(a), letters(b)
    value = 0
    for p in range(3):
        value = (value << 5) | x[p]
        value = (value << 5) | y[p]
    return value


def near(a, b, threshold):
    return a == b or (threshold != 0 and sum(M[x][y] for x, y in zip(letters(a), letters(b))) >= threshold)


class Model:
    def __init__(self, qw, qe, rank, threshold, window):
        self.words = qw
        self.rank = rank
        self.threshold = threshold
        self.window = window
        self.perms = [[]]
        self.nodes = self.key_reads = self.pairs = 0
        for delta in range(1, min(window, len(qw))):
            self.perms.append(sorted((q for q in range(len(qw) - delta) if qe[q] and qe[q + delta]),
                                     key=lambda q: key(qw[q], qw[q + delta])))

    def block(self, subject, eligible, begin, end):
        selected = set()
        for delta, perm in enumerate(self.perms[1:], 1):
            if not perm or delta >= len(subject):
                continue
            for s in range(max(0, begin - delta), min(end, len(subject) - delta)):
                if not eligible[s] or not eligible[s + delta]:
                    continue
                target = [letters(subject[s]), letters(subject[s + delta])]
                remaining = [[0] * 4 for _ in range(2)]
                for a in range(2):
                    for p in range(2, -1, -1):
                        remaining[a][p] = remaining[a][p + 1] + COLMAX[target[a][p]]

                def digit(i, depth):
                    self.key_reads += 1
                    q = perm[i]
                    return (key(self.words[q], self.words[q + delta]) >> (25 - 5 * depth)) & 31

                def recurse(first, last, depth, score, exact):
                    self.nodes += 1
                    if depth == 6:
                        for q in perm[first:last]:
                            self.pairs += 1
                            if begin <= s < end:
                                selected.add((q, s))
                            if begin <= s + delta < end:
                                selected.add((q + delta, s + delta))
                        return
                    a, p = depth & 1, depth >> 1
                    at = first
                    while at < last:
                        letter = digit(at, depth)
                        lo, hi = at + 1, last
                        while lo < hi:
                            mid = lo + (hi - lo) // 2
                            if digit(mid, depth) <= letter:
                                lo = mid + 1
                            else:
                                hi = mid
                        ns, ne = list(score), list(exact)
                        ns[a] += M[letter][target[a][p]]
                        ne[a] = ne[a] and letter == target[a][p]
                        used = [(depth + 2) // 2, (depth + 1) // 2]
                        allowed = all(ne[k] if self.threshold == 0 else
                                      ne[k] or ns[k] + remaining[k][used[k]] >= self.threshold
                                      for k in range(2))
                        if allowed:
                            recurse(at, lo, depth + 1, ns, ne)
                        at = lo

                recurse(0, len(perm), 0, [0, 0], [True, True])
        return sorted(selected, key=lambda x: (x[1], self.rank[x[0]]))


def main():
    rng = random.Random(0xC6EB4A39)
    cases = raw_hits = selected_hits = comparisons = nodes = keys = pairs = 0
    for threshold in [0, 11, 20, 200_000]:
        for window in [4, 7, 40]:
            for family in range(4):
                qn, sn = rng.randrange(6, 33), rng.randrange(7, 43)
                alphabet = 3 if family < 2 else 28
                qseq = [rng.randrange(alphabet) for _ in range(qn)]
                sseq = [rng.randrange(alphabet) for _ in range(sn)]
                if family in [0, 2]:
                    sseq[:min(qn, sn)] = qseq[:min(qn, sn)]
                if family == 1:
                    qseq = [0] * qn
                    sseq = [0] * sn
                qw, sw = words(qseq), words(sseq)
                qe = [rng.randrange(8) != 0 for _ in qw]
                se = [rng.randrange(8) != 0 for _ in sw]
                ordering = sorted((q for q in range(len(qw)) if qe[q]), key=lambda q: (qw[q], -q))
                ranks = [0] * len(qw)
                for rank, q in enumerate(ordering):
                    ranks[q] = rank
                full = [(q, s) for s in range(len(sw)) if se[s] for q in ordering if near(qw[q], sw[s], threshold)]
                ring = 1 << (len(qseq) + window - 1).bit_length()
                previous = {}
                retained = set()
                for q, s in full:
                    coord = (q - s) & (ring - 1)
                    old = previous.get(coord)
                    if old is not None and 0 < s - old[1] < window:
                        retained.update([old, (q, s)])
                    previous[coord] = (q, s)
                expected = [p for p in full if p in retained]
                model = Model(qw, qe, ranks, threshold, window)
                for block in [1, 3, 17, len(sw)]:
                    actual = []
                    for begin in range(0, len(sw), block):
                        actual.extend(model.block(sw, se, begin, min(begin + block, len(sw))))
                    assert actual == expected, (threshold, window, family, block, actual, expected)
                    comparisons += 1
                cases += 1
                raw_hits += len(full)
                selected_hits += len(expected)
                nodes += model.nodes
                keys += model.key_reads
                pairs += model.pairs
    result = {
        "status": "pass", "scope": "Python algorithm transcription; Rust execution still required",
        "cases": cases, "ordered_endpoint_comparisons": comparisons,
        "raw_hits_in_test_oracle": raw_hits, "retained_hits": selected_hits,
        "model_trie_nodes": nodes, "model_key_reads": keys, "model_matched_pair_visits": pairs,
        "source_sha256": {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in [Path(__file__), ROOT / "candidate/LOSAT/src/algorithm/common/x_pair_join.rs",
                                    ROOT / "candidate/LOSAT/src/algorithm/common/x_pair_join_tests.rs"]},
    }
    out = Path(__file__).with_suffix(".json")
    out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
