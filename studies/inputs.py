"""Public, deterministic CLI benchmark inputs.

Place this module under the LOSAT repository root or run from that root.
Only the original synthetic panels need NumPy. All FASTA generation should
precede search timing. No outside data or network access is needed.
"""
from functools import lru_cache
from pathlib import Path
import hashlib
import random


SOURCES = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
ALPHABET = "ARNDCQEGHILKMFPSTWYV"
ORIGINAL = ("p01", "p05", "p10", "sample")
FOLDER = next(p / "LOSAT/tests/fasta" for p in (*Path(__file__).resolve().parents, Path.cwd(), Path.cwd().parent)
              if (p / "LOSAT/tests/fasta/NZ_CP006932.faa").is_file())


def records(path):
    for record in path.read_bytes().strip().split(b"\n>"):
        if record:
            lines = record.splitlines()
            yield lines[0].lstrip(b">").split()[0].decode("ascii", "replace"), b"".join(lines[1:]).decode("ascii")


@lru_cache(None)
def proteins():
    seqs = [s for name in SOURCES for _, s in records(FOLDER / (name + ".faa"))]
    assert len(seqs) == 2822 and sum(map(len, seqs)) == 973452
    assert hashlib.sha256(("\n".join(seqs) + "\n").encode()).hexdigest() == \
        "fb38426e55aad6a4f29af3e15fa4184f25d192d834f308627416b7d939571deb"
    return seqs


def edge_cases():
    # At the matching diagonal, W/W=11, A/T=0, A/D=-2. Each intended
    # triplet has exactly 11. No other triplet passes at this diagonal.
    for positions in [(0, 2), (0, 3), (0, 39), (0, 40), (0, 2, 40)]:
        q, s = list("A" * 64), list("D" * 64)
        for start in positions:
            motif = ("WAA", "WTT") if start == 0 else ("AAW", "TTW")
            q[start:start + 3], s[start:start + 3] = motif
        v = [{"W": 11, "T": 0, "D": -2}[c] for c in s]
        assert tuple(i for i in range(62) if sum(v[i:i + 3]) >= 11) == positions
        yield "".join(q), "".join(s)


def db(kind="repeat", copies=1):
    """Block 0 unaltered. shuffle is the previous benchmark's per-record shuffle."""
    if copies < 1:
        raise ValueError(copies)
    if kind == "edge":
        for q, s in edge_cases():
            yield s
            yield q
            yield q   # different OIDs at identical score
        yield from proteins()[:8]
    elif kind == "extra":
        if copies != 1:
            raise ValueError("extra appends other public test records once")
        yield from proteins()
        seen = set(proteins())
        for f in sorted(FOLDER.glob("*.faa")):
            if f.stem in SOURCES or not f.read_bytes().startswith(b">"):
                continue
            for _, s in records(f):
                if len(s) >= 30 and not s.strip(ALPHABET) and s not in seen:
                    seen.add(s)
                    yield s
    elif kind in ("repeat", "shuffle"):
        rng = random.Random(938216)
        for block in range(copies):
            for original in proteins():
                if block and kind == "shuffle":
                    a = list(original)
                    rng.shuffle(a)
                    yield "".join(a)
                else:
                    yield original
    else:
        raise ValueError(kind)


def fragments(n, count, seed):
    pool = [s for s in proteins() if len(s) >= n]
    rng = random.Random(seed)
    used, seqs = set(), []
    for _ in range(count):
        for _ in range(10000):
            s = rng.choice(pool)
            j = rng.randrange(len(s) - n + 1)
            frag = s[j:j + n]
            if frag not in used:
                used.add(frag)
                seqs.append(frag)
                break
        else:
            raise ValueError("not enough unique fragments")
    return seqs


@lru_cache(None)
def historical():
    # Preserve NumPy array shape, order and draw stream of prepare.py.
    import numpy as np
    sample = fragments(300, 128, 938217)
    seqs = np.array([[ALPHABET.index(c) for c in s] for s in sample], dtype="i4")
    rng = np.random.default_rng(20261226)
    result = {"sample": sample}
    for name, p in zip(ORIGINAL, (0.01, 0.05, 0.10)):
        result[name] = []
        for i in range(4):
            hit = rng.random((32, 300)) < p
            group = (seqs[i] + hit * rng.integers(1, 20, size=(32, 300))) % 20
            result[name].extend("".join(ALPHABET[j] for j in row) for row in group)
    return result


@lru_cache(None)
def real_pairs(n=300):
    """Unaltered equal-prefix windows from two related proteomes, no duplicates.
    Natural pairs are selected by position identity, not inferred orthology.
    """
    left = list(records(FOLDER / "NZ_CP006932.faa"))
    right = list(records(FOLDER / "AP027132.faa"))
    used, chosen = set(), []
    for h, s in left:
        for k, w in right:
            if len(s) != len(w) or len(s) < n:
                continue
            a, b = s[:n], w[:n]
            if a == b or a in used or b in used:
                continue
            if sum(x == y for x, y in zip(a, b)) * 10 >= n * 9:
                chosen.extend([(h, a), (k, b)])
                used.update([a, b])
    return chosen


def mutations(n, count, seed, ultra=False, family=False, p=.01):
    # One distinct founder per 32 queries unless explicitly using family.
    # At short lengths retry unchanged draws to avoid exact duplicates.
    founders = fragments(n, (count + 31) // 32, seed)
    rng = random.Random(seed + 1)
    used, seqs = set(), []
    for i in range(count):
        parent = founders[0 if family else i // 32]
        for _ in range(10000):
            letters = list(parent)
            sites = [rng.randrange(n)] if ultra else [j for j in range(n) if rng.random() < p]
            if not sites:
                continue
            for j in sites:
                letters[j] = ALPHABET[(ALPHABET.index(parent[j]) + rng.randrange(1, 20)) % 20]
            seq = "".join(letters)
            if seq not in used:
                seqs.append(seq)
                used.add(seq)
                break
        else:
            raise ValueError("not enough distinct variants")
    return seqs


def queries(panel="near", count=32, length=300, group=0):
    if count < 1 or group < 0 or length < 10:
        raise ValueError((count, length, group))
    n = length
    # Evaluation seeds are separate from the historical four panels.
    seed = 4917309 + group * 100
    if panel in ORIGINAL:
        if length != 300 or group * 32 + count > 128:
            raise ValueError("historical panels have 4 groups of 32 x 300 aa")
        return historical()[panel][group * 32:group * 32 + count]
    if panel in ("real", "real_unsorted"):
        rows = [s for _, s in real_pairs(n)][group * 32:group * 32 + count]
        if len(rows) != count:
            raise ValueError("not enough distinct natural pairs")
        if panel == "real_unsorted":
            random.Random(seed + 4).shuffle(rows)
        return rows
    if panel == "diverse":
        return fragments(n, count, seed + 2)
    if panel in ("near", "ultra", "family", "near05", "near10"):
        return mutations(n, count, seed, ultra=panel == "ultra", family=panel == "family",
                         p={"near05": .05, "near10": .1}.get(panel, .01))
    if panel in ("mixed", "sorted"):
        related = mutations(n, (count + 1) // 2, seed)
        other = fragments(n, count // 2, seed + 2)
        if panel == "sorted":
            return related + other
        return [related[i // 2] if i % 2 == 0 else other[i // 2] for i in range(count)]
    if panel == "edge":
        if n < 64:
            raise ValueError("edge requires at least 64 aa")
        rows = [q + "A" * (n - 64) for q, _ in edge_cases()]
        return [rows[i % len(rows)] for i in range(count)]
    if panel == "dup":
        return fragments(n, 1, seed) * count
    near = mutations(n, count, seed)
    j = n // 3
    if panel == "masked":
        return [s[:j] + s[j:2*j].lower() + s[2*j:] for s in near]
    if panel == "low":
        return ["A" * (2*j) + s[2*j:] for s in near]
    if panel == "ambig":
        return [s[:j] + "XBZ" + s[j+3:] for s in near]
    if panel == "indel":
        return [s if i % 2 == 0 else s[:j] + "G" + s[j:2*j] + s[2*j+1:] for i, s in enumerate(near)]
    if panel == "lengths":
        return [s[:n - i % 7] for i, s in enumerate(near)]
    raise ValueError(panel)


def write(path, seqs, prefix="q"):
    """Write record numbers starting at 1. Return (nseqs, total residues)."""
    count = residues = 0
    with Path(path).open("wb") as out:
        for count, seq in enumerate(seqs, 1):
            out.write(f">{prefix}{count}\n{seq}\n".encode("ascii"))
            residues += len(seq)
    return count, residues
