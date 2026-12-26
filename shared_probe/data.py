"""Deterministic public-fixture inputs. Only optional globins require a download.
Run at the pinned checkout root. Query and DB preparation precede all timings.
"""
import argparse
import hashlib
import json
import random
import subprocess
import shutil
from functools import cached_property
from pathlib import Path

ABC = b"ARNDCQEGHILKMFPSTWYV"
BASE = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
EXTRA = ("AvCLPV", "PsCLPV", "CoBV", "HtNMV", "ChdeNMV", "SiNMV", "MjeNMV",
         "MeenNMV", "PmeNMV", "TrcuNMV", "LvMJNV", "MeenMJNV", "MejoMJNV",
         "MetlamMJNV", "MjPMNV", "MlMJNV", "MlPMNV", "PajaWSV", "PemoMJNVA",
         "PemoMJNVB", "PeseMJNV", "PesePMNV", "SicyWSV", "TrcuMJNV", "WSSV")
LEGACY = ("p01", "p05", "p10", "sample")
NEW_SEED = 420137
BOUND = ((0, 2), (0, 3), (0, 39), (0, 40), (0, 2, 40))


def metadata(**kw):
    print("DATA " + json.dumps(kw, sort_keys=True, separators=(",", ":")), flush=True)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(folder, name):
    data = (folder / (name + ".faa")).read_bytes()
    if not data.startswith(b">"):
        raise ValueError(name)
    for record in data[1:].split(b"\n>"):
        lines = record.splitlines()
        yield lines[0], b"".join(lines[1:])


def sample(proteins, n, count, seed):
    pool = [x for x in proteins if len(x) >= n]
    rng = random.Random(seed)
    used = set()
    for _ in range(count):
        for _ in range(1000):
            s = rng.choice(pool)
            j = rng.randrange(len(s) - n + 1)
            q = s[j:j+n]
            if q not in used:
                used.add(q)
                yield q
                break
        else:
            raise ValueError("insufficient distinct fragments")


def pcg64():
    # Initial state from numpy 2.3.5 default_rng(20261226). Reproduce the
    # original random((32,300)) and integers(1,20,size=(32,300)) stream.
    state = 97098156638380416473321478694683877208
    inc = 198685622141887780724997606510415845739
    mask = (1 << 64) - 1
    while True:
        state = (state * 47026247687942121848144207491837523525 + inc) % (1 << 128)
        x, r = ((state >> 64) ^ state) & mask, state >> 122
        yield ((x >> r) | (x << (64 - r))) & mask


def offsets(rng):
    for word in rng:
        for half in (word & 0xffffffff, word >> 32):
            prod = 19 * half
            if (prod & 0xffffffff) >= (1 << 32) % 19:
                yield 1 + (prod >> 32)


def legacy_panels(proteins):
    seqs = list(sample(proteins, 300, 128, 938217))
    rng = pcg64()
    delta = offsets(rng)
    panels = {}
    for panel, p in zip(LEGACY, (0.01, 0.05, 0.10)):
        for g in range(4):
            founder = seqs[g]
            selected = [(next(rng) >> 11) / (1 << 53) < p for _ in range(9600)]
            group = bytes(ABC[(ABC.index(x) + hit * next(delta)) % 20]
                          for x, hit in zip(founder * 32, selected))
            panels[panel, g] = [group[i:i+300] for i in range(0, 9600, 300)]
    for g in range(4):
        panels["sample", g] = seqs[g*32:(g+1)*32]
    # SHA of 512 sequences concatenated, independently derived with NumPy.
    digest = sha(b"".join(q for batch in panels.values() for q in batch))
    if digest != "086f4efa6730ea4f5553390291506e3d912d5530886c05f9a8a7c93093d772ec":
        raise ValueError("legacy inputs differ")
    return panels


def boundary(i, n=60):
    # BLOSUM62 diagonal 0 above threshold at exactly BOUND[i] before the
    # common tail. At 0,2 the five scores are 9,4,1,4,9. At 0,3 they are
    # 9,2,0,0,2,9. A separate identical tail exercises later extensions.
    if n < 46:
        raise ValueError("boundary length must be at least 46")
    hits = BOUND[i % len(BOUND)]
    q = bytearray((b"ILKTAQES" * n)[:n])
    s = bytearray(b"W" * n)
    if hits[1] == 2:
        q[:5], s[:5] = b"CAAAC", b"CASAC"
    elif hits[1] == 3:
        q[:6], s[:6] = b"CDAADC", b"CEGGEC"
    else:
        q[:3] = s[:3] = b"AAA"
    if hits[1] == 2:
        q[5] = ord("A")  # A/W = -3, so the window at 3 scores only 10
    if hits[-1] >= 39:
        j = hits[-1]
        q[j:j+3] = s[j:j+3] = b"AAA"
    q[45:] = s[45:] = (b"MNDEFHLKQTRYVPG" * n)[:n-45]
    return bytes(q), bytes(s)


def homologs(records_a, records_b, count, n):
    # Same annotated product from two Candidatus Hepatoplasma
    # crinochetorum assemblies, >=90% position identity, no realignment.
    def candidates(records):
        for header, seq in records:
            product = header.partition(b" ")[2].split(b" [")[0]
            if product and b"hypothetical" not in product and len(seq) >= n:
                yield product, seq[:n]

    seen, pairs = set(), []
    for product, x in candidates(records_a):
        for label, y in candidates(records_b):
            if label != product or x == y or x in seen or y in seen:
                continue
            same = sum(a == b for a, b in zip(x, y))
            if same * 10 >= n * 9:
                pairs.append((same, x, y))
                seen.update((x, y))
    pairs.sort(reverse=True)
    qs = [q for _, x, y in pairs for q in (x, y)][:count]
    if len(qs) < count:
        raise ValueError("insufficient homolog pairs")
    return qs


def new_panel(proteins, panel, count, n, group):
    # Every 32 near relatives have a different founder. Reject duplicates
    # globally. Prefixes are invariant as count grows, including partial groups.
    seed = NEW_SEED + 1000 * group
    diverse = sample(proteins, n, count, seed)
    if panel == "diverse":
        return list(diverse)
    rng = random.Random(seed + 2)
    founders = sample(proteins, n, (count + 31) // 32, seed + 1)
    qs, used = [], set()
    for i in range(count):
        if i % 32 == 0:
            founder = next(founders)
        if panel in ("near", "mixed", "indel"):
            for _ in range(1000):
                q = bytes(ABC[(ABC.index(x) + rng.randrange(1, 20)) % 20]
                          if rng.random() < 0.01 else x for x in founder)
                if q not in used:
                    used.add(q)
                    break
            else:
                raise ValueError("insufficient distinct variants")
            if panel == "mixed" and i % 2:
                q = next(diverse)
            if panel == "indel" and i % 2:
                j = 1 + i % max(1, n // 4)
                q = q[:j] + b"P" + q[j:-j-1] + q[-j:]
        elif panel == "dupe":
            q = founder
        elif panel == "boundary":
            q = boundary(i, n)[0]
        elif panel == "lengths":
            q = founder[:n - i % 7]
        elif panel == "ambig":
            q = founder[:n//3] + b"XBZ" + founder[n//3+3:]
        elif panel in ("low", "mask"):
            block = b"A" * (n//2) if panel == "low" else founder[:n//2].lower()
            q = block + founder[n//2:]
        else:
            raise ValueError(panel)
        qs.append(q)
    return qs


class Dataset:
    def __init__(self, out="inputs", folder="LOSAT/tests/fasta"):
        self.out = Path(out).resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        self.folder = Path(folder).resolve()
        self.records = {name: list(read(self.folder, name)) for name in BASE}
        self.proteins = [seq for records in self.records.values() for _, seq in records]
        digest = sha(b"\n".join(self.proteins) + b"\n")
        if digest != "fb38426e55aad6a4f29af3e15fa4184f25d192d834f308627416b7d939571deb":
            raise ValueError("reference inputs differ")
        self._cache = {}
        metadata(fixture=digest, records=len(self.proteins), aa=sum(map(len, self.proteins)))

    @cached_property
    def legacy(self):
        return legacy_panels(self.proteins)

    def query(self, panel, count=32, length=300, group=0):
        path = self.out / f"q_{panel}_{count}_{length}_{group}.faa"
        if path in self._cache:
            return path
        extra = {}
        if panel in ("family", "globin"):
            if __package__:
                from .family import family_panel
            else:
                from family import family_panel
            qs, extra["accessions"] = family_panel(self.records, panel, count, length)
        elif panel in LEGACY:
            if length != 300 or not (0 <= group < 4) or count > (4 - group) * 32:
                raise ValueError("legacy panels have 4 groups of 32 queries, length 300")
            qs = [q for i in range(group, 4) for q in self.legacy[panel, i]][:count]
        elif panel == "real":
            qs = homologs(self.records[BASE[0]], self.records[BASE[3]], count, length)
        else:
            qs = new_panel(self.proteins, panel, count, length, group)
        if len(qs) != count:
            raise ValueError(panel)
        data = b"".join(b">q%d\n%s\n" % (i + 1, q) for i, q in enumerate(qs))
        path.write_bytes(data)
        if panel == "real":
            extra["pair_identity"] = [sum(a == b for a, b in zip(x, y)) / length
                                      for x, y in zip(qs[::2], qs[1::2])]
        if panel in LEGACY or panel in ("near", "diverse", "mixed", "indel", "real", "family", "globin"):
            pairs = [(q, r) for j, q in enumerate(qs[:32]) for r in qs[:j]]
            if pairs:
                extra["first32_identity"] = round(sum(sum(a == b for a, b in zip(q, r))
                                                     for q, r in pairs) / (len(pairs) * length), 8)
        metadata(query=path.name, panel=panel, n=count, length=length, group=group,
                 aa=sum(map(len, qs)), distinct=len(set(qs)), sha256=sha(data), **extra)
        self._cache[path] = True
        return path

    def subjects(self, kind, copies):
        if kind == "tiny":
            for n in (30, 60, 100, 300, 900):
                for seed in (938217, NEW_SEED, NEW_SEED + 1):
                    yield from sample(self.proteins, n, 4, seed)
            return
        if kind == "boundary":
            for i in range(len(BOUND)):
                yield boundary(i)[1]
            yield boundary(0)[0]
            yield boundary(0)[0]  # identical scores, different OIDs
            yield boundary(1)[0] * 3
            return
        if kind not in ("real", "shuffle", "extra", "globin") or copies < 1:
            raise ValueError((kind, copies))
        rng = random.Random(938216)
        for block in range(copies):
            for seq in self.proteins:
                if block > 0 and kind == "shuffle":
                    seq = bytearray(seq)
                    rng.shuffle(seq)
                yield seq
        if kind == "globin":
            if __package__:
                from .family import globins
            else:
                from family import globins
            for _, seq in globins():
                yield seq
        if kind == "extra":
            for name in EXTRA:
                for _, seq in read(self.folder, name):
                    if seq and not seq.strip(ABC):
                        yield seq

    def db(self, kind="real", copies=1):
        prefix = self.out / f"db_{kind}_{copies}"
        if prefix in self._cache:
            return prefix
        fasta = prefix.with_suffix(".faa")
        aa = oids = 0
        digest = hashlib.sha256()
        with fasta.open("wb") as f:
            for i, seq in enumerate(self.subjects(kind, copies)):
                entry = b">s%d_%d\n%s\n" % (*divmod(i, len(self.proteins)), seq)
                f.write(entry)
                digest.update(entry)
                aa += len(seq)
                oids += 1
        cmd = ["makeblastdb"] if shutil.which("makeblastdb") else ["./devbin", "makeblastdb"]
        subprocess.run(cmd + ["-in", str(fasta), "-dbtype", "prot",
                        "-blastdb_version", "4", "-out", str(prefix)],
                       check=True, stdout=subprocess.DEVNULL)
        metadata(db=prefix.name, kind=kind, copies=copies, oids=oids, aa=aa, builder=cmd[0],
                 psq=prefix.with_suffix(".psq").stat().st_size, sha256=digest.hexdigest())
        self._cache[prefix] = True
        return prefix


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="inputs")
    parser.add_argument("--kind", default="real")
    parser.add_argument("--copies", type=int, default=1)
    parser.add_argument("--panel", default="near")
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--length", type=int, default=300)
    parser.add_argument("--group", type=int, default=0)
    args = parser.parse_args()
    dataset = Dataset(args.out)
    dataset.query(args.panel, args.count, args.length, args.group)
    dataset.db(args.kind, args.copies)
