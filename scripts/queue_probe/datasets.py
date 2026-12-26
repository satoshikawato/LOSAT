"""Deterministic input generation for the persistent BLASTP session benchmark.

Reuse the five LOSAT fixtures of scripts/bench_api_share.py (7e7d936a).
The original block supplies exact matches. Additional blocks either preserve
length and composition by permuting each record, or supply intentional ties
at distinct OIDs. All generation and DB building precede search timing.
"""
import hashlib
from pathlib import Path
import random
import subprocess
import time

SOURCES = ("NZ_CP006932", "AP027078", "AP027131", "AP027132", "AP027133")
LENGTHS = {"short": (30,), "mixed": (50, 60, 70, 80, 90, 100, 120, 150), "dense": (60,)}
SEED = 938216


def _inputs():
    folder = next(p / "LOSAT/tests/fasta" for p in Path(__file__).resolve().parents
                  if (p / "LOSAT/tests/fasta").is_dir())
    proteins, hashes = [], {}
    for name in SOURCES:
        data = (folder / (name + ".faa")).read_bytes()
        if not data.startswith(b">"):
            raise ValueError("missing header: " + name)
        hashes[name] = hashlib.sha256(data).hexdigest()
        for record in data[1:].split(b"\n>"):
            seq = b"".join(record.splitlines()[1:])
            if not seq or seq.strip(b"ACDEFGHIKLMNPQRSTVWY"):
                raise ValueError("unexpected input: " + name)
            proteins.append(seq)
    return proteins, hashes


def _queries(proteins, count, lengths):
    rng = random.Random(SEED + 1)
    pools = {n: [p for p in proteins if len(p) >= n] for n in lengths}
    used = set()
    for i in range(count):
        n = lengths[i % len(lengths)]
        for _ in range(1000):
            seq = rng.choice(pools[n])
            start = rng.randrange(len(seq) - n + 1)
            fragment = seq[start:start + n]
            if fragment not in used:
                used.add(fragment)
                yield fragment
                break
        else:
            raise ValueError("not enough distinct fragments")


# NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
# These are synthetic fixture sizes for testing BLASTP against -db.
# No changes to search options, hit selection or statistics are made here.
def prepare(losat, root, copies, count, workload):
    """Return absolute DB prefix, FASTA path and JSON-ready provenance."""
    if copies < 1 or count < 1 or workload not in LENGTHS:
        raise ValueError((copies, count, workload))
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    proteins, hashes = _inputs()
    tag = f"{workload}_{copies}_{count}"
    db = root / ("db_" + tag)
    source = db.with_suffix(".faa")
    query = root / ("q_" + tag + ".faa")
    rng = random.Random(SEED)
    digest = hashlib.sha256()
    with source.open("wb") as out:
        for block in range(copies):
            for index, original in enumerate(proteins):
                seq = original
                if block and workload != "dense":
                    seq = bytearray(original)
                    rng.shuffle(seq)
                entry = b">s%d_%d\n%s\n" % (block, index, seq)
                out.write(entry)
                digest.update(entry)

    letters = 0
    with query.open("wb") as out:
        for i, fragment in enumerate(_queries(proteins, count, LENGTHS[workload])):
            letters += len(fragment)
            out.write(b">q%d\n%s\n" % (i + 1, fragment))
    cmd = [str(losat), "makeblastdb", "-in", str(source), "-dbtype", "prot",
           "-blastdb_version", "4", "-out", str(db)]
    start = time.perf_counter_ns()
    subprocess.run(cmd, cwd=root, check=True, stdout=subprocess.DEVNULL)
    elapsed = time.perf_counter_ns() - start
    return db, query, {
        "workload": workload, "copies": copies, "seed": SEED, "query_seed": SEED + 1,
        "oids": len(proteins) * copies, "aa": sum(map(len, proteins)) * copies,
        "queries": count, "letters": letters, "length_cycle": list(LENGTHS[workload]),
        "build_ns": elapsed, "cmd": cmd, "db_sha256": digest.hexdigest(),
        "query_sha256": hashlib.sha256(query.read_bytes()).hexdigest(),
        "source_sha256": hashes, "psq_bytes": db.with_suffix(".psq").stat().st_size,
        "db_sha256_input": "database FASTA", "exact_blocks": copies if workload == "dense" else 1,
    }
