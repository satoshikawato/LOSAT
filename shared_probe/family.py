"""Unmodified homologous proteins and contiguous fragments; no realignment."""

from functools import lru_cache
import hashlib
from pathlib import Path
from urllib.request import urlopen

GLOBIN_URL = ("https://raw.githubusercontent.com/EddyRivasLab/hmmer/"
              "9acd8b6758a0ca5d21db6d167e0277484341929b/tutorial/globins45.fa")
GLOBIN_SHA = "f22ab65168f200b80fc7c2d6e567c9ffe88f3ebd499fa93c31631e69ae7ed64c"


@lru_cache(maxsize=1)
def globins():
    # Optional local copy for offline runs. Validate it identically.
    path = Path("globins45.fa")
    if path.is_file():
        data = path.read_bytes()
    else:
        try:
            with urlopen(GLOBIN_URL, timeout=12) as response:
                data = response.read(8192)
        except Exception as exc:
            raise OSError("globin fixture unavailable: " + str(exc)) from exc
    if hashlib.sha256(data).hexdigest() != GLOBIN_SHA:
        raise OSError("globin fixture failed SHA-256 validation")
    records = []
    for entry in data[1:].split(b"\n>"):
        lines = entry.splitlines()
        records.append((lines[0].strip(), b"".join(lines[1:])))
    return tuple(records)


def family_panel(records, panel, count, length):
    if panel == "family":
        # Elongation factor G; one natural sequence in each of five genomes.
        pool = [(header.split()[0], seq) for block in records.values()
                for header, seq in block
                if header.partition(b" ")[2].split(b" [")[0] == b"elongation factor G"]
    elif panel == "globin":
        # 32-way: first 16 alpha and first 16 beta (source order within
        # each subfamily), equal prefix lengths, no gap compensation.
        # 16-way: all alpha for length 141, all beta for length 146.
        alpha = [(k, v) for k, v in globins() if k.startswith(b"HBA") and len(v) == 141]
        beta = [(k, v) for k, v in globins() if k.startswith(b"HBB") and len(v) == 146]
        pool = beta if length == 146 else alpha[:16] + beta[:16]
    else:
        raise ValueError(panel)
    chosen = [(k.decode("ascii"), seq[:length]) for k, seq in pool[:count]]
    if (len(chosen) != count or len({seq for _, seq in chosen}) != count
            or any(len(seq) != length for _, seq in chosen)):
        raise ValueError((panel, count, length))
    return [seq for _, seq in chosen], [k for k, _ in chosen]
