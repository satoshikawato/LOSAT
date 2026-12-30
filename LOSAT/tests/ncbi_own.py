"""The judge of the `ncbi` rows whose ids meet (covers part `ncbi-own: SIDE`): what NCBI BLAST+ 2.17.0 writes when every
hit is shown as itself (comparison only; a helper of db_search_fixtures.py, whose `freeze` and `own-proof` call it).

Where two sequences of a search have ids that match (two database records, or a query and a database record), NCBI
finds one of them for the other and shows its title, length or letters for the hit. LOSAT shows the sequence that was
hit (AGENTS.md rule 3, "NCBI's bugs need not be reproduced"), so NCBI's bytes are no expectation for such a row. This
module makes one: NCBI runs the same search with ids that meet nothing, and the old ids are put back in its output.

- SIDE says whose ids are new: `query` (the query file), `db` (the database's records, or the `-subject` file's) or
  `both`. Every record of a side gets a new id: one each, so that no two records meet; copies of one record (the same
  definition lines and letters) keep one id, as NCBI's hit of copies is one.
- A new id (`new_names`) has the length and the form of the old one (a digit for a digit, a letter for a letter of the
  same case; an accession changes only its digits; the version and a PDB chain stay), and the new ids have the byte
  order of the old ones: no column, line break or tie moves. It is no word of the row's inputs.
- A database is built again by makeblastdb from its own records (`rebuilt`), in a copy of LOSAT/ made of links
  (`Shadow`) at the path that the row names, so that every path in a report stays. The new files must be the old ones
  byte for byte but for the ids (`is_renamed`); the index file (title, date, offsets) is the old one itself.
- Every row runs twice, with two sets of new ids that differ for every id. The two outputs must be the same bytes once
  the old ids are back: an id that stays somewhere (cut by a line break, packed in a number), a number that looks like a
  new id, or an order that hangs on the names shows as a difference, and the row is refused (`Refused`), as is
  one with a message that names an id.

What cannot be judged this way is refused with its reason (`own_problems`, `rebuilt`): outfmt 8, 9, 11 and 12 (ids in
parts), 19 to 21 (not proved), PSSM files with ids, profile databases on the side `db`, a database that makeblastdb does not write again,
id lists and strategy files.

Room for archives: a row that searches an archive will name two inputs, the archive that LOSAT reads and the FASTA that
NCBI searches; the words after SIDE are kept for that and refused until it is built.
"""
from __future__ import annotations

import contextlib
import hashlib
import os
import re
import shutil
import struct
import subprocess
import tempfile
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Callable, Iterable, Iterator

SIDES = ("query", "db", "both")
MARKER = "ncbi-own:"
# Formats that write an id in parts (accession, name and version, or a number) or as packed bytes.
ID_IN_PARTS = ("8", "9", "11", "12")
# Formats that `own-proof` was not run on in a number that shows something.
NOT_PROVED = ("19", "20", "21")
# Arguments whose file names ids of the database, or holds the search with its ids.
ID_FILES = ("-seqidlist", "-negative_seqidlist", "-gilist", "-negative_gilist", "-ipglist", "-negative_ipglist")
STRATEGIES = ("-import_search_strategy", "-export_search_strategy")
NUCLEOTIDE_DB = ("blastn", "tblastn", "tblastx")


class Refused(Exception):
    """The row cannot be judged with new ids; the text says why."""


def own_side(row: dict[str, str]) -> str | None:
    """SIDE of a ` | ncbi-own: SIDE` part of the covers cell (the module's docstring), or None without one."""
    for part in row["covers"].split(" | ")[1:]:
        words = part.split()
        if words[:1] != [MARKER]:
            continue
        if len(words) == 2 and words[1] in SIDES:
            return words[1]
        raise SystemExit(f"{row.get('row_id')}: '{part.strip()}' is not '{MARKER} SIDE' with SIDE one of {SIDES}")
    return None


# --- ids ---

# The fields of `TYPE|FIELD|FIELD` that hold an id's own text, by type: (field, kind). `acc`: an accession (only its
# digits change), `num`: an integer, `free`: any text.
TEXT_ID = ((1, "acc"), (2, "free"))
ID_FIELDS = {**{name: TEXT_ID for name in ("gb", "emb", "dbj", "ref", "sp", "tr", "pir", "prf", "tpg", "tpe", "tpd",
                                           "gpp", "nat", "oth")},
             "lcl": ((1, "free"),), "gnl": ((2, "free"),), "pdb": ((1, "free"),), "gi": ((1, "num"),),
             "bbs": ((1, "num"),), "bbm": ((1, "num"),), "gim": ((1, "num"),), "pat": ((2, "free"),),
             "pgp": ((2, "free"),)}
FIELD_COUNT = {"lcl": 2, "gi": 2, "bbs": 2, "bbm": 2, "gim": 2, "pat": 4, "pgp": 4}
# An accession's letters say its database and whether it is a protein (NCBI's accguide2.txt): with other letters NCBI could
# read a protein as a nucleotide sequence and drop letters. Its digits never change protein to nucleotide there. They
# change the database for the prefixes that databases share (`SHARED_PREFIX`); a word without a type is refused then.
ACCESSION = re.compile(rb"[A-Za-z]{1,9}_?[0-9]{5,}|[A-Z][0-9][A-Z0-9]{3}[0-9](?:[A-Z][A-Z0-9]{2}[0-9])?")
SHARED_PREFIX = re.compile(rb"[LMN][0-9]{5}", re.IGNORECASE)
VERSION = re.compile(rb"\.[0-9]+$")
PDB_WORD = re.compile(rb"([0-9][A-Za-z0-9]{3})(?:_[A-Za-z0-9]{1,4})?")


def id_cores(word: bytes) -> list[tuple[int, int, str]]:
    """The parts of a definition line's first word that get new text: (start, end, kind) of `ID_FIELDS`. A version stays,
    and so do a PDB chain, the name of a `gnl` database and the bars. A word that is no Seq-id is one `free` part."""
    fields = word.split(b"|")
    if len(fields) == 1:
        if match := PDB_WORD.fullmatch(word):
            return [(0, match.end(1), "free")]
        end = VERSION.search(word).start() if VERSION.search(word) else len(word)
        kind = "acc" if ACCESSION.fullmatch(word[:end]) else "num" if word.isdigit() else "free"
        if SHARED_PREFIX.fullmatch(word[:end]):
            raise Refused(f"{word.decode()}: the digits of this accession say its database")
        return [(0, end, kind)] if end else []
    starts, at = [], 0
    for text in fields:
        starts.append(at)
        at += len(text) + 1
    cores, index = [], 0
    while index < len(fields) and fields[index]:
        name = fields[index].decode("latin-1").lower()
        if name not in ID_FIELDS:
            return [(0, len(word), "free")] if index == 0 else cores
        for offset, kind in ID_FIELDS[name]:
            if index + offset >= len(fields):
                continue
            text, start = fields[index + offset], starts[index + offset]
            if name == "gnl" and fields[index + 1] == b"BL_ORD_ID":
                # The id that makeblastdb gives a record without one: its number, which stays (`read_database`).
                continue
            if (found := VERSION.search(text)) and found.start():
                text = text[:found.start()]
            if text:
                kind = "acc" if ACCESSION.fullmatch(text) else "num" if text.isdigit() and kind != "acc" else kind
                cores.append((start, start + len(text), kind))
        index += FIELD_COUNT.get(name, 3)
    return cores


@dataclass(frozen=True)
class Core:
    """One id text to rename: of `record` (the same for copies of one record), its old text and kind (`id_cores`)."""

    record: str
    old: bytes
    kind: str


def record_key(deflines: Iterable[bytes], letters: bytes) -> str:
    """The key of a record: copies (the same definition lines and letters) have one."""
    return hashlib.sha256(b"\x01".join(deflines) + b"\n" + letters.upper()).hexdigest()


def allowed(core: Core, letters: bool) -> list[bytes]:
    """The bytes that each place of a new text may hold, in byte order: the digits at a digit (no 0 at the first place
    where the old text has none there: an integer stays one of the same length), and, where `letters` or no digit is
    there, the letters of its case at a letter, but in an accession with digits, whose letters say what it is."""
    vary = not any(48 <= c < 58 for c in core.old) or (letters and core.kind != "acc")
    places = []
    for at, c in enumerate(core.old):
        if 48 <= c < 58:
            places.append(b"123456789" if at == 0 and c != 48 else b"0123456789")
        elif vary and (65 <= c < 91 or 97 <= c < 123):
            places.append(bytes(range(65, 91) if c < 91 else range(97, 123)))
        else:
            places.append(bytes([c]))
    return places


def following(places: list[bytes], before: bytes | None, down: bool) -> bytes | None:
    """The first text of `places` after `before` in byte order (before it with `down`); None when there is none.
    `before` None: the first (last) of all."""
    pick = (lambda choice: choice[-1]) if down else (lambda choice: choice[0])
    if before is None:
        return bytes(pick(choice) for choice in places)
    shared = 0
    while shared < min(len(places), len(before)) and before[shared] in places[shared]:
        shared += 1
    for at in range(shared, -1, -1):
        rest = places[at:]
        if at == len(before):
            if rest and not down:
                return before + bytes(choice[0] for choice in rest)
            continue
        if at == len(places):
            if down:
                return before[:at]
            continue
        choice = bytes(c for c in places[at] if (c < before[at] if down else c > before[at]))
        if choice:
            return before[:at] + bytes([pick(choice)]) + bytes(pick(c) for c in rest[1:])
    return None


def new_names(cores: Iterable[Core], texts: list[bytes], down: bool = False) -> dict[Core, bytes]:
    """New text for each core, in the byte order of the old ones (integers by value; equal old texts of two records in
    the order given), none of it a word of `texts` in any case; from the lowest names up, or with `down` from the
    highest down, so that the two sets differ. Letters change only where the digits alone do not suffice."""
    inputs = b"\n".join(texts).lower()
    order = {core: at for at, core in enumerate(dict.fromkeys(cores))}
    chains = [[core for core in order if (core.kind == "num") == number] for number in (True, False)]
    for letters in (False, True):
        names: dict[Core, bytes] = {}
        taken: set[bytes] = set()
        for number, chain in zip((True, False), chains):
            chain.sort(key=lambda core: (len(core.old) if number else 0, core.old, order[core]), reverse=down)
            before = None
            for core in chain:
                if number and before is not None and len(before) != len(core.old):
                    before = None
                places = allowed(core, letters)
                name = following(places, before, down)
                while name is not None and (name.lower() in taken or stands_in(name.lower(), inputs)):
                    name = following(places, name, down)
                if name is None:
                    break
                names[core] = before = name
                taken.add(name.lower())
        if len(names) == len(order):
            return names
    raise Refused("no new ids of the same form and order are left")


def is_alnum(byte: int) -> bool:
    return 48 <= byte < 58 or 65 <= byte < 91 or 97 <= byte < 123


def stands_in(name: bytes, text: bytes) -> bool:
    """Whether `name` is a word of `text`, as `put_back` reads words."""
    at = text.find(name)
    while at >= 0:
        end = at + len(name)
        if not (at and is_alnum(text[at - 1]) and is_alnum(name[0])) and not (
                end < len(text) and is_alnum(text[end]) and is_alnum(name[-1])):
            return True
        at = text.find(name, at + 1)
    return False


def put_back(data: bytes, old: dict[bytes, bytes]) -> bytes:
    """`data` with each new text (a key of `old`) that stands as a word of its own replaced by the old one."""
    if not old:
        return data
    lengths = sorted({len(name) for name in old}, reverse=True)
    first = re.compile(b"[" + b"".join(re.escape(bytes([c])) for c in sorted({name[0] for name in old})) + b"]")
    out, done = bytearray(data), 0
    for match in first.finditer(data):
        at = match.start()
        if at < done or (at and is_alnum(data[at - 1]) and is_alnum(data[at])):
            continue
        for length in lengths:
            end = at + length
            name = data[at:end]
            if name in old and not (end < len(data) and is_alnum(data[end]) and is_alnum(data[end - 1])):
                out[at:end] = old[name]
                done = end
                break
    return bytes(out)


# --- records ---


@dataclass
class Record:
    """A sequence: its definition lines (without `>`), its letters."""

    deflines: list[bytes]
    letters: bytes

    def cores(self) -> list[Core]:
        key = record_key(self.deflines, self.letters)
        return [Core(key, line[start:end], kind) for line in self.deflines
                for start, end, kind in id_cores(first_word(line))]

    def renamed(self, names: dict[Core, bytes]) -> list[bytes]:
        """The definition lines with their ids' new texts."""
        key, lines = record_key(self.deflines, self.letters), []
        for line in self.deflines:
            text = bytearray(line)
            for start, end, kind in id_cores(first_word(line)):
                text[start:end] = names[Core(key, line[start:end], kind)]
            lines.append(bytes(text))
        return lines


def first_word(line: bytes) -> bytes:
    return re.match(rb"[^\s\x01]*", line).group()


def read_fasta(data: bytes) -> list[Record]:
    records = []
    for part in re.split(rb"(?m)^>(?!\?)", data)[1:]:
        line, _, letters = part.partition(b"\n")
        records.append(Record(line.rstrip(b"\r").split(b"\x01"), b"".join(letters.split())))
    return records


def rename_fasta(data: bytes, names: dict[Core, bytes]) -> bytes:
    """The FASTA text `data` with new ids; every other byte stays."""
    records = iter(read_fasta(data))

    def line(match: re.Match) -> bytes:
        return b">" + b"\x01".join(next(records).renamed(names)) + match.group(1)

    return re.sub(rb"(?m)^>(?!\?)[^\n]*?(\r?)$", line, data)


# --- databases ---


@dataclass
class Database:
    """One database volume of a row: its path relative to LOSAT/ without extension, `p` or `n`, its records (the
    definition lines of `headers`, blastdbcmd's letters), the taxid of each definition line of each record, its files' extensions."""

    path: str
    kind: str
    records: list[Record]
    taxids: list[list[str]]
    extensions: set[str]

    @property
    def parsed(self) -> bool:
        """Whether it was made with -parse_seqids; without it a record's id is its number and NCBI finds none by name."""
        return f"{self.kind}og" in self.extensions


ALIAS_KEYS = {"TITLE", "DBLIST", "NSEQ", "LENGTH", "STATS_NSEQ", "STATS_TOTLEN", "FIRST_OID", "LAST_OID", "MAXOID",
              "MAXLEN", "MEMB_BIT", "OIDLIST", "TAXIDLIST"}


def extensions_of(base: Path) -> set[str]:
    prefix = base.name + "."
    return {name[len(prefix):] for name in os.listdir(base.parent)
            if name.startswith(prefix) and "." not in name[len(prefix):]} if base.parent.is_dir() else set()


def volumes(engine: Path, cell: str, kind: str) -> list[str]:
    """The volumes that the names of a `db` cell stand for, through alias files; paths relative to `engine`."""
    found: list[str] = []

    def walk(name: str) -> None:
        path = os.path.normpath(name)
        if path.startswith(("..", "/")) or "'" in path or '"' in path:
            raise Refused(f"the database {name!r} is no path below LOSAT/")
        base = engine / path
        if Path(f"{base}.{kind}al").is_file():
            if Path(f"{base}.{kind}db").is_file():
                raise Refused(f"the volumes of {name} share one id index")
            for line in Path(f"{base}.{kind}al").read_text(encoding="latin-1").splitlines():
                words = line.split()
                if not words or words[0].startswith("#"):
                    continue
                if words[0] not in ALIAS_KEYS:
                    raise Refused(f"the alias file of {name} has {words[0]}")
                if words[0] == "DBLIST":
                    for member in words[1:]:
                        walk(os.path.join(os.path.dirname(path), member.strip('"')))
        elif Path(f"{base}.{kind}in").is_file():
            if path not in found:
                found.append(path)
        else:
            raise Refused(f"no database files at {name}")

    for name in cell.split():
        walk(name)
    if not found:
        raise Refused("the row names no database")
    return found


def tool(command: list[str], cwd: Path, env: dict[str, str]) -> bytes:
    run = subprocess.run(command, cwd=cwd, env=env, capture_output=True, stdin=subprocess.DEVNULL, timeout=600)
    if run.returncode or (b"rror" in run.stderr and not run.stdout):
        message = run.stderr.decode("latin-1").strip().splitlines() or [f"exit {run.returncode}"]
        raise Refused(f"{Path(command[0]).name}: {message[0][:160]}")
    return run.stdout


def ber(data: bytes, at: int) -> tuple[int, object, int]:
    """The ASN.1 BER value at `at`: its tag, its content (bytes, or the values of a constructed one), where it ends."""
    tag, length = data[at], data[at + 1]
    at += 2
    if length == 0x80:
        parts = []
        while data[at:at + 2] != b"\0\0":
            part = ber(data, at)
            parts.append(part)
            at = part[2]
        return tag, parts, at + 2
    if length > 0x80:
        size = length & 0x7F
        length, at = int.from_bytes(data[at:at + size], "big"), at + size
    end = at + length
    if not tag & 0x20:
        return tag, data[at:end], end
    parts = []
    while at < end:
        parts.append(ber(data, at))
        at = parts[-1][2]
    return tag, parts, end


# NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn (`Seq-id`: the tags of its members), written as FASTA ids.
TEXT_TYPES = {4: "gb", 5: "emb", 6: "pir", 9: "ref", 12: "dbj", 13: "prf", 15: "tpg", 16: "tpe", 17: "tpd", 18: "gpp",
              19: "nat"}


def members(value: list) -> dict[int, object]:
    """The members of a BER sequence by tag number: the content of each."""
    return {tag & 0x1F: parts[0][1] for tag, parts, _ in value}


def number(content: bytes) -> bytes:
    return b"%d" % int.from_bytes(content, "big", signed=True)


def object_id(content: list) -> bytes:
    tag, parts, _ = content[0]
    return number(parts[0][1]) if tag == 0xA0 else parts[0][1]


def fasta_id(tag: int, content: list) -> bytes:
    """The FASTA text of a Seq-id of the header file."""
    kind = tag & 0x1F
    if kind == 0:
        return b"lcl|" + object_id(content)
    if kind in (1, 2, 11):
        return {1: b"bbs|", 2: b"bbm|", 11: b"gi|"}[kind] + number(content[0][1])
    parts = members(content[0][1])
    if kind in TEXT_TYPES or kind == 7:
        name = TEXT_TYPES.get(kind) or ("tr" if parts.get(2) == b"unreviewed" else "sp")
        version = b"." + number(parts[3]) if 3 in parts else b""
        return name.encode() + b"|" + parts.get(1, b"") + version + b"|" + parts.get(0, b"")
    if kind == 10:
        return b"gnl|" + parts[0] + b"|" + object_id(content[0][1][1][1])
    if kind == 14:
        chain = parts.get(3) or (bytes([int.from_bytes(parts[1], "big")]) if 1 in parts else b"")
        return b"pdb|" + parts[0] + b"|" + chain
    if kind == 8:
        # Id-pat: country [0], id [1], a choice of number [0] (granted) and app-number [1].
        granted, digits, _ = next(value for tag, value, _ in parts[1] if tag == 0xA1)[0]
        return b"|".join((b"pat" if granted == 0xA0 else b"pgp", members(parts[1])[0], digits[0][1], number(parts[0])))
    raise Refused(f"a record with an id of the ASN.1 type {kind}")


def headers(engine: Path, path: str, kind: str) -> list[list[tuple[bytes, bytes, str]]]:
    """The ids, the title and the taxid of each definition line of each record, from the header file
    (`Blast-def-line`, members title [0], seqid [1] and taxid [2]); blastdbcmd's FASTA leaves ids out."""
    index, data = ((engine / f"{path}.{kind}{which}").read_bytes() for which in ("in", "hr"))
    at = len(index) - len(index_offsets(index))
    count = struct.unpack(">i", index[at:at + 4])[0]
    offsets = struct.unpack(f">{count + 1}i", index[at + 16:at + 16 + 4 * (count + 1)])
    found = []
    try:
        for start in offsets[:-1]:
            found.append([])
            for _, line, _ in ber(data, start)[1]:
                member = members(line)
                found[-1].append((b"|".join(fasta_id(tag, content) for tag, content, _ in member[1]),
                                  member.get(0, b""), str(int.from_bytes(member.get(2, b""), "big"))))
    except (IndexError, KeyError, TypeError, ValueError, RecursionError, struct.error):
        raise Refused(f"{path}: its header file is damaged") from None
    return found


def read_database(engine: Path, path: str, kind: str, ncbi_bin: Path, env: dict[str, str]) -> Database:
    extensions = extensions_of(engine / path)
    lines = headers(engine, path, kind)
    text = tool([str(ncbi_bin / "blastdbcmd"), "-db", path, "-dbtype", {"p": "prot", "n": "nucl"}[kind], "-entry", "all",
                 "-line_length", "1000000000", "-outfmt", "%s"], engine, env)
    letters = text.split(b"\n")[:-1]
    if len(letters) != len(lines):
        raise Refused(f"{path}: blastdbcmd writes {len(letters)} of its {len(lines)} records")
    records = []
    for at, (record, sequence) in enumerate(zip(lines, letters)):
        own = b"gnl|BL_ORD_ID|%d" % at
        if any(ids.startswith(b"gnl|BL_ORD_ID|") and ids != own for ids, _, _ in record):
            raise Refused(f"{path}: record {at} is stored under the number of another")
        if f"{kind}og" not in extensions:
            if len(record) != 1 or record[0][0] != own:
                raise Refused(f"{path}: record {at} of a database without -parse_seqids has an id of its own")
            deflines = [record[0][1]]
        else:
            deflines = [ids + b" " + title if title else ids for ids, title, _ in record]
        records.append(Record(deflines, sequence))
    return Database(path, kind, records, [[taxid for _, _, taxid in record] for record in lines], extensions)


def index_offsets(data: bytes) -> bytes:
    """What follows the title, the names and the date in a database's index file: the counts and offsets."""
    version, _ = struct.unpack(">ii", data[:8])
    at = 12 if version == 5 else 8
    for _ in range(3 if version == 5 else 2):
        at += 4 + struct.unpack(">i", data[at:at + 4])[0]
    return data[at:]


def rebuilt(database: Database, names: dict[Core, bytes], engine: Path, shadow: "Shadow", ncbi_bin: Path,
            env: dict[str, str]) -> None:
    """Writes `database` with the new ids into `shadow` at its own path: makeblastdb on its records, then the files that
    the old one has, the old index file kept. Refuses a database that makeblastdb does not write as it is (another
    layout of the headers, other letters, damaged files): it was made in another way than from this FASTA."""
    kind, base = database.kind, Path(database.path)
    index = (engine / f"{base}.{kind}in").read_bytes()
    version = struct.unpack(">i", index[:4])[0]
    renamed = [record.renamed(names) for record in database.records]
    old = {name: core.old for core, name in names.items()}
    with tempfile.TemporaryDirectory(prefix="ncbi_own_db_") as directory:
        fasta = b"".join(b">" + b"\x01".join(lines) + b"\n" + record.letters + b"\n"
                         for lines, record in zip(renamed, database.records))
        Path(directory, "in.fa").write_bytes(fasta)
        command = [str(ncbi_bin / "makeblastdb"), "-in", "in.fa", "-dbtype", {"p": "prot", "n": "nucl"}[kind], "-out",
                   f"out/{base.name}", "-title", "t", "-blastdb_version", str(version)]
        if database.parsed:
            command.append("-parse_seqids")
        if f"{kind}hd" in database.extensions:
            command.append("-hash_index")
        taxids = {taxid for lines in database.taxids for taxid in lines}
        if taxids - {"0"}:
            if len(taxids) == 1:
                command += ["-taxid", *taxids]
            elif database.parsed:
                Path(directory, "taxids").write_bytes(b"".join(
                    first_word(line).rstrip(b"|") + b" " + taxid.encode() + b"\n"
                    for lines, numbers in zip(renamed, database.taxids) for line, taxid in zip(lines, numbers)
                    if taxid != "0"))
                command += ["-taxid_map", "taxids"]
            else:
                raise Refused(f"{database.path}: taxids that differ, without -parse_seqids")
        os.mkdir(Path(directory, "out"))
        tool(command, Path(directory), env)
        made = {ext: Path(directory, "out", f"{base.name}.{ext}").read_bytes()
                for ext in extensions_of(Path(directory, "out", base.name))}
        # The column files (masks) and the JSON description hold no id; they stay the old ones.
        lost = {ext for ext in database.extensions - set(made)
                if not re.fullmatch(rf"{kind}(?:[a-z][abc]|js)", ext) and ext[0] == kind}
        if lost:
            raise Refused(f"{database.path}: makeblastdb writes no {', '.join(sorted(lost))}")
        if index_offsets(made[f"{kind}in"]) != index_offsets(index):
            raise Refused(f"{database.path}: makeblastdb writes another layout from its records")
        if made[f"{kind}sq"] != (engine / f"{base}.{kind}sq").read_bytes():
            raise Refused(f"{database.path}: makeblastdb writes other sequence bytes from its records")
        made[f"{kind}in"] = index
        for ext in sorted(database.extensions & set(made) - {f"{kind}js"}):
            if not is_renamed(made[ext], (engine / f"{base}.{ext}").read_bytes(), old):
                raise Refused(f"{database.path}: makeblastdb writes another .{ext} from its records")
            shadow.write(f"{base}.{ext}", made[ext])


def is_renamed(new: bytes, original: bytes, old: dict[bytes, bytes]) -> bool:
    """Whether the database file `new` is `original` but for the ids of `old`: texts as they are or in lower case (the
    string indexes), next to any byte (a length stands before a text), and integers in the headers' ASN.1 and in the
    number index."""
    if new == original:
        return True
    if len(new) != len(original):
        return False
    texts = {**{name.lower(): text.lower() for name, text in old.items()}, **old}
    numbers = {int(name): int(text) for name, text in old.items() if name.isdigit() and int(name) < 1 << 63}
    lengths = sorted({len(name) for name in texts}, reverse=True)
    at = 0
    while at < len(new):
        if new[at] == original[at]:
            at += 1
            continue
        for start in range(at, max(-1, at - lengths[0]), -1):
            if any((text := texts.get(new[start:start + length])) is not None and start + length > at
                   and original[start:start + length] == text for length in lengths):
                at = start + next(length for length in lengths if start + length > at
                                  and texts.get(new[start:start + length]) == original[start:start + length])
                break
        else:
            for start, size in ((start, size) for size in (8, 4, 3, 2, 1) for start in range(at, at - size, -1)):
                if start >= 0 and numbers.get(int.from_bytes(new[start:start + size], "big")) == int.from_bytes(
                        original[start:start + size], "big"):
                    at = start + size
                    break
            else:
                return False
    return True


class Shadow:
    """A copy of LOSAT/ of symbolic links in a temporary directory, in which `write` puts files of its own."""

    def __init__(self, engine: Path, root: Path):
        self.engine, self.root = engine, root
        self.directories: set[str] = set()
        self.directory("")

    def directory(self, path: str) -> None:
        """Makes `path` (relative) a directory of its own, its entries links to the originals."""
        path = "" if path == "." else path
        if path in self.directories:
            return
        if path:
            self.directory(os.path.dirname(path))
            (self.root / path).unlink()
        (self.root / path).mkdir(exist_ok=True)
        for name in os.listdir(self.engine / path):
            os.symlink(self.engine / path / name, self.root / path / name)
        self.directories.add(path)

    def write(self, path: str, data: bytes) -> None:
        path = os.path.normpath(path)
        self.directory(os.path.dirname(path))
        (self.root / path).unlink(missing_ok=True)
        (self.root / path).write_bytes(data)


# --- a row ---


def query_file(row: dict[str, str]) -> str | None:
    """The FASTA file of the query cell, or None (a PSSM, an alignment, no query)."""
    cell = row["query"]
    if cell.startswith(("stdin:pipe:", "stdin:file:")):
        return cell.split(":", 2)[2]
    return None if cell.startswith(("pssm:", "pssm-gz:", "msa:", "none:", "stdin")) else cell


def own_problems(row: dict[str, str], side: str, arguments: list[str], outfmt: str) -> str | None:
    """Why `row` cannot be judged with new ids on `side`, by its cells alone (`arguments`: its extra_args; `outfmt`: its
    format's number); None when nothing speaks against it."""
    if outfmt in ID_IN_PARTS:
        return f"outfmt {outfmt} writes ids in parts or packed"
    if outfmt in NOT_PROVED:
        return f"outfmt {outfmt} is not proved"
    if row.get("files") in ("pssm-asn", "pssm-both"):
        return "a PSSM file holds the query's id in parts"
    for word in arguments:
        if word in STRATEGIES:
            return f"{word} holds the search with its ids"
        if word in ID_FILES and side != "query":
            return f"{word} names ids of the database"
    if side != "db" and query_file(row) is None:
        return "the query is no FASTA file"
    if side != "query" and row["db"].startswith("rps"):
        return "a profile database is not made of a FASTA"
    if side != "query" and not row["db"]:
        return "the row names no database"
    return None


@dataclass
class Inputs:
    """What a row's search reads, by name: the FASTA files of the sides to rename, the databases, and every text in
    which a new id must not occur."""

    fastas: dict[str, bytes] = field(default_factory=dict)
    databases: list[Database] = field(default_factory=list)
    queries: list[Record] = field(default_factory=list)
    subjects: list[Record] = field(default_factory=list)
    texts: list[bytes] = field(default_factory=list)
    unread: bool = False  # a database that cannot be read, whose ids stay


def read_inputs(row: dict[str, str], side: str, engine: Path, ncbi_bin: Path, env: dict[str, str]) -> Inputs:
    inputs = Inputs(texts=[row[key].encode() for key in ("db", "query", "extra_args", "outfmt")])
    kind = "n" if row["program"] in NUCLEOTIDE_DB else "p"
    path = query_file(row)
    if path is not None and (engine / path).is_file():
        data = (engine / path).read_bytes()
        inputs.queries = read_fasta(data)
        if side != "db":
            if not inputs.queries:
                raise Refused("the query file has no definition line")
            inputs.fastas[path] = data
    elif side != "db":
        raise Refused("no query file")
    if row["db"].startswith("subject:"):
        path = row["db"].removeprefix("subject:")
        if (engine / path).is_file():
            data = (engine / path).read_bytes()
            inputs.subjects = read_fasta(data)
            if side != "query":
                inputs.fastas[path] = data
        elif side != "query":
            raise Refused("no subject file")
    elif not row["db"].startswith("rps") and row["db"]:
        try:
            inputs.databases = [read_database(engine, name, kind, ncbi_bin, env)
                                for name in volumes(engine, row["db"], kind)]
            if len(inputs.databases) > 1 and any(database.parsed and b"gnl|BL_ORD_ID|" in line for database in
                                                 inputs.databases for r in database.records for line in r.deflines):
                raise Refused("records stored under their number in one of several databases")
        except Refused:
            if side != "query":
                raise
            inputs.unread = True
    everything = [*inputs.queries, *inputs.subjects, *(r for d in inputs.databases for r in d.records)]
    inputs.texts += [line for record in everything for line in record.deflines]
    # NCBI's own names of sequences without a parsed id.
    inputs.texts += [b"Query_%d" % (at + 1) for at in range(len(inputs.queries))]
    inputs.texts += [b"Subject_%d" % (at + 1) for at in range(len(inputs.subjects))]
    return inputs


def meeting(row: dict[str, str], inputs: Inputs, arguments: list[str]) -> bool:
    """Whether two sequences of the search may have ids that match: one id text in two records that are no copies,
    or a record with NCBI's name `Query_N` of a query. An upper bound (the types are not looked at)."""
    parsed = "-parse_deflines" in arguments
    seen: dict[bytes, str] = {}
    named = [record for database in inputs.databases if database.parsed for record in database.records]
    if parsed:
        named = [*inputs.queries, *inputs.subjects, *named]
    else:
        for at in range(len(inputs.queries)):
            seen[b"query_%d" % (at + 1)] = "query"
    for at, record in enumerate(named):
        is_query = parsed and at < len(inputs.queries)
        # A query and its copy in the database are two sequences of the search; copies in databases are one record.
        key = ("query" if is_query else "") + record_key(record.deflines, record.letters)
        for core in record.cores():
            if seen.setdefault(core.old.lower(), key) != key:
                return True
    return False


@contextlib.contextmanager
def twin(row: dict[str, str], side: str, inputs: Inputs, down: bool, engine: Path, ncbi_bin: Path,
         env: dict[str, str]) -> Iterator[tuple[Path, dict[bytes, bytes]]]:
    """A copy of LOSAT/ whose inputs of `row` have new ids on `side`, and the map from a new text to the old one."""
    records = [*(inputs.queries if side != "db" else []), *(inputs.subjects if side != "query" else []),
               *(record for database in inputs.databases if side != "query" for record in database.records)]
    names = new_names([core for record in records for core in record.cores()], inputs.texts, down)
    if not names:
        raise Refused("no record has an id")
    with tempfile.TemporaryDirectory(prefix="ncbi_own_") as directory:
        shadow = Shadow(engine, Path(directory).resolve() / "LOSAT")
        for path, data in inputs.fastas.items():
            shadow.write(path, rename_fasta(data, names))
        if side != "query":
            for database in inputs.databases:
                rebuilt(database, names, engine, shadow, ncbi_bin, env)
        for token in row["extra_args"].split():
            if token.startswith("cwd="):
                shadow.directory(os.path.normpath(token.removeprefix("cwd=")))
        yield shadow.root, {name: core.old for core, name in names.items()}


def judged_run(row: dict[str, str], side: str, inputs: Inputs, engine: Path, ncbi_bin: Path, env: dict[str, str],
               run_in: Callable[[Path], object]):
    """NCBI's run of `row` with new ids on `side` and the old ids put back (an `NcbiRun` of `run_in`, which runs the
    row's command in a copy of LOSAT/), the same from two sets of new ids; `Refused` where they differ or a message
    names an id."""
    results = []
    # The words of the report itself are no new ids either ("a", "100").
    plain = run_in(engine)
    inputs = replace(inputs, texts=[*inputs.texts, *(part for part in shown(plain) if isinstance(part, bytes))])
    for down in (False, True):
        with twin(row, side, inputs, down, engine, ncbi_bin, env) as (root, old):
            got = run_in(root)
        if put_back(got.err, old) != got.err:
            raise Refused("a message names an id")
        results.append((mapped(got, lambda data: put_back(data, old)), old))
    (first, low), (second, high) = results
    if any(high.get(name) == text for name, text in low.items()):
        raise Refused("too few new ids for two sets")
    if shown(first) != shown(second):
        raise Refused("the two sets of new ids give two outputs: " + difference(shown(first), shown(second)))
    return first


def mapped(got, change: Callable[[bytes], bytes]):
    """`got` (an `NcbiRun`) with `change` on its standard output and its master, side and PSSM files."""
    got.out = change(got.out)
    if got.written is not None:
        got.written.master = change(got.written.master) if got.written.master is not None else None
        got.written.sides = [change(data) for data in got.written.sides]
    if got.pssms is not None:
        got.pssms.files = [(name, change(data)) for name, data in got.pssms.files]
    return got


def shown(got) -> list:
    """Everything that a run wrote, to compare."""
    parts = [got.run.returncode, got.err, got.out]
    if got.written is not None:
        parts += [got.written.master, *got.written.sides]
    if got.pssms is not None:
        parts += [part for file in got.pssms.files for part in file]
    return parts


def difference(first: list, second: list) -> str:
    if first[0] != second[0] or first[0]:
        return f"exit {first[0]} {first[1][:150]!r} and {second[0]} {second[1][:150]!r}"
    for one, other in zip(first, second):
        if one != other and isinstance(one, bytes) and isinstance(other, bytes):
            for a, b in zip(one.splitlines(), other.splitlines()):
                if a != b:
                    return f"{a[:70]!r} and {b[:70]!r}"
    return "length or exit status"
