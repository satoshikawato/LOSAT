"""LOSAT's text of NCBI's frozen bytes: the one mapping of `LOSAT/src/wording.rs` (AGENTS.md rule 8).

LOSAT states its own name and version (`BLASTP (LOSAT 0.2.0)` where NCBI writes `BLASTP 2.17.0+`),
writes `LOSAT engine error:` and the other prefixes where NCBI writes `BLAST engine error:`, says
"Please refer to the LOSAT user manual." and leaves out the internals of NCBI's exception reports
(`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exceptions 12 and 14). A freeze keeps NCBI's bytes; a harness
that compares LOSAT's output or standard error with a freeze compares it with
`losat_output_bytes(freeze)` (`losat_bytes` for a message). The constants are read from
`wording.rs`, LOSAT's version from `LOSAT/Cargo.toml` and NCBI's from `LOSAT/src/lib.rs`; the rules
below are `wording.rs`'s, step for step, tried only where one can apply (`_rule_starts`);
`LOSAT/tests/fixtures/wording/samples.tsv` holds the samples that both check (`check_samples`, run on import).

On the command line (ad-hoc probes): `python3 -I LOSAT/tests/losat_wording.py map-output <file>`
writes LOSAT's bytes of NCBI's output file to standard output (`map-message` for a message).
"""

from __future__ import annotations

import hashlib
import re
import sys
from collections.abc import Iterable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORDING_RS = ROOT / "LOSAT" / "src" / "wording.rs"
LIB_RS = ROOT / "LOSAT" / "src" / "lib.rs"
CARGO_TOML = ROOT / "LOSAT" / "Cargo.toml"
SAMPLES = ROOT / "LOSAT" / "tests" / "fixtures" / "wording" / "samples.tsv"
OUTPUT_SAMPLES = SAMPLES.with_name("output_samples.tsv")
TAXDB_RS = ROOT / "LOSAT" / "src" / "seqdb" / "taxdb.rs"


def _versions() -> tuple[str, str]:
    """LOSAT's version (`CARGO_PKG_VERSION`) and NCBI's release (`ncbi_blast_release!()`)."""
    cargo = re.search(r'^\[package\][^\[]*?^version = "([^"]+)"$', CARGO_TOML.read_text(encoding="utf-8"), re.M | re.S)
    release = re.search(r'macro_rules! ncbi_blast_release \{\s*\(\) => \{\s*"([^"]+)"', LIB_RS.read_text(encoding="utf-8"))
    if cargo is None or release is None:
        raise RuntimeError(f"cannot read the versions from {CARGO_TOML} and {LIB_RS}")
    return cargo.group(1), release.group(1)


_PREFIX_NAMES = ("QUERY_OPTIONS", "ENGINE", "DATABASE", "DATABASE_CREATION", "OPTIONS", "QUERY", "INDEXED_DATABASE")


def _constants() -> dict[str, str]:
    text = WORDING_RS.read_text(encoding="utf-8")
    found = dict(re.findall(r'^pub const ([A-Z_]+): &str = "([^"\\]*)";$', text, re.M))
    serial = re.search(r"^pub const SERIAL_EXCEPTION_CLASSES: &\[&str\] = &\[([^\]]*)\];$", text, re.M)
    names = ["USER_MANUAL_FOOTER", "NCBI_USER_MANUAL_FOOTER", "NCBI_EXCEPTION_HEADER", "NCBI_POSITION", "POSITION",
             "RPSBPROC_TITLE", "NCBI_RPSBPROC_VERSION"]
    names += [f"{ncbi}{name}_ERROR" for name in _PREFIX_NAMES for ncbi in ("", "NCBI_")]
    missing = [name for name in names if name not in found]
    if missing or serial is None:
        raise RuntimeError(f"{WORDING_RS}: cannot read {missing or ['SERIAL_EXCEPTION_CLASSES']}")
    found["SERIAL_EXCEPTION_CLASSES"] = ",".join(re.findall(r'"([A-Za-z_]+)"', serial.group(1)))
    return found


_C = _constants()


def _rust_string(literal: str) -> bytes:
    """The bytes of a Rust string literal's body (the escapes `\\`, `\"`, `\n` and `\t`)."""
    out = re.sub(r'\\(.)', lambda m: {"\\": "\\", '"': '"', "n": "\n", "t": "\t"}[m.group(1)], literal)
    return out.encode()


def _internal_names() -> list[tuple[bytes, bytes]]:
    """`wording::INTERNAL_NAMES`: NCBI's texts that name NCBI's C++ Toolkit and LOSAT's words for each,
    section by section in the table's order."""
    text = WORDING_RS.read_text(encoding="utf-8")
    table = re.search(r"^const INTERNAL_NAMES: \[&\[\(&str, &str\)\]; \d+\] = \[([^\]]*)\];$", text, re.M)
    if table is None:
        raise RuntimeError(f"{WORDING_RS}: cannot read INTERNAL_NAMES")
    pairs = []
    for name in re.findall(r"[A-Z_]+", table.group(1)):
        section = re.search(rf"^const {name}: &\[\(&str, &str\)\] = &\[(.*?)\];$", text, re.M | re.S)
        if section is None:
            raise RuntimeError(f"{WORDING_RS}: cannot read the section {name} of INTERNAL_NAMES")
        literals = [_rust_string(lit) for lit in re.findall(r'"((?:[^"\\]|\\.)*)"', section.group(1))]
        if len(literals) % 2:
            raise RuntimeError(f"{WORDING_RS}: the section {name} of INTERNAL_NAMES holds an odd number of texts")
        pairs += list(zip(literals[::2], literals[1::2]))
    return pairs


def _short_btd() -> bytes:
    """`SHORT_BTD` of taxdb.rs: how LOSAT's warning of a `taxdb.btd` shorter than its `taxdb.bti` says begins."""
    found = re.search(r'^const SHORT_BTD: &str =\s*"([^"\\]*)";$', TAXDB_RS.read_text(encoding="utf-8"), re.M)
    if found is None:
        raise RuntimeError(f"{TAXDB_RS}: cannot read SHORT_BTD")
    return found.group(1).encode()


# NCBI's post at each lookup of the last taxid of such a taxonomy database, and LOSAT's one warning a run.
NCBI_OFFSET_POST = re.compile(rb"Error: (?:\[[a-z0-9_]+\] )?Error: Offset error at end of taxdb file\.\n")
SHORT_BTD_WARNING = re.compile(rb"Warning: (?:\[[a-z0-9_]+\] )?" + re.escape(_short_btd()) + rb"[^\n]*\n")


# One message of a BLAST archive in ASN.1 text (a `Blast4-error`), and the archive's list of them.
ARCHIVED = rb'    \{\n      code \d+,\n      message "((?:[^"]|"")*)"\n    \},?\n'
ARCHIVED_LIST = re.compile(rb",\n  messages \{\n((?:" + ARCHIVED + rb")+)  \}(?=\n)")


def _without_archived(output: bytes, post: re.Pattern) -> tuple[bytes, int]:
    """`output` without the messages in its BLAST archives that are `post`, and their number. A list left empty goes, as
    an archive without messages has none."""
    dropped = 0

    def kept(found: re.Match) -> bytes:
        nonlocal dropped
        entries = [entry.group(0).rstrip(b",\n") for entry in re.finditer(ARCHIVED, found.group(1))
                   if not post.fullmatch(entry.group(1).replace(b"\n", b"") + b"\n")]
        dropped += len(re.findall(ARCHIVED, found.group(1))) - len(entries)
        return b",\n  messages {\n" + b",\n".join(entries) + b"\n  }" if entries else b""

    return ARCHIVED_LIST.sub(kept, output), dropped


def without_short_btd(ncbi: bytes, losat: bytes) -> tuple[bytes, bytes]:
    """`ncbi` (frozen, in LOSAT's words) without its posts of a `taxdb.btd` that is shorter than `taxdb.bti` says, and
    `losat` without the one warning that stands for them all: neither their number nor their place is compared (AGENTS.md
    rule 3, damaged input). As they are, so that they differ, unless NCBI posts and LOSAT warns once. The same for the
    messages of the BLAST archives in them, by themselves: NCBI's archives hold a post each, LOSAT's the warning once."""
    (ncbi_rest, posts), (losat_rest, warnings) = (_without_archived(ncbi, NCBI_OFFSET_POST),
                                                  _without_archived(losat, SHORT_BTD_WARNING))
    if posts and warnings == 1:
        ncbi, losat = ncbi_rest, losat_rest
    if NCBI_OFFSET_POST.search(ncbi) and len(SHORT_BTD_WARNING.findall(losat)) == 1:
        return NCBI_OFFSET_POST.sub(b"", ncbi), SHORT_BTD_WARNING.sub(b"", losat)
    return ncbi, losat


INTERNAL_NAMES = _internal_names()
USER_MANUAL_FOOTER = _C["USER_MANUAL_FOOTER"].encode()
NCBI_USER_MANUAL_FOOTER = _C["NCBI_USER_MANUAL_FOOTER"].encode()
_HEADER = _C["NCBI_EXCEPTION_HEADER"].encode()
_NCBI_POSITION = _C["NCBI_POSITION"].encode()
_POSITION = _C["POSITION"].encode()
_SERIAL = {name.encode() for name in _C["SERIAL_EXCEPTION_CLASSES"].split(",")}
LOSAT_CRATE_VERSION, NCBI_RELEASE = _versions()
# `losat_version!()`, `report_version!()` and `NCBI_VERSION` (`crate::NCBI_BLAST_VERSION`) of wording.rs.
LOSAT_VERSION = f"LOSAT {LOSAT_CRATE_VERSION}".encode()
VERSION_NUMBER = LOSAT_CRATE_VERSION.encode()  # `wording::VERSION_NUMBER`
REPORT_VERSION = b"(" + LOSAT_VERSION + b")"
NCBI_VERSION = f"{NCBI_RELEASE}+".encode()
# `wording::VERSION_LINE_SUFFIX`: what follows NCBI's version on the first line of `-version`
# (`blastn: 2.17.0+ compatible (LOSAT 0.2.0)`; the Owner 2026-12-10 「Q-VERLINE=A」).
VERSION_LINE_SUFFIX = b" compatible " + REPORT_VERSION
ERROR_PREFIXES = [(_C[f"NCBI_{name}_ERROR"].encode(), _C[f"{name}_ERROR"].encode()) for name in _PREFIX_NAMES]
QUERY_ERROR = _C["QUERY_ERROR"].encode()  # `wording::QUERY_ERROR`, the query reader's prefix
_RPSBPROC_TITLE = _C["RPSBPROC_TITLE"].encode()
_NCBI_RPSBPROC_BANNER = _RPSBPROC_TITLE + b" v" + _C["NCBI_RPSBPROC_VERSION"].encode()


def _digits(text: bytes, i: int) -> int | None:
    j = i
    while j < len(text) and text[j : j + 1].isdigit():
        j += 1
    return j if j > i else None


def _literal(text: bytes, i: int, expected: bytes) -> int | None:
    return i + len(expected) if text.startswith(expected, i) else None


def _tag(text: bytes, i: int) -> tuple[int, bytes] | None:
    """The end of `(<class>::<code>) ` at `i` and of the function after it (`<function>() - `, or
    `<module>:: - ` without a function), with `<code>` (`wording::tag`)."""
    j = _literal(text, i, b"(")
    if j is None:
        return None
    k = j
    while k < len(text) and (text[k : k + 1].isalnum() and text[k] < 128 or text[k : k + 1] == b"_"):
        k += 1
    name = text[j:k]
    if not (name.endswith(b"Exception") or name in _SERIAL):
        return None
    k = _literal(text, k, b"::")
    if k is None:
        return None
    code_start = k
    close = [p for p in (text.find(b")", k), text.find(b"\n", k)) if p >= 0]
    if not close:
        return None
    code_end = min(close)
    code = text[code_start:code_end]
    k = _literal(text, code_end, b")")
    if k is None:
        return None
    if k == len(text) or text[k : k + 1] == b"\n":
        return k, code
    if text[k : k + 1] != b" ":
        return None
    k += 1
    f = k
    while f < len(text) and (text[f : f + 1].isalnum() and text[f] < 128 or text[f : f + 1] in (b"_", b":", b"~", b"{", b"}")):
        f += 1
    if f > k:
        if text[k:f].endswith(b"::operator") and text.startswith(b"()", f):
            f += 2
        end = _literal(text, f, b"() - ")
        if end is None and text[k:f].endswith(b"::"):
            end = _literal(text, f, b" - ")
        if end is not None:
            k = end
        else:
            end = _literal(text, f, b"() -")
            if end is not None and (end == len(text) or text[end : end + 1] == b"\n"):
                k = end
    return k, code


def _place(text: bytes, i: int) -> tuple[int, bytes] | None:
    """The end of `T<thread> "<file>", line <n>: <severity>: ` at `i` and of its tag, with `<code>`."""
    j = _digits(text, i + 1)
    j = j and _literal(text, j, b' "')
    if j is None:
        return None
    close = [p for p in (text.find(b'"', j), text.find(b"\n", j)) if p >= 0]
    if not close:
        return None
    j = _literal(text, min(close), b'", line ')
    j = j and _digits(text, j)
    j = j and _literal(text, j, b": ")
    if j is None:
        return None
    w = j
    while w < len(text) and text[w : w + 1].isalpha() and text[w] < 128:
        w += 1
    if w == j:
        return None
    j = _literal(text, w, b": ")
    return None if j is None else _tag(text, j)


def _keep_code_if_empty(out: bytearray, text: bytes, i: int, code: bytes) -> int:
    """`wording::keep_code_if_empty`: keep `code` when the message body after a removed tag or place
    is empty on its line, and return the new index."""
    j = i
    while j < len(text) and text[j : j + 1] == b" ":
        j += 1
    next_place = text.startswith(b"T", j) and _place(text, j) is not None
    if j == len(text) or text[j : j + 1] == b"\n" or next_place:
        if code:
            out += code
            if next_place:
                out += b" "
        return j
    return i


def _glue(out: bytearray) -> None:
    """`wording::glue`: `: ` in place of a removed report or tag inside a line."""
    kept = out.rstrip(b" ")
    if kept and kept[-1:] not in (b":", b"\n"):
        if out.endswith(b" "):
            out.pop()
        out += b": "


_BER_VISIBLE_STRING = 0x1A  # `wording::BER_VISIBLE_STRING`: a binary archive's VisibleString tag
IDENT_GROWTH = len(LOSAT_VERSION) - len(NCBI_VERSION)  # `wording::IDENT_GROWTH`
_BYTE_POSITION = b"byte "  # `wording::BYTE_POSITION`
# `wording::archive_stream_position`: a position of a binary archive's stream, whose trace names the
# archive: a replaced char's post, the stream's error post, its exception (NCBI's words, with its place).
_ARCHIVE_BYTE_POST = re.compile(
    rb"(Blast4-(?:archive|request)[A-Za-z0-9._-]*\nBad char \[0x[0-9A-F]+\] in string at byte )(\d+)"
    rb"|(CObjectOStream: error at byte )(\d+)(?=: Blast4-(?:archive|request))"
    rb"|(CObjectOStreamAsnBinary::[A-Za-z0-9_]*\(\) - byte )(\d+)(?=: [^\n]* \( at Blast4-(?:archive|request))")
_BER_SEQUENCE = 0x30  # `wording::BER_SEQUENCE`
_BER_INDEFINITE_LENGTH = 0x80  # `wording::BER_INDEFINITE_LENGTH`


def _move_positions(text: bytes, by: int) -> bytes:
    """`wording::archive_positions`: each position of a binary archive's stream moved by `by`."""
    def moved(m: re.Match) -> bytes:
        lead, number = next((m.group(i), m.group(i + 1)) for i in (1, 3, 5) if m.group(i) is not None)
        return lead + str(int(number) + by).encode()
    return _ARCHIVE_BYTE_POST.sub(moved, text) if _BYTE_POSITION in text else text


def _ber_length(length: int) -> bytes:
    """`report::serial::asn_ber::write_length`: one byte up to 127, else 0x80 + count and the fewest bytes."""
    if length <= 127:
        return bytes([length])
    body = length.to_bytes((length.bit_length() + 7) // 8, "big")
    return bytes([0x80 + len(body)]) + body


def _after_program_name(out: bytearray) -> bool:
    """`wording::after_program_name`: `out` ends with a program's name in capitals and a space."""
    if not out.endswith(b" "):
        return False
    j = len(out) - 1
    while j > 0 and (chr(out[j - 1]).isascii() and (chr(out[j - 1]).isalnum() or out[j - 1] in b"_-")):
        j -= 1
    word = bytes(out[j : len(out) - 1])
    return any(65 <= b <= 90 for b in word) and not any(97 <= b <= 122 for b in word)


_XMLHELP_VERSION = re.compile(rb"<version>([0-9.]+)</version>")


_XMLHELP_HEAD = re.compile(rb'(?:\A|[\n ])<program type="[^\n<>]*">[\n ]<name>[^<\n]*</name>[\n ]\Z')


def _xmlhelp_version(out: bytearray, text: bytes, i: int) -> int | None:
    """`wording::xmlhelp_version`: the end of `<version>V</version>` at `i` when `out` ends with the
    lines `<program type="...">` and `<name>...</name>` (each line feed a space in a collapsed message)."""
    if not (out.endswith(b"</name>\n") or out.endswith(b"</name> ")) or not _XMLHELP_HEAD.search(bytes(out)):
        return None
    m = _XMLHELP_VERSION.match(text, i)
    return m.end() if m else None


# The start of a byte post (`wording::quoted_piece`).
_BAD_CHAR_START = b"Bad char [0x"
_BAD_CHAR_LINE = re.compile(re.escape(_BAD_CHAR_START) + rb"([0-9A-F]{1,2})\] in string at (?:line|byte) [0-9]+[\n ]")


def _quoted_piece(text: bytes, i: int) -> int | None:
    """The end of a byte post's line and of the piece it quotes at `i`, when the piece (up to the next
    line end) holds the byte (`wording::quoted_piece`), or None."""
    m = _BAD_CHAR_LINE.match(text, i)
    if not m:
        return None
    end = text.find(b"\n", m.end())
    end = len(text) if end < 0 else end
    return end if int(m.group(1), 16) in text[m.end():end] else None


# NCBI's FASTA reader's warnings that quote a gap line's modifier value or name (`wording::GAP_MODIFIER_POSTS`).
_GAP_MODIFIER_POSTS = (b"Unknown gap-type: ", b"Unknown linkage-evidence: ", b"Unknown gap modifier name(s): ")


def _quoted_modifier(text: bytes, i: int) -> int | None:
    """The end of a FASTA reader's warning at `i` that quotes a gap modifier, up to the end of its line
    (`wording::quoted_modifier`), or None."""
    post = next((post for post in _GAP_MODIFIER_POSTS if text.startswith(post, i)), None)
    if post is None:
        return None
    end = text.find(b"\n", i + len(post))
    return len(text) if end < 0 else end


def _kept_piece(text: bytes, i: int, before: bytes) -> int | None:
    """The end of the piece at `i` that a message quotes from the input and that stays as it is, with
    `before` the byte written before it (empty at the start; `wording::kept_piece`), or None."""
    if text.startswith(b"B", i) and before in (b"", b"\n", b" "):
        return _quoted_piece(text, i)
    if text.startswith(b"U", i):
        return _quoted_modifier(text, i)
    return None


# Where a kept piece can start: built from the starts above, so that each is spelled once.
_KEPT_PIECE_START = re.compile(b"|".join(re.escape(start) for start in (_BAD_CHAR_START, *_GAP_MODIFIER_POSTS)))


def _outside_kept(text: bytes) -> list[tuple[bool, bytes]]:
    """`text` cut into its parts, each with whether it is a piece that a message quotes from the input
    (`_kept_piece`): such a piece is the same in NCBI's and in LOSAT's words."""
    parts: list[tuple[bool, bytes]] = []
    at = 0
    for m in _KEPT_PIECE_START.finditer(text):
        if m.start() < at:
            continue
        end = _kept_piece(text, m.start(), text[m.start() - 1 : m.start()])
        if end is not None:
            parts += [(False, text[at : m.start()]), (True, text[m.start() : end])]
            at = end
    return parts + [(False, text[at:])]


# NCBI's serial getters (`wording::serial_getter`, rule S): `C<Type>::Get<Variant>(): ` before the choice's or
# the member's sentence, the class spelling the ASN.1 type (and, for a member, the method spelling the member). The
# class of a choice may be nested (`CUser_field::C_Data`, the type `User-field.data`); the type of a member is a name
# without `.`.
_SERIAL_GETTER = re.compile(rb"C([A-Za-z0-9_]*(?:::C_[A-Za-z0-9_]*)*)::Get([A-Z][A-Za-z0-9_]*)\(\): "
                            rb"(Invalid choice selection: |Attempt to get unassigned member )([A-Za-z0-9-]*)::")
_ASN1_NAME = re.compile(rb"[A-Za-z0-9-]*")
_MEMBER_NAME = re.compile(rb"[a-z0-9-]*")
_LOSAT_CHOICE = re.compile(rb"Invalid choice selection: ([A-Za-z0-9-]+)::([A-Za-z0-9.-]*)\.(not set|[a-z0-9-]*) "
                           rb"\(expected ([A-Za-z0-9-]+)\)")
_LOSAT_UNASSIGNED = re.compile(rb"(?<!\(\): )Attempt to get unassigned member ([A-Za-z0-9-]+)::([A-Za-z0-9-]*)\.([a-z0-9-]+)")


def serial_identifier(name: bytes) -> bytes:
    """NCBI's C++ spelling of an ASN.1 type or member name (`wording::serial_identifier`, `SPrintIdentifier`):
    `_` for `-`, the first letter and the one after each `.` in capitals, `::C_` for each `.`, and a name that ends
    in `.E` after another `.` without the `.E`, its last `.` before it `::C_E_`."""
    size, e_pos = len(name), -1
    if size > 2 and name.endswith(b".E"):
        e_pos = name.rfind(b".", 0, size - 2)
        if e_pos >= 0:
            size -= 2
    out, capitalize = bytearray(), True
    for i, c in enumerate(name[:size]):
        if c == ord("."):
            out += b"::C_E_" if i == e_pos else b"::C_"
            capitalize = True
            continue
        c = bytes([ord("_") if c == ord("-") else c])
        out += c.upper() if capitalize else c
        capitalize = False
    return bytes(out)


def _serial_getter(text: bytes, i: int) -> tuple[int, bytes] | None:
    """The end of the message of an NCBI serial getter at `i` and LOSAT's words for it
    (`wording::serial_getter`), or None."""
    m = _SERIAL_GETTER.match(text, i)
    if m is None or not m.group(4):
        return None
    cls, getter, at = m.group(1), m.group(2), m.end()
    if m.group(3) == b"Attempt to get unassigned member ":
        type_end = _ASN1_NAME.match(text, at).end()
        if text[type_end : type_end + 1] != b".":
            return None
        member = _MEMBER_NAME.match(text, type_end + 1).group(0)
        if not member or cls != serial_identifier(text[at:type_end]) or getter != serial_identifier(member):
            return None
        return m.start(3), b""
    # The choice's type: the shortest `<Type>(.<member>)*` that the class spells.
    type_end = at
    while True:
        type_end = _ASN1_NAME.match(text, type_end).end()
        if text[type_end : type_end + 1] != b".":
            return None
        if serial_identifier(text[at:type_end]) == cls:
            break
        type_end += 1
    end = type_end + 1 + (len(b"not set") if text.startswith(b"not set", type_end + 1)
                          else len(_MEMBER_NAME.match(text, type_end + 1).group(0)))
    variant = getter[:1].lower() + getter[1:].replace(b"_", b"-")
    return end, text[m.start(3) : end] + b" (expected " + variant + b")"


def _internal_name_starts(text: bytes) -> dict[int, tuple[bytes, bytes]]:
    """Each position of `text` where an NCBI text of `INTERNAL_NAMES` starts, with the first such entry
    of the table (`wording::internal_name`)."""
    starts: dict[int, tuple[bytes, bytes]] = {}
    for pair in INTERNAL_NAMES:
        at = text.find(pair[0])
        while at >= 0:
            starts.setdefault(at, pair)
            at = text.find(pair[0], at + 1)
    return starts


# The letters of a program's name at the start of the first line of `-version` (`version_line_head`).
_VERSION_LINE_NAME = frozenset(b"abcdefghijklmnopqrstuvwxyz0123456789_-.")


def _version_line_head(out: bytearray) -> bool:
    """Whether `out` ends with the start of the first line of `-version`, `<program>: ` at the start of a
    line (`wording::version_line_head`)."""
    if not out.endswith(b": "):
        return False
    line = bytes(out[:-2]).rsplit(b"\n", 1)[-1]
    return bool(line) and all(byte in _VERSION_LINE_NAME for byte in line)


# The texts that a rule of `losat_bytes` replaces or reads first, and the starts of the rules that read a pattern:
# the getter of a serial class, a place (`_place`) and a tag (`_tag`). `_rule_starts` looks for them.
_RULE_TEXTS = (NCBI_VERSION, *(ncbi for ncbi, _ in ERROR_PREFIXES), _NCBI_RPSBPROC_BANNER, b"<version>",
               NCBI_USER_MANUAL_FOOTER, _HEADER, _NCBI_POSITION, _BAD_CHAR_START, *_GAP_MODIFIER_POSTS)
_RULE_PATTERNS = ((b"::Get", re.compile(rb"C(?=[A-Za-z0-9_]*(?:::C_[A-Za-z0-9_]*)*::Get)")),
                  (b'", line ', re.compile(rb'T(?=[0-9]+ ")')),
                  (b"::", re.compile(rb"\((?=[A-Za-z0-9_]+::)")))


def _rule_starts(text: bytes, names: dict[int, tuple[bytes, bytes]]) -> list[int]:
    """Every position of `text` where a rule of `losat_bytes` can apply, in order; no rule applies at any other
    (`test_db_search_fixtures.py` `LosatWordsTests` compares the mapping with that of every position)."""
    starts = set(names)
    for needle in _RULE_TEXTS:
        at = text.find(needle)
        while at >= 0:
            starts.add(at)
            at = text.find(needle, at + 1)
    for needle, pattern in _RULE_PATTERNS:
        if needle in text:
            starts.update(m.start() for m in pattern.finditer(text))
    return sorted(starts)


def losat_bytes(text: bytes) -> bytes:
    """LOSAT's text of NCBI's `text` (`wording::losat_bytes`)."""
    names = _internal_name_starts(text)
    starts = _rule_starts(text, names)
    return _mapped_at(text, names, starts) if starts else text


def _mapped_at(text: bytes, names: dict[int, tuple[bytes, bytes]], starts: Iterable[int]) -> bytes:
    """`losat_bytes` with the rules tried at `starts` alone (in order), the bytes between copied as they are."""
    out = bytearray()
    i = 0
    for start in starts:
        if start < i:
            continue
        out += text[i:start]
        i = _apply_rule(out, text, start, names)
    out += text[i:]
    return bytes(out)


def _apply_rule(out: bytearray, text: bytes, i: int, names: dict[int, tuple[bytes, bytes]]) -> int:
    """One step of `wording::losat_bytes` at `i`: writes to `out` what the first rule that applies gives, or the
    byte at `i` where none does, and returns the index after what it read."""
    # The piece that a byte's post or a gap line's warning quotes (the input's bytes) is copied as it is.
    end = _kept_piece(text, i, out[-1:])
    if end is not None:
        out += text[i:end]
        return end
    name = names.get(i)
    if name is not None:
        out += name[1]
        return i + len(name[0])
    getter = _serial_getter(text, i) if text.startswith(b"C", i) else None
    if getter is not None:
        out += getter[1]
        return getter[0]
    if text.startswith(NCBI_VERSION, i) and out.endswith(bytes([_BER_VISIBLE_STRING, len(NCBI_VERSION)])):
        out[-1] = len(LOSAT_VERSION)
        out += LOSAT_VERSION
        return i + len(NCBI_VERSION)
    # The first line of `-version`: NCBI's version stays, LOSAT's words follow it; a line that has them
    # already is LOSAT's.
    if text.startswith(NCBI_VERSION, i) and _version_line_head(out):
        after = i + len(NCBI_VERSION)
        if text.startswith(VERSION_LINE_SUFFIX, after):
            out += text[i : after + len(VERSION_LINE_SUFFIX)]
            return after + len(VERSION_LINE_SUFFIX)
        if after == len(text) or text[after] in b" \t\n\x0c\r":
            out += NCBI_VERSION + VERSION_LINE_SUFFIX
            return after
    if text.startswith(NCBI_VERSION, i) and (not out or out[-1:] in (b"\n", b"\t", b'"', b">", b":", b" ")):
        out += REPORT_VERSION if _after_program_name(out) else LOSAT_VERSION
        return i + len(NCBI_VERSION)
    prefix = next((pair for pair in ERROR_PREFIXES if text.startswith(pair[0], i)), None)
    if prefix is not None:
        out += prefix[1]
        return i + len(prefix[0])
    if text.startswith(_NCBI_RPSBPROC_BANNER, i):
        out += _RPSBPROC_TITLE + b" " + REPORT_VERSION
        return i + len(_NCBI_RPSBPROC_BANNER)
    if text.startswith(b"<", i):
        end = _xmlhelp_version(out, text, i)
        if end is not None:
            out += b"<version>" + VERSION_NUMBER + b"</version>"
            return end
    if text.startswith(NCBI_USER_MANUAL_FOOTER, i):
        out += USER_MANUAL_FOOTER
        return i + len(NCBI_USER_MANUAL_FOOTER)
    if text.startswith(_HEADER, i):
        j = i + len(_HEADER)
        while j < len(text) and text[j] in b" \n":
            j += 1
        if j > i + len(_HEADER):
            found = _place(text, j) if text.startswith(b"T", j) else None
            if found is not None:
                end, code = found
                if out and out[-1:] not in (b" ", b"\n", b":"):
                    _glue(out)
                return _keep_code_if_empty(out, text, end, code)
    if text.startswith(b"T", i) and out.endswith(b" "):
        found = _place(text, i)
        if found is not None:
            end, code = found
            return _keep_code_if_empty(out, text, end, code)
    if text.startswith(b"(", i):
        found = _tag(text, i)
        if found is not None:
            end, code = found
            _glue(out)
            return _keep_code_if_empty(out, text, end, code)
    if text.startswith(_NCBI_POSITION, i):
        out += _POSITION
        return i + len(_NCBI_POSITION)
    out.append(text[i])
    return i + 1


_ASN_TEXT_RS = ROOT / "LOSAT" / "src" / "report" / "serial" / "asn_text.rs"
_STRING_WRAP = int(re.search(r"^const STRING_WRAP: usize = (\d+);$", _ASN_TEXT_RS.read_text(encoding="utf-8"), re.M).group(1))
_ARCHIVE_MESSAGE = b'message "'


def visible_string_line(line: bytes, value: bytes) -> bytes:
    """`asn_text::visible_string_line`: `line` and the VisibleString `value` after it, wrapped as
    LOSAT's ASN.1 text writer wraps them (`write_string`, `put_eol_at_word_end`)."""
    out = bytearray(b"\n" + line)
    line_length = len(line)

    def put(data: bytes) -> None:
        nonlocal line_length
        out.extend(data)
        line_length += len(data)

    def eol_at_word_end(limit: int) -> None:
        nonlocal line_length
        line_pos = line_length
        pos = len(out)
        good_place = False
        while pos > 0 and line_pos > 0:
            pos -= 1
            line_pos -= 1
            byte = out[pos]
            if line_pos <= limit and byte in b" \t\n\x0b\x0c\r'":
                good_place = True
                break
            if byte in b'\n"':
                break
        if pos > 0 and out[pos - 1] == 0x0A:
            good_place = False
        if not good_place:
            if line_pos < limit:
                pos += limit - line_pos
            while pos > 0 and out[pos - 1] == 0x22:
                pos -= 1
            if pos == 0:
                while pos < len(out) and out[pos] == 0x22:
                    pos += 1
        count = len(out) - pos
        out.insert(pos, 0x0A)
        line_length = count

    put(b'"')
    for byte in value:
        if line_length > _STRING_WRAP:
            eol_at_word_end(_STRING_WRAP)
        put(bytes([byte]))
        if byte == 0x22:
            put(b'"')
    put(b'"')
    return bytes(out[1:])


def _asn_string(text: bytes, quote: int) -> tuple[bytes, int] | None:
    value = bytearray()
    i = quote + 1
    while i < len(text):
        byte = text[i]
        if byte == 0x22 and text[i + 1 : i + 2] == b'"':
            value += b'"'
            i += 2
        elif byte == 0x22:
            return bytes(value), i + 1
        elif byte == 0x0A:
            i += 1
        else:
            value.append(byte)
            i += 1
    return None


def losat_output_bytes(output: bytes) -> bytes:
    """`wording::losat_output_bytes`: a whole output (standard output, an `-out` file, or both
    merged), each position of a binary archive's stream moved by IDENT_GROWTH first
    (`wording::archive_positions`), whose ASN.1 text archive messages are mapped and wrapped again,
    and the VisibleStrings of a binary archive that starts it written again with their lengths
    (`wording::ber_archive`)."""
    return _output_mapping(output, True)


def _output_mapping(output: bytes, positions: bool) -> bytes:
    """`wording::output_mapping`."""
    archive = _ber_archive(output, positions)
    if archive is None:
        return _moved_words(output, positions, _text_archive_words)
    out, end = archive
    return out + _moved_words(output[end:], positions, _text_archive_words)


def _moved_words(text: bytes, positions: bool, words) -> bytes:
    """`wording::moved_words` (`wording::archive_positions`: the positions of a binary archive's stream and
    the write faults of an error archive)."""
    return words(_error_archive_faults(_move_positions(text, IDENT_GROWTH), _same, losat_bytes) if positions else text)


# `wording::error_archive_fault`: NCBI's post (802.5) of a write fault outside every object, here of an
# ASN.1 text error archive written into a failed report stream, at the bytes of the archive.
_EMPTY_STACK_FAULT = re.compile(rb"(CObjectOStream: error at byte )(\d+)(?=: stack is empty: write fault)")
_FAILED_WRITE = b"BLAST failed to write output"  # `wording::FAILED_WRITE`
# `report::diag_log::severity_header`: eDiag_Warning 1, eDiag_Error 2, eDiag_Critical 3.
_SEVERITY_HEADERS = ((b"Warning: ", 1), (b"Error: ", 2), (b"Critical: ", 3))


def _same(text: bytes) -> bytes:
    return text


def _sanitize(text: bytes) -> bytes:
    """`report::diag_log::sanitize`: a printable ASCII byte stays, any other becomes a space, runs of
    spaces become one, the spaces at both ends go."""
    return re.sub(rb" +", b" ", bytes(b if 0x20 <= b <= 0x7E else 0x20 for b in text)).strip(b" ")


def _saved_posts(text: bytes) -> list[tuple[int, bytes]]:
    """`wording::saved_posts`: the messages of the posts of standard error `text` (whole lines)."""
    posts: list[tuple[int, bytearray]] = []
    for line in text.split(b"\n")[:-1]:
        header = next((severity for name, severity in _SEVERITY_HEADERS if line.startswith(name)), None)
        if posts and header is None and line != _FAILED_WRITE:
            posts[-1][1].extend(b"\n" + line)
        else:
            posts.append((2 if header is None else header, bytearray(line)))
    return [(code, _sanitize(bytes(post))) for code, post in posts]


# The size of the output buffer of NCBI's object streams at first (`report::serial::out_buffer`, `COStreamBuffer`).
_OUT_BUFFER_SIZE = 4096


def _error_archive_fault(messages: list[tuple[int, bytes]]) -> int | None:
    """The fault of the ASN.1 text error archive of `messages` (`report::archive::writer::write_error_document`,
    `error_archive_pieces`): the bytes of its buffer's first write, as `wording::error_archive_fault` takes them
    (`first.size + first.leave`). An archive whose document (the archive without its separator) fits the buffer is
    written whole by that write, so the fault is the document's length (the Rust test
    `an_error_archive_that_fits_the_buffer_faults_at_its_document` holds the two to it). A larger one's first write
    ends where a call of the buffer does not fit, which this module does not follow (`out_buffer`'s model has one
    owner, in Rust): None, no fault is placed, so the number stays as it is and the comparison shows it (no frozen
    file holds such an archive)."""
    out = (b'Blast4-archive ::= {\n  request {\n    body get-request-info {\n      request-id "Error"\n    }\n'
           b"  },\n  results {\n  }")
    if messages:
        out += b",\n  messages {\n" + b",\n".join(
            b"    {\n      code %d,\n" % code + visible_string_line(b"      message ", text) + b"\n    }"
            for code, text in messages) + b"\n  }"
    document = len(out) + len(b"\n}")
    return document if document <= _OUT_BUFFER_SIZE else None


def _error_archive_faults(text: bytes, words, moved_words) -> bytes:
    """`wording::error_archive_fault`: each write fault of an error archive whose fault the archive of the
    last posts before it, in `words`, puts at its number, moved to the fault of their archive in
    `moved_words` (LOSAT's from NCBI's: `_same`, `losat_bytes`; NCBI's from LOSAT's: `losat_bytes`, `_same`)."""
    if b"stack is empty: write fault" not in text:
        return text

    def moved(m: re.Match) -> bytes:
        n = int(m.group(2))
        posts = _saved_posts(text[:text.rfind(b"\n", 0, m.start()) + 1])
        for count in range(1, len(posts) + 1):
            run = posts[-count:]
            at = _error_archive_fault([(code, words(post)) for code, post in run])
            if at is None or at > n:
                break
            if at == n:
                to = _error_archive_fault([(code, moved_words(post)) for code, post in run])
                return m.group(0) if to is None else m.group(1) + str(to).encode()
        return m.group(0)
    return _EMPTY_STACK_FAULT.sub(moved, text)


def _ber_archive(output: bytes, positions: bool) -> tuple[bytes, int] | None:
    """`wording::ber_archive`: the binary archives that start `output` (the last one may be cut), their
    VisibleStrings mapped and written with their new lengths, and the end; None when there is none, an
    item does not parse, or no string changes."""
    out = bytearray()
    changed = False
    depth = 0
    i = 0
    while i < len(output) and (depth > 0 or output.startswith(bytes([_BER_SEQUENCE, _BER_INDEFINITE_LENGTH]), i)):
        if i + 2 > len(output):
            return None
        if output[i : i + 2] == b"\0\0":
            out += b"\0\0"
            i += 2
            depth -= 1
            if depth < 0:
                return None
            continue
        start = i
        first = output[i]
        i += 1
        if first & 0x1F == 0x1F:
            while True:
                if i >= len(output):
                    return None
                i += 1
                if output[i - 1] < 0x80:
                    break
        tag_end = i
        if i >= len(output):
            return None
        length_byte = output[i]
        i += 1
        if length_byte == _BER_INDEFINITE_LENGTH:
            out += output[start:i]
            depth += 1
            continue
        if length_byte < 0x80:
            length = length_byte
        else:
            count = length_byte & 0x7F
            if i + count > len(output):
                return None
            length = int.from_bytes(output[i : i + count], "big")
            i += count
        end = i + length
        if end > len(output):
            return None
        content = output[i:end]
        if first == _BER_VISIBLE_STRING:
            mapped = _moved_words(content, positions, losat_bytes)
            changed |= mapped != content
            out += output[start:tag_end] + _ber_length(len(mapped)) + mapped
        else:
            out += output[start:end]
        i = end
    return (bytes(out), i) if changed else None


def _output_words(output: bytes) -> bytes:
    """`wording::losat_output_words`: `losat_output_bytes` without the positions of the byte posts."""
    return _output_mapping(output, False)


def _text_archive_words(output: bytes) -> bytes:
    """`wording::text_archive_words`: `losat_bytes` with the messages of an ASN.1 text archive mapped and
    wrapped again, and those of an XML archive read without their entities, mapped and escaped again."""
    if _ARCHIVE_MESSAGE not in output and _XML_MESSAGE_START not in output:
        return losat_bytes(output)
    out = bytearray()
    done = 0
    search = 0
    while True:
        text_at = output.find(_ARCHIVE_MESSAGE, search)
        xml_at = output.find(_XML_MESSAGE_START, search)
        if text_at < 0 and xml_at < 0:
            break
        if xml_at >= 0 and (text_at < 0 or xml_at < text_at):
            value_at = xml_at + len(_XML_MESSAGE_START)
            search = value_at
            end = output.find(_XML_MESSAGE_END, value_at)
            if end < 0:
                continue
            value = _xml_unescaped(output[value_at:end])
            if value is None:
                continue
            search = end
            mapped = losat_bytes(value)
            if mapped != value:
                out += losat_bytes(output[done:value_at])
                out += _xml_escaped(mapped)
                done = end
            continue
        at = text_at
        line_start = output.rfind(b"\n", 0, at) + 1
        quote = at + len(_ARCHIVE_MESSAGE) - 1
        search = quote + 1
        if output[line_start:at].strip(b" "):
            continue
        parsed = _asn_string(output, quote)
        if parsed is None:
            continue
        value, end = parsed
        search = end
        mapped = losat_bytes(value)
        if mapped != value:
            out += losat_bytes(output[done:line_start])
            out += visible_string_line(output[line_start:quote], mapped)
            done = end
    if done == 0:
        return losat_bytes(output)
    out += losat_bytes(output[done:])
    return bytes(out)


_XML_MESSAGE_START = b"<Blast4-error_message>"  # `wording::XML_MESSAGE_START`
_XML_MESSAGE_END = b"</Blast4-error_message>"  # `wording::XML_MESSAGE_END`
_XML_ENTITIES = ((b"&amp;", b"&"), (b"&lt;", b"<"), (b"&gt;", b">"), (b"&apos;", b"'"), (b"&quot;", b'"'))  # `wording::XML_ENTITIES`
_XML_HEX = re.compile(rb"&#x([0-9a-fA-F]+);")


def _xml_unescaped(text: bytes) -> bytes | None:
    """`wording::xml_unescaped`: None at a `&` that starts no entity."""
    out = bytearray()
    i = 0
    while i < len(text):
        if text[i] != 0x26:
            out.append(text[i])
            i += 1
            continue
        entity = next(((e, b) for e, b in _XML_ENTITIES if text.startswith(e, i)), None)
        if entity is not None:
            out += entity[1]
            i += len(entity[0])
            continue
        m = _XML_HEX.match(text, i)
        if m is None or int(m.group(1), 16) > 0xFF:
            return None
        out.append(int(m.group(1), 16))
        i = m.end()
    return bytes(out)


def _xml_escaped(value: bytes) -> bytes:
    """`wording::xml_escaped`."""
    out = bytearray()
    for byte in value:
        entity = next((e for e, b in _XML_ENTITIES if b[0] == byte), None)
        if entity is not None:
            out += entity
        elif byte in (0x09, 0x0A, 0x0D):
            out += b"&#x" + b"0123456789abcdef"[byte & 0xF : (byte & 0xF) + 1] + b";"
        else:
            out.append(byte)
    return bytes(out)


def losat_text(text: str) -> str:
    return losat_bytes(text.encode()).decode()


_XMLHELP_DIR = ROOT / "LOSAT" / "src" / "ncbi_xmlhelp"
_XMLHELP_LOSAT = re.compile(rb'((?:\A|(?<=[\n ]))<program type="[^\n<>]*">[\n ]<name>([^<\n]*)</name>[\n ]<version>)'
                            + re.escape(VERSION_NUMBER)
                            + rb"(</version>)")


def _ncbi_xmlhelp_version(name: bytes) -> bytes:
    """NCBI's version of `-xmlhelp`'s program `name`, from its frozen XML (LOSAT's when there is none)."""
    path = _XMLHELP_DIR / f"{name.decode(errors='replace')}.xml"
    m = _XMLHELP_VERSION.search(path.read_bytes()) if path.is_file() else None
    return m.group(1) if m else VERSION_NUMBER


def ncbi_hash_form(losat: bytes, positions: bool = True) -> bytes:
    """LOSAT's output read back in NCBI's words, for a harness that holds only the hash of NCBI's bytes
    (no freeze to map with `losat_output_bytes`): the version statement, the error prefixes, rpsbproc's
    banner, the user-manual footer and `-xmlhelp`'s program version (NCBI's, from the program's frozen
    `LOSAT/src/ncbi_xmlhelp/<name>.xml`) become NCBI's again. Exact for those rules (each LOSAT text stands
    for one NCBI text); an exception report cannot be read back, so a harness with its freeze compares
    `losat_output_bytes(freeze)` instead. Pair it with `names_ncbi` so that an output that still writes
    NCBI's words is not taken for LOSAT's. Without `positions`, the positions of a binary archive's byte
    posts stay LOSAT's (`_output_words`, a run whose shorter title takes up the bytes the version adds)."""
    # LOSAT's words for NCBI's internal names first: the positions below are read in NCBI's words. A piece
    # that a message quotes from the input stays as it is (`_kept_piece`).
    out = b"".join(part if kept else _ncbi_names(part) for kept, part in _outside_kept(losat))
    out = out.replace(_RPSBPROC_TITLE + b" " + REPORT_VERSION, _NCBI_RPSBPROC_BANNER)
    out = _XMLHELP_LOSAT.sub(lambda m: m.group(1) + _ncbi_xmlhelp_version(m.group(2)) + m.group(3), out)
    if positions:
        out = _error_archive_faults(_move_positions(out, -IDENT_GROWTH), losat_bytes, _same)
    out = out.replace(bytes([_BER_VISIBLE_STRING, len(LOSAT_VERSION)]) + LOSAT_VERSION,
                      bytes([_BER_VISIBLE_STRING, len(NCBI_VERSION)]) + NCBI_VERSION)
    # The first line of `-version` is NCBI's, then LOSAT's words (`VERSION_LINE_SUFFIX`), which go.
    out = out.replace(VERSION_LINE_SUFFIX, b"")
    out = out.replace(REPORT_VERSION, NCBI_VERSION).replace(LOSAT_VERSION, NCBI_VERSION)
    for ncbi, ours in ERROR_PREFIXES:
        out = out.replace(ours, ncbi)
    return out.replace(USER_MANUAL_FOOTER, NCBI_USER_MANUAL_FOOTER)


def _ncbi_names(losat: bytes) -> bytes:
    """NCBI's internal names (`INTERNAL_NAMES`, the serial getters) for LOSAT's words in `losat`."""
    out = losat
    for ncbi, ours in INTERNAL_NAMES:
        out = out.replace(ours, ncbi)
    out = _LOSAT_UNASSIGNED.sub(lambda m: b"C" + serial_identifier(m.group(2)) + b"::Get" + serial_identifier(m.group(3))
                                + b"(): " + m.group(0), out)
    return _LOSAT_CHOICE.sub(lambda m: b"C" + serial_identifier(m.group(2)) + b"::Get" + serial_identifier(m.group(4))
                             + b"(): Invalid choice selection: " + m.group(1) + b"::" + m.group(2) + b"." + m.group(3), out)


def names_ncbi(output: bytes) -> bytes | None:
    """The first of NCBI's words that LOSAT no longer writes (its version, a `BLAST ... error:` prefix,
    the BLAST+ user-manual footer, an NCBI text of `INTERNAL_NAMES`) found in LOSAT's `output` outside the
    pieces that a message quotes from the input (`_kept_piece`), or None."""
    for kept, part in _outside_kept(output):
        if kept:
            continue
        getter = next((m for m in _SERIAL_GETTER.finditer(part) if _serial_getter(part, m.start())), None)
        if getter is not None:
            return getter.group(0)
        for needle in (NCBI_VERSION, NCBI_USER_MANUAL_FOOTER, *(ncbi for ncbi, _ in ERROR_PREFIXES),
                       *(ncbi for ncbi, _ in INTERNAL_NAMES)):
            at = part.find(needle)
            while at >= 0 and needle == NCBI_VERSION and _losats_version_place(part, at):
                at = part.find(needle, at + 1)
            if at >= 0:
                return needle
    return None


def _losats_version_place(part: bytes, at: int) -> bool:
    """Whether NCBI's version at `at` of `part` is not a statement of LOSAT's version in NCBI's words: a
    package name (`ncbi-blast-2.17.0+-x64-linux.tar.gz`) or the first line of `-version`, where LOSAT's
    words follow it (`blastn: 2.17.0+ compatible (LOSAT 0.2.0)`, `VERSION_LINE_SUFFIX`)."""
    return part[max(0, at - 11) : at] == b"ncbi-blast-" or part.startswith(VERSION_LINE_SUFFIX,
                                                                          at + len(NCBI_VERSION))


def ncbi_words_sha256(output: bytes) -> str:
    """What a harness that holds only a hash frozen from LOSAT's output in NCBI's words (v0.1.x, before
    LOSAT wrote its own version line) compares with that hash: the SHA-256 of `ncbi_hash_form(output)`, or
    `ncbi-words:<words>` (which matches no hash) when the output still writes NCBI's words (`names_ncbi`)."""
    found = names_ncbi(output)
    if found is not None:
        return "ncbi-words:" + found.decode("ascii", "replace")
    return hashlib.sha256(ncbi_hash_form(output)).hexdigest()


def unescape_sample(field: str) -> str:
    """A field of samples.tsv: `\\n` and `\\t` are a line feed and a tab, `\\xNN` the byte NN (below
    0x80 in samples.tsv; any byte in output_samples.tsv, whose fields are read as Latin-1), `{version}` is
    LOSAT's crate version, `{verlen}` the length byte of `LOSAT <version>` and `{at<n>}` the number
    n + IDENT_GROWTH (`wording::tests::unescape`)."""
    field = field.replace("\\n", "\n").replace("\\t", "\t").replace("{version}", LOSAT_CRATE_VERSION)
    field = field.replace("{verlen}", chr(len(LOSAT_VERSION)))
    field = re.sub(r"\{at(\d+)\}", lambda m: str(int(m.group(1)) + IDENT_GROWTH), field)
    return re.sub(r"\\x([0-9a-fA-F]{2})", lambda m: chr(int(m.group(1), 16)), field)


# An exception's `(<class>::<code>) ` tag, which `ncbi_hash_form` cannot read back.
_EXCEPTION_TAG = re.compile(rb"\(\w+::[\w ]+\)")


def check_samples() -> int:
    count = 0
    for line in SAMPLES.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        ncbi, losat = (unescape_sample(field) for field in line.split("\t"))
        if losat_text(ncbi) != losat or losat_text(losat) != losat:
            raise RuntimeError(f"{SAMPLES}: {ncbi!r} maps to {losat_text(ncbi)!r}, not {losat!r}")
        # Without an exception report, LOSAT's text reads back as NCBI's (`ncbi_hash_form`).
        plain = not any(needle in ncbi.encode() for needle in (_HEADER, _NCBI_POSITION)) and not _EXCEPTION_TAG.search(
            ncbi.encode())
        if plain and ncbi_hash_form(losat.encode()) != ncbi.encode():
            raise RuntimeError(f"{SAMPLES}: {losat!r} reads back as {ncbi_hash_form(losat.encode())!r}, not {ncbi!r}")
        count += 1
    # Each text of the table reads back as NCBI's, inside a message and alone (`::` included).
    for ncbi, losat in INTERNAL_NAMES:
        for text in (ncbi, b"Error: " + ncbi + b"\n"):
            if losat_bytes(text) != text.replace(ncbi, losat) or ncbi_hash_form(losat_bytes(text)) != text:
                raise RuntimeError(f"INTERNAL_NAMES: {text!r} does not read back through {losat!r}")
    return count


def check_output_samples() -> int:
    """output_samples.tsv: NCBI's frozen output, then LOSAT's (`wording::tests::the_output_samples_map_to_losats_bytes`)."""
    count = 0
    for line in OUTPUT_SAMPLES.read_text(encoding="utf-8").splitlines():
        if line.startswith("#"):
            continue
        ncbi, losat = (unescape_sample(field).encode("latin-1") for field in line.split("\t"))
        if losat_output_bytes(ncbi) != losat:
            raise RuntimeError(f"{OUTPUT_SAMPLES}: {ncbi!r} maps to {losat_output_bytes(ncbi)!r}, not {losat!r}")
        # An exception report cannot be read back (`ncbi_hash_form`).
        if _HEADER not in ncbi and ncbi_hash_form(losat) != ncbi:
            raise RuntimeError(f"{OUTPUT_SAMPLES}: {losat!r} reads back as {ncbi_hash_form(losat)!r}, not {ncbi!r}")
        count += 1
    return count


def check_archive_wraps(paths) -> int:
    """`visible_string_line` writes each message of these frozen archives as NCBI wrote it."""
    count = 0
    for path in paths:
        data = Path(path).read_bytes()
        search = 0
        while (at := data.find(_ARCHIVE_MESSAGE, search)) >= 0:
            line_start = data.rfind(b"\n", 0, at) + 1
            quote = at + len(_ARCHIVE_MESSAGE) - 1
            search = quote + 1
            if data[line_start:at].strip(b" ") or (parsed := _asn_string(data, quote)) is None:
                continue
            value, end = parsed
            search = end
            if visible_string_line(data[line_start:quote], value) != data[line_start:end]:
                raise RuntimeError(f"{path}: the message at byte {at} is wrapped otherwise")
            count += 1
    return count


check_samples()
check_output_samples()


def _main(argv: list[str]) -> int:
    usage = ("usage: losat_wording.py map-output|map-message <ncbi-file>|-  (LOSAT's bytes of NCBI's, to standard output)\n"
             "       losat_wording.py hash-form <losat-file>|-  (LOSAT's output read back in NCBI's words, `ncbi_hash_form`;\n"
             "       exit 1, with nothing written, when it still writes NCBI's words, `names_ncbi`)\n"
             "       losat_wording.py hash-forms <file>|-  (`ncbi_words_sha256` of each LOSAT output of the file, one line\n"
             "       each; an output follows a line that holds its length in bytes)")
    if len(argv) != 2 or argv[0] not in ("map-output", "map-message", "hash-form", "hash-forms"):
        print(usage, file=sys.stderr)
        return 2
    data = sys.stdin.buffer.read() if argv[1] == "-" else Path(argv[1]).read_bytes()
    if argv[0] == "hash-form":
        found = names_ncbi(data)
        if found is not None:
            print(f"the output still writes NCBI's {found.decode()!r}", file=sys.stderr)
            return 1
        sys.stdout.buffer.write(ncbi_hash_form(data))
        return 0
    if argv[0] == "hash-forms":
        i = 0
        while i < len(data):
            start = data.index(b"\n", i) + 1
            i = start + int(data[i : start - 1])
            if i > len(data):
                raise ValueError(f"an output of {i - start} bytes ends after the input")
            print(ncbi_words_sha256(data[start:i]).replace("\n", "\\n"))
        return 0
    mapped = losat_output_bytes(data) if argv[0] == "map-output" else losat_bytes(data)
    sys.stdout.buffer.write(mapped)
    return 0


if __name__ == "__main__":
    sys.exit(_main(sys.argv[1:]))
