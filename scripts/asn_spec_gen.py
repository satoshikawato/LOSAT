#!/usr/bin/env python3
"""Generator of LOSAT's ASN.1 type table (`LOSAT/src/report/serial/asn_types/table.rs`).

A maintainer tool: LOSAT's build does not run it, and users need nothing of it. It reads NCBI's
ASN.1 modules (`c++/src/objects/**/*.asn`) and the storage overrides of their `.def` files, takes
the closure of the types that the root types reach (by default NCBI-ScoreMat's
`PssmWithParameters`, the PSSM file of psiblast, tblastn `-in_pssm` and makeprofiledb,
NCBI-BlastDL's `Blast-db-mask-info`, the mask file of makeblastdb `-mask_data`,
NCBI-BlastDL's `Blast-def-line-set`, the binary definition lines of makeprofiledb, and
NCBI-Blast4's `Blast4-archive`, `Blast4-request` and `Blast4-get-search-strategy-reply`, the
BLAST archive of `-outfmt 11`, the input of `losat rpsbproc` and the search strategy files, and
NCBI-Seqfeat's `Genetic-code-table`, NCBI-SeqCode's `Seq-code-set` and NCBI-BlastOutput's
`BlastOutput`, classes that NCBI's typed-reader programs have built when they read a
`:OtherType` value), and writes the table that LOSAT's ASN.1 reader runs on (`report::serial::asn_types`). Its companion
check,
`asn_spec_check.py`, compares the table with the type information that NCBI's datatool generated
(`*_.cpp`, `*_.hpp`) and must pass whenever the table is regenerated.

Usage:
  asn_spec_gen.py <NCBI c++ source dir> [--out <table.rs>] [--root Module:Type ...]

The NCBI source is NCBI BLAST+ 2.17.0's (`ncbi-blast-2.17.0+-src/c++`, the pinned commit 598d8ae6
of AGENTS.md). Without `--out` the table goes to standard output.

What the table holds, per type (named, or anonymous at its place of use):
  - its kind: SEQUENCE (members), CHOICE (variants), SEQUENCE OF / SET OF (element), INTEGER (C++
    storage), ENUMERATED or INTEGER with named values (the value list), BOOLEAN, NULL, REAL,
    VisibleString, UTF8String, StringStore, OCTET STRING;
  - its ASN.1 name ("" for an anonymous type, as NCBI's internal type information reports it) and
    module;
  - per member or variant: its name (its tag is its position from 0, NCBI's automatic tags: a
    member with a tag of its own in the module stops the generator), OPTIONAL,
    DEFAULT (with the default value as written in the module) and the delayed flag (`_delay`);
    REF for a SEQUENCE member that NCBI's generated class holds by `CRef<>` (`ADD_NAMED_REF_MEMBER`:
    a member whose type is a SEQUENCE, a CHOICE or a named SEQUENCE OF / SET OF, NCBI's implicit
    class, directly or through a named alias; such a member has no set flag), and for a SEQUENCE OF
    / SET OF whether its elements are `CRef<>`s (`STL_CRef`, elements of those kinds).

The storage of an INTEGER is NCBI's C++ type, from the `.def` files: `TSeqPos` and `unsigned` are
Uint4, `TSignedSeqPos` and `int` Int4, `TGi`, `TEntrezId`, `TIntId` and `Int8` Int8 (NCBI_INT8_GI,
corelib/ncbimisc.hpp:981-982), `Int2` Int2; datatool's `BigInt` is an INTEGER of Int8 storage;
LOSAT's own widenings (`WIDENED`: Dense-seg starts `Position`, a non-negative Int8 in a subject
row of a Seq-align of a BLAST archive's results, and Seq-interval from and to and Dense-diag starts
`UnsignedPosition`, an unsigned Int8 there, for subjects of 2^31 letters or more).
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Union

# ---------------------------------------------------------------------------------------------
# The ASN.1 modules
# ---------------------------------------------------------------------------------------------

PRIMITIVES = {
    "INTEGER", "REAL", "BOOLEAN", "NULL", "VisibleString", "UTF8String", "StringStore",
    "OCTET", "BIT", "BigInt", "ENUMERATED", "ObjectDescriptor", "GeneralString",
    "NumericString", "PrintableString", "TeletexString", "VideotexString", "IA5String",
    "GraphicString", "UniversalString", "BMPString", "UTCTime", "GeneralizedTime",
}


@dataclass
class Ref:
    """A reference to a named type."""
    name: str


@dataclass
class Prim:
    """A primitive type: INTEGER, REAL, BOOLEAN, NULL, VisibleString, ..."""
    name: str


@dataclass
class Named:
    """ENUMERATED (`integer` False) or INTEGER with named values (`integer` True)."""
    values: list[tuple[str, int]]
    integer: bool


@dataclass
class ListOf:
    """SEQUENCE OF (`set` False) or SET OF (`set` True)."""
    set: bool
    element: "Type"


@dataclass
class MemberSpec:
    name: str
    type: "Type"
    tag: Optional[int]
    optional: bool
    default: Optional[str]


@dataclass
class Constructed:
    """SEQUENCE (`choice` False), SET (`set_`) or CHOICE (`choice` True)."""
    choice: bool
    members: list[MemberSpec]
    set_: bool = False


Type = Union[Ref, Prim, Named, ListOf, Constructed]


@dataclass
class Module:
    name: str
    path: str
    imports: dict[str, str]
    types: dict[str, Type]


def tokenize(text: str) -> list[str]:
    """The tokens of a module: comments (`--` to `--` or the end of the line) dropped."""
    out: list[str] = []
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c.isspace():
            i += 1
            continue
        if text.startswith("--", i):
            j = i + 2
            while j < n and text[j] != "\n" and not text.startswith("--", j):
                j += 1
            i = j + 2 if text.startswith("--", j) else j
            continue
        if text.startswith("::=", i):
            out.append("::=")
            i += 3
            continue
        if c in "{}(),;[]|":
            out.append(c)
            i += 1
            continue
        if c == '"':
            j = i + 1
            while j < n:
                if text[j] == '"':
                    if j + 1 < n and text[j + 1] == '"':
                        j += 2
                        continue
                    break
                j += 1
            out.append(text[i:j + 1])
            i = j + 1
            continue
        if c == "'":
            j = text.index("'", i + 1)
            k = j + 1
            if k < n and text[k] in "HB":
                k += 1
            out.append(text[i:k])
            i = k
            continue
        m = re.match(r"[A-Za-z0-9_.\-]+", text[i:])
        if m:
            out.append(m.group(0))
            i += len(m.group(0))
            continue
        out.append(c)
        i += 1
    return out


class Parser:
    def __init__(self, tokens: list[str]) -> None:
        self.t = tokens
        self.p = 0

    def peek(self, k: int = 0) -> Optional[str]:
        return self.t[self.p + k] if self.p + k < len(self.t) else None

    def next(self) -> str:
        tok = self.t[self.p]
        self.p += 1
        return tok

    def expect(self, tok: str) -> None:
        got = self.next()
        if got != tok:
            raise SyntaxError(f"expected {tok!r}, got {got!r} near {self.t[self.p - 5:self.p + 5]}")

    def skip_group(self, open_: str, close: str) -> None:
        self.expect(open_)
        depth = 1
        while depth:
            tok = self.next()
            if tok == open_:
                depth += 1
            elif tok == close:
                depth -= 1

    def modules(self, path: str) -> list[Module]:
        mods: list[Module] = []
        while self.peek() is not None:
            name = self.next()
            if self.peek() == "{":
                self.skip_group("{", "}")
            self.expect("DEFINITIONS")
            while self.peek() != "::=":
                self.next()
            self.expect("::=")
            self.expect("BEGIN")
            imports: dict[str, str] = {}
            types: dict[str, Type] = {}
            while self.peek() != "END":
                tok = self.peek()
                if tok == "EXPORTS":
                    while self.next() != ";":
                        pass
                    continue
                if tok == "IMPORTS":
                    self.next()
                    names: list[str] = []
                    while True:
                        tok = self.next()
                        if tok == ";":
                            break
                        if tok == ",":
                            continue
                        if tok == "FROM":
                            mod = self.next()
                            if self.peek() == "{":
                                self.skip_group("{", "}")
                            for imported in names:
                                imports[imported] = mod
                            names = []
                            continue
                        names.append(tok)
                    continue
                tname = self.next()
                self.expect("::=")
                types[tname] = self.type()
            self.expect("END")
            mods.append(Module(name, path, imports, types))
        return mods

    def type(self) -> Type:
        tok = self.next()
        if tok in ("SEQUENCE", "SET"):
            if self.peek() == "OF":
                self.next()
                return ListOf(tok == "SET", self.type())
            if self.peek() == "(":  # a SIZE constraint
                self.skip_group("(", ")")
                self.expect("OF")
                return ListOf(tok == "SET", self.type())
            return Constructed(False, self.members(), tok == "SET")
        if tok == "CHOICE":
            return Constructed(True, self.members())
        if tok == "ENUMERATED":
            return Named(self.named_values(), False)
        if tok == "INTEGER":
            if self.peek() == "{":
                return Named(self.named_values(), True)
            if self.peek() == "(":
                self.skip_group("(", ")")
            return Prim("INTEGER")
        if tok == "OCTET":
            self.expect("STRING")
            return Prim("OCTET STRING")
        if tok == "BIT":
            self.expect("STRING")
            if self.peek() == "{":
                self.named_values()
            return Prim("BIT STRING")
        if tok in PRIMITIVES:
            if self.peek() == "(":
                self.skip_group("(", ")")
            return Prim(tok)
        if self.peek() == "(":
            self.skip_group("(", ")")
        return Ref(tok)

    def named_values(self) -> list[tuple[str, int]]:
        self.expect("{")
        values: list[tuple[str, int]] = []
        while True:
            if self.peek() == "}":
                self.next()
                break
            name = self.next()
            self.expect("(")
            num = self.next()
            if num == "-":
                num = "-" + self.next()
            self.expect(")")
            values.append((name, int(num)))
            if self.peek() == ",":
                self.next()
        return values

    def members(self) -> list[MemberSpec]:
        self.expect("{")
        members: list[MemberSpec] = []
        while True:
            if self.peek() == "}":
                self.next()
                break
            name = self.next()
            tag: Optional[int] = None
            if self.peek() == "[":
                self.next()
                tag = int(self.next())
                self.expect("]")
                if self.peek() in ("IMPLICIT", "EXPLICIT"):
                    self.next()
            typ = self.type()
            optional, default = False, None
            if self.peek() == "OPTIONAL":
                self.next()
                optional = True
            elif self.peek() == "DEFAULT":
                self.next()
                if self.peek() == "{":
                    start = self.p
                    self.skip_group("{", "}")
                    default = " ".join(self.t[start:self.p])
                else:
                    default = self.next()
                    if default == "-":
                        default = "-" + self.next()
            members.append(MemberSpec(name, typ, tag, optional, default))
            if self.peek() == ",":
                self.next()
        return members


def load_modules(objects: Path) -> dict[str, Module]:
    """Every module of the `.asn` files below `objects` (test and sample files left out)."""
    mods: dict[str, Module] = {}
    for dirpath, _, files in sorted(os.walk(objects)):
        if "samples" in dirpath or "/test" in dirpath:
            continue
        for name in sorted(files):
            if not name.endswith(".asn"):
                continue
            path = Path(dirpath) / name
            text = path.read_text(encoding="latin-1")
            try:
                parsed = Parser(tokenize(text)).modules(str(path.relative_to(objects)))
            except (SyntaxError, ValueError, IndexError):
                # A module of another subset of ASN.1 (an XML-derived or RPC spec); the closure
                # fails by name if it needs one of its types.
                continue
            for module in parsed:
                mods.setdefault(module.name, module)
    return mods


def resolve(mods: dict[str, Module], module: str, name: str) -> str:
    """The module that defines the type `name` seen from `module`."""
    mod = mods[module]
    if name in mod.types:
        return module
    if name in mod.imports:
        return resolve(mods, mod.imports[name], name)
    raise KeyError(f"type {name} is not visible in {module}")


# ---------------------------------------------------------------------------------------------
# The `.def` files: C++ storage overrides and delayed members
# ---------------------------------------------------------------------------------------------

@dataclass
class DefEntries:
    """`[Type]` sections of the `.def` files of a module: `path` (`member.sub.E`, "" for the type
    itself) -> {key -> value} (`_type`, `_storage_type`, `_delay`)."""
    sections: dict[str, dict[str, dict[str, str]]] = field(default_factory=dict)


def load_defs(objects: Path, mods: dict[str, Module]) -> dict[str, DefEntries]:
    """The `.def` entries of each module: those of the `.def` files next to its `.asn` file."""
    by_dir: dict[str, DefEntries] = {}
    out: dict[str, DefEntries] = {}
    for module in mods.values():
        directory = str(Path(module.path).parent)
        if directory not in by_dir:
            entries = DefEntries()
            for def_file in sorted((objects / directory).glob("*.def")):
                section = "-"
                for raw in def_file.read_text(encoding="latin-1").splitlines():
                    line = raw.strip()
                    if not line or line.startswith(";") or line.startswith("#"):
                        continue
                    if line.startswith("[") and line.endswith("]"):
                        section = line[1:-1]
                        continue
                    if "=" not in line:
                        continue
                    key, value = (part.strip() for part in line.split("=", 1))
                    # `Module.Type` sections name a type of one module; plain ones, any module's.
                    type_name = section.split(".", 1)[1] if section.count(".") and \
                        section.split(".", 1)[0] in mods else section
                    if "." in key and key.rsplit(".", 1)[1].startswith("_"):
                        path, attr = key.rsplit(".", 1)
                    elif key.startswith("_"):
                        path, attr = "", key
                    else:
                        continue
                    entries.sections.setdefault(type_name, {}).setdefault(path, {})[attr] = value
            by_dir[directory] = entries
        out[module.name] = by_dir[directory]
    return out


# NCBI's C++ integer types of the `.def` files, as the text reader reads them
# (CObjectIStream::ReadStd, include/serial/impl/objistr.inl; corelib/ncbimisc.hpp for TGi,
# TEntrezId and TIntId with NCBI_INT8_GI).
STORAGE = {
    "int": "Int4",
    "TSignedSeqPos": "Int4",
    "TSeqPos": "Uint4",
    "unsigned": "Uint4",
    "Int2": "Int2",
    "Int8": "Int8",
    "ncbi::TGi": "Int8",
    "ncbi::TEntrezId": "Int8",
    "ncbi::TIntId": "Int8",
}


# LOSAT's widenings of NCBI's C++ storage: (type, `.def` path) -> (NCBI's storage, LOSAT's). A
# Dense-seg start is a subject position, which LOSAT writes as its true INTEGER for a database
# sequence of 2^31 letters or more (Owner 2026-11-30 Q-LS-OUT=A: ASN.1 outfmt 8/9/11 and the
# archive carry the true integers; NCBI's blast_formatter cannot read such an archive) and its
# blast_formatter reads back; NCBI's `TSignedSeqPos` reader throws its overflow exception there
# (PD exception 40). `Position` reads a non-negative Int8 in a subject row of a Seq-align of a
# BLAST archive's results (`Blast4-archive`'s, `read::PositionRows`) and an Int4 everywhere else
# (a query row, a query location or mask, a PSSM's or makeblastdb's Seq-entry, as NCBI); every
# Int4 value reads and writes as before (an INTEGER's bytes do not depend on its storage).
# `UnsignedPosition` is its `TSeqPos` counterpart (a Std-seg's Seq-interval, a Dense-diag's
# start: one rule, a subject position never wraps): an unsigned Int8 (no `-`, to 2^63 - 1) in
# such a subject row and a Uint4 everywhere else.
WIDENED = {
    ("Dense-seg", "starts.E"): ("Int4", "Position"),
    ("Dense-diag", "starts.E"): ("Uint4", "UnsignedPosition"),
    ("Seq-interval", "from"): ("Uint4", "UnsignedPosition"),
    ("Seq-interval", "to"): ("Uint4", "UnsignedPosition"),
}


def storage_of(attrs: dict[str, str]) -> Optional[str]:
    """The integer storage that `_type` (or `_storage_type`) gives, `None` for no override."""
    for key in ("_storage_type", "_type"):
        if key in attrs and attrs[key] in STORAGE:
            return STORAGE[attrs[key]]
    if "_type" in attrs and attrs["_type"] not in ("vector", "list", "set", "multiset"):
        raise ValueError(f"unknown C++ type {attrs['_type']!r}")
    return None


# ---------------------------------------------------------------------------------------------
# The closure and the table
# ---------------------------------------------------------------------------------------------

@dataclass
class Entry:
    """One type of the table."""
    index: int
    kind: str  # Sequence, Choice, List, Integer, Enumerated, Boolean, Null, Real, String, Octets
    name: str = ""  # ASN.1 name; "" for an anonymous type
    module: str = ""
    path: str = ""  # where an anonymous type is used (`Type.member.E`), for the comments
    members: list[tuple[MemberSpec, int, bool]] = field(default_factory=list)  # spec, type, delayed
    element: int = -1
    set_: bool = False
    storage: str = "Int4"
    string: str = "Visible"
    values: list[tuple[str, int]] = field(default_factory=list)
    integer: bool = False
    alias: bool = False  # a named type that is another named type (`A ::= B`)
    by_value: set[str] = field(default_factory=set)  # members whose `.def` turns `_pointer` off


class Table:
    def __init__(self, mods: dict[str, Module], defs: dict[str, DefEntries]) -> None:
        self.mods = mods
        self.defs = defs
        self.entries: list[Entry] = []
        self.named: dict[tuple[str, str], int] = {}
        self.shared: dict[tuple[str, ...], int] = {}

    def add(self, entry: Entry) -> int:
        entry.index = len(self.entries)
        self.entries.append(entry)
        return entry.index

    def named_type(self, module: str, name: str) -> int:
        key = (module, name)
        if key in self.named:
            return self.named[key]
        typ = self.mods[module].types[name]
        attrs = self.defs[module].sections.get(name, {}).get("", {})
        storage = storage_of(attrs)
        index = self.add(Entry(-1, "pending", name, module))
        self.named[key] = index
        filled = self.build(module, typ, name, name, storage)
        entry = self.entries[index]
        if isinstance(filled, Entry):
            filled.index, filled.name, filled.module = index, name, module
            self.entries[index] = filled
        else:
            # `A ::= B`: A is B under another name.
            entry.kind, entry.alias, entry.element = "Alias", True, filled
        return index

    def build(self, module: str, typ: Type, owner: str, path: str,
              storage: Optional[str]) -> Union[Entry, int]:
        """The entry of `typ` (an `Entry` to place, or the index of a named type it refers to).
        `owner` is the named type whose `.def` section holds the overrides of `path`."""
        if isinstance(typ, Ref):
            target = resolve(self.mods, module, typ.name)
            if typ.name not in self.mods[target].types:
                raise KeyError(typ.name)
            return self.named_type(target, typ.name)
        if isinstance(typ, Prim):
            if typ.name == "BigInt":
                # NCBI reference (598d8ae6): c++/include/serial/serialimpl.hpp:114-116
                # NCBI reference (598d8ae6): c++/src/serial/stdtypes.cpp:1281-1289
                # NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:73-77
                # datatool's 64-bit INTEGER (an `Int8`): its type information reads it as the
                # INTEGER of an Int8; only the binary writer may tag it otherwise, and not by
                # default (the C-style big-integer flag starts false).
                return Entry(-1, "Integer", storage=storage or "Int8")
            kinds = {
                "INTEGER": ("Integer", ""), "BOOLEAN": ("Boolean", ""), "NULL": ("Null", ""),
                "REAL": ("Real", ""), "VisibleString": ("String", "Visible"),
                "UTF8String": ("String", "Utf8"), "StringStore": ("String", "Store"),
                "OCTET STRING": ("Octets", ""), "BigInt": ("Integer", ""),
            }
            if typ.name not in kinds:
                raise ValueError(f"{path}: the primitive {typ.name} is not supported")
            kind, string = kinds[typ.name]
            # `BigInt` is datatool's `CBigIntDataType`, an `Int8` (`CStdTypeInfo<Int8>`, read with
            # `ReadInt8`: serial/datatool/statictype.cpp:995-1005).
            default = "Int8" if typ.name == "BigInt" else "Int4"
            entry = Entry(-1, kind, string=string or "Visible", storage=storage or default)
            return entry
        if isinstance(typ, Named):
            return Entry(-1, "Enumerated", values=typ.values, integer=typ.integer)
        if isinstance(typ, ListOf):
            element = self.place(module, typ.element, owner, path + ".E")
            return Entry(-1, "List", element=element, set_=typ.set)
        if typ.set_:
            raise ValueError(f"{path}: SET (random member order) is not supported")
        entry = Entry(-1, "Choice" if typ.choice else "Sequence")
        section = self.defs[module].sections.get(owner, {})
        for spec in typ.members:
            sub = spec.name if path == owner else path.split(".", 1)[1] + "." + spec.name
            attrs = section.get(sub, {})
            element = self.place(module, spec.type, owner, owner + "." + sub,
                                 storage_of(attrs))
            delayed = attrs.get("_delay") == "1"
            if attrs.get("_pointer") == "false":
                entry.by_value.add(spec.name)
            entry.members.append((spec, element, delayed))
        return entry

    def place(self, module: str, typ: Type, owner: str, path: str,
              storage: Optional[str] = None) -> int:
        """The index of `typ` used at `path`: a named type's, a shared primitive's, or a new
        anonymous entry."""
        if not isinstance(typ, (Ref, Constructed, ListOf)):
            sub = path.split(".", 1)[1] if "." in path else ""
            if storage is None:
                storage = storage_of(self.defs[module].sections.get(owner, {}).get(sub, {}))
            if (owner, sub) in WIDENED:
                ncbi, losat = WIDENED[(owner, sub)]
                if storage != ncbi:
                    raise ValueError(f"{path}: storage {storage}, widened from {ncbi}")
                storage = losat
        built = self.build(module, typ, owner, path, storage)
        if isinstance(built, int):
            return built
        built.path = path
        if built.kind in ("Integer", "Boolean", "Null", "Real", "String", "Octets"):
            key = (built.kind, built.storage if built.kind == "Integer" else "",
                   built.string if built.kind == "String" else "")
            if key not in self.shared:
                built.path = ""
                self.shared[key] = self.add(built)
            return self.shared[key]
        if built.kind == "List":
            key = ("List", str(built.element), str(built.set_))
            if key not in self.shared:
                built.path = ""
                self.shared[key] = self.add(built)
            return self.shared[key]
        return self.add(built)


def is_class(table: Table, ty: int) -> bool:
    """Whether NCBI's generated code holds a value of the type `ty` by `CRef<>`: a SEQUENCE, a
    CHOICE or a named SEQUENCE OF / SET OF (NCBI's implicit class), directly or through a named
    alias (`Ref-ext ::= Seq-loc`). An alias of another kind (`PubMedId ::= INTEGER`) and an
    anonymous list are held by value (the generated code registers such a member as a plain
    class member or an STL list, without a reference; asn_spec_check.py checks it against the
    generated code)."""
    e = table.entries[ty]
    while e.kind == "Alias":
        e = table.entries[e.element]
    return e.kind in ("Sequence", "Choice") or (e.kind == "List" and bool(e.name))


def is_ref_member(table: Table, entry: Entry, name: str, ty: int) -> bool:
    """Whether the member `name` (of the type `ty`) of the SEQUENCE `entry` is held by `CRef<>`
    (`ADD_NAMED_REF_MEMBER`): a member of a class type (`is_class`) unless its `.def` entry
    turns the `_pointer` attribute off (`Score.value`, seqalign.def: registered as a plain class
    member with a set flag)."""
    return is_class(table, ty) and name not in entry.by_value


def const_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", name).upper()


def rust_str(text: str) -> str:
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


class Names:
    """The names of the table, each once, in one string (`NAMES`): a name is its offset and length,
    so the table holds no pointer (no relocation for the dynamic loader to apply at start)."""

    def __init__(self) -> None:
        self.text = ""
        self.at: dict[str, int] = {}

    def __call__(self, name: str) -> str:
        if name not in self.at:
            self.at[name] = len(self.text.encode())
            self.text += name
        return f"Name({self.at[name]}, {len(name.encode())})"


def emit(table: Table, roots: list[tuple[str, str]], source: str) -> str:
    names = Names()
    types: list[str] = []
    members: list[str] = []
    values: list[str] = []
    for e in table.entries:
        label = f"{e.module} {e.name}" if e.name else (e.path or "(shared)")
        types.append(f"    // {e.index}: {label}")
        head = f"TypeInfo {{ name: {names(e.name)}, module: {names(e.module)}, kind: "
        if e.kind in ("Sequence", "Choice"):
            first = len(members)
            for position, (spec, element, delayed) in enumerate(e.members):
                flags = []
                if spec.optional:
                    flags.append("OPTIONAL")
                if spec.default is not None:
                    flags.append("DEFAULT")
                if delayed:
                    flags.append("DELAYED")
                if e.kind == "Sequence" and is_ref_member(table, e, spec.name, element):
                    flags.append("REF")
                flag_text = " | ".join(flags) if flags else "0"
                default = "None" if spec.default is None else f"Some({names(spec.default)})"
                # NCBI reference (598d8ae6): c++/src/serial/objistrasnb.cpp:1138-1145 (and the
                # variants', 1386-1392)
                # The readers take a member's or variant's tag for its position (`[n]` in text,
                # `a0 | n` in binary): NCBI's automatic tags, which hold when the module gives
                # the item no tag of its own (the binary stream's branch for another tag type is
                # then never taken). An explicit tag stops the generator.
                if spec.tag is not None:
                    raise SystemExit(f"{e.name or e.path}.{spec.name}: the explicit tag "
                                     f"[{spec.tag}] is not an automatic tag; the readers "
                                     f"(asn_input::Items) and the writer take the tag for the "
                                     f"position")
                if position > 255:
                    raise SystemExit(f"{e.name or e.path}.{spec.name}: the position {position} "
                                     f"is no tag of one byte, which the writer's encoders take")
                members.append(f"    Member {{ name: {names(spec.name)}, ty: {element}, "
                               f"flags: {flag_text}, default: {default} }}, // {len(members)}: "
                               f"{e.name or e.path}.{spec.name}")
            kind = f"Kind::{e.kind}(Span({first}, {len(e.members)}))"
        elif e.kind == "List":
            refs = "true" if is_class(table, e.element) else "false"
            kind = (f"Kind::List {{ element: {e.element}, set: {'true' if e.set_ else 'false'}, "
                    f"refs: {refs} }}")
        elif e.kind == "Alias":
            kind = f"Kind::Alias({e.element})"
        elif e.kind == "Integer":
            kind = f"Kind::Integer(Storage::{e.storage})"
        elif e.kind == "Enumerated":
            first = len(values)
            for value_name, number in e.values:
                values.append(f"    EnumValue {{ name: {names(value_name)}, value: {number} }}, // {value_name}")
            kind = (f"Kind::Enumerated {{ integer: {'true' if e.integer else 'false'}, "
                    f"values: Span({first}, {len(e.values)}) }}")
        elif e.kind == "String":
            kind = f"Kind::String(StringKind::{e.string})"
        else:
            kind = f"Kind::{e.kind}"
        types.append(f"    {head}{kind} }},")
    out: list[str] = []
    w = out.append
    w("// GENERATED by scripts/asn_spec_gen.py: do not edit by hand.")
    w("//")
    w("// The ASN.1 types that NCBI's readers read under the root types")
    for module, name in roots:
        w(f"// {module}::{name},")
    w("// from the ASN.1 modules and `.def` files of NCBI BLAST+ 2.17.0 (`c++/src/objects`, the pinned")
    w("// commit 598d8ae6 of AGENTS.md). Regenerate and check with:")
    w("//   python3 scripts/asn_spec_gen.py <ncbi-blast-2.17.0+-src/c++> \\")
    w("//       --out LOSAT/src/report/serial/asn_types/table.rs")
    w("//   python3 scripts/asn_spec_check.py <ncbi-blast-2.17.0+-src/c++>")
    for (owner, sub), (ncbi, losat) in WIDENED.items():
        w(f"// LOSAT widens the storage of {owner}.{sub} from {ncbi} to {losat} (WIDENED).")
    w(f"// ({len(table.entries)} types: {len(table.named)} named, the others anonymous at their place of use;")
    w(f"// {len(members)} members and variants, {len(values)} named values.) The names are offsets into")
    w("// `NAMES` and the members and values spans of `MEMBERS` and `VALUES`: the table holds no pointer.")
    w("")
    w("use super::{EnumValue, Kind, Member, Name, Span, Storage, StringKind, TypeInfo, DEFAULT, DELAYED, OPTIONAL, REF};")
    w("")
    w("/// The index in `TYPES` of each named type (the reader's hooks and the PSSM's typed boundary")
    w("/// name some of them).")
    w("#[allow(dead_code)]")
    w("pub(crate) mod named {")
    seen: set[str] = set()
    for (module, name), index in sorted(table.named.items(), key=lambda item: item[1]):
        const = const_name(name)
        if const in seen:
            const = const_name(module) + "__" + const
        seen.add(const)
        w(f"    pub(crate) const {const}: u16 = {index};")
    w("}")
    w("")
    emit_members(table, w)
    w("")
    w("/// Every name of the table, once.")
    w(f"pub(crate) const NAMES: &str = {rust_str(names.text)};")
    w("")
    w(f"pub(crate) static TYPES: [TypeInfo; {len(table.entries)}] = [")
    out.extend(types)
    w("];")
    w("")
    w(f"pub(crate) static MEMBERS: [Member; {len(members)}] = [")
    out.extend(members)
    w("];")
    w("")
    w(f"pub(crate) static VALUES: [EnumValue; {len(values)}] = [")
    out.extend(values)
    w("];")
    w("")
    return "\n".join(out)


RUST_KEYWORDS = {
    "as", "break", "const", "continue", "crate", "else", "enum", "extern", "false", "fn", "for", "if",
    "impl", "in", "let", "loop", "match", "mod", "move", "mut", "pub", "ref", "return", "self", "static",
    "struct", "super", "trait", "true", "type", "unsafe", "use", "where", "while", "async", "await",
    "dyn", "abstract", "become", "box", "do", "final", "macro", "override", "priv", "typeof", "unsized",
    "virtual", "yield", "try", "gen",
}


def module_name(part: str) -> str:
    """A part of a type's place (`Seq-annot`, `data`, `E`) as a Rust module name."""
    name = const_name(part).lower()
    return "r#" + name if name in RUST_KEYWORDS else name


def emit_members(table: Table, w) -> None:
    """`member`: each member of a SEQUENCE and each variant of a CHOICE as a constant (`M`: the
    type that has it, its position, its type), so that a reader names it once, at compile time,
    instead of looking its name up while it reads. A named type's constants are in the module of
    its name; an anonymous type's in the module of its place of use, nested in its owner's
    (`seq_annot::data` for `Seq-annot.data`)."""
    tops: dict[str, tuple[str, str]] = {}
    for module, name in table.named:
        top = module_name(name)
        if top in tops and tops[top] != (module, name):
            raise SystemExit(f"{module} {name}: the member module {top} is taken by {tops[top]}")
        tops[top] = (module, name)
    # The module tree: each node is [entry or None, {part: node}], in the table's order.
    root: list = [None, {}]
    for e in table.entries:
        if e.kind not in ("Sequence", "Choice"):
            continue
        parts = [e.name] if e.name else e.path.split(".")
        node = root
        for part in parts:
            node = node[1].setdefault(module_name(part), [None, {}])
        if node[0] is not None:
            raise SystemExit(f"{e.name or e.path}: the member module is taken")
        node[0] = e

    def emit_node(name: str, node: list, depth: int) -> None:
        pad = "    " * depth
        e = node[0]
        w("")
        if e is not None:
            label = f"{e.module} {e.name}" if e.name else e.path
            kind = "CHOICE" if e.kind == "Choice" else "SEQUENCE"
            w(f"{pad}/// {label} ({kind}, type {e.index}).")
        else:
            w(f"{pad}/// The anonymous types used in `{name.removeprefix('r#')}`.")
        w(f"{pad}pub(crate) mod {name} {{")
        if e is not None:
            w(f"{pad}    use crate::report::serial::asn_types::M;")
            consts: set[str] = set()
            for position, (spec, element, _delayed) in enumerate(e.members):
                const = const_name(spec.name)
                if const in consts:
                    raise SystemExit(f"{e.name or e.path}.{spec.name}: the constant {const} is taken")
                consts.add(const)
                w(f"{pad}    pub(crate) const {const}: M = M {{ of: {e.index}, at: {position}, ty: {element} }};")
        for child, sub in node[1].items():
            emit_node(child, sub, depth + 1)
        w(f"{pad}}}")

    w("/// Each member of a SEQUENCE and each variant of a CHOICE (`asn_types::M`: the type that has it,")
    w("/// its position there, its type): a named type's in the module of its name in lower case, an")
    w("/// anonymous type's in the module of its place of use within its owner's (`seq_annot::data`);")
    w("/// the member's name in upper case with `_` for `-`.")
    w("#[allow(dead_code)]")
    w("pub(crate) mod member {")
    for child, sub in root[1].items():
        emit_node(child, sub, 1)
    w("}")


# The PSSM's root first, then the mask file's: the types they reach keep their indices when roots
# are added after them.
DEFAULT_ROOTS = [
    ("NCBI-ScoreMat", "PssmWithParameters"),
    ("NCBI-BlastDL", "Blast-db-mask-info"),
    ("NCBI-BlastDL", "Blast-def-line-set"),
    ("NCBI-Blast4", "Blast4-archive"),
    ("NCBI-Blast4", "Blast4-request"),
    ("NCBI-Blast4", "Blast4-get-search-strategy-reply"),
    # Not read by any LOSAT reader as a root, but classes that NCBI's typed-reader programs have
    # built before or while they read (`Built`): CBlastOptions' genetic-code singleton
    # (psiblast and tblastn `-in_pssm`) and blast_formatter's formatting of an archive
    # (Genetic-code-table, Seq-code-set and the code and map tables they reach; BlastOutput and
    # its members after an `-outfmt 5` archive). A `:OtherType` value of those classes is read as
    # that class, so its in-value error matches NCBI's.
    ("NCBI-Seqfeat", "Genetic-code-table"),
    ("NCBI-SeqCode", "Seq-code-set"),
    ("NCBI-BlastOutput", "BlastOutput"),
]


def build_table(source: Path, roots: list[tuple[str, str]]) -> Table:
    objects = source / "src" / "objects"
    mods = load_modules(objects)
    defs = load_defs(objects, mods)
    table = Table(mods, defs)
    for module, name in roots:
        table.named_type(module, name)
    return table


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("source", type=Path, help="NCBI's c++ source directory")
    parser.add_argument("--out", type=Path, help="the table to write (default: standard output)")
    parser.add_argument("--root", action="append", default=[], metavar="Module:Type")
    args = parser.parse_args(argv)
    roots = [tuple(root.split(":", 1)) for root in args.root] or DEFAULT_ROOTS
    table = build_table(args.source, [(m, t) for m, t in roots])
    text = emit(table, [(m, t) for m, t in roots], str(args.source))
    if args.out:
        args.out.write_text(text)
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
