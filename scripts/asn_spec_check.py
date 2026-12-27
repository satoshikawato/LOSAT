#!/usr/bin/env python3
"""Check of LOSAT's ASN.1 type table against the type information NCBI's datatool generated.

The companion of `asn_spec_gen.py` (a maintainer tool; LOSAT's build runs neither). It checks:
  1. the table checked in (`LOSAT/src/report/serial/asn_types/table.rs`) is what the generator
     writes from the same NCBI source;
  2. every SEQUENCE and CHOICE of the table, named or anonymous, against its
     `BEGIN_NAMED_*_INFO` block in NCBI's generated `*_.cpp`: the member or variant names in
     order, the `->SetOptional()` and `->SetDefault(` marks, and the delayed member
     (`->SetDelayBuffer(`);
  3. every value list (ENUMERATED and INTEGER with named values) against its
     `BEGIN_NAMED_ENUM_*INFO` block: the names and numbers in order, and whether it is an INTEGER;
  4. the C++ storage of every INTEGER member and list element against the `typedef` of the
     generated `*_.hpp` (`TSeqPos` Uint4, `int` Int4, `Int8`/`TGi`/`TEntrezId` Int8, ...; a
     widening of the generator's `WIDENED` against the storage it widens), and of every named
     INTEGER against its `BEGIN_ALIAS_INFO` (`PubMedId` Int8);
  5. no class of the table is read in random order (`SetRandomOrder` with true) and all are
     `DataSpec` of `EDataSpec::eASN` where the block names a data spec;
  6. the kind of every member's and variant's value (VisibleString, UTF8String, StringStore,
     REAL, BOOLEAN, NULL, OCTET STRING, INTEGER, ENUMERATED, or the class it names) against the
     `ADD_NAMED_*` macro of the block, the `BEGIN_ALIAS_INFO` of a named alias and the typedef
     of the generated header;
  7. no type that a delayed member reaches is a named alias or a named SEQUENCE OF / SET OF:
     NCBI's skip of a delayed value pushes an `eFrameNamed` frame for them (`SkipNamedType`,
     objistr.cpp:1302-1312), which the typed reader does not (it reads, and skips, the
     member's value with the frames of its class, choice and list types only);
  8. the REF mark of every SEQUENCE member against its macro (`ADD_NAMED_REF_MEMBER`, a member
     held by `CRef<>`, which has no `SetSetFlag`; every other member has one), and the `refs` mark
     of every SEQUENCE OF / SET OF (a member's anonymous list, a named list's implicit class)
     against `STL_CRef` in its macro: the readers read NCBI's pointer forms (`NULL`, `@n`,
     `:Type`) where these `CRef<>`s are empty, and add `error while reading` for a member with a
     set flag (`ReadWithSetFlagMember`).

Usage:
  asn_spec_check.py <NCBI c++ source dir> [--table <table.rs>]

Exit status 0 when everything agrees, 1 with the differences listed otherwise.
"""
from __future__ import annotations

import argparse
import importlib.util
import re
import sys
from pathlib import Path
from types import ModuleType
from typing import Any, Optional

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TABLE = ROOT / "LOSAT" / "src" / "report" / "serial" / "asn_types" / "table.rs"


def load_generator() -> ModuleType:
    spec = importlib.util.spec_from_file_location("asn_spec_gen", HERE / "asn_spec_gen.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules["asn_spec_gen"] = module
    spec.loader.exec_module(module)
    return module


BLOCK = re.compile(
    r'BEGIN_NAMED_(?:BASE_)?(?:CLASS|CHOICE|IMPLICIT_CLASS|BASE_IMPLICIT_CLASS)_INFO\("([^"]*)",'
    r'[^\n]*\n(.*?)\nEND_(?:CLASS|CHOICE)_INFO', re.S)
ENUM = re.compile(
    r'BEGIN_NAMED_ENUM_(?:IN_)?INFO\("([^"]*)",[^\n]*?(true|false)\)\n(.*?)\nEND_ENUM_(?:IN_)?INFO',
    re.S)
INTERNAL = re.compile(r'SET_(?:ENUM_)?INTERNAL_NAME\("([^"]*)", "([^"]*)"\)')
ITEM = re.compile(r'ADD_NAMED_[A-Z_]*(?:MEMBER|VARIANT)\("([^"]+)"')
ITEM_ARGS = re.compile(r'(ADD_NAMED_[A-Z_]*(?:MEMBER|VARIANT))\("[^"]+"(.*)$')
ALIAS = re.compile(r'BEGIN_ALIAS_INFO\("[^"]*", (\w+), (\w+), \(([^)]*)\)\)')
VALUE = re.compile(r'ADD_ENUM_VALUE\("([^"]+)",\s*([^)]*)\)')
TYPEDEF = re.compile(r'^\s*typedef (.+?) T(\w+);', re.M)

# The C++ types of the generated headers, as the text reader reads them (the generator's
# STORAGE, with the names the headers use).
CXX_STORAGE = {
    "int": "Int4", "TSignedSeqPos": "Int4", "TSeqPos": "Uint4", "unsigned": "Uint4",
    "unsigned int": "Uint4", "Int2": "Int2", "Int8": "Int8", "TGi": "Int8", "TEntrezId": "Int8",
    "TIntId": "Int8", "ncbi::TGi": "Int8", "ncbi::TEntrezId": "Int8", "ncbi::TIntId": "Int8",
    "Int4": "Int4", "NCBI_NS_NCBI::TGi": "Int8", "NCBI_NS_NCBI::TEntrezId": "Int8",
    "NCBI_NS_NCBI::TIntId": "Int8", "TTaxId": "Int4", "ncbi::TTaxId": "Int4",
    "NCBI_NS_NCBI::TTaxId": "Int4",
}
ENUM_CONST = re.compile(r"\b(e\w+)\s*=\s*(-?\d+)")

# The value kind of a C++ type of the generated code (check 6), in the table's words.
CXX_KIND = {
    "string": "String:Visible", "std::string": "String:Visible", "double": "Real",
    "bool": "Boolean", **{cxx: "Integer" for cxx in CXX_STORAGE},
}


def kind_of_args(args: str, aliases: dict[str, tuple[str, str]]) -> Optional[str]:
    """The value kind that the type arguments of an `ADD_NAMED_*` macro give, or None."""
    if "CStringUTF8" in args:
        return "String:Utf8"
    if "StringStore" in args:
        return "String:Store"
    if "STL_CHAR_vector" in args:
        return "Octets"
    # `BigInt, ()`: `SERIAL_REF_BigInt`, an Int8 (serial/serialimpl.hpp:114-116).
    if re.search(r"\bBigInt\b", args):
        return "Integer"
    if "(ENUM," in args:
        return "Enumerated|Integer"
    if re.search(r"\bC_\w+", args):
        return "class:anon"
    m = re.search(r"STD, \(([^)]*)\)", args)
    if m:
        return CXX_KIND.get(m.group(1).strip(), "STD:" + m.group(1).strip())
    found = [c for c in re.findall(r"\b(C[A-Z]\w*)\b", args) if c != "CLASS"]
    if not found:
        return None
    cls = found[-1]
    if cls in aliases:
        kind, arg = aliases[cls]
        if kind == "STD":
            return CXX_KIND.get(arg.strip("() "), "STD:" + arg)
        if kind == "StringStore":
            return "String:Store"
        if kind == "STL_CHAR_vector":
            return "Octets"
        if kind == "CLASS":
            return "class:" + arg.strip("() ")
    return "class:" + str(cls)


def table_kind(table: Any, ty: int) -> str:
    """The value kind of table entry `ty` (through aliases and anonymous lists), in the words of
    `kind_of_args`."""
    e = table.entries[ty]
    while e.kind == "Alias":
        e = table.entries[e.element]
    while e.kind == "List" and not e.name:
        e = table.entries[e.element]
        while e.kind == "Alias":
            e = table.entries[e.element]
    if e.kind == "String":
        return "String:" + str(e.string)
    if e.kind in ("Sequence", "Choice", "List") and e.name:
        return "class:C" + str(e.name).replace("-", "_")
    if e.kind in ("Sequence", "Choice"):
        return "anon"
    if e.kind == "Enumerated":
        return "Integer" if e.integer else "Enumerated"
    return str(e.kind)


def kind_agrees(mine: str, ncbi: str) -> bool:
    if mine == ncbi:
        return True
    # a named INTEGER is generated as an ENUM member too (with an `IsInteger` list)
    if ncbi == "Enumerated|Integer" and mine in ("Enumerated", "Integer"):
        return True
    if mine == "anon" and ncbi in ("class:anon", "?"):
        return True
    # a member whose typedefs name several C++ types agrees with any of their kinds
    return ncbi.startswith("?") and mine.replace("String:", "") in ncbi


BASE_CLASS = re.compile(r"^class (?:NCBI_\w+ )?C(\w+)_Base\b", re.M)
HEADERS: dict[Path, dict[str, list[Path]]] = {}


def generated_headers(include: Path, type_name: str, subdir: Optional[str] = None) -> list[Path]:
    """The generated header of `type_name`: `<Type>_.hpp`, or, where datatool shortened the file
    name (`Blast4-queue-search-request` is `Blast4_queue_search_reques_.hpp`), the header that
    declares its class `C<Type>_Base`. With `subdir` (the directory of the type's module), that
    directory's header when it has one: two modules can define a type of the same name
    (NCBI-BlastOutput's and NCBI-BlastOutput2's `Statistics`)."""
    stem = type_name.replace("-", "_")
    if subdir and (include / subdir / f"{stem}_.hpp").is_file():
        return [include / subdir / f"{stem}_.hpp"]
    direct = sorted(include.glob(f"*/{stem}_.hpp"))
    if direct:
        return direct
    if include not in HEADERS:
        index: dict[str, list[Path]] = {}
        for path in sorted(include.glob("*/*_.hpp")):
            for m in BASE_CLASS.finditer(path.read_text(encoding="latin-1")):
                index.setdefault(m.group(1), []).append(path)
        HEADERS[include] = index
    return HEADERS[include].get(stem, [])


def header_constants(include: Path, type_name: str, subdir: Optional[str] = None) -> dict[str, int]:
    """The enum constants (`eRepr_raw` with the value 2) of the generated header of `type_name`."""
    out: dict[str, int] = {}
    for path in generated_headers(include, type_name, subdir):
        for m in ENUM_CONST.finditer(path.read_text(encoding="latin-1")):
            out.setdefault(m.group(1), int(m.group(2)))
    return out


def blocks_by_key(objects: Path) -> tuple[
        dict[str, list[str]], dict[str, list[tuple[str, str]]], dict[str, tuple[str, str]]]:
    """The class/choice blocks and the enum blocks of the generated files, by type name, or by
    `Owner.member` for an anonymous type (`SET_INTERNAL_NAME`); and the named aliases
    (`BEGIN_ALIAS_INFO`), C++ class -> (kind macro, its argument)."""
    classes: dict[str, list[str]] = {}
    enums: dict[str, list[tuple[str, str]]] = {}
    aliases: dict[str, tuple[str, str]] = {}
    for path in sorted(objects.glob("*/*_.cpp")):
        text = path.read_text(encoding="latin-1")
        for m in ALIAS.finditer(text):
            aliases[m.group(1)] = (m.group(2), m.group(3).strip())
        for m in BLOCK.finditer(text):
            name, body = m.group(1), m.group(2)
            internal = INTERNAL.search(body)
            key = name if name else (f"{internal.group(1)}.{internal.group(2)}" if internal else "")
            classes.setdefault(key, []).append(body)
        for m in ENUM.finditer(text):
            name, integer, body = m.group(1), m.group(2), m.group(3)
            internal = INTERNAL.search(body)
            key = name if name else (f"{internal.group(1)}.{internal.group(2)}" if internal else "")
            enums.setdefault(key, []).append((integer, body))
    return classes, enums, aliases


def header_typedefs(include: Path, type_name: str, subdir: Optional[str] = None) -> dict[str, set[str]]:
    """`T<Member>` -> the C++ types of its typedefs in the generated header of `type_name`."""
    out: dict[str, set[str]] = {}
    for path in generated_headers(include, type_name, subdir):
        for m in TYPEDEF.finditer(path.read_text(encoding="latin-1")):
            out.setdefault(m.group(2), set()).add(m.group(1).strip())
    return out


def typedef_name(member: str) -> str:
    return member[0].upper() + member[1:].replace("-", "_")


def element_cxx(cxx: str) -> Optional[str]:
    m = re.fullmatch(r"(?:vector|list|set|multiset)< (.+) >", cxx)
    return m.group(1).strip() if m else None


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    parser.add_argument("source", type=Path, help="NCBI's c++ source directory")
    parser.add_argument("--table", type=Path, default=TABLE)
    args = parser.parse_args(argv)
    gen = load_generator()
    table = gen.build_table(args.source, gen.DEFAULT_ROOTS)
    problems: list[str] = []

    # 1. The table checked in is the generator's.
    text = gen.emit(table, gen.DEFAULT_ROOTS, str(args.source))
    if not args.table.exists() or args.table.read_text() != text:
        problems.append(f"{args.table} differs from the generator's output: regenerate it")

    objects = args.source / "src" / "objects"
    include = args.source / "include" / "objects"
    classes, enums, aliases = blocks_by_key(objects)
    checked = {"classes": 0, "lists": 0, "storage": 0, "kinds": 0, "refs": 0}

    def owner_of(entry_path: str) -> str:
        return entry_path.split(".", 1)[0]

    # The directory of each named type's module (`blastxml` for NCBI-BlastOutput), where its
    # generated header is.
    module_dir = {e.name: Path(table.mods[e.module].path).parent.as_posix()
                  for e in table.entries if e.name and e.module in table.mods}

    for e in table.entries:
        key = e.name or e.path
        if e.kind in ("Sequence", "Choice"):
            candidates = classes.get(key, [])
            if not candidates:
                problems.append(f"{key}: no generated class or choice block")
                continue
            want = [spec.name for spec, _, _ in e.members]
            found = False
            for body in candidates:
                lines = [ln for ln in body.split("\n") if ITEM.search(ln)]
                names = [ITEM.search(ln).group(1) for ln in lines]  # type: ignore[union-attr]
                if names != want:
                    continue
                marks: list[str] = []
                for (spec, _, delayed), ln in zip(e.members, lines):
                    if e.kind == "Sequence":
                        optional = "->SetOptional()" in ln or "->SetDefault(" in ln
                        if (spec.optional or spec.default is not None) != optional:
                            marks.append(f"{spec.name}: OPTIONAL/DEFAULT")
                        if (spec.default is not None) != ("->SetDefault(" in ln):
                            marks.append(f"{spec.name}: DEFAULT")
                    if delayed != ("->SetDelayBuffer(" in ln):
                        marks.append(f"{spec.name}: delayed")
                if "SetRandomOrder(true)" in body:
                    marks.append("random order")
                if "DataSpec(" in body and "DataSpec(ncbi::EDataSpec::eASN)" not in body:
                    marks.append("data spec")
                if marks:
                    problems.append(f"{key}: " + ", ".join(marks))
                # 6. The kind of each member's value.
                owner = e.name or owner_of(e.path)
                typedefs = header_typedefs(include, owner, module_dir.get(owner))
                for (spec, ty, _), ln in zip(e.members, lines):
                    macro, rest = ITEM_ARGS.search(ln).groups()  # type: ignore[union-attr]
                    if "NULL" in macro:
                        ncbi = "Null"
                    elif "ENUM" in macro:
                        ncbi = "Enumerated|Integer"
                    elif "_STD_" in macro:
                        kinds = {CXX_KIND.get(t, "STD:" + t)
                                 for t in typedefs.get(typedef_name(spec.name), set())}
                        ncbi = kinds.pop() if len(kinds) == 1 else "?" + "|".join(sorted(kinds))
                    else:
                        ncbi = kind_of_args(rest, aliases) or "?"
                    mine = table_kind(table, ty)
                    if not kind_agrees(mine, ncbi):
                        problems.append(f"{key}.{spec.name}: value kind {mine}, NCBI {ncbi}")
                    checked["kinds"] += 1
                    # 8. CRef<> members (no set flag) and CRef<> list elements.
                    if e.kind == "Sequence":
                        ref = gen.is_ref_member(table, e, spec.name, ty)
                        if ref != (macro == "ADD_NAMED_REF_MEMBER"):
                            problems.append(f"{key}.{spec.name}: REF {ref}, NCBI {macro}")
                        if ref == ("SetSetFlag(" in ln):
                            problems.append(f"{key}.{spec.name}: REF {ref}, set flag "
                                            f"{'SetSetFlag(' in ln}")
                        checked["refs"] += 1
                    target = table.entries[ty]
                    if target.kind == "List" and not target.name:
                        refs = gen.is_class(table, target.element)
                        if refs != ("STL_CRef" in rest):
                            problems.append(f"{key}.{spec.name}: list refs {refs}, NCBI {rest.strip()}")
                        checked["refs"] += 1
                found = True
                break
            if not found:
                problems.append(f"{key}: the members {want} are not those of NCBI's block")
            checked["classes"] += 1
            # 4. The storage of the INTEGER members and list elements.
            owner = e.name or owner_of(e.path)
            typedefs = header_typedefs(include, owner, module_dir.get(owner))
            for spec, ty, _ in e.members:
                target = table.entries[ty]
                cxx = typedefs.get(typedef_name(spec.name), set())
                if target.kind == "Integer" and not target.name:
                    got = {CXX_STORAGE.get(t, t) for t in cxx}
                    # LOSAT's widenings: NCBI's storage is the one widened.
                    ncbi, losat = gen.WIDENED.get((owner, spec.name),
                                                  (target.storage, target.storage))
                    if got and (got != {ncbi} or target.storage != losat):
                        problems.append(f"{key}.{spec.name}: storage {target.storage}, NCBI {sorted(cxx)}")
                    checked["storage"] += 1 if got else 0
                elif target.kind == "List" and not target.name:
                    element = table.entries[target.element]
                    if element.kind == "Integer" and not element.name:
                        got = {CXX_STORAGE.get(x, x) for x in (element_cxx(t) for t in cxx) if x}
                        # LOSAT's widenings: NCBI's storage is the one widened.
                        ncbi, losat = gen.WIDENED.get((owner, f"{spec.name}.E"),
                                                      (element.storage, element.storage))
                        if got and (got != {ncbi} or element.storage != losat):
                            problems.append(f"{key}.{spec.name}.E: storage {element.storage}, NCBI {sorted(cxx)}")
                        checked["storage"] += 1 if got else 0
        elif e.kind == "List" and e.name:
            # 8. A named list (NCBI's implicit class): its one member's elements.
            bodies = classes.get(e.name, [])
            lines = [ln for body in bodies for ln in body.split("\n")
                     if re.search(r'ADD_NAMED_[A-Z_]*MEMBER\("",', ln)]
            if len(lines) != 1:
                problems.append(f"{key}: no implicit class block with one member")
            else:
                refs = gen.is_class(table, e.element)
                if refs != ("STL_CRef" in lines[0]):
                    problems.append(f"{key}: list refs {refs}, NCBI {lines[0].strip()}")
                checked["refs"] += 1
        elif e.kind == "Integer" and e.name:
            # 4. The storage of a named INTEGER (`PubMedId ::= INTEGER`), from its alias info.
            kind, arg = aliases.get("C" + e.name.replace("-", "_"), ("", ""))
            alias_storage = CXX_STORAGE.get(arg.strip("() ")) if kind == "STD" else None
            if alias_storage != e.storage:
                problems.append(f"{key}: storage {e.storage}, NCBI alias {kind} {arg}")
            checked["storage"] += 1
        elif e.kind == "Enumerated":
            candidates_enum = enums.get(key, [])
            if not candidates_enum:
                problems.append(f"{key}: no generated value list")
                continue
            want_values = [(name, number) for name, number in e.values]
            owner = e.name or owner_of(e.path)
            constants = header_constants(include, owner, module_dir.get(owner))
            ok = False
            for integer, body in candidates_enum:
                values: list[tuple[str, Optional[int]]] = []
                for name, number in VALUE.findall(body):
                    number = number.strip()
                    if re.fullmatch(r"-?\d+", number):
                        values.append((name, int(number)))
                    else:
                        values.append((name, constants.get(number.rsplit("::", 1)[-1])))
                if values == want_values and (integer == "true") == e.integer:
                    ok = True
                    break
            if not ok:
                problems.append(f"{key}: the value list or its INTEGER mark differs from NCBI's")
            checked["lists"] += 1

    # 7. The types a delayed member reaches.
    reached: set[int] = set()
    todo = [ty for e in table.entries if e.kind == "Sequence"
            for _, ty, delayed in e.members if delayed]
    while todo:
        ty = todo.pop()
        if ty in reached:
            continue
        reached.add(ty)
        e = table.entries[ty]
        if e.kind == "Alias" or (e.kind == "List" and e.name):
            problems.append(f"{e.name or e.path}: reached by a delayed member, a named "
                            f"{'alias' if e.kind == 'Alias' else 'list'} (SkipNamedType's frame)")
        if e.kind in ("Sequence", "Choice"):
            todo.extend(ty for _, ty, _ in e.members)
        elif e.kind in ("List", "Alias"):
            todo.append(e.element)
    checked["delayed"] = len(reached)

    for problem in problems:
        print(problem)
    print(f"{checked['classes']} SEQUENCE/CHOICE types, {checked['lists']} value lists, "
          f"{checked['storage']} INTEGER storages, {checked['kinds']} member value kinds, "
          f"{checked['delayed']} types under delayed members, {checked['refs']} CRef marks checked: "
          f"{len(problems)} differences")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
