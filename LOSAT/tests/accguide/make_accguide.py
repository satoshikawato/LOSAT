#!/usr/bin/env python3
"""Writes the tables of LOSAT's accession guide from NCBI's built-in one (`kBuiltInGuide`).

Input: NCBI BLAST+ 2.17.0 source (598d8ae6), c++/src/objects/seqloc/accguide2.inc (the C array
`kBuiltInGuide` that `SAccGuide::SAccGuide` feeds line by line to `AddRule`, Seq_id.cpp:1462-1471).
The script loads it as SAccGuide's constructor does (AddRule, x_AddSpecial, x_SplitSpecial and the
cleanup, Seq_id.cpp:1030-1053,1054-1131,1133-1247,1292-1323,1443-1498,1513-1594,1596-1625), with the
values of the type names in acc_info_tests.rs of the output directory, and refuses what it does not model:
an unknown type name (NCBI's fallbacks), a version other than 2 and a `special2` block without it, a
line that AddRule ignores with a warning, a `gnl` rule (it would replace x_InitGeneral's databases), a
mask with `*`, `[` or a backslash, a range of more digits
than x_SplitSpecial reads for the bit, and a special whose prefix rule does not say that it has some.

Output, under LOSAT/src/seqid/accguide/ (read in place by seqid::accguide, which builds nothing):

  guide_tables.rs  the loaded guide: the formats (<letters>+<digits>), each with the places of its
                   rows in the tables of prefixes, wildcards, small specials and big specials.
  ranges.bin       the bits of the small specials: blocks of 32 bytes, those of one small special
                   one after the other. A block holds whole ranges in increasing order: the first
                   bit of the first range (32 bits, little-endian), then numbers of 3 bits a nibble
                   (lowest first, high nibble of a byte first, bit 3 set on all but the last nibble
                   of a number): the size of the range less 1, the bits not set up to the next range
                   (0: no more ranges in this block), the size of that range less 1, and so on. The
                   rest of a block is 0.

It prints the fingerprint of the loaded guide that seqid::accguide's test compares with the one of
the tables (GUIDE_FINGERPRINT): FNV-1a 64 of every format, prefix, wildcard, big special and small
special with its options and ranges, each list after its length.

Usage: python3 -I make_accguide.py <ncbi c++ dir> <LOSAT/src/seqid/accguide>
"""
import bisect
import os
import re
import struct
import sys


def fnv1a64(data):
    h = 0xCBF29CE484222325
    for b in data:
        h ^= b
        h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


MAX_SMALL_SPECIAL_DIGITS = 9


def bit_digits(digits):
    """The number of last digits that x_SplitSpecial reads as the bit (Seq_id.cpp:1599-1605)."""
    if digits == MAX_SMALL_SPECIAL_DIGITS + 1:
        return digits - 2
    return min(digits, MAX_SMALL_SPECIAL_DIGITS)


def to_uint(text):
    """NStr::StringToUInt with fConvErr_NoThrow: 0 for anything but decimal digits."""
    return int(text) if text.isdigit() and text.isascii() else 0


def acc_info_values(out_dir):
    """The value of each type name of acc_info_tests.rs (ACC_INFO_NAMES), its constants and those of
    acc_info.rs evaluated with `|`, `<<` and acc(a, b, c) = a | b | c."""
    text = "".join(open(os.path.join(out_dir, name), encoding="utf-8").read()
                   for name in ("acc_info.rs", "acc_info_tests.rs"))
    consts = dict(re.findall(r"\bconst (\w+): u32 = ([^;]+);", text))
    values = {}

    def evaluate(expr):
        tokens = re.findall(r"0x[0-9a-fA-F_]+|\d[\d_]*|\w+|<<|[|(),]", expr)
        pos = 0

        def atom():
            nonlocal pos
            token = tokens[pos]
            pos += 1
            if token == "acc":
                assert tokens[pos] == "("
                pos += 1
                result = alternatives()
                while tokens[pos] == ",":
                    pos += 1
                    result |= alternatives()
                assert tokens[pos] == ")"
                pos += 1
                return result
            if token[0].isdigit():
                return int(token.replace("_", ""), 0)
            if token not in values:
                values[token] = evaluate(consts[token])
            return values[token]

        def shifted():
            nonlocal pos
            result = atom()
            if pos < len(tokens) and tokens[pos] == "<<":
                pos += 1
                result <<= atom()
            return result

        def alternatives():
            nonlocal pos
            result = shifted()
            while pos < len(tokens) and tokens[pos] == "|":
                pos += 1
                result |= shifted()
            return result

        result = alternatives()
        assert pos == len(tokens), expr
        return result

    table = text[text.index("const ACC_INFO_NAMES"):]
    table = table[table.index("= [") + 3:table.index("\n];")]
    names, depth, item = {}, 0, ""
    for c in table:
        if c == "(":
            depth += 1
            if depth == 1:
                item = ""
                continue
        elif c == ")":
            depth -= 1
            if depth == 0:
                name, expr = re.fullmatch(r'\s*"([a-z0-9_]+)",\s*(.*?),?\s*', item, re.S).groups()
                names[name] = evaluate(expr)
                continue
        if depth >= 1:
            item += c
    return names, evaluate("F_SPECIALS"), evaluate("F_FALLBACK")


class Bits:
    """A bm::bvector as sorted, disjoint, non-adjacent closed ranges; set and clear take the two
    ends in either order (BitMagic 8.0.1, NCBI 598d8ae6 copy: c++/include/util/bitset/bm.h:1216-1217,
    2377-2378)."""

    def __init__(self):
        self.starts, self.ends = [], []

    def set(self, left, right):
        left, right = min(left, right), max(left, right)
        starts, ends = self.starts, self.ends
        first = bisect.bisect_left(ends, left - 1)
        last = bisect.bisect_right(starts, right + 1)
        if first < last:
            left, right = min(left, starts[first]), max(right, ends[last - 1])
        starts[first:last] = [left]
        ends[first:last] = [right]

    def clear(self, left, right):
        left, right = min(left, right), max(left, right)
        starts, ends = self.starts, self.ends
        first = bisect.bisect_left(ends, left)
        last = bisect.bisect_right(starts, right)
        if first >= last:
            return
        kept = []
        if starts[first] < left:
            kept.append((starts[first], left - 1))
        if ends[last - 1] > right:
            kept.append((right + 1, ends[last - 1]))
        starts[first:last] = [k[0] for k in kept]
        ends[first:last] = [k[1] for k in kept]


def load_guide(compact, names, f_specials, f_fallback):
    """The guide that AddRule makes of the compacted lines: for each format, its prefixes and
    wildcards (a value has f_specials when the rule says that there are specials), its big specials
    by their last accession, and its small specials by their key, each with its options."""
    rules, hints = {}, {"submap": None, "small": None, "special2": None, "version": 1}

    def known(name):
        value = names.get(name.lower())
        if value is None:
            sys.exit("unknown type name %r: the fallbacks are not modelled" % name)
        return value

    def find_sub_map(fmt):
        if hints["submap"] != fmt:
            rules.setdefault(fmt, ({}, [], {}, {}))
            hints["submap"] = fmt
            hints["small"] = None

    def split_special(acc, fmt):
        letters, raw = fmt >> 16, fmt & 0xFFFF
        digits = bit_digits(raw)
        if len(acc) == letters + raw:
            pos = len(acc) - digits
            return acc[:pos], to_uint(acc[pos:])
        pos = letters + 2
        result = to_uint(acc[pos + 1:])
        if digits == raw:
            pos -= 2
            result += to_uint(acc[pos:pos + 2]) * 10 ** (digits - 2)
        return acc[:pos], result & 0xFFFFFFFF

    def same(a, b):
        return a & ~f_fallback == b & ~f_fallback

    def add_special(fmt, first, last, value):
        _, _, big, small = rules[fmt]
        key, left = split_special(first, fmt)
        to_key, right = split_special(last, fmt)
        if key != to_key:
            big.setdefault(last, [first, value])[1] = value
            return
        options = small.setdefault(key, [])
        hint = hints["small"]
        if hint is not None and hint[0] == key:
            index = hint[1]
            options[index][0].clear(left, right)
            while not same(options[index][1], value):
                if index == 0:
                    index = hint[1] + 1
                    break
                index -= 1
        else:
            index = 0
        while index < len(options) and not same(options[index][1], value):
            index += 1
        if index == len(options):
            options.append([Bits(), value])
        options[index][0].set(left, right)
        options[index][1] = value
        hints["small"] = (key, index)

    for tokens in compact:
        first = tokens[0]
        if len(tokens) == 2 and first.lower() == "version":
            # AddRule posts a warning for a version above 2 (Seq_id.cpp:1049-1053).
            if tokens[1] != "2":
                sys.exit("not a guide of version 2: %r" % tokens)
            hints["special2"], hints["version"] = None, 2
        elif "+" in first and (len(tokens) == 3 or (len(tokens) == 4 and tokens[3] == "*")):
            hints["special2"] = None
            letters, digits = first.split("+", 1)
            fmt = (to_uint(letters) & 0xFFFF) << 16 | (to_uint(digits) & 0xFFFF)
            value = known(tokens[2])
            find_sub_map(fmt)
            prefixes, wildcards, _, _ = rules[fmt]
            if len(tokens) == 4:
                value |= f_specials
            prefix = tokens[1]
            if "?" not in prefix and "*" not in prefix:
                prefixes[prefix] = value
            else:
                for wildcard in wildcards:
                    if wildcard[0] == prefix:
                        wildcard[1] = value
                        break
                else:
                    wildcards.append([prefix, value])
        elif len(tokens) == 3 and first.lower() == "special":
            hints["special2"] = None
            accs = tokens[1]
            pos = next((i for i, c in enumerate(accs) if c.isdigit()), len(accs))
            dash = accs.find("-", pos)
            end = len(accs) if dash < 0 else dash
            fmt = (pos & 0xFFFF) << 16 | ((end - pos) & 0xFFFF)
            value = known(tokens[2])
            find_sub_map(fmt)
            add_special(fmt, accs[:end], accs if dash < 0 else accs[dash + 1:], value)
        elif len(tokens) >= 3 and first.lower() == "special2":
            if hints["version"] < 2:
                sys.exit("a special2 block before the line of version 2: %r" % tokens)
            letters, _, digits = tokens[1].partition("+")
            fmt = (len(letters) & 0xFFFF) << 16 | (to_uint(digits) & 0xFFFF)
            find_sub_map(fmt)
            hints["special2"] = [fmt, list(letters + "0" * to_uint(digits)), known(tokens[2])]
        elif len(tokens) >= 2 and first == ":":
            fmt, acc, value = hints["special2"]
            for token in tokens[1:]:
                low, _, high = token.partition("-")
                acc[len(acc) - len(low):] = low
                start = "".join(acc)
                if high:
                    acc[len(acc) - len(high):] = high
                add_special(fmt, start, "".join(acc), value)
        elif len(tokens) == 3 and first.lower() == "fallback":
            # The default fallbacks serve unknown type names only (Seq_id.cpp:1348-1363).
            hints["special2"] = None
        elif len(tokens) == 3 and first.lower() == "gnl":
            sys.exit("a gnl rule, which replaces x_InitGeneral's databases: %r" % tokens)
        else:
            sys.exit("a line that AddRule ignores with a warning: %r" % tokens)

    for fmt, (prefixes, wildcards, big, small) in rules.items():
        # The cleanup of the constructor (Seq_id.cpp:1472-1481).
        for key in list(small):
            small[key] = [option for option in small[key] if option[0].starts]
            if not small[key]:
                del small[key]
        letters, size = fmt >> 16, (fmt >> 16) + (fmt & 0xFFFF)
        # The tables' keys: seqid::accguide compares so many characters.
        assert all(len(key) == letters for key in [*prefixes, *(w[0] for w in wildcards), *small])
        assert all(len(first) == len(last) == size for last, (first, _) in big.items())
        for acc in [*small, *big]:
            letters_of = acc[:letters]
            value = prefixes.get(letters_of)
            if value is None:
                value = next((v for m, v in wildcards if mask_matches(letters_of, m)), 0)
            if not value & f_specials:
                sys.exit("no lookup reads the specials of %r" % acc)
    return dict(sorted(rules.items()))


def mask_matches(letters, mask):
    """Whether a mask of letters, `_` and `?` matches (NStr::MatchesMask, and Find's rule that `?`
    is a letter or a digit)."""
    return all(m == c or (m == "?" and c.isalnum()) for c, m in zip(letters, mask))


def fingerprint(rules):
    """The fingerprint of a loaded guide."""
    out = bytearray()

    def put(data):
        out.extend(struct.pack("<I", len(data)))
        out.extend(data)

    def u32(number):
        return struct.pack("<I", number & 0xFFFFFFFF)

    put(u32(len(rules)))
    for fmt, (prefixes, wildcards, big, small) in rules.items():
        put(u32(fmt))
        for items in (sorted(prefixes.items(), key=lambda kv: kv[0].encode()), wildcards):
            put(u32(len(items)))
            for key, value in items:
                put(key.encode())
                put(u32(value))
        put(u32(len(big)))
        for last in sorted(big, key=str.encode):
            first, value = big[last]
            put(last.encode())
            put(first.encode())
            put(u32(value))
        put(u32(len(small)))
        for key in sorted(small, key=str.encode):
            put(key.encode())
            put(u32(len(small[key])))
            for bits, value in small[key]:
                put(u32(value))
                put(u32(len(bits.starts)))
                for left, right in zip(bits.starts, bits.ends):
                    put(u32(left))
                    put(u32(right))
    return fnv1a64(out)


BLOCK_SIZE = 32


def range_blocks(bits):
    """The blocks of ranges.bin that hold the ranges of one small special."""
    capacity = 2 * (BLOCK_SIZE - 4)
    blocks = []

    def nibbles_of(number):
        nibbles = [number & 7]
        while number > 7:
            number >>= 3
            nibbles[-1] |= 8
            nibbles.append(number & 7)
        return nibbles

    previous = None
    for start, end in zip(bits.starts, bits.ends):
        size = nibbles_of(end - start)
        if previous is not None:
            more = nibbles_of(start - previous - 1) + size
        if previous is not None and len(blocks[-1][1]) + len(more) <= capacity:
            blocks[-1][1].extend(more)
        else:
            assert len(size) <= capacity
            blocks.append((start, size))
        previous = end
    out = []
    for start, nibbles in blocks:
        nibbles += [0] * (capacity - len(nibbles))
        pairs = zip(nibbles[::2], nibbles[1::2])
        out.append(struct.pack("<I", start) + bytes(high << 4 | low for high, low in pairs))
    return out


HEADER = """\
//! NCBI's built-in accession guide as `SAccGuide` holds it once loaded: written by
//! `LOSAT/tests/accguide/make_accguide.py` from `accguide2.inc` of 2.17.0 (598d8ae6). Do not edit.
//!
//! A key shorter than its column ends in NUL characters; it has as many characters as its format
//! has letters (a big special: letters and digits). A value is a `CSeq_id::EAccessionInfo`.

use super::{AccInfo, Format};
use std::ops::Range;
"""


def write_tables(rules, out_dir):
    """guide_tables.rs, laid out as rustfmt does, and ranges.bin."""
    formats, prefix_rows, wildcard_rows, small_rows, big_rows, blocks = [], [], [], [], [], []

    def value(number):
        return "0x%04x_%04x" % (number >> 16, number & 0xFFFF)

    def rows(table, new):
        start = len(table)
        table.extend(new)
        return "%d..%d" % (start, len(table))

    def width(keys):
        return max(map(len, keys))

    def key(text, size):
        return '*b"%s"' % (text + "\\0" * (size - len(text)))

    prefix_width = width(p for prefixes, _, _, _ in rules.values() for p in prefixes)
    wildcard_width = width(w[0] for _, wildcards, _, _ in rules.values() for w in wildcards)
    small_width = width(k for _, _, _, small in rules.values() for k in small)
    big_width = width(k for _, _, big, _ in rules.values() for k in big)
    for fmt, (prefixes, wildcards, big, small) in rules.items():
        places = [
            ("prefixes", rows(prefix_rows, (
                "(%s, %s)" % (key(p, prefix_width), value(prefixes[p]))
                for p in sorted(prefixes, key=str.encode)))),
            ("wildcards", rows(wildcard_rows, (
                "(%s, %s)" % (key(mask, wildcard_width), value(v)) for mask, v in wildcards))),
            ("small_specials", rows(small_rows, (
                "(%s, %s, %s)" % (key(k, small_width), value(v), rows(blocks, range_blocks(bits)))
                for k in sorted(small, key=str.encode) for bits, v in small[k]))),
            ("big_specials", rows(big_rows, (
                "(%s, %s, %s)" % (key(last, big_width), key(big[last][0], big_width),
                                  value(big[last][1]))
                for last in sorted(big, key=str.encode)))),
        ]
        formats.append("Format {\n        fmt: %s,\n%s    }" % (
            value(fmt), "".join("        %s: %s,\n" % place for place in places)))
    tables = [
        ("The formats, by their key (`SAccGuide::s_Key`).", "FORMATS", "Format", formats),
        ("The prefixes of each format, in order.", "PREFIXES",
         "([u8; %d], AccInfo)" % prefix_width, prefix_rows),
        ("The wildcards of each format, in the order of the guide's lines.", "WILDCARDS",
         "([u8; %d], AccInfo)" % wildcard_width, wildcard_rows),
        ("The small specials of each format, in the order of their keys, each option of a key in\n"
         "/// the order that a lookup reads them: the key, the value and the blocks of `ranges.bin`.",
         "SMALL_SPECIALS", "([u8; %d], AccInfo, Range<u16>)" % small_width, small_rows),
        ("The big specials of each format, in the order of their last accession, which is the key:\n"
         "/// the last accession, the first one and the value.",
         "BIG_SPECIALS", "([u8; %d], [u8; %d], AccInfo)" % (big_width, big_width), big_rows),
    ]
    with open(os.path.join(out_dir, "guide_tables.rs"), "w", encoding="ascii", newline="\n") as f:
        f.write(HEADER)
        for doc, name, row, items in tables:
            f.write("\n/// %s\npub(super) static %s: [%s; %d] = [\n" % (doc, name, row, len(items)))
            f.writelines("    %s,\n" % item for item in items)
            f.write("];\n")
    assert len(blocks) <= 0xFFFF
    with open(os.path.join(out_dir, "ranges.bin"), "wb") as f:
        f.write(b"".join(blocks))
    print("formats", len(formats), "prefixes", len(prefix_rows), "wildcards", len(wildcard_rows),
          "small specials", len(small_rows), "big specials", len(big_rows), "blocks", len(blocks))


def main():
    src_dir, out_dir = sys.argv[1], sys.argv[2]
    src = open(os.path.join(src_dir, "src/objects/seqloc/accguide2.inc"), encoding="ascii").read()
    start = src.index("kBuiltInGuide[] = {")
    body = src[start:src.index("};", start)]
    literals = re.findall(r'"((?:[^"\\]|\\.)*)"', body)
    if any(re.search(r'\\[^"]', lit) for lit in literals):
        sys.exit("an escape other than \\\" in a string literal: not expected")
    literals = [lit.replace('\\"', '"') for lit in literals]
    compact = []
    for line in literals:
        tokens = line.split("#", 1)[0].split()
        if tokens:
            compact.append(tokens)
    block_bits = None
    for tokens in compact:
        if tokens[0] == ":":
            if block_bits is None:
                sys.exit("a continuation line that does not follow a special2 line: %r" % tokens)
            side = r"\d{1,%d}" % block_bits if block_bits else r"(?!)"
            if not all(re.fullmatch(r"%s(-%s)?" % (side, side), t) for t in tokens[1:]):
                sys.exit("a range of more digits than the bit has, or not digits: %r" % tokens)
        else:
            if any(c in t for t in tokens[1:3] for c in "\\[*"):
                sys.exit("unexpected mask character: %r" % tokens)
            block_bits = None
            if len(tokens) >= 3 and tokens[0].lower() == "special2":
                block_bits = bit_digits(to_uint(tokens[1].partition("+")[2]))
    canonical = "".join(" ".join(t) + "\n" for t in compact).encode("ascii")
    print("lines", len(compact), "bytes", len(canonical), "fnv1a64 0x%016x" % fnv1a64(canonical))
    names, f_specials, f_fallback = acc_info_values(out_dir)
    rules = load_guide(compact, names, f_specials, f_fallback)
    write_tables(rules, out_dir)
    print("guide fingerprint 0x%016x" % fingerprint(rules))


if __name__ == "__main__":
    main()
