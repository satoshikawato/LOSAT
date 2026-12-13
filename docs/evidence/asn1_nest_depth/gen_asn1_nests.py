#!/usr/bin/env python3
"""An ASN.1 input of NCBI BLAST+ whose values nest one of their recursive types DEPTH levels deep.

usage: python3 -I gen_asn1_nests.py SEED KIND DEPTH > OUT

SEED is an input that NCBI BLAST+ 2.17.0 wrote or reads (the README of this folder names each), in ASN.1 text
or binary (BER, NCBI's indefinite lengths); OUT is in the SEED's encoding. KIND:

  align  the first Seq-align of the results, nested DEPTH levels through `segs disc` around its segments
         (`segs disc { { type partial, dim 2, segs ... } }`; a BLAST archive, `-outfmt 11`)
  set    DEPTH Bioseq-sets around the entries: of the request's queries (`queries bioseq-set { seq-set { ... } }`
         of an archive or a search strategy), or around the whole Seq-entry (a makeblastdb input)
  mix    a feature on the first Bioseq (of the queries, or of the Seq-entry) whose location is DEPTH Seq-loc
         mixes around an interval on that Bioseq's first Seq-id (`annot { { data ftable { { data region "x",
         location mix { mix { ... int { from 0, to 1, id ... } } } } } } }`)
  user   (text only) a User-object descriptor appended to the first Bioseq's descr whose field holds DEPTH
         User-objects through `data objects` (`user { type str "x", data { { label str "x", data objects {
         { type str "x", data { ... { label str "x", data int 0 } } } } } } }`)

DEPTH 0 gives the SEED's values with the KIND's frame and no level (`align`: the SEED itself).
Deterministic, standard library only.
"""
import re
import sys
from pathlib import Path


# ---------------------------------------------------------------- text

def skip_value_end(s: bytes, i: int) -> int:
    """From the `{` at s[i], the index just past its matching `}` (strings and hex strings skipped)."""
    assert s[i:i + 1] == b"{", (i, s[i:i + 20])
    depth = 0
    n = len(s)
    while i < n:
        c = s[i]
        if c == 0x22:  # "..." with "" inside
            i += 1
            while True:
                j = s.index(b'"', i)
                if s[j + 1:j + 2] == b'"':
                    i = j + 2
                    continue
                i = j + 1
                break
            continue
        if c == 0x27:  # '...'H
            i = s.index(b"'", i + 1) + 1
            continue
        if c == 0x7B:
            depth += 1
        elif c == 0x7D:
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    raise SystemExit("unbalanced braces")


def brace_after(s: bytes, pat: bytes, start: int = 0) -> tuple[int, int]:
    """The `{ ... }` that follows the first match of the regex PAT from START: (index of `{`, end)."""
    m = re.compile(pat).search(s, start)
    if not m:
        raise SystemExit(f"no {pat!r} in the seed")
    b = s.index(b"{", m.end() - 1)
    return b, skip_value_end(s, b)


def first_member(body: bytes) -> bytes:
    """The text of the first element of a `{ a, b, ... }` body (without the braces)."""
    depth = 0
    i = 0
    while i < len(body):
        c = body[i]
        if c == 0x22:
            i = body.index(b'"', i + 1)
            while body[i + 1:i + 2] == b'"':
                i = body.index(b'"', i + 2)
        elif c == 0x27:
            i = body.index(b"'", i + 1)
        elif c == 0x7B:
            depth += 1
        elif c == 0x7D:
            depth -= 1
        elif c == 0x2C and depth == 0:
            return body[:i].strip()
        i += 1
    return body.strip()


def first_bioseq_text(s: bytes) -> tuple[int, int]:
    """(index of `{`, end) of the first Bioseq: of the queries, or the Seq-entry's."""
    q = re.search(rb"queries bioseq-set ", s)
    return brace_after(s, rb"(?<![-\w])seq \{", q.end() if q else 0)


def text_nest(s: bytes, kind: str, d: int) -> bytes:
    if kind == "align":
        r = re.search(rb"\n *results \{", s)
        b, e = brace_after(s, rb"segs denseg \{", r.end() if r else 0)
        a = s.rindex(b"segs denseg", 0, b + 1)
        return s[:a] + b"segs disc {\n{\ntype partial,\ndim 2,\n" * d + s[a:e] + b"\n}\n}" * d + s[e:]
    if kind == "set":
        if s.startswith(b"Seq-entry ::= "):
            a = len(b"Seq-entry ::= ")
            return s[:a] + b"set {\nseq-set {\n" * d + s[a:].rstrip(b"\n") + b"\n}\n}" * d + b"\n"
        q = re.search(rb"queries bioseq-set ", s)
        b, e = brace_after(s, rb"seq-set \{", q.end())
        return s[:b + 1] + b"\nset {\nseq-set {" * d + s[b + 1:e - 1] + b"}\n}\n" * d + s[e - 1:]
    if kind == "mix":
        b, e = first_bioseq_text(s)
        ib, ie = brace_after(s, rb"id \{", b)
        sid = first_member(s[ib + 1:ie - 1])
        loc = b"mix {\n" * d + b"int {\nfrom 0,\nto 1,\nid " + sid + b"\n}" + b"\n}" * d
        annot = b",\nannot {\n{\ndata ftable {\n{\ndata region \"x\",\nlocation " + loc + b"\n}\n}\n}\n}"
        k = e - 1
        while s[k - 1:k] in (b" ", b"\n"):
            k -= 1
        return s[:k] + annot + s[k:]
    if kind == "user":
        b, e = first_bioseq_text(s)
        lvl = b'{\nlabel str "x",\ndata objects {\n{\ntype str "x",\ndata {\n'
        obj = (b'user {\ntype str "x",\ndata {\n' + lvl * d + b'{\nlabel str "x",\ndata int 0\n}'
               + b"\n}\n}\n}\n}" * d + b"\n}\n}")
        m = re.compile(rb"\n *descr \{").search(s, b, e)
        if m:
            db, de = brace_after(s, rb"descr \{", m.start())
            k = de - 1
            while s[k - 1:k] in (b" ", b"\n"):
                k -= 1
            return s[:k] + b",\n" + obj + s[k:]
        ib, _ = brace_after(s, rb"\n *inst \{", b)
        a = s.rindex(b"inst", 0, ib)
        return s[:a] + b"descr {\n" + obj + b"\n},\n" + s[a:]
    raise SystemExit(f"unknown kind {kind}")


# ---------------------------------------------------------------- BER

def ber_tree(s: bytes, i: int, end: int, out: list) -> int:
    """Parse BER from i to end (or to an end-of-contents); append (start, content_start, end, tag, kids)."""
    while i < end:
        if s[i] == 0 and s[i + 1] == 0:
            return i + 2
        st = i
        tag = s[i]
        i += 1
        assert tag & 31 != 31, "multi-byte tags are not used by NCBI's BLAST types"
        ln = s[i]
        i += 1
        kids: list = []
        if ln == 0x80:
            j = ber_tree(s, i, end, kids)
            out.append((st, i, j, tag, kids))
            i = j
            continue
        if ln & 0x80:
            k = ln & 127
            ln = int.from_bytes(s[i:i + k], "big")
            i += k
        if tag & 0x20:
            ber_tree(s, i, i + ln, kids)
        out.append((st, i, i + ln, tag, kids))
        i += ln
    return i


def walk(nodes):
    for nd in nodes:
        yield nd
        yield from walk(nd[4])


def tags(nd) -> list[int]:
    return [k[3] for k in nd[4]]


def ber_nest(s: bytes, kind: str, d: int) -> bytes:
    top: list = []
    ber_tree(s, 0, len(s), top)
    if kind == "align":
        # A Seq-align: [0] type (ENUMERATED) first, a [3] segs whose variant is not disc ([4]).
        al = next(nd for nd in walk(top) if nd[3] == 0x30 and nd[4] and nd[4][0][3] == 0xA0
                  and nd[4][0][4] and nd[4][0][4][0][3] == 0x0A and 0xA3 in tags(nd)
                  and nd[4][tags(nd).index(0xA3)][4][0][3] in (0xA0, 0xA1, 0xA2, 0xA3, 0xA5, 0xA6))
        sg = al[4][tags(al).index(0xA3)]
        assert s[sg[0] + 1] == 0x80
        level = bytes.fromhex("a380" "a480" "3180" "3080" "a080" "0a0103" "0000" "a180" "020102" "0000")
        return s[:sg[0]] + level * d + s[sg[0]:sg[2]] + bytes(8) * d + s[sg[2]:]
    if kind == "set":
        lvl = bytes.fromhex("a180" "3080" "a780" "3080")  # Seq-entry set { Bioseq-set { seq-set { ... } } }
        if top[0][3] in (0xA0, 0xA1) and len(top) == 1:  # a Seq-entry
            return lvl * d + s + bytes(8) * d
        # The queries' Bioseq-set: a [7] seq-set whose SEQUENCE OF holds Seq-entries only.
        ss = next(nd for nd in walk(top) if nd[3] == 0xA7 and len(nd[4]) == 1 and nd[4][0][3] == 0x30
                  and nd[4][0][4] and all(t in (0xA0, 0xA1) for t in tags(nd[4][0])))
        lst = ss[4][0]
        a, e = lst[1], lst[2] - 2
        assert s[lst[0] + 1] == 0x80 and s[e:e + 2] == b"\0\0"
        return s[:a] + lvl * d + s[a:e] + bytes(8) * d + s[e:]
    if kind == "mix":
        # The first Bioseq: [0] id holding a SET OF Seq-id, then [1] descr / [2] inst.
        bs = next(nd for nd in walk(top) if nd[3] == 0x30 and nd[4] and nd[4][0][3] == 0xA0
                  and nd[4][0][4] and nd[4][0][4][0][3] == 0x31 and 0xA2 in tags(nd) and 0xA3 not in tags(nd))
        idset = bs[4][0][4][0]
        sid = s[idset[4][0][0]:idset[4][0][2]]
        h = bytes.fromhex
        interval = (h("a380" "3080" "a080" "020100" "0000" "a180" "020101" "0000" "a380") + sid
                    + h("0000" "0000" "0000"))  # Seq-loc int { from 0, to 1, id }
        loc = h("a780" "3080") * d + interval + bytes(4) * d
        feat = h("3080" "a180" "a880" "1a0178" "0000" "0000" "a680") + loc + h("0000" "0000")
        annot = h("a380" "3180" "3080" "a480" "a080" "3180") + feat + bytes(12)
        e = bs[2] - 2
        assert s[bs[0] + 1] == 0x80 and s[e:e + 2] == b"\0\0"
        return s[:e] + annot + s[e:]
    raise SystemExit(f"unknown kind {kind}")


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    seed, kind, depth = sys.argv[1], sys.argv[2], int(sys.argv[3])
    s = Path(seed).read_bytes()
    is_text = s[:1].isalpha()
    out = text_nest(s, kind, depth) if is_text else ber_nest(s, kind, depth)
    sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
