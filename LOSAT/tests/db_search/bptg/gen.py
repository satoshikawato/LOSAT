"""Inputs for the all-candidates probe (RG-D-44): three database sequences A, B, C whose
definition lines all hold A's Seq-ids (gi|7001|ref|XA_000001.1|), each in its own database
(makeblastdb refuses a duplicate Seq-id in one database), plus D (taxid 150, in C's database:
the same slot 150 = 99990 & 255 of that volume's 256-slot taxonomy cache) and E (psiblast's
hit before A beyond -max_target_seqs). Also (line RG series D, item pf-batch, 2026-11-30): B2
(gi 7008, its own letters, taxid 9606 in its own database pb2) whose second line holds A's ids, and the
queries h2 (C, D, A, B2, A) and h2ctl (C, D, A), each record one subject's letters.
usage: gen.py OUTDIR LAYOUT   (LAYOUT L1: gi A 7001 B 7002 C 7003; L2: B 7003 C 7002)"""
import os, sys
out, layout = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
def lcg(seed):
    x = seed
    while True:
        x = (x * 6364136223846793005 + 1442695040888963407) % (1 << 64)
        yield x >> 33
AA = "ACDEFGHIKLMNPQRSTVWY"
CODON = {"A":"GCT","C":"TGT","D":"GAT","E":"GAA","F":"TTT","G":"GGT","H":"CAT","I":"ATT","K":"AAA","L":"CTG",
         "M":"ATG","N":"AAT","P":"CCG","Q":"CAG","R":"CGT","S":"TCT","T":"ACC","V":"GTT","W":"TGG","Y":"TAT"}
def protein(seed, n):
    g = lcg(seed)
    return "M" + "".join(AA[next(g) % 20] for _ in range(n - 1))
def nuc(p):
    return "".join(CODON[a] for a in p)
def rec(defline, letters):
    return ">" + defline + "\n" + "\n".join(letters[i:i+60] for i in range(0, len(letters), 60)) + "\n"
P = {k: protein(s, 200) for k, s in zip("ABCDE", (101, 102, 103, 104, 105))}
gi = {"A": 7001, "B": 7002, "C": 7003, "D": 7004, "E": 7005}
if layout == "L2":
    gi["B"], gi["C"] = 7003, 7002
acc = {k: "X%s_000001.1" % k for k in "ABCDE"}
own = lambda k: "gi|%d|ref|%s|" % (gi[k], acc[k])
SOH = "\x01"
w = lambda name, text: open(os.path.join(out, name), "w").write(text)
w("pa.faa", rec(own("A") + " seq A", P["A"]) + rec(own("E") + " seq E", P["E"]))
w("pb.faa", rec(own("B") + " seq B" + SOH + own("A") + " seq B second line", P["B"]))
w("pc.faa", rec(own("C") + " seq C" + SOH + own("A") + " seq C second line", P["C"]) + rec(own("D") + " seq D", P["D"]))
w("pc_noD.faa", rec(own("C") + " seq C" + SOH + own("A") + " seq C second line", P["C"]))
w("pc.taxmap", "\n".join("%s %d" % (i, t) for i, t in [(acc["C"], 99990), (acc["A"], 99990), (acc["D"], 150)]) + "\n")
# Nucleotide queries (blastx): q1 hits B, A, C, D (the best first: Bbest, Abest, Cbest), q2 (a copy of A) hits A and, weakly, B, C, D and E.
def q1(first):
    order = [first] + [k for k in "BACD" if k != first]
    lens = [200, 150, 120, 100]
    return "".join(P[k][:n] for k, n in zip(order, lens))
for first in "BAC":
    w("q1%s.fna" % first, rec("q1_%sbest" % first, nuc(q1(first))) + rec("q2_A", nuc(P["A"])))
    w("q1%s.faa" % first, rec("q1_%sbest" % first, q1(first)) + rec("q2_A", P["A"]))
    # psiblast beyond -max_target_seqs 1: q2 hits E (best) and then A.
    w("q1%s_mts.faa" % first, rec("q1_%sbest" % first, q1(first)) + rec("q2_EA", P["E"] + P["A"][:150]))
# pf-batch: pb2 = B2 holding A's ids; with BATCH_SIZE=1 and -max_target_seqs 1 each query record is one batch whose
# best hit is the subject it copies. Nucleotide versions (`na`, `nb`, `nc`, `nc_noD`, `nb2`, `h2.fna`, `h2ctl.fna`)
# encode the same proteins via `nuc` for BLASTN, TBLASTN and TBLASTX.
P["B2"] = protein(108, 200)
w("pb2.faa", rec("gi|7008|ref|XI_000001.1| seq B2" + SOH + own("A") + " seq B2 second line", P["B2"]))
w("na.fna", rec(own("A") + " seq A", nuc(P["A"])) + rec(own("E") + " seq E", nuc(P["E"])))
w("nb.fna", rec(own("B") + " seq B" + SOH + own("A") + " seq B second line", nuc(P["B"])))
w("nc.fna", rec(own("C") + " seq C" + SOH + own("A") + " seq C second line", nuc(P["C"])) + rec(own("D") + " seq D", nuc(P["D"])))
w("nc_noD.fna", rec(own("C") + " seq C" + SOH + own("A") + " seq C second line", nuc(P["C"])))
w("nb2.fna", rec("gi|7008|ref|XI_000001.1| seq B2" + SOH + own("A") + " seq B2 second line", nuc(P["B2"])))
for name, keys in (("h2", ["C", "D", "A", "B2", "A"]), ("h2ctl", ["C", "D", "A"])):
    w(name + ".faa", "".join(rec("b%d_%s" % (i + 1, k), P[k]) for i, k in enumerate(keys)))
    w(name + ".fna", "".join(rec("b%d_%s" % (i + 1, k), nuc(P[k])) for i, k in enumerate(keys)))
