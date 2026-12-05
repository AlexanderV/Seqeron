#!/usr/bin/env python3
"""ASSEMBLY-COMPARE-001 (R4-WP11a, A21-39) oracle: `prepro`, the first stage of MUMmer 4 `promer`.

Independent Python transcription (read as text from raw.githubusercontent.com, nothing built or run) of
  src/tigr/prepro.cc   main(): six-frame translation, bookend masking (-m), reference / query output layout
  src/tigr/translate.cc  Translate_DNA(): frames 1-3 forward from offset frame-1, frames 4-6 reverse complement from the end
  include/mummer/translate.hh  transdna[] (letter -> IUPAC index, BAD -> N), compdna[], universal[] (4096-entry codon table)
  src/tigr/tigrinc.cc  Read_String(): lower-cases, every non-letter other than '*' becomes 'x'
The 4096-entry `universal` table below is the text of translate.hh; its 64 unambiguous codons equal Biopython's standard genetic code
(checked by `python3 promer_prepro_oracle.py selfcheck`).
Usage: python3 promer_prepro_oracle.py gen <seed> <n> <out.jsonl>
"""
import json, random, sys

UNIVERSAL = (
    "KNKNXKXXNXXXXXXXTTTTTTTTTTTTTTTXRSRSXRXXSXXXXXXXIIMIIXIXIXXIXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "QHQHXQXXHXXXXXXXPPPPPPPPPPPPPPPXRRRRRRRRRRRRRRRXLLLLLLLLLLLLLLLX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "EDEDXEXXDXXXXXXXAAAAAAAAAAAAAAAXGGGGGGGGGGGGGGGXVVVVVVVVVVVVVVVX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "*Y*YX*XXYXXXXXXXSSSSSSSSSSSSSSSX*CWCXXXXCXXXXXXXLFLFXLXXFXXXXXXX"
    "XXXXXXXXXXXXXXXX*XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXRXRXXRXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XBXBXXXXBXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "ZXZXXZXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXLXLXXLXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
    "XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX"
)

SYM = {c: i for i, c in enumerate("acgtmrwsykvhdbn")}   # index of the IUPAC letter in transdna[]; 'u' -> t, 'x' -> n
COMP = [3, 2, 1, 0, 9, 8, 6, 7, 5, 4, 13, 12, 11, 10, 14, 15]  # compdna[]


def trans_idx(ch):
    ch = ch.lower()
    if ch == 'u':
        return 3
    if ch == 'x':
        return 14
    if ch in SYM:
        return SYM[ch]
    return 14          # BAD_PEP_CHAR is forced to N by Translate_DNA


def translate(seq, frame):
    """seq: lower-case sequence as Read_String delivers it; returns the amino-acid string (Translate_DNA)."""
    n = len(seq)
    out = []
    if 1 <= frame <= 3:
        p = frame - 1                                  # 0-based
        while p + 2 <= n - 1:
            idx = (trans_idx(seq[p]) << 8) + (trans_idx(seq[p + 1]) << 4) + trans_idx(seq[p + 2])
            out.append(UNIVERSAL[idx])
            p += 3
    else:
        f = frame - 3
        p = n - f                                      # 0-based index of 1-based position n - f + 1
        while p >= 2:                                  # 1-based ptr >= 3
            a = COMP[trans_idx(seq[p])]
            b = COMP[trans_idx(seq[p - 1])]
            c = COMP[trans_idx(seq[p - 2])]
            out.append(UNIVERSAL[(a << 8) + (b << 4) + c])
            p -= 3
    return ''.join(out)


def read_string(raw):
    return ''.join(ch.lower() if (ch.isalpha() and ch.isascii()) or ch == '*' else 'x' for ch in raw if ch not in ' \t\n\v\f\r')


def mask_frame(aa, mask_char, mask_len):
    t = ['\0'] + list(aa) + [mask_char]               # 1-based, terminator mask char appended
    lent = len(t) - 1
    last = 0
    for i in range(1, lent + 1):
        if mask_char != 'X' and t[i] == 'X':
            t[i] = mask_char
        elif t[i] == '*':
            t[i] = 'J'
            if i - last - 1 <= mask_len:
                for k in range(last + 1, i):
                    t[k] = mask_char
            last = i
    if lent - last - 1 <= mask_len:
        for k in range(last + 1, lent + 1):
            t[k] = mask_char
    return ''.join(t[1:])


def prepro(records, is_reference, mask_len, filename):
    mask_char = 'X' if is_reference else 'O'
    out = []
    ct = 0
    if is_reference:
        out.append(">allcontigs %s\n" % filename)
    for rid, raw in records:
        seq = read_string(raw)
        for frame in range(1, 7):
            if not is_reference:
                out.append(">%s.%d\n" % (rid, frame))
            fr = mask_frame(translate(seq, frame), mask_char, mask_len)
            for ch in fr:
                out.append(ch)
                ct += 1
                if ct == 60:
                    ct = 0
                    out.append("\n")
            if not is_reference:
                if ct != 0:
                    out.append("\n")
                ct = 0
    if ct != 0:
        out.append("\n")
    return ''.join(out)


def selfcheck():
    from Bio.Data import CodonTable
    std = CodonTable.unambiguous_dna_by_id[1]
    code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    bad = 0
    for c, aa in std.forward_table.items():
        bad += UNIVERSAL[code[c[0]] * 256 + code[c[1]] * 16 + code[c[2]]] != aa
    for c in std.stop_codons:
        bad += UNIVERSAL[code[c[0]] * 256 + code[c[1]] * 16 + code[c[2]]] != '*'
    print("universal[] mismatches against Biopython standard table:", bad)
    from Bio.Seq import Seq
    rng = random.Random(1)
    for _ in range(200):
        s = ''.join(rng.choice('acgt') for _ in range(rng.randint(3, 40)))
        for f in (1, 2, 3):
            tr = str(Seq(s[f - 1:len(s) - ((len(s) - f + 1) % 3)]).translate())
            assert translate(s, f) == tr, (s, f)
        rc = str(Seq(s).reverse_complement()).lower()
        for f in (4, 5, 6):
            tr = str(Seq(rc[f - 4:len(rc) - ((len(rc) - f + 4) % 3)]).translate())
            assert translate(s, f) == tr, (s, f, translate(s, f), tr)
    print("translate(): frames 1-6 equal Biopython on 200 random sequences")


def gen(seed, n, out):
    rng = random.Random(seed)
    alphabets = ['acgt', 'ACGT', 'acgtn', 'ACGTNRYKM', 'acgtu', 'acgt*x', 'acgtefl0 -', 'tgatagtaa', 'aaaaaaaatga']
    with open(out, 'w') as fo:
        for i in range(n):
            recs = []
            for r in range(rng.randint(1, 3)):
                alpha = rng.choice(alphabets)
                ln = rng.choice([0, 1, 2, 3, 4, 5, 7, 20, 31, 64, 90, 150, 301])
                s = ''.join(rng.choice(alpha) for _ in range(ln))
                if rng.random() < .3:
                    s = s.replace('c', 'TAA')[:ln + 6]
                if rng.random() < .3 and ln > 20:
                    k = rng.randrange(ln - 12)
                    s = s[:k] + 'taatgatag' + s[k + 9:]
                recs.append(("seq%d" % r, s))
            is_ref = rng.random() < .5
            ml = rng.choice([0, 3, 5, 8, 10, 40])
            fo.write(json.dumps(dict(records=recs, reference=is_ref, maskLength=ml, fileName="ref%d.fa" % i,
                                     text=prepro(recs, is_ref, ml, "ref%d.fa" % i))) + "\n")


if __name__ == '__main__':
    if sys.argv[1] == 'selfcheck':
        selfcheck()
    else:
        gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
