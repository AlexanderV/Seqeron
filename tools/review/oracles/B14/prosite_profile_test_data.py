#!/usr/bin/env python3
"""Writes the synthetic profile entries and sequences of the PROSITE generalized-profile tests (no PROSITE content).

Usage: prosite_profile_test_data.py OUTPUT_DIR   (tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prosite)
  prosite_profile_synthetic.dat   profiles that together use every part of the profile syntax
  prosite_profile_sequences.fa    sequences with intact, mutated, gapped and repeated copies of their consensus
"""
import os
import random
import sys

AA = "ACDEFGHIKLMNPQRSTVWY"
rnd = random.Random(20261223)
entries, consensus = [], {}


def match(symbol, extra=""):
    scores = [rnd.randint(50, 90) if a == symbol else rnd.randint(-40, 5) for a in AA]
    return f"MA   /M: SY='{symbol}'; M={','.join(map(str, scores))};{extra}"


def entry(number, name, text0, text1, blocks, length, general="", disjoint=None, default=None, first=None, last=None,
          normalization=None, pp=(), extra_match=lambda i: "", level1=True, begins_with=""):
    accession = f"SYN{number:05d}"
    word = begins_with + "".join(rnd.choice(AA) for _ in range(length - len(begins_with)))
    consensus[accession] = word
    lines = [f"ID   {name}; MATRIX.", f"AC   {accession};", f"DE   Synthetic profile {name}.",
             f"MA   /GENERAL_SPEC: ALPHABET='{AA}'; LENGTH={length};{general}",
             f"MA   /DISJOINT: {disjoint or f'DEFINITION=PROTECT; N1=2; N2={length - 1};'}"]
    lines += normalization or ["MA   /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=1.2345; R2=0.0150000; TEXT='-LogE';"]
    low, high = 26 * length, 40 * length
    lines.append(f"MA   /CUT_OFF: LEVEL=0; SCORE={high}; N_SCORE={1.2345 + 0.015 * high:.1f}; MODE=1; TEXT='{text0}';")
    if level1:
        lines.append(f"MA   /CUT_OFF: LEVEL=-1; SCORE={low}; N_SCORE={1.2345 + 0.015 * low:.1f}; MODE=1; TEXT='{text1}';")
    lines.append(f"MA   /DEFAULT: {default or 'M0=-10; D=-30; I=-30; B1=-300; E1=-300; MI=-80; MD=-80; IM=-80; DM=-80;'}")
    if first:
        lines.append(f"MA   /I: {first}")
    for i, symbol in enumerate(word):
        if i in blocks:
            lines.append(f"MA   {blocks[i]}")
        lines.append(match(symbol, extra_match(i)))
    if last:
        lines.append(f"MA   /I: {last}")
    lines += [f"PP   {rule}" for rule in pp] + ["//"]
    entries.append("\n".join(lines))


ENDS = dict(first="B1=0; BI=-80; BD=-80;", last="E1=0; IE=-80; DE=-80;")
GAP = {5: "/I: I=-5; MI=0; MD=-12; IM=0; DM=-12;", 6: "/I: I=-5; DM=-12;"}

entry(11, "SYN_DOMAIN", "!", "?", GAP, 14, **ENDS)
entry(12, "SYN_GLOBAL", "!", "?", {4: "/I: MI=-40; I=-4,-9,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,*; I0=-7; IM=-3; MD=-40; DM=-9;"},
      12, default="B0=*; B1=*; E0=*; E1=*; D=-30; I=-30;", first="B0=0; B1=0;", last="E0=0; E1=0;")
entry(13, "SYN_LOCAL", "!", "?", {}, 16, default="M0=-15; D=-20; I=-20; MI=-60; MD=-60; IM=0; DM=0;")
entry(14, "SYN_NTERM", "!", "?", GAP, 10, first="B0=0; B1=*;", last="E1=0;")
entry(15, "SYN_UNIQUE", "!", "?", GAP, 11, disjoint="DEFINITION=UNIQUE;", **ENDS)
entry(16, "SYN_CIRCULAR", "!", "?", {0: "/I: B1=0; E1=0; MI=-10; IM=-10; I=-10;", 7: "/I: I=-8; MI=-10; MD=-20; IM=-10; DM=-20;"},
      15, general=" TOPOLOGY=CIRCULAR;", disjoint="DEFINITION=PROTECT; N1=3; N2=13;",
      default="D=-20; I=-20; B1=-100; E1=-100; MI=-105; MD=-105; IM=-105; DM=-105; M0=-10;")
entry(17, "SYN_MODES", "!", "?", GAP, 10, normalization=[
    "MA   /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=1.2345; R2=0.0150000; TEXT='NScore';",
    "MA   /NORMALIZATION: MODE=-1; FUNCTION=LINEAR; R1=551.3; R2=3.37; PRIORITY=1; TEXT='Heuristic 5.0%';"], **ENDS)
entry(18, "SYN_SHORT_PROTECTED", "!", "?", {}, 12, disjoint="DEFINITION=PROTECT;N1=5;N2=8;", level1=False, **ENDS)
entry(19, "SYN_DELETIONS", "!", "?", {}, 13, extra_match=lambda i: " D=-6; M0=0;" if i in (4, 5, 6) else "",
      default="M0=-10; D=-30; I=-30; MI=-80; MD=-25; IM=-80; DM=-25; ID=-90; DI=-90; B1=-300; E1=-300;", **ENDS)
# repeat rules and PP lines of ps_scan
entry(21, "SYN_REPEAT_R", "R", "R?", {}, 11, **ENDS)
entry(22, "SYN_REPEAT_RR", "R", "RR", {}, 11, **ENDS)
entry(23, "SYN_PROMOTED", "!", "?", {}, 11, pp=["/PROMOTED_BY: SYN00011;"], **ENDS)
entry(24, "SYN_DEMOTED", "!", "?", {}, 11, pp=["/DEMOTED_BY: SYN00011;"], **ENDS)
entry(25, "SYN_COMPETITOR_A", "!", "?", {}, 11, begins_with=consensus["SYN00011"][-6:], pp=["/COMPETES_HIT_WITH: SYN00026(2); SYN00011;"], **ENDS)
entry(26, "SYN_COMPETITOR_B", "!", "?", {}, 11, begins_with=consensus["SYN00025"][-7:], pp=["/COMPETES_HIT_WITH: SYN00025(2);"], **ENDS)
entry(27, "SYN_COMPETITOR_C", "!", "?", {}, 11, pp=["/COMPETES_SEQ_WITH: SYN00028;"], **ENDS)
entry(28, "SYN_COMPETITOR_D", "!", "?", {}, 11, pp=["/COMPETES_SEQ_WITH: SYN00027;"], **ENDS)


def spacer(low=3, high=14):
    return "".join(rnd.choice(AA) for _ in range(rnd.randint(low, high)))


def damage(word, substitutions, insertion=0, deletion=0):
    letters = list(word)
    for i in rnd.sample(range(len(letters)), substitutions):
        letters[i] = rnd.choice(AA)
    middle = 5
    if deletion:
        del letters[middle:middle + deletion]
    if insertion:
        letters[middle:middle] = spacer(insertion, insertion)
    return "".join(letters)


sequences = []
for accession, word in consensus.items():
    n = len(word)
    sequences.append((accession + "_a", spacer() + word + spacer() + damage(word, n // 4) + damage(word, n // 3) + spacer()))
    sequences.append((accession + "_b", damage(word, n // 4, insertion=3) + spacer() + damage(word, 1, deletion=2) + spacer()
                      + word[: 2 * n // 3] + spacer() + word[n // 3:]))
    sequences.append((accession + "_c", spacer() + damage(word, n // 3) + spacer() + damage(word, n // 3) + spacer(0, 2) + damage(word, n // 3)))
c = consensus
sequences += [
    ("ambiguous", "MK" + c["SYN00011"][:3] + "X" + c["SYN00011"][4:9] + "B" + c["SYN00011"][10:] + "ZZXUOJ" + c["SYN00019"].lower() + "X"),
    ("promoted", c["SYN00011"] + spacer() + damage(c["SYN00023"], 4) + spacer() + c["SYN00024"] + spacer()),
    ("not_promoted", c["SYN00018"] + spacer() + damage(c["SYN00023"], 4) + spacer() + c["SYN00024"] + spacer()),
    ("weak_repeats", "".join(damage(c[a], 4) + spacer() for a in ("SYN00021", "SYN00022") for _ in range(4))),
    ("competing", c["SYN00025"] + c["SYN00026"][7:] + spacer() + c["SYN00025"][4:7] + c["SYN00026"]),
    ("competing_chain", c["SYN00011"] + c["SYN00025"][6:] + spacer() + damage(c["SYN00025"], 3) + c["SYN00026"][7:]),
    ("competing_sequences", damage(c["SYN00027"], 2) + spacer() + c["SYN00028"] + spacer() + damage(c["SYN00027"], 1)),
    ("tie", c["SYN00011"][:5] + c["SYN00011"][5] * 4 + c["SYN00011"][5:]),
    ("single", "W"),
    ("only_weak_repeats", "".join(damage(c["SYN00022"], 5) + spacer() for _ in range(5))),
]

out = sys.argv[1]
with open(os.path.join(out, "prosite_profile_synthetic.dat"), "w") as handle:
    handle.write("CC   Synthetic profile entries for tests, written by tools/review/oracles/B14/prosite_profile_test_data.py.\n"
                 "CC   They are not PROSITE entries.\n//\n" + "\n".join(entries) + "\n")
with open(os.path.join(out, "prosite_profile_sequences.fa"), "w") as handle:
    for name, sequence in sequences:
        handle.write(f">{name}\n" + "".join(sequence[i:i + 60] + "\n" for i in range(0, len(sequence), 60)))
