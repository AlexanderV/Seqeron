#!/usr/bin/env python3
"""Oracle for the ps_scan options -b, -a, -f and the FTREP post-processing (synthetic data only, no PROSITE content).

Usage: prosite_postprocessing_options_oracle.py ps_scan.pl OUTPUT_DIR
  ps_scan.pl 1.93: https://ftp.expasy.org/databases/prosite/ps_scan/ps_scan.pl (opened through the mirror
  bio.nic.funet.fi/pub/mirrors/ftp.expasy.org); pfscan (pftools 2.3) must be on PATH.
  OUTPUT_DIR: tests/Seqeron/Seqeron.Genomics.Tests/TestData/Prosite
Writes prosite_options_synthetic.dat, prosite_options_evaluator.dat, prosite_options_sequences.fa and
prosite_options_ps_scan_oracle.tsv: options <tab> sequence <tab> accession <tab> start <tab> end <tab> level <tab>
LevelTag <tab> normalized score.

-f is run with the two expressions of addPPLinkedMotifs2FetchStruct corrected (\\s+ for one blank): as released they
match no prosite.dat line, so -f follows no link. The unpatched run is checked to equal -p.
"""
import os
import random
import re
import subprocess
import sys
import tempfile

AA = "ACDEFGHIKLMNPQRSTVWY"
rnd = random.Random(20261224)
entries, evaluators, consensus = [], [], {}


def scores(symbol, low=50, high=90):
    return ",".join(str(rnd.randint(low, high) if a == symbol else rnd.randint(-40, 5)) for a in AA)


def profile(accession, name, word, text0, text1, pp=(), target=entries, high=40, low=26):
    n = len(word)
    lines = [f"ID   {name}; MATRIX.", f"AC   {accession};", f"DE   Synthetic profile {name}.",
             f"MA   /GENERAL_SPEC: ALPHABET='{AA}'; LENGTH={n};",
             f"MA   /DISJOINT: DEFINITION=PROTECT; N1=2; N2={n - 1};",
             "MA   /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=1.2345; R2=0.0150000; TEXT='-LogE';",
             f"MA   /CUT_OFF: LEVEL=0; SCORE={high * n}; N_SCORE={1.2345 + 0.015 * high * n:.1f}; MODE=1; TEXT='{text0}';",
             f"MA   /CUT_OFF: LEVEL=-1; SCORE={low * n}; N_SCORE={1.2345 + 0.015 * low * n:.1f}; MODE=1; TEXT='{text1}';",
             "MA   /DEFAULT: M0=-10; D=-30; I=-30; B1=-300; E1=-300; MI=-80; MD=-80; IM=-80; DM=-80;",
             "MA   /I: B1=0; BI=-80; BD=-80;"]
    lines += [f"MA   /M: SY='{symbol}'; M={scores(symbol)};" for symbol in word]
    lines += ["MA   /I: E1=0; IE=-80; DE=-80;"] + [f"PP   {rule}" for rule in pp] + ["//"]
    target.append("\n".join(lines))


def word(accession, length):
    consensus[accession] = "".join(rnd.choice(AA) for _ in range(length))
    return consensus[accession]


# FTREP: (maxScore | cutOff | size | gapFactor [| filter]); maxScore is about the best raw score
FTREP = {
    "SYN00031": "(800|0.5|11|3)",
    "SYN00032": "(800|4|11|2)",
    "SYN00033": "(800|0.5|11|3|8.5)",
    "SYN00034": "(400|0|7|1.2)",
}
for accession, parameters in FTREP.items():
    length = int(parameters.split("|")[2])
    profile(accession, "SYN_FTREP_" + accession[-2:], word(accession, length), "!", "?", pp=[f"/FTREP: {accession}{parameters};"])
# -a: a general profile with '!' / '?' cut-offs
profile("SYN00041", "SYN_GENERAL", word("SYN00041", 11), "!", "?")
# order of the inter-entry rules (from the last entry to the first) and the links that -f follows
profile("SYN00051", "SYN_CHAIN_LOW", word("SYN00051", 11), "!", "?", pp=["/PROMOTED_BY: SYN00052;"])
profile("SYN00052", "SYN_CHAIN_MID", word("SYN00052", 11), "!", "?", pp=["/PROMOTED_BY: SYN00053;"])
profile("SYN00053", "SYN_CHAIN_TOP", word("SYN00053", 11), "!", "?")
profile("SYN00054", "SYN_BACK_TOP", word("SYN00054", 11), "!", "?")
profile("SYN00055", "SYN_BACK_MID", word("SYN00055", 11), "!", "?", pp=["/PROMOTED_BY: SYN00054;"])
profile("SYN00056", "SYN_BACK_LOW", word("SYN00056", 11), "!", "?", pp=["/PROMOTED_BY: SYN00055;"])
# -b: patterns PS9000n (invented numbers) with mini-profiles MP9000n
PATTERNS = [("PS90001", "W-x(2)-[HK]-C", ""), ("PS90002", "M-[DE]-x-W", ""), ("PS90003", "N-{P}-[ST]", "CC   /SKIP-FLAG=TRUE;\n"),
            ("PS90004", "G-K-[ST]", "")]
for accession, pattern, flag in PATTERNS:
    entries.append(f"ID   SYN_PATTERN_{accession[-1]}; PATTERN.\nAC   {accession};\nDE   Synthetic pattern.\nPA   {pattern}.\n{flag}//")
MINI = {"MP90001": "AGWDEHCKLM", "MP90002": "RSMDAWPQRS", "MP90003": "TTNASGGHHK"}
for accession, text in MINI.items():
    consensus[accession] = text
    profile(accession, "SYN_MINI_" + accession[-1], text, "!", "?", target=evaluators)


def spacer(low=3, high=14):
    return "".join(rnd.choice(AA) for _ in range(rnd.randint(low, high)))


def damage(text, substitutions):
    letters = list(text)
    for i in rnd.sample(range(len(letters)), substitutions):
        letters[i] = rnd.choice(AA)
    return "".join(letters)


sequences = []
for accession in list(FTREP) + ["SYN00041"]:
    c = consensus[accession]
    n = len(c)
    for k in range(10):
        parts = []
        for _ in range(rnd.randint(1, 6)):
            parts.append(damage(c, rnd.choice([0, n // 4, n // 4, n // 3, n // 3, n // 2])))
            parts.append(spacer(0, rnd.choice([1, 3, 8, 40])))
        sequences.append((f"{accession}_{k}", spacer() + "".join(parts)))
for k in range(8):
    for name, order in (("chain", (51, 52, 53)), ("back", (56, 55, 54))):
        first = damage(consensus[f"SYN000{order[0]}"], 4)
        second = damage(consensus[f"SYN000{order[1]}"], 4 if k % 4 else 0)
        third = damage(consensus[f"SYN000{order[2]}"], 0 if k % 3 else 4)
        sequences.append((f"{name}_{k}", spacer() + first + spacer() + second + spacer() + third + spacer()))
sequences += [
    ("covered", "MKAGWDEHCKLMPPPRSMDAWPQRSPPPTTNASGGHHKPPPGKS"),
    ("uncovered", "PPPPWAAHCPPPPMDAWPPPPNASPPPPPGKTPPPP"),
    ("partial", "AGWDEHCKLM" + spacer() + "WDEHC" + spacer() + "DEHCKLMWAAKC" + spacer() + "SMDAWPQ" + spacer()),
    ("mixed", "WAAHCAGWDEHCKLMWAAHCAGWDEHCKLM"),
]

scan, out = sys.argv[1:3]
dat = os.path.join(out, "prosite_options_synthetic.dat")
evaluator = os.path.join(out, "prosite_options_evaluator.dat")
fasta = os.path.join(out, "prosite_options_sequences.fa")
header = "CC   Synthetic test data of tools/review/oracles/B14/prosite_postprocessing_options_oracle.py; not PROSITE entries.\n//\n"
for path, content in ((dat, entries), (evaluator, evaluators)):
    with open(path, "w") as handle:
        handle.write(header + "\n".join(content) + "\n")
with open(fasta, "w") as handle:
    for name, sequence in sequences:
        handle.write(f">{name}\n" + "".join(sequence[i:i + 60] + "\n" for i in range(0, len(sequence), 60)))

OPTIONS = ["-m", "-m -l -1", "-m -l -2", "-m --nopp -l -1", "-m -a", "-m -a -l -1", "-m -f SYN00051", "-m -f SYN00052 -l -1",
           "-m -f SYN00056", "-m -f SYN00053 -p SYN00041", "-r -b", "-r -b -l -1", "-r -b -l 1", "-r -b -s"]


def run(script, options, work):
    command = ["perl", script, "-o", "gff", "-d", os.path.abspath(dat)]
    for option in options.split():
        command.append(option)
        if option == "-b":
            command.append(os.path.abspath(evaluator))
    # -m / -r are refused together with -p or -f when the file holds the other kind of entry
    if "-f" in command or "-p" in command:
        command.remove("-m")
    result = subprocess.run(command + [os.path.abspath(fasta)], check=True, capture_output=True, text=True,
                            cwd=work, env=dict(os.environ, TMPDIR=work))
    hits = []
    for line in result.stdout.splitlines():
        fields = line.split("\t")
        attributes = fields[8] if len(fields) > 8 else ""
        level = re.search(r"(?:^|; )Level (-?\d+)", attributes)
        tag = re.search(r'LevelTag "([^"]*)"', attributes)
        score = "" if fields[5] == "." else "%.3f" % float(fields[5])
        hits.append((fields[0], fields[2], fields[3], fields[4], level.group(1) if level else "",
                     tag.group(1) if tag else "", score))
    return hits


with tempfile.TemporaryDirectory() as work:
    fixed = os.path.join(work, "ps_scan_f.pl")
    source = open(scan).read()
    patched = source.replace(r"m/^AC (\w+);/", r"m/^AC\s+(\w+);/").replace(r"/^PP \/?\w+:", r"/^PP\s+\/?\w+:")
    assert patched != source
    open(fixed, "w").write(patched)
    assert run(scan, "-m -f SYN00051", work) == run(scan, "-m -p SYN00051", work)
    with open(os.path.join(out, "prosite_options_ps_scan_oracle.tsv"), "w") as handle:
        for options in OPTIONS:
            for hit in run(fixed, options, work):
                handle.write("\t".join((options,) + hit) + "\n")
