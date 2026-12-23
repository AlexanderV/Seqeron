"""NEO-TCR-001 oracle: Calis et al. 2013 class I immunogenicity score, produced by the ORIGINAL IEDB tool.

What it computes
    S(L) = sum over non-masked positions p of  E[aa(L,p)] * I[p]       (Calis 2013, PLoS Comput Biol 9:e1003266,
    Supplemental Table S1; formula (1))  for default masking (P1, P2, C-terminus), a custom mask (--custom_mask) and
    the 45 allele-specific masks of the IEDB tool (--allele).  Also records the tool's error behaviour.

Source (opened 2026-12-23)
    IEDB "Class I Immunogenicity tool" version 3.0, https://downloads.iedb.org/tools/immunogenicity/3.0/
    IEDB_Immunogenicity-3.0.tar.gz, MD5 e5dfaba68427344449d6d0e43310f0f7 (verified against the MD5SUM published beside it).
    The script downloads the tarball, verifies the MD5, unpacks it into a private temp directory and RUNS the unmodified
    `predict_immunogenicity.py` as a subprocess (python3 -I, cwd = another temp dir), one call per (mode, peptide set).
    A second, self-contained transcription of formula (1) + the paper tables (PAPER_E / PAPER_I below, read from the
    published Supplemental Table S1 image and equal to the tool's constants) is evaluated and must agree with the tool
    to 1e-5 on every row (the tool rounds to 5 decimals), otherwise the script aborts.

Independent of the C# code.  Nothing from src/ is read.  Peptides are synthetic (seeded random.Random(31)) plus the
published examples (SLFNTVATL -> 0.164 in Supplemental Table S1; the tool's example/test.txt).

usage
    python3 neo_tcr_oracle.py OUTPUT.jsonl            # then gzip -n -9 OUTPUT.jsonl ; keep only the .gz
    python3 neo_tcr_oracle.py --tool-dir DIR OUT      # use an already unpacked tool (DIR contains immunogenicity/)
Reference run: python 3.11, IEDB_Immunogenicity-3.0; output tests/Seqeron/Seqeron.Genomics.Tests/TestData/
IedbImmunogenicity/calis_class_i_v3_0.jsonl.gz
"""
import hashlib
import json
import os
import random
import subprocess
import sys
import tarfile
import tempfile
import urllib.request

URL = "https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz"
MD5 = "e5dfaba68427344449d6d0e43310f0f7"
AA = "ACDEFGHIKLMNPQRSTVWY"

# Calis 2013 Supplemental Table S1 (left table: log enrichment score E; right table: position importance I, P1/P2/P9 = NA)
PAPER_E = dict(A=0.127, C=-0.175, D=0.072, E=0.325, F=0.380, G=0.110, H=0.105, I=0.432, K=-0.700, L=-0.036,
               M=-0.570, N=-0.021, P=-0.036, Q=-0.376, R=0.168, S=-0.537, T=0.126, V=0.134, W=0.719, Y=-0.012)
PAPER_I = [0.0, 0.0, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18, 0.0]  # NA positions = 0 (masked in every default case)

ALLELE_MASKS = {  # printed by `predict_immunogenicity.py --allele_list`; masks read from the tool source
    "H-2-Db": "2,5,9", "H-2-Dd": "2,3,5", "H-2-Kb": "2,3,9", "H-2-Kd": "2,5,9", "H-2-Kk": "2,8,9", "H-2-Ld": "2,5,9",
    "HLA-A0101": "2,3,9", "HLA-A0201": "1,2,9", "HLA-A0202": "1,2,9", "HLA-A0203": "1,2,9", "HLA-A0206": "1,2,9",
    "HLA-A0211": "1,2,9", "HLA-A0301": "1,2,9", "HLA-A1101": "1,2,9", "HLA-A2301": "2,7,9", "HLA-A2402": "2,7,9",
    "HLA-A2601": "1,2,9", "HLA-A2902": "2,7,9", "HLA-A3001": "1,3,9", "HLA-A3002": "2,7,9", "HLA-A3101": "1,2,9",
    "HLA-A3201": "1,2,9", "HLA-A3301": "1,2,9", "HLA-A6801": "1,2,9", "HLA-A6802": "1,2,9", "HLA-A6901": "1,2,9",
    "HLA-B0702": "1,2,9", "HLA-B0801": "2,5,9", "HLA-B1501": "1,2,9", "HLA-B1502": "1,2,9", "HLA-B1801": "1,2,9",
    "HLA-B2705": "2,3,9", "HLA-B3501": "1,2,9", "HLA-B3901": "1,2,9", "HLA-B4001": "1,2,9", "HLA-B4002": "1,2,9",
    "HLA-B4402": "2,3,9", "HLA-B4403": "2,3,9", "HLA-B4501": "1,2,9", "HLA-B4601": "1,2,9", "HLA-B5101": "1,2,9",
    "HLA-B5301": "1,2,9", "HLA-B5401": "1,2,9", "HLA-B5701": "1,2,9", "HLA-B5801": "1,2,9",
}


def paper_score(peptide, masked_1based=None):
    """Formula (1) with the length rule of the IEDB tool (weights: first 5, (L-9) x 0.30, last 4 of the 9-vector)."""
    n = len(peptide)
    w = PAPER_I if n <= 9 else PAPER_I[:5] + [0.30] * (n - 9) + PAPER_I[5:]
    masked = {0, 1, n - 1} if masked_1based is None else {m - 1 for m in masked_1based}
    return sum(w[i] * PAPER_E[a] for i, a in enumerate(peptide) if i not in masked)


def fetch_tool(workdir):
    tgz = os.path.join(workdir, "tool.tar.gz")
    req = urllib.request.Request(URL, headers={"User-Agent": "Seqeron-review/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r, open(tgz, "wb") as f:
        f.write(r.read())
    if hashlib.md5(open(tgz, "rb").read()).hexdigest() != MD5:
        sys.exit("MD5 mismatch for the IEDB tool tarball")
    dest = os.path.join(workdir, "tool")
    os.mkdir(dest)
    with tarfile.open(tgz) as t:
        t.extractall(dest, filter="data")
    return dest


def run_tool(tool_dir, peptides, args, workdir):
    """Runs the original tool on a peptide file; returns (returncode, stdout, parsed {peptide: score}, masked line)."""
    inp = os.path.join(workdir, "input.txt")
    with open(inp, "w") as f:
        f.write("\n".join(peptides) + "\n")
    script = os.path.join(tool_dir, "immunogenicity", "predict_immunogenicity.py")
    p = subprocess.run([sys.executable, "-I", script] + args + [inp], cwd=workdir, capture_output=True, text=True)
    scores, masked = {}, None
    for line in p.stdout.splitlines():
        if line.startswith("masked variables:"):
            masked = line.split(":", 1)[1].strip()
            continue
        parts = line.split(",")
        if len(parts) == 3 and parts[0] != "peptide":
            scores[parts[0]] = float(parts[2])
    return p.returncode, p.stdout, scores, masked


def rand_peptides(rng, n, length):
    return ["".join(rng.choice(AA) for _ in range(length)) for _ in range(n)]


def main():
    argv = sys.argv[1:]
    tool_dir = None
    if argv[:1] == ["--tool-dir"]:
        tool_dir, argv = os.path.abspath(argv[1]), argv[2:]
    out = argv[0]
    rng = random.Random(31)
    rows = []
    with tempfile.TemporaryDirectory() as td:
        if tool_dir is None:
            tool_dir = fetch_tool(td)
        run_dir = os.path.join(td, "run")
        os.mkdir(run_dir)

        def record(mode, args, peps, mask_list, allele=None, custom=None):
            rc, so, scores, masked = run_tool(tool_dir, peps, args, run_dir)
            assert rc == 0, (args, so)
            for pep in peps:
                exp = paper_score(pep.upper(), mask_list)
                assert abs(exp - scores[pep.upper()]) < 6e-6, (pep, exp, scores[pep.upper()])
                rows.append({"kind": "score", "mode": mode, "allele": allele, "custom_mask": custom,
                             "peptide": pep, "length": len(pep), "score": scores[pep.upper()],
                             "masked_variables": masked})

        # published examples
        record("default", [], ["SLFNTVATL", "FIAGLIAIV", "LITGRLQSL", "RLNEVAKNL", "KAVYNFATC", "FQPQNGQFI"], None)
        record("allele", ["--allele=HLA-A0201"], ["SLFNTVATL"], [1, 2, 9], allele="HLA-A0201")
        # default masking, lengths 8..15 (tool accepts any length)
        for L in range(8, 16):
            record("default", [], rand_peptides(rng, 25, L), None)
        # custom masks (tool: replaces the default mask entirely; max index must be <= peptide length)
        for mask in ["2,3,9", "1,2,9", "3", "1,2,3,4,5,6,7,8,9", "2,5,9", "4,5,6"]:
            ml = [int(x) for x in mask.split(",")]
            for L in (9, 10, 12, 14):
                record("custom_mask", ["--custom_mask=" + mask], rand_peptides(rng, 8, L), ml, custom=mask)
        # allele-specific masks: all 45 alleles, lengths 9 and 11
        for allele, mask in ALLELE_MASKS.items():
            ml = [int(x) for x in mask.split(",")]
            for L in (9, 11):
                record("allele", ["--allele=" + allele], rand_peptides(rng, 4, L), ml, allele=allele)
        # lower case input is accepted and scored as upper case
        rc, so, scores, masked = run_tool(tool_dir, ["slfntvatl"], [], run_dir)
        assert rc == 0 and abs(scores["SLFNTVATL"] - paper_score("SLFNTVATL")) < 6e-6
        rows.append({"kind": "score", "mode": "default", "allele": None, "custom_mask": None, "peptide": "slfntvatl",
                     "length": 9, "score": scores["SLFNTVATL"], "masked_variables": masked})
        # error behaviour of the tool (exit code 1 + message)
        for name, peps, args in [("invalid_character", ["SLFNTVXTL"], []), ("invalid_character_B", ["SLFNTVBTL"], []),
                                 ("custom_mask_longer_than_peptide", ["SLFNTVAT"], ["--custom_mask=2,3,9"]),
                                 ("unknown_allele", ["SLFNTVATL"], ["--allele=HLA-A9999"])]:
            rc, so, _, _ = run_tool(tool_dir, peps, args, run_dir)
            rows.append({"kind": "error", "case": name, "peptide": peps[0], "args": args, "returncode": rc,
                         "stdout": so.strip()})
    with open(out, "w") as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")
    print("wrote", len(rows), "rows to", out)


if __name__ == "__main__":
    main()
