#!/usr/bin/env python3
"""MRNA-CODON-STRUCT-001 oracle (independent of the C# code).

Reference for the joint codon / secondary-structure design of Zhang et al. 2023 (LinearDesign, Nature 621:396,
doi:10.1038/s41586-023-06127-z). Objective (paper eq. 5/6):  MFE(r) - lambda * sum_i ln w(codon_i),  w(c) = f(c) / max_synonymous f.

Two independent references are produced and compared:
  1. the ORIGINAL TOOL: the LinearDesign source files are fetched at run time from raw.githubusercontent.com
     (LinearDesignSoftware/LinearDesign, branch main; sha256 of every file is recorded in the output), compiled with g++
     exactly as that repository's Makefile does (the repository links the energy functions from its own prebuilt
     src/Utils/libraries/LinearDesign_linux64.so) and run in a temporary directory. Neither source nor binary is committed
     (licence: "free for academic and research use", Zhang 2023 Code availability; the repository carries no LICENSE file).
  2. a BRUTE-FORCE EXACT joint optimum: every synonymous coding of a tiny protein is folded with ViennaRNA 2.8.0
     (Turner 2004, dangles=0, 37 C - the dangling-end-free model the paper states LinearDesign uses, Methods
     "Left-to-right dynamic programming"); objective minimised over all codings; ties kept.

CODON-FREQUENCY TABLES (owner decision 2026-12-25).  The two 64-row tables shipped inside the LinearDesign archive
(codon_usage_freq_table_{human,yeast}.csv) are NOT used and NOT downloaded: the archive states no provenance for them and
forbids redistribution of its content.  Both tables are instead fetched at run time from the Kazusa Codon Usage Database
(Nakamura, Gojobori & Ikemura 2000, NAR 28:292; https://www.kazusa.or.jp/codon/), species=9606 "Homo sapiens [gbpri]" and
species=4932 "Saccharomyces cerevisiae [gbpln]", and written out in the tool's own CSV format (codon,aa,fraction; the
"fraction" column of the database, i.e. the share of the codon inside its synonymous family) for the tool to read with
its -c option.  The 64 fractions of each table are exactly the fractions of CodonOptimizer.Human / CodonOptimizer.Yeast
of this repository, which cite the same two Kazusa entries.
Row kinds written to the corpus:
  table   - the two Kazusa codon-usage tables (human 9606, yeast 4932): codon, aa, frequency (family fraction), w, per-thousand, count
  readme  - the four worked examples of the tool's README.md: the values it prints there (produced with the archive's own
            table, so NOT reproduced here) and the tool's output for the same protein/lambda under the Kazusa table
  brute   - tiny proteins x lambda x table: brute-force optimum vs the tool's design
  design  - medium proteins x lambda: the tool's design, re-evaluated by ViennaRNA (d0 and d2), plus baselines
  count   - number of synonymous codings (log10) of a protein under the standard genetic code
  published - the 8 SARS-CoV-2 spike designs a-h, the BNT baseline and the 7 VZV gE sequences of the paper's Supplementary
            Information (static-content.springer.com .../41586_2023_6127_MOESM1_ESM.pdf, CC BY 4.0): sequence, the published
            MFE/CAI/GC%/U% (Supplementary Tables 2 and 3), and the values recomputed here (ViennaRNA d0, d2, CAI of the
            Kazusa human table).  The published MFE/GC%/U% are table-independent facts; the published CAI is not - it was
            computed with the archive's table, so caiHumanTable (Kazusa) differs from it by up to 0.012 (caiPublishedDelta).
            When static-content.springer.com is unreachable the sequences and published columns are carried over from the
            previous corpus, each verified against its recorded sha256 (field sequencesCarriedOver = true).
Usage:  python3 -I tools/review/oracles/B32/mrna_codon_struct_oracle.py   (network: raw.githubusercontent.com,
        www.kazusa.or.jp, rest.uniprot.org, static-content.springer.com, poppler `pdftotext`, about 12 minutes;
        client name Seqeron-review/1.0; g++ >= 4.8; ViennaRNA 2.8.0 python bindings `RNA`)
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz
"""
import datetime, gzip, hashlib, itertools, json, math, os, random, re, resource, subprocess, sys, tempfile, urllib.error, urllib.request
from pathlib import Path
import RNA

UA = {"User-Agent": "Seqeron-review/1.0"}
RAW = "https://raw.githubusercontent.com/LinearDesignSoftware/LinearDesign/main/"
FILES = ["lineardesign", "Makefile", "README.md", "coding_wheel.txt",
         "testseq", "src/linear_design.cpp", "src/beam_cky_parser.cc",
         "src/beam_cky_parser.h", "src/backtrace_iter.cc", "src/Utils/codon.h", "src/Utils/reader.h", "src/Utils/network.h",
         "src/Utils/utility_v.h", "src/Utils/common.h", "src/Utils/base.h", "src/Utils/constants.h", "src/Utils/flat.h",
         "src/Utils/libraries/LinearDesign_linux64.so"]
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz"
BASES = "ACGU"
from Bio.Data import CodonTable
_bt = CodonTable.unambiguous_rna_by_id[1]   # standard genetic code (NCBI table 1), only used to enumerate synonymous codons
CODE = {a + b + c: _bt.forward_table.get(a + b + c, "*") for a, b, c in itertools.product(BASES, repeat=3)}
assert sorted(c for c, aa in CODE.items() if aa == "*") == sorted(_bt.stop_codons)


def get(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120).read()


def build(work):
    sums = {}
    for f in FILES:
        p = work / f
        p.parent.mkdir(parents=True, exist_ok=True)
        data = get(RAW + f)
        p.write_bytes(data)
        sums[f] = hashlib.sha256(data).hexdigest()
    (work / "bin").mkdir(exist_ok=True)
    cmd = ["g++", "-std=c++11", "-Ofast", "-DFINAL_CHECK", "-DSPECIAL_HP", "-fpermissive", "-w", "src/linear_design.cpp",
           "-o", "bin/LinearDesign_2D", "src/Utils/libraries/LinearDesign_linux64.so"]
    subprocess.run(cmd, cwd=work, check=True)
    return sums


def run_tool(work, protein, lam, table, mem_gb=4):
    env = dict(os.environ, LD_LIBRARY_PATH=str(work / "src/Utils/libraries"))
    lim = lambda: resource.setrlimit(resource.RLIMIT_AS, (mem_gb << 30, mem_gb << 30))
    r = subprocess.run([str(work / "bin/LinearDesign_2D"), repr(float(lam)), "0", str(work / table)], input=protein + "\n",
                       capture_output=True, text=True, cwd=work, env=env, preexec_fn=lim)
    out = r.stdout.replace("\r", "\n").split("\n")
    seq = [l for l in out if l.startswith("mRNA sequence:")]
    if r.returncode != 0 or not seq:
        return None
    st = [l for l in out if l.startswith("mRNA structure:")][0].split()[-1]
    tail = [l for l in out if l.startswith("mRNA folding free energy:")][0]
    mfe = float(tail.split()[4])
    cai = float(tail.split()[-1])
    return {"sequence": seq[0].split()[-1], "structure": st, "mfe": mfe, "cai": cai}


def load_table(path):
    t = {}
    for ln, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines()):
        if ln == 0 or not line.strip():
            continue
        c, aa, f = line.strip().split(",")
        t[c] = (aa, float(f))
    assert len(t) == 64
    mx = {}
    for c, (aa, f) in t.items():
        mx[aa] = max(mx.get(aa, 0.0), f)
    return t, {c: f / mx[aa] for c, (aa, f) in t.items()}


# ---- Kazusa Codon Usage Database (the codon-frequency tables; see the module docstring) --------------------------------
KAZUSA = "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species={species}&aa=1&style=N"
# Kazusa prints one HTML <PRE> block with 64 lines "[triplet] [amino acid] [fraction] [frequency per thousand] ([number])".
KAZUSA_ROW = re.compile(r"([ACGU]{3}) ([A-Z*]) (\d\.\d\d)\s+([\d.]+)\s+\(\s*(\d+)\)")
_BASE_ORDER = {b: i for i, b in enumerate("UCAG")}


def fetch_kazusa(species):
    """One Kazusa entry: {codon: (aa, fraction, per_thousand, count)}, the entry's own header line and the page sha256."""
    page = get(KAZUSA.format(species=species))
    txt = page.decode("latin-1")
    pre = re.search(r"<PRE>(.*?)</PRE>", txt, re.S).group(1)
    rows = {m.group(1): (m.group(2), float(m.group(3)), float(m.group(4)), int(m.group(5)))
            for m in KAZUSA_ROW.finditer(pre)}
    assert len(rows) == 64, (species, len(rows))
    assert "Genetic code 1: Standard" in txt, species
    header = re.sub(r"<[^>]+>", "", re.search(r"<STRONG><i>(.*?)</STRONG>", txt, re.S).group(0)).strip()
    return rows, header, hashlib.sha256(page).hexdigest()


def write_codon_csv(rows, path):
    """The tool's codon-frequency format: a skipped header line, then codon,aa,fraction (64 rows, standard code).

    Row order is the order of the standard genetic code (amino acid, then first/second/third base in U,C,A,G order) with
    the stop family first, which is also the order of the tables inside the archive, so ties in the tool's
    `find_max_codon` (first row of the file wins) resolve the same way.
    """
    key = lambda c: (rows[c][0] if rows[c][0] != "*" else "!", _BASE_ORDER[c[0]], _BASE_ORDER[c[1]], _BASE_ORDER[c[2]])
    body = "#,,\n" + "".join(f"{c},{rows[c][0]},{rows[c][1]:.2f}\n" for c in sorted(rows, key=key))
    path.write_text(body, encoding="utf-8", newline="\n")
    return hashlib.sha256(body.encode()).hexdigest()


def fold_d0(seq):
    md = RNA.md()
    md.dangles = 0
    st, e = RNA.fold_compound(seq, md).mfe()
    return st, e


def fold_d2(seq):
    st, e = RNA.fold(seq)
    return st, e


def lnw_sum(seq, w):
    return sum(math.log(w[seq[i:i + 3]]) for i in range(0, len(seq), 3))


def cai(seq, w):
    n = len(seq) // 3
    return math.exp(lnw_sum(seq, w) / n)


def objective(mfe, seq, w, lam):
    return mfe - lam * lnw_sum(seq, w)


def syn(protein):
    by_aa = {}
    for c, aa in CODE.items():
        by_aa.setdefault(aa, []).append(c)
    return [by_aa[a] for a in protein]


def greedy_max_cai(protein, t):
    """one codon per residue: the most frequent synonymous codon of the table (first in ACGU order on ties)."""
    out = []
    for a in protein:
        cands = sorted((c for c, (aa, _) in t.items() if aa == a))
        out.append(max(cands, key=lambda c: (t[c][1], -cands.index(c))))
    return "".join(out)


def uniprot(acc):
    txt = get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta").decode()
    return "".join(l.strip() for l in txt.splitlines() if not l.startswith(">"))


MOESM1 = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06127-z/MediaObjects/"
          "41586_2023_6127_MOESM1_ESM.pdf")


def published_facts(work):
    """The 16 published sequences with their published MFE/CAI/GC%/U% (Supplementary Information, CC BY 4.0).

    Returns (facts, carried_over).  These are facts of the paper and do not depend on any codon table, so when
    static-content.springer.com cannot be reached they are carried over from the previous corpus (every sequence
    verified against the sha256 recorded with it) instead of blocking the whole regeneration.
    """
    try:
        pdf = get(MOESM1)
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
        print(f"{MOESM1}: {e} - published sequences carried over from {OUT}", file=sys.stderr)
        old = [json.loads(l) for l in gzip.open(OUT, "rt")]
        facts = [{k: r[k] for k in ("id", "sequence", "sha256", "publishedMfe", "publishedCai", "table",
                                    "supplementarySha256")} for r in old if r["kind"] == "published"]
        assert len(facts) == 16, len(facts)
        return facts, True

    (work / "moesm1.pdf").write_bytes(pdf)
    txt = subprocess.run(["pdftotext", "-layout", str(work / "moesm1.pdf"), "-"], capture_output=True, text=True, check=True).stdout.split("\n")
    start = next(i for i, l in enumerate(txt) if l.strip() == "Supplementary Sequence Information")
    seqs, cur = {}, None
    for l in txt[start:]:
        l = l.strip()
        if l.startswith(">"):
            m = re.match(r">\s*(Sequence [A-H]|BNT|gE-[A-Za-z]+)\s*:", l)
            cur = m.group(1) if m else None
            if cur:
                seqs[cur] = ""
        elif cur and re.fullmatch(r"[ACGUacgu]+", l):
            seqs[cur] += l.upper()
    tab = {}
    for l in txt:
        m = re.match(r"\s*([a-h]|gE-[A-Za-z]+)\s+(-[\d,]+\.\d)\s+(0\.\d+)\s+(\d+\.\d)\s+(\d+\.\d)\s", l)
        if m:
            tab["Sequence " + m.group(1).upper() if len(m.group(1)) == 1 else m.group(1)] = (
                float(m.group(2).replace(",", "")), float(m.group(3)), float(m.group(4)), float(m.group(5)))
    facts = []
    for k, sq in seqs.items():
        hdr = re.search(r"\(MFE (-[\d.]+) kcal/mol, CAI (0\.\d+)\)", next(l for l in txt[start:] if l.strip().startswith(">") and k in l))
        facts.append({"id": k, "sequence": sq, "sha256": hashlib.sha256(sq.encode()).hexdigest(),
                      "publishedMfe": float(hdr.group(1)), "publishedCai": float(hdr.group(2)),
                      "table": tab.get(k) and {"mfe": tab[k][0], "cai": tab[k][1], "gc": tab[k][2], "u": tab[k][3]},
                      "supplementarySha256": hashlib.sha256(pdf).hexdigest()})
    return facts, False


def main():
    rows = []
    rng = random.Random(20261223)
    with tempfile.TemporaryDirectory(prefix="lineardesign_") as td:
        work = Path(td)
        sums = build(work)
        species = {"human": 9606, "yeast": 4932}
        tables = {"human": "kazusa_codon_usage_9606_human.csv", "yeast": "kazusa_codon_usage_4932_yeast.csv"}
        accessed = datetime.date.today().isoformat()
        kaz, table_meta = {}, {}
        for k, csv_name in tables.items():
            kaz[k], header, page_sha = fetch_kazusa(species[k])
            table_meta[k] = {
                "species": species[k], "url": KAZUSA.format(species=species[k]), "entry": header, "accessed": accessed,
                "pageSha256": page_sha, "csvSha256": write_codon_csv(kaz[k], work / csv_name), "csv": csv_name,
                "column": "fraction: share of the codon inside its synonymous family, 2 decimals as the database publishes it",
                "authorityRank": 2}
        tw = {k: load_table(work / v) for k, v in tables.items()}
        rows.append({"kind": "meta", "tool": "LinearDesign (LinearDesignSoftware/LinearDesign, main) built with g++ " +
                     subprocess.run(["g++", "-dumpfullversion"], capture_output=True, text=True).stdout.strip(),
                     "vienna": RNA.__version__, "energyModel": "Turner 2004, dangles=0, 37 C (ViennaRNA md.dangles=0)",
                     "sha256": sums, "lambdaUnits": "objective = MFE[kcal/mol] - lambda * sum ln w(c)  (paper eq. 5)",
                     "codonTables": table_meta,
                     "codonTableNote": "Kazusa Codon Usage Database (Nakamura 2000, NAR 28:292); the tables shipped inside "
                                       "the LinearDesign archive are neither used nor downloaded (no stated provenance, "
                                       "redistribution forbidden)"})
        for k, (t, w) in tw.items():
            rows.append({"kind": "table", "name": k, "source": table_meta[k]["url"], "entry": table_meta[k]["entry"],
                         "codons": [{"codon": c, "aa": aa, "freq": f, "w": w[c],
                                     "perThousand": kaz[k][c][2], "count": kaz[k][c][3]} for c, (aa, f) in t.items()]})

        # ---- README worked examples (printed values) ------------------------------------------------------------------
        for prot, lam, tab, printed in [
            ("MNDTEAI", 0.0, "human", {"sequence": "AUGAACGAUACGGAGGCGAUC", "structure": "......(((.((....)))))", "mfe": -1.10, "cai": 0.695}),
            ("MPNTLACP", 3.0, "human", {"sequence": "AUGCCAAACACCCUGGCAUGCCCC", "structure": "((((((.......)))))).....", "mfe": -6.00, "cai": 0.910}),
            ("MLDQVNKLKYPEVSLT*", 3.0, "human", {"sequence": "AUGCUGGAUCAGGUGAACAAGCUGAAGUACCCAGAGGUGAGCCUGACCUGA",
                                                 "structure": ".....((.((((((..((...(((.......)))..))..))))))))...", "mfe": -13.50, "cai": 0.979}),
            ("MNDTEAI", 0.3, "yeast", {"sequence": "AUGAAUGAUACGGAAGCGAUC", "structure": "......(((.((....)))))", "mfe": -1.10, "cai": 0.670})]:
            got = run_tool(work, prot, lam, tab and tables[tab])
            st0, e0 = fold_d0(got["sequence"])
            rows.append({"kind": "readme", "protein": prot, "lambda": lam, "table": tab,
                         "printed": printed,
                         "printedNote": "the README's own output, produced with the codon table of the archive; this run "
                                        "uses the Kazusa table instead, so the printed CAI is not reproduced here",
                         "printedSequenceCai": round(cai(printed["sequence"], tw[tab][1]), 3),
                         "printedSequenceObjective": round(objective(fold_d0(printed["sequence"])[1], printed["sequence"], tw[tab][1], lam), 6),
                         "tool": got, "toolMatchesPrintedSequence": got["sequence"] == printed["sequence"],
                         "vienna_d0_mfe": round(e0, 2), "vienna_d0_structure": st0,
                         "vienna_d0_structure_equal": st0 == got["structure"],
                         "vienna_d2_mfe": round(fold_d2(got["sequence"])[1], 2),
                         "toolObjective": round(objective(e0, got["sequence"], tw[tab][1], lam), 6),
                         "cai_independent": round(cai(got["sequence"], tw[tab][1]), 3)})

        # ---- brute force on tiny proteins ----------------------------------------------------------------------------
        tiny = ["MNDTEAI", "MPNTLACP", "MGRSLVW", "MKCRQLY", "MSSLLRD", "MAGCHRT", "MFPLRSK", "MTVGAPLN", "MQWDRSYE", "MHCRLAGK*"]
        for prot in tiny:
            groups = syn(prot)
            n = math.prod(len(g) for g in groups)
            assert n <= 250000, (prot, n)
            seqs = ["".join(c) for c in itertools.product(*groups)]
            mfes = [fold_d0(s)[1] for s in seqs]
            for tab in ("human", "yeast"):
                w = tw[tab][1]
                lnws = [lnw_sum(s, w) for s in seqs]
                for lam in (0.0, 0.3, 1.0, 3.0, 10.0):
                    objs = [m - lam * l for m, l in zip(mfes, lnws)]
                    best = min(objs)
                    arg = [i for i, o in enumerate(objs) if o <= best + 1e-9]
                    got = run_tool(work, prot, lam, tables[tab])
                    gi = None
                    if got:
                        gst, ge = fold_d0(got["sequence"])
                        gobj = objective(ge, got["sequence"], w, lam)
                    rows.append({"kind": "brute", "protein": prot, "lambda": lam, "table": tab, "codings": n,
                                 "bruteObjective": round(best, 6), "bruteArgmin": [seqs[i] for i in arg][:8], "bruteArgminCount": len(arg),
                                 "bruteBestMfe": round(min(m for m in mfes), 2), "tool": got,
                                 "toolObjective": round(gobj, 6) if got else None,
                                 "toolMfeEqualsVienna": bool(got) and abs(got["mfe"] - round(ge, 2)) < 1e-9,
                                 "toolStructureEqualsVienna": bool(got) and got["structure"] == gst,
                                 "toolIsOptimal": bool(got) and abs(gobj - best) < 1e-4,
                                 "toolCaiEqualsIndependent": bool(got) and abs(got["cai"] - round(cai(got["sequence"], w), 3)) < 1e-9})

        # ---- medium proteins: tool design + baselines ------------------------------------------------------------------
        meds = [("insulin_P01308", uniprot("P01308")), ("gfp_P42212", uniprot("P42212"))]
        for name, prot in meds:
            t, w = tw["human"]
            gm = greedy_max_cai(prot, t)
            gm_st, gm_e = fold_d0(gm)
            rnd = []
            for _ in range(300):
                s = "".join(rng.choice(g) for g in syn(prot))
                rnd.append(fold_d0(s)[1])
            for lam in (0.0, 4.0):
                got = run_tool(work, prot, lam, tables["human"], mem_gb=6)
                if got is None:
                    rows.append({"kind": "design", "protein": name, "length": len(prot), "lambda": lam, "tool": None,
                                 "note": "tool exceeded the 6 GB address-space limit or failed; not recorded"})
                    continue
                s = got["sequence"]
                st0, e0 = fold_d0(s)
                rows.append({"kind": "design", "protein": name, "proteinSequence": prot, "length": len(prot), "lambda": lam, "table": "human",
                             "tool": got, "vienna_d0_mfe": round(e0, 2), "vienna_d0_structure_equal": st0 == got["structure"],
                             "vienna_d2_mfe": round(fold_d2(s)[1], 2), "toolObjective": round(objective(e0, s, w, lam), 4),
                             "maxCaiCoding": gm, "maxCai_d0_mfe": round(gm_e, 2), "maxCaiObjective": round(objective(gm_e, gm, w, lam), 4),
                             "random300_d0_mfe_min": round(min(rnd), 2), "random300_d0_mfe_median": round(sorted(rnd)[150], 2),
                             "caiIndependent": round(cai(s, w), 3)})

        # ---- published designs (Supplementary Information, CC BY 4.0) -----------------------------------------------------
        facts, carried = published_facts(work)
        w = tw["human"][1]
        for f in facts:
            sq = f["sequence"]
            assert len(sq) % 3 == 0 and set(sq) <= set("ACGU"), (f["id"], len(sq))
            assert hashlib.sha256(sq.encode()).hexdigest() == f["sha256"], f["id"]
            row = {"kind": "published", "id": f["id"], "length": len(sq), "sequence": sq, "sha256": f["sha256"],
                   "publishedMfe": f["publishedMfe"], "publishedCai": f["publishedCai"], "table": f["table"],
                   "vienna_d0_mfe": round(fold_d0(sq)[1], 1), "caiHumanTable": round(cai(sq, w), 3),
                   "caiPublishedDelta": round(cai(sq, w) - f["publishedCai"], 3),
                   "caiNote": "caiHumanTable is the CAI under the Kazusa 9606 table; publishedCai was computed with the "
                              "codon table of the archive, which this corpus does not carry",
                   "gcPercent": round(100 * (sq.count("G") + sq.count("C")) / len(sq), 1), "uPercent": round(100 * sq.count("U") / len(sq), 1),
                   "supplementarySha256": f["supplementarySha256"], "sequencesCarriedOver": carried}
            if f["id"] in ("Sequence A", "gE-A", "BNT"):
                row["vienna_d2_mfe"] = round(fold_d2(sq)[1], 1)
            rows.append(row)

        # ---- count of synonymous codings ---------------------------------------------------------------------------------
        spike = uniprot("P0DTC2")
        for name, prot in [("spike_P0DTC2", spike), ("spike_P0DTC2+stop", spike + "*"), ("MNDTEAI", "MNDTEAI")]:
            rows.append({"kind": "count", "protein": name, "length": len(prot),
                         "log10Codings": sum(math.log10(len(g)) for g in syn(prot))})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(OUT, "wb", mtime=0) as f:
        for r in rows:
            f.write((json.dumps(r, sort_keys=True) + "\n").encode())
    print(len(rows), "rows ->", OUT, OUT.stat().st_size, "bytes")


if __name__ == "__main__":
    sys.exit(main())
