"""ONCO-MHCII-001 oracle: IEDB MHC class II PSSM predictors (Combinatorial library "comblib" and Sturniolo/TEPITOPE),
produced by the ORIGINAL IEDB tool code, plus a second independent transcription of the algorithms.

What it computes
    For a peptide of length L (13..25) the 9-mer binding core is searched over all L-8 registers:
      * tepitope (Sturniolo 1999 virtual matrices, IEDB "sturniolo"): score = sum_p M[aa_p][p] (p = 0..8); a sum below
        -12.5 is clamped to -12.5; the HIGHEST score wins, the FIRST register wins a tie (initial best -13).
      * comblib (Wang 2010 combinatorial-library matrices, IEDB "comblib"): s = sum_p M[aa_p][p];
        EIC50 = 10**(-s) * geomean; log10(EIC50) -> logPIC = (log10(EIC50) - intercept) / slope; PIC = 10**logPIC clamped to
        [0.01, 1e6] nM; the LOWEST PIC wins, the LAST register wins a tie (`<=`).
      * percentile rank from the 280-point sampled score distribution of (method, allele, length)
        (index -> 0.01 steps for the first 100 points, 0.1 steps up to point 190, then 1 per point), rounded '%.2f';
        for tepitope the index counts from the top (index = 280 - bisect_left).
      * "adjusted rank" = rank / epitope_length_frequency_dict[length] ('%.2f').
    Output rows: per peptide the tool answer (core, raw score, percentile, adjusted rank) and the per-register raw scores of
    the independent transcription (asserted equal to the tool).

Sources (opened 2026-12-23)
    IEDB "MHC class II peptide binding prediction tools" 3.1.12, https://downloads.iedb.org/tools/mhcii/3.1.12/
    IEDB_MHC_II-3.1.12.tar.gz, MD5 3ec61f665c63d4d297586357c186e1de (published beside it in MD5SUM).  The script downloads
    the tarball (1.66 GB; ~4 GB unpacked), verifies the MD5, unpacks it into a private temp dir and imports the UNMODIFIED
    tool modules (mhcii_predictor.MhciiPredictor, mhcii_tepitope_predictor, mhcii_comblib_predictor, length_rescaling) and
    also runs the unmodified command line `mhc_II_binding.py` (cwd = tool dir) for the shipped test case.
    Package licence file: LIAI_license.txt = Non-Profit Open Software License 3.0 (copyleft; no per-file notice found).  The
    REAL matrices / percentile tables are therefore NEVER committed to this MIT repository; only
      (a) synthetic matrices generated here (seeded) and run through the unmodified tool functions, and
      (b) tool OUTPUT rows (core / score / percentile) for peptides on real alleles, used by the RequiresExternalData tests.

Independent of the C# code.  Nothing from src/ is read.  Peptides are synthetic (seeded random.Random(31)), the tool's
own test.fasta / doctest example, and hand-built corner cases.

usage
    python3 onco_mhcii_oracle.py corpus OUT_DIR [--tool-dir DIR]     # writes OUT_DIR/iedb_mhcii_*.jsonl (then gzip -n -9)
    python3 onco_mhcii_oracle.py pack OUT.jsonl [--tool-dir DIR] [--alleles A,B,..]
          # builds a SEQERON-MHCII-PSSM v1 pack of REAL IEDB matrices+percentiles for the caller's own use
          # (not to be committed: NPOSL-3.0 data); point SEQERON_IEDB_MHCII_PACK at it for the external tests.
Reference run: python 3.13, IEDB_MHC_II-3.1.12.
"""
import argparse
import bisect
import hashlib
import json
import math
import os
import pickle
import random
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import warnings

URL = "https://downloads.iedb.org/tools/mhcii/3.1.12/IEDB_MHC_II-3.1.12.tar.gz"
MD5 = "3ec61f665c63d4d297586357c186e1de"
AA = "ACDEFGHIKLMNPQRSTVWY"
PACK_FORMAT = "SEQERON-MHCII-PSSM"
REAL_MODELS = [("comblib", "DRB1*01:01"), ("comblib", "DRB1*07:01"), ("comblib", "DPA1*01:03-DPB1*02:01"),
               ("tepitope", "DRB1*01:01"), ("tepitope", "DRB1*03:01"), ("tepitope", "DRB1*15:01")]
LENGTHS = list(range(13, 26))

LENGTH_FREQ = {'43': 0.0003206, '24': 0.0235615, '25': 0.014746, '26': 0.0044879, '27': 0.005129, '20': 0.1293477,
               '21': 0.0815836, '22': 0.0479243, '23': 0.0349415, '46': 0.0001603, '28': 0.0036865, '29': 0.0035262,
               '40': 0.0001603, '41': 0.0001603, '3': 0.0001603, '5': 0.0006411, '7': 0.0072127, '6': 0.0009617,
               '9': 0.0987338, '8': 0.0246834, '38': 0.0001603, '11': 0.175028, '10': 0.1070684, '13': 0.6412887,
               '12': 0.3372335, '15': 1.0, '14': 0.9286745, '17': 0.5871133, '16': 0.8663247, '19': 0.1945825,
               '18': 0.3378747, '31': 0.0028851, '30': 0.0019234, '37': 0.0006411, '36': 0.0008014, '35': 0.0003206,
               '34': 0.0004808, '33': 0.0016028, '32': 0.0025645}  # transcribed from length_rescaling.py of the tool


# ----------------------------------------------------------------------------------------------- tool access
def prepare_tool(tool_dir):
    if tool_dir:
        return os.path.abspath(tool_dir)
    work = tempfile.mkdtemp(prefix="iedb_mhcii_")
    tgz = os.path.join(work, "mhcii.tgz")
    req = urllib.request.Request(URL, headers={"User-Agent": "Seqeron-review/1.0"})
    h = hashlib.md5()
    with urllib.request.urlopen(req) as r, open(tgz, "wb") as f:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            h.update(b)
            f.write(b)
    if h.hexdigest() != MD5:
        raise SystemExit("MD5 mismatch: %s" % h.hexdigest())
    with tarfile.open(tgz) as t:
        t.extractall(work, filter="data")
    return os.path.join(work, "mhc_ii")


def import_tool(tool_dir):
    warnings.simplefilter("ignore")
    methods = os.path.join(tool_dir, "methods")
    sys.path.insert(0, tool_dir)
    for d in sorted(os.listdir(methods)):
        if os.path.isdir(os.path.join(methods, d)):
            sys.path.append(os.path.join(methods, d))
    import mhcii_predictor  # noqa: E402  (unmodified tool module)
    import mhcii_tepitope_predictor  # noqa: E402
    import mhcii_comblib_predictor  # noqa: E402
    from length_rescaling import calculate_length_rescaled  # noqa: E402
    return mhcii_predictor, mhcii_tepitope_predictor, mhcii_comblib_predictor, calculate_length_rescaled


# ----------------------------------------------------------------------------------------- independent transcription
def registers_tepitope(pep, m):
    """Raw (clamped) score of every 9-mer register, tool semantics (sum left to right, clamp at -12.5)."""
    out = []
    for i in range(len(pep) - 8):
        s = 0
        for p in range(9):
            s += m[pep[i + p]][p]
        out.append(-12.5 if s < -12.5 else s)
    return out


def best_tepitope(pep, m):
    regs = registers_tepitope(pep, m)
    best, core = -13, ""
    for i, s in enumerate(regs):
        if best < s:
            best, core = s, pep[i:i + 9]
    return core, best, regs


def registers_comblib(pep, mdl):
    out = []
    for i in range(len(pep) - 8):
        s = 0
        for p in range(9):
            s += mdl["matrix"][pep[i + p]][p]
        e = math.pow(10, 0 - s) * float(mdl["geomean"])
        pic = math.pow(10, (math.log10(e) - mdl["intercept"]) / mdl["slope"])
        pic = 1000000 if pic >= 1000000 else pic
        pic = 0.01 if pic <= 0.01 else pic
        out.append(pic)
    return out


def best_comblib(pep, mdl):
    regs = registers_comblib(pep, mdl)
    best, core = 100000000, ""
    for i, s in enumerate(regs):
        if s <= best:
            best, core = s, pep[i:i + 9]
    return core, best, regs


def percentile(method, dist, score):
    d = sorted(dist)
    assert len(d) == 280
    idx = bisect.bisect_left(d, score)
    if method == "tepitope":
        idx = 280 - idx
    if idx < 1:
        v = 0.01
    elif idx < 100:
        v = idx * 0.01
    elif idx < 190:
        v = 1.0 + (idx - 100) * 0.1
    else:
        v = 10 + (idx - 190)
    return float("%.2f" % v)


def adjusted(length, rank):
    return float("%.2f" % (rank / LENGTH_FREQ[str(length)]))


# ------------------------------------------------------------------------------------------------------ helpers
def rand_pep(rng, n):
    return "".join(rng.choice(AA) for _ in range(n))


def synthetic_models(rng):
    """Seeded synthetic matrices (NOT IEDB data): tepitope-like (with -999 forbidden P1 cells) and comblib-like."""
    tep = {a: tuple(round(rng.uniform(-2.5, 2.0), 2) for _ in range(9)) for a in AA}
    for a in "ACDEGHKNPQRST":  # forbid some P1 residues like the real matrices do
        if rng.random() < 0.4:
            tep[a] = (-999.0,) + tep[a][1:]
    comb = {a: tuple(round(rng.uniform(-0.6, 0.7), 6) for _ in range(9)) for a in AA}
    cmodel = {"matrix": comb, "geomean": "%.6f" % rng.uniform(50, 400), "intercept": 0.25, "slope": 0.27}
    return tep, cmodel


def synthetic_dist(rng, method):
    if method == "tepitope":
        v = sorted((round(rng.uniform(-6, 9), 3) for _ in range(280)), reverse=True)
    else:
        v = sorted(round(10 ** rng.uniform(-1, 5.8), 4) for _ in range(280))
    return v


def write_jsonl(path, rows):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n")


def tool_predict(mp, method, allele, peptides, length):
    """Unmodified tool: MhciiPredictor(method,[allele],[length]).predict(sequences) -> per sequence ((core, score, pct),)."""
    p = mp.MhciiPredictor(method, [allele], [length])
    res = p.predict(peptides)
    assert len(res) == 1 and res[0][0] == length and res[0][1] == allele
    return res[0][2]


def make_rows(mods, method, allele, peptides, mdl, dists, tag):
    mp, tep_mod, comb_mod, rescale = mods
    rows = []
    for L in sorted({len(p) for p in peptides}):
        peps = [p for p in peptides if len(p) == L]
        got = tool_predict(mp, method, allele, peps, L)
        for pep, g in zip(peps, got):
            (core, score, pct), = g
            if method == "tepitope":
                icore, iscore, regs = best_tepitope(pep, mdl)
            else:
                icore, iscore, regs = best_comblib(pep, mdl)
            assert icore == core and abs(iscore - score) <= 1e-9 * max(1.0, abs(score)), (method, allele, pep, core, icore, score, iscore)
            ip = percentile(method, dists[L], iscore)
            assert abs(ip - pct) < 1e-9, (method, allele, pep, pct, ip)
            adj = rescale(L, pct)
            assert abs(float(adj) - adjusted(L, pct)) < 1e-9
            rows.append({"kind": "prediction", "set": tag, "method": method, "allele": allele, "peptide": pep, "length": L,
                         "core": core, "coreStart": pep.index(core) if pep.count(core) == 1 else _core_start(pep, regs, method),
                         "score": score, "percentile": pct, "adjusted": float(adj)}
                        | ({"registers": regs} if tag != "real" else {}))  # real-allele rows carry no matrix-derived register scores
    return rows


def _core_start(pep, regs, method):
    # the register the tool picked (first max for tepitope, last min for comblib) - recomputed from registers
    if method == "tepitope":
        best = max(regs)
        return regs.index(best)
    best = min(regs)
    return len(regs) - 1 - regs[::-1].index(best)


def peptide_set(rng, extra):
    peps = list(extra)
    for L in LENGTHS:
        for _ in range(4):
            peps.append(rand_pep(rng, L))
    return peps


CORNER = ["A" * 15, "L" * 13, "AAAAAAAAAAAAAAAAAAAAAAAAA", "FNCLGMSNRDFLEGVSG", "MSNRDFLEGVSGATW", "EGVSGATWVDLVLEG",
          "MSNRDFLEGVSGATWVDLVLEG"[:13], "WWWWWWWWWWWWWWW", "YLEGVSGATWVDLVL"]


def run_cli(tool_dir, method, allele, fasta_path):
    out = subprocess.run([sys.executable, "-W", "ignore", "mhc_II_binding.py", method, allele, fasta_path],
                         cwd=tool_dir, capture_output=True, text=True, check=True, stdin=subprocess.DEVNULL).stdout
    lines = [l for l in out.splitlines() if l]
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, l.split("\t"))) for l in lines[1:]]


def cmd_corpus(args):
    tool_dir = prepare_tool(args.tool_dir)
    mods = import_tool(tool_dir)
    mp, tep_mod, comb_mod, rescale = mods
    os.makedirs(args.out_dir, exist_ok=True)
    meta = {"kind": "meta", "tool": "IEDB_MHC_II-3.1.12", "md5": MD5, "python": sys.version.split()[0],
            "comblib_data": "comblib_predictor_data_pre_2016-02-12.p", "tepitope_data": "tepitope_predictor_data_2016-01-29.p",
            "comblib_percentiles": "comblib_percentile_distribution_2018-11-26.p",
            "tepitope_percentiles": "tepitope_percentile_distribution_2018-11-21.p",
            "licence_note": "IEDB package licence file LIAI_license.txt = Non-Profit OSL 3.0; real matrices not committed"}

    # ---- 1. synthetic pack through the unmodified tool functions (injected into the tool's data managers) -------------
    rng = random.Random(31)
    tep_m, comb_m = synthetic_models(rng)
    S_T, S_C = "SYN*01:01", "SYN*02:02"
    mp.mhcii_tepitope_percentile_manager.get_distributions(S_T)  # lazy pickle load of the tool
    mp.mhcii_comblib_percentile_manager.get_distributions(S_C)
    tep_mod.data_manager.data_dict[S_T] = tep_m
    comb_mod.data_manager.data_dict[S_C] = comb_m
    dists = {"tepitope": {}, "comblib": {}}
    for L in LENGTHS:
        dists["tepitope"][L] = synthetic_dist(rng, "tepitope")
        dists["comblib"][L] = synthetic_dist(rng, "comblib")
        mp.mhcii_tepitope_percentile_manager.score_distributions[("tepitope", S_T, L)] = dists["tepitope"][L]
        mp.mhcii_comblib_percentile_manager.score_distributions[("comblib", S_C, L)] = dists["comblib"][L]
    peps = peptide_set(rng, CORNER)
    rows = [meta,
            {"kind": "model", "method": "tepitope", "allele": S_T, "synthetic": True,
             "matrix": {a: list(v) for a, v in tep_m.items()}},
            {"kind": "model", "method": "comblib", "allele": S_C, "synthetic": True, "matrix": {a: list(v) for a, v in comb_m["matrix"].items()},
             "geomean": float(comb_m["geomean"]), "intercept": comb_m["intercept"], "slope": comb_m["slope"]}]
    for m, a in (("tepitope", S_T), ("comblib", S_C)):
        for L in LENGTHS:
            rows.append({"kind": "percentiles", "method": m, "allele": a, "length": L, "scores": dists[m][L]})
    rows += make_rows(mods, "tepitope", S_T, peps, tep_m, dists["tepitope"], "synthetic")
    rows += make_rows(mods, "comblib", S_C, peps, comb_m, dists["comblib"], "synthetic")

    # tie behaviour: peptide whose two registers have identical matrix columns -> build explicit matrices
    flat = {a: tuple([0.0] * 9) for a in AA}
    tep_mod.data_manager.data_dict["TIE*01"] = flat
    comb_mod.data_manager.data_dict["TIE*02"] = {"matrix": {a: tuple([0.0] * 9) for a in AA}, "geomean": "100.0",
                                                  "intercept": 0.0, "slope": 1.0}
    td = {L: sorted(rng.uniform(-3, 3) for _ in range(280)) for L in (13, 15)}
    cd = {L: sorted(10 ** rng.uniform(0, 5) for _ in range(280)) for L in (13, 15)}
    for L in (13, 15):
        mp.mhcii_tepitope_percentile_manager.score_distributions[("tepitope", "TIE*01", L)] = td[L]
        mp.mhcii_comblib_percentile_manager.score_distributions[("comblib", "TIE*02", L)] = cd[L]
    rows.append({"kind": "model", "method": "tepitope", "allele": "TIE*01", "synthetic": True, "matrix": {a: list(v) for a, v in flat.items()}})
    rows.append({"kind": "model", "method": "comblib", "allele": "TIE*02", "synthetic": True, "matrix": {a: [0.0] * 9 for a in AA},
                 "geomean": 100.0, "intercept": 0.0, "slope": 1.0})
    for L in (13, 15):
        rows.append({"kind": "percentiles", "method": "tepitope", "allele": "TIE*01", "length": L, "scores": td[L]})
        rows.append({"kind": "percentiles", "method": "comblib", "allele": "TIE*02", "length": L, "scores": cd[L]})
    tie_peps = ["ACDEFGHIKLMNP", "ACDEFGHIKLMNPQR"]
    rows += make_rows(mods, "tepitope", "TIE*01", tie_peps, flat, td, "tie")
    rows += make_rows(mods, "comblib", "TIE*02", tie_peps, tep_comb(flat), cd, "tie")

    # hand-computable models (Evidence "Hand computations"): HT1 = tepitope, HC1 = comblib, CL1 = clamp at -12.5
    ht = {a: [0.0] * 9 for a in AA}
    ht["F"][0], ht["L"][3], ht["A"][8] = 1.5, 1.0, 0.5
    hc = {a: [0.0] * 9 for a in AA}
    hc["F"][0], hc["L"][3], hc["A"][8] = 0.5, 0.25, 0.25
    cl = {a: [-999.0] + [0.0] * 8 for a in AA}
    cl["F"][0] = 0.0
    tep_mod.data_manager.data_dict["HT1*01"] = {a: tuple(v) for a, v in ht.items()}
    comb_mod.data_manager.data_dict["HC1*01"] = {"matrix": {a: tuple(v) for a, v in hc.items()}, "geomean": "100.0",
                                                  "intercept": 0.0, "slope": 1.0}
    tep_mod.data_manager.data_dict["CL1*01"] = {a: tuple(v) for a, v in cl.items()}
    lin = [float(i) for i in range(1, 281)]  # 1..280 -> index = bisect_left
    for L in (13, 15):
        mp.mhcii_tepitope_percentile_manager.score_distributions[("tepitope", "HT1*01", L)] = [float(i - 140) / 20 for i in range(1, 281)]
        mp.mhcii_comblib_percentile_manager.score_distributions[("comblib", "HC1*01", L)] = lin
        mp.mhcii_tepitope_percentile_manager.score_distributions[("tepitope", "CL1*01", L)] = [float(i - 140) / 20 for i in range(1, 281)]
    hd_t = {L: [float(i - 140) / 20 for i in range(1, 281)] for L in (13, 15)}
    rows.append({"kind": "model", "method": "tepitope", "allele": "HT1*01", "synthetic": True, "matrix": ht})
    rows.append({"kind": "model", "method": "comblib", "allele": "HC1*01", "synthetic": True, "matrix": hc, "geomean": 100.0,
                 "intercept": 0.0, "slope": 1.0})
    rows.append({"kind": "model", "method": "tepitope", "allele": "CL1*01", "synthetic": True, "matrix": cl})
    for L in (13, 15):
        rows.append({"kind": "percentiles", "method": "tepitope", "allele": "HT1*01", "length": L, "scores": hd_t[L]})
        rows.append({"kind": "percentiles", "method": "comblib", "allele": "HC1*01", "length": L, "scores": lin})
        rows.append({"kind": "percentiles", "method": "tepitope", "allele": "CL1*01", "length": L, "scores": hd_t[L]})
    rows += make_rows(mods, "tepitope", "HT1*01", ["GGFGGLGGGGAGG", "GGFGGLGGGGAGGGG", "GGGGGGGGGGGGG"], {a: tuple(v) for a, v in ht.items()}, hd_t, "hand")
    rows += make_rows(mods, "comblib", "HC1*01", ["GGFGGLGGGGAGG", "GGFGGLGGGGAGGGG", "GGGGGGGGGGGGG"],
                      {"matrix": {a: tuple(v) for a, v in hc.items()}, "geomean": "100.0", "intercept": 0.0, "slope": 1.0}, {L: lin for L in (13, 15)}, "hand")
    rows += make_rows(mods, "tepitope", "CL1*01", ["AAAAAAAAAAAAA", "AAAFAAAAAAAAA", "AAAAAAAAAAAAAAF"], {a: tuple(v) for a, v in cl.items()}, hd_t, "clamp")

    # invalid residue behaviour of the tool (recorded, not asserted against the C# message)
    errs = []
    for m, a in (("tepitope", S_T), ("comblib", S_C)):
        for bad in ("ACDEFGHIKLMNPXR", "ACDEFGHIKLMNPBR", "acdefghiklmnpqr"):
            try:
                tool_predict(mp, m, a, [bad], len(bad))
                errs.append({"kind": "error", "method": m, "peptide": bad, "raised": False})
            except Exception as e:  # noqa: BLE001
                errs.append({"kind": "error", "method": m, "peptide": bad, "raised": True, "type": type(e).__name__})
    rows += errs
    write_jsonl(os.path.join(args.out_dir, "iedb_mhcii_synthetic.jsonl"), rows)

    # ---- 2. real alleles: tool OUTPUT rows only (no matrices) -----------------------------------------------------------
    real = [meta]
    with open(os.path.join(tool_dir, "methods/mhcii-comblib-predictor/mhcii_comblib_predictor/comblib_predictor_data_pre_2016-02-12.p"), "rb") as f:
        cdata = pickle.load(f)
    with open(os.path.join(tool_dir, "methods/mhcii-tepitope-predictor/mhcii_tepitope_predictor/tepitope_predictor_data_2016-01-29.p"), "rb") as f:
        tdata = pickle.load(f)
    cpd = mp.mhcii_comblib_percentile_manager.score_distributions
    tpd = mp.mhcii_tepitope_percentile_manager.score_distributions
    rng2 = random.Random(3101)
    rpeps = peptide_set(rng2, CORNER)
    for m, a in REAL_MODELS:
        mdl = cdata[a] if m == "comblib" else tdata[a]
        dd = {L: (cpd if m == "comblib" else tpd)[(m, a, L)] for L in LENGTHS}
        real += make_rows(mods, m, a, rpeps, mdl, dd, "real")
    # doctest example of the tool: FNCLGMSNRDFLEGVSG, windows of 15 (3 windows) -> 17-mer whole
    real.append({"kind": "doctest", "note": "mhcii_predictor.py doctest of the tool (recorded from the shipped source)",
                 "method": "comblib", "allele": "DRB1*01:01", "protein": "FNCLGMSNRDFLEGVSG",
                 "windows15": [["FNCLGMSNR", 1806.3413388580746, 64.0], ["NRDFLEGVS", 1000000, 92.0], ["RDFLEGVSG", 1000000, 92.0]]})
    real.append({"kind": "doctest", "method": "tepitope", "allele": "DRB1*01:02", "protein": "FNCLGMSNRDFLEGVSG",
                 "windows15": [["FNCLGMSNR", -1.2999999999999998, 57.0], ["LGMSNRDFL", -2.1, 70.0], ["LGMSNRDFL", -2.1, 70.0]]})
    # live check of the doctest numbers against the tool (not synthetic)
    got = tool_predict(mp, "comblib", "DRB1*01:01", ["FNCLGMSNRDFLEGVSG"], 15)[0]
    assert [list(x) for x in got] == [["FNCLGMSNR", 1806.3413388580746, 64.0], ["NRDFLEGVS", 1000000, 92.0], ["RDFLEGVSG", 1000000, 92.0]], got
    got = tool_predict(mp, "tepitope", "DRB1*01:02", ["FNCLGMSNRDFLEGVSG"], 15)[0]
    assert [list(x) for x in got] == [["FNCLGMSNR", -1.2999999999999998, 57.0], ["LGMSNRDFL", -2.1, 70.0], ["LGMSNRDFL", -2.1, 70.0]], got
    # CLI of the tool (unmodified command line), rounded as shipped, on test.fasta (tool's own test vector)
    fasta = os.path.join(tool_dir, "test.fasta")
    for method, allele in (("comblib", "HLA-DRB1*01:01"), ("sturniolo", "HLA-DRB1*03:01")):
        for r in run_cli(tool_dir, method, allele, fasta):
            real.append({"kind": "cli", "method": "comblib" if method == "comblib" else "tepitope", "allele": allele[4:], "start": int(r["start"]),
                         "end": int(r["end"]), "length": int(r["length"]), "peptide": r["peptide"], "core": r["core_peptide"],
                         "score": float(r.get("ic50", r.get("score"))), "percentile": float(r["percentile_rank"]),
                         "adjusted": float(r["adjusted_rank"])})
    write_jsonl(os.path.join(args.out_dir, "iedb_mhcii_real_outputs.jsonl"), real)
    print("wrote", args.out_dir, "synthetic rows", len(rows), "real rows", len(real))


def tep_comb(flat):
    return {"matrix": {a: tuple([0.0] * 9) for a in flat}, "geomean": "100.0", "intercept": 0.0, "slope": 1.0}


def cmd_pack(args):
    tool_dir = prepare_tool(args.tool_dir)
    mods = import_tool(tool_dir)
    mp = mods[0]
    with open(os.path.join(tool_dir, "methods/mhcii-comblib-predictor/mhcii_comblib_predictor/comblib_predictor_data_pre_2016-02-12.p"), "rb") as f:
        cdata = pickle.load(f)
    with open(os.path.join(tool_dir, "methods/mhcii-tepitope-predictor/mhcii_tepitope_predictor/tepitope_predictor_data_2016-01-29.p"), "rb") as f:
        tdata = pickle.load(f)
    want = set(args.alleles.split(",")) if args.alleles else None
    lines = [json.dumps({"kind": "header", "format": PACK_FORMAT, "version": 1, "source": "IEDB_MHC_II-3.1.12",
                         "licence": "Non-Profit OSL 3.0 (IEDB/LIAI); do not redistribute under another licence"},
                        sort_keys=True, separators=(",", ":"))]
    cpd = mp.mhcii_comblib_percentile_manager.score_distributions
    tpd = mp.mhcii_tepitope_percentile_manager.score_distributions
    for a in sorted(tdata):
        if want and a not in want:
            continue
        lines.append(json.dumps({"kind": "model", "method": "tepitope", "allele": a, "matrix": {k: list(v) for k, v in tdata[a].items()}},
                                sort_keys=True, separators=(",", ":")))
        for L in range(11, 31):
            lines.append(json.dumps({"kind": "percentiles", "method": "tepitope", "allele": a, "length": L, "scores": tpd[("tepitope", a, L)]},
                                    sort_keys=True, separators=(",", ":")))
    for a in sorted(cdata):
        if want and a not in want:
            continue
        d = cdata[a]
        lines.append(json.dumps({"kind": "model", "method": "comblib", "allele": a, "matrix": {k: list(v) for k, v in d["matrix"].items()},
                                 "geomean": float(d["geomean"]), "intercept": d["intercept"], "slope": d["slope"]},
                                sort_keys=True, separators=(",", ":")))
        for L in range(11, 31):
            lines.append(json.dumps({"kind": "percentiles", "method": "comblib", "allele": a, "length": L, "scores": cpd[("comblib", a, L)]},
                                    sort_keys=True, separators=(",", ":")))
    body = "".join(l + "\n" for l in lines).encode("utf-8")
    foot = json.dumps({"kind": "footer", "sha256": hashlib.sha256(body).hexdigest()}, sort_keys=True, separators=(",", ":"))
    with open(args.out, "wb") as f:
        f.write(body + (foot + "\n").encode("utf-8"))
    print("wrote", args.out, len(lines) + 1, "lines")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("corpus")
    c.add_argument("out_dir")
    c.add_argument("--tool-dir")
    c.set_defaults(fn=cmd_corpus)
    p = sub.add_parser("pack")
    p.add_argument("out")
    p.add_argument("--tool-dir")
    p.add_argument("--alleles")
    p.set_defaults(fn=cmd_pack)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
