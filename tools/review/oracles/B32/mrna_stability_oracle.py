#!/usr/bin/env python3
"""MRNA-STABILITY-001 oracle (independent of the C# code).

Reference for the structure-based mRNA degradation-risk estimate (research-grade, alpha, not for clinical or diagnostic use):
  * DegScore 2.1 (Leppek et al. 2022, Nat Commun 13:1536, doi:10.1038/s41467-022-28776-w; code Wayment-Steele and Kim,
    github.com/eternagame/DegScore, MIT licence, Zenodo 10.5281/zenodo.7130659): ridge-regression per-nucleotide degradation
    score from sequence + bpRNA loop type in a +-12 nt window, sum over nucleotides, est_k_deg = m*degscore + b,
    est_half_life = ln2 / est_k_deg (hours); mask_U=True zeroes the score at every U (pseudouridine mimic, Leppek Methods).
  * SUP / AUP (Wayment-Steele et al. 2021, Nucleic Acids Res 49:10604, doi:10.1093/nar/gkab764, Eq. 4 and 6):
    SUP = sum_i p_unpaired(i), p_unpaired(i) = 1 - sum_j p(i:j); AUP = SUP / N; k_cleavage = k_unpaired * N * AUP (Eq. 7).
  * AUP_init,14 = mean p_unpaired of the first 14 nt of the CDS inside the 5'UTR/CDS/3'UTR context.
The ORIGINAL TOOL is downloaded at run time (zip of github.com/eternagame/DegScore master; sha256 recorded) and executed unchanged
(its optional `arnie` import is absent: structures are passed in or come from ViennaRNA). ViennaRNA 2.8.0 python bindings supply the
MFE structure and the McCaskill partition function (default Turner 2004 parameters, 37 C, dangles=2): fc.mfe(), fc.pf(), fc.bpp().
Row kinds written to the corpus:
  meta       - versions, sha256 of the downloaded archive and files
  coeff      - the 250 DegScore 2.1 coefficients (window -12..+12 x [A,U,G,C,H,E,I,M,B,S]), intercept, k_deg_m, k_deg_b
  worked     - the README / test.py example GGGUUUCCC (((...)))
  loops      - the tool's own loop-type strings (E,H,I,B,M,S) for 11 hand-designed structures
  unit       - rows of the tool's shipped Eterna unit tests (every row: sequence, EternaFold structure, loop types, degscore per position,
               k_deg, half life; plain and mask_U) re-run through the tool's code here and checked equal to the shipped CSV
  short      - sequences of the tool's rand_seqs.csv folded here with ViennaRNA: MFE structure, loop types, DegScore (plain, mask_U),
               ensemble free energy, p_unpaired vector, SUP, AUP
  construct  - the 24 Nluc CDS designs of Leppek 2022 (tool's Demo/DEMO_24x.csv; published measured in-solution half-lives, CAI and
               the authors' Vienna SUP/AUP/first-14 SUP in HBB context) plus ViennaRNA 2.8.0 recomputation of the same quantities
  hand       - Wayment-Steele 2021 Table 1 rows (k_unpaired derived from the printed k_deg, N and AUP; half-life = ln2/k)
Usage:  python3 -I tools/review/oracles/B32/mrna_stability_oracle.py   (network: codeload.github.com; client name Seqeron-review/1.0;
        ViennaRNA 2.8.0 python bindings `RNA`, numpy; about 2 minutes)
Output: tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaStability/mrna_stability_oracle.jsonl.gz
"""
import ast, csv, gzip, hashlib, importlib.util, io, json, math, re, sys, tempfile, urllib.request, zipfile
from pathlib import Path
import numpy as np
import RNA

UA = {"User-Agent": "Seqeron-review/1.0"}
URL = "https://codeload.github.com/eternagame/DegScore/zip/refs/heads/master"
OUT = Path(__file__).resolve().parents[4] / "tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaStability/mrna_stability_oracle.jsonl.gz"
csv.field_size_limit(10**9)


def vienna(seq):
    """ViennaRNA 2.8.0: MFE structure + McCaskill pf -> (structure, mfe, ensemble G, p_unpaired list)."""
    fc = RNA.fold_compound(seq)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, g = fc.pf()
    bpp = fc.bpp()
    n = len(seq)
    pu = [1.0] * n
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            p = bpp[i][j]
            pu[i - 1] -= p
            pu[j - 1] -= p
    return ss, mfe, g, pu


def main():
    raw = urllib.request.urlopen(urllib.request.Request(URL, headers=UA), timeout=180).read()
    sha = hashlib.sha256(raw).hexdigest()
    work = Path(tempfile.mkdtemp(prefix="degscore_"))
    zipfile.ZipFile(io.BytesIO(raw)).extractall(work)
    root = work / "DegScore-master"
    sys.path.insert(0, str(root))
    spec = importlib.util.spec_from_file_location("DegScoreMod", root / "DegScore.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    DegScore = mod.DegScore
    rows = []
    rows.append({"kind": "meta", "vienna": RNA.__version__, "degscore_zip_sha256": sha, "numpy": np.__version__,
                 "DegScore.py_sha256": hashlib.sha256((root / "DegScore.py").read_bytes()).hexdigest(),
                 "assign_loop_type.py_sha256": hashlib.sha256((root / "assign_loop_type.py").read_bytes()).hexdigest(),
                 "source": URL})
    rows.append({"kind": "coeff", "coefficients": mod.coeffs_2_1, "intercept": 1.122, "k_deg_m": mod.k_deg_m, "k_deg_b": mod.k_deg_b,
                 "layout": "index = (offset+12)*10 + f, f in [A,U,G,C,H,E,I,M,B,S]"})

    def deg(seq, struct, mask):
        m = DegScore(seq, structure=struct, mask_U=mask)
        return {"degscore": float(m.degscore), "by_position": [float(x) for x in m.degscore_by_position],
                "k_deg": float(m.est_k_deg), "half_life": float(m.est_half_life), "loops": m.loop_assignments}

    # worked example (README / test.py)
    w = deg("GGGUUUCCC", "(((...)))", False)
    assert [round(x, 3) for x in w["by_position"]] == [0.17, 0.217, 0.511, 0.641, 0.714, 0.49, 0.347, 0.15, 0.643]
    wm = deg("GGGUUUCCC", "(((...)))", True)
    rows.append({"kind": "worked", "sequence": "GGGUUUCCC", "structure": "(((...)))", "plain": w, "masked": wm})

    # loop-type strings of the tool's own assign_loop_type.write_loop_assignments on hand-designed structures (E, H, I, B, M, S)
    alt = importlib.import_module("assign_loop_type")
    for st in ["(((...)))", ".((...)).", "((.(...)))", "(((..(((...)))..)))", "((..((...))..((...))..))", "((((...))).)",
               "(.(...)..)", "((...).(...))", "....", "(...)", "((...))...((...))"]:
        rows.append({"kind": "loops", "structure": st, "loops": alt.write_loop_assignments(st)})

    # shipped Eterna unit tests
    plain = list(csv.DictReader(open(root / "Eterna_unit_tests/Degscore_unit_tests.csv")))
    masked = list(csv.DictReader(open(root / "Eterna_unit_tests/Degscore_unit_tests_mask_U.csv")))
    assert len(plain) == len(masked), (len(plain), len(masked))
    for k, (p, m) in enumerate(zip(plain, masked)):
        assert p["sequence"] == m["sequence"] and p["structure"] == m["structure"]
        a, b = deg(p["sequence"], p["structure"], False), deg(p["sequence"], p["structure"], True)
        assert abs(a["degscore"] - float(p["degscore"])) < 1e-9 and a["loops"] == p["loop_assignments"], k
        assert abs(b["degscore"] - float(m["degscore"])) < 1e-9, k
        assert abs(a["half_life"] - float(p["est_half_life"])) < 1e-9, k
        if True:  # every shipped row is committed (the file has len(plain) rows) and verified above
            rows.append({"kind": "unit", "id": k, "sequence": p["sequence"], "structure": p["structure"],
                         "loops": a["loops"], "plain": a, "masked": b})
        # ViennaRNA recomputation of the same sequences
        if True:
            ss, mfe, g, pu = vienna(p["sequence"])
            va, vb = deg(p["sequence"], ss, False), deg(p["sequence"], ss, True)
            rows.append({"kind": "short", "id": k, "sequence": p["sequence"], "structure": ss, "mfe": mfe, "ensemble_g": g,
                         "punp": pu, "sup": sum(pu), "aup": sum(pu) / len(pu), "plain": va, "masked": vb})

    # 24 Nluc designs (Leppek 2022)
    for r in csv.DictReader(open(root / "Demo/DEMO_24x.csv")):
        cds, full = r["CDS_sequence"], r["sequence"]
        start = full.index(cds)
        ss, mfe, g, pu = vienna(cds)
        va, vb = deg(cds, ss, False), deg(cds, ss, True)
        ssf, mfef, gf, puf = vienna(full)
        rows.append({
            "kind": "construct", "title": r["Title"], "category": r["Category"], "cds": cds, "construct": full, "cds_start": start,
            "cds_len": len(cds), "published": {"half_life_h": float(r["half_life"]), "cai": float(r["CAI"]),
                                               "gc_pct": float(r["GC content"]), "vienna_aup_cds": float(r["AUP Vienna CDS"]),
                                               "vienna_sup_cds": float(r["SUP Vienna CDS"]), "vienna_dg_mfe_cds": float(r["dG(MFE) Vienna CDS"]),
                                               "vienna_dg_ens_cds": float(r["dG(ensemble) Vienna CDS"]),
                                               "vienna_sup_first14_in_hbb": float(r["SUP CDS first 14 Vienna HBB"]),
                                               "vienna_aup_hbb": float(r["AUP Vienna HBB"]), "mfe_struct_vienna_cds": r["MFE Struct Vienna CDS"],
                                               "mfe_struct_vienna_hbb": r["MFE Struct Vienna HBB"],
                                               "mfe_struct_eternafold_cds": r["MFE Struct EternaFold CDS"], "degscore_eternafold_cds": float(r["degscore CDS"])},
            "vienna": {"structure": ss, "mfe": mfe, "ensemble_g": g, "sup": sum(pu), "aup": sum(pu) / len(pu), "punp": [round(x, 8) for x in pu],
                       "plain": va, "masked": vb,
                       "construct_structure": ssf, "construct_sup_first14": sum(puf[start:start + 14]),
                       "construct_aup_init14": sum(puf[start:start + 14]) / 14, "construct_aup": sum(puf) / len(puf)}})

    # Wayment-Steele 2021 Table 1 (printed k_deg per molecule in 1e-7 /min, N, AUP, half-life in days)
    for name, n, aup, k7, days in [("cold chain", 4000, 0.4, 5.1, 941), ("cold chain SAM RNA", 12000, 0.4, 15.3, 314),
                                   ("cold chain pKa shift", 4000, 0.4, 470, 10.2), ("temperature excursion", 4000, 0.4, 890, 5.4),
                                   ("manufacturing IVT", 4000, 0.4, 57000, 0.084), ("physiological", 4000, 0.4, 2000, 2.4)]:
        k = k7 * 1e-7
        rows.append({"kind": "hand", "condition": name, "n": n, "aup": aup, "k_deg_per_min": k, "printed_half_life_days": days,
                     "k_unpaired_per_nt_per_min": k / (n * aup), "half_life_days": math.log(2) / k / 60 / 24})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(OUT, "wt", encoding="utf-8", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    print("rows", len(rows), "bytes", OUT.stat().st_size)


if __name__ == "__main__":
    main()
