#!/usr/bin/env python3
"""ONCO-IMMUNOGEN-001 oracle: neoepitope immunogenicity features (research-grade, alpha, not for clinical or diagnostic use).

What it computes (every number is produced by this script, never by the C# code - it is independent of the C# code):
  * best gapless local BLOSUM62 alignment score |s,e|  (Luksza 2017 Methods: "gapless alignment ... BLOSUM62")
  * foreignness / TCR-recognition probability R = sum_e exp(-k(a-|s,e|)) / (1 + sum_e exp(-k(a-|s,e|)))
    a = 26, k = 4.86936 (Luksza 2017 Nature 551:517; code default of NeoPredPipe NeoAlign.computeR and
    antigen.garnish foreignness_score; the paper rounds k to 4.87).  Wells 2020 Cell calls R "foreignness".
  * dissimilarity to the self-proteome = 1 - R_self, a = 32, same k (Richman 2019 Cell Syst 9:375, antigen.garnish
    dissimilarity_score), alignments shorter than 6 residues dropped (Richman 2019 "a length of 6 was set as a minimum").
  * MHC amplitude A = (Kd_wt/Kd_mut) * 1/(1 + 0.0003*Kd_wt)   (Luksza 2017, pseudocount eps/[L] = 0.0003; the same
    expression is "DAI" in antigen.garnish) and the NeoPredPipe pseudocount form (Neoantigen.correctWT, exact).
  * Duan 2014 DAI = score_mut - score_wt, Wells 2020 agretopicity = IC50_mut / IC50_wt,
    Bjerregaard 2017 improved-binding ratio = rank_wt / rank_mut (>= 1.2).
  * Luksza 2017 anchor rule (hydrophobic WT residue required at positions 2 and 9; hydrophobic set of NeoPredPipe).
  * Shen et al. 2012 string kernel K^3 (arXiv:1205.6031), correlation-normalised, with BLOSUM62-2 = Shen Table 8
    (verified against Q/(p p) of the BLAST BLOSUM62 joint probabilities: max abs diff 4.97e-5 = 4-decimal rounding),
    the "kernel similarity measure" used by Bjerregaard 2017 (beta not reported there; Shen's beta_peptide = 0.11387).
  * the gapped Smith-Waterman score (Biopython pairwise2.localds, gap_open -11, gap_extend -1, as NeoPredPipe
    NeoAlign.align and Luksza 2022 align_neoantigens_to_IEDB.py) for the documented gapless-vs-gapped comparison.

Reference implementations read (transcribed as formulas, no code is copied): MathOnco/NeoPredPipe (NeoAlign.py,
NeoClass.py; LGPL-3.0), LukszaLab/NeoantigenEditing (compute_fitness.py compute_R), immune-health/antigen.garnish
(foreignness_score, dissimilarity_score, DAI; licence forbids redistribution of derivative works: nothing of it is
embedded, only the published formulas / constants are used).

Reference epitope set: 20 IEDB epitopes (CC BY 4.0, IEDB epitope id kept) taken from the IEDB FASTA shipped with
LukszaLab/NeoantigenEditing (data/iedb.fasta, IEDB download of Jan 2022); self set: synthetic, declared as such.
Environment of the committed run: Python 3.13, biopython 1.89, numpy 2.5.

usage:
  python3 immunogenicity_oracle.py --out DIR      # writes DIR/immunogenicity_oracle.jsonl (then gzip -n it)
  python3 immunogenicity_oracle.py --out DIR --iedb-fasta iedb.fasta   # also asserts the 20 epitopes are in the FASTA
"""
import argparse
import itertools
import json
import math
import random
import sys
import warnings

from Bio.Align import substitution_matrices

warnings.filterwarnings("ignore")
from Bio import pairwise2  # noqa: E402  (deprecated, still shipped by Biopython 1.89; what the reference code uses)

B62 = substitution_matrices.load("BLOSUM62")
A_LUKSZA, K_LUKSZA = 26.0, 4.86936
A_SELF = 32.0
EPS = 0.0003
HYDROPHOBIC = "AILMFWYV"
SHEN_BETA = 0.11387
SHEN_ORDER = "ARNDCQEGHILKMFPSTWYV"
SHEN_B62_2 = [[3.9029, 0.6127, 0.5883, 0.5446, 0.868, 0.7568, 0.7413, 1.0569, 0.5694, 0.6325, 0.6019, 0.7754, 0.7232, 0.4649, 0.7541, 1.4721, 0.9844, 0.4165, 0.5426, 0.9365], [0.6127, 6.6656, 0.8586, 0.5732, 0.3089, 1.4058, 0.9608, 0.45, 0.917, 0.3548, 0.4739, 2.0768, 0.6226, 0.3807, 0.4815, 0.7672, 0.6778, 0.3951, 0.556, 0.4201], [0.5883, 0.8586, 7.0941, 1.5539, 0.3978, 1.0006, 0.9113, 0.8637, 1.222, 0.3279, 0.31, 0.9398, 0.4745, 0.3543, 0.4999, 1.2315, 0.9842, 0.2778, 0.486, 0.369], [0.5446, 0.5732, 1.5539, 7.3979, 0.3015, 0.8971, 1.6878, 0.6343, 0.6786, 0.339, 0.2866, 0.7841, 0.3465, 0.299, 0.5987, 0.9135, 0.6948, 0.2321, 0.3457, 0.3365], [0.868, 0.3089, 0.3978, 0.3015, 19.5766, 0.3658, 0.2859, 0.4204, 0.355, 0.6535, 0.6423, 0.3491, 0.6114, 0.439, 0.3796, 0.7384, 0.7406, 0.45, 0.4342, 0.7558], [0.7568, 1.4058, 1.0006, 0.8971, 0.3658, 6.2444, 1.9017, 0.5386, 1.168, 0.3829, 0.4773, 1.5543, 0.8643, 0.334, 0.6413, 0.9656, 0.7913, 0.5094, 0.6111, 0.4668], [0.7413, 0.9608, 0.9113, 1.6878, 0.2859, 1.9017, 5.4695, 0.4813, 0.96, 0.3305, 0.3729, 1.3083, 0.5003, 0.3307, 0.6792, 0.9504, 0.7414, 0.3743, 0.4965, 0.4289], [1.0569, 0.45, 0.8637, 0.6343, 0.4204, 0.5386, 0.4813, 6.8763, 0.493, 0.275, 0.2845, 0.5889, 0.3955, 0.3406, 0.4774, 0.9036, 0.5793, 0.4217, 0.3487, 0.337], [0.5694, 0.917, 1.222, 0.6786, 0.355, 1.168, 0.96, 0.493, 13.506, 0.3263, 0.3807, 0.7789, 0.5841, 0.652, 0.4729, 0.7367, 0.5575, 0.4441, 1.7979, 0.3394], [0.6325, 0.3548, 0.3279, 0.339, 0.6535, 0.3829, 0.3305, 0.275, 0.3263, 3.9979, 1.6944, 0.3964, 1.4777, 0.9458, 0.3847, 0.4432, 0.7798, 0.4089, 0.6304, 2.4175], [0.6019, 0.4739, 0.31, 0.2866, 0.6423, 0.4773, 0.3729, 0.2845, 0.3807, 1.6944, 3.7966, 0.4283, 1.9943, 1.1546, 0.3711, 0.4289, 0.6603, 0.568, 0.6921, 1.3142], [0.7754, 2.0768, 0.9398, 0.7841, 0.3491, 1.5543, 1.3083, 0.5889, 0.7789, 0.3964, 0.4283, 4.7643, 0.6253, 0.344, 0.7038, 0.9319, 0.7929, 0.3589, 0.5322, 0.4565], [0.7232, 0.6226, 0.4745, 0.3465, 0.6114, 0.8643, 0.5003, 0.3955, 0.5841, 1.4777, 1.9943, 0.6253, 6.4815, 1.0044, 0.4239, 0.5986, 0.7938, 0.6103, 0.7084, 1.2689], [0.4649, 0.3807, 0.3543, 0.299, 0.439, 0.334, 0.3307, 0.3406, 0.652, 0.9458, 1.1546, 0.344, 1.0044, 8.1288, 0.2874, 0.44, 0.4817, 1.3744, 2.7694, 0.7451], [0.7541, 0.4815, 0.4999, 0.5987, 0.3796, 0.6413, 0.6792, 0.4774, 0.4729, 0.3847, 0.3711, 0.7038, 0.4239, 0.2874, 12.8375, 0.7555, 0.6889, 0.2818, 0.3635, 0.4431], [1.4721, 0.7672, 1.2315, 0.9135, 0.7384, 0.9656, 0.9504, 0.9036, 0.7367, 0.4432, 0.4289, 0.9319, 0.5986, 0.44, 0.7555, 3.8428, 1.6139, 0.3853, 0.5575, 0.5652], [0.9844, 0.6778, 0.9842, 0.6948, 0.7406, 0.7913, 0.7414, 0.5793, 0.5575, 0.7798, 0.6603, 0.7929, 0.7938, 0.4817, 0.6889, 1.6139, 4.8321, 0.4309, 0.5732, 0.9809], [0.4165, 0.3951, 0.2778, 0.2321, 0.45, 0.5094, 0.3743, 0.4217, 0.4441, 0.4089, 0.568, 0.3589, 0.6103, 1.3744, 0.2818, 0.3853, 0.4309, 38.1078, 2.1098, 0.3745], [0.5426, 0.556, 0.486, 0.3457, 0.4342, 0.6111, 0.4965, 0.3487, 1.7979, 0.6304, 0.6921, 0.5322, 0.7084, 2.7694, 0.3635, 0.5575, 0.5732, 2.1098, 9.8322, 0.658], [0.9365, 0.4201, 0.369, 0.3365, 0.7558, 0.4668, 0.4289, 0.337, 0.3394, 2.4175, 1.3142, 0.4565, 1.2689, 0.7451, 0.4431, 0.5652, 0.9809, 0.3745, 0.658, 3.6922]]
EPITOPES = [[20354, "GILGFVFTL"], [20788, "GLCTLVAML"], [32208, "KLVALGINAV"], [44920, "NLVPMVATV"], [1309147, "YLQPRTFLL"], [3094, "AMGDAGGYK"], [185260, "QLAKRFSRG"], [29287, "IVGGVYLLPR"], [1330485, "IIWVATEGA"], [149115, "SVRARLLSR"], [37140, "LLDAHIPQL"], [1313129, "LYLYALVYF"], [14198, "ESLKTFEQVTE"], [37074, "LLACAGLAYK"], [492999, "LLHDRQHSI"], [64404, "TINYTIFK"], [1318163, "HSYFTSDYY"], [1327923, "YENQKLIANQF"], [37104, "LLAQFTSAI"], [37536, "LLLNCLWSV"]]   # (IEDB epitope id, peptide)
SELF = ["HIPDLVMKGILGFEFHEANTDCRMVQ", "ELMKQFMRGILCFVFTHQDGILEHKG", "YSQTRKADGIAGFYFTLEGWVWIYFC", "IQRDINLMMKTAEIAKVYHCGPWCMW", "PPFCGECHMKTAQIAKKLNVEPMAVS", "MHCIVDDTMKTATIAKQIRHCQVFNN", "RTWVILALLGDTVQRKNLPCCYRLTH", "PCKPMWEGLGDALFRKWLWPEFTDVK", "PQTSTQFYLMDAGQRGWLATIIHRSY", "TNQCTECRVRSLVWYDIPIGDRVHAI", "IHQPGDEFQRSTVLYANLPNPIMLNI", "EDESQIIYQRPTVEYACWWHPFNFVN", "PKKWWWWWKKP"]   # synthetic self-proteome stand-in (declared synthetic)


def score(a, b):
    return int(B62[a][b])


def best_ungapped(q, s):
    """max-scoring gapless local alignment (all diagonals, all segments); ties -> longest. Returns (score, length)."""
    best = (0, 0)
    for qi in range(len(q)):
        for sj in range(len(s)):
            run = 0
            for l in range(1, min(len(q) - qi, len(s) - sj) + 1):
                run += score(q[qi + l - 1], s[sj + l - 1])
                if (run, l) > best:
                    best = (run, l)
    return best


def sw_gapped(q, s):
    r = pairwise2.align.localds(q, s, B62, -11, -1, score_only=True)
    return float(r) if r else 0.0


def logsumexp(v):
    m = max(v)
    return m + math.log(sum(math.exp(x - m) for x in v))


def recognition(scores, a, k):
    """R = Gb/(1+Gb), Gb = sum exp(-k(a-s)); 0 for no alignment (NeoPredPipe getR; antigen.garnish)."""
    if not scores:
        return 0.0
    lgb = logsumexp([-k * (a - s) for s in scores])
    lz = logsumexp([-k * (a - s) for s in scores] + [0.0])
    return math.exp(lgb - lz)


def per_subject_scores(pep, subjects, min_len=0):
    out = []
    for sub in subjects:
        sc, ln = best_ungapped(pep, sub)
        if sc > 0 and ln >= min_len:
            out.append(sc)
    return out


def amplitude_paper(kd_mut, kd_wt, pc=EPS):
    return (kd_wt / kd_mut) * 1.0 / (1.0 + pc * kd_wt)


def amplitude_neopredpipe(kd_mut, kd_wt, eps=EPS, w=1.0, m=1.0):
    prb = w / (w + kd_wt) + eps
    pru = kd_wt / (w + kd_wt) + eps
    z = 1 + 2 * eps
    return m / kd_mut * ((pru / z) / (prb / z))


def anchor_weight(wt, mut):
    """Luksza 2017: neoantigens whose mutated WT residue is non-hydrophobic at position 2 or 9 (1-based) are excluded."""
    pos = [i for i in range(len(wt)) if wt[i] != mut[i]][0] + 1
    return 0 if (wt[pos - 1] not in HYDROPHOBIC and pos in (2, 9)) else 1


def shen_k1(x, y):
    return SHEN_B62_2[SHEN_ORDER.index(x)][SHEN_ORDER.index(y)] ** SHEN_BETA


def shen_k3(f, g):
    tot = 0.0
    for k in range(1, min(len(f), len(g)) + 1):
        for i in range(len(f) - k + 1):
            for j in range(len(g) - k + 1):
                p = 1.0
                for t in range(k):
                    p *= shen_k1(f[i + t], g[j + t])
                tot += p
    return tot


def shen_sim(f, g):
    return shen_k3(f, g) / math.sqrt(shen_k3(f, f) * shen_k3(g, g))


def rows():
    aa20 = "ARNDCQEGHILKMFPSTWYV"
    yield {"kind": "blosum62", "order": aa20, "matrix": [[score(x, y) for y in aa20] for x in aa20]}
    eps_seq = [e[1] for e in EPITOPES]
    # 1. alignment score table: gapless vs gapped
    probes = ["GILGFVFTL", "GILGFVFTM", "NLVPMVATV", "NLVPMVAAV", "KLVALGINAV", "YLQPRTFLL", "AAAAAAAAA", "WWWWWWWWW", "CCCCCCCC", "LLAQFTSAV", "SIINFEKL", "ESLKTFEQVTE", "TINYTIFKA"]
    for p in probes:
        for e_id, e in EPITOPES:
            sc, ln = best_ungapped(p, e)
            yield {"kind": "align", "peptide": p, "epitope_id": e_id, "epitope": e, "gapless": sc, "gapless_len": ln, "gapped_sw": sw_gapped(p, e)}
    for q, s in [("QLAKRFMSRG", "QLAKRFSRG"), ("QLAKRFSRG", "QLAKRFSRG"), ("AAAAAAAAA", "WWWWWWWWW"), ("ACDEF", "FEDCA")]:
        sc, ln = best_ungapped(q, s)
        yield {"kind": "align_pair", "query": q, "subject": s, "gapless": sc, "gapless_len": ln, "gapped_sw": sw_gapped(q, s)}
    # 2. foreignness R vs the epitope set
    for p in probes + ["YLQPRTFLF", "NLVPMVATVQ", "LLLNCLWSL",
                                 "FLWALLINAV", "NSCPMIAGV", "GSMGFLGTL", "YLQEITWLL", "KLVNLTINAN", "YNQARTFLN", "NLAAPGINAV"]:
        sc = per_subject_scores(p, eps_seq)
        yield {"kind": "foreignness", "peptide": p, "a": A_LUKSZA, "k": K_LUKSZA, "scores": sorted(sc, reverse=True)[:6],
               "n_positive": len(sc), "R": recognition(sc, A_LUKSZA, K_LUKSZA),
               "R_k487": recognition(sc, A_LUKSZA, 4.87), "max_score": max(sc) if sc else 0}
    # 3. dissimilarity to self set (synthetic), a = 32, min alignment length 6
    sets = {"full": SELF, "no_score35": [s for i, s in enumerate(SELF) if i not in (2, 5, 8, 11)]}
    for set_name, subjects in sets.items():
        for p in ["GILGFVFTL", "MKTAYIAKQ", "LGDAVQRGW", "QRSTVWYAC", "AWWWWWAAA", "HHHHHHHHH", "TAYIAKQRQ"]:
            sc = per_subject_scores(p, subjects, 6)
            r = recognition(sc, A_SELF, K_LUKSZA)
            sc0 = per_subject_scores(p, subjects, 0)
            yield {"kind": "dissimilarity", "self_set": set_name, "self": subjects, "peptide": p, "a": A_SELF, "k": K_LUKSZA, "min_len": 6,
                   "scores": sorted(sc, reverse=True), "R_self": r, "dissimilarity": 1.0 - r,
                   "dissimilarity_no_minlen": 1.0 - recognition(sc0, A_SELF, K_LUKSZA)}
    # 4. amplitude / agretopicity / DAI
    for kd_mut, kd_wt in [(50.0, 5000.0), (200.0, 400.0), (400.0, 40.0), (100.0, 100.0), (25.0, 40000.0), (1.0, 50000.0), (499.0, 1.0)]:
        yield {"kind": "amplitude", "kd_mut": kd_mut, "kd_wt": kd_wt, "A_paper": amplitude_paper(kd_mut, kd_wt),
               "A_uncorrected": kd_wt / kd_mut, "A_neopredpipe": amplitude_neopredpipe(kd_mut, kd_wt),
               "agretopicity_wells": kd_mut / kd_wt, "log_A": math.log(kd_wt / kd_mut)}
    for sm, sw in [(9.3, -2.3), (6.8, -4.7), (8.2, -5.2), (12.8, 1.2)]:     # Duan 2014 Table 5 rows (PWM scores)
        yield {"kind": "dai_duan", "score_mut": sm, "score_wt": sw, "dai": sm - sw}
    for rw, rm in [(1.2, 1.0), (1.19, 1.0), (2.0, 0.5), (0.5, 2.0)]:
        yield {"kind": "bjerregaard_ratio", "rank_wt": rw, "rank_mut": rm, "ratio": rw / rm, "improved": rw / rm >= 1.2}
    # 5. anchor rule
    for wt, mut in [("GILGFVFTL", "GALGFVFTL"), ("GILGFVFTL", "GIDGFVFTL"), ("GILGFVFTL", "GILGFVFTM"), ("GILGFVFTL", "GILGFVFTW"),
                    ("GDLGFVFTL", "GALGFVFTL"), ("GALGFVFTL", "GDLGFVFTL"), ("GILGFVFTD", "GILGFVFTL"), ("GILGFVFTL", "GILGFVFDL")]:
        yield {"kind": "anchor", "wt": wt, "mut": mut, "weight": anchor_weight(wt, mut)}
    # 6. Shen kernel similarity
    pairs = [("GILGFVFTL", "GILGFVFTL"), ("GILGFVFTL", "GILGFVFTM"), ("GILGFVFTL", "GALGFVFTL"), ("GILGFVFTL", "GILGAVFTL"),
             ("GILGFVFTL", "NLVPMVATV"), ("AAAAA", "AAAAA"), ("AKLMNPQRS", "AKLMNPQRT"), ("ACDEFGHIK", "KIHGFEDCA"), ("SIINFEKL", "SIINFEKL"),
             ("SIINFEKL", "SIYNFEKL")]
    for f, g in pairs:
        yield {"kind": "shen_kernel", "f": f, "g": g, "beta": SHEN_BETA, "k3_ff": shen_k3(f, f), "k3_fg": shen_k3(f, g), "similarity": shen_sim(f, g)}
    yield {"kind": "shen_kernel_beta", "f": "GILGFVFTL", "g": "GALGFVFTL", "beta": 1.0, "similarity": None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--iedb-fasta")
    a = ap.parse_args()
    if a.iedb_fasta:
        txt = open(a.iedb_fasta).read().split("\n")
        have = {(int(txt[i][1:].split("|")[0]), txt[i + 1]) for i in range(0, len(txt) - 1, 2) if txt[i].startswith(">")}
        missing = [e for e in EPITOPES if tuple(e) not in have]
        assert not missing, missing
    global SHEN_BETA
    out = []
    for r in rows():
        if r["kind"] == "shen_kernel_beta":
            SHEN_BETA = 1.0
            r["similarity"] = shen_sim(r["f"], r["g"])
            SHEN_BETA = 0.11387
        out.append(r)
    with open(a.out + "/immunogenicity_oracle.jsonl", "w") as fh:
        for r in out:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    print(len(out), "rows")


if __name__ == "__main__":
    main()
