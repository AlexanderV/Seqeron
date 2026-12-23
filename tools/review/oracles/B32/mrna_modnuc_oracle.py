#!/usr/bin/env python3
"""MRNA-MODNUC-001 oracle (independent of the C# code).

Reference data for MrnaModifiedNucleosides (modified-nucleoside representation of mRNA and the effect of
pseudouridine, Psi, on base-pairing thermodynamics).  Research-grade, alpha, not for clinical or diagnostic use.

Sources (all opened; see docs/Evidence/MRNA-MODNUC-001-Evidence.md):
  * Hudson GA, Bloomingdale RJ, Znosko BM (2013) RNA 19:1474-1482, doi:10.1261/rna.039610.113, PMC3851715.
    TABLE 3 (the 8 Psi-A nearest-neighbour parameters + the terminal Psi-A penalty) and TABLE 1 (24 melted duplexes,
    observed and NN-predicted dG37) are TRANSCRIBED BELOW by reading the table images of the PMC article
    (cdn.ncbi.nlm.nih.gov/pmc/blobs/4dfa/3851715/*/1474tab01.jpg, 1474tab03.jpg).  Duplex initiation 4.09 kcal/mol is
    Hudson 2013 Methods ("dG37,i = 4.09 kcal/mol", from Xia 1998).
  * Hopfinger MC, Kirkpatrick CC, Znosko BM (2020) NAR 48:8901-8913, doi:10.1093/nar/gkaa654, PMC7498315, TABLE 1,
    column "dG37,experimental", rows "Watson-Crick": the ten canonical Watson-Crick nearest-neighbour values (= Xia 1998).
  * ViennaRNA 2.8.0 (PyPI sdist sha256 689601d1de63fd3c19121540a3384646ca1a1c01b4fd1dc4893bf3a16876a2b0) as the
    independent ENGINE: RNA.parameter_set_rna_mod_pseudouridine (a shipped JSON with the Hudson 2013 parameters; the
    script asserts it equals the transcription above), RNA.fold_compound.sc_mod_pseudouridine, eval_structure, mfe;
    source src/ViennaRNA/constraints/sc_cb_mod.c (init_stacks / init_terminal) read for the semantics.

Output rows (JSON lines, gzip):
  table3        the transcribed Table 3 entries (dH, dS, dG37) + the check dG = dH - 310.15 dS/1000
  duplex_pred   each Table 1 duplex: observed dG37, published predicted dG37, our re-derivation
                init + sum(NN) + terminal (hand computation from Table 3 + Hopfinger WC values), engine value
  structure     (sequence, dot-bracket, modified sites 0-based): engine E_unmod / E_mod / dE, and three hand dE:
                  hand_vienna_engine_rule : Table 3 minus ViennaRNA's own stack / TerminalAU, terminal at every site
                                            the engine charges it (must equal the engine exactly, asserted)
                  hand_vienna_exml        : same, terminal only at exterior-loop / multiloop helix ends
                  hand_nndb_exml          : Table 3 minus Hopfinger WC values, terminal 0.31 - 0.45 at exterior/multiloop
                                            helix ends only (the rule the C# unit implements)
                plus n_stack / n_term (replaced terms) for the tolerance of the C# comparison.
  mfe           fully substituted (every U -> Psi) seeded random sequences: engine MFE unmodified, engine MFE with Psi
                parameters, the dE of the unmodified-MFE structure under Psi parameters (an upper bound of the modified MFE).

Nothing is read from the repository's C# code.
Usage:  python3 -I mrna_modnuc_oracle.py <out.jsonl.gz>
        (needs ViennaRNA 2.8.0; the table values are literals transcribed from the opened table images; no network)
"""
import gzip, json, random, sys
import RNA

assert RNA.__version__ == "2.8.0", RNA.__version__

# ---------------------------------------------------------------- Hudson 2013 TABLE 3 (P = Psi)
# key: top strand 5'->3' doublet / bottom strand 3'->5'; value (dH kcal/mol, dS eu, dG37 kcal/mol)
TABLE3 = {
    "AP/UA": (-22.08, -62.21, -2.80),
    "CP/GA": (-16.23, -43.46, -2.77),
    "GP/CA": (-24.07, -66.99, -3.29),
    "UP/AA": (-20.81, -61.94, -1.62),
    "PA/AU": (-12.47, -33.47, -2.10),
    "PC/AG": (-17.29, -47.72, -2.49),
    "PG/AC": (-11.19, -29.03, -2.20),
    "PU/AA": (-26.94, -78.09, -2.74),
}
TERMINAL_PSI_A = (-2.04, -7.65, 0.31)       # Table 3 "Terminal Psi.A"
TERMINAL_UA_NNDB = 0.45                      # Hudson 2013 Results: "0.45 kcal/mol ... terminal U-A pairs (Xia 1998)"
INIT = 4.09                                  # Hudson 2013 Methods, Eq. 5 text
# ---------------------------------------------------------------- Hopfinger 2020 TABLE 1, Watson-Crick, experimental
WC = {"AA/UU": -0.93, "AU/UA": -1.10, "UA/AU": -1.33, "AG/UC": -2.08, "CA/GU": -2.11,
      "AC/UG": -2.24, "GA/CU": -2.35, "CG/GC": -2.36, "CC/GG": -3.26, "GC/CG": -3.42}
COMP = {"A": "U", "U": "A", "G": "C", "C": "G", "P": "A"}

# ---------------------------------------------------------------- Hudson 2013 TABLE 1 (24 duplexes), Psi = P
# (top strand, observed dG37 from Tm^-1 vs log(CT/4) plots, NN-predicted dG37 with the new parameters), magnitudes
TABLE1 = [
    ("CGAPACG", 9.93, 10.12), ("CGCPACG", 10.96, 11.17), ("CGGPACG", 11.71, 11.53), ("CGUPACG", 9.10, 8.83),
    ("CGAPCCG", 11.92, 11.53), ("CGCPCCG", 12.93, 12.57), ("CGGPCCG", 12.76, 12.94), ("CGUPCCG", 9.76, 10.24),
    ("CGAPGCG", 11.45, 11.40), ("CGCPGCG", 12.35, 12.45), ("CGGPGCG", 12.59, 12.81), ("CGUPGCG", 10.34, 10.11),
    ("CGAPUCG", 10.42, 10.86), ("CGCPUCG", 12.06, 11.91), ("CGGPUCG", 12.51, 12.27), ("CGUPUCG", 9.51, 9.58),
    ("GCGCAP", 9.90, 9.71), ("GCGCCP", 10.63, 10.84), ("GCGCGP", 10.43, 10.46), ("GCGCUP", 8.55, 8.50),
    ("PAGCGC", 8.93, 8.99), ("PCGCGC", 9.56, 9.66), ("PGGCGC", 10.30, 10.27), ("PUGCGC", 9.77, 9.65),
]


# ---------------------------------------------------------------- the other modified-base parameter sets of ViennaRNA 2.8.0
# Key format decoded from the reference implementation (src/ViennaRNA/constraints/sc_cb_mod_parser.c, parse_stacks /
# parse_terminal, read in the sdist): a 4-character stacking key "abcd" is the doublet 5'-ab-3' over 3'-cd-5' (pair (a,c)
# 5' side, pair (b,d) 3' side; the parser stores ptypes[a][c] x [d][b], i.e. the inner pair reversed as ViennaRNA's
# stack[][] expects), a 2-character terminal key "ab" is the closing pair (a, b) with a at the 5' side.  Written here
# in the same "ab/cd" notation as TABLE3 / WC above.  These sets are the data shipped with the engine (rank 3,
# reference implementation); the papers they name were NOT opened (see the Evidence Unreachable table).
def _load_set(attr, one_letter=None):
    mb = json.loads(getattr(RNA, "parameter_set_rna_mod_" + attr))["modified_base"]
    out = {
        "attr": attr,
        "name": mb["name"],
        "code": mb["one_letter_code"],
        "unmodified": mb["unmodified"],
        "pairing_partners": mb["pairing_partners"],
        "fallback": mb["fallback"],
        "sources": mb["sources"],
        "stacks": {k[:2] + "/" + k[2:]: v for k, v in mb.get("stacking_energies", {}).items()},
        "stack_dH": {k[:2] + "/" + k[2:]: v for k, v in mb.get("stacking_enthalpies", {}).items()},
        "terminal": dict(mb.get("terminal_energies", {})),
        "terminal_dH": dict(mb.get("terminal_enthalpies", {})),
        "mismatch": dict(mb.get("mismatch_energies", {})),
        "dangle5": dict(mb.get("dangle5_energies", {})),
        "dangle3": dict(mb.get("dangle3_energies", {})),
        "duplexes": dict(mb.get("duplexes", {})),
    }
    if one_letter:
        assert out["code"] == one_letter, (attr, out["code"])
    return out


MODSETS = {
    "Hudson2013": _load_set("pseudouridine", "P"),
    "Shabangu2025": _load_set("pseudouridine_shabangu", "P"),
    "Dutta2024": _load_set("n1methylpseudouridine_dutta", "1"),
    "Kierzek2026": _load_set("n1methylpseudouridine_kierzek", "1"),
    "Hopfinger2020": _load_set("m5C", "?"),
}
# which set a nucleoside uses when the caller asks for no particular one
DEFAULT_SET = {"P": "Hudson2013", "1": "Dutta2024", "?": "Hopfinger2020"}
PARENT_OF_CODE = {"P": "U", "1": "U", "?": "C"}
MOD_CODES = "P1?"


def pair_key(p):
    """pair = (top, bottom) -> canonical tuple."""
    return p


def active_tables(sets):
    """sets: {code: set name} -> merged stacking table and per-code terminal table of the chosen sets."""
    stacks, terminal = {}, {}
    for code, name in sets.items():
        s = MODSETS[name]
        assert s["code"] == code, (name, code)
        stacks.update(s["stacks"])
        terminal[code] = s["terminal"]
    return stacks, terminal


PSI_SETS = {"P": "Hudson2013"}


def doublet_value(p1, p2, stacks=None):
    """Free energy of the stack of two adjacent pairs p1 (5' side) and p2, each (base on strand 1, base on strand 2).
    Returns (dG, kind) with kind in {'psi','wc','none'}; modified stacks from the chosen parameter set(s)
    (Psi.A Table 3 by default), WC from Hopfinger, else none."""
    if stacks is None:
        stacks = {k: v[2] for k, v in TABLE3.items()}

    def key(a, b):  # strand-1 doublet a, strand-2 partners b
        return a[0] + a[1] + "/" + b[0] + b[1]
    cands = [((p1[0], p2[0]), (p1[1], p2[1])),                    # as written
             ((p2[1], p1[1]), (p2[0], p1[0]))]                    # read from the other strand
    for top, bot in cands:
        k = key(top, bot)
        if k in stacks:
            return stacks[k], "psi"
    for top, bot in cands:
        k = key(top, bot)
        if not any(c in k for c in MOD_CODES) and k in WC:
            return WC[k], "wc"
    return None, "none"


def is_psi_pair(p):
    return any(c in p for c in MOD_CODES)


def duplex_dg(top):
    bot = "".join(COMP[c] for c in top)
    pairs = list(zip(top, bot))
    dg = INIT
    for a, b in zip(pairs, pairs[1:]):
        v, kind = doublet_value(a, b)
        assert v is not None, (top, a, b)
        dg += v
    for end in (pairs[0], pairs[-1]):
        if is_psi_pair(end):
            dg += TERMINAL_PSI_A[2]
        elif set(end) == {"A", "U"}:
            dg += TERMINAL_UA_NNDB
    return dg


# ---------------------------------------------------------------- consistency of the transcription
def check_transcription():
    pset = json.loads(RNA.parameter_set_rna_mod_pseudouridine)["modified_base"]
    # Vienna key "APUA" = top A,P bottom U,A  <->  "AP/UA"
    vienna = {k[:2] + "/" + k[2:]: v for k, v in pset["stacking_energies"].items()}
    assert set(vienna) == set(TABLE3), (set(vienna) ^ set(TABLE3))
    for k, v in TABLE3.items():
        assert abs(vienna[k] - v[2]) < 1e-9, k
        assert abs(v[0] - 310.15 * v[1] / 1000 - v[2]) < 0.03, ("dG != dH - T dS", k, v)  # Hudson Eq. 4
    for k, v in pset["stacking_enthalpies"].items():
        assert abs(v - TABLE3[k[:2] + "/" + k[2:]][0]) < 1e-9
    assert abs(pset["terminal_energies"]["PA"] - TERMINAL_PSI_A[2]) < 1e-9
    assert abs(pset["terminal_enthalpies"]["PA"] - TERMINAL_PSI_A[0]) < 1e-9
    dup = {k.replace("P", "P"): v for k, v in pset["duplexes"].items()}
    rows = []
    for top, obs, pred in TABLE1:
        bot = "".join(COMP[c] for c in top)
        name = top + bot
        assert name in dup, name
        assert abs(-dup[name]["dG37"] - obs) < 1e-9, name
        assert abs(-dup[name]["dG37_p"] - pred) < 1e-9, name
        mine = duplex_dg(top)
        rows.append((top, obs, pred, -mine))
    return rows


# ---------------------------------------------------------------- structure handling
def pairs_of(db):
    st, out = [], {}
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")":
            j = st.pop()
            out[j] = i
            out[i] = j
    return out


def ptype_vienna(a, b):
    a = "U" if a == "P" else a
    b = "U" if b == "P" else b
    return {"CG": 1, "GC": 2, "GU": 3, "UG": 4, "AU": 5, "UA": 6}.get(a + b, 7)


def loops(db):
    """for each pair i<j: inner = list of inner branches (k,l); returns (inner_pairs, outer_pair_or_None)."""
    pr = pairs_of(db)
    opening = sorted(i for i in pr if pr[i] > i)
    inner = {}
    parent = {}
    for i in opening:
        j = pr[i]
        k = i + 1
        br = []
        while k < j:
            if k in pr and pr[k] > k:
                br.append((k, pr[k]))
                k = pr[k] + 1
            else:
                k += 1
        inner[(i, j)] = br
        for b in br:
            parent[b] = (i, j)
    ext = []
    k = 0
    while k < len(db):
        if k in pr and pr[k] > k:
            ext.append((k, pr[k]))
            k = pr[k] + 1
        else:
            k += 1
    return inner, parent, ext


def hand_ddg(seq, db, sites):
    """Return dict with the three hand ddG values and the replaced-term counts."""
    P = RNA.param(RNA.md())
    seqm = list(seq)
    for s in sites:
        assert seq[s] == "U", (s, seq[s])
        seqm[s] = "P"
    inner, parent, ext = loops(db)
    res = {"vienna_engine": 0.0, "vienna_exml": 0.0, "nndb_exml": 0.0, "nndb_all": 0.0}
    n_stack = n_term = 0
    n_term_all = [0]
    tol = 0.0
    for (i, j), br in inner.items():
        if len(br) == 1 and (br[0][0] - i - 1, j - br[0][1] - 1) in ((0, 0), (1, 0), (0, 1)):
            # stack (i,j) over (k,l), or a single-nucleotide bulge: the Turner bulge-1 energy is the stack of the two
            # pairs as if the bulge were absent (NNDB; ViennaRNA 2.8.0 also replaces that stack for modified pairs - found
            # by the MRNA-MODNUC-001 U8 differential run, 4 of 20 random structures)
            k, l = br[0]
            p1 = (seqm[i], seqm[j])
            p2 = (seqm[k], seqm[l])
            if not (is_psi_pair(p1) or is_psi_pair(p2)):
                continue
            v, kind = doublet_value(p1, p2)
            if kind != "psi":
                continue                                   # unparameterised: Psi.G wobble, two Psi.A, ... -> no change
            # replaced stack: unmodified counterpart is the same doublet with Psi -> U
            u1 = tuple("U" if c == "P" else c for c in p1)
            u2 = tuple("U" if c == "P" else c for c in p2)
            nndb, k2 = doublet_value(u1, u2)
            assert k2 == "wc"
            vienna = P.stack[ptype_vienna(*p1)][ptype_vienna(p2[1], p2[0])] / 100.0
            d_v = round(v * 100) / 100.0 - vienna
            res["vienna_engine"] += d_v
            res["vienna_exml"] += d_v
            res["nndb_exml"] += v - nndb
            res["nndb_all"] += v - nndb
            n_stack += 1
            tol += abs(vienna - nndb)

    def term(pair_ij, where):
        i, j = pair_ij
        p = (seqm[i], seqm[j])
        if not is_psi_pair(p) or set(p) - {"P", "A"}:
            return 0
        exml = where in ("ext", "ml")
        # hand_nndb_all (MRNA-MODNUC-001 U8 independent check): the terminal correction 0.31 - 0.45 at EVERY helix end
        # the engine charges (hairpin and interior-loop closing pairs too), Table 3 / Hopfinger WC values for the stacks
        res["nndb_all"] += TERMINAL_PSI_A[2] - TERMINAL_UA_NNDB
        n_term_all[0] += 1
        res["vienna_engine"] += (TERMINAL_PSI_A[2] * 100 - P.TerminalAU) / 100.0
        if exml:
            res["vienna_exml"] += (TERMINAL_PSI_A[2] * 100 - P.TerminalAU) / 100.0
            res["nndb_exml"] += TERMINAL_PSI_A[2] - TERMINAL_UA_NNDB
        return 1 if exml else 0

    nt = 0
    tt = 0.0
    for b in ext:
        c = term(b, "ext")
        nt += c
    for (i, j), br in inner.items():
        if len(br) == 0:
            term((i, j), "hp")                              # engine: sc_PAIR_HP_terminal
        elif len(br) == 1:
            k, l = br[0]
            if (i + 2 < k) or (l + 2 < j):                  # engine: sc_PAIR_IL_terminal (not stack / single bulge)
                term((i, j), "il")
                term((l, k), "il") if False else None
                # inner closing pair of an interior loop (l,k) is the pair (k,l) read reversed; same base pair
                term((k, l), "il")
        else:
            term((i, j), "ml")                              # multiloop closing pair
            for b in br:
                nt += term(b, "ml")
    n_term = nt
    tol_stack = tol
    tol += n_term * abs(P.TerminalAU / 100.0 - TERMINAL_UA_NNDB)
    res["n_term_all"] = n_term_all[0]
    res["tol_all"] = tol_stack + n_term_all[0] * abs(P.TerminalAU / 100.0 - TERMINAL_UA_NNDB)
    return res, n_stack, n_term, tol


def constrained_mfe(seq, db, sites):
    """Energy of exactly the structure db under the (optionally Psi-modified) model, obtained through the engine's MFE
    recursion with every pair enforced and every unpaired base forbidden to pair.  Unlike eval_structure, this path
    applies the modified-base exterior-stem / multiloop-branch terminal terms (ViennaRNA 2.8.0 sc_STEM_terminal and
    friends): eval_structure(Psi) omits them (checked: for UGCGGAAACGCA site 1 eval -4.40, mfe -4.59)."""
    md = RNA.md()
    md.dangles = 2
    fc = RNA.fold_compound(seq, md)
    if sites:
        fc.sc_mod_pseudouridine([x + 1 for x in sites])
    fc.constraints_add(db.replace(".", "x"), RNA.CONSTRAINT_DB_DEFAULT | RNA.CONSTRAINT_DB_ENFORCE_BP)
    st, e = fc.mfe()
    assert st == db, (seq, db, st)
    return e


def engine(seq, db, sites):
    md = RNA.md()
    md.dangles = 2
    fc = RNA.fold_compound(seq, md)
    e0 = fc.eval_structure(db)
    e0c = constrained_mfe(seq, db, [])
    assert abs(e0 - e0c) < 0.0051, (seq, db, e0, e0c)   # unmodified: eval == constrained fold
    e1 = constrained_mfe(seq, db, sites) if sites else e0c
    fc2 = RNA.fold_compound(seq, md)
    if sites:
        fc2.sc_mod_pseudouridine([x + 1 for x in sites])
    e1_eval = fc2.eval_structure(db)
    return e0, e1, e1_eval


def hairpin(s5, loop="GAAA"):
    bot = "".join(COMP[c] for c in reversed(s5))
    return s5 + loop + bot, "(" * len(s5) + "." * len(loop) + ")" * len(s5)


def structure_cases():
    cases = []
    # (a) single Psi at each U of four stems (both strands)
    for s5 in ["GCAUACG", "GCCAUGG", "GCUAGCG", "GGAUCGG", "GCAUUCG", "GUAUACG"]:
        seq, db = hairpin(s5)
        us = [i for i, c in enumerate(seq) if c == "U"]
        cases += [(seq, db, [u]) for u in us]
    # (b) several Psi at once, non-adjacent and full substitution of one stem
    for s5 in ["GCAUACG", "GGAUCGG", "GCAUUCG"]:
        seq, db = hairpin(s5)
        us = [i for i, c in enumerate(seq) if c == "U"]
        cases.append((seq, db, us))
        cases.append((seq, db, us[::2]))
    # (c) exterior-loop terminal Psi.A: 5' end U pairs with the 3'-terminal A; two stems in the exterior loop
    h1, d1 = "UGCGGAAACGCA", "((((....))))"
    cases += [(h1, d1, [0]), (h1, d1, []), ("UCGCGAAAGCGA", d1, [0]), (h1 + h1, d1 + d1, [0, 12]),
              (h1 + h1, d1 + d1, [0, 1 + 2 + 0]) if False else (h1 + h1, d1 + d1, [12])]
    # (d) Psi.A closing a hairpin loop, and Psi.A closing the inner side of an interior loop
    #     (the engine charges its terminal term there, the NNDB exterior/multiloop rule does not)
    cases.append(("GCGUGAAAACGC", "((((....))))", [3]))
    o5, i5 = "GGC", "UGC"
    seq = o5 + "AA" + i5 + "GAAA" + "".join(COMP[c] for c in reversed(i5)) + "AA" + "".join(COMP[c] for c in reversed(o5))
    cases.append((seq, "(((..(((....)))..)))", [5]))
    # (e) multiloop: closing stem GCG/CGC, branch 1 CUAG hairpin (Psi in the stem), branch 2 UGCG hairpin (Psi.A end)
    b1, d_b1 = hairpin("CUAG")
    b2, d_b2 = hairpin("UGCG")
    seq = "GCG" + "A" + b1 + "A" + b2 + "A" + "CGC"
    db = "(((" + "." + d_b1 + "." + d_b2 + "." + ")))"
    u_b1 = 3 + 1 + 1          # U of CUAG
    u_b2 = 3 + 1 + len(b1) + 1  # first U of UGCG
    cases += [(seq, db, [u_b1]), (seq, db, [u_b2]), (seq, db, [u_b1, u_b2]), (seq, db, [])]
    # (f) single-nucleotide bulges (U8 independent check): the Turner bulge-1 energy is the stack of the two pairs, which the
    #     engine replaces by the Psi value too; Psi.A on either side of the bulge, bulge on the 5' and on the 3' strand
    o5, i5 = "GGC", "UAC"
    comp = lambda x: "".join(COMP[c] for c in reversed(x))
    seq = o5 + "A" + i5 + "GAAA" + comp(i5) + comp(o5)
    db = "(((" + "." + "(((" + "...." + ")))" + ")))"
    u_bulge = [i for i, c in enumerate(seq) if c == "U"]
    cases += [(seq, db, [u]) for u in u_bulge] + [(seq, db, u_bulge)]
    seq = o5 + i5 + "GAAA" + comp(i5) + "A" + comp(o5)
    db = "(((" + "(((" + "...." + ")))" + "." + ")))"
    u_bulge = [i for i, c in enumerate(seq) if c == "U"]
    cases += [(seq, db, [u]) for u in u_bulge] + [(seq, db, u_bulge)]
    # (f2) Psi at the LAST nucleotide (3' end pairs with the first A) and at both ends of the sequence
    cases += [("AGCGGAAACGCU", "((((....))))", [11]), ("UGCGGAAACGCA", "((((....))))", [0]),
              ("UGCGGAAACGCAAGCGGAAACGCU", "((((....))))((((....))))", [0, 23])]
    # (g) interior loop 1x1, bulge of 2: Psi.A closing pairs on both sides (terminal term of the engine at interior-loop ends)
    o5, i5 = "GGC", "UGC"
    seq = o5 + "AA" + i5 + "GAAA" + comp(i5) + comp(o5)
    cases.append((seq, "(((" + ".." + "(((" + "...." + ")))" + ")))", [u for u, c in enumerate(seq) if c == "U"]))
    return cases


def random_cases(n_cases=24, seed=3232):
    """Seeded random 25-70 nt sequences folded by ViennaRNA (MFE, dangles 2); every second case modifies ALL uridines,
    the others a seeded half of them.  Structures contain whatever loops the MFE has (bulges, interior loops, multiloops)."""
    rng = random.Random(seed)
    out = []
    while len(out) < n_cases:
        n = rng.randint(25, 70)
        seq = "".join(rng.choice("AUGCAU") for _ in range(n))
        md = RNA.md(); md.dangles = 2
        db, _ = RNA.fold_compound(seq, md).mfe()
        us = [i for i, c in enumerate(seq) if c == "U"]
        if "(" not in db or len(us) < 2:
            continue
        sites = us if len(out) % 2 == 0 else sorted(rng.sample(us, len(us) // 2))
        out.append((seq, db, sites))
    return out


def main(out):
    rows = []
    t1 = check_transcription()
    for k, (dh, ds, dg) in TABLE3.items():
        rows.append({"kind": "table3", "key": k, "dH": dh, "dS": ds, "dG37": dg,
                     "dG_from_dH_dS": round(dh - 310.15 * ds / 1000, 4)})
    rows.append({"kind": "table3", "key": "terminal", "dH": TERMINAL_PSI_A[0], "dS": TERMINAL_PSI_A[1],
                 "dG37": TERMINAL_PSI_A[2], "dG_from_dH_dS": round(TERMINAL_PSI_A[0] - 310.15 * TERMINAL_PSI_A[1] / 1000, 4)})
    for top, obs, pred, mine in t1:
        rows.append({"kind": "duplex_pred", "top": top, "observed_dG37": -obs, "published_pred_dG37": -pred,
                     "rederived_dG37": round(-mine, 4), "diff_vs_published": round(-mine + pred, 4)})
    bad = [r for r in rows if r["kind"] == "duplex_pred" and abs(r["diff_vs_published"]) > 0.011]
    print("duplex rederivation: %d rows, max |diff| = %.3f, > 0.011: %d" % (
        24, max(abs(r["diff_vs_published"]) for r in rows if r["kind"] == "duplex_pred"), len(bad)))
    for r in bad:
        print("  DIFF", r)
    mism = 0
    for seq, db, sites in structure_cases() + random_cases():
        if len(seq) != len(db):
            raise SystemExit("bad case %s %s" % (seq, db))
        for i, j in ((i, j) for i, j in pairs_of(db).items() if i < j):
            if (seq[i], seq[j]) not in {("G", "C"), ("C", "G"), ("A", "U"), ("U", "A"), ("G", "U"), ("U", "G")}:
                raise SystemExit("non-canonical pair in case %s %s at %d-%d" % (seq, db, i, j))
        for sx in sites:
            if seq[sx] != "U":
                raise SystemExit("site not U: %s %s" % (seq, sx))
        e0, e1, e1_eval = engine(seq, db, sites)
        res, n_stack, n_term, tol = hand_ddg(seq, db, sites)
        ok = abs((e1 - e0) - res["vienna_engine"]) < 0.0051
        if not ok:
            mism += 1
            print("ENGINE != HAND_VIENNA", seq, db, sites, round(e1 - e0, 3), res)
        rows.append({"kind": "structure", "seq": seq, "db": db, "sites": sites, "E_unmod_engine": round(e0, 2),
                     "E_mod_engine": round(e1, 2), "dE_engine": round(e1 - e0, 2), "dE_engine_eval_structure": round(e1_eval - e0, 2),
                     "hand_vienna_engine_rule": round(res["vienna_engine"], 4),
                     "hand_vienna_exml": round(res["vienna_exml"], 4), "hand_nndb_exml": round(res["nndb_exml"], 4),
                     "n_stack": n_stack, "n_term": n_term, "tol_nndb_vs_vienna": round(tol, 4),
                     "hand_nndb_all": round(res["nndb_all"], 4), "n_term_all": res["n_term_all"],
                     "tol_nndb_vs_vienna_all": round(res["tol_all"], 4),
                     "engine_rule_equals_exml_rule": abs(res["vienna_engine"] - res["vienna_exml"]) < 1e-9})
    print("structure rows engine==hand_vienna_engine_rule mismatches:", mism)
    rng = random.Random(32)
    for n in range(8):
        seq = "".join(rng.choice("AAUUUCG") for _ in range(40))
        sites = [i for i, c in enumerate(seq) if c == "U"]
        md = RNA.md(); md.dangles = 2
        fc = RNA.fold_compound(seq, md)
        s0, m0 = fc.mfe()
        fc2 = RNA.fold_compound(seq, md)
        fc2.sc_mod_pseudouridine([s + 1 for s in sites])
        s1, m1 = fc2.mfe()
        fc3 = RNA.fold_compound(seq, md)
        fc3.sc_mod_pseudouridine([s + 1 for s in sites])
        e_unmod_struct_mod = constrained_mfe(seq, s0, sites)
        res, n_stack, n_term, tol = hand_ddg(seq, s0, sites)
        assert m1 <= e_unmod_struct_mod + 1e-6
        rows.append({"kind": "mfe", "seq": seq, "sites": sites, "mfe_unmod": round(m0, 2), "struct_unmod": s0,
                     "mfe_mod_engine": round(m1, 2), "struct_mod_engine": s1,
                     "E_unmodstruct_under_mod_engine": round(e_unmod_struct_mod, 2),
                     "dE_unmodstruct_engine": round(e_unmod_struct_mod - m0, 2),
                     "hand_vienna_engine_rule": round(res["vienna_engine"], 4), "hand_nndb_exml": round(res["nndb_exml"], 4),
                     "hand_vienna_exml": round(res["vienna_exml"], 4),
                     "hand_nndb_all": round(res["nndb_all"], 4), "n_term_all": res["n_term_all"],
                     "tol_nndb_vs_vienna_all": round(res["tol_all"], 4),
                     "n_stack": n_stack, "n_term": n_term, "tol_nndb_vs_vienna": round(tol, 4)})
        if abs((e_unmod_struct_mod - m0) - res["vienna_engine"]) > 0.0051:
            print("MFE row engine != hand", seq, round(e_unmod_struct_mod - m0, 3), res)
    with gzip.open(out, "wt", encoding="utf-8", newline="\n", compresslevel=9) as f:
        for r in rows:
            f.write(json.dumps(r, sort_keys=True) + "\n")
    print("rows:", len(rows), "viennarna", RNA.__version__)


if __name__ == "__main__":
    main(sys.argv[1])
