"""ONCO-NEOFITNESS-001 oracle: Luksza et al. 2017 neoantigen fitness model, produced by the AUTHORS' ORIGINAL code.

What it computes
    (1) Per neoantigen: MHC amplitude A (with the 0.0003 wild-type pseudocount), TCR-recognition probability R
        (partition function over the IEDB epitope set, a = 26, k = 4.86936), the anchor-exclusion weight w and the
        recognition potential A x R x w.  These come from the authors' own scripts (Supplementary Data 7 of the paper,
        src/main.py + src/Neoantigen.py + src/Aligner.py) run on synthetic neoantigens against BLAST output, using the
        command line printed in the authors' run.sh.
    (2) Per synthetic tumor (clone tree + clone frequencies + neoantigens given as amplitude, R, exclusion flag): clone fitness F = -max(A R w) over the
        neoantigens a clone inherits (own + ancestors), n(tau) = sum X exp(F tau) (eqs 1, 2, 5), the generalised
        aggregation of eq (6) for several beta, the sum model (eq 16), the load model (eq 17), the homogeneous model
        (eq 18), the average fitness (eq 19), predicted clone frequencies and the dominant clone.  The original
        scripts contain no clone-level code, so this part is a transcription of the paper's equations (Methods and
        main text), evaluated here with plain python; it is NOT a snapshot of the C# code.
    (3) With --verify-published: the same scripts are re-run on three real patients of the paper's own supplementary
        data and compared with the authors' shipped Output files (reproduction of the published run), and the
        clone-level rule "Clone fitness = -max(Recognition potential) over the clone's neoantigens (inherited ones
        listed again)" is checked on EVERY clone of Supplementary Data 4 (3 cohorts).  Nothing of that real data is
        written to the output.

Sources (opened 2026-12-23)
    Luksza M, Riaz N, Makarov V, et al. Nature 551:517 (2017), doi:10.1038/nature24473, PMC6137806 (Methods, eqs 1-19).
    Supplementary Data 7 "SupplementaryDataFile7" (code + iedb.fasta + precomputed BLAST XML + authors' Output files):
      https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/41586_2017_BFnature24473_MOESM9_ESM.zip
      sha256 49c7ec84354f5085f725aafda97b64820bc43f1f012ac18b5752ff7e582b5590
    Supplementary Data 4 (published per-neoantigen A, R, recognition potential and clone fitness), MOESM6_ESM.xlsx
      sha256 b54263be91181b135425db75fdf4e9fe039f821767031d1eea4e9ca4bbf38a26
    The original scripts are python 2 (print statement, filter()[0], Bio.SubsMat).  They are executed UNCHANGED apart
    from 5 textual compatibility patches plus a BLOSUM62 shim module (listed in PATCHES) applied to a temporary copy; the shim reproduces the
    authors' shipped Output files to 5e-12 relative (the files store 12 significant digits; checked by --verify-published
    and recorded in the 'meta' row).  The original code is not committed (no licence file is shipped with it).
    BLAST: ncbi-blast+ blastp (version recorded in the 'meta' row; the paper's XML was made with 2.2.30+).
    Epitopes: a seeded subset of the authors' iedb.fasta (IEDB T-cell-assay epitope records, IEDB data licence
    CC BY 4.0); neoantigens, Kd values, samples and clone trees are SYNTHETIC (seeded random.Random(31)); nothing is
    patient-derived.

Independent of the C# code.  Nothing from src/ is read.

usage
    python3 neo_fitness_oracle.py OUTPUT.jsonl [--verify-published]   # then: gzip -n -9 OUTPUT.jsonl ; keep only the .gz
    needs: python >= 3.9, biopython (tested 1.89), ncbi-blast+ on PATH (tested 2.12.0+), openpyxl for --verify-published
Reference run: python 3.13, biopython 1.89, blastp 2.12.0+; output
tests/Seqeron/Seqeron.Genomics.Tests/TestData/NeoantigenFitness/luksza2017_fitness_oracle.jsonl.gz
"""
import hashlib
import json
import math
import os
import random
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

ESM9 = ("https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/"
        "41586_2017_BFnature24473_MOESM9_ESM.zip")
ESM9_SHA256 = "49c7ec84354f5085f725aafda97b64820bc43f1f012ac18b5752ff7e582b5590"
ESM6 = ("https://static-content.springer.com/esm/art%3A10.1038%2Fnature24473/MediaObjects/"
        "41586_2017_BFnature24473_MOESM6_ESM.xlsx")
ESM6_SHA256 = "b54263be91181b135425db75fdf4e9fe039f821767031d1eea4e9ca4bbf38a26"
UA = {"User-Agent": "Seqeron-review/1.0"}
AA = "ACDEFGHIKLMNPQRSTVWY"
HYDROPHOBIC = "AILMFWYV"          # Neoantigen.HYDROPHOBIC_RESIDUES of the authors' code
A_PARAM, K_PARAM = 26.0, 4.86936  # run.sh of Supplementary Data 7 (paper text: a = 26, k = 4.87)
TAU = 0.09                        # paper Methods "Model parameters" / main text
EPS = 0.0003                      # paper eq (8): eps/[L] = 0.0003 (Neoantigen.WEPS)

PATCHES = [  # (file, old, new) - python 2 -> 3 / Biopython 1.89 compatibility only, no behavioural change
    ("Aligner.py", "from Bio.SubsMat import MatrixInfo as matlist", "from shimlib import matlist"),
    ("Aligner.py", 'print "error"', 'print("error")'),
    ("Aligner.py", "bindingEnergies=map(lambda el: -k*(a-el[2]), self.alignments[i].values())",
     "bindingEnergies=list(map(lambda el: -k*(a-el[2]), self.alignments[i].values()))"),
    ("Neoantigen.py", "[res1,res2]=filter(lambda el: el[0]!=el[1],zip(self.wtPeptide,self.mtPeptide))[0]",
     "[res1,res2]=list(filter(lambda el: el[0]!=el[1],zip(self.wtPeptide,self.mtPeptide)))[0]"),
    ("Neoantigen.py",
     "self.position=filter(lambda el: el[1], map(lambda i: [i,self.mtPeptide[i]!=self.wtPeptide[i]],range(0,9)))",
     "self.position=list(filter(lambda el: el[1], map(lambda i: [i,self.mtPeptide[i]!=self.wtPeptide[i]],range(0,9))))"),
]

SHIMLIB = '''
from Bio.Align import substitution_matrices
_m = substitution_matrices.load("BLOSUM62")
class _M: pass
matlist = _M()
matlist.blosum62 = {(a, b): float(_m[a, b]) for a in _m.alphabet for b in _m.alphabet}
'''


def fetch(url, dest, sha256):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=300) as r, open(dest, "wb") as f:
        f.write(r.read())
    got = hashlib.sha256(open(dest, "rb").read()).hexdigest()
    if got != sha256:
        sys.exit(f"sha256 mismatch for {url}: {got}")


def read_fasta(path):
    recs, h = [], None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            h = line[1:]
            recs.append([h, ""])
        else:
            recs[-1][1] += line
    return recs


# ---------------------------------------------------------------------------------------------------------------
# independent exact gapless alignment (paper: "gapless alignment ... BLOSUM62"): best ungapped local segment score
# ---------------------------------------------------------------------------------------------------------------
def blosum62():
    from Bio.Align import substitution_matrices
    m = substitution_matrices.load("BLOSUM62")
    return {(a, b): int(m[a, b]) for a in AA for b in AA}


def best_gapless(q, e, B):
    best = 0
    for d in range(-(len(e) - 1), len(q)):  # diagonal: q index i aligned with e index i - d
        run = 0
        for i in range(max(0, d), min(len(q), len(e) + d)):
            run = max(0, run + B[(q[i], e[i - d])])
            best = max(best, run)
    return best


def log_sum(v):
    if not v:
        return -math.inf
    m = max(v)
    return m + math.log(sum(math.exp(x - m) for x in v))


def r_from_scores(scores, a=A_PARAM, k=K_PARAM):
    """Paper eqs (9)-(10): R = sum_e exp(-k(a-s_e)) / (1 + sum_e exp(-k(a-s_e)))."""
    if not scores:
        return 0.0
    lg = log_sum([-k * (a - s) for s in scores])
    lz = log_sum([0.0, lg])
    return math.exp(lg - lz)


def amplitude(kd_mt, kd_wt, eps=EPS):
    """Authors' Neoantigen.setA/correctWT (W = M = 1): A = (1/kdMT) * (pru+eps)/(prb+eps), prb = 1/(1+kdWT)."""
    prb = 1.0 / (1.0 + kd_wt)
    pru = kd_wt / (1.0 + kd_wt)
    return (1.0 / kd_mt) * ((pru + eps) / (prb + eps))


# ---------------------------------------------------------------------------------------------------------------
# running the authors' code
# ---------------------------------------------------------------------------------------------------------------
def prepare_shim(esm_dir, workdir):
    src = os.path.join(esm_dir, "SupplementaryDataFile7", "src")
    dst = os.path.join(workdir, "src")
    os.makedirs(dst)
    for name in ("Aligner.py", "Neoantigen.py", "main.py"):
        text = open(os.path.join(src, name)).read()
        for fname, old, new in PATCHES:
            if fname == name and old:
                if old not in text:
                    sys.exit(f"patch target not found in {name}: {old[:50]}")
                text = text.replace(old, new)
        open(os.path.join(dst, name), "w").write(text)
    open(os.path.join(dst, "shimlib.py"), "w").write(SHIMLIB)
    return dst


def run_original(src_dir, neo_file, aln_dir, out_file, a=A_PARAM, k=K_PARAM):
    code = ("import sys, runpy; sys.path.insert(0, %r); sys.argv = ['main.py', %r, %r, %r, %r, %r]; "
            "runpy.run_path(%r, run_name='__main__')"
            % (src_dir, neo_file, aln_dir, repr(a), repr(k), out_file, os.path.join(src_dir, "main.py")))
    p = subprocess.run([sys.executable, "-I", "-W", "ignore", "-c", code], capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit("original code failed: " + p.stderr[-1500:])


def read_output(path):
    rows = {}
    lines = open(path).read().splitlines()
    for line in lines[1:]:
        t = line.split("\t")
        rows[int(t[0])] = dict(mutation=t[1], sample=t[2], position=int(t[3]), change=t[4], mt=t[5], wt=t[6],
                               A=float(t[7]), R=float(t[8]), excluded=int(t[9]), potential=float(t[10]))
    return rows


def verify_published(esm_dir, shim_src, workdir, meta):
    """Shim fidelity (3 real samples vs the authors' shipped Output) + Supplementary Data 4 clone-fitness rule."""
    inp = os.path.join(esm_dir, "SupplementaryDataFile7", "InputData")
    neo_all = open(os.path.join(inp, "neoantigens_VanAllen.txt")).read().splitlines()
    shipped = read_output(os.path.join(esm_dir, "SupplementaryDataFile7", "Output", "neoantigen_fitness_VanAllen.txt"))
    worst = 0.0
    n = 0
    for sample in ("Pat02", "Pat19", "Pat62"):
        d = os.path.join(workdir, "ver_" + sample)
        os.makedirs(d)
        sub = [neo_all[0]] + [l for l in neo_all[1:] if l.split("\t")[2] == sample]
        open(os.path.join(d, "neo.txt"), "w").write("\n".join(sub) + "\n")
        run_original(shim_src, os.path.join(d, "neo.txt"), os.path.join(inp, "neoantigen_alignments_VanAllen"),
                     os.path.join(d, "out.txt"))
        got = read_output(os.path.join(d, "out.txt"))
        for i, g in got.items():
            s = shipped[i]
            assert (g["mt"], g["wt"], g["excluded"], g["position"]) == (s["mt"], s["wt"], s["excluded"], s["position"])
            for key in ("A", "R", "potential"):
                x, y = s[key], g[key]
                worst = max(worst, abs(x - y) / abs(x) if x else abs(y))
            n += 1
    meta["shim_vs_shipped_output"] = {"samples": ["Pat02", "Pat19", "Pat62"], "neoantigens": n, "max_rel_diff": worst}
    assert worst < 1e-10, worst

    # Supplementary Data 4: Clone fitness == -max(Recognition potential) over the rows of the clone
    import openpyxl
    xlsx = os.path.join(workdir, "supp4.xlsx")
    fetch(ESM6, xlsx, ESM6_SHA256)
    wb = openpyxl.load_workbook(xlsx, read_only=True)
    out = {}
    for ws in wb.worksheets:
        it = ws.iter_rows(values_only=True)
        hdr = next(it)
        next(it)  # description row
        ix = {h: i for i, h in enumerate(hdr) if h}
        groups, nrows = {}, 0
        for r in it:
            if r[0] is None:
                continue
            nrows += 1
            groups.setdefault((r[ix["Sample"]], r[ix["Clone"]]), []).append(r)
            pot, A, R = r[ix["Recognition potential"]], r[ix["A"]], r[ix["R"]]
            if pot:
                assert abs(pot - A * R) <= 1e-9 * abs(A * R) + 1e-300
        worst_f = 0.0
        for rows in groups.values():
            f = -max(r[ix["Recognition potential"]] for r in rows)
            fs = {r[ix["Clone fitness"]] for r in rows}
            assert len(fs) == 1
            worst_f = max(worst_f, abs(f - fs.pop()))
        out[ws.title] = {"neoantigen_rows": nrows, "clones": len(groups), "max_abs_diff_clone_fitness": worst_f}
        assert worst_f == 0.0
    meta["published_supp4_clone_fitness_rule"] = out


# ---------------------------------------------------------------------------------------------------------------
# paper equations (clone level) - transcription of Methods eqs 1-6, 16-19, evaluated in plain python
# ---------------------------------------------------------------------------------------------------------------
def potential_of(n):
    """Effective recognition potential of one tumour-row neoantigen {amplitude, R, excluded}: A x R, or 0 when excluded."""
    return 0.0 if n["excluded"] else n["amplitude"] * n["R"]


def inherited(clones):
    """Neoantigens of each clone = own + all ancestors' (paper Fig. 1a: 'neoantigens inherited by clones')."""
    by_id = {c["id"]: c for c in clones}
    res = {}
    for c in clones:
        acc, cur = [], c
        while cur is not None:
            acc = cur["neoantigens"] + acc
            cur = by_id.get(cur["parent"])
        res[c["id"]] = acc
    return res


def clone_fitness(neos, model, beta=None):
    """F_alpha of one clone from its (inherited) neoantigens."""
    if not neos:
        return 0.0                      # ASSUMPTION A1 of the Evidence: no neoantigen -> no recognition cost
    pots = [potential_of(n) for n in neos]
    if model == "max":                  # eq (2)
        return -max(pots) + 0.0          # + 0.0 turns -0.0 into 0.0
    if model == "sum":                  # eq (16)
        return -sum(pots) + 0.0
    if model == "load":                 # eq (17): unit cost per neoantigen; excluded ones are not neoantigens of the model (A5)
        return -float(sum(1 for n in neos if not n["excluded"])) + 0.0
    if model == "softmax":              # eq (6) exponent: sum_i exp(-beta f_i)/Z * f_i, f_i = -potential_i
        f = [-p for p in pots]
        m = max(-beta * x for x in f)
        w = [math.exp(-beta * x - m) for x in f]
        z = sum(w)
        return sum(wi / z * fi for wi, fi in zip(w, f)) + 0.0
    raise ValueError(model)


def evaluate_tumor(clones, tau, model, beta=None):
    inh = inherited(clones)
    xs = [c["X"] for c in clones]
    fs = [clone_fitness(inh[c["id"]], model, beta) for c in clones]
    n = sum(x * math.exp(f * tau) for x, f in zip(xs, fs)) / sum(xs)           # n = N(tau)/N(0) (eq 4; eq 1 for sum X = 1)
    mean_f = sum(x * f for x, f in zip(xs, fs)) / sum(xs)                      # eq (19)
    z = sum(x * math.exp(f * tau) for x, f in zip(xs, fs))
    pred = [x * math.exp(f * tau) / z for x, f in zip(xs, fs)]                 # N_alpha(tau)/N(tau) from eqs (3)-(4)
    dom = max(range(len(clones)), key=lambda i: (pred[i], -i))                 # A2/A4: largest predicted frequency, ties -> first
    return {"F": fs, "n": n, "meanF": mean_f, "predicted": pred, "dominantClone": clones[dom]["id"]}


def build_scenarios(neo_rows, rng):
    """Synthetic tumors.  Neoantigens are drawn from the oracle's own synthetic neoantigen rows (A, R_exhaustive, excluded)."""
    usable = [r for r in neo_rows if r["excluded"] or 1e-3 < r["potential"] < 30.0]
    pickn = lambda k: [{"amplitude": r["A"], "R": r["R_gapless_exhaustive"], "excluded": bool(r["excluded"])}
                       for r in (rng.choice(usable) for _ in range(k))]
    one = lambda q: {"amplitude": q, "R": 1.0, "excluded": False}
    scen = []

    def mk(sid, desc, tree, tau_list, beta_list):
        row = {"kind": "tumor", "id": sid, "description": desc, "clones": tree, "tau": tau_list, "beta": beta_list,
               "expected": {}}
        for tau in tau_list:
            e = {"max": evaluate_tumor(tree, tau, "max"), "sum": evaluate_tumor(tree, tau, "sum"),
                 "load": evaluate_tumor(tree, tau, "load")}
            for b in beta_list:
                e["softmax_%g" % b] = evaluate_tumor(tree, tau, "softmax", b)
            row["expected"]["%g" % tau] = e
        scen.append(row)

    # S1: the paper statement 'tau = 0.09: clones with amplitude larger than 11.1 are suppressed': potential 1/tau, R = 1
    mk("homogeneous-1-over-tau", "single clone, A = 1/0.09, R = 1 -> F tau = -1",
       [{"id": 1, "parent": None, "X": 1.0, "neoantigens": [one(1.0 / TAU)]}], [TAU], [1.0])
    # S2: two independent clones, hand computable
    mk("two-clones-hand", "X=(0.6,0.4); neoantigen A=1/0.09,R=1 ; none",
       [{"id": 1, "parent": None, "X": 0.6, "neoantigens": [one(1.0 / TAU)]}, {"id": 2, "parent": None, "X": 0.4, "neoantigens": []}],
       [TAU, 0.0, 1.0], [0.5, 2.0])
    # S3: chain root -> child -> grandchild, inheritance (fitness never improves along the chain under max)
    mk("chain-inheritance", "root(2) -> child(1) -> grandchild(3) neoantigens",
       [{"id": 1, "parent": None, "X": 0.3, "neoantigens": pickn(2)}, {"id": 2, "parent": 1, "X": 0.5, "neoantigens": pickn(1)},
        {"id": 3, "parent": 2, "X": 0.2, "neoantigens": pickn(3)}], [TAU, 0.5, 2.0], [0.1, 1.0, 10.0])
    # S4: branching tree with a neoantigen-free branch (the dominant clone changes with tau)
    mk("branching-with-neutral-branch", "root -> {A, B}; B -> C; A has none",
       [{"id": 1, "parent": None, "X": 0.2, "neoantigens": pickn(2)}, {"id": 2, "parent": 1, "X": 0.35, "neoantigens": []},
        {"id": 3, "parent": 1, "X": 0.3, "neoantigens": pickn(2)}, {"id": 4, "parent": 3, "X": 0.15, "neoantigens": pickn(2)}],
       [TAU, 1.0, 5.0], [0.5, 3.0])
    # S5: unnormalised X (sum 0.5): n = N(tau)/N(0) is the ratio form
    mk("unnormalised-frequencies", "X sums to 0.5",
       [{"id": 1, "parent": None, "X": 0.2, "neoantigens": pickn(2)}, {"id": 2, "parent": 1, "X": 0.3, "neoantigens": pickn(1)}],
       [TAU], [1.0])
    # S6: a clone carrying only an excluded neoantigen (F = 0 although A is large) and a clone with an R = 0 neoantigen (counted by the load model)
    mk("excluded-and-zero-R", "excluded neoantigen (A=50) only; R=0 neoantigen only; normal",
       [{"id": 1, "parent": None, "X": 0.4, "neoantigens": [{"amplitude": 50.0, "R": 1.0, "excluded": True}]},
        {"id": 2, "parent": None, "X": 0.3, "neoantigens": [{"amplitude": 20.0, "R": 0.0, "excluded": False}]},
        {"id": 3, "parent": None, "X": 0.3, "neoantigens": [one(5.0), {"amplitude": 9.0, "R": 0.25, "excluded": True}]}],
       [TAU, 1.0], [1.0])
    # S7..S10: random trees
    for t in range(4):
        nclone = rng.randint(3, 8)
        tree, xs = [], [rng.random() for _ in range(nclone)]
        s = sum(xs)
        for i in range(nclone):
            parent = None if i == 0 else rng.randint(1, i)
            tree.append({"id": i + 1, "parent": parent, "X": xs[i] / s, "neoantigens": pickn(rng.randint(0, 3))})
        mk("random-tree-%d" % (t + 1), "seeded random tree with %d clones" % nclone, tree, [TAU, 0.3], [0.2, 2.0, 20.0])
    return scen


# ---------------------------------------------------------------------------------------------------------------
def main():
    argv = [a for a in sys.argv[1:] if not a.startswith("--")]
    do_verify = "--verify-published" in sys.argv
    out = argv[0]
    rng = random.Random(31)
    B = blosum62()
    for tool in ("blastp", "makeblastdb"):
        if shutil.which(tool) is None:
            sys.exit(tool + " not found on PATH (apt-get install ncbi-blast+)")
    blast_version = subprocess.run(["blastp", "-version"], capture_output=True, text=True).stdout.splitlines()[0]
    meta = {"kind": "meta", "oracle": "Luksza 2017 Supplementary Data 7 (original python code, py3 shim)",
            "esm9_sha256": ESM9_SHA256, "blast": blast_version, "python": sys.version.split()[0],
            "a": A_PARAM, "k": K_PARAM, "tau": TAU, "pseudocount": EPS,
            "patches": [p[0] + ": " + p[1][:60] for p in PATCHES if p[1]],
            "iedb_license": "IEDB data: CC BY 4.0 (discuss.iedb.org CoreTrustSeal application, R2)"}
    rows = []
    with tempfile.TemporaryDirectory(prefix="neofit_") as td:
        zpath = os.path.join(td, "esm9.zip")
        fetch(ESM9, zpath, ESM9_SHA256)
        esm = os.path.join(td, "esm9")
        with zipfile.ZipFile(zpath) as z:
            z.extractall(esm)
        shim_src = prepare_shim(esm, td)
        if do_verify:
            verify_published(esm, shim_src, td, meta)

        # --- epitope subset (seeded) of the authors' iedb.fasta -------------------------------------------------
        epi_all = read_fasta(os.path.join(esm, "SupplementaryDataFile7", "InputData", "iedb.fasta"))
        epi_all = [(h.split("|")[0], h, s) for h, s in epi_all if all(c in AA for c in s)]
        short = [e for e in epi_all if 8 <= len(e[2]) <= 15]
        epis = rng.sample(short, 150) + rng.sample([e for e in epi_all if len(e[2]) > 15], 4)
        epis.sort(key=lambda e: int(e[0]))
        db = os.path.join(td, "db")
        os.makedirs(db)
        with open(os.path.join(db, "iedb_subset.fasta"), "w") as f:
            for _, h, s in epis:
                f.write(">%s\n%s\n" % (h, s))
        subprocess.run(["makeblastdb", "-in", os.path.join(db, "iedb_subset.fasta"), "-dbtype", "prot"],
                       check=True, capture_output=True)
        for eid, h, s in epis:
            rows.append({"kind": "epitope", "id": int(eid), "sequence": s})
        windows = []
        for _, _, s in epis:
            if len(s) >= 9:
                windows += [s[i:i + 9] for i in range(len(s) - 8)]

        # --- synthetic neoantigens ---------------------------------------------------------------------------------
        samples = ["SynA", "SynB", "SynC"]
        neos = []

        def mutate(p, n_sub):
            p = list(p)
            for pos in rng.sample(range(9), n_sub):
                p[pos] = rng.choice([c for c in AA if c != p[pos]])
            return "".join(p)

        kinds = [("exact", 0)] * 8 + [("sub1", 1)] * 12 + [("sub2", 2)] * 12 + [("sub3", 3)] * 12 + [("random", None)] * 10
        for idx, (kind, nsub) in enumerate(kinds):
            if nsub is None:
                mt = "".join(rng.choice(AA) for _ in range(9))
            else:
                mt = mutate(rng.choice(windows), nsub) if nsub else rng.choice(windows)
            pos = rng.randrange(9)
            wt = list(mt)
            wt[pos] = rng.choice([c for c in AA if c != mt[pos]])
            wt = "".join(wt)
            kd_mt = max(1, int(round(10 ** rng.uniform(0, math.log10(499)))))
            kd_wt = max(1, int(round(10 ** rng.uniform(0, 5))))
            neos.append({"id": idx + 1, "sample": samples[idx % 3], "kind": kind, "mt": mt, "wt": wt,
                         "kdMt": kd_mt, "kdWt": kd_wt, "mid": "1_%d_A_C_%s" % (1000 + 17 * idx, samples[idx % 3])})
        # hand-designed rows: one epitope-identical mutant peptide (R = 1) with wild types chosen so that every anchor-exclusion
        # case of the paper (non-hydrophobic wild-type residue at position 2 or 9) and its complements occur
        base = windows[0]
        design = [(2, "A", 12, 3000), (2, "I", 12, 3000), (2, "D", 12, 3000), (2, "G", 12, 3000), (2, "P", 12, 3000),
                  (2, "C", 12, 3000), (9, "L", 5, 20000), (9, "K", 5, 20000), (9, "S", 5, 20000), (5, "K", 40, 40),
                  (1, "R", 499, 100000), (8, "D", 1, 1)]
        for j, (pos, wtres, kd_mt, kd_wt) in enumerate(design):
            if base[pos - 1] == wtres:
                wtres = "A" if wtres != "A" else "V"
            wt = list(base)
            wt[pos - 1] = wtres
            neos.append({"id": len(neos) + 1, "sample": samples[j % 3], "kind": "designed", "mt": base, "wt": "".join(wt),
                         "kdMt": kd_mt, "kdWt": kd_wt, "mid": "1_%d_A_C_%s" % (5000 + j, samples[j % 3])})
        # the authors' tools print 'chop_score' as 10th column
        header = "ID\tMUTATION_ID\tSample\tWT.Peptide\tMT.Peptide\tMT.Allele\tWT.Score\tMT.Score\tHLA\tchop_score"
        with open(os.path.join(td, "neo.txt"), "w") as f:
            f.write(header + "\n")
            for n in neos:
                f.write("\t".join([str(n["id"]), n["mid"], n["sample"], n["wt"], n["mt"], "A0201", str(n["kdWt"]),
                                   str(n["kdMt"]), "A0201", "1"]) + "\n")
        aln = os.path.join(td, "aln")
        os.makedirs(aln)
        for s in samples:  # blastp exactly as printed in the authors' run.sh
            fa = os.path.join(aln, "neoantigens_%s.fasta" % s)
            with open(fa, "w") as f:
                for n in neos:
                    if n["sample"] == s:
                        f.write(">%s|WT|%d|%s\n%s\n>%s|MUT|%d|%s\n%s\n" % (s, n["id"], n["mid"], n["wt"], s, n["id"], n["mid"], n["mt"]))
            subprocess.run(["blastp", "-query", fa, "-db", os.path.join(db, "iedb_subset.fasta"), "-outfmt", "5",
                            "-evalue", "100000000", "-gapopen", "11", "-gapextend", "1",
                            "-out", os.path.join(aln, "neoantigens_%s_iedb.xml" % s)], check=True, capture_output=True)
        run_original(shim_src, os.path.join(td, "neo.txt"), aln, os.path.join(td, "out.txt"))
        got = read_output(os.path.join(td, "out.txt"))

        max_diff, n_div = 0.0, 0
        neo_rows = []
        for n in neos:
            g = got[n["id"]]
            scores = [best_gapless(n["mt"], s, B) for _, _, s in epis]
            r_gapless = r_from_scores(scores)
            a_check = amplitude(n["kdMt"], n["kdWt"])
            assert abs(a_check - g["A"]) <= 1e-9 * g["A"], (a_check, g["A"])  # independent A agrees with the original code
            pos = next(i for i in range(9) if n["mt"][i] != n["wt"][i]) + 1
            wt_res = n["wt"][pos - 1]
            weight = 0 if (pos in (2, 9) and wt_res not in HYDROPHOBIC) else 1
            assert (1 - weight) == g["excluded"], (n, g)
            diff = abs(g["R"] - r_gapless)
            rel = diff / max(g["R"], r_gapless, 1e-300)
            max_diff = max(max_diff, diff)
            agree = rel < 1e-9                      # the original's BLAST candidate set was complete for this peptide
            n_div += 0 if agree else 1
            neo_rows.append({"kind": "neoantigen", "id": n["id"], "sample": n["sample"], "category": n["kind"],
                             "mutantPeptide": n["mt"], "wildTypePeptide": n["wt"], "kdMutantNm": n["kdMt"],
                             "kdWildTypeNm": n["kdWt"], "position": pos, "excluded": g["excluded"],
                             "A": g["A"], "weight": weight, "R_original": g["R"], "potential_original": g["potential"],
                             "R_gapless_exhaustive": r_gapless, "potential": g["A"] * r_gapless * weight,
                             "best_gapless_score": max(scores), "original_complete": agree, "residueChangeLabelOriginal": g["change"]})
        meta["synthetic"] = {"neoantigens": len(neos), "epitopes": len(epis),
                             "R_original_vs_exhaustive_gapless": {"max_abs_diff": max_diff, "rows_diverging": n_div,
                                                                 "note": "default BLAST two-hit seeding misses epitopes; the exhaustive gapless score is the paper definition"}}
        rows = [meta] + rows + neo_rows
        rows += build_scenarios(neo_rows, rng)
    with open(out, "w") as f:
        for r in rows:
            f.write(json.dumps(r, separators=(",", ":"), allow_nan=False) + "\n")
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
