"""Clean-room U12-vs-U2 log-likelihood-ratio (bits) model, trained from IAOD intron counts (pure Python).

Data: IAOD (Moyer, Larue, Hershberger, Roy, Padgett 2020, NAR 48:7066, doi:10.1093/nar/gkaa464; CC-BY),
GRCh38_U12.fasta (681 U12 introns) and a fixed-seed random subset of GRCh38_U2.fasta (U2 introns).
No intronIC / geneid (GPL) data or code is used.
"""
import math, random

ALPHA = "ACGT"
DONOR_LEN = 12          # first 12 intron nucleotides
BR_W = 9                # branch-site motif width
BR_A_INDEX = 7          # branch adenosine inside the motif (UUCCUUAAC: second A)
D_MIN, D_MAX = 8, 21    # branch A to last intron nucleotide distance window (Levine & Durbin 2001)
TERM_LEN = 10           # 3' end window (last 10 nt incl. AC/AG)
PSEUDO = 0.5            # add-0.5 pseudocount per base per position
EM_ITER = 100           # fixed number of EM iterations (deterministic)
SEED_CONS = "TTCCTTAAC"
SEED_P = 0.6            # seed PWM: consensus base 0.6, others 0.4/3

def read_fasta(path):
    out = []; h = None; s = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if h is not None: out.append((h, "".join(s).upper().replace("U", "T")))
                h = line; s = []
            elif line: s.append(line)
    if h is not None: out.append((h, "".join(s).upper().replace("U", "T")))
    return out

def counts_to_freq(counts, pseudo=PSEUDO):
    # counts[pos][4] -> frequencies with add-pseudo per base
    return [[(c + pseudo) / (sum(row) + 4 * pseudo) for c in row] for row in counts]

def pos_counts(seqs, start_fn, width):
    cnt = [[0.0] * 4 for _ in range(width)]
    for s in seqs:
        st = start_fn(s)
        for k in range(width):
            i = ALPHA.find(s[st + k])
            if i >= 0: cnt[k][i] += 1
    return cnt

def window_ok(w):
    return all(c in "ACGT" for c in w)

# ---- donor (first 12 nt)
def train_donor(u12, u2):
    f12 = counts_to_freq(pos_counts(u12, lambda s: 0, DONOR_LEN))
    f2 = counts_to_freq(pos_counts(u2, lambda s: 0, DONOR_LEN))
    return [[math.log2(a / b) for a, b in zip(r1, r2)] for r1, r2 in zip(f12, f2)], f12, f2

def donor_llr(llr, w):
    if len(w) < DONOR_LEN: return None
    t = 0.0
    for k in range(DONOR_LEN):
        i = ALPHA.find(w[k])
        if i < 0: return None
        t += llr[k][i]
    return t

# ---- terminal (last 10 nt)
def train_term(u12, u2):
    f12 = counts_to_freq(pos_counts(u12, lambda s: len(s) - TERM_LEN, TERM_LEN))
    f2 = counts_to_freq(pos_counts(u2, lambda s: len(s) - TERM_LEN, TERM_LEN))
    return [[math.log2(a / b) for a, b in zip(r1, r2)] for r1, r2 in zip(f12, f2)], f12, f2

def term_llr(llr, w):
    if len(w) < TERM_LEN: return None
    w = w[-TERM_LEN:]; t = 0.0
    for k in range(TERM_LEN):
        i = ALPHA.find(w[k])
        if i < 0: return None
        t += llr[k][i]
    return t

# ---- branch site
def br_start_range():
    # motif start offsets relative to last-index L: start = L - d - BR_A_INDEX, d in D_MIN..D_MAX
    return [-(d + BR_A_INDEX) for d in range(D_MIN, D_MAX + 1)]

def background(seqs):
    c = [0.0] * 4
    offs = br_start_range()
    for s in seqs:
        L = len(s) - 1
        for off in range(min(offs), max(offs) + BR_W):
            i = ALPHA.find(s[L + off])
            if i >= 0: c[i] += 1
    t = sum(c) + 4 * PSEUDO
    return [(x + PSEUDO) / t for x in c]

def seed_pwm():
    return [[SEED_P if ALPHA[i] == ch else (1 - SEED_P) / 3 for i in range(4)] for ch in SEED_CONS]

def em_branch(u12, bg, iters=EM_ITER):
    offs = br_start_range()
    pwm = seed_pwm()
    wins = []
    for s in u12:
        L = len(s) - 1
        ws = [s[L + o:L + o + BR_W] for o in offs]
        wins.append([w for w in ws if window_ok(w)])
    for _ in range(iters):
        cnt = [[0.0] * 4 for _ in range(BR_W)]
        for ws in wins:
            if not ws: continue
            lik = []
            for w in ws:
                p = 1.0
                for k in range(BR_W):
                    i = ALPHA.index(w[k]); p *= pwm[k][i] / bg[i]
                lik.append(p)
            z = sum(lik)
            for w, p in zip(ws, lik):
                r = p / z
                for k in range(BR_W): cnt[k][ALPHA.index(w[k])] += r
        pwm = counts_to_freq(cnt)
    return pwm

def branch_llr_matrix(pwm, bg):
    return [[math.log2(pwm[k][i] / bg[i]) for i in range(4)] for k in range(BR_W)]

def branch_llr(llr, s):
    """max over placements of summed LLR for the 3' end of s (s ends at last intron nt)."""
    L = len(s) - 1; best = None
    for o in br_start_range():
        st = L + o
        if st < 0: continue
        w = s[st:st + BR_W]
        if len(w) < BR_W or not window_ok(w): continue
        t = 0.0
        for k in range(BR_W): t += llr[k][ALPHA.index(w[k])]
        if best is None or t > best: best = t
    return best

def folds(n, k, seed):
    idx = list(range(n)); random.Random(seed).shuffle(idx)
    return [idx[i::k] for i in range(k)]
