"""R1-WP21 / A9-4 oracle: Musket 1.1 `-maxtrim` (voting.cpp isTrimmable + main.cpp trim step) and `-multik`
(main.cpp per-read loop over opt.klist: ParaCorrect with each k until one returns true; every watershed -1 = estimated
per k in multik mode, option.cpp), transcribed from musket-1.1 and run on the Musket spectrum/ParaCorrect
transcription of musket_oracle.py (imported unchanged; only ParaCorrect's boolean return value is re-exposed here).

Usage: python3 -I wp21_musket_trim_multik_oracle.py SEED N OUT  -> OUT.cases.json / OUT.exp.json
"""
import json, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import musket_oracle as m
import musket_cutoff_oracle as o


def para_correct_flag(sp, w, read, max_iters=2, num_errors=4):
    """musket-1.1 paracorrect.cpp ParaCorrect, returning (sequence, errorFree)."""
    seq = list(read)
    for _ in range(max_iters):
        ef, corr = m.two_sides(sp, w, seq, True)
        if ef:
            return ''.join(seq), True
        if not corr:
            break
        for i, b in corr:
            seq[i] = m.DEC[b]
    for nerr in range(1, num_errors + 1):
        pp = 1
        for _ in range(max_iters):
            ef, corr = m.one_side(sp, w, seq, nerr, num_errors - nerr + 1, pp & 1, True)
            pp += 1
            if ef:
                return ''.join(seq), True
            if not corr:
                break
            for i, b in corr:
                seq[i] = m.DEC[b]
        mv, votes = m.vote(sp, w, seq)
        if mv == 0:
            return ''.join(seq), True
        for i, b in m.fix_by_votes(votes, mv, 3, sp.k, len(seq)):
            seq[i] = m.DEC[b]
    return ''.join(seq), False


def is_trimmable(sp, w, seq, max_trim):
    """voting.cpp isTrimmable; returns (first, last_exclusive) or None."""
    k = sp.k
    L = len(seq)
    region = (0, -1)
    trusted_region = True
    left = right = -1
    for ipos in range(0, L - k + 1):
        if sp.mult(seq[ipos:ipos + k]) >= w:
            if trusted_region:
                trusted_region = False
                left = right = ipos
            else:
                right += 1
        else:
            if left >= 0:
                if right - left > region[1] - region[0]:
                    region = (left, right)
                left = right = -1
            trusted_region = True
    if not trusted_region and left >= 0:
        if right - left > region[1] - region[0]:
            region = (left, right)
    if region[1] < region[0]:
        return None
    region = (region[0], region[1] + k)
    if L - (region[1] - region[0]) > max_trim:
        return None
    return region


def musket_main(reads, ks, explicit_w, multik, max_trim, canonical=True, iters=2, maxerr=4):
    reads = [o.fold(r) for r in reads]
    spectra = [m.Spectrum(reads, k, canonical) for k in ks]
    ws = [(explicit_w if (not multik and explicit_w is not None) else o.find_watershed(o.histogram(reads, k, canonical))[0]) for k in ks]
    out = []
    for r in reads:
        seq, ef = r, False
        for sp, w in zip(spectra, ws):
            seq, ef = para_correct_flag(sp, w, seq, iters, maxerr)
            if ef:
                break
        if not ef and max_trim > 0:
            reg = is_trimmable(spectra[0], ws[0], seq, max_trim)
            if reg:
                seq = seq[reg[0]:reg[1]]
        out.append(seq)
    return out


if __name__ == '__main__':
    seed, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    cases, exp = [], []
    for _ in range(n):
        k = rng.randint(3, 11)
        multik = rng.random() < 0.5
        ks = [k] if not multik else rng.sample(range(3, 13), rng.randint(1, 3))
        G = ''.join(rng.choice('ACGT') for _ in range(rng.randint(40, 200)))
        cov = rng.choice([3, 5, 8, 15, 30])
        err = rng.choice([0.0, 0.01, 0.03, 0.08])
        reads = []
        for _ in range(max(2, int(len(G) * cov / 30))):
            L = rng.randint(min(len(G), 20), min(len(G), 40))
            s = rng.randint(0, len(G) - L)
            r = list(G[s:s + L])
            if rng.random() < 0.5:
                r = list(m.rc(''.join(r)))
            for j in range(L):
                if rng.random() < err:
                    r[j] = rng.choice('ACGT')
            if rng.random() < 0.02:
                r[rng.randrange(L)] = 'N'
            reads.append(''.join(r))
        max_trim = rng.choice([0, 1, 3, 8, 40])
        w = rng.choice([None, 2, 3, 4])
        iters = rng.choice([1, 2, 10]); maxerr = rng.choice([0, 1, 4])
        cases.append(dict(reads=reads, ks=ks, multik=multik, w=w, maxtrim=max_trim, iters=iters, maxerr=maxerr))
        exp.append(musket_main(reads, ks, w, multik, max_trim, True, iters, maxerr))
    json.dump(cases, open(out + '.cases.json', 'w')); json.dump(exp, open(out + '.exp.json', 'w'))
