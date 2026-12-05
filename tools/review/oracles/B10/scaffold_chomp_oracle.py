"""R2-WP7 (A19-16 c): ABySS MergeContigs.cpp mergeContigs() with the chomp-trailing-'n' retry.

Source opened: github.com/bcgsc/abyss MergePaths/MergeContigs.cpp (master; read as text, not built) and Common/StringUtil.h `chomp`:
    do { ao = seq.substr(seq.length() - overlap); o = createConsensus(ao, bo);
         if (!o.empty()) { seq.resize(len - overlap); seq += o; seq += Sequence(s, overlap); return; }
    } while (chomp(seq, 'n'));            // chomp: if the last character is 'n' erase it, return true
    ... alignOverlap(ao, bo, 0, overlaps, false) on the LAST ao (seq stays chomped) ...
    else { seq += 'n'; seq += s; }        // here: unknownGapLength gap characters (Seqeron default 100)
The alignOverlap / createConsensus parts are the existing line-by-line ports in gapped_overlap_oracle.py (imported).
Usage: python3 -I scaffold_chomp_oracle.py OUT.jsonl
"""
import importlib.util, json, os, random, sys
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('go', os.path.join(here, 'gapped_overlap_oracle.py'))
go = importlib.util.module_from_spec(spec); spec.loader.exec_module(go)


def create_consensus(ao, bo):
    """ABySS createConsensus: '' when a column disagrees (ignoring case, N wildcard); else the column consensus."""
    if not all(x.upper() == y.upper() or x.upper() == 'N' or y.upper() == 'N' for x, y in zip(ao, bo)): return ''
    return ''.join(go.abyss_cons_char(x, y) for x, y in zip(ao, bo))


def merge(c1, c2, gap, chomp, unknown=100, min_ov=20, min_id=0.9, info=None):
    if gap > 0: return c1 + 'N' * gap + c2
    ov = -gap
    if gap == 0 or ov > len(c2) or ov > len(c1): return c1 + 'N' * unknown + c2
    seq = c1
    bo = c2[:ov]
    while True:
        if len(seq) < ov: return seq + 'N' * unknown + c2      # (source asserts)
        ao = seq[len(seq) - ov:]
        o = create_consensus(ao, bo)
        if o: return seq[:len(seq) - ov] + o + c2[ov:]
        if chomp and seq.endswith('n'): seq = seq[:-1]
        else: break
    r = go.abyss_overlap(ao, bo)
    if r is not None:
        score, matches, la, lb, tpos, hend = r
        cons = go.abyss_gapped_consensus(la, lb)
        if matches >= min_ov and matches / len(cons) >= min_id:
            if info is not None: info['aligned'] = True
            return seq[:len(seq) - ov + tpos] + cons + c2[hend:]
    return seq + 'N' * unknown + c2


def gen(rng):
    kind = rng.choice(['exact'] * 6 + ['k0'] * 2 + ['unrelated'] * 2 + ['mutated'] * 2 + ['upperN'])
    g = ''.join(rng.choice('ACGT') for _ in range(rng.randint(120, 200)))
    ov = rng.randint(12, 40); q = rng.randint(ov + 10, len(g) - 30)
    k = rng.randint(1, 4)
    if kind == 'exact':
        return dict(c1=g[:q] + 'n' * k, c2=g[q - ov:], gap=-ov)
    if kind == 'k0':
        return dict(c1=g[:q], c2=g[q - ov:], gap=-ov)
    if kind == 'upperN':
        return dict(c1=g[:q] + 'N' * k, c2=g[q - ov:], gap=-ov)
    if kind == 'unrelated':
        junk = ''.join(rng.choice('ACGT') for _ in range(ov + 40))
        return dict(c1=g[:q] + 'n' * k, c2=junk, gap=-ov)
    b = list(g[q - ov:])
    for i in range(ov):
        if rng.random() < 0.08: b[i] = rng.choice('ACGT')
    return dict(c1=g[:q] + 'n' * k, c2=''.join(b), gap=-ov)


if __name__ == '__main__':
    rng = random.Random(20260705)
    n = 0
    with open(sys.argv[1], 'w') as f:
        while n < 240:
            c = gen(rng)
            i1, i2 = {}, {}
            c['expected'] = merge(c['c1'], c['c2'], c['gap'], True, info=i1)
            c['expected_nochomp'] = merge(c['c1'], c['c2'], c['gap'], False, info=i2)
            # the ABySS alignOverlap port decides gap extension from back-pointers (not an exact Gotoh optimum): rows that go through it
            # may differ from the C# exact-optimum aligner (see gapped_overlap_oracle.py, 41/6000); exact collapse rows must be identical
            c['aligned'] = bool(i1.get('aligned')); c['aligned_nochomp'] = bool(i2.get('aligned'))
            f.write(json.dumps(c) + '\n'); n += 1
    print(n, 'cases')
