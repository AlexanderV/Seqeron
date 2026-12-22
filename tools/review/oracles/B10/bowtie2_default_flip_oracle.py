#!/usr/bin/env python3
"""Real-binary oracle for the Bowtie 2 heuristic default of the read placement (R21b, F1520-F1529).

Runs the distro `bowtie2` 2.5.2 (apt: bowtie2 2.5.2-1, `-p 1 --reorder`, FASTA reads: every quality is 'I') and freezes

  coverage   per case: reference, reads, and the per-base depth of the primary alignments (M columns only = `samtools depth`
             without -J; reads with a second-best alignment equal to the primary score are not frozen: the tie is decided by the
             read name and the random stream, which `CalculateCoverage` has no name for).  `CalculateCoverage(reference, reads, 1)`
             with the default placement is compared with this depth by tests/.../SequenceAssembler_DefaultPlacement_R21b_Tests.cs.
  links      the pair corpus `readpairs_links_oracle` (R1-WP27b, 34 cases, built by readpairs_oracle.py with a brute-force Hamming model):
             the mates are placed by the real binary on the multi-contig index (`-m 1` as SSPACE: a mate is used when it aligns and has no
             `XS:i`, i.e. no second alignment on any contig), then the links come from the same SSPACE transcription (sspace_links_oracle.run).

usage:  python3 bowtie2_default_flip_oracle.py coverage OUT.jsonl
        python3 bowtie2_default_flip_oracle.py links OLD_CORPUS.jsonl OUT.jsonl
The C# tests read `.jsonl.gz` (gzip_corpora.py).
"""
import json, os, random, re, subprocess, sys, tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
rc = lambda s: ''.join(COMP[c] for c in reversed(s))


def rnd_seq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def run_bowtie2(refs, reads, mode='end-to-end', extra=()):
    """refs: list of sequences (names c0, c1, ...); reads: list of sequences. Returns one dict per read (aligned or not)."""
    with tempfile.TemporaryDirectory() as work:
        with open(f'{work}/ref.fa', 'w') as f:
            for i, r in enumerate(refs): f.write(f'>c{i}\n{r}\n')
        with open(f'{work}/r.fa', 'w') as f:
            for i, r in enumerate(reads): f.write(f'>r{i}\n{r}\n')
        subprocess.run(['bowtie2-build', '-q', f'{work}/ref.fa', f'{work}/ref'], check=True, stdout=subprocess.DEVNULL)
        sam = subprocess.run(['bowtie2', f'--{mode}', '-p', '1', '--reorder', '--no-hd', '-f', '-x', f'{work}/ref', '-U', f'{work}/r.fa', *extra],
                             check=True, capture_output=True, text=True).stdout
    out = []
    for line in sam.splitlines():
        t = line.split('\t')
        flag = int(t[1])
        if flag & 4:
            out.append(None)
            continue
        tags = {x[:2]: x[5:] for x in t[11:]}
        out.append(dict(contig=int(t[2][1:]), pos=int(t[3]) - 1, cigar=t[5], flag=flag, rev=bool(flag & 16), mapq=int(t[4]),
                        score=int(tags['AS']), xs=int(tags['XS']) if 'XS' in tags else None))
    return out


def span(h):
    return sum(int(m.group(1)) for m in re.finditer(r'(\d+)([MD=X])', h['cigar']))


def depth_of(n, hits):
    d = [0] * n
    for h in hits:
        p = h['pos']
        for m in re.finditer(r'(\d+)([MIDNSHP=X])', h['cigar']):
            k, op = int(m.group(1)), m.group(2)
            if op in 'M=X':
                for i in range(p, p + k): d[i] += 1
                p += k
            elif op in 'DN':
                p += k
    return d


def mutate(rng, s, nmm, indels=()):
    s = list(s)
    for p in rng.sample(range(len(s)), min(nmm, len(s))):
        s[p] = rng.choice([c for c in 'ACGT' if c != s[p]])
    s = ''.join(s)
    for ln in indels:
        p = rng.randrange(max(1, len(s) // 4), max(2, 3 * len(s) // 4))
        s = s[:p] + rnd_seq(rng, ln) + s[p:] if ln > 0 else s[:p] + s[p - ln:]
    return s


def coverage_corpus(path):
    rng = random.Random(21021)
    rows = []
    for case in range(40):
        n = rng.choice([250, 400, 700, 1200])
        ref = rnd_seq(rng, n)
        reads = []
        for _ in range(rng.randint(6, 30)):
            L = rng.choice([30, 40, 50, 75, 100, 150])
            L = min(L, n - 10)
            st = rng.randint(0, n - L)
            kind = rng.random()
            s = ref[st:st + L]
            if kind < 0.35: pass
            elif kind < 0.60: s = mutate(rng, s, rng.choice([1, 2, 3, 5]))
            elif kind < 0.80: s = mutate(rng, s, 0, [rng.choice([-3, -2, -1, 1, 2, 3])])
            elif kind < 0.90: s = mutate(rng, s, 3, [rng.choice([-2, 2])])
            else: s = rnd_seq(rng, L)
            if rng.random() < 0.5: s = rc(s)
            reads.append(s)
        hits = run_bowtie2([ref], reads)
        keep = [(r, h) for r, h in zip(reads, hits) if h is None or h['xs'] != h['score']]
        placed = [h for _, h in keep if h is not None]
        rows.append(dict(ref=ref, reads=[r for r, _ in keep], depth=depth_of(n, placed), aligned=len(placed),
                         dropped_ties=len(reads) - len(keep)))
    with open(path, 'w') as f:
        for r in rows: f.write(json.dumps(r) + '\n')
    print(f'{len(rows)} cases, {sum(r["aligned"] for r in rows)} aligned reads, {sum(len(r["reads"]) for r in rows)} reads, '
          f'{sum(r["dropped_ties"] for r in rows)} tied reads dropped')


def links_corpus(old, path):
    import sspace_links_oracle as sl
    import readpairs_oracle as rp
    rows = [json.loads(l) for l in open(old)]
    nchanged = 0
    with open(path, 'w') as f:
        for c in rows:
            contigs, pairs = c['contigs'], [tuple(p) for p in c['pairs']]
            flat = [m for p in pairs for m in p]
            hits = run_bowtie2(contigs, flat)
            placements, seen = [], set()
            for i, (r1, r2) in enumerate(pairs):
                h1, h2 = hits[2 * i], hits[2 * i + 1]
                if h1 is None or h2 is None: continue
                if c['unique'] and (h1['xs'] is not None or h2['xs'] is not None): continue
                b1, b2 = (rc(r1) if h1['rev'] else r1), (rc(r2) if h2['rev'] else r2)
                placements.append((h1['contig'], h1['pos'], span(h1), h1['rev'], h2['contig'], h2['pos'], span(h2), h2['rev'], b1, b2))
            kept = []
            for p in placements:
                # the footprint of a gapped mate is its aligned reference span, as BuildScaffoldLinksFromPairs uses
                if p[0] == p[4] or len(contigs[p[0]]) < c['z'] or len(contigs[p[4]]) < c['z']: continue
                comb = p[8] + ':' + p[9]
                rcomb = ''.join(COMP.get(ch, ch) for ch in reversed(comb))
                if comb in seen or rcomb in seen: continue
                seen.add(comb); kept.append(p[:8])
            chains = sl.run([len(x) for x in contigs], kept, c['insert'], c['sd'] / c['insert'], c['k'], c['a'], c['ori'], c['z'])
            links = rp.to_links(chains)
            nchanged += links != c['exp']
            c['exp_hamming_model'] = c['exp']
            c['exp'] = links
            c['placed'] = len(placements)
            f.write(json.dumps(c) + '\n')
    print(f'{len(rows)} cases, {nchanged} differ from the Hamming-model corpus, {sum(bool(json.loads(l)["exp"]) for l in open(path))} with links')


if __name__ == '__main__':
    if sys.argv[1] == 'coverage': coverage_corpus(sys.argv[2])
    elif sys.argv[1] == 'links': links_corpus(sys.argv[2], sys.argv[3])
    else: sys.exit(__doc__)
