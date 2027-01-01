"""Oracle for B10 R4-WP9a: IDBA-UD hash-graph read-adjacency edges + HashAligner / CorrectReads (AssembleDeBruijnMultiK).

Independent transcription of loneknightpy/idba (master, opened as text):
  release/idba_ud.cpp         main loop (BuildHashGraph, AlignReads, CorrectReads, Iterate)
  graph/hash_graph.cpp/.h     InsertKmersWithPrefix, InsertUncountKmers, InsertInternalKmers, InsertExistKmers,
                              RefreshVertices/RefreshEdges, AddAllEdges, RestoreAndMergeEdges, AssembleFunc, GetNextVertexAdaptor
  graph/hash_graph_vertex.h   vertex = canonical k-mer + count + in/out BitEdges (adaptor swaps in/out on the reverse strand)
  assembly/assembly_utility.cpp  IterateHashGraph, InsertIterativeKmers, InsertExistKmers, AlignReads, CorrectReads
  misc/hash_aligner.h/.cpp    HashAligner (seed k-mer index with step, AlignRead, Match, HashAlignerRecord.ReverseComplement)
The data structures follow the C++ (canonical vertex table, 4-bit edge masks + shadow bits 4..7, adaptors), not the C# one
(dictionary look-up plus explicit chains).  Single thread = read order (idba_ud --num_threads 1); generated cases use odd k.

  python3 idba_oracle.py gen <seed> <n> <out.jsonl>
"""
import json, random, sys

COMP = str.maketrans('ACGT', 'TGCA')


def rc(s):
    return s.translate(COMP)[::-1]


def code(s):
    return ['ACGT'.index(c) for c in s]


class Cycle(Exception):
    pass


def key_of(kmer):
    """Kmer::unique_format: the smaller 2-bit integer, i.e. the comparison starts at the last base (kmer.h operator<)."""
    r = rc(kmer)
    return kmer if kmer[::-1] < r[::-1] else r


def hash_of(kmer):
    """Kmer::hash (kmer.h): xor of the four 64-bit words (base i at bits 2i, size in the top byte of word 3)."""
    words = [0, 0, 0, 0]
    for i, ch in enumerate(kmer):
        words[i >> 5] |= 'ACGT'.index(ch) << ((i & 31) << 1)
    words[3] |= len(kmer) << 56
    x = words[0] ^ words[1] ^ words[2] ^ words[3]
    return ((x * 1299709 + 104729) % (1 << 64)) % 323780508946331


class HashGraph:
    """HashGraph over the chained HashTable of container/hash_table.h: canonical k-mer -> [count, in_edges, out_edges]
    (bit i of out = next base i; bit i of in = complement of previous base).  Iteration = bucket 0 upwards, chain head first;
    4096 buckets, doubled before an insertion while size > 2 * buckets; insertion at the chain head; clear() keeps the buckets."""

    def __init__(self, k):
        self.k = k
        self.buckets = 1 << 12
        self.chains = {}            # bucket -> [key, ...] head first
        self.V = {}                 # key -> vertex (lookup only; the order is that of the chains)

    def clear(self):
        self.chains, self.V = {}, {}

    def reserve(self, capacity):
        if capacity <= self.buckets * 2:
            return
        n = self.buckets
        while capacity > n * 2:
            n *= 2
        old, self.chains, self.buckets = self.chains, {}, n
        for b in sorted(old):
            for key in old[b]:
                self.chains.setdefault(hash_of(key) & (n - 1), []).insert(0, key)

    def insert_node(self, key, vertex):                             # insert_unique of a new key
        self.reserve(len(self.V))
        self.chains.setdefault(hash_of(key) & (self.buckets - 1), []).insert(0, key)
        self.V[key] = vertex

    def keys(self):
        return [key for b in sorted(self.chains) for key in self.chains[b]]

    def key(self, kmer):
        return key_of(kmer)

    def find(self, kmer):
        key = self.key(kmer)
        v = self.V.get(key)
        return None if v is None else (v, kmer != key)

    def find_or_insert(self, kmer):
        key = self.key(kmer)
        self.reserve(len(self.V))
        v = self.V.get(key)
        if v is None:
            v = [0, 0, 0]
            self.insert_node(key, v)
        return v, kmer != key

    @staticmethod
    def get_in(a):
        v, rev = a
        return v[2] if rev else v[1]

    @staticmethod
    def get_out(a):
        v, rev = a
        return v[1] if rev else v[2]

    @staticmethod
    def add_in(a, x):
        v, rev = a
        v[2 if rev else 1] |= 1 << x

    @staticmethod
    def add_out(a, x):
        v, rev = a
        v[1 if rev else 2] |= 1 << x

    @staticmethod
    def rem_out(a, x):
        v, rev = a
        v[1 if rev else 2] &= ~(1 << x)

    def kmers_of(self, seq):
        k = self.k
        for i in range(k - 1, len(seq)):
            yield i, seq[i - k + 1:i + 1]

    # --- inserts -------------------------------------------------------------------------------------------------
    def insert_kmers(self, seq, count=True):                       # InsertKmersWithPrefix (all prefixes) / InsertUncountKmers
        c = code(seq)
        n = len(seq)
        for i, km in self.kmers_of(seq):
            a = self.find_or_insert(km)
            if count:
                a[0][0] += 1
            if i + 1 > self.k:
                self.add_in(a, 3 - c[i - self.k])
            if i + 1 < n:
                self.add_out(a, c[i + 1])

    def insert_exist_kmers(self, seq):                              # InsertExistKmers
        c = code(seq)
        n = len(seq)
        for i, km in self.kmers_of(seq):
            a = self.find(km)
            if a is None:
                continue
            a[0][0] += 1
            if i + 1 > self.k:
                self.add_in(a, 3 - c[i - self.k])
            if i + 1 < n:
                self.add_out(a, c[i + 1])

    def insert_internal_kmers(self, seq, min_count):               # InsertInternalKmers
        k = self.k
        c = code(seq)
        n = len(seq)
        found_index, found = [], []
        for i, km in self.kmers_of(seq):
            a = self.find(km)
            if a is None:
                continue
            if i + 1 > k:
                self.add_in(a, 3 - c[i - k] + 4)
            if i + 1 < n:
                self.add_out(a, c[i + 1] + 4)
            if a[0][0] >= min_count:
                found_index.append(i)
                found.append(a)
        flags = [0] * n
        for t in range(len(found_index) - 1):
            frm, to = found[t], found[t + 1]
            if (self.get_out(frm) & 15) == 0 and (self.get_in(to) & 15) == 0:
                for j in range(found_index[t] + 1, found_index[t + 1]):
                    flags[j] = 1
        if found_index:
            if self.get_in(found[0]) == 0:
                for j in range(k - 1, found_index[0]):
                    flags[j] = 1
            if self.get_out(found[-1]) == 0:
                for j in range(found_index[-1] + 1, n):
                    flags[j] = 1
        for i, km in self.kmers_of(seq):
            if flags[i]:
                a = self.find_or_insert(km)
                a[0][0] += 1
                if i + 1 > k:
                    self.add_in(a, 3 - c[i - k] + 4)
                if i + 1 < n:
                    self.add_out(a, c[i + 1] + 4)

    # --- refresh ---------------------------------------------------------------------------------------------------
    def refresh_vertices(self, min_count):
        self.chains = {b: [key for key in keys if self.V[key][0] >= min_count] for b, keys in self.chains.items()}
        self.V = {key: v for key, v in self.V.items() if v[0] >= min_count}

    def refresh_edges(self):                                        # RefreshEdgesFunc
        k = self.k
        for key, v in self.V.items():
            for rev in (False, True):
                a = (v, rev)
                km = rc(key) if rev else key
                for i in range(4):
                    if (self.get_out(a) >> i) & 1:
                        if self.find(km[1:] + 'ACGT'[i]) is None:
                            self.rem_out(a, i)
            if k % 2 == 0 and key == rc(key):
                v[1] = v[2] = v[1] | v[2]

    def restore_and_merge(self):
        for v in self.V.values():
            v[1] = (v[1] >> 4) | (v[1] & 15)
            v[2] = (v[2] >> 4) | (v[2] & 15)

    def add_all_edges(self):
        for v in self.V.values():
            v[1] = v[2] = 15
        self.refresh_edges()

    def clear_count(self):
        for v in self.V.values():
            v[0] = 0

    # --- assemble --------------------------------------------------------------------------------------------------
    def assemble_records(self):                                     # AssembleFunc + GetNextVertexAdaptor + IsLoop
        """(contig, counts, in, out) in table order; a contig that meets a locked vertex is discarded (LockPreempt fails)."""
        k = self.k
        locked = set()
        out = []
        for key in self.keys():
            if key in locked:
                continue
            locked.add(key)
            v0 = self.V[key]
            contig, counts, ine, oute = key, [v0[0]], v0[1], v0[2]
            dropped = False
            if key != rc(key):
                for _ in range(2):
                    cur = contig[-k:]
                    while True:
                        o = self.get_out(self.find(cur))
                        if bin(o).count('1') != 1:
                            break
                        nxt = cur[1:] + 'ACGT'[o.bit_length() - 1]
                        a = self.find(nxt)
                        if a is None or nxt == rc(nxt) or bin(self.get_in(a)).count('1') != 1:
                            break
                        if contig[:k] == nxt or contig[-k:] == rc(nxt):
                            break
                        nkey = self.key(nxt)
                        if nkey in locked:
                            dropped = True
                            break
                        locked.add(nkey)
                        contig += nxt[-1]
                        oute = self.get_out(a)
                        counts.append(a[0][0])
                        cur = nxt
                    if dropped:
                        break
                    contig, ine, oute = rc(contig), oute, ine
                    counts = counts[::-1]
            if not dropped:
                out.append((contig, counts, ine, oute))
        return out

    def assemble(self):
        return [r[0] for r in self.assemble_records()]


def pair_unique(contigs):
    return sorted(set(min(c, rc(c)) for c in contigs))


def plain_first_iteration(reads, k, double):
    """First k without hash-graph model: the ordinary assembly (all k-mers, implicit (k-1)-overlap edges) as multik_oracle.py."""
    hg = HashGraph(k)
    for r in reads:
        hg.insert_kmers(r, count=False)
    hg.add_all_edges()
    return hg.assemble()


def first_hash_graph(reads, k, min_count):
    """BuildHashGraph up to Assemble: BuildKmerFile (8 prefix partitions in one temporary table, dumped in table order) +
    ReadKmerFile + RefreshEdges + InsertInternalKmers + RestoreAndMergeEdges + RefreshEdges."""
    tmp = HashGraph(k)
    dump = []
    for prefix in range(8):
        for r in reads:
            c = code(r)
            n = len(r)
            for i, km in tmp.kmers_of(r):
                key = tmp.key(km)
                if ((hash_of(key) * 10619863 + 17977) % (1 << 64)) % 790738119649411319 & 7 != prefix:
                    continue
                a = tmp.find_or_insert(km)
                a[0][0] += 1
                if i + 1 > k:
                    tmp.add_in(a, 3 - c[i - k])
                if i + 1 < n:
                    tmp.add_out(a, c[i + 1])
        tmp.refresh_vertices(min_count)
        dump += [(key, tmp.V[key]) for key in tmp.keys()]
        tmp.clear()
    hg = HashGraph(k)
    hg.reserve(len(dump))
    for key, v in dump:
        hg.insert_node(key, v)
    hg.refresh_edges()
    for r in reads:
        hg.insert_internal_kmers(r, min_count)
    hg.restore_and_merge()
    hg.refresh_edges()
    return hg


def idba_first_iteration(reads, k, min_count):
    return first_hash_graph(reads, k, min_count).assemble()


def insert_iterative(old, seq, hg, new_k, old_k):                  # InsertIterativeKmers
    c = code(seq)
    n = len(seq)
    count = 0
    for j in range(n):
        if j + 1 < old_k:
            count = 0
            continue
        okm = seq[j - old_k + 1:j + 1]
        count = count + 1 if old.find(okm) is not None else 0
        if count >= new_k - old_k + 1:
            a = hg.find_or_insert(seq[j - new_k + 1:j + 1])
            a[0][0] += 1
            if j + 1 > new_k:
                hg.add_in(a, 3 - c[j - new_k])
            if j + 1 < n:
                hg.add_out(a, c[j + 1])


def iterate_hash_graph(reads, old_contigs, reserve, old_k, new_k, min_support):
    """IterateHashGraph + Iterate (RefreshEdges) up to Assemble; one table, cleared between its two uses."""
    hg = HashGraph(old_k)
    hg.reserve(reserve)
    for c in old_contigs:
        hg.insert_kmers(c, count=False)
    hg.add_all_edges()
    old = HashGraph(old_k)
    for c in hg.assemble():
        n = min(new_k, len(c))
        old.insert_kmers(c[:n])
        old.insert_kmers(c[len(c) - n:])
    hg.clear()
    hg.k = new_k
    for r in reads:
        insert_iterative(old, r, hg, new_k, old_k)
    hg.refresh_vertices(min_support)
    for c in old_contigs:
        hg.insert_kmers(c, count=False)
    hg.clear_count()
    for r in reads:
        hg.insert_exist_kmers(r)
    hg.refresh_edges()
    return hg


def iterate(reads, old_contigs, old_k, new_k, min_support):
    return iterate_hash_graph(reads, old_contigs, sum(map(len, old_contigs)), old_k, new_k, min_support).assemble()


# ----------------------------------------------------------------------------------------------------------------
# HashAligner + CorrectReads
# ----------------------------------------------------------------------------------------------------------------

class Aligner:
    def __init__(self, k, min_length, step, contigs):
        self.k, self.step = k, step
        self.contigs = contigs
        self.map = {}
        for cid, s in enumerate(contigs):
            if len(s) < min_length:
                continue
            length, last = 0, -1
            for i in range(len(s)):
                length += 1
                if length < k or i - last < step:
                    continue
                last = i
                km = s[i + 1 - k:i + 1]
                key = min(km, rc(km))
                if key == km:
                    pos = (cid, False, i + 1 - k)
                else:
                    pos = (cid, True, len(s) - (i + 1))
                self.map.setdefault(key, []).append(pos)

    def align(self, seq, min_match):
        """AlignRead(seq, records, min_match, max_records = 1): the unique valid placement or None."""
        k = self.k
        max_mismatch = len(seq) - min_match
        table, records = set(), []
        for i in range(len(seq)):
            if i + 1 < k:
                continue
            km = seq[i + 1 - k:i + 1]
            key = min(km, rc(km))
            for cid, is_rev, off in self.map.get(key, []):
                n = len(self.contigs[cid])
                if key != km:
                    is_rev = not is_rev
                    off = n - (off + k)
                frm = off - (i + 1 - k)
                to = frm + len(seq)
                if frm >= 0 and to <= n:
                    v = (cid, is_rev, frm)
                    if v in table:
                        continue
                    table.add(v)
                    ref = rc(self.contigs[cid]) if is_rev else self.contigs[cid]
                    mism = sum(1 for a, b in zip(seq, ref[frm:to]) if a != b)
                    if mism > max_mismatch:
                        match = 0
                    else:
                        match = len(seq) - mism
                    if match >= min_match:
                        if len(records) >= 1:
                            return None
                        records.append(dict(cid=cid, rev=is_rev, ref_from=frm, ref_to=to, n=n, match=match))
        return records[0] if len(records) == 1 else None


def correct_reads(reads, contigs, seed_k, min_contig, similar, max_mismatch, min_match=4):
    """idba_ud AlignReads + CorrectReads: returns (reads, contigs) after correction."""
    ali = Aligner(seed_k, min_contig, 2, contigs)
    recs = []
    for r in reads:
        recs.append(ali.align(r, int(len(r) * similar)))
    lens = sorted(len(r) for r in reads)
    read_length = lens[len(lens) // 2]
    scores = [[[0, 0, 0, 0] for _ in c] for c in contigs]
    overlap = [[0] * len(c) for c in contigs]
    for r, rec in zip(reads, recs):
        if rec is None:
            continue
        s, frm = r, rec['ref_from']
        if rec['rev']:
            s = rc(r)
            frm = rec['n'] - rec['ref_to']
        for j, ch in enumerate(s):
            scores[rec['cid']][frm + j]['ACGT'.index(ch)] += 1
            if min(j, len(s) - j) >= read_length // 3:
                overlap[rec['cid']][frm + j] += 1
    newc = [list(c) for c in contigs]
    best = [[-1] * len(c) for c in contigs]
    for i, c in enumerate(contigs):
        for j in range(len(c)):
            sc = scores[i][j]
            aux = sorted(sc)
            if aux[3] > aux[2] * 4 and aux[3] >= min_match and overlap[i][j] >= 1:
                b = max(t for t in range(4) if sc[t] == aux[3])
                newc[i][j] = 'ACGT'[b]
                best[i][j] = b
    newc = [''.join(c) for c in newc]
    out = []
    for r, rec in zip(reads, recs):
        if rec is None:
            out.append(r)
            continue
        s, frm = r, rec['ref_from']
        if rec['rev']:
            s = rc(r)
            frm = rec['n'] - rec['ref_to']
        cc = newc[rec['cid']]
        bb = best[rec['cid']]
        mc = sum(1 for j, ch in enumerate(s) if ch == cc[frm + j])
        confirmed = all(bb[frm + j] != -1 for j in range(len(s)))
        if mc >= len(s) - max_mismatch and confirmed:
            s2 = ''.join('ACGT'[bb[frm + j]] if bb[frm + j] != -1 and ch != cc[frm + j] else ch for j, ch in enumerate(s))
            s = s2
        out.append(rc(s) if rec['rev'] else s)
    return out, newc


# ----------------------------------------------------------------------------------------------------------------

def multik(c):
    reads, ks = c['reads'], c['ks']
    if c['firstHash']:
        contigs = idba_first_iteration(reads, ks[0], c['minCount'])
    else:
        contigs = plain_first_iteration(reads, ks[0], True)
    contigs = pair_unique(contigs)
    for i in range(1, len(ks)):
        if c['correct']:
            reads, contigs = correct_reads(reads, contigs, c['seed'], c['minLen'], c['similar'], c['maxMismatch'])
        contigs = pair_unique(iterate(reads, contigs, ks[i - 1], ks[i], c['minSupport']))
    return sorted(x for x in contigs if len(x) >= c['minLen'])


def gen_case(rng):
    n = rng.randint(300, 700)
    g = [rng.choice('ACGT') for _ in range(n)]
    if rng.random() < 0.8:
        L = rng.randint(12, 24)
        a = rng.randrange(0, n // 2 - L)
        b = rng.randrange(n // 2, n - L)
        g[b:b + L] = g[a:a + L]
    g = ''.join(g)
    rl = rng.randint(50, 80)
    base_cov = rng.choice([20, 30, 45])
    # uneven coverage: a low-depth stretch and a high-depth stretch
    lo = rng.randrange(0, n - 100)
    hi = rng.randrange(0, n - 100)
    reads = []
    for _ in range(n * base_cov // rl):
        s = rng.randrange(0, n - rl + 1)
        if lo <= s < lo + 100 and rng.random() < 0.6:
            continue
        r = g[s:s + rl]
        if rng.random() < 0.5:
            r = rc(r)
        for p in range(rl):
            if rng.random() < rng.choice([0.002, 0.01, 0.02]) / 1:
                r = r[:p] + rng.choice([x for x in 'ACGT' if x != r[p]]) + r[p + 1:]
        reads.append(r)
        if hi <= s < hi + 100 and rng.random() < 0.8:
            reads.append(r)
    # paired reads: mates are consecutive in the list (second mate reverse complement); order is irrelevant for this stage
    kmin = rng.choice([11, 13, 15])
    ks = [kmin]
    for _ in range(rng.randint(1, 3)):
        ks.append(ks[-1] + rng.choice([2, 4, 6]))
    ks = [x for x in ks if x < rl]
    return dict(reads=reads, ks=ks, minLen=rng.choice([20, 30, 45, 60]), minSupport=rng.choice([1, 1, 2]),
                correct=rng.random() < 0.75, seed=rng.choice([12, 16, 20, 25]), similar=rng.choice([0.9, 0.95]),
                maxMismatch=rng.choice([2, 3]), firstHash=rng.random() < 0.4, minCount=rng.choice([2, 2, 3]))


def estimate_distance(reads, contigs, seed_k, min_contig, similar):
    """EstimateDistance + Histgram::Trim(0.01): (mean, sd, pairs)."""
    ali = Aligner(seed_k, min_contig, 2, contigs)
    recs = [ali.align(r, int(len(r) * similar)) for r in reads]
    hist = {}
    size = 0
    for i in range(0, len(reads) - 1, 2):
        r1, r2 = recs[i], recs[i + 1]
        if r1 is None or r2 is None:
            continue
        # record2.ReverseComplement(): ref_to' = ref_length - ref_from; query_to' - query_from' terms cancel
        rev2 = not r2['rev']
        to2 = r2['n'] - r2['ref_from']
        if r1['cid'] == r2['cid'] and r1['rev'] == rev2:
            d = (to2 + len(reads[i + 1]) - len(reads[i + 1])) - (r1['ref_from'] - 0)
            hist[d] = hist.get(d, 0) + 1
            size += 1
    pairs = size
    trim = int(size * 0.01 / 2 + 0.5)
    vals = []
    s = 0
    for v in sorted(hist):
        if s + hist[v] <= trim:
            s += hist[v]; vals.append(v)
        else:
            break
    size -= s
    s = 0
    for v in sorted(hist, reverse=True):
        if s + hist[v] <= trim:
            s += hist[v]; vals.append(v)
        else:
            break
    size -= s
    for v in vals:
        hist.pop(v, None)
    tot = sum(v * c for v, c in hist.items())
    sq = sum(v * v * c for v, c in hist.items())
    if size == 0:
        return float('nan'), float('nan'), pairs
    mean = tot / size
    var = sq / size - mean * mean
    import math
    return mean, (math.sqrt(var) if var >= 0 else float('nan')), pairs


def gen_pairs_case(rng):
    n = rng.randint(400, 900)
    g = ''.join(rng.choice('ACGT') for _ in range(n))
    contigs = []
    pos = 0
    while pos < n - 100 and len(contigs) < 3:
        L = rng.randint(150, 450)
        c = g[pos:pos + L]
        contigs.append(c if rng.random() < 0.5 else rc(c))
        pos += L + rng.randint(0, 40)
    rl = rng.randint(36, 70)
    ins = rng.choice([150, 200, 250])
    sd = rng.choice([8, 15, 25])
    reads = []
    for _ in range(rng.choice([30, 60, 120])):
        f = max(2 * rl, int(rng.gauss(ins, sd)))
        s0 = rng.randrange(0, max(1, n - f))
        frag = g[s0:s0 + f]
        a, b = frag[:rl], rc(frag[-rl:])
        if rng.random() < 0.5:
            a, b = b, a                                       # swapped mates: opposite orientation, other strand
        a = ''.join(rng.choice([x for x in 'ACGT' if x != ch]) if rng.random() < 0.01 else ch for ch in a)
        reads += [a, b]
    return dict(reads=reads, contigs=contigs, minContig=rng.choice([0, 100, 200]), seed=rng.choice([12, 16, 20]),
                similar=rng.choice([0.9, 0.95]))


if __name__ == '__main__' and sys.argv[1] == 'genpairs':
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    valid = 0
    with open(out, 'w') as f:
        for _ in range(n):
            c = gen_pairs_case(rng)
            m, s, p = estimate_distance(c['reads'], c['contigs'], c['seed'], c['minContig'], c['similar'])
            c['expMean'] = None if m != m else m
            c['expSd'] = None if s != s else s
            c['expPairs'] = p
            valid += p > 0
            f.write(json.dumps(c) + '\n')
    print(f'{n} pair cases, {valid} with at least one counted pair')
    sys.exit(0)


def gen_correct_case(rng):
    n = rng.randint(200, 450)
    g = ''.join(rng.choice('ACGT') for _ in range(n))
    contigs = []
    pos = 0
    while pos < n - 40 and len(contigs) < 3:                  # 1-3 contigs, some with substitution errors, some short
        L = rng.randint(40, 220)
        c = list(g[pos:pos + L])
        for _ in range(rng.choice([0, 0, 1, 2])):
            p = rng.randrange(len(c)); c[p] = rng.choice([x for x in 'ACGT' if x != c[p]])
        c = ''.join(c)
        contigs.append(c if rng.random() < 0.5 else rc(c))
        pos += L + rng.randint(0, 30)
    rl = rng.randint(30, 70)
    reads = []
    for _ in range(n * rng.choice([6, 12, 25]) // rl):
        s0 = rng.randrange(0, n - rl + 1)
        r = g[s0:s0 + rl]
        if rng.random() < 0.5:
            r = rc(r)
        r = ''.join(rng.choice([x for x in 'ACGT' if x != ch]) if rng.random() < rng.choice([0.0, 0.01, 0.03]) else ch for ch in r)
        reads.append(r)
    return dict(reads=reads, contigs=contigs, minContig=rng.choice([0, 40, 80, 120]), seed=rng.choice([10, 14, 20, 30]),
                similar=rng.choice([0.85, 0.9, 0.95]), maxMismatch=rng.choice([1, 3, 5]), minMatch=rng.choice([4, 4, 2]))


if __name__ == '__main__' and sys.argv[1] == 'gencorrect':
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    changed = 0
    with open(out, 'w') as f:
        for _ in range(n):
            c = gen_correct_case(rng)
            r2, c2 = correct_reads(c['reads'], c['contigs'], c['seed'], c['minContig'], c['similar'], c['maxMismatch'], c['minMatch'])
            changed += (r2 != c['reads']) or (c2 != c['contigs'])
            c['expReads'], c['expContigs'] = r2, c2
            f.write(json.dumps(c) + '\n')
    print(f'{n} correction cases, {changed} change a read or a contig')
    sys.exit(0)

if __name__ == '__main__':
    assert sys.argv[1] == 'gen'
    seed, n, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rng = random.Random(seed)
    rows = changed = 0
    with open(out, 'w') as f:
        while rows < n:
            c = gen_case(rng)
            if len(c['ks']) < 2:
                continue
            try:
                exp = multik(c)
                c2 = dict(c); c2['correct'] = False; c2['firstHash'] = False
                plain = multik(c2)
            except Cycle:
                continue
            changed += exp != plain
            c['exp'] = exp
            f.write(json.dumps(c) + '\n')
            rows += 1
    print(f'{rows} cases, {changed} differ from the no-correction / plain-first-k run')
