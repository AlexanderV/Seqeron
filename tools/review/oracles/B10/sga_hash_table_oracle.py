#!/usr/bin/env python3
"""Independent Python transcription of google::sparse_hash_map<string, V, std::hash<string>> bucket order
(sparsehash 2.0.x `sparsehashtable.h`: find_position, insert/resize_delta, move_from, maybe_shrink, erase, clear;
`hashtable-common.h`: sh_hashtable_settings::min_buckets / thresholds) and libstdc++ `std::_Hash_bytes` (64-bit),
used to cross-check SequenceAssembler's SgaHashVertexTable (B10 R13, F1070).

  python3 -I sga_hash_table_oracle.py selfcheck          std::hash<string> constants of g++ 13 (libstdc++)
  python3 -I sga_hash_table_oracle.py gen SEED N OUT.jsonl   N random operation sequences with the expected key order
"""
import json, random, sys

M64 = (1 << 64) - 1
MUL = 0xc6a4a7935bd1e995


def std_hash(s):
    b = s.encode('latin-1'); n = len(b); al = n & ~7
    h = (0xc70f6907 ^ ((n * MUL) & M64)) & M64
    for p in range(0, al, 8):
        d = int.from_bytes(b[p:p + 8], 'little')
        d = (d * MUL) & M64; d ^= d >> 47; d = (d * MUL) & M64
        h ^= d; h = (h * MUL) & M64
    if n & 7:
        d = int.from_bytes(b[al:], 'little')
        h ^= d; h = (h * MUL) & M64
    h ^= h >> 47; h = (h * MUL) & M64; h ^= h >> 47
    return h


def f32(x):
    import struct
    return struct.unpack('f', struct.pack('f', x))[0]


ENL = f32(0.8)
SHR = f32(0.32)


def min_buckets(num_elts, wanted):
    sz = 4
    while sz < wanted or num_elts >= int(f32(sz * ENL)):
        sz *= 2
    return sz


class Table:
    EMPTY, PRESENT, DELETED = 0, 1, 2

    def __init__(self):
        self.alloc(32)
        self.reset()

    def alloc(self, n):
        self.n = n; self.st = [0] * n; self.key = [None] * n; self.nonempty = 0; self.deleted = 0

    def reset(self):
        self.enl = int(f32(self.n * ENL)); self.shr = int(f32(self.n * SHR)); self.consider = False

    def size(self):
        return self.nonempty - self.deleted

    def pos(self, k):
        mask = self.n - 1; b = std_hash(k) & mask; ins = -1; pr = 0
        while True:
            if self.st[b] == 0:
                return (-1, b if ins < 0 else ins)
            if self.st[b] == 2:
                if ins < 0: ins = b
            elif self.key[b] == k:
                return (b, -1)
            pr += 1; b = (b + pr) & mask

    def move(self, wanted):
        to = min_buckets(self.size(), wanted)
        ost, okey, on = self.st, self.key, self.n
        self.alloc(to); mask = to - 1
        for i in range(on):
            if ost[i] == 1:
                pr = 0; b = std_hash(okey[i]) & mask
                while self.st[b]:
                    pr += 1; b = (b + pr) & mask
                self.st[b] = 1; self.key[b] = okey[i]; self.nonempty += 1
        self.reset()

    def shrink(self):
        rem = self.nonempty - self.deleted
        if self.shr > 0 and rem < self.shr and self.n > 32:
            sz = self.n // 2
            while sz > 32 and rem < int(f32(sz * SHR)):
                sz //= 2
            self.move(sz)
        self.consider = False

    def resize_delta(self, d):
        if self.consider: self.shrink()
        if self.n >= 4 and self.nonempty + d <= self.enl: return
        need = min_buckets(self.nonempty + d, 0)
        if need <= self.n: return
        to = min_buckets(self.nonempty - self.deleted + d, self.n)
        if to < need:
            target = int(f32((to * 2) * SHR))
            if self.nonempty - self.deleted + d >= target: to *= 2
        self.move(to)

    def insert(self, k):
        self.resize_delta(1)
        f, i = self.pos(k)
        if f >= 0: return
        if self.st[i] == 2: self.deleted -= 1
        else: self.nonempty += 1
        self.st[i] = 1; self.key[i] = k

    def erase(self, k):
        f, _ = self.pos(k)
        if f < 0: return
        self.st[f] = 2; self.key[f] = None; self.deleted += 1; self.consider = True

    def clear(self):
        self.st = [0] * self.n; self.key = [None] * self.n; self.nonempty = 0; self.deleted = 0; self.reset()

    def order(self):
        return [self.key[i] for i in range(self.n) if self.st[i] == 1]


def gen(seed, count, out):
    """Phases of growth, erasure (tombstones, shrink on the next insert), regrowth and sometimes clear + re-insertion (renameVertices)."""
    rng = random.Random(seed)
    with open(out, 'w') as f:
        for ci in range(count):
            t = Table(); ops = []; live = []; nxt = [0]
            pre = rng.choice(['r', 'read', 'contig-', 'HWI-ST1:12:'])

            def add():
                nxt[0] += 1; k = pre + str(nxt[0] * 7 + rng.randrange(5)); t.insert(k); ops.append(['i', k]); live.append(k)

            for _ in range(rng.choice([10, 25, 60, 150, 400])): add()
            for _ in range(rng.choice([1, 2, 3])):
                for _ in range(int(len(live) * rng.choice([0.1, 0.4, 0.7, 0.95]))):
                    k = live.pop(rng.randrange(len(live))); t.erase(k); ops.append(['e', k])
                for _ in range(rng.choice([0, 5, 40, 200])): add()
                if rng.random() < 0.3:
                    t.clear(); ops.append(['c', '']); live = []
                    for _ in range(rng.choice([5, 30, 100])): add()
            f.write(json.dumps(dict(name=f'h{seed}_{ci}', ops=ops, order=t.order(), buckets=t.n)) + '\n')


if sys.argv[1] == 'selfcheck':
    exp = {'': 6142509188972423790, 'a': 4993892634952068459, 'r0': 1504207210305086324, 'read-12345': 14501979796396030982,
           'contig-0': 4613687239672785317, 'contig-17': 2273525581360018967, '0123456789abcdef': 10613591747391057286,
           '0123456789abcdefg': 2203838674469644272, 'HWI-ST1:12:3456/1': 1601895678649265931, 'x': 13272411544345499535}
    assert all(std_hash(k) == v for k, v in exp.items()); print('std::hash<string> ok (10 values of g++ 13 libstdc++)')
else:
    gen(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
