#!/usr/bin/env python3
"""Independent transcription of the SPAdes 3.15.5 raw-pair filter hashing (R16-WP11, F1402): XXH3_64bits_withSeed of an 8-byte value, the hll (precision 24) estimate and the
counting Bloom filter (2-bit cells, 3 hashes) of pair_info_count.cpp (adt/bf.hpp, adt/hll.hpp, ext/include/xxh/xxhash.h XXH3_len_4to8_64b + XXH3_rrmxmx, read as text).

usage:  python3 -I spades_hash_oracle.py vectors      prints the xxh3 vectors used by SequenceAssembler_DeBruijnSpadesR18a_Tests
        python3 -I spades_hash_oracle.py bloom N M    prints lookups of a deterministic Bloom filter scenario (N pairs added, cells 12*M)"""
import math, struct, sys

M64 = (1 << 64) - 1
ID_BIAS = 3        # graph_core.hpp IdStorage: id = index of the reclaiming map + 3; EdgeId::hash() = id
SECRET = bytes([0xb8, 0xfe, 0x6c, 0x39, 0x23, 0xa4, 0x4b, 0xbe, 0x7c, 0x01, 0x81, 0x2c, 0xf7, 0x21, 0xad, 0x1c, 0xde, 0xd4, 0x6d, 0xe9, 0x83, 0x90, 0x97, 0xdb])


def rotl(x, r):
    return ((x << r) | (x >> (64 - r))) & M64


def xxh3_8(value, seed):
    data = struct.pack('<Q', value)
    seed &= M64
    swapped = int.from_bytes(struct.pack('<I', seed & 0xffffffff), 'big')
    seed ^= (swapped << 32) & M64
    i1, i2 = struct.unpack('<II', data)
    bitflip = ((struct.unpack_from('<Q', SECRET, 8)[0] ^ struct.unpack_from('<Q', SECRET, 16)[0]) - seed) & M64
    h = ((i2 + (i1 << 32)) & M64) ^ bitflip
    h ^= rotl(h, 49) ^ rotl(h, 24)
    h = (h * 0x9FB21C651E98DF25) & M64
    h ^= (h >> 35) + 8
    h &= M64
    h = (h * 0x9FB21C651E98DF25) & M64
    return h ^ (h >> 28)


class Bloom:
    def __init__(self, cells):
        self.cells = max(cells, 1)
        self.c = [0] * self.cells

    def digest(self, a, b, i):
        return xxh3_8(a + ID_BIAS, (((b + ID_BIAS) * i) & M64) ^ i)

    def add(self, a, b):
        for i in range(3):
            k = self.digest(a, b, i) % self.cells
            if self.c[k] < 3:
                self.c[k] += 1

    def lookup(self, a, b):
        return min(self.c[self.digest(a, b, i) % self.cells] for i in range(3))


def hll_cardinality(digests, p=24):
    m = 1 << p
    reg = {}
    for d in digests:
        idx = d >> (64 - p)
        rest = d & ((1 << (64 - p)) - 1)
        clz = 64 if rest == 0 else 64 - rest.bit_length()
        rho = clz - p + 1
        if reg.get(idx, 0) < rho:
            reg[idx] = rho
    zeros = m - len(reg)
    alpha = 0.7213 / (1.0 + 1.079 / m)
    e = zeros + sum(2.0 ** -v for v in reg.values())
    res = alpha * m * m / e
    if res <= 5.0 * m / 2 and zeros > 0:
        return m * (math.log(m) - math.log(zeros))
    return res


if __name__ == '__main__':
    if sys.argv[1] == 'vectors':
        for v, s in [(0, 0), (1, 0), (3, 5), (12345, 678), (0xdeadbeefcafe, 0xffffffff), (2 ** 63 + 17, 2 ** 40 + 3)]:
            print(v, s, xxh3_8(v, s))
    elif sys.argv[1] == 'bloom':
        n, mm = int(sys.argv[2]), int(sys.argv[3])
        b = Bloom(12 * mm)
        pairs = [(2 * (i % 17) + 1, 2 * (i % 13) + 3 * (i // 17)) for i in range(n)]
        for a, c in pairs:
            b.add(a, c)
        print([b.lookup(a, c) for a, c in pairs[:20]])
        print(round(hll_cardinality([xxh3_8(a + ID_BIAS, c + ID_BIAS) for a, c in pairs]), 6))
