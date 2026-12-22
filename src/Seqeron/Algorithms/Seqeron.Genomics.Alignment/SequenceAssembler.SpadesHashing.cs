using System.Buffers.Binary;
using System.Numerics;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// The three hashing structures of the SPAdes <c>PairInfoCount</c> raw-pair filter (<c>pair_info_count.cpp</c>, <c>adt/bf.hpp</c>, <c>adt/hll.hpp</c>, <c>ext/include/xxh/xxhash.h</c>, tag v3.15.5):
    /// <c>XXH3_64bits_withSeed</c> of the 8-byte edge id, the <c>hll::hll_with_hasher</c> (precision 24) that estimates the number of edge pairs ("Edge pairs") and the
    /// <c>bf::counting_bloom_filter</c> (2-bit saturating counters, 3 hashes, 12 cells per estimated edge pair) whose over-counts on hash collisions let a raw point survive
    /// the <c>raw_filter_threshold</c> that an exact counter would drop. The hash of an edge is its integer id (<c>EdgeId::hash() = id_</c>: the port's id + <see cref="IdBias"/>), so the filter is deterministic and equals
    /// the reference whenever the port's edge ids equal the reference ids (<see cref="SpadesEdgeIdOrder.KmerIndex"/>; the id allocation follows the reference: <c>ReclaimingIdDistributor</c> with <c>clear_state()</c> at every pipeline stage and the real <c>SplitEdge</c> / <c>GlueEdges</c> sequence of the bulge remover, F1403).
    /// </summary>
    internal static class SpadesPairHashing
    {
        // XXH3_kSecret[8..24)
        private static readonly ulong SecretWord1 = BinaryPrimitives.ReadUInt64LittleEndian(new byte[] { 0x7c, 0x01, 0x81, 0x2c, 0xf7, 0x21, 0xad, 0x1c });
        private static readonly ulong SecretWord2 = BinaryPrimitives.ReadUInt64LittleEndian(new byte[] { 0xde, 0xd4, 0x6d, 0xe9, 0x83, 0x90, 0x97, 0xdb });

        /// <summary><c>XXH3_64bits_withSeed(&amp;value, 8, seed)</c> (<c>XXH3_len_4to8_64b</c> + <c>XXH3_rrmxmx</c>; the 8 bytes are the little-endian bytes of <paramref name="value"/>).</summary>
        internal static ulong Xxh3Seeded(ulong value, ulong seed)
        {
            seed ^= (ulong)BinaryPrimitives.ReverseEndianness((uint)seed) << 32;
            uint input1 = (uint)value;
            uint input2 = (uint)(value >> 32);
            ulong bitflip = (SecretWord1 ^ SecretWord2) - seed;
            ulong keyed = (input2 + ((ulong)input1 << 32)) ^ bitflip;
            keyed ^= BitOperations.RotateLeft(keyed, 49) ^ BitOperations.RotateLeft(keyed, 24);
            keyed *= 0x9FB21C651E98DF25UL;
            keyed ^= (keyed >> 35) + 8;
            keyed *= 0x9FB21C651E98DF25UL;
            return keyed ^ (keyed >> 28);
        }

        /// <summary><c>EdgePairHash</c> of <c>EdgePairCounterFiller</c>: <c>XXH3_64bits_withSeed(&amp;first.hash(), 8, second.hash())</c>.</summary>
        /// <summary><c>ObservableGraph::ID_BIAS</c>: the edge ids of SPAdes are the index of the reclaiming id map plus 3 (<c>IdStorage</c>), the hash of an edge is that id.</summary>
        internal const int IdBias = 3;
        internal static ulong EdgePairHash(int first, int second) => Xxh3Seeded((ulong)(first + IdBias), (ulong)(second + IdBias));

        /// <summary><c>hll::hll&lt;24&gt;</c>: 2^24 registers (kept sparse here; the estimate only needs the zero-register count in the linear-counting range, the harmonic sum otherwise).</summary>
        internal sealed class HyperLogLog
        {
            private const int Precision = 24;
            private const ulong M = 1UL << Precision;
            private readonly Dictionary<uint, byte> _registers = new();

            public void Add(ulong digest)
            {
                uint id = (uint)(digest >> (64 - Precision));
                ulong rest = digest & ~((M - 1) << (64 - Precision));
                int clz = rest == 0 ? 64 : BitOperations.LeadingZeroCount(rest);
                byte rho = (byte)(clz - Precision + 1);
                if (!_registers.TryGetValue(id, out byte old) || old < rho) _registers[id] = rho;
            }

            /// <summary><c>hll::cardinality</c>: raw estimate, replaced by linear counting <c>m (ln m − ln zeros)</c> when it is at most 2.5 m and a register is still zero.</summary>
            public double Cardinality()
            {
                double alpha = 0.7213 / (1.0 + 1.079 / (double)(1UL << Precision));
                double res = alpha * M * M;
                double e = (double)(M - (ulong)_registers.Count);
                foreach (var b in _registers.OrderBy(x => x.Key)) e += Math.Pow(2.0, -(double)b.Value);
                ulong zeros = M - (ulong)_registers.Count;
                res /= e;
                if (res <= 5.0 * M / 2 && zeros > 0)
                    return M * (Math.Log((double)M) - Math.Log((double)zeros));
                return res;
            }
        }

        /// <summary><c>bf::counting_bloom_filter&lt;std::pair&lt;EdgeId, EdgeId&gt;, 2&gt;</c> with 3 hash functions (<c>seed i</c>: <c>XXH3(first.hash(), (second.hash() * i) ^ i)</c>).</summary>
        internal sealed class CountingBloomFilter
        {
            private const int Width = 2;
            private const int CellsPerEntry = 64 / Width;
            private const ulong CellMask = (1UL << Width) - 1;
            private const int NumHashes = 3;
            private readonly ulong _cells;
            private readonly ulong[] _data;

            public CountingBloomFilter(ulong cells)
            {
                _cells = Math.Max(cells, 1UL);
                _data = new ulong[(_cells * Width + 63) / 64];
            }

            private static ulong Digest(int first, int second, int i) => Xxh3Seeded((ulong)(first + IdBias), ((ulong)(second + IdBias) * (ulong)i) ^ (ulong)i);

            public void Add(int first, int second)
            {
                for (int i = 0; i < NumHashes; i++)
                {
                    ulong cell = Digest(first, second, i) % _cells;
                    ulong pos = cell / CellsPerEntry;
                    int epos = (int)(cell - pos * CellsPerEntry);
                    ulong mask = CellMask << (Width * epos);
                    if ((_data[pos] & mask) != mask) _data[pos] += 1UL << (Width * epos);
                }
            }

            public int Lookup(int first, int second)
            {
                ulong val = CellMask;
                for (int i = 0; i < NumHashes; i++)
                {
                    ulong cell = Digest(first, second, i) % _cells;
                    ulong pos = cell / CellsPerEntry;
                    int epos = (int)(cell - pos * CellsPerEntry);
                    ulong cval = (_data[pos] >> (Width * epos)) & CellMask;
                    if (val > cval) val = cval;
                }

                return (int)val;
            }
        }
    }
}
