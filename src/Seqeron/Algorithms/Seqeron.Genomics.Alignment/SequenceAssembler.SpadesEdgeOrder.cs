using System.Buffers.Binary;

namespace Seqeron.Genomics.Alignment;

/// <summary>Numbering of the initial edges of the SPAdes graph (F1160-F1189).</summary>
public enum SpadesEdgeIdOrder
{
    /// <summary>The numbering of the earlier port: pairs in ascending order of the smaller strand sequence, the smaller strand first (an explicit mode since the default flip, F1220).</summary>
    SortedSequence = 0,

    /// <summary>
    /// The default: the numbering of <c>spades-core</c> 3.15.5: the edges are the list <c>UnbranchingPathExtractor::ExtractUnbranchingPaths</c> builds by iterating the k-mer index
    /// (segment <c>XXH3_64bits(words) * segments &gt;&gt; 64</c>, inside a segment ascending by the 64-bit words of the 2-bit packed k-mer), followed by the perfect loops;
    /// edge <c>i</c> gets id <c>2*i</c> (its conjugate <c>2*i + 1</c>) and is the larger of the two strands. The (coverage, id) order of the tip clipper follows these ids.
    /// </summary>
    KmerIndex = 1,
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// The iteration order of the SPAdes k-mer index (<c>kmer_index.hpp</c>, <c>kmer_buckets.hpp</c>, <c>kmer_index_builder.hpp</c>, <c>perfect_hash_map_builder.hpp</c> of v3.15.5):
    /// the extension index is a <c>KeyIteratingMap</c>, so <c>kmer_begin()</c> walks the merged final k-mer file, i.e. the buckets one after the other (the bucket of a k-mer is
    /// <c>multiply_high_u64(XXH3_64bits(data words, seed 0), segments)</c>, <c>segments = 10 * threads</c>) and inside a bucket the k-mers sorted by <c>array_less</c> on their
    /// little-endian 64-bit words (nucleotide <c>i</c> in bits <c>2*(i%32)</c> of word <c>i/32</c>, A=0 C=1 G=2 T=3). The minimal perfect hash (BooPHF) only maps k-mers to
    /// array slots and never decides the iteration order.
    /// </summary>
    /// <summary>The initial edges of the SPAdes graph of the (k+1)-mers of <paramref name="reads"/> (no simplification) with their ids, for tests of <see cref="SpadesEdgeIdOrder"/>.</summary>
    internal static IReadOnlyList<(int Id, string Seq)> SpadesInitialEdges(IReadOnlyList<string> reads, int k, int segments)
        => SpadesGraph.Build(k, CountCanonicalKPlusOneMers(reads.Select(r => SpadesLongestValidRead(r)).ToList(), k), Array.Empty<string>(), null, segments).InitialEdges();

    internal static class SpadesKmerIndexOrder
    {
        private static ReadOnlySpan<byte> Secret => new byte[]
        {
            0xb8, 0xfe, 0x6c, 0x39, 0x23, 0xa4, 0x4b, 0xbe, 0x7c, 0x01, 0x81, 0x2c, 0xf7, 0x21, 0xad, 0x1c,
            0xde, 0xd4, 0x6d, 0xe9, 0x83, 0x90, 0x97, 0xdb, 0x72, 0x40, 0xa4, 0xa4, 0xb7, 0xb3, 0x67, 0x1f,
            0xcb, 0x79, 0xe6, 0x4e, 0xcc, 0xc0, 0xe5, 0x78, 0x82, 0x5a, 0xd0, 0x7d, 0xcc, 0xff, 0x72, 0x21,
            0xb8, 0x08, 0x46, 0x74, 0xf7, 0x43, 0x24, 0x8e, 0xe0, 0x35, 0x90, 0xe6, 0x81, 0x3a, 0x26, 0x4c,
            0x3c, 0x28, 0x52, 0xbb, 0x91, 0xc3, 0x00, 0xcb, 0x88, 0xd0, 0x65, 0x8b, 0x1b, 0x53, 0x2e, 0xa3,
            0x71, 0x64, 0x48, 0x97, 0xa2, 0x0d, 0xf9, 0x4e, 0x38, 0x19, 0xef, 0x46, 0xa9, 0xde, 0xac, 0xd8,
            0xa8, 0xfa, 0x76, 0x3f, 0xe3, 0x9c, 0x34, 0x3f, 0xf9, 0xdc, 0xbb, 0xc7, 0xc7, 0x0b, 0x4f, 0x1d,
            0x8a, 0x51, 0xe0, 0x4b, 0xcd, 0xb4, 0x59, 0x31, 0xc8, 0x9f, 0x7e, 0xc9, 0xd9, 0x78, 0x73, 0x64,
            0xea, 0xc5, 0xac, 0x83, 0x34, 0xd3, 0xeb, 0xc3, 0xc5, 0x81, 0xa0, 0xff, 0xfa, 0x13, 0x63, 0xeb,
            0x17, 0x0d, 0xdd, 0x51, 0xb7, 0xf0, 0xda, 0x49, 0xd3, 0x16, 0x55, 0x26, 0x29, 0xd4, 0x68, 0x9e,
            0x2b, 0x16, 0xbe, 0x58, 0x7d, 0x47, 0xa1, 0xfc, 0x8f, 0xf8, 0xb8, 0xd1, 0x7a, 0xd0, 0x31, 0xce,
            0x45, 0xcb, 0x3a, 0x8f, 0x95, 0x16, 0x04, 0x28, 0xaf, 0xd7, 0xfb, 0xca, 0xbb, 0x4b, 0x40, 0x7e,
        };

        private const ulong Prime64One = 0x9E3779B185EBCA87UL;
        private const int MaxK = 128;

        private static ulong Read64(ReadOnlySpan<byte> p, int o) => BinaryPrimitives.ReadUInt64LittleEndian(p[o..]);
        private static uint Read32(ReadOnlySpan<byte> p, int o) => BinaryPrimitives.ReadUInt32LittleEndian(p[o..]);

        private static ulong Fold(ulong a, ulong b)
        {
            ulong hi = Math.BigMul(a, b, out ulong lo);
            return lo ^ hi;
        }

        private static ulong Avalanche(ulong h)
        {
            h ^= h >> 37;
            h *= 0x165667919E3779F9UL;
            return h ^ (h >> 32);
        }

        private static ulong Rrmxmx(ulong h, ulong len)
        {
            h ^= ulong.RotateLeft(h, 49) ^ ulong.RotateLeft(h, 24);
            h *= 0x9FB21C651E98DF25UL;
            h ^= (h >> 35) + len;
            h *= 0x9FB21C651E98DF25UL;
            return h ^ (h >> 28);
        }

        private static ulong Mix16(ReadOnlySpan<byte> input, int io, int so)
            => Fold(Read64(input, io) ^ Read64(Secret, so), Read64(input, io + 8) ^ Read64(Secret, so + 8));

        /// <summary><c>XXH3_64bits</c> (seed 0, default secret) of 4..128 bytes (<c>XXH3_len_4to8_64b</c>, <c>XXH3_len_9to16_64b</c>, <c>XXH3_len_17to128_64b</c>); a k-mer of at most 128 nucleotides has at most 32 bytes.</summary>
        internal static ulong Xxh3_64(ReadOnlySpan<byte> input)
        {
            int len = input.Length;
            if (len < 4 || len > 128)
                throw new ArgumentOutOfRangeException(nameof(input), "Only 4..128 bytes are supported (k-mers of at most 128 nucleotides).");

            if (len > 16)
            {
                ulong acc = (ulong)len * Prime64One;
                if (len > 32)
                {
                    if (len > 64)
                    {
                        if (len > 96)
                        {
                            acc += Mix16(input, 48, 96);
                            acc += Mix16(input, len - 64, 112);
                        }

                        acc += Mix16(input, 32, 64);
                        acc += Mix16(input, len - 48, 80);
                    }

                    acc += Mix16(input, 16, 32);
                    acc += Mix16(input, len - 32, 48);
                }

                acc += Mix16(input, 0, 0);
                acc += Mix16(input, len - 16, 16);
                return Avalanche(acc);
            }

            if (len > 8)
            {
                ulong bitflip1 = Read64(Secret, 24) ^ Read64(Secret, 32);
                ulong bitflip2 = Read64(Secret, 40) ^ Read64(Secret, 48);
                ulong lo = Read64(input, 0) ^ bitflip1;
                ulong hi = Read64(input, len - 8) ^ bitflip2;
                ulong acc = (ulong)len + BinaryPrimitives.ReverseEndianness(lo) + hi + Fold(lo, hi);
                return Avalanche(acc);
            }

            {
                ulong input1 = Read32(input, 0);
                ulong input2 = Read32(input, len - 4);
                ulong bitflip = Read64(Secret, 8) ^ Read64(Secret, 16);
                ulong input64 = input2 + (input1 << 32);
                return Rrmxmx(input64 ^ bitflip, (ulong)len);
            }
        }

        /// <summary>The 64-bit words of a k-mer: nucleotide <c>i</c> in bits <c>2*(i%32)</c> of word <c>i/32</c>.</summary>
        internal static ulong[] Words(string kmer)
        {
            var w = new ulong[(kmer.Length + 31) / 32];
            ulong word = 0;
            for (int i = 0; i < kmer.Length; i++)
            {
                char c = kmer[i];
                if (c is not ('A' or 'C' or 'G' or 'T')) throw new ArgumentException("Only A, C, G, T are allowed.", nameof(kmer));
                // bits 1-2 of the ASCII code: A 00, C 01, T 10, G 11; xor with the higher bit gives A=0 C=1 G=2 T=3 without a branch
                ulong code = (ulong)(((c >> 1) ^ (c >> 2)) & 3);
                word |= code << ((i & 31) * 2);
                if ((i & 31) == 31 || i == kmer.Length - 1)
                {
                    w[i >> 5] = word;
                    word = 0;
                }
            }

            return w;
        }

        /// <summary>Segment (bucket) of a k-mer: <c>multiply_high_u64(XXH3_64bits(words), segments)</c>.</summary>
        internal static int Segment(ReadOnlySpan<ulong> words, int segments)
        {
            if (segments == 1) return 0;
            Span<byte> bytes = stackalloc byte[words.Length * 8];
            for (int i = 0; i < words.Length; i++)
                BinaryPrimitives.WriteUInt64LittleEndian(bytes[(i * 8)..], words[i]);
            return (int)Math.BigMul(Xxh3_64(bytes), (ulong)segments, out _);
        }

        /// <summary><c>XXH3_128bits</c> (seed 0, default secret) of 4..128 bytes (<c>XXH3_len_4to8_128b</c>, <c>XXH3_len_9to16_128b</c>, <c>XXH3_len_17to128_128b</c>), as (high64, low64).</summary>
        internal static (ulong High, ulong Low) Xxh3_128(ReadOnlySpan<byte> input)
        {
            const ulong prime64Two = 0xC2B2AE3D27D4EB4FUL, prime64Four = 0x85EBCA77C2B2AE63UL, prime32TwoMinusOne = 0x85EBCA76UL;
            int len = input.Length;
            if (len < 4 || len > 128)
                throw new ArgumentOutOfRangeException(nameof(input), "Only 4..128 bytes are supported (k-mers of at most 128 nucleotides).");

            if (len <= 8)
            {
                ulong input64 = Read32(input, 0) + ((ulong)Read32(input, len - 4) << 32);
                ulong keyed = input64 ^ (Read64(Secret, 16) ^ Read64(Secret, 24));
                ulong high = Math.BigMul(keyed, Prime64One + ((ulong)len << 2), out ulong low);
                high += low << 1;
                low ^= high >> 3;
                low ^= low >> 35;
                low *= 0x9FB21C651E98DF25UL;
                low ^= low >> 28;
                return (Avalanche(high), low);
            }

            if (len <= 16)
            {
                ulong flipLow = Read64(Secret, 32) ^ Read64(Secret, 40), flipHigh = Read64(Secret, 48) ^ Read64(Secret, 56);
                ulong inputLow = Read64(input, 0), inputHigh = Read64(input, len - 8);
                ulong high = Math.BigMul(inputLow ^ inputHigh ^ flipLow, Prime64One, out ulong low);
                low += (ulong)(len - 1) << 54;
                inputHigh ^= flipHigh;
                high += inputHigh + (inputHigh & 0xFFFFFFFFUL) * prime32TwoMinusOne;
                low ^= BinaryPrimitives.ReverseEndianness(high);
                ulong productHigh = Math.BigMul(low, prime64Two, out ulong productLow);
                productHigh += high * prime64Two;
                return (Avalanche(productHigh), Avalanche(productLow));
            }

            ulong accLow = (ulong)len * Prime64One, accHigh = 0;
            if (len > 32)
            {
                if (len > 64)
                {
                    if (len > 96) Mix32(ref accLow, ref accHigh, input, 48, len - 64, 96);
                    Mix32(ref accLow, ref accHigh, input, 32, len - 48, 64);
                }

                Mix32(ref accLow, ref accHigh, input, 16, len - 32, 32);
            }

            Mix32(ref accLow, ref accHigh, input, 0, len - 16, 0);
            ulong sumLow = accLow + accHigh;
            ulong sumHigh = accLow * Prime64One + accHigh * prime64Four + (ulong)len * prime64Two;
            return (0UL - Avalanche(sumHigh), Avalanche(sumLow));
        }

        /// <summary><c>XXH128_mix32B</c>.</summary>
        private static void Mix32(ref ulong low, ref ulong high, ReadOnlySpan<byte> input, int first, int second, int secret)
        {
            low += Mix16(input, first, secret);
            low ^= Read64(input, second) + Read64(input, second + 8);
            high += Mix16(input, second, secret + 16);
            high ^= Read64(input, first) + Read64(input, first + 8);
        }

        /// <summary>
        /// The position of every key in the <c>boomphf::mphf</c> of one index segment (<c>BooPHF.h</c>, gamma 4, 25 levels, the hash of level 0 / 1 the high / low half of <c>XXH3_128bits</c> and then
        /// <c>XorshiftHashFunctors::next</c>) as the (level, bit) it is placed in; the ranks, and so the k-mer indexes within the segment, increase in this order.
        /// </summary>
        internal static Dictionary<string, (int Level, ulong Bit)> MphfPositions(IReadOnlyCollection<string> keys)
        {
            var names = new string[keys.Count];
            var hashes = new (ulong High, ulong Low)[keys.Count];
            var bytes = new byte[32];
            int n = 0;
            foreach (string key in keys)
            {
                var words = Words(key);
                for (int i = 0; i < words.Length; i++) BinaryPrimitives.WriteUInt64LittleEndian(bytes.AsSpan(i * 8), words[i]);
                names[n] = key;
                hashes[n++] = Xxh3_128(bytes.AsSpan(0, words.Length * 8));
            }

            var positions = MphfPositions(hashes);
            var result = new Dictionary<string, (int, ulong)>(keys.Count, StringComparer.Ordinal);
            for (int i = 0; i < n; i++) result[names[i]] = positions[i];
            return result;
        }

        /// <summary><see cref="MphfPositions(IReadOnlyCollection{string})"/> for keys given by their <c>XXH3_128bits</c> value; element <c>i</c> of the result belongs to <paramref name="hashes"/>[i].</summary>
        internal static (int Level, ulong Bit)[] MphfPositions(ReadOnlySpan<(ulong High, ulong Low)> hashes)
        {
            int n = hashes.Length;
            var result = new (int, ulong)[n];
            if (n == 0) return result;
            // the keys not placed yet, in their order; each level compacts them in place
            var pending = new (int Key, ulong S0, ulong S1, ulong Hash)[n];
            for (int i = 0; i < n; i++) pending[i] = (i, hashes[i].High, hashes[i].Low, hashes[i].High);
            int count = n;

            for (int level = 0; level < MphfLevels && count > 0; level++)
            {
                ulong size = MphfLevelSize(n, level);
                var seen = new System.Collections.BitArray(checked((int)size));
                var collided = new System.Collections.BitArray(seen.Length);
                for (int i = 0; i < count; i++)
                {
                    ref var p = ref pending[i];
                    if (level == 1) p.Hash = p.S1;
                    else if (level > 1) p.Hash = XorshiftNext(ref p.S0, ref p.S1);

                    int bit = (int)Math.BigMul(p.Hash, size, out _);
                    if (seen[bit]) collided[bit] = true;
                    else seen[bit] = true;
                }

                int kept = 0;
                for (int i = 0; i < count; i++)
                {
                    var p = pending[i];
                    ulong bit = Math.BigMul(p.Hash, size, out _);
                    if (!collided[(int)bit]) result[p.Key] = (level, bit);
                    else pending[kept++] = p;
                }

                count = kept;
            }

            for (int i = 0; i < count; i++) result[pending[i].Key] = (MphfLevels, 0);       // the final hash (in practice only keys given twice)
            return result;
        }

        /// <summary>The bit-array levels of <c>boomphf::mphf</c> (25 levels, the last one is the final hash).</summary>
        internal const int MphfLevels = 24;

        /// <summary><c>mphf::setup</c>: <c>hash_domain</c> of one level for <paramref name="n"/> keys (gamma 4).</summary>
        internal static ulong MphfLevelSize(int n, int level)
        {
            const double gamma = 4.0;
            ulong domain = (ulong)Math.Ceiling(n * gamma);
            double collision = 1.0 - Math.Pow((gamma * n - 1) / (gamma * n), n - 1);
            ulong size = ((ulong)(domain * Math.Pow(collision, level)) + 63) / 64 * 64;
            return size == 0 ? 64 : size;
        }

        /// <summary><c>XorshiftHashFunctors::next</c>: the hash of level 2 and on.</summary>
        internal static ulong XorshiftNext(ref ulong state0, ref ulong state1)
        {
            ulong s1 = state0, s0 = state1;
            state0 = s0;
            s1 ^= s1 << 23;
            state1 = s1 ^ s0 ^ (s1 >> 17) ^ (s0 >> 26);
            return state1 + s0;
        }

        internal static (int Segment, ulong[] Words) Key(string kmer, int segments)
        {
            if (kmer.Length > MaxK) throw new ArgumentOutOfRangeException(nameof(kmer));
            var w = Words(kmer);
            return (Segment(w, segments), w);
        }

        internal static int Compare((int Segment, ulong[] Words) a, (int Segment, ulong[] Words) b)
        {
            if (a.Segment != b.Segment) return a.Segment.CompareTo(b.Segment);
            for (int i = 0; i < a.Words.Length; i++)
                if (a.Words[i] != b.Words[i]) return a.Words[i].CompareTo(b.Words[i]);
            return 0;
        }
    }
}
