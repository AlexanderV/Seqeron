using System.Buffers.Binary;
using System.Numerics;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-DBG-001 R25a: the k-mer hash of ABySS 2.3.7 (Common/Kmer.cpp getHashCode: CityHash64 of the first bytes() − 1 bytes of the 2-bit
// packed k-mer, Common/city.cc, CityHash 1.0 by Google), needed to reproduce the iteration order of the k-mer hash table of ABYSS.

public static partial class SequenceAssembler
{
    private const ulong CityK0 = 0xc3a5c85c97cb3127UL, CityK1 = 0xb492b66fbe98f273UL, CityK2 = 0x9ae16a3b2f90404fUL, CityK3 = 0xc949d7c7509e6557UL;

    /// <summary><c>Kmer::getHashCode</c> (A=0, C=1, G=2, T=3; the first base of a byte in its high bits).</summary>
    private static ulong AbyssKmerHash(string kmer)
    {
        int length = (kmer.Length + 3) / 4 - 1;
        Span<byte> packed = stackalloc byte[length];
        packed.Clear();
        for (int i = 0; i < length * 4; i++)
        {
            int code = kmer[i] switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };
            packed[i / 4] |= (byte)(code << (2 * (3 - i % 4)));
        }

        return CityHash64(packed);
    }

    private static ulong CityFetch64(ReadOnlySpan<byte> s, int offset) => BinaryPrimitives.ReadUInt64LittleEndian(s[offset..]);

    private static ulong CityShiftMix(ulong v) => v ^ (v >> 47);

    private static ulong CityHashLen16(ulong u, ulong v)
    {
        const ulong mul = 0x9ddfea08eb382d69UL;
        ulong a = (u ^ v) * mul;
        a ^= a >> 47;
        ulong b = (v ^ a) * mul;
        b ^= b >> 47;
        return b * mul;
    }

    /// <summary><c>CityHash64</c> (CityHash 1.0) for inputs of at most 64 bytes (the k-mers of ABySS with k ≤ 260).</summary>
    private static ulong CityHash64(ReadOnlySpan<byte> s)
    {
        int len = s.Length;
        if (len > 64) throw new ArgumentOutOfRangeException(nameof(s), "Only inputs of at most 64 bytes are supported.");
        if (len <= 16)
        {
            if (len > 8)
            {
                ulong a = CityFetch64(s, 0), b = CityFetch64(s, len - 8);
                return CityHashLen16(a, BitOperations.RotateRight(b + (ulong)len, len)) ^ b;
            }

            if (len >= 4)
            {
                ulong a = BinaryPrimitives.ReadUInt32LittleEndian(s);
                return CityHashLen16((ulong)len + (a << 3), BinaryPrimitives.ReadUInt32LittleEndian(s[(len - 4)..]));
            }

            if (len > 0)
            {
                uint y = s[0] + ((uint)s[len >> 1] << 8);
                uint z = (uint)len + ((uint)s[len - 1] << 2);
                return CityShiftMix(y * CityK2 ^ z * CityK3) * CityK2;
            }

            return CityK2;
        }

        if (len <= 32)
        {
            ulong a = CityFetch64(s, 0) * CityK1, b = CityFetch64(s, 8), c = CityFetch64(s, len - 8) * CityK2, d = CityFetch64(s, len - 16) * CityK0;
            return CityHashLen16(BitOperations.RotateRight(a - b, 43) + BitOperations.RotateRight(c, 30) + d,
                a + BitOperations.RotateRight(b ^ CityK3, 20) - c + (ulong)len);
        }

        {
            ulong z = CityFetch64(s, 24);
            ulong a = CityFetch64(s, 0) + ((ulong)len + CityFetch64(s, len - 16)) * CityK0;
            ulong b = BitOperations.RotateRight(a + z, 52);
            ulong c = BitOperations.RotateRight(a, 37);
            a += CityFetch64(s, 8);
            c += BitOperations.RotateRight(a, 7);
            a += CityFetch64(s, 16);
            ulong vf = a + z;
            ulong vs = b + BitOperations.RotateRight(a, 31) + c;
            a = CityFetch64(s, 16) + CityFetch64(s, len - 32);
            z = CityFetch64(s, len - 8);
            b = BitOperations.RotateRight(a + z, 52);
            c = BitOperations.RotateRight(a, 37);
            a += CityFetch64(s, len - 24);
            c += BitOperations.RotateRight(a, 7);
            a += CityFetch64(s, len - 16);
            ulong wf = a + z;
            ulong ws = b + BitOperations.RotateRight(a, 31) + c;
            ulong r = CityShiftMix((vf + ws) * CityK2 + (wf + vs) * CityK0);
            return CityShiftMix(r * CityK0 + vs) * CityK2;
        }
    }
}
