using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Seeds;

/// <summary>The reads of the timed and memory rows of work package S3.5: <c>length</c> symbols cut from the text at a uniform start, each symbol replaced with probability 1 % by another of <c>A C G T</c>, from one <see cref="SplitMix64"/> stream.</summary>
internal static class SeedReads
{
    /// <summary>The length of a read.</summary>
    internal const int Length = 150;

    /// <summary>The seed of the reads.</summary>
    internal const ulong Seed = 4;

    /// <summary>Writes the next read into <paramref name="read"/>: the window of the text at a uniform start (through <paramref name="copy"/>, which writes the symbols from a position) with 1 % substitutions.</summary>
    internal static void Next(SplitMix64 rng, long textLength, Span<char> read, CopyFrom copy)
    {
        long start = (long)(rng.Next() % (ulong)(textLength - read.Length));
        copy(start, read);
        const string alphabet = "ACGT";
        for (int i = 0; i < read.Length; i++)
        {
            if (rng.Next() % 100 != 0) continue;
            char old = read[i], other;
            do other = alphabet[(int)(rng.Next() % 4)];
            while (other == old);
            read[i] = other;
        }
    }

    /// <summary>Writes the symbols of the text from a position into the span.</summary>
    internal delegate void CopyFrom(long position, Span<char> destination);
}
