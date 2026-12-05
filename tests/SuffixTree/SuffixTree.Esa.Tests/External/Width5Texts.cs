using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.External;

/// <summary>Texts of the width-5 tests (work package S2.7).</summary>
internal static class Width5Texts
{
    /// <summary>A random text followed by a copy of its first <paramref name="repeat"/> symbols: the LCP array has entries above 254, so the container has an LCP_OVERFLOW section.</summary>
    internal static string WithOverflow(int length, int sigma, ulong seed, int repeat)
    {
        string random = StringFamilies.Random(length, sigma, seed);
        return string.Concat(random, random.AsSpan(0, repeat));
    }

    /// <summary>The text of 1,800 symbols with an overflow list that the corruption tests of the reader use.</summary>
    internal static string Overflow1800 => WithOverflow(1_500, 4, 21, 300);
}
