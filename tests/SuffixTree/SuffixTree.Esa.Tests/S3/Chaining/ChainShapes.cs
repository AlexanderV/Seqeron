using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.S3.Chaining;

/// <summary>
/// The generators of the timed and the memory inputs (rows R7 and R12): anchors of one group (or of several, interleaved) from fixed seeds, deterministic.
/// </summary>
internal static class ChainShapes
{
    internal const int Count = 1_000_000;

    /// <summary>S1 clustered, S2 sparse, S3 long chains: the shapes of the row R7.</summary>
    internal static readonly string[] Names = ["S1", "S2", "S3"];

    /// <summary>
    /// The anchors of one group: <paramref name="count"/> of them, document <paramref name="document"/>, strand <paramref name="strand"/>, the coordinates growing from 0; every chain keeps its anchors in the order of the generator (the clusterer sorts them itself).
    /// </summary>
    internal static void Fill(string shape, ulong seed, long document, Strand strand, Span<Anchor> into, int stride = 1, int offset = 0, int count = -1)
    {
        int total = count < 0 ? into.Length : count;
        var rng = new SplitMix64(seed ^ ((ulong)document * 0x9E3779B97F4A7C15UL) ^ ((ulong)strand << 60));
        long query = 0;
        int made = 0;
        while (made < total)
        {
            int chain = shape switch
            {
                "S2" => 1,
                "S3" => 300 + rng.NextInt(701),
                _ => 1 + rng.NextInt(40),
            };
            chain = Math.Min(chain, total - made);
            long baseDiagonal = 1000 + rng.NextInt(100_000);
            long drift = 0, previousStart = baseDiagonal;
            for (int i = 0; i < chain; i++, made++)
            {
                long length = shape == "S3" ? 20 + rng.NextInt(41) : 20 + rng.NextInt(101);
                long gap = shape switch
                {
                    "S2" => 100 + rng.NextInt(301),
                    "S3" => rng.NextInt(31),
                    _ => rng.NextInt(91),
                };
                int roll = rng.NextInt(100);
                drift = Math.Clamp(drift + rng.NextInt(3) - 1 + (shape == "S3" ? 0 : rng.NextInt(3) - 1), -6, 6);
                if (i > 0 && roll < 5 && shape != "S2")
                {
                    // an overlapping pair: this anchor starts inside the previous one on the query
                    query -= Math.Min(length - 1, 1 + rng.NextInt(15));
                }
                else
                {
                    query += gap;
                }

                long start = query + baseDiagonal + drift;
                if (i > 0 && roll >= 97 && shape == "S1") start = previousStart;
                into[(made * stride) + offset] = new Anchor(document, start, query, length, strand);
                previousStart = start;
                query += length;
            }

            // between two chains: more than the maximum gap on the query and a new diagonal
            query += 200 + rng.NextInt(1800);
        }
    }

    /// <summary>The anchors of one group as the Genomics clusterer reads them.</summary>
    internal static List<(int Ref, int Query, int Length)> ForGenomics(Anchor[] anchors)
    {
        var list = new List<(int, int, int)>(anchors.Length);
        foreach (Anchor a in anchors) list.Add((checked((int)a.ReferenceOffset), checked((int)a.QueryOffset), checked((int)a.Length)));
        return list;
    }
}
