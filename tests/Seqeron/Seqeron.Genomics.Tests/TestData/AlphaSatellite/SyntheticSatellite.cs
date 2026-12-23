namespace Seqeron.Genomics.Tests.TestData.AlphaSatellite;

/// <summary>Random DNA and tandem arrays of random monomers for the centromere tests.</summary>
internal static class SyntheticSatellite
{
    internal static string Random(int length, int seed)
    {
        var random = new Random(seed);
        return string.Create(length, random, static (chars, rng) =>
        {
            for (int i = 0; i < chars.Length; i++)
                chars[i] = "ACGT"[rng.Next(4)];
        });
    }

    /// <summary>An array of exactly <paramref name="length"/> bases.</summary>
    internal static string Tile(string monomer, int length) =>
        string.Create(length, monomer, static (chars, unit) =>
        {
            for (int i = 0; i < chars.Length; i++)
                chars[i] = unit[i % unit.Length];
        });

    /// <summary>An array of a random monomer that is not alpha satellite.</summary>
    internal static string Array(int length, int period = 171, int seed = 1) => Tile(Random(period, seed), length);

    /// <summary>Substitutes <paramref name="count"/> evenly spread bases.</summary>
    internal static string Mutate(string monomer, int count, int offset = 0)
    {
        var chars = monomer.ToCharArray();
        for (int i = 0; i < count; i++)
        {
            int position = (offset + i * chars.Length / count) % chars.Length;
            chars[position] = chars[position] switch { 'A' => 'C', 'C' => 'G', 'G' => 'T', _ => 'A' };
        }

        return new string(chars);
    }
}
