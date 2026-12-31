// Synthetic PSIPRED networks of the real topology and random values, written exactly as tools/review/oracles/B15/disomine/synth.py writes them
// (splitmix64(seed + k) >> 40 modulo 2 * scale + 1, minus scale, five decimals; scale 40000), so that the C programs compiled from the PSIPRED source
// (the oracle of psipred_oracle.tsv / disomine_oracle.tsv) and the library read byte-identical weight files without 18 MB of third-party data in the repository.

using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

internal static class PsipredSyntheticWeights
{
    private const int Scale = 40000;
    private static readonly (string File, ulong Seed, int Count)[] Files =
    {
        ("weights.dat", 11, 498313), ("weights.dat2", 22, 498313), ("weights.dat3", 33, 498313), ("weights_p2.dat", 44, 1703),
    };

    private static ulong SplitMix64(ulong x)
    {
        unchecked
        {
            x += 0x9E3779B97F4A7C15UL;
            ulong z = x;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
            return z ^ (z >> 31);
        }
    }

    internal static string Format(long i)
    {
        long a = Math.Abs(i);
        return (i < 0 ? "-" : "") + (a / 100000) + "." + (a % 100000).ToString("D5");
    }

    /// <summary>Writes the four weight files into <paramref name="directory"/> (created if needed).</summary>
    internal static void Write(string directory)
    {
        Directory.CreateDirectory(directory);
        foreach (var (file, seed, count) in Files)
        {
            ulong start = seed * 1_000_003UL;
            var sb = new StringBuilder(count * 9);
            for (int k = 0; k < count; k++)
            {
                long v = (long)((SplitMix64(start + (ulong)k) >> 40) % (2UL * Scale + 1)) - Scale;
                sb.Append(Format(v)).Append('\n');
            }
            File.WriteAllText(Path.Combine(directory, file), sb.ToString());
        }
    }
}
