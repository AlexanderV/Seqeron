using static Seqeron.Genomics.Annotation.TranscriptomeAnalyzer;

namespace Seqeron.Genomics.Tests.TestData.Transcriptome;

/// <summary>Random gene models and splicing measurements for the splicing tests.</summary>
internal static class SyntheticIsoforms
{
    internal static TranscriptIsoform Isoform(
        string id, double expression, char strand, IReadOnlyList<(int Start, int End)> exons, string gene = "G") =>
        new(id, gene, exons.Sum(e => e.End - e.Start + 1), exons.Count, expression, true, exons) { Strand = strand, SequenceName = "c" };

    /// <summary>
    /// Isoforms of one gene that skip exons and choose between two starts and two ends of each, so that they share many splice
    /// sites. Now and then an intron is retained.
    /// </summary>
    internal static List<TranscriptIsoform> Gene(Random random, char strand)
    {
        int exonCount = random.Next(3, 7);
        return Enumerable.Range(0, random.Next(2, 9)).Select(t =>
        {
            var exons = new List<(int Start, int End)>();
            for (int e = 0; e < exonCount; e++)
            {
                if (random.Next(4) == 0)
                    continue;
                int start = 1000 * e + 100 + (random.Next(3) == 0 ? 60 : 0), end = 1000 * e + 400 + (random.Next(3) == 0 ? 80 : 0);
                if (exons.Count > 0 && random.Next(8) == 0)
                    exons[^1] = (exons[^1].Start, end);
                else
                    exons.Add((start, end));
            }

            if (exons.Count == 0)
                exons.Add((100, 400));
            return Isoform("t" + t, random.Next(5) == 0 ? 0 : 100 * random.NextDouble(), strand, exons);
        }).ToList();
    }

    /// <summary>PSI and expression of events in replicates of two conditions; every third event changes.</summary>
    internal static List<(string EventId, IReadOnlyList<double> Psi1, IReadOnlyList<double> Expression1,
        IReadOnlyList<double> Psi2, IReadOnlyList<double> Expression2)> Events(Random random, int count, int replicates1, int replicates2) =>
        Enumerable.Range(0, count).Select(i =>
        {
            double psi = random.NextDouble(), changed = i % 3 == 0 ? random.NextDouble() : psi, expression = Math.Pow(10, 3 * random.NextDouble());
            double[] Psi(double centre, int n) => Enumerable.Range(0, n).Select(_ => Math.Clamp(centre + 0.05 * SyntheticCounts.Normal(random), 0, 1)).ToArray();
            double[] Expression(int n) => Enumerable.Range(0, n).Select(_ => expression * (0.5 + random.NextDouble())).ToArray();
            return ("e" + i, (IReadOnlyList<double>)Psi(psi, replicates1), (IReadOnlyList<double>)Expression(replicates1),
                (IReadOnlyList<double>)Psi(changed, replicates2), (IReadOnlyList<double>)Expression(replicates2));
        }).ToList();
}
