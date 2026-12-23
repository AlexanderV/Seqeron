// EPIGEN-BISULF-001 (campaign review 2026-09, B15, audit A16/A18) — the post-alignment stages of Bismark's methylation
// extractor (M-bias trimming, --no_overlap, M-bias table), the base quality filter and 5mC over-conversion in the simulator.
// Oracle: TestData/Epigenetics/bismark_extractor_oracle.tsv — bismark_methylation_extractor v0.24.2 (perl) on synthetic SAM
// records (240 genomes, single- and paired-end, OT/OB/CTOT/CTOB; only its progress-message sleep() calls removed).
// Sources: Krueger & Andrews (2011) Bioinformatics 27:1571; methylKit processBismarkAln (minqual, methCall.cpp);
// Frommer et al. (1992) PNAS 89:1827; Clark et al. (1994) Nucleic Acids Res. 22:2990.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using BisulfiteCallingOptions = EpigeneticsAnalyzer.BisulfiteCallingOptions;
using BisulfiteRead = EpigeneticsAnalyzer.BisulfiteRead;
using BisulfiteReadPair = EpigeneticsAnalyzer.BisulfiteReadPair;
using MethylationSite = EpigeneticsAnalyzer.MethylationSite;
using MethylationType = EpigeneticsAnalyzer.MethylationType;

[TestFixture]
public class EpigeneticsAnalyzer_BisulfiteExtraction_Tests
{
    private static int Int(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static List<string[]> OracleRows()
    {
        using var stream = typeof(EpigeneticsAnalyzer_BisulfiteExtraction_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Epigenetics.bismark_extractor_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
        {
            if (line.StartsWith('#') || line.Length == 0) continue;
            rows.Add(line.Split('\t'));
        }
        return rows;
    }

    private static string Format(MethylationSite s) =>
        $"{s.Position}:{(s.ReverseStrand ? 'R' : 'F')}:{s.Type}:{(int)Math.Round(s.MethylationLevel * s.Coverage)}:{s.Coverage}";

    [Test]
    public void Extraction_SingleAndPairedEndWithTrimming_EqualsBismarkExtractor()
    {
        var rows = OracleRows();
        Assert.That(rows, Has.Count.EqualTo(240));

        int calls = 0;
        foreach (var row in rows)
        {
            bool paired = row[0] == "PE";
            string genome = row[1];
            var o = row[3].Split(',').Select(Int).ToArray();
            var options = new BisulfiteCallingOptions
            {
                IgnoreFivePrime = o[0], IgnoreThreePrime = o[1],
                IgnoreFivePrimeRead2 = o[2], IgnoreThreePrimeRead2 = o[3], IncludeOverlap = o[4] == 1,
            };

            var fields = row[2].Split(';').Select(r => r.Split(':')).ToList();
            BisulfiteRead Read(string[] f, int at) =>
                new(f[at + 1], Int(f[at]), ReverseStrand: f[0] == "R") { ComplementaryStrand = f[1] == "1" };

            IReadOnlyList<MethylationSite> sites;
            IReadOnlyList<EpigeneticsAnalyzer.MBiasPosition> mbias;
            if (paired)
            {
                var pairs = fields.Select(f => new BisulfiteReadPair(Read(f, 2), Read(f, 4))).ToList();
                sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs(genome, pairs, options).ToList();
                mbias = EpigeneticsAnalyzer.ComputeMBiasPairs(genome, pairs, options);
            }
            else
            {
                var reads = fields.Select(f => Read(f, 2)).ToList();
                sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(genome, reads, null, options).ToList();
                mbias = EpigeneticsAnalyzer.ComputeMBias(genome, reads, options);
            }

            // Bismark reports calls per strand; the oracle is sorted by (position, strand).
            var actual = sites.OrderBy(s => s.Position).ThenBy(s => s.ReverseStrand).Select(Format);
            Assert.That(string.Join(';', actual), Is.EqualTo(row[4]), $"calls {row[0]} {genome} {row[3]} {row[2]}");

            // Bismark prints a fixed block per context up to the longest position with a call of that read.
            var table = string.Join(';', mbias.Select(m => $"{m.ReadNumber}:{m.Context}:{m.Position}:{m.Methylated}:{m.Unmethylated}"));
            Assert.That(table, Is.EqualTo(row.Length > 5 ? row[5] : ""), $"M-bias {row[0]} {genome} {row[3]} {row[2]}");
            calls += sites.Sum(s => s.Coverage);
        }

        Assert.That(calls, Is.EqualTo(8251));
    }

    // Hand-checkable case. Reference CpG at 2 (top), one OT pair overlapping on it: read 1 = [0,6), read 2 = [2,8).
    [Test]
    public void Pairs_Overlap_CountedOnceByDefault_TwiceWithIncludeOverlap()
    {
        const string reference = "AACGAACGAA";
        var pair = new BisulfiteReadPair(new BisulfiteRead("AACGAA", 0), new BisulfiteRead("CGAATG", 2));

        var once = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs(reference, [pair]).ToList();
        var twice = EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs(
            reference, [pair], new BisulfiteCallingOptions { IncludeOverlap = true }).ToList();

        Assert.That(once.Select(Format), Is.EqualTo(new[] { "2:F:CpG:1:1", "6:F:CpG:0:1" }));
        Assert.That(twice.Select(Format), Is.EqualTo(new[] { "2:F:CpG:2:2", "6:F:CpG:0:1" }));
    }

    // --ignore counts from the read's 5' end in sequencing direction: the right end of a directional bottom-strand (OB) read.
    [Test]
    public void IgnoreFivePrime_BottomStrandRead_TrimsTheRightEnd()
    {
        const string reference = "ACGAAACGAA";                 // bottom-strand CpG cytosines at forward 2 and 7
        var read = new BisulfiteRead("ACGAAACGAA", 0, ReverseStrand: true);

        var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            reference, [read], null, new BisulfiteCallingOptions { IgnoreFivePrime = 3 }).ToList();
        var nonDirectional = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            reference, [read with { ComplementaryStrand = true }], null, new BisulfiteCallingOptions { IgnoreFivePrime = 3 }).ToList();

        Assert.That(sites.Select(s => s.Position), Is.EqualTo(new[] { 2 }));
        Assert.That(nonDirectional.Select(s => s.Position), Is.EqualTo(new[] { 7 }));
    }

    // methylKit processBismarkAln: a call counts when its Phred quality is >= minqual (methCall.cpp).
    [Test]
    public void MinBaseQuality_KeepsCallsAtOrAboveTheThreshold()
    {
        const string reference = "ACGACGACGA";                 // top CpG at 1, 4, 7
        // Phred+33: '5' = Q20, '4' = Q19, 'I' = Q40.
        var read = new BisulfiteRead("ACGACGACGA", 0) { Qualities = "I5III4IIII" }; // base 1 = Q20, base 4 = Q40, base 5 = Q19
        var low = read with { Qualities = "IIII4IIIII" };                            // base 4 = Q19

        var q20 = new BisulfiteCallingOptions { MinBaseQuality = 20 };
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(reference, [read], null, q20).Select(s => s.Position),
            Is.EqualTo(new[] { 1, 4, 7 }));
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(reference, [low], null, q20).Select(s => s.Position),
            Is.EqualTo(new[] { 1, 7 }));
        Assert.That(EpigeneticsAnalyzer.ComputeMBias(reference, [low], q20).Where(m => m.Coverage > 0).Select(m => m.Position),
            Is.EqualTo(new[] { 2, 8 }));
    }

    [Test]
    public void Extraction_InvalidInput_Throws()
    {
        var read = new BisulfiteRead("ACG", 0);
        var pair = new BisulfiteReadPair(read, read);
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACG", [read], null, new BisulfiteCallingOptions { IgnoreFivePrimeRead2 = 1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ComputeMBias("ACG", [read], new BisulfiteCallingOptions { IncludeOverlap = true }));
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.ComputeMBias("ACG", [read], new BisulfiteCallingOptions { IgnoreThreePrime = -1 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
            "ACG", [read], null, new BisulfiteCallingOptions { MinBaseQuality = 20 }));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.ComputeMBias("ACG", [read with { Qualities = "I" }]));
        Assert.Throws<ArgumentException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs(
            "ACG", [pair with { Read2 = read with { ReverseStrand = true } }]));
        Assert.Throws<ArgumentNullException>(() => EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs("ACG", null!));
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfitePairs("", [pair]), Is.Empty);
    }

    // A read not longer than a trim is skipped (Bismark: "will skip this read entirely").
    [Test]
    public void Trim_LongerThanRead_SkipsTheRead()
    {
        var options = new BisulfiteCallingOptions { IgnoreFivePrime = 2, IgnoreThreePrime = 1 };
        Assert.That(EpigeneticsAnalyzer.CalculateMethylationFromBisulfite("ACG", [new BisulfiteRead("ACG", 0)], null, options), Is.Empty);
    }

    #region 5mC over-conversion (audit A18)

    [Test]
    public void Simulate_MethylatedConversionRate_EndPointsAndZeroDefault()
    {
        const string sequence = "CCGGCCGG";
        var methylated = new HashSet<int> { 0, 4 };

        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.0, 1.0, seed: 1), Is.EqualTo("TTGGTTGG"));
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 1.0, 1.0, seed: 1), Is.EqualTo("TCGGTCGG"));
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.3, 0.0, seed: 7),
            Is.EqualTo(EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.3, seed: 7)));
        // Bottom strand: protected G reads A when over-converted.
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion("GgAC", new HashSet<int> { 0 }, 0.0, 1.0, 3, reverseStrand: true),
            Is.EqualTo("AaAC"));
    }

    // Documented determinism contract: one draw per target cytosine, in scan order, when the 5mC rate is positive.
    [Test]
    public void Simulate_MethylatedConversionRate_FollowsTheDrawContract()
    {
        var sequence = string.Concat(Enumerable.Repeat("CACG", 500));
        var methylated = Enumerable.Range(0, sequence.Length).Where(i => i % 4 == 2).ToHashSet();
        var random = new Random(42);
        var expected = sequence.ToCharArray();
        for (int i = 0; i < expected.Length; i++)
        {
            if (expected[i] != 'C') continue;
            double u = random.NextDouble();
            if (methylated.Contains(i) ? u < 0.02 : !(u < 0.01)) expected[i] = 'T';
        }

        string actual = EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.01, 0.02, seed: 42);

        Assert.That(actual, Is.EqualTo(new string(expected)));
        Assert.That(EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.01, 0.02, new Random(42)), Is.EqualTo(actual));
    }

    // Binomial band (scipy.stats.binom.ppf(5e-5 / 0.99995, 100000, 0.02) = 1830 / 2174).
    [Test]
    public void Simulate_MethylatedConversionRate_IsTheRequestedFraction()
    {
        var sequence = new string('C', 100_000);
        var methylated = Enumerable.Range(0, sequence.Length).ToHashSet();

        string converted = EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylated, 0.0, 0.02, seed: 11);

        Assert.That(converted.Count(c => c == 'T'), Is.InRange(1830, 2174));
    }

    [TestCase(-0.1)]
    [TestCase(1.1)]
    [TestCase(double.NaN)]
    public void Simulate_MethylatedConversionRate_Invalid_Throws(double rate) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => EpigeneticsAnalyzer.SimulateBisulfiteConversion("C", null, 0.0, rate, 1));

    #endregion
}
