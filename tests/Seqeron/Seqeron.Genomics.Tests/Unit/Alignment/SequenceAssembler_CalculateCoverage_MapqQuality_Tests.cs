// ASSEMBLY-COVER-001 — Coverage (Depth): mapping-quality filter (samtools depth -Q, Bowtie 2 BowtieMapq2)
// and base-quality filter (samtools depth -q). R1-WP6 (audit A6-2, A6-4).
// Evidence: docs/Evidence/ASSEMBLY-COVER-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-COVER-001.md
// Sources: bowtie2 unique.h BowtieMapq2, scoring.h (--mp 6,2, --np 1), simple_func.h / scoring.h (--score-min L,-0.6,-0.6),
//          aligner_seed_policy.cpp (--n-ceil L,0,0.15); samtools-depth.1 (-Q, -q); SAM v1 (QUAL, reverse-strand reads).
// Oracles: verbatim C++ harness of BowtieMapq2 (TestData/Coverage/bowtie2_mapq2_reference.tsv) and pysam 0.24.1
//          `samtools depth -a -Q -q` over a SAM carrying that MAPQ (TestData/Coverage/samtools_depth_oracle.jsonl.gz).

using System.Globalization;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CalculateCoverage_MapqQuality_Tests
{
    private static IEnumerable<string> ResourceLines(string name)
    {
        using var stream = OracleData.Open(name);
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length > 0 && line[0] != '#') yield return line;
        }
    }

    #region BowtieMapq2 / BowtieMinScore

    [TestCase(1, -1)]
    [TestCase(5, -3)]
    [TestCase(20, -12)]
    [TestCase(50, -30)]
    [TestCase(100, -60)]
    public void BowtieMinScore_IsTruncatedLinearFunction(int length, int expected) =>
        Assert.That(SequenceAssembler.BowtieMinScore(length), Is.EqualTo(expected));

    // Expected values are the verbatim bowtie2 harness output (tools/review/oracles/B10/bowtie2_mapq_ref.cpp).
    // (-6, none, 50) is 40, not 42: the C float literal (double)0.8f = 0.800000011920929 makes the threshold 24.0000004 > bestOver 24.
    [TestCase(0, null, 50, 42)]
    [TestCase(-6, null, 50, 40)]
    [TestCase(-3, null, 20, 40)]
    [TestCase(-6, null, 20, 23)]
    [TestCase(-30, null, 50, 0)]
    [TestCase(-6, -6, 50, 1)]       // equal best / second best (bestdiff 0), bestOver >= 0.67·diff
    [TestCase(-30, -30, 50, 0)]     // tie at the worst valid score
    [TestCase(0, 0, 20, 1)]
    [TestCase(0, -30, 50, 39)]      // bestdiff >= 0.9·diff and bestOver == diff
    [TestCase(-12, -6, 20, 5)]
    public void BowtieMapq2_KnownValues(int best, int? second, int length, int expected) =>
        Assert.That(SequenceAssembler.BowtieMapq2(best, second, length), Is.EqualTo(expected));

    [Test]
    public void BowtieMapq2_MatchesVerbatimBowtie2Harness_OnGrid()
    {
        int n = 0;
        foreach (string line in ResourceLines("bowtie2_mapq2_reference.tsv"))
        {
            var f = line.Split('\t');
            int best = int.Parse(f[0], CultureInfo.InvariantCulture);
            int? second = f[1] == "NA" ? null : int.Parse(f[1], CultureInfo.InvariantCulture);
            int length = int.Parse(f[2], CultureInfo.InvariantCulture);
            int expected = int.Parse(f[3], CultureInfo.InvariantCulture);
            Assert.That(SequenceAssembler.BowtieMapq2(best, second, length), Is.EqualTo(expected),
                $"best {best}, second {second}, L {length}");
            n++;
        }
        Assert.That(n, Is.GreaterThan(10000));
    }

    // Equal best / second-best alignment scores (a multi-mapped read) always give MAPQ <= 1 (bestdiff == 0 row of unique.h),
    // which is why excludeMultiMapped == the tie part of samtools depth -Q 2.
    [Test]
    public void BowtieMapq2_EqualBestAndSecondBest_IsAtMostOne()
    {
        for (int length = 1; length <= 150; length++)
        {
            for (int best = SequenceAssembler.BowtieMinScore(length); best <= 0; best++)
                Assert.That(SequenceAssembler.BowtieMapq2(best, best, length), Is.LessThanOrEqualTo(1), $"L {length}, best {best}");
        }
    }

    #endregion

    #region minMapq (samtools depth -Q)

    // ACGTACGTAC / [ACGTA, GTACG]: ACGTA hits loci 0 and 4 (tie -> MAPQ <= 1); GTACG (both strands) hits loci 2, 1, 5 (tie).
    // pysam samtools depth -a -Q 2 over the BowtieMapq2 SAM (oracle cases 15-17).
    [Test]
    public void CalculateCoverage_MinMapq_DropsTiedReads_LikeSamtoolsDepthQ()
    {
        string[] reads = { "ACGTA", "GTACG" };
        Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", reads, 5, false, minMapq: 2),
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 0, 0, 0 }));
        Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", reads, 5, true, minMapq: 2),
            Is.EqualTo(new int[10]));
        // R21b: the leftmost tie placement is the explicit exhaustive model (the default Bowtie 2 heuristic draws among tied loci)
        Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", reads, 5, true, minMapq: 1, placement: SequenceAssembler.ReadPlacementOptions.Exhaustive),
            Is.EqualTo(new[] { 1, 1, 2, 2, 2, 1, 1, 0, 0, 0 }),
            "perfect-score ties (best 0 = second best, bestOver == diff) have MAPQ 1, so -Q 1 keeps them (pysam oracle)");
    }

    // A unique read with one mismatch: score -6, L = 20, min -12 -> MAPQ 23 (no second best); with Q10 at the mismatch the
    // penalty is 3 (2 + floor(4·10/40)) -> score -3, bestOver 9 >= 0.7*12 -> 40 (oracle cases 33-35).
    [Test]
    public void CalculateCoverage_MinMapq_UsesBaseQualityForMismatchPenalty()
    {
        const string reference = "TTGACCAGTCCATGGACTAGCAT";
        string[] reads = { "GACCAGTCCATGGACTAGGA" };
        string[] quals = { "IIIIIIIIIIIIIIIIII+I" };
        int[] all = SequenceAssembler.CalculateCoverage(reference, reads, 15, false, minMapq: 1, qualities: quals);
        Assert.That(all.Sum(), Is.EqualTo(20));
        Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 15, false, minMapq: 40, qualities: quals).Sum(), Is.EqualTo(20),
            "penalty 3 -> MAPQ 40");
        Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 15, false, minMapq: 41, qualities: quals).Sum(), Is.EqualTo(0));
        Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 15, false, minMapq: 40).Sum(), Is.EqualTo(0),
            "constant Q40 (FASTA) -> penalty 6 -> MAPQ 23 < 40");
        Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 15, false, minMapq: 23).Sum(), Is.EqualTo(20));
    }

    [Test]
    public void CalculateCoverage_MinMapqZero_IsLegacyBehaviour()
    {
        string[] reads = { "ACGTA", "GTACG" };
        Assert.That(SequenceAssembler.CalculateCoverage("ACGTACGTAC", reads, 5, true, false, 0),
            Is.EqualTo(SequenceAssembler.CalculateCoverage("ACGTACGTAC", reads, 5)));
    }

    [Test]
    public void CalculateCoverage_ExcludeMultiMapped_IsTheTieSubsetOfMinMapqTwo()
    {
        // Equal-best ties are dropped by both; they differ only for unique reads with MAPQ 0/1 (low score), kept by the shorthand.
        const string reference = "ACGTACGTAC";
        string[] reads = { "ACGTA", "GTACG" };
        Assert.That(SequenceAssembler.CalculateCoverage(reference, reads, 5, true, excludeMultiMapped: true),
            Is.EqualTo(SequenceAssembler.CalculateCoverage(reference, reads, 5, true, minMapq: 2)));
        // Unique read with 5 mismatches of 50 (-30 = worst valid score, bestOver 0 -> MAPQ 0): kept by excludeMultiMapped, dropped by -Q 2.
        // R21b: the read needs an exact 22-base seed to be aligned by Bowtie 2 (a 20-base read with 2 mismatches is left unaligned by the real tool);
        // real bowtie2 2.5.2 on this pair: POS 51, 50M, AS:i:-30, MAPQ 0, no XS:i.
        const string r2 = "GGCCCAGTCCAGATCCTCGGAAGTCCCAACTAACGAATAAGTAGATCCTTCTAAATAGTAGTATACGAATGTAATCAACATATTACCGCACCCAACTTTGATTGGGTCATAAACAAACATCATGTTTCTGGAGGCGGTTTGTGAGACCGACAAACGCGATAGAGTAATCTTATAAATCAGGCAAATACTCGGTCCTTTCT";
        string[] weak = { "CTACATAGAAGTCTACGAATGTAATCAACATATTACCGCAACCAACATTG" };
        Assert.That(SequenceAssembler.CalculateCoverage(r2, weak, 15, false, excludeMultiMapped: true).Sum(), Is.EqualTo(50));
        Assert.That(SequenceAssembler.CalculateCoverage(r2, weak, 15, false, minMapq: 2).Sum(), Is.EqualTo(0));
    }

    #endregion

    #region minBaseQuality (samtools depth -q)

    [Test]
    public void CalculateCoverage_MinBaseQuality_SkipsBasesBelowThreshold_Strictly()
    {
        // pysam samtools depth -a -q 10: '+' = Q10 is kept (strict <), only Q < 10 dropped; -q 11 drops it.
        string[] read = { "GGTCAA" };
        string[] quals = { "+++III" };
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", read, 6, false, qualities: quals, minBaseQuality: 10),
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0 }));
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", read, 6, false, qualities: quals, minBaseQuality: 11),
            Is.EqualTo(new[] { 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 0, 0 }));
    }

    [Test]
    public void CalculateCoverage_MinBaseQuality_ReverseStrandQualitiesAreReversed()
    {
        // TTGACC = revcomp(GGTCAA at [2,8)); SAM stores the reverse read as GGTCAA with reversed QUAL, so original quality
        // index 5 ('#') lands on reference position 2 (pysam oracle: [0,0,0,1,0,1,0,1,...]).
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "TTGACC" }, 6, true,
                qualities: new[] { "I#I#I#" }, minBaseQuality: 6),
            Is.EqualTo(new[] { 0, 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0 }));
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, true,
                qualities: new[] { "I#I#I#" }, minBaseQuality: 6),
            Is.EqualTo(new[] { 0, 0, 1, 0, 1, 0, 1, 0, 0, 0, 0, 0 }));
    }

    [Test]
    public void CalculateCoverage_MinBaseQuality_Phred64_AndCanonicalDecoding()
    {
        // 'T' = 84 - 64 = Q20, '@' = 64 - 64 = Q0.
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, false,
                qualities: new[] { "hhh@@@" }, minBaseQuality: 20, phredOffset: 64),
            Is.EqualTo(new[] { 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0 }));
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, false,
                qualities: new[] { "IIIIII" }, minBaseQuality: 41).Sum(), Is.EqualTo(0));
    }

    [Test]
    public void CalculateCoverage_QualitiesWithoutFilter_DoNotChangeDepth()
    {
        Assert.That(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, true, qualities: new[] { "#" + "!!!!!" }),
            Is.EqualTo(SequenceAssembler.CalculateCoverage("ACGGTCAATGCC", new[] { "GGTCAA" }, 6, true)));
    }

    #endregion

    #region Validation

    [Test]
    public void CalculateCoverage_InvalidMapqAndQualityArguments_Throw()
    {
        string[] reads = { "ACGT" };
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, minMapq: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new[] { "IIII" }, minBaseQuality: -1));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, minBaseQuality: 5), "filter without qualities");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new[] { "IIII", "IIII" }), "count mismatch");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new[] { "III" }), "length mismatch");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new string[] { null! }), "null element");
        Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new[] { "II I" }), "character below offset");
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.CalculateCoverage("ACGT", reads, 4, true, qualities: new[] { "IIII" }, phredOffset: 32));
    }

    #endregion

    #region pysam samtools depth oracle (-a -Q -q)

    public sealed record OracleCase(string Reference, string[] Reads, int MinOverlap, bool Rc, bool Excl, int MinMapq,
        string[]? Quals, int MinBaseQuality, int Offset, int[] Depth);

    private static IEnumerable<TestCaseData> OracleCases()
    {
        int i = 0;
        foreach (string line in ResourceLines("samtools_depth_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var c = new OracleCase(
                r.GetProperty("reference").GetString()!,
                r.GetProperty("reads").EnumerateArray().Select(e => e.GetString()!).ToArray(),
                r.GetProperty("minOverlap").GetInt32(), r.GetProperty("rc").GetBoolean(), r.GetProperty("excl").GetBoolean(),
                r.GetProperty("minMapq").GetInt32(),
                r.GetProperty("quals").ValueKind == JsonValueKind.Null ? null
                    : r.GetProperty("quals").EnumerateArray().Select(e => e.GetString()!).ToArray(),
                r.GetProperty("minBaseQuality").GetInt32(), r.GetProperty("offset").GetInt32(),
                r.GetProperty("depth").EnumerateArray().Select(e => e.GetInt32()).ToArray());
            yield return new TestCaseData(c).SetName($"CalculateCoverage_MatchesPysamSamtoolsDepth_Case{i++:D3}");
        }
    }

    [TestCaseSource(nameof(OracleCases))]
    public void CalculateCoverage_MatchesPysamSamtoolsDepth(OracleCase c)
    {
        int[] actual = SequenceAssembler.CalculateCoverage(c.Reference, c.Reads, c.MinOverlap, c.Rc, c.Excl, c.MinMapq,
            c.Quals, c.MinBaseQuality, c.Offset,
            placement: SequenceAssembler.ReadPlacementOptions.Ungapped); // the pysam corpus was generated for the ungapped Hamming model (explicit since R3-WP2)
        Assert.That(actual, Is.EqualTo(c.Depth));
    }

    #endregion
}
