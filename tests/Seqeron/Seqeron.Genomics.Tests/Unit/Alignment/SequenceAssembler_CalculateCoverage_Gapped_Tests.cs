// ASSEMBLY-COVER-001 — Coverage (Depth): Bowtie 2 gapped end-to-end / local placement (R1-WP20, audit A6-3) and the seed index +
// difference array (A6-5).
// Evidence: docs/Evidence/ASSEMBLY-COVER-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-COVER-001.md
// Sources: bowtie2 scoring.h (--rdg 5,3 --rfg 5,3 --mp 6,2 --np 1 --ma 2), bt2_search.cpp (setupMinScores, --gbar, --score-min),
//          aligner_seed_policy.cpp (--score-min G,20,8 local), aligner_swsse_ee_u8.cpp (gap barrier rows), unique.h (BowtieMapq2 local table),
//          simple_func.h; samtools-depth.1 (-J deletions, -q, -Q); SAM v1 (CIGAR M/I/D/S).
// Oracle: tools/review/oracles/B10/gapped_cover_oracle.py — independent plain-Python Bowtie 2 DP (best / second best by cell exclusion),
//         Biopython 1.88 PairwiseAligner score cross-check, verbatim unique.h C++ harness for the MAPQ, and pysam 0.24.1 `samtools depth`
//         over a SAM written with the C# CIGAR (TestData/Coverage/gapped_cover_oracle.jsonl.gz).

using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CalculateCoverage_Gapped_Tests
{
    private static readonly string[] OracleModes = ["e2e", "local"];

    private static string RandomDna(Random rng, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++) sb.Append("ACGT"[rng.Next(4)]);
        return sb.ToString();
    }

    private static string ReverseComplement(string s)
    {
        var sb = new StringBuilder(s.Length);
        for (int i = s.Length - 1; i >= 0; i--)
        {
            sb.Append(char.ToUpperInvariant(s[i]) switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' });
        }

        return sb.ToString();
    }

    /// <summary>A read cut from the reference with substitutions, deletions (reference bases skipped) and insertions.</summary>
    private static string MutatedRead(Random rng, string reference, int length, double indelRate, double subRate, bool reverse)
    {
        int start = rng.Next(0, Math.Max(1, reference.Length - length + 1));
        var sb = new StringBuilder();
        for (int i = start; i < Math.Min(reference.Length, start + length); i++)
        {
            double x = rng.NextDouble();
            if (x < indelRate / 2) continue;                                  // deletion
            if (x < indelRate) sb.Append("ACGT"[rng.Next(4)]);                // insertion before this base
            sb.Append(rng.NextDouble() < subRate ? "ACGT"[rng.Next(4)] : reference[i]);
        }

        string read = sb.Length == 0 ? "A" : sb.ToString();
        return reverse ? ReverseComplement(read) : read;
    }

    private static string ToFasta(IEnumerable<int> depth) => string.Join(",", depth);

    #region Seed index and difference array are identical to the exhaustive scan (A6-5)

    // Exhaustive placement (explicit since R21b: the pigeonhole seed index belongs to the exhaustive model, the default is the Bowtie 2 heuristic).
    // minOverlap close to the read length keeps the pigeonhole seed >= 5 bases so the index is used.
    [Test]
    public void SeedIndex_MinHammingPlacement_IsIdenticalToExhaustiveScan_5000Cases()
    {
        var rng = new Random(20260901);
        long before = SequenceAssembler.SeedIndexedPlacementCount;
        for (int t = 0; t < 5000; t++)
        {
            string reference = RandomDna(rng, rng.Next(40, 400));
            if (rng.Next(6) == 0) reference = reference.Remove(rng.Next(reference.Length), 1).Insert(rng.Next(reference.Length), "N");
            if (rng.Next(5) == 0) reference = reference.ToLowerInvariant();
            var reads = new List<string>();
            for (int r = rng.Next(1, 6); r > 0; r--)
            {
                int length = rng.Next(12, Math.Min(60, reference.Length) + 1);
                string read = MutatedRead(rng, reference, length, 0, 0.06, rng.Next(2) == 0);
                if (rng.Next(12) == 0 && read.Length > 2) read = read.Remove(1, 1).Insert(1, "N");
                if (rng.Next(8) == 0) read = read.ToLowerInvariant();
                reads.Add(read);
            }

            int minOverlap = Math.Max(1, reads.Min(r => r.Length) - rng.Next(0, 5));
            bool both = rng.Next(4) != 0, exclude = rng.Next(3) == 0;
            int[] indexed = SequenceAssembler.CalculateCoverageCore(reference, reads, minOverlap, both, exclude, 0, null, 0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive, useSeedIndex: true);
            int[] scan = SequenceAssembler.CalculateCoverageCore(reference, reads, minOverlap, both, exclude, 0, null, 0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive, useSeedIndex: false);
            Assert.That(indexed, Is.EqualTo(scan), $"case {t}: ref {reference}, reads {string.Join("|", reads)}, minOverlap {minOverlap}, both {both}, excl {exclude}");
        }

        Assert.That(SequenceAssembler.SeedIndexedPlacementCount - before, Is.GreaterThan(5000), "the seed index must actually decide most placements");
    }

    // Bowtie 2 score placement (minMapq > 0): second best needs every valid window, so the seed bound uses the score budget.
    [Test]
    public void SeedIndex_BowtieScorePlacement_IsIdenticalToExhaustiveScan_3000Cases()
    {
        var rng = new Random(20260902);
        long before = SequenceAssembler.SeedIndexedPlacementCount;
        for (int t = 0; t < 3000; t++)
        {
            string reference = RandomDna(rng, rng.Next(150, 700));
            if (rng.Next(5) == 0) reference = reference[..40] + reference[..40] + reference[40..]; // repeats: second-best alignments
            if (rng.Next(7) == 0) reference = reference.Remove(rng.Next(reference.Length), 1).Insert(rng.Next(reference.Length), "N");
            var reads = new List<string>();
            var quals = new List<string>();
            for (int r = rng.Next(1, 5); r > 0; r--)
            {
                int length = rng.Next(40, 121);
                string read = MutatedRead(rng, reference, length, 0, 0.05, rng.Next(2) == 0);
                if (rng.Next(6) == 0) read = read.Remove(3, 1).Insert(3, "N");
                reads.Add(read);
                quals.Add(new string(Enumerable.Range(0, read.Length).Select(_ => (char)(33 + rng.Next(0, 41))).ToArray()));
            }

            bool useQual = rng.Next(2) == 0;
            int minMapq = new[] { 1, 2, 10, 30, 40 }[rng.Next(5)];
            bool both = rng.Next(4) != 0, exclude = rng.Next(4) == 0;
            int minOverlap = rng.Next(1, 30);
            int[] indexed = SequenceAssembler.CalculateCoverageCore(reference, reads, minOverlap, both, exclude, minMapq, useQual ? quals : null,
                useQual && rng.Next(3) == 0 ? 10 : 0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive, useSeedIndex: true);
            int[] scan = SequenceAssembler.CalculateCoverageCore(reference, reads, minOverlap, both, exclude, minMapq, useQual ? quals : null,
                0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive, useSeedIndex: false);
            // The base-quality filter above is only a per-base filter on the same placement: compare placement-level coverage without it.
            int[] indexedNoFilter = SequenceAssembler.CalculateCoverageCore(reference, reads, minOverlap, both, exclude, minMapq, useQual ? quals : null,
                0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive, useSeedIndex: true);
            Assert.That(indexedNoFilter, Is.EqualTo(scan), $"case {t}: ref {reference}, reads {string.Join("|", reads)}, minMapq {minMapq}, both {both}, excl {exclude}");
            Assert.That(indexed.Zip(scan, (a, b) => a <= b).All(x => x), Is.True);
        }

        Assert.That(SequenceAssembler.SeedIndexedPlacementCount - before, Is.GreaterThan(2000));
    }

    // Gapped end-to-end: the seed windows lose nothing against the full DP over the whole reference.
    [Test]
    public void SeedIndex_GappedEndToEndPlacement_IsIdenticalToExhaustiveDp_2000Cases()
    {
        var rng = new Random(20260903);
        long before = SequenceAssembler.SeedIndexedPlacementCount;
        for (int t = 0; t < 2000; t++)
        {
            string reference = RandomDna(rng, rng.Next(100, 300));
            if (rng.Next(4) == 0) reference = reference[..30] + reference[..30] + reference[30..];
            var reads = new List<string>();
            for (int r = rng.Next(1, 4); r > 0; r--)
                reads.Add(MutatedRead(rng, reference, rng.Next(40, 100), 0.04, 0.03, rng.Next(2) == 0));

            var options = new SequenceAssembler.ReadPlacementOptions { ExhaustiveSearch = true, GapBarrier = rng.Next(1, 6), ReadGapOpen = rng.Next(3, 8), RefGapOpen = rng.Next(3, 8) };
            int minMapq = new[] { 0, 0, 1, 20 }[rng.Next(4)];
            bool both = rng.Next(3) != 0, exclude = rng.Next(4) == 0;
            int[] indexed = SequenceAssembler.CalculateCoverageCore(reference, reads, 1, both, exclude, minMapq, null, 0, 33, options, useSeedIndex: true);
            int[] scan = SequenceAssembler.CalculateCoverageCore(reference, reads, 1, both, exclude, minMapq, null, 0, 33, options, useSeedIndex: false);
            Assert.That(indexed, Is.EqualTo(scan), $"case {t}: ref {reference}, reads {string.Join("|", reads)}");
            foreach (string read in reads)
            {
                var a = SequenceAssembler.AlignRead(reference, read, options, both);
                var b = AlignReadExhaustive(reference, read, options, both);
                Assert.That(a, Is.EqualTo(b), $"case {t}: read {read}");
            }
        }

        Assert.That(SequenceAssembler.SeedIndexedPlacementCount - before, Is.GreaterThan(1000));
    }

    private static SequenceAssembler.ReadAlignment? AlignReadExhaustive(string reference, string read, SequenceAssembler.ReadPlacementOptions options, bool both) =>
        SequenceAssembler.AlignReadCore(reference, read, options, both, null, 33, useSeedIndex: false);

    // With gaps unaffordable the gapped DP is the ungapped Bowtie 2 model: identical coverage to the minMapq > 0 path.
    [Test]
    public void GappedPlacement_WithGapsDisabled_EqualsUngappedBowtieModel_1500Cases()
    {
        var rng = new Random(20260904);
        var noGaps = new SequenceAssembler.ReadPlacementOptions { ExhaustiveSearch = true, ReadGapOpen = 10_000, RefGapOpen = 10_000 };
        for (int t = 0; t < 1500; t++)
        {
            string reference = RandomDna(rng, rng.Next(30, 200));
            if (rng.Next(4) == 0) reference = reference[..15] + reference[..15] + reference[15..];
            var reads = new List<string>();
            var quals = new List<string>();
            for (int r = rng.Next(1, 5); r > 0; r--)
            {
                string read = MutatedRead(rng, reference, rng.Next(10, 50), 0, 0.08, rng.Next(2) == 0);
                if (rng.Next(8) == 0) read = read.Remove(2, 1).Insert(2, "N");
                reads.Add(read);
                quals.Add(new string(Enumerable.Range(0, read.Length).Select(_ => (char)(33 + rng.Next(0, 41))).ToArray()));
            }

            bool useQual = rng.Next(2) == 0, both = rng.Next(4) != 0, exclude = rng.Next(4) == 0;
            int minMapq = new[] { 1, 2, 20, 40 }[rng.Next(4)], minOverlap = rng.Next(1, 8);
            int[] gapped = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap, both, exclude, minMapq, useQual ? quals : null, 0, 33, noGaps);
            int[] ungapped = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap, both, exclude, minMapq, useQual ? quals : null, 0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive);
            Assert.That(gapped, Is.EqualTo(ungapped), $"case {t}: ref {reference}, reads {string.Join("|", reads)}, minMapq {minMapq}, both {both}, excl {exclude}, minOverlap {minOverlap}");
        }
    }

    #endregion

    #region Known gapped placements

    // R21b: these 39-base reads cannot be aligned by the Bowtie 2 heuristic (no 22-base seed fits either half: real bowtie2 leaves such reads unaligned, F864), so the affine
    // gap model is checked with the explicit exhaustive model; the heuristic gap placements are covered by the real-binary corpora (F860, set C/D, 90-base reads).
    // 60-base reference; the read skips ref[30] (a read gap = deletion, CIGAR 20M1D19M, score -(5+3) = -8) or carries one extra base.
    private const string Reference60 = "GATCGGCTAAGCTTCGGATCCATGCAATTGCCGTAGGCTATCGACGGATTCAGCTAGGCT";

    [Test]
    public void AlignRead_ReadGap_IsADeletionWithAffineCost()
    {
        string read = Reference60[10..30] + Reference60[31..50];
        var a = SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.Exhaustive, includeReverseComplement: false)!.Value;
        Assert.That(a.Score, Is.EqualTo(-8));   // --rdg 5,3: 5 + 1*3
        Assert.That(a.Position, Is.EqualTo(10));
        Assert.That(a.ReferenceEnd, Is.EqualTo(50));
        Assert.That(a.Cigar, Does.Contain("1D"));
        Assert.That(a.Reverse, Is.False);
    }

    [Test]
    public void AlignRead_ReferenceGap_IsAnInsertionWithAffineCost()
    {
        string read = Reference60[10..30] + "TT" + Reference60[30..50]; // 2 extra bases: 5 + 2*3 = 11
        var a = SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.Exhaustive, includeReverseComplement: false)!.Value;
        Assert.That(a.Score, Is.EqualTo(-11));
        Assert.That(a.Position, Is.EqualTo(10));
        Assert.That(a.ReferenceEnd, Is.EqualTo(50));
        Assert.That(a.Cigar, Does.Contain("2I"));
    }

    [Test]
    public void CalculateCoverage_Gapped_DeletionColumnsNeedIncludeDeletions_LikeSamtoolsJ()
    {
        string read = Reference60[10..30] + Reference60[31..50];
        var options = SequenceAssembler.ReadPlacementOptions.Exhaustive;
        int[] noJ = SequenceAssembler.CalculateCoverage(Reference60, [read], 1, false, false, 0, null, 0, 33, options);
        var expected = new int[60];
        for (int i = 10; i < 50; i++) expected[i] = i == 30 ? 0 : 1;
        Assert.That(noJ, Is.EqualTo(expected), "samtools depth without -J does not count D columns");
        int[] withJ = SequenceAssembler.CalculateCoverage(Reference60, [read], 1, false, false, 0, null, 0, 33, options with { IncludeDeletions = true });
        for (int i = 10; i < 50; i++) expected[i] = 1;
        Assert.That(withJ, Is.EqualTo(expected), "samtools depth -J counts D columns");
    }

    [Test]
    public void CalculateCoverage_Gapped_InsertionAddsNoReferenceColumn()
    {
        string read = Reference60[10..30] + "TT" + Reference60[30..50];
        int[] depth = SequenceAssembler.CalculateCoverage(Reference60, [read], 1, false, false, 0, null, 0, 33, SequenceAssembler.ReadPlacementOptions.Exhaustive);
        var expected = new int[60];
        for (int i = 10; i < 50; i++) expected[i] = 1;
        Assert.That(depth, Is.EqualTo(expected));
    }

    // --gbar 4: no gap within 4 read positions of either end: a deletion 2 bases from the end cannot be a gap, so the read aligns
    // with mismatches (or not at all) instead of a 2-base-late gap.
    [Test]
    public void AlignRead_GapBarrier_ForbidsGapsNearReadEnds()
    {
        string read = Reference60[10..12] + Reference60[13..40]; // deletion after 2 bases
        var withBarrier = SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.EndToEnd, false);
        var noBarrier = SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.EndToEnd with { GapBarrier = 1 }, false);
        Assert.That(noBarrier!.Value.Score, Is.EqualTo(-8));
        Assert.That(noBarrier.Value.Cigar, Is.EqualTo("2M1D27M"));
        Assert.That(withBarrier is null || withBarrier.Value.Score < -8 || !withBarrier.Value.Cigar.Contains('D'), Is.True);
    }

    [Test]
    public void AlignRead_LocalMode_SoftClipsTheJunkEnds()
    {
        string read = "TTTTTTTTTT" + Reference60[10..45] + "AAAAAAAAAA";
        var a = SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.Local, false)!.Value;
        Assert.That(a.Cigar, Does.StartWith("10S").And.EndWith("10S"));
        Assert.That(a.Position, Is.EqualTo(10));
        Assert.That(a.ReferenceEnd, Is.EqualTo(45));
        Assert.That(a.Score, Is.EqualTo(70));   // 35 matches * --ma 2
        int[] depth = SequenceAssembler.CalculateCoverage(Reference60, [read], 1, false, false, 0, null, 0, 33, SequenceAssembler.ReadPlacementOptions.Local);
        Assert.That(depth.Sum(), Is.EqualTo(35));
        Assert.That(depth[9], Is.EqualTo(0));
        Assert.That(depth[10], Is.EqualTo(1));
        Assert.That(depth[44], Is.EqualTo(1));
        Assert.That(depth[45], Is.EqualTo(0));
    }

    [Test]
    public void AlignRead_EndToEnd_DoesNotClip_SoJunkEndsFailTheScoreFloor()
    {
        string read = "TTTTTTTTTT" + Reference60[10..45] + "AAAAAAAAAA";
        Assert.That(SequenceAssembler.AlignRead(Reference60, read, SequenceAssembler.ReadPlacementOptions.EndToEnd, false), Is.Null,
            "20 mismatching ends cost more than the end-to-end floor (-0.6 - 0.6*55)");
    }

    // unique.h local table (`else` branch of BowtieMapq2::mapq): perfect = 2·L (--ma 2), scMin = (long)(20 + 8 ln L) (--score-min G,20,8);
    // L = 50: scMin 51, diff 49. Expected values from the transcribed port in gapped_cover_oracle.py (itself checked against the verbatim
    // end-to-end harness on 10 584 points) and, via the 433 local oracle cases, against the C# result.
    [TestCase(100, null, 50, 44)]
    [TestCase(70, null, 50, 24)]
    [TestCase(60, null, 50, 22)]
    [TestCase(52, null, 50, 22)]
    [TestCase(100, 60, 50, 39)]
    [TestCase(100, 90, 50, 32)]
    [TestCase(80, 80, 50, 1)]
    [TestCase(80, 78, 50, 11)]
    [TestCase(75, 60, 50, 16)]
    public void BowtieMapq2_LocalTable_KnownValues(int best, int? second, int length, int expected) =>
        Assert.That(SequenceAssembler.BowtieMapq2(best, second, length, SequenceAssembler.ReadPlacementOptions.Local), Is.EqualTo(expected));

    [Test]
    public void BowtieMapq2_EndToEndOverload_EqualsTheThreeArgumentForm()
    {
        for (int length = 1; length <= 80; length++)
        {
            for (int best = SequenceAssembler.BowtieMinScore(length); best <= 0; best += 3)
            {
                Assert.That(SequenceAssembler.BowtieMapq2(best, null, length, SequenceAssembler.ReadPlacementOptions.EndToEnd),
                    Is.EqualTo(SequenceAssembler.BowtieMapq2(best, null, length)));
                Assert.That(SequenceAssembler.BowtieMapq2(best, best, length, SequenceAssembler.ReadPlacementOptions.EndToEnd),
                    Is.EqualTo(SequenceAssembler.BowtieMapq2(best, best, length)));
            }
        }
    }

    [Test]
    public void ReadPlacementOptions_Validate_RejectsNonsense()
    {
        var bad = new[]
        {
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { ReadGapExtend = 0 },
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { GapBarrier = 0 },
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { MinMismatchPenalty = 7 },
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { NPenalty = -1 },
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { NCeilFraction = double.NaN },
        };
        foreach (var o in bad)
            Assert.Throws<ArgumentException>(() => SequenceAssembler.CalculateCoverage("ACGT", ["ACGT"], 1, true, false, 0, null, 0, 33, o));
    }

    [TestCase("L,-0.6,-0.6", 50, -30)]
    [TestCase("G,20,8", 50, 51)]
    [TestCase("C,-10,0", 50, -10)]
    [TestCase("S,0,2", 50, 14)]
    [TestCase("Linear,1,2", 5, 11)]
    public void BowtieFunction_ParsesAndTruncates(string text, int x, long expected) =>
        Assert.That(SequenceAssembler.BowtieFunction.Parse(text).Truncate(x), Is.EqualTo(expected));

    [TestCase("L,1")]
    [TestCase("Q,1,2")]
    [TestCase("L,a,2")]
    public void BowtieFunction_Parse_RejectsMalformed(string text) =>
        Assert.Throws<ArgumentException>(() => SequenceAssembler.BowtieFunction.Parse(text));

    #endregion

    #region Oracle (pysam samtools depth over the C# CIGAR + independent Python Bowtie 2 DP)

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

    private static SequenceAssembler.ReadPlacementOptions OptionsFrom(JsonElement c)
    {
        var o = new SequenceAssembler.ReadPlacementOptions
        {
            ExhaustiveSearch = true, // the independent Python DP is the exhaustive model
            Mode = c.GetProperty("mode").GetString() == "local" ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
            ReadGapOpen = c.GetProperty("rdg")[0].GetInt32(),
            ReadGapExtend = c.GetProperty("rdg")[1].GetInt32(),
            RefGapOpen = c.GetProperty("rfg")[0].GetInt32(),
            RefGapExtend = c.GetProperty("rfg")[1].GetInt32(),
            MaxMismatchPenalty = c.GetProperty("mp")[0].GetInt32(),
            MinMismatchPenalty = c.GetProperty("mp")[1].GetInt32(),
            NPenalty = c.GetProperty("np").GetInt32(),
            GapBarrier = c.GetProperty("gbar").GetInt32(),
            IncludeDeletions = c.GetProperty("includeDel").GetBoolean(),
        };
        if (c.GetProperty("scoreMin").ValueKind == JsonValueKind.String)
            o = o with { ScoreMin = SequenceAssembler.BowtieFunction.Parse(c.GetProperty("scoreMin").GetString()!) };
        return o;
    }

    [Test]
    public void CalculateCoverage_Gapped_MatchesPysamSamtoolsDepthAndIndependentDp()
    {
        int n = 0, placed = 0, withGaps = 0, local = 0;
        foreach (string line in ResourceLines("gapped_cover_oracle.jsonl"))
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            string reference = c.GetProperty("ref").GetString()!;
            var reads = c.GetProperty("reads").EnumerateArray().Select(e => e.GetString()!).ToList();
            var quals = c.GetProperty("quals").ValueKind == JsonValueKind.Array
                ? c.GetProperty("quals").EnumerateArray().Select(e => e.GetString()!).ToList() : null;
            var options = OptionsFrom(c);
            bool both = c.GetProperty("both").GetBoolean(), excl = c.GetProperty("excl").GetBoolean();
            int minOverlap = c.GetProperty("minOverlap").GetInt32(), minMapq = c.GetProperty("minMapq").GetInt32(), mbq = c.GetProperty("minBaseQuality").GetInt32();
            int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap, both, excl, minMapq, quals, mbq, 33, options);
            int[] expected = c.GetProperty("depth").EnumerateArray().Select(e => e.GetInt32()).ToArray();
            Assert.That(depth, Is.EqualTo(expected), $"case {n}: {line}");

            var plc = c.GetProperty("placements").EnumerateArray().ToList();
            for (int i = 0; i < reads.Count; i++)
            {
                var a = SequenceAssembler.AlignRead(reference, reads[i], options, both, quals?[i]);
                if (plc[i].ValueKind == JsonValueKind.Null) { Assert.That(a, Is.Null, $"case {n} read {i}"); continue; }
                Assert.That(a, Is.Not.Null, $"case {n} read {i}: {line}");
                var p = plc[i];
                Assert.That(a!.Value.Score, Is.EqualTo(p.GetProperty("score").GetInt32()), $"case {n} read {i} score");
                Assert.That(a.Value.Position, Is.EqualTo(p.GetProperty("pos").GetInt32()), $"case {n} read {i} pos");
                Assert.That(a.Value.Reverse, Is.EqualTo(p.GetProperty("reverse").GetBoolean()), $"case {n} read {i} strand");
                Assert.That(a.Value.Cigar, Is.EqualTo(p.GetProperty("cigar").GetString()), $"case {n} read {i} cigar");
                Assert.That(a.Value.Mapq, Is.EqualTo(p.GetProperty("mapq").GetInt32()), $"case {n} read {i} mapq");
                int? second = p.GetProperty("second").ValueKind == JsonValueKind.Null ? null : p.GetProperty("second").GetInt32();
                Assert.That(a.Value.SecondBestScore, Is.EqualTo(second), $"case {n} read {i} second best");
                placed++;
                if (a.Value.Cigar.Any(ch => ch is 'I' or 'D')) withGaps++;
            }

            if (options.Mode == SequenceAssembler.PlacementMode.Local) local++;
            n++;
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(600));
        Assert.That(placed, Is.GreaterThan(800));
        Assert.That(withGaps, Is.GreaterThan(200), "the oracle set must exercise gapped alignments");
        Assert.That(local, Is.GreaterThan(150), "and local mode");
    }

    /// <summary>Test-data generator for the oracle (run explicitly: SEQERON_GAPPED_ORACLE_IN=path dotnet test --filter Generate).</summary>
    [Test, Explicit("Writes the oracle input cases (C# results) to the path in SEQERON_GAPPED_ORACLE_IN")]
    public void GenerateGappedOracleInput()
    {
        string? path = Environment.GetEnvironmentVariable("SEQERON_GAPPED_ORACLE_IN");
        Assert.That(path, Is.Not.Null.And.Not.Empty);
        var rng = new Random(2026);
        int cases = int.Parse(Environment.GetEnvironmentVariable("SEQERON_GAPPED_ORACLE_N") ?? "1000");
        using var writer = new StreamWriter(path!);
        for (int t = 0; t < cases; t++)
        {
            bool local = t % 5 < 2;
            string reference = RandomDna(rng, rng.Next(40, 71));
            string? hotBlock = null;
            if (rng.Next(2) == 0)   // a diverged copy of a block -> second-best alignments at another locus
            {
                int blockStart = rng.Next(0, reference.Length - 36);
                hotBlock = reference.Substring(blockStart, rng.Next(30, 37));
                reference = reference + RandomDna(rng, rng.Next(0, 6)) + MutatedRead(rng, hotBlock, hotBlock.Length, 0.02, 0.03, rng.Next(3) == 0);
            }

            var reads = new List<string>();
            for (int r = rng.Next(1, 5); r > 0; r--)
            {
                string read = MutatedRead(rng, hotBlock is not null && rng.Next(2) == 0 ? hotBlock : reference, rng.Next(14, 41), rng.Next(3) == 0 ? 0.0 : 0.05, 0.04, rng.Next(4) == 0);
                if (local && rng.Next(2) == 0) read = RandomDna(rng, rng.Next(2, 8)) + read + RandomDna(rng, rng.Next(0, 8));
                if (rng.Next(10) == 0) read = RandomDna(rng, read.Length);
                if (rng.Next(9) == 0) read = read.ToLowerInvariant();
                reads.Add(read);
            }

            bool useQual = rng.Next(3) == 0;
            var quals = reads.Select(r => new string(Enumerable.Range(0, r.Length).Select(_ => (char)(33 + rng.Next(0, 41))).ToArray())).ToList();
            var options = new SequenceAssembler.ReadPlacementOptions
            {
                ExhaustiveSearch = true,
                Mode = local ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
                GapBarrier = rng.Next(5) == 0 ? rng.Next(1, 8) : 4,
                IncludeDeletions = rng.Next(3) == 0,
            };
            if (rng.Next(4) == 0)
                options = options with { ReadGapOpen = rng.Next(2, 9), ReadGapExtend = rng.Next(1, 5), RefGapOpen = rng.Next(2, 9), RefGapExtend = rng.Next(1, 5) };
            if (rng.Next(5) == 0)
                options = options with { MaxMismatchPenalty = rng.Next(4, 9), MinMismatchPenalty = rng.Next(1, 4), NPenalty = rng.Next(0, 3) };
            if (rng.Next(5) == 0)
                options = options with { ScoreMin = local ? SequenceAssembler.BowtieFunction.Parse("G,10,6") : SequenceAssembler.BowtieFunction.Parse("L,-1,-1") };

            bool both = rng.Next(4) != 0, excl = rng.Next(5) == 0;
            int minOverlap = new[] { 1, 1, 3, 8 }[rng.Next(4)], minMapq = new[] { 0, 0, 0, 2, 20, 30 }[rng.Next(6)];
            int mbq = useQual && rng.Next(3) == 0 ? 10 : 0;
            int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap, both, excl, minMapq, useQual ? quals : null, mbq, 33, options);
            var placements = new List<object?>();
            for (int i = 0; i < reads.Count; i++)
            {
                var a = SequenceAssembler.AlignRead(reference, reads[i], options, both, useQual ? quals[i] : null);
                placements.Add(a is null ? null : new { pos = a.Value.Position, refEnd = a.Value.ReferenceEnd, reverse = a.Value.Reverse, cigar = a.Value.Cigar,
                    score = a.Value.Score, second = a.Value.SecondBestScore, mapq = a.Value.Mapq });
            }

            writer.WriteLine(JsonSerializer.Serialize(new
            {
                @ref = reference, reads, quals = useQual ? quals : null, mode = local ? "local" : "e2e", both, excl, minOverlap, minMapq, minBaseQuality = mbq,
                includeDel = options.IncludeDeletions, rdg = new[] { options.ReadGapOpen, options.ReadGapExtend }, rfg = new[] { options.RefGapOpen, options.RefGapExtend },
                mp = new[] { options.MaxMismatchPenalty, options.MinMismatchPenalty }, np = options.NPenalty, gbar = options.GapBarrier,
                scoreMin = options.ScoreMin is { } f ? $"{f.Type},{f.Constant.ToString(System.Globalization.CultureInfo.InvariantCulture)},{f.Coefficient.ToString(System.Globalization.CultureInfo.InvariantCulture)}" : null,
                csharp = new { depth, placements },
            }));
        }
    }

    #endregion
}
