// ASSEMBLY-DBG-001 R9-WP3 (F780-F789) - the SPAdes GapCloser (early_gapcloser before RawSimplification / before Simplification, late_gapcloser after Simplification)
// driven by a paired-end library (SpadesPairedLibrary) of AssembleDeBruijnSpades.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R9-WP3 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (projects/spades/{gap_closer.cpp,gap_closer.hpp,pipeline.cpp}, common/stages/{simplification.cpp,construction.cpp},
//         common/modules/alignment/{sequence_mapper.hpp,sequence_mapper_notifier.hpp,sequence_mapper_notifier.cpp}, common/assembly_graph/index/{edge_position_index.hpp,
//         edge_info_updater.hpp}, common/assembly_graph/core/{graph_core.hpp,graph.hpp,observable_graph.hpp,graph_iterators.hpp}, common/paired_info/{paired_info.hpp,
//         paired_info_buffer.hpp,concurrent_pair_info_buffer.hpp}, common/io/reads/orientation.hpp, configs/debruijn/config.info), read as text.
// Oracle: tools/review/oracles/B10/spades_oracle.py (gen9; independent transcription: edge-object graph, canonical-(k+1)-mer tip index, symmetric paired index).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR9_Tests
{
    private static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static SpadesGapCloserOptions GapCloser(JsonElement gc) => new()
    {
        Enabled = gc.GetProperty("enabled").GetBoolean(),
        MinimalIntersection = gc.GetProperty("minInt").GetInt32(),
        WeightThreshold = gc.GetProperty("weight").GetDouble(),
        MaxDistToTip = gc.GetProperty("maxDist").GetInt32(),
        AvoidRcConnections = gc.GetProperty("avoidRc").GetBoolean(),
        BeforeRawSimplify = gc.GetProperty("beforeRaw").GetBoolean(),
        BeforeSimplify = gc.GetProperty("beforeSimplify").GetBoolean(),
        AfterSimplify = gc.GetProperty("afterSimplify").GetBoolean(),
    };

    private static SpadesSimplificationOptions Options(JsonElement o, bool gapCloserEnabled = true)
    {
        var gc = GapCloser(o.GetProperty("gc"));
        // DriverIterationSettings = false: the oracle (spades_oracle.py gen9, driver = False) runs the gap closer and the mismatch correction at every k; spades.py's per-k configuration (R10-WP13 F926) is the default
        return new SpadesSimplificationOptions
        {
            DriverIterationSettings = false,
            CorrectMismatches = o.GetProperty("correctMismatches").GetBoolean(),
            ParallelBulgeRemover = o.GetProperty("parallel").GetBoolean(),
            BulgeBufferSize = o.GetProperty("bufSize").GetInt32(),
            BulgeBufferCoverageDifference = o.GetProperty("bufCovDiff").GetDouble(),
            BulgeBufferRelativeCoverageDifference = o.GetProperty("bufCovRelDiff").GetDouble(),
            BulgeSmallBufferThreshold = o.GetProperty("smallBuf").GetInt32(),
            DisruptSelfConjugateEdges = o.GetProperty("disruptSc").GetBoolean(),
            MaxRepeatLength = o.GetProperty("maxRepeat").GetInt32(),
            UseCoverageThreshold = o.GetProperty("useCovThr").GetBoolean(),
            CoverageThreshold = o.GetProperty("covThr").GetDouble(),
            EarlyTipClipper = o.GetProperty("earlyTc").GetBoolean(),
            GapCloser = gapCloserEnabled ? gc : gc with { Enabled = false },
        };
    }

    private static SpadesPairedLibrary Library(JsonElement lib)
    {
        var orientation = lib.GetProperty("orientation").GetString() switch
        {
            "fr" => SpadesLibraryOrientation.ForwardReverse,
            "rf" => SpadesLibraryOrientation.ReverseForward,
            "ff" => SpadesLibraryOrientation.ForwardForward,
            _ => SpadesLibraryOrientation.ReverseReverse,
        };
        IReadOnlyList<(int, int)>? pairs = lib.GetProperty("pairs").ValueKind == JsonValueKind.Null
            ? null
            : lib.GetProperty("pairs").EnumerateArray().Select(p => (p[0].GetInt32(), p[1].GetInt32())).ToList();
        return new SpadesPairedLibrary(lib.GetProperty("insert").GetDouble(), lib.GetProperty("sd").GetDouble(), orientation, pairs);
    }

    private static AssemblyResult Run(JsonElement c, SpadesSimplificationOptions options, SpadesPairedLibrary? library)
    {
        var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
        var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        double? Nullable(string n) => c.GetProperty(n).ValueKind == JsonValueKind.Null ? null : c.GetProperty(n).GetDouble();
        return AssembleDeBruijnSpades(reads, ks, Nullable("ecBound"), Nullable("meanCoverage"), c.GetProperty("careful").GetBoolean(), 0, options, library, disableRepeatResolution: true, mismatchCorrection: false);
    }

    private static string[] Strings(JsonElement c, string name) => c.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToArray();

    // ---- F780-F786: the stage against the oracle (160 rows)
    [Test]
    public void AssembleDeBruijnSpades_PairedLibraryRows_MatchOracle()
    {
        int rows = 0, fired = 0, changed = 0, multiK = 0, careful = 0, explicitPairs = 0;
        var kinds = new Dictionary<string, int>();
        foreach (var c in ResourceRows("spades_r9_gapcloser_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var lib = Library(c.GetProperty("library"));
            var got = Run(c, Options(o), lib);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Strings(c, "expected")), $"row {rows} (paired library)");
            // without a paired library SPAdes skips the stage; with the stage disabled the library changes nothing either
            var noLibrary = Run(c, Options(o), null);
            Assert.That(noLibrary.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoLibrary")), $"row {rows} (no library)");
            // gap_closer_enable false: the library changes nothing and the early tip clipper (if on) runs at every k (construction.cpp; the oracle value expectedNoGapCloser, F1221)
            var disabled = Run(c, Options(o, gapCloserEnabled: false), lib);
            Assert.That(disabled.Contigs.ToArray(), Is.EqualTo(Strings(c, "expectedNoGapCloser")), $"row {rows} (gap_closer_enable false)");
            if (c.GetProperty("fires").GetInt32() > 0) fired++;
            if (!got.Contigs.SequenceEqual(noLibrary.Contigs)) changed++;
            if (c.GetProperty("ks").GetArrayLength() > 1) multiK++;
            if (c.GetProperty("careful").GetBoolean()) careful++;
            if (c.GetProperty("library").GetProperty("pairs").ValueKind != JsonValueKind.Null) explicitPairs++;
            string kind = c.GetProperty("kind").GetString()!;
            kinds[kind] = kinds.GetValueOrDefault(kind) + 1;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(150));
        Assert.That(fired, Is.GreaterThanOrEqualTo(100), "rows where the oracle closed at least one gap");
        Assert.That(changed, Is.GreaterThanOrEqualTo(60), "rows where the library changes the contigs");
        Assert.That(multiK, Is.GreaterThanOrEqualTo(40));
        Assert.That(careful, Is.GreaterThanOrEqualTo(10));
        Assert.That(explicitPairs, Is.GreaterThanOrEqualTo(20));
        Assert.That(kinds.Keys, Is.SupersetOf(new[] { "span", "lowc", "palin", "ff" }));
    }

    // ---- hand-derived construction: two segments of a 500 base genome that overlap by 12 bases, k = 15 (gap 3 <= k - minimal_intersection = 5)
    private static readonly string Genome = BuildGenome();

    private static string BuildGenome()
    {
        var rng = new Random(790);
        return new string(Enumerable.Range(0, 500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private const int Rl = 50;

    /// <summary>The mates of a fragment [s, t) as sequenced (forward-reverse): mate 1 = the first Rl bases, mate 2 = the reverse complement of the last Rl bases.</summary>
    private static (string, string) Fragment(string genome, int s, int t) => (genome.Substring(s, Rl), Rc(genome.Substring(t - Rl, Rl)));

    private static List<string> TwoSegmentPairs(int spanning, int overlap = 12, string? genome = null)
    {
        genome ??= Genome;
        int leftEnd = 250, rightStart = leftEnd - overlap;
        var reads = new List<string>();
        void Add((string, string) p) { reads.Add(p.Item1); reads.Add(p.Item2); }
        for (int s = 0; s + 100 <= leftEnd; s += 5) Add(Fragment(genome, s, s + 100));
        for (int s = rightStart; s + 100 <= genome.Length; s += 5) Add(Fragment(genome, s, s + 100));
        Add(Fragment(genome, genome.Length - 100, genome.Length));
        for (int i = 0; i < spanning; i++) Add(Fragment(genome, 188 + i, rightStart + 100 + i * 2));
        return reads;
    }

    private static string Canonical(string s) => string.CompareOrdinal(s, Rc(s)) <= 0 ? s : Rc(s);

    [Test]
    public void AssembleDeBruijnSpades_TwoTipsWithTwoSpanningPairs_ClosesTheGap()
    {
        // L = G[0,250), R = G[238,500): the tips overlap by 12 bases, k = 15 -> gap 3; two pairs span it (weight 2 >= weight_threshold 2.0)
        var reads = TwoSegmentPairs(spanning: 2);
        var lib = new SpadesPairedLibrary(150, 15);
        var with = AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false }, lib, disableRepeatResolution: true);
        Assert.That(with.Contigs, Is.EqualTo(new[] { Canonical(Genome) }), "the closed gap makes one contig of the whole genome");
        var without = AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, new SpadesSimplificationOptions { CorrectMismatches = false }, disableRepeatResolution: true);
        Assert.That(without.Contigs.Select(c => c.Length).OrderBy(x => x), Is.EqualTo(new[] { 250, 262 }), "two tips (|L| = 250, |R| = 262) without the library");
    }

    [Test]
    public void AssembleDeBruijnSpades_OneSpanningPair_DoesNotReachTheWeightThreshold()
    {
        var reads = TwoSegmentPairs(spanning: 1);
        var lib = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs.Select(c => c.Length).OrderBy(x => x), Is.EqualTo(new[] { 250, 262 }));
        var one = options with { GapCloser = new SpadesGapCloserOptions { WeightThreshold = 1.0 } };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, one, lib, disableRepeatResolution: true).Contigs, Is.EqualTo(new[] { Canonical(Genome) }), "weight_threshold 1.0 accepts one pair");
    }

    [Test]
    public void AssembleDeBruijnSpades_OverlapBelowMinimalIntersection_IsNotClosed()
    {
        // overlap 8 < minimal_intersection 10: gap 7 is outside 1..k-10 = 1..5 (genome identical, only the segments differ)
        var reads = TwoSegmentPairs(spanning: 3, overlap: 8);
        var lib = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs, Has.Count.EqualTo(2));
        var lenient = options with { GapCloser = new SpadesGapCloserOptions { MinimalIntersection = 5 } };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, lenient, lib, disableRepeatResolution: true).Contigs, Is.EqualTo(new[] { Canonical(Genome) }), "minimal_intersection 5 reaches overlap 8");
    }

    [Test]
    public void AssembleDeBruijnSpades_HomopolymerOverlap_FailsTheComplexityCheck()
    {
        // overlap 14 = k - 1 (gap 1): ratio = 0.8 + 0.2 * 0 / (k - minimal_intersection - 1) = 0.8, A^14 has 14 > 0.8 * 14 identical nucleotides:
        // "Disregard low-complexity overlap" - the pair returns false without trying a larger gap (the code, not the comment, of gap_closer.cpp: ratio grows with the gap)
        string genome = Genome[..236] + new string('A', 14) + Genome[250..];
        var lib = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        var got = AssembleDeBruijnSpades(TwoSegmentPairs(spanning: 3, overlap: 14, genome: genome), new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true);
        Assert.That(got.Contigs, Has.Count.EqualTo(2));
        Assert.That(AssembleDeBruijnSpades(TwoSegmentPairs(spanning: 3, overlap: 14), new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs,
            Is.EqualTo(new[] { Canonical(Genome) }), "the same overlap length with a complex sequence closes");
    }

    [Test]
    public void AssembleDeBruijnSpades_OverlapWithElevenIdenticalOfTwelve_IsLowComplexityAtGapThree()
    {
        // overlap 12 (gap 3): ratio = 0.8 + 0.2 * 2 / 4 = 0.9, 0.9 * 12 = 10.8: 11 identical nucleotides are rejected, 10 are accepted
        string Poly(int identical)
        {
            var o = new string('A', identical) + "CGT"[..(12 - identical)];
            return Genome[..238] + o + Genome[250..];
        }

        var lib = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        string g11 = Poly(11), g10 = Poly(10);
        Assert.That(AssembleDeBruijnSpades(TwoSegmentPairs(3, 12, g11), new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs, Has.Count.EqualTo(2));
        Assert.That(AssembleDeBruijnSpades(TwoSegmentPairs(3, 12, g10), new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs, Is.EqualTo(new[] { Canonical(g10) }));
    }

    [Test]
    public void AssembleDeBruijnSpades_NoPairedLibrary_SkipsTheGapCloser()
    {
        var reads = TwoSegmentPairs(spanning: 5);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, disableRepeatResolution: true).Contigs, Has.Count.EqualTo(2));
        var disabled = options with { GapCloser = new SpadesGapCloserOptions { Enabled = false } };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, disabled, new SpadesPairedLibrary(150), disableRepeatResolution: true).Contigs, Has.Count.EqualTo(2), "gap_closer_enable false");
    }

    [Test]
    public void AssembleDeBruijnSpades_MaxDistToTipZero_StillMapsTheDeadEndEdgeItself()
    {
        // PrepareTipMap: the dead-end edge maps to itself before the walk, so with max_dist_to_tip 0 (the walk stops at once) the isolated tips L and R are still in the map
        var reads = TwoSegmentPairs(spanning: 3);
        var lib = new SpadesPairedLibrary(150, 15);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false, GapCloser = new SpadesGapCloserOptions { MaxDistToTip = 0 } };
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, lib, disableRepeatResolution: true).Contigs, Is.EqualTo(new[] { Canonical(Genome) }));
    }

    [Test]
    public void AssembleDeBruijnSpades_SecondMateOrientation_FollowsTheLibrary()
    {
        // the same data delivered as a reverse-forward library (first mates reverse-complemented, second mates as the strand): declared rf must give the fr result
        var reads = TwoSegmentPairs(spanning: 3);
        var swapped = new List<string>();
        for (int i = 0; i + 1 < reads.Count; i += 2)
        {
            swapped.Add(Rc(reads[i]));
            swapped.Add(Rc(reads[i + 1]));
        }

        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        var fr = AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, new SpadesPairedLibrary(150, 15), disableRepeatResolution: true);
        var rr = AssembleDeBruijnSpades(swapped, new[] { 15 }, 0.0, 0.0, false, 0, options, new SpadesPairedLibrary(150, 15, SpadesLibraryOrientation.ReverseForward), disableRepeatResolution: true);
        Assert.That(fr.Contigs, Is.EqualTo(new[] { Canonical(Genome) }));
        // reverse-complementing both mates of every pair turns forward-reverse into reverse-forward: after the orientation changer the pairs are the same strand pairs
        Assert.That(rr.Contigs, Is.EqualTo(fr.Contigs));
    }

    [Test]
    public void AssembleDeBruijnSpades_ExplicitPairs_AreUsedInsteadOfConsecutiveMates()
    {
        var reads = TwoSegmentPairs(spanning: 2);
        int n = reads.Count;
        var reversed = Enumerable.Range(0, n).Select(i => reads[n - 1 - i]).ToList();
        // original pair p = (2p, 2p + 1) now sits at (n - 1 - 2p, n - 2 - 2p)
        var explicitPairs = Enumerable.Range(0, n / 2).Select(p => (n - 1 - 2 * p, n - 2 - 2 * p)).ToList();
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        var got = AssembleDeBruijnSpades(reversed, new[] { 15 }, 0.0, 0.0, false, 0, options, new SpadesPairedLibrary(150, 15, SpadesLibraryOrientation.ForwardReverse, explicitPairs), disableRepeatResolution: true);
        Assert.That(got.Contigs, Is.EqualTo(new[] { Canonical(Genome) }));
    }

    [Test]
    public void AssembleDeBruijnSpades_EarlyTipClipper_StaysOffWithAnEnabledGapCloser()
    {
        // construction.cpp: `if (con.early_tc.enable && !gap_closer_enable) add<EarlyTipClipper>()`
        var rng = new Random(1);
        string g = new(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 100 <= g.Length; s += 3) { var f = Fragment(g, s, s + 100); reads.Add(f.Item1); reads.Add(f.Item2); }
        reads.Add(g.Substring(40, 50)[..30] + "ACGTAC");              // a short erroneous tip
        reads.Add(Rc(g.Substring(40, 50)));
        var plain = new SpadesSimplificationOptions { CorrectMismatches = false };
        var early = plain with { EarlyTipClipper = true };
        var lib = new SpadesPairedLibrary(100, 10);
        Assert.That(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, early, lib, disableRepeatResolution: true).Contigs,
            Is.EqualTo(AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, plain, lib, disableRepeatResolution: true).Contigs), "early clipper off while the gap closer is enabled");
        // F1221: gap_closer_enable (not the presence of a library) gates the stage - the single k is the last k
        Assert.That(SpadesEarlyTipClipperKs(new[] { 15 }, early), Is.Empty);
        Assert.That(SpadesEarlyTipClipperKs(new[] { 15 }, early with { GapCloser = new SpadesGapCloserOptions { Enabled = false } }), Is.EqualTo(new[] { 15 }));
    }

    [Test]
    public void AssembleDeBruijnSpades_MinimalIntersectionNotBelowK_ClosesNoGap()
    {
        // F5801: VERIFY(min_intersection_ < g_.k()) is compiled out of release builds and ProcessPair loops over gaps 1 .. k - minimal_intersection (none here)
        var reads = TwoSegmentPairs(spanning: 2);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false, GapCloser = new SpadesGapCloserOptions { MinimalIntersection = 15 } };
        var got = AssembleDeBruijnSpades(reads, new[] { 15 }, 0.0, 0.0, false, 0, options, new SpadesPairedLibrary(150), disableRepeatResolution: true);
        Assert.That(got.Contigs.Select(c => c.Length).OrderBy(x => x), Is.EqualTo(new[] { 250, 262 }));
    }

    [Test]
    public void AssembleDeBruijnSpades_InvalidGapCloserArguments_Throw()
    {
        var reads = TwoSegmentPairs(spanning: 2);
        var ok = new SpadesPairedLibrary(150, 15);
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(0), disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(double.NaN), disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(100, -1), disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(100, 1, (SpadesLibraryOrientation)9), disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(100, 1, SpadesLibraryOrientation.ForwardReverse, new[] { (0, reads.Count) }), disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0, null, new SpadesPairedLibrary(100, 1, SpadesLibraryOrientation.ForwardReverse, new[] { (-1, 0) }), disableRepeatResolution: true));
        // F5803: both early stages run (the VERIFY of pipeline.cpp is compiled out)
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0,
            new SpadesSimplificationOptions { GapCloser = new SpadesGapCloserOptions { BeforeRawSimplify = true, BeforeSimplify = true } }, ok, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0,
            new SpadesSimplificationOptions { GapCloser = new SpadesGapCloserOptions { MinimalIntersection = -1 } }, ok, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0,
            new SpadesSimplificationOptions { GapCloser = new SpadesGapCloserOptions { MaxDistToTip = -1 } }, ok, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, new[] { 15 }, 0, 0, false, 0,
            new SpadesSimplificationOptions { GapCloser = new SpadesGapCloserOptions { WeightThreshold = double.NaN } }, ok, disableRepeatResolution: true));
    }

    [Test]
    public void AssembleDeBruijnSpades_PairedLibraryOnEmptyOrOddInput_IsHandled()
    {
        var lib = new SpadesPairedLibrary(150, 15);
        Assert.That(AssembleDeBruijnSpades(Array.Empty<string>(), new[] { 15 }, 0, 0, false, 0, null, lib, disableRepeatResolution: true).Contigs, Is.Empty);
        var odd = TwoSegmentPairs(spanning: 2);
        odd.Add(Genome[..60]);
        var options = new SpadesSimplificationOptions { CorrectMismatches = false };
        // consecutive mates of an odd number of reads: spades.py "Unequal number of read-pairs"
        Assert.That(() => AssembleDeBruijnSpades(odd, new[] { 15 }, 0, 0, false, 0, options, lib, disableRepeatResolution: true),
            NUnit.Framework.Throws.ArgumentException.With.Message.Contains("Unequal number of read-pairs"));
        // explicit pairs: the read in no pair is unpaired
        var paired = lib with { Pairs = Enumerable.Range(0, odd.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList() };
        Assert.That(AssembleDeBruijnSpades(odd, new[] { 15 }, 0, 0, false, 0, options, paired, disableRepeatResolution: true).Contigs, Is.EqualTo(new[] { Canonical(Genome) }));
    }
}
