using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// Tests for <c>assemble_de_bruijn_spades</c> (R4-WP9c, A21-32): the wrapper delegates to SequenceAssembler.AssembleDeBruijnSpades
/// (oracle: tools/review/oracles/B10/spades_oracle.py, core tests in SequenceAssembler_DeBruijnSpades_Tests).
/// </summary>
[TestFixture]
public class SpadesAssemblyTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_Binding_DelegatesToCore()
    {
        var rng = new Random(31);
        string g = Rand(rng, 240);
        var reads = Enumerable.Range(0, 40).Select(i => g.Substring(i * 5, 40)).ToArray();
        var r = AlignmentTools.AssembleDeBruijnSpades(reads, [13, 21], coverageBound: 2.0, meanCoverage: 12.0, careful: true, minContigLength: 20);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [13, 21], 2.0, 12.0, true, 20);
        Assert.That(r.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(r.TotalReads, Is.EqualTo(40));
        Assert.That(r.N50, Is.EqualTo(core.N50));
        // R16-WP10 (F1390): kSizes = null is `-k auto` (was an ArgumentException before); 40-base reads -> [21, 33]
        // F3900: the model needs a (k+1)-mer seen more than 10 times (spades.py aborts on the 40 reads), so the omitted-bounds call gets every read 12 times
        var deep = Enumerable.Repeat(reads, 12).SelectMany(x => x).ToArray();
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(deep, null).Contigs, Is.EqualTo(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(deep, [21, 33]).Contigs));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [12]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(reads, [21, 13]));
    }

    [Test]
    public void AssembleDeBruijnSpades_Binding_PassesSimplificationOptions()
    {
        var rng = new Random(32);
        string g = Rand(rng, 120);
        string pal = Rand(rng, 20);
        string rcPal = new(pal.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        g = Rand(rng, 60) + pal + rcPal + Rand(rng, 60);
        var reads = Enumerable.Range(0, 40).Select(i => g.Substring(i * 3, 40)).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
            {
                ParallelBulgeRemover = false, BulgeBufferSize = 3, BulgeBufferCoverageDifference = 1.0, BulgeBufferRelativeCoverageDifference = 0.1,
                DisruptSelfConjugateEdges = false, MaxRepeatLength = 5, UseCoverageThreshold = true, CoverageThreshold = 1.0,
                RelativeCoverageEcRemover = true, RelativeCoverageEcMaxLength = 40, RelativeCoverageEcRatio = 1.0, EarlyTipClipper = true, EarlyTipLengthBound = 7, BulgeMinIdentity = 0.9, FinalBulgeRemover = true, SubspeciesBulgeRemover = true, LowCoverageEdgeRemover = true, LowCoverageEdgeThreshold = 2.0, HiddenEcRemover = true, HiddenEcUniquenessLength = 30, HiddenEcUnreliabilityThreshold = 2.0, HiddenEcRelativeThreshold = 3.0,
            });
        var r = AlignmentTools.AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, false, 3, 1.0, 0.1, false, 5, true, 1.0, true, 40, 1.0, true, 7, 0.9, true, 30, 2.0, 3.0, true, true, true, 2.0);
        Assert.That(r.Contigs, Is.EqualTo(core.Contigs));
        // null bounds = the coverage model
        var viaModel = AlignmentTools.AssembleDeBruijnSpades(reads, [15]);
        var coreModel = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [15]);
        Assert.That(viaModel.Contigs, Is.EqualTo(coreModel.Contigs));
    }

    [Test]
    public void AssembleDeBruijnSpades_Binding_PassesMismatchAndTopologyOptions()
    {
        // F680-F689: correctMismatches (default true), topology family, final_tc and dead_end strings are bound one to one
        var rng = new Random(34);
        string g = Rand(rng, 260);
        g = g[..180] + g[20..60] + g[180..];
        var reads = new List<string>();
        for (int i = 0; i < 130; i++)
        {
            int p = rng.Next(0, g.Length - 45 + 1);
            var chars = g.Substring(p, 45).ToCharArray();
            for (int j = 0; j < chars.Length; j++)
                if (rng.Next(14) == 0) chars[j] = "ACGT"[rng.Next(4)];
            reads.Add(new string(chars));
        }

        var arr = reads.ToArray();
        var topology = new global::Seqeron.Genomics.Alignment.SpadesTopologyOptions
        {
            TecMaxEcLengthCoefficient = 100, TecUniquenessLength = 30, TecPlausibilityLength = 20, TrecMaxEcLengthCoefficient = 80, TrecUniquenessLength = 25,
            TrecUnreliableCoverage = 6.0, IsecMaxEcLengthCoefficient = 60, IsecUniquenessLength = 20, IsecSpanDistance = 500, TtcLengthCoefficient = 10.0,
            TtcPlausibilityLength = 40, TtcUniquenessLength = 30,
        };
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
            {
                CorrectMismatches = false, Topology = topology, FinalTipClipperCondition = "{ tc_lb 3.5, cb auto }", DeadEndCondition = "{ lb 40 }",
            });
        var viaTool = AlignmentTools.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0, correctMismatches: false, topologySimplification: true,
            tecMaxEcLengthCoefficient: 100, tecUniquenessLength: 30, tecPlausibilityLength: 20, trecMaxEcLengthCoefficient: 80, trecUniquenessLength: 25,
            trecUnreliableCoverage: 6.0, isecMaxEcLengthCoefficient: 60, isecUniquenessLength: 20, isecSpanDistance: 500, ttcLengthCoefficient: 10.0,
            ttcPlausibilityLength: 40, ttcUniquenessLength: 30, finalTipClipperCondition: "{ tc_lb 3.5, cb auto }", deadEndCondition: "{ lb 40 }");
        Assert.That(viaTool.Contigs, Is.EqualTo(core.Contigs));

        // defaults: mismatch correction on, topology off
        var coreDefault = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0);
        var toolDefault = AlignmentTools.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0);
        Assert.That(toolDefault.Contigs, Is.EqualTo(coreDefault.Contigs));
        var coreNoMm = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false });
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [13, 19], 2.0, 0.0, correctMismatches: false).Contigs, Is.EqualTo(coreNoMm.Contigs));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [13], finalTipClipperCondition: "{ nbr }"));
    }

    // R7-WP1: four haplotypes of a 230 base genome (two SNP clusters); windows of 40 bases every 3 bases, alternately forward / reverse strand
    private static readonly string[] CbrHaplotypes =
    [
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTGTCACAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTGTCTCAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTCTCACAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
        "AACAGGTTTTGTCTTATGCCCGCCAATAGGAAACACCCGCTAGGTAGAAGTGCTTCGCTCGTTTGAGTAATTCAGTCATTCGTCAGAATTCGAATCAATCTGATTCTCTCAGAACGCAGCGATAGGAATGGTGTTATCACGCTGTGGATACGCGGCTTGGCTGCGCAGTGTACGAAACCTGACTAATGCCGGCGATCCGTTGAGCTCAGCTAGAGGTAGAGATAGGGACT",
    ];

    private static string Revcomp(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AssembleDeBruijnSpades_Binding_PassesRccCbrAndMfecOptions()
    {
        var reads = new List<string>();
        foreach (string h in CbrHaplotypes)
            for (int i = 0; i + 40 <= h.Length; i += 3)
                reads.Add((i / 3) % 2 == 0 ? h.Substring(i, 40) : Revcomp(h.Substring(i, 40)));
        var arr = reads.ToArray();

        // complex bulge remover: the tool defaults are the SPAdes defaults (off), enabled it gives the core result (one contig instead of ten)
        var off = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, disableRepeatResolution: true);
        var coreOff = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false }, disableRepeatResolution: true);
        Assert.That(off.Contigs, Is.EqualTo(coreOff.Contigs));
        Assert.That(off.Contigs, Has.Length.EqualTo(10));
        var on = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, disableRepeatResolution: true, complexBulgeRemover: true, cbrMaxRelativeLength: 5.0, cbrMaxLengthDifference: 5);
        var coreOn = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false, ComplexBulgeRemover = true, ComplexBulgeMaxRelativeLength = 5.0, ComplexBulgeMaxLengthDifference = 5 }, disableRepeatResolution: true);
        Assert.That(on.Contigs, Is.EqualTo(coreOn.Contigs));
        Assert.That(on.Contigs, Has.Length.EqualTo(1));
        // a search length below one vertex distance leaves the graph alone
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, disableRepeatResolution: true, complexBulgeRemover: true, cbrMaxRelativeLength: 0.5).Contigs, Is.EqualTo(off.Contigs));

        // rcc and mfec: every parameter reaches the core
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
            {
                CorrectMismatches = false,
                RelativeCoverageComponentRemover = true,
                RelativeCoverageComponentGap = 2.0,
                RelativeCoverageComponentLengthCoefficient = 3.0,
                RelativeCoverageComponentLengthWithTipsCoefficient = 4.0,
                RelativeCoverageComponentMaxVertexCount = 50,
                RelativeCoverageComponentMaxEcLengthCoefficient = 40,
                RelativeCoverageComponentMaxCoverageCoefficient = -1.0,
                Topology = new global::Seqeron.Genomics.Alignment.SpadesTopologyOptions
                {
                    MaxFlowEcRemover = true, MfecMaxEcLengthCoefficient = 20, MfecUniquenessLength = 120, MfecPlausibilityLength = 60,
                },
            }, disableRepeatResolution: true);
        var tool = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, disableRepeatResolution: true, topologySimplification: true,
            maxFlowEcRemover: true, mfecMaxEcLengthCoefficient: 20, mfecUniquenessLength: 120, mfecPlausibilityLength: 60,
            relativeCoverageComponentRemover: true, rccCoverageGap: 2.0, rccMaxLengthCoefficient: 3.0, rccMaxLengthWithTipsCoefficient: 4.0,
            rccMaxVertexCount: 50, rccMaxEcLengthCoefficient: 40, rccMaxCoverageCoefficient: -1.0);
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        // F5803: the VERIFYs of the reference constructors are compiled out of release builds: such values run as in spades-core
        Assert.DoesNotThrow(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], topologySimplification: true, maxFlowEcRemover: true, mfecPlausibilityLength: 20));
        Assert.DoesNotThrow(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], relativeCoverageComponentRemover: true, rccCoverageGap: 1.0));
    }

    [Test]
    public void FitSpadesCoverageModel_Binding_DelegatesToCore()
    {
        var rng = new Random(33);
        string g = Rand(rng, 2000);
        var reads = Enumerable.Range(0, 2400).Select(_ => { int p = rng.Next(0, g.Length - 50 + 1); return g.Substring(p, 50); }).ToArray();
        var hist = global::Seqeron.Genomics.Alignment.SequenceAssembler.SpadesKmerCoverageHistogram(reads, 21).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.FitSpadesKmerCoverageModel(hist);
        var fromHist = AlignmentTools.FitSpadesCoverageModel(histogram: hist);
        Assert.That(fromHist.Fitted, Is.EqualTo(core.Fitted));
        Assert.That(fromHist.EcBound, Is.EqualTo(core.EcBound));
        Assert.That(fromHist.EstimatedMean, Is.EqualTo(core.EstimatedMean));
        Assert.That(fromHist.GenomeSize, Is.EqualTo(core.GenomeSize));
        Assert.That(fromHist.Histogram, Is.EqualTo(hist));
        var fromReads = AlignmentTools.FitSpadesCoverageModel(reads: reads, k: 21);
        Assert.That(fromReads.Histogram, Is.EqualTo(hist));
        Assert.That(fromReads.EcBound, Is.EqualTo(core.EcBound));
        var tooSmall = AlignmentTools.FitSpadesCoverageModel(histogram: new long[] { 3, 2, 1 });
        Assert.That(tooSmall.Fitted, Is.False);
        Assert.Throws<ArgumentException>(() => AlignmentTools.FitSpadesCoverageModel());
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.FitSpadesCoverageModel(reads: reads, k: 20));
    }
    [Test]
    public void AssembleDeBruijnSpades_Binding_PairedLibrary_RunsTheGapCloser()
    {
        // R9-WP3 (F780-F789): two coverage-hole segments of a 500 base genome overlapping by 12 bases (k = 15, gap 3), paired-end reads, two spanning pairs
        var rng = new Random(790);
        string g = Rand(rng, 500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        void Add(int s, int t) { reads.Add(g.Substring(s, 50)); reads.Add(Rc(g.Substring(t - 50, 50))); }
        for (int s = 0; s + 100 <= 250; s += 5) Add(s, s + 100);
        for (int s = 238; s + 100 <= 500; s += 5) Add(s, s + 100);
        Add(400, 500);
        Add(188, 338);
        Add(189, 340);
        var arr = reads.ToArray();
        var lib = new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(150, 15);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false }, lib);
        var tool = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, pairedInsertSizeDeviation: 15);
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(tool.Contigs, Has.Length.EqualTo(1));
        Assert.That(tool.Contigs[0].Length, Is.EqualTo(500));
        // without a library: two contigs; gap_closer_enable false: the same
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false).Contigs, Has.Length.EqualTo(2));
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, gapCloserEnabled: false).Contigs, Has.Length.EqualTo(2));
        // weight_threshold, minimal_intersection and positions are bound one to one
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, gapCloserWeightThreshold: 3.0).Contigs, Has.Length.EqualTo(2));
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, gapCloserMinimalIntersection: 13).Contigs, Has.Length.EqualTo(2));
        var late = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, gapCloserBeforeRawSimplify: false, gapCloserBeforeSimplify: true, gapCloserAfterSimplify: false);
        Assert.That(late.Contigs, Is.EqualTo(core.Contigs));
        // explicit mate indices and orientation
        var indices = Enumerable.Range(0, arr.Length).ToArray();
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, pairedReadIndices: indices).Contigs, Is.EqualTo(core.Contigs));
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, pairedOrientation: "FR").Contigs, Is.EqualTo(core.Contigs));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, pairedOrientation: "xx"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, pairedReadIndices: [0, 1, 2]));
        // R10-WP13 (F927): bayesHammer + a paired library corrects the mates and forwards the corrected pairs (it used to be rejected)
        var left = Enumerable.Range(0, arr.Length / 2).Select(i => arr[2 * i]).ToArray();
        var right = Enumerable.Range(0, arr.Length / 2).Select(i => arr[2 * i + 1]).ToArray();
        var hammerCore = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesCorrectedPaired(left, null, right, null, [15], lib,
            null, null, new global::Seqeron.Genomics.Alignment.BayesHammerOptions(), 0.0, 0.0, false, 0, new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false });
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, pairedInsertSizeDeviation: 15, bayesHammer: true).Contigs, Is.EqualTo(hammerCore.Contigs));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, bayesHammer: true, pairedReadIndices: [0, 1, 1, 2]), "a read twice");
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, bayesHammer: true, pairedReadIndices: [0, 9999]), "index out of range");
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 0));
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, gapCloserBeforeSimplify: true).Contigs, Is.EqualTo(core.Contigs),
            "F5803: both early gap closers run (the pipeline.cpp VERIFY is compiled out of release SPAdes)");
    }

    [Test]
    public void AssembleDeBruijnSpades_Binding_AdditionalLibraries_AndDriverSettings_AreBound()
    {
        var rng = new Random(790);
        string g = Rand(rng, 500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        void Add(int s, int t) { reads.Add(g.Substring(s, 50)); reads.Add(Rc(g.Substring(t - 50, 50))); }
        for (int s = 0; s + 100 <= 250; s += 5) Add(s, s + 100);
        for (int s = 238; s + 100 <= 500; s += 5) Add(s, s + 100);
        Add(188, 338);
        Add(189, 340);
        var arr = reads.ToArray();
        int n = arr.Length / 2;
        // library 1 = the first half of the pairs, library 2 = the second half (explicit mate indices)
        int[] first = Enumerable.Range(0, n / 2).SelectMany(i => new[] { 2 * i, 2 * i + 1 }).ToArray();
        int[] second = Enumerable.Range(n / 2, n - n / 2).SelectMany(i => new[] { 2 * i, 2 * i + 1 }).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false },
            new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(150, 15, global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ForwardReverse,
                first.Chunk(2).Select(c => (c[0], c[1])).ToList()),
            new[] { new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(150, 15, global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ForwardReverse,
                second.Chunk(2).Select(c => (c[0], c[1])).ToList()) });
        var tool = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, pairedInsertSize: 150, pairedInsertSizeDeviation: 15, pairedReadIndices: first,
            additionalLibraries: [new SpadesLibraryInput(150, 15, "FR", second)]);
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], additionalLibraries: [new SpadesLibraryInput(150)]), "needs pairedInsertSize");
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, bayesHammer: true, additionalLibraries: [new SpadesLibraryInput(150)]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], pairedInsertSize: 150, additionalLibraries: [new SpadesLibraryInput(150, 0, "zz")]));
        // driverIterationSettings: the flag reaches the options (single k: no difference; two k with the library: the same call as the core)
        var driverOff = AlignmentTools.AssembleDeBruijnSpades(arr, [11, 15], 0.0, 0.0, pairedInsertSize: 150, driverIterationSettings: false);
        var coreOff = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(arr, [11, 15], 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { DriverIterationSettings = false }, new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(150));
        Assert.That(driverOff.Contigs, Is.EqualTo(coreOff.Contigs));
    }

    [Test]
    public void EstimateSpadesPairInfo_Binding_DelegatesToCore()
    {
        var rng = new Random(5);
        string g = Rand(rng, 1500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= 1500; s += 3) { reads.Add(g.Substring(s, 100)); reads.Add(Rc(g.Substring(s + 200, 100))); }
        var arr = reads.ToArray();
        var tool = AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPairInfo(arr, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0);
        Assert.That(tool.Assembly.Contigs, Is.EqualTo(core.Assembly.Contigs));
        Assert.That(tool.MinEdgeLengthForEstimation, Is.EqualTo(core.MinEdgeLengthForEstimation).And.EqualTo(1479));
        var lib = tool.Libraries.Single();
        Assert.That(lib.Usable, Is.True);
        Assert.That(lib.InsertSize!.Mean, Is.EqualTo(300.0));
        Assert.That(lib.InsertSize.DistributionInsertSizes, Is.EqualTo(new[] { 300 }));
        Assert.That(lib.InsertSize.DistributionCounts, Is.EqualTo(new[] { core.Libraries[0].MappedPairs }));
        Assert.That(lib.RawIndex, Has.Length.EqualTo(core.Libraries[0].RawIndex.Count));
        Assert.That(tool.Edges, Has.Length.EqualTo(2));
        // options are bound: rawFilterThreshold 0, a rounding step, explicit mate indices and orientation
        var rounded = AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10, "fr", Enumerable.Range(0, arr.Length).ToArray())], 0.0, 0.0,
            rawFilterThreshold: 0, maxDistanceCoefficient: 40.0, roundingCoefficient: 1.0, roundingThreshold: 8.0);
        var coreRounded = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPairInfo(arr, [21], [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)],
            0.0, 0.0, false, null, new global::Seqeron.Genomics.Alignment.SpadesPairInfoOptions { RawFilterThreshold = 0, MaxDistanceCoefficient = 40.0, RoundingCoefficient = 1.0, RoundingThreshold = 8.0 });
        Assert.That(rounded.Libraries[0].RawIndex.Select(p => (p.Distance, p.Weight)), Is.EqualTo(coreRounded.Libraries[0].RawIndex.Select(p => (p.Distance, p.Weight))));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateSpadesPairInfo(["ACGT", "ACGT"], null, [new SpadesLibraryInput(300)]), "kSizes = null is -k auto: reads of 21 bases or fewer leave no k");
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPairInfo(arr, [21], null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 0, "xx")]));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 0, "fr", [0, 1, 2])]));
        // R19a: a paired-end library of reads shorter than k is mapped by the BWA-mem mapper (no graph here: the reads give no (k+1)-mer, the library is unusable)
        var shortReads = AlignmentTools.EstimateSpadesPairInfo(arr.Select(r => r[..30]).ToArray(), [41], [new SpadesLibraryInput(300)], 0.0, 0.0, driverIterationSettings: false);        // spades.py would drop k = 41 (F3901)
        Assert.That(shortReads.Libraries.Single().Usable, Is.False);
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateSpadesPairInfo(arr, [20], [new SpadesLibraryInput(300)]));
        Assert.That(AlignmentTools.EstimateSpadesPairInfo([], [21], [new SpadesLibraryInput(300)]).Libraries, Is.Empty);
    }

    [Test]
    public void EstimateSpadesDistances_Binding_DelegatesToCore()
    {
        var rng = new Random(5);
        string g = Rand(rng, 1500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= 1500; s += 3) { reads.Add(g.Substring(s, 100)); reads.Add(Rc(g.Substring(s + 200, 100))); }
        var arr = reads.ToArray();
        var tool = AlignmentTools.EstimateSpadesDistances(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesDistances(arr, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0);
        Assert.That(tool.PairInfo.Assembly.Contigs, Is.EqualTo(core.PairInfo.Assembly.Contigs));
        var lib = tool.Libraries.Single();
        var coreLib = core.Libraries.Single();
        Assert.That(lib.Clustered.Select(p => (p.First, p.Second, p.Distance, p.Weight, p.Variance)), Is.EqualTo(coreLib.Clustered.Select(p => (p.First, p.Second, p.Distance, p.Weight, p.Variance))));
        Assert.That(lib.Scaffolding, Has.Length.EqualTo(coreLib.Scaffolding.Count));
        Assert.That((lib.ClusteredIndexSizeBeforeFilter, lib.ClusteredIndexSizeAfterFilter, lib.ScaffoldingIndexSizeBeforeFilter, lib.ScaffoldingIndexSizeAfterFilter, lib.ClusteredIndexSize),
            Is.EqualTo((coreLib.ClusteredIndexSizeBeforeFilter, coreLib.ClusteredIndexSizeAfterFilter, coreLib.ScaffoldingIndexSizeBeforeFilter, coreLib.ScaffoldingIndexSizeAfterFilter, coreLib.ClusteredIndexSize)));
        Assert.That(lib.ImproverStats.Select(s => (s.Missing, s.Contradictional)), Is.EqualTo(coreLib.ImproverStats.Select(s => (s.Missing, s.Contradictional))));
        // one edge pair of the single edge: the (e, e) cluster at distance 0 (edge 1479 k-mers long), the initial zero-weight points are filtered
        Assert.That(lib.Clustered.Any(p => p.First == p.Second && p.Distance == 0 && p.Weight > 2), Is.True);
        // options are bound: no scaffolding index, no improver, a zero filter threshold keeps the initial (e, e, 0, 0) points
        var loose = AlignmentTools.EstimateSpadesDistances(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, clusteredFilterThreshold: 0.0, scaffoldingIndex: false, improvePairedInfo: false);
        var coreLoose = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesDistances(arr, [21], [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0, false, null, null,
            new global::Seqeron.Genomics.Alignment.SpadesDistanceEstimationOptions { ClusteredFilterThreshold = 0.0, ScaffoldingIndex = false, ImprovePairedInfo = false });
        Assert.That(loose.Libraries[0].Scaffolding, Is.Empty);
        Assert.That(loose.Libraries[0].ImproverStats, Is.Empty);
        Assert.That(loose.Libraries[0].Clustered, Has.Length.EqualTo(coreLoose.Libraries[0].Clustered.Count));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateSpadesDistances(["ACGT", "ACGT"], null, [new SpadesLibraryInput(300)]), "kSizes = null is -k auto: reads of 21 bases or fewer leave no k");
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesDistances(arr, [21], null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesDistances(arr, [21], [new SpadesLibraryInput(300, 0, "xx")]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateSpadesDistances(arr, [21], [new SpadesLibraryInput(300)], clusteredFilterThreshold: -1.0));
        Assert.That(AlignmentTools.EstimateSpadesDistances([], [21], [new SpadesLibraryInput(300)]).Libraries, Is.Empty);
    }

    [Test]
    public void EstimateSpadesPaths_Binding_DelegatesToCore()
    {
        var rng = new Random(5);
        string g = Rand(rng, 1500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= 1500; s += 3) { reads.Add(g.Substring(s, 100)); reads.Add(Rc(g.Substring(s + 200, 100))); }
        var arr = reads.ToArray();
        var tool = AlignmentTools.EstimateSpadesPaths(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(arr, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0);
        Assert.That(tool.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Contigs.Select(c => c.Sequence)));
        Assert.That(tool.Scaffolds.Select(c => c.Sequence), Is.EqualTo(core.Scaffolds.Select(c => c.Sequence)));
        Assert.That(tool.Contigs.Select(c => c.Edges), Is.EqualTo(core.Contigs.Select(c => c.Edges)));
        Assert.That(tool.Edges, Has.Length.EqualTo(core.Distances.PairInfo.Edges.Count));
        // options are bound: without scaffolding the contigs are the paths themselves
        var plain = AlignmentTools.EstimateSpadesPaths(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, scaffolding: false);
        var corePlain = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(arr, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0, false, null, null, null,
            new global::Seqeron.Genomics.Alignment.SpadesPathExtendOptions { Scaffolding = false });
        Assert.That(plain.Contigs.Select(c => c.Sequence), Is.EqualTo(corePlain.Contigs.Select(c => c.Sequence)));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.EstimateSpadesPaths(["ACGT", "ACGT"], null, [new SpadesLibraryInput(300)]), "kSizes = null is -k auto: reads of 21 bases or fewer leave no k");
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPaths(arr, [21], null!));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPaths(arr, [21], [new SpadesLibraryInput(300, 0, "xx")]));
        var empty = AlignmentTools.EstimateSpadesPaths([], [21], [new SpadesLibraryInput(300)]);
        Assert.That(empty.Contigs, Is.Empty);
        Assert.That(empty.Scaffolds, Is.Empty);
    }

    [Test]
    public void EstimateSpadesPaths_HighQualityMatePairs_DelegatesToCore()
    {
        // three unique segments of 3600 bases separated by two copies of a 400-base repeat: the paired-end library (insert 300) cannot cross the repeat, the hq-mate-pair library (insert 3000, rf) can
        var rng = new Random(23);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        string rep = Rand(rng, 400);
        string g = Rand(rng, 3600) + rep + Rand(rng, 3600) + rep + Rand(rng, 3600);
        var reads = new List<string>();
        var pe = new List<int>();
        var mp = new List<int>();
        for (int f0 = 0; f0 + 300 <= g.Length; f0 += 6)
        {
            pe.Add(reads.Count); pe.Add(reads.Count + 1);
            reads.Add(g.Substring(f0, 100)); reads.Add(Rc(g.Substring(f0 + 200, 100)));
        }

        for (int f0 = 0; f0 + 3000 <= g.Length; f0 += 12)
        {
            mp.Add(reads.Count); mp.Add(reads.Count + 1);
            reads.Add(Rc(g.Substring(f0, 100))); reads.Add(g.Substring(f0 + 2900, 100));
        }

        var arr = reads.ToArray();
        var inputs = new[] { new SpadesLibraryInput(300, 10, "fr", pe.ToArray()), new SpadesLibraryInput(3000, 100, "rf", mp.ToArray(), "hq-mate-pairs") };
        var tool = AlignmentTools.EstimateSpadesPaths(arr, [21], inputs, 0.0, 0.0);
        var libs = new[]
        {
            new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10, global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ForwardReverse, Enumerable.Range(0, pe.Count / 2).Select(i => (pe[2 * i], pe[2 * i + 1])).ToList()),
            new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(3000, 100, global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ReverseForward, Enumerable.Range(0, mp.Count / 2).Select(i => (mp[2 * i], mp[2 * i + 1])).ToList(),
                global::Seqeron.Genomics.Alignment.SpadesLibraryType.HighQualityMatePairs),
        };
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(arr, [21], libs, 0.0, 0.0, false,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex });
        Assert.That(tool.Scaffolds.Select(c => c.Sequence), Is.EqualTo(core.Scaffolds.Select(c => c.Sequence)));
        Assert.That(tool.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Contigs.Select(c => c.Sequence)));
        Assert.That(tool.UniqueEdgeStorages, Is.Not.Null.And.Not.Empty);
        Assert.That(tool.UniqueEdgeStorages!.Select(u => (u.MinLength, u.Edges.Length)), Is.EqualTo(core.UniqueEdgeStorages.Select(u => (u.MinLength, u.Edges.Count))));
        Assert.That(tool.UniqueEdgeStorages![0].MinLength, Is.EqualTo(3000), "max(2000, mean insert size of the mate-pair library)");
        // the mate pairs join the three segments across the repeats into one scaffold, the paired-end library alone cannot
        Assert.That(tool.Scaffolds[0].Sequence.Length, Is.GreaterThan(11000));
        var peOnly = AlignmentTools.EstimateSpadesPaths(arr, [21], [inputs[0]], 0.0, 0.0);
        Assert.That(peOnly.UniqueEdgeStorages, Is.Empty);
        // options are bound: a main unique length above every edge leaves no unique edge and no mate-pair extension
        var none = AlignmentTools.EstimateSpadesPaths(arr, [21], inputs, 0.0, 0.0, uniqueLengthUpperBound: 90000, uniquenessAnalyser: false);
        Assert.That(none.UniqueEdgeStorages![0].Edges, Is.Empty);
        // validation
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPaths(arr, [21], [inputs[0], new SpadesLibraryInput(3000, 100, "rf", mp.ToArray(), "mate-pair")], 0.0, 0.0), "unknown library type");
        // R19a: the mate-pairs library type (--mp) is mapped with the BWA-mem mapper and its reads do not build the graph; the extension is the hq-mate-pairs one over the same raw index
        var viaBwa = AlignmentTools.EstimateSpadesPaths(arr, [21], [inputs[0], new SpadesLibraryInput(3000, 100, "rf", mp.ToArray(), "mate-pairs")], 0.0, 0.0);
        Assert.That(viaBwa.UniqueEdgeStorages, Is.Not.Null.And.Not.Empty);
        var coreBwa = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(arr, [21], libs.Select((l, i) => i == 1 ? l with { Type = global::Seqeron.Genomics.Alignment.SpadesLibraryType.MatePairs } : l).ToList(), 0.0, 0.0, false,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex });
        Assert.That(viaBwa.Scaffolds.Select(c => c.Sequence), Is.EqualTo(coreBwa.Scaffolds.Select(c => c.Sequence)));
        Assert.That(viaBwa.Contigs.Select(c => c.Sequence), Is.EqualTo(coreBwa.Contigs.Select(c => c.Sequence)));
        // a dataset of mate-pair reads only (spades.py --hqmp1-* alone, HasOnlyMP): the mates are also single-read paths (R27a; real-binary rows in the library tests)
        var mpOnly = mp.Select(i => arr[i]).ToArray();
        var toolMp = AlignmentTools.EstimateSpadesPaths(mpOnly, [21], [new SpadesLibraryInput(3000, 100, "rf", null, "hq-mate-pairs")], 0.0, 0.0);
        var coreMp = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(mpOnly, [21],
            [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(3000, 100, global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ReverseForward, Type: global::Seqeron.Genomics.Alignment.SpadesLibraryType.HighQualityMatePairs)], 0.0, 0.0, false,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = true, EdgeIdOrder = global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex });
        Assert.That(toolMp.Contigs.Select(c => c.Sequence), Is.EqualTo(coreMp.Contigs.Select(c => c.Sequence)));
    }

    [Test]
    public void EstimateSpadesPairInfo_ContigLibraries_BindsAndMapsTheContigs()
    {
        var rng = new Random(5);
        string g = Rand(rng, 1500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= 1500; s += 3) { reads.Add(g.Substring(s, 100)); reads.Add(Rc(g.Substring(s + 200, 100))); }
        var arr = reads.ToArray();
        var contig = g;       // the whole genome = the one edge (a mapping that covers less than 95 % of an edge longer than 1000 is dropped by GappedPathExtractorForTrustedContigs)
        var tool = AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig])]);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPairInfo(arr, [21], [new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(300, 10)], 0.0, 0.0,
            contigLibraries: [new global::Seqeron.Genomics.Alignment.SpadesContigLibrary([contig])]);
        Assert.That(tool.ContigLibraries, Is.Not.Null);
        var lib = tool.ContigLibraries!.Single();
        Assert.That(lib.Library, Is.EqualTo(1));
        Assert.That(lib.Type, Is.EqualTo("trusted-contigs"));
        Assert.That(lib.Paths.Select(p => p.Edges), Is.EqualTo(core.ContigLibraries.Single().Paths.Select(p => p.Edges.ToArray())));
        Assert.That(lib.Paths, Is.Not.Empty);
        Assert.That(AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0).ContigLibraries, Is.Null);
        // every library kind is parsed, delegated to the core and named back
        foreach (var (given, name) in new[] { ("trusted", "trusted-contigs"), ("untrusted-contigs", "untrusted-contigs"), ("PacBio", "pacbio"), ("nanopore", "nanopore"), ("sanger", "sanger") })
            Assert.That(AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig], given)]).ContigLibraries!.Single().Type, Is.EqualTo(name), given);
        var aligned = AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig], "untrusted")]).ContigLibraries!.Single();
        Assert.That(aligned.Paths, Is.Not.Empty.And.All.Matches<SpadesContigPathDto>(p => p.Weight >= 1));
        Assert.Throws<ArgumentException>(() => AlignmentTools.EstimateSpadesPairInfo(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig], "illumina")]));
        // paths: the contig library adds the long-read unique-edge storage
        var paths = AlignmentTools.EstimateSpadesPaths(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig])]);
        Assert.That(paths.UniqueEdgeStorages, Has.Length.EqualTo(2));
        Assert.That(AlignmentTools.EstimateSpadesPaths(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0).UniqueEdgeStorages, Is.Empty);
        var dist = AlignmentTools.EstimateSpadesDistances(arr, [21], [new SpadesLibraryInput(300, 10)], 0.0, 0.0, contigLibraries: [new SpadesContigLibraryInput([contig])]);
        Assert.That(dist.PairInfo.ContigLibraries, Is.Not.Null);
    }
}
