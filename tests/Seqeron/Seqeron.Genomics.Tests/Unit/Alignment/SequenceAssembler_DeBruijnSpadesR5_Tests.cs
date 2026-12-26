// ASSEMBLY-DBG-001 R5-WP2 (F670-F673) - SPAdes k-mer coverage model (GenomicInfoFiller / KMerCoverageModel::Fit), ParallelBulgeRemover,
// SelfConjugateDisruptor + post-simplification loop, trusted-bound cleaning, relative-coverage EC remover, EarlyTipClipperProcessor.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R5-WP2 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: ablab/spades tag v3.15.5 assembler/src (kmer_coverage_model.cpp, smooth.hpp, genomic_info_filler.cpp, simplification.cpp, bulge_remover.hpp,
//         erroneous_connection_remover.hpp, queue_iterator.hpp, graph_iterators.hpp, observable_graph.hpp, early_simplification.hpp, config.info,
//         simplification.info), nlopt nldrmd.c, read as text.
// Oracles: tools/review/oracles/B10/spades_covmodel_oracle.py (real NLopt LN_NELDERMEAD via pip nlopt + scipy zeta / skew-normal, 126 histograms) and
//          tools/review/oracles/B10/spades_oracle.py (independent edge-object transcription; 120 base + 160 extras + 4 large-buffer cases).

using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR5_Tests
{
    private static List<JsonElement> ResourceRows(string name) => OracleData.ReadRows(name);

    private static double? NullableDouble(JsonElement c, string name)
        => c.GetProperty(name).ValueKind == JsonValueKind.Null ? null : c.GetProperty(name).GetDouble();

    private static SpadesSimplificationOptions Options(JsonElement o) => new()
    {
        AbortOnUnfittableCoverage = false,        // oracle rows computed with "not fitted" = bounds 0 where spades-core aborts (F3900)
        // rows generated before F680 (SPAdes MismatchCorrection) carry no key: their oracle ran with the stage off
        CorrectMismatches = o.TryGetProperty("correctMismatches", out var cmm) && cmm.GetBoolean(),
        ParallelBulgeRemover = o.GetProperty("parallel").GetBoolean(),
        BulgeBufferSize = o.GetProperty("bufSize").GetInt32(),
        BulgeBufferCoverageDifference = o.GetProperty("bufCovDiff").GetDouble(),
        BulgeBufferRelativeCoverageDifference = o.GetProperty("bufCovRelDiff").GetDouble(),
        BulgeSmallBufferThreshold = o.GetProperty("smallBuf").GetInt32(),
        DisruptSelfConjugateEdges = o.GetProperty("disruptSc").GetBoolean(),
        MaxRepeatLength = o.GetProperty("maxRepeat").GetInt32(),
        UseCoverageThreshold = o.GetProperty("useCovThr").GetBoolean(),
        CoverageThreshold = o.GetProperty("covThr").GetDouble(),
        FinalBulgeRemover = o.TryGetProperty("finalBr", out var fb) && fb.GetBoolean(),
        SubspeciesBulgeRemover = o.TryGetProperty("subspeciesBr", out var sb) && sb.GetBoolean(),
        LowCoverageEdgeRemover = o.TryGetProperty("lcer", out var lc) && lc.GetBoolean(),
        LowCoverageEdgeThreshold = o.TryGetProperty("lcerThreshold", out var lt) ? lt.GetDouble() : 0.0,
        HiddenEcRemover = o.TryGetProperty("hec", out var h1) && h1.GetBoolean(),
        HiddenEcUniquenessLength = o.TryGetProperty("hecUniqueness", out var h2) ? h2.GetInt32() : 1500,
        HiddenEcUnreliabilityThreshold = o.TryGetProperty("hecUnreliability", out var h3) ? h3.GetDouble() : 4,
        HiddenEcRelativeThreshold = o.TryGetProperty("hecRelative", out var h4) ? h4.GetDouble() : 5,
        BulgeMinIdentity = o.TryGetProperty("minIdentity", out var mi) ? mi.GetDouble() : 0.0,
        RelativeCoverageEcRemover = o.TryGetProperty("rcec", out var a) && a.GetBoolean(),
        RelativeCoverageEcMaxLength = o.TryGetProperty("rcecMaxLength", out var b) ? b.GetInt32() : 30,
        RelativeCoverageEcRatio = o.TryGetProperty("rcecRatio", out var d) ? d.GetDouble() : 0.5,
        EarlyTipClipper = o.TryGetProperty("earlyTc", out var e) && e.GetBoolean(),
        // the early tip clipper is built only with gap_closer_enable false (F1221): the early rows of the oracle run with the gap closer off
        GapCloser = new SpadesGapCloserOptions { Enabled = !(o.TryGetProperty("gc", out var gc) && !gc.GetProperty("enabled").GetBoolean()) },
        EarlyTipLengthBound = o.TryGetProperty("earlyTcBound", out var f) && f.ValueKind == JsonValueKind.Number ? f.GetInt32() : null,
    };

    private static AssemblyResult Run(JsonElement c, SpadesSimplificationOptions? options = null)
    {
        var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
        var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        return AssembleDeBruijnSpades(reads, ks, NullableDouble(c, "ecBound"), NullableDouble(c, "meanCoverage"),
            c.GetProperty("careful").GetBoolean(), 0, options ?? Options(c.GetProperty("options")), disableRepeatResolution: true, mismatchCorrection: false);
    }

    private static string[] Expected(JsonElement c) => c.GetProperty("expected").EnumerateArray().Select(x => x.GetString()!).ToArray();

    // ---- F670: k-mer coverage model
    [Test]
    public void FitSpadesKmerCoverageModel_MatchesNloptOracle()
    {
        int rows = 0, exactMean = 0, fitted = 0, converged = 0;
        foreach (var c in ResourceRows("spades_covmodel_oracle.jsonl"))
        {
            var hist = c.GetProperty("hist").EnumerateArray().Select(x => x.GetInt64()).ToArray();
            var e = c.GetProperty("expected");
            var got = FitSpadesKmerCoverageModel(hist);
            if (e.ValueKind == JsonValueKind.Null)
            {
                Assert.That(got.Fitted, Is.False, $"row {rows}");
                Assert.That(got.EcBound, Is.EqualTo(0));
                Assert.That(got.EstimatedMean, Is.EqualTo(0));
                rows++;
                continue;
            }

            fitted++;
            Assert.That(got.Fitted, Is.True, $"row {rows}");
            Assert.That(got.Converged, Is.EqualTo(e.GetProperty("converged").GetBoolean()), $"row {rows}");
            Assert.That(got.EcBound, Is.EqualTo(e.GetProperty("ecBound").GetDouble()), $"row {rows} ec_bound");
            Assert.That(got.LowThreshold, Is.EqualTo(e.GetProperty("low").GetInt32()), $"row {rows} low");
            Assert.That(got.GenomeSize, Is.EqualTo(e.GetProperty("genomeSize").GetInt64()), $"row {rows} genome size");
            double mean = e.GetProperty("mean").GetDouble();
            Assert.That(got.MeanCoverage, Is.EqualTo(mean).Within(0.02 * Math.Max(1, Math.Abs(mean))), $"row {rows} mean");
            if (Math.Abs(got.MeanCoverage - mean) <= 1e-5 * Math.Max(1, Math.Abs(mean))) exactMean++;
            Assert.That(got.EstimatedMean, Is.EqualTo(e.GetProperty("estimatedMean").GetDouble()).Within(0.02 * Math.Max(1, Math.Abs(mean))), $"row {rows} estimated mean");
            if (got.Converged) converged++;
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(120));
        Assert.That(fitted, Is.GreaterThan(100));
        Assert.That(converged, Is.GreaterThan(90));
        // the simplex is chaotic in the last digits: oracle (NLopt + scipy zeta/skewnorm) and the port agree to 1e-5 on all but a few rows
        Assert.That(exactMean, Is.GreaterThanOrEqualTo(fitted - 4));
    }

    [Test]
    public void SpadesKmerCoverageHistogram_TwoRecordsPerCanonicalKPlusOneMer()
    {
        // k = 3: 4-mers; AAAAA gives AAAA twice per read (two reads: coverage 4), CGTT ~ AACG once (coverage 1), and ACGT, its own reverse
        // complement, is counted on both strands of the read (coverage 2; F2700)
        var hist = SpadesKmerCoverageHistogram(["AAAAA", "AAAAA", "ACGTT"], 3);
        Assert.That(hist, Is.EqualTo(new long[] { 2, 2, 0, 2 }));
        Assert.That(SpadesKmerCoverageHistogram(["ACG"], 3), Is.Empty);
    }

    [Test]
    public void FitSpadesKmerCoverageModel_HistogramOfAtMostTenCoverages_IsNotFitted()
    {
        var fit = FitSpadesKmerCoverageModel(new long[] { 50, 20, 9, 30, 60, 30, 8, 2, 1, 0 });
        Assert.That(fit.Fitted, Is.False);
        Assert.That(fit, Is.EqualTo(SpadesCoverageFit.NotFitted));
        Assert.Throws<ArgumentNullException>(() => FitSpadesKmerCoverageModel(null!));
    }

    [Test]
    public void FitSpadesKmerCoverageModel_UseCoverageThreshold_TrustedBound()
    {
        var rows = ResourceRows("spades_covmodel_oracle.jsonl").Where(r => r.GetProperty("expected").ValueKind != JsonValueKind.Null).Take(30).ToList();
        foreach (var c in rows)
        {
            var hist = c.GetProperty("hist").EnumerateArray().Select(x => x.GetInt64()).ToArray();
            var plain = FitSpadesKmerCoverageModel(hist);
            Assert.That(plain.TrustedBound, Is.EqualTo(0));
            // coef = (aRL - k) / aRL with aRL = 100, k = 21; user threshold 10 -> 7.9, threshold 0 -> the model's low threshold when it converged
            var user = FitSpadesKmerCoverageModel(hist, 0.05, 0.999, true, 10.0, 100.0, 100, 21);
            Assert.That(user.TrustedBound, Is.EqualTo(10.0 * 79.0 / 100.0).Within(1e-12));
            var low = FitSpadesKmerCoverageModel(hist, 0.05, 0.999, true, 0.0, 100.0, 100, 21);
            Assert.That(low.TrustedBound, Is.EqualTo(plain.Converged ? plain.LowThreshold : 0.0));
        }
    }

    [Test]
    public void AssembleDeBruijnSpades_DefaultBounds_AreTheModelFit()
    {
        // 3 kb genome at ~60x: the model converges; null bounds = the explicit values of the fit for the single k
        var rng = new Random(77);
        string genome = new(Enumerable.Range(0, 3000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < 3600; i++)
        {
            int p = rng.Next(0, genome.Length - 50 + 1);
            string r = genome.Substring(p, 50);
            if (rng.Next(60) == 0) r = r.Remove(rng.Next(r.Length), 1).Insert(rng.Next(r.Length), "ACGT"[rng.Next(4)].ToString());
            reads.Add(r);
        }

        var fit = FitSpadesKmerCoverageModel(SpadesKmerCoverageHistogram(reads, 21));
        Assert.That(fit.Fitted, Is.True);
        var viaModel = AssembleDeBruijnSpades(reads, [21], disableRepeatResolution: true);
        var explicitFit = AssembleDeBruijnSpades(reads, [21], fit.EcBound, fit.EstimatedMean, disableRepeatResolution: true);
        Assert.That(viaModel.Contigs, Is.EqualTo(explicitFit.Contigs));
        var zero = AssembleDeBruijnSpades(reads, [21], 0.0, 0.0, disableRepeatResolution: true);
        Assert.That(zero.Contigs, Is.Not.Null); // explicit 0 = "model did not converge" is a valid override
    }

    // ---- F671: ParallelBulgeRemover (+ queue semantics), F672: self-conjugate disruptor, post loop, F673: rcec / early tip clipper / trusted bound
    [Test]
    public void AssembleDeBruijnSpades_ParallelBulgeRemoverRows_MatchOracle()
    {
        int cases = 0, parallel = 0, smallBuffers = 0, model = 0;
        foreach (var c in ResourceRows("spades_r5_oracle.jsonl"))
        {
            var got = Run(c);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Expected(c)), $"case {cases}");
            var o = c.GetProperty("options");
            if (o.GetProperty("parallel").GetBoolean()) parallel++;
            if (o.GetProperty("smallBuf").GetInt32() <= 5) smallBuffers++;
            if (c.GetProperty("ecBound").ValueKind == JsonValueKind.Null) model++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(parallel, Is.GreaterThan(90));
        Assert.That(smallBuffers, Is.GreaterThan(30), "buffers above SMALL_BUFFER_THR are exercised with a lowered threshold");
        Assert.That(model, Is.GreaterThan(30), "the coverage model supplies the bounds");
    }

    [Test]
    public void AssembleDeBruijnSpades_LargeBuffers_AtDefaultThresholds_MatchOracle()
    {
        // 6-9 kb genomes at 25x with 2 % errors: the first coverage window holds more than SMALL_BUFFER_THR = 1000 bulge candidates,
        // so the independent / interacting split of ParallelBulgeRemover runs with the SPAdes constants
        int cases = 0;
        foreach (var c in ResourceRows("spades_r5_parallel_big_oracle.jsonl"))
        {
            var got = Run(c);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Expected(c)), $"case {cases}");
            Assert.That(got.N50, Is.EqualTo(c.GetProperty("n50").GetInt32()));
            cases++;
        }

        Assert.That(cases, Is.EqualTo(4));
    }

    [Test]
    public void AssembleDeBruijnSpades_PostSimplificationOptionRows_MatchOracle()
    {
        int cases = 0, scdChanges = 0, earlyChanges = 0, rcecChanges = 0, early = 0, rcec = 0, scd = 0, identity = 0, identityChanges = 0, lcer = 0, lcerChanges = 0, finalBr = 0, subspeciesBr = 0;
        foreach (var c in ResourceRows("spades_r5_extras_oracle.jsonl"))
        {
            var o = Options(c.GetProperty("options"));
            var got = Run(c, o);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Expected(c)), $"case {cases}");
            if (o.DisruptSelfConjugateEdges)
            {
                scd++;
                if (!Run(c, o with { DisruptSelfConjugateEdges = false }).Contigs.SequenceEqual(got.Contigs)) scdChanges++;
            }

            if (o.EarlyTipClipper)
            {
                early++;
                if (!Run(c, o with { EarlyTipClipper = false }).Contigs.SequenceEqual(got.Contigs)) earlyChanges++;
            }

            if (o.RelativeCoverageEcRemover)
            {
                rcec++;
                if (!Run(c, o with { RelativeCoverageEcRemover = false }).Contigs.SequenceEqual(got.Contigs)) rcecChanges++;
            }

            if (o.LowCoverageEdgeRemover)
            {
                lcer++;
                if (!Run(c, o with { LowCoverageEdgeRemover = false }).Contigs.SequenceEqual(got.Contigs)) lcerChanges++;
            }

            if (o.FinalBulgeRemover) finalBr++;
            if (o.SubspeciesBulgeRemover) subspeciesBr++;
            if (o.BulgeMinIdentity > 0)
            {
                identity++;
                if (!Run(c, o with { BulgeMinIdentity = 0 }).Contigs.SequenceEqual(got.Contigs)) identityChanges++;
            }

            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(lcer, Is.GreaterThan(20));
        Assert.That(lcerChanges, Is.GreaterThan(0), "the low-coverage edge remover changes the contigs");
        Assert.That(finalBr, Is.GreaterThan(10));
        Assert.That(subspeciesBr, Is.GreaterThan(10));
        Assert.That(identity, Is.GreaterThan(30));
        Assert.That(identityChanges, Is.GreaterThan(0), "the bulge identity condition changes the contigs");
        Assert.That(scd, Is.GreaterThan(80));
        Assert.That(scdChanges, Is.GreaterThan(20), "the disruptor changes the contigs of palindromic genomes");
        Assert.That(early, Is.GreaterThan(80));
        Assert.That(earlyChanges, Is.GreaterThan(15), "the early tip clipper changes the contigs");
        Assert.That(rcec, Is.GreaterThan(60));
        Assert.That(rcecChanges, Is.GreaterThan(3), "the relative-coverage EC remover changes the contigs");
    }

    [Test]
    public void AssembleDeBruijnSpades_HiddenEcRemoverRows_MatchOracle()
    {
        // inverted-repeat genomes (a v T rc(v) b): the vertex v has one incoming and two conjugate outgoing edges; flanking coverage is tracked through
        // construction, merges, glues and splits (FlankingCoverage), the hidden-EC remover disconnects by the flanking coverages
        int cases = 0, changed = 0;
        foreach (var c in ResourceRows("spades_r5_hec_oracle.jsonl"))
        {
            var o = Options(c.GetProperty("options"));
            Assert.That(o.HiddenEcRemover, Is.True);
            var got = Run(c, o);
            Assert.That(got.Contigs.ToArray(), Is.EqualTo(Expected(c)), $"case {cases}");
            if (!Run(c, o with { HiddenEcRemover = false }).Contigs.SequenceEqual(got.Contigs)) changed++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(150));
        Assert.That(changed, Is.GreaterThan(10), "the hidden-EC remover changes the contigs");
    }

    [Test]
    public void AssembleDeBruijnSpades_PalindromeGenome_SelfConjugateEdgeIsCutOnlyAboveMaxRepeatLength()
    {
        // left (60) + 20-mer + its reverse complement (40-base palindrome) + right (60); 8 passes of 40-base reads every 3 bases, alternating strands, k = 15.
        // oracle (tools/review/oracles/B10/spades_oracle.py, default options): the palindromic 40-base edge is kept; max_repeat_length 0 cuts it in the middle
        // (SplitData: 27-base left flank + 16-base self-conjugate middle, deleted).
        const string genome = "ATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGCTAAAGACAATTACATAACGTTATGTAATTGTCTTTAGCGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTGGCATTTTTATTACACTCA";
        var reads = new List<string>();
        string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        for (int rep = 0; rep < 8; rep++)
            for (int i = 0; i + 40 <= genome.Length; i += 3)
                reads.Add((i / 3 + rep) % 2 == 0 ? genome.Substring(i, 40) : Rc(genome.Substring(i, 40)));
        var normal = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, disableRepeatResolution: true);
        Assert.That(normal.Contigs.Select(c => c.Length), Is.EqualTo(new[] { 75, 40, 75 }));
        Assert.That(normal.Contigs, Does.Contain("GCTAAAGACAATTACATAACGTTATGTAATTGTCTTTAGC"));
        var noDisrupt = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { DisruptSelfConjugateEdges = false }, disableRepeatResolution: true);
        Assert.That(noDisrupt.Contigs, Is.EqualTo(normal.Contigs));
        var cut = AssembleDeBruijnSpades(reads, [15], 0.0, 0.0, false, 0, new SpadesSimplificationOptions { MaxRepeatLength = 0 }, disableRepeatResolution: true);
        Assert.That(cut.Contigs.Select(c => c.Length), Is.EqualTo(new[] { 27, 75, 75 }));
        Assert.That(cut.Contigs, Does.Contain("ACATAACGTTATGTAATTGTCTTTAGC"));
    }

    [Test]
    public void AssembleDeBruijnSpades_OptionValidation()
    {
        string[] reads = ["ACGTACGTACGTACGTACGTACGT"];
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { BulgeBufferSize = 0 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { BulgeBufferCoverageDifference = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { BulgeBufferRelativeCoverageDifference = -0.1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { BulgeSmallBufferThreshold = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { MaxRepeatLength = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { BulgeMinIdentity = -0.5 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { LowCoverageEdgeThreshold = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { HiddenEcUniquenessLength = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { HiddenEcUnreliabilityThreshold = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { HiddenEcRelativeThreshold = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { CoverageThreshold = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { RelativeCoverageEcMaxLength = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { RelativeCoverageEcRatio = -1 }, disableRepeatResolution: true));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { EarlyTipLengthBound = -1 }, disableRepeatResolution: true));
        Assert.DoesNotThrow(() => AssembleDeBruijnSpades(reads, [9], null, null, false, 0, new SpadesSimplificationOptions { UseCoverageThreshold = true, CoverageThreshold = 0, AbortOnUnfittableCoverage = false }, disableRepeatResolution: true));
    }
}
