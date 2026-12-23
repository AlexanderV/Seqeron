// MRNA-ASSEMBLE-001 - GC report of a coding sequence (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Oracle:   tools/review/oracles/B32/mrna_assemble_oracle.py (independent Python / Biopython 1.89; no C# output is an expected value)
//           -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Source: WHO INN 11889 CDS (published GC 0.5697 and 50-nt window range 0.38..0.66, computed by the oracle); bounds are ASSUMPTION A2 (report only).
// Rule R11 of the Evidence file.

using static Seqeron.Genomics.Tests.Unit.Annotation.MrnaConstructAssembler_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_AnalyzeGc_Tests
{
    #region AnalyzeGc(cds, window, min, max)

    // U8g F3 - the report is the canonical windowed GC (GcSkewCalculator.CalculateWindowedGcContent, step 1, Biopython gc_fraction per window) and
    // SequenceExtensions.CalculateGcFraction; no second implementation (DUP check). Lower case and RNA spelling give the same numbers.
    [TestCase(1, 50)]
    [TestCase(2, 7)]
    [TestCase(3, 400)]
    [TestCase(4, 1000)]
    public void AnalyzeGc_EqualsTheCanonicalWindowedGcContent(int seed, int window)
    {
        var rng = new Random(seed);
        string dna = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var points = Seqeron.Genomics.Analysis.GcSkewCalculator.CalculateWindowedGcContent(dna, Math.Min(window, dna.Length), 1, fraction: true).Select(p => p.GcContent).ToList();
        var r = MrnaConstructAssembler.AnalyzeGc(dna.ToLowerInvariant().Replace('t', 'u'), window, 0.0, 1.0);
        Assert.Multiple(() =>
        {
            Assert.That(r.MinWindowGc, Is.EqualTo(points.Min()).Within(1e-15));
            Assert.That(r.MaxWindowGc, Is.EqualTo(points.Max()).Within(1e-15));
            Assert.That(r.GlobalGc, Is.EqualTo(dna.Count(c => c is 'G' or 'C') / (double)dna.Length).Within(1e-15));
        });
    }


    // S2 - oracle GC values of the worked examples: global, window 50 and window 100 (min, max), tolerance 1e-12 (exact rational arithmetic in double).
    [TestCase(W1)]
    [TestCase(W2)]
    [TestCase(W3)]
    [TestCase(W4)]
    [TestCase(Wb)]
    public void AnalyzeGc_WorkedExamples_EqualTheOracle(string name)
    {
        var row = Worked(name);
        string cds = Str(row, "cds");
        var w50 = MrnaConstructAssembler.AnalyzeGc(cds, 50, 0.0, 1.0);
        var w100 = MrnaConstructAssembler.AnalyzeGc(cds, 100, 0.0, 1.0);
        Assert.Multiple(() =>
        {
            Assert.That(w50.GlobalGc, Is.EqualTo(row.GetProperty("cdsGc").GetDouble()).Within(1e-12), $"{name}: global GC");
            Assert.That(w50.MinWindowGc, Is.EqualTo(row.GetProperty("cdsGcWindow50")[0].GetDouble()).Within(1e-12), $"{name}: window 50 min");
            Assert.That(w50.MaxWindowGc, Is.EqualTo(row.GetProperty("cdsGcWindow50")[1].GetDouble()).Within(1e-12), $"{name}: window 50 max");
            Assert.That(w100.MinWindowGc, Is.EqualTo(row.GetProperty("cdsGcWindow100")[0].GetDouble()).Within(1e-12), $"{name}: window 100 min");
            Assert.That(w100.MaxWindowGc, Is.EqualTo(row.GetProperty("cdsGcWindow100")[1].GetDouble()).Within(1e-12), $"{name}: window 100 max");
            Assert.That(w50.Breach, Is.False, $"{name}: bounds [0, 1] cannot be breached");
        });
    }

    // S2 - the published BNT162b2 CDS: GC 0.5697, window range [0.38, 0.66] (WHO INN 11889 sequence, oracle).
    [Test]
    public void AnalyzeGc_Bnt162b2Cds_MatchesPublishedSequenceStatistics()
    {
        var bnt = Bnt;
        var r = MrnaConstructAssembler.AnalyzeGc(Str(bnt, "cds"), 50, 0.30, 0.70);
        Assert.Multiple(() =>
        {
            Assert.That(r.GlobalGc, Is.EqualTo(0.569673202614379).Within(1e-12), "oracle gcCds (S1 pt 8: 0.5697)");
            Assert.That(r.MinWindowGc, Is.EqualTo(0.38).Within(1e-12), "oracle: 0.38");
            Assert.That(r.MaxWindowGc, Is.EqualTo(0.66).Within(1e-12), "oracle: 0.66");
            Assert.That(r.Breach, Is.False, "A2: defaults 0.30..0.70 enclose the published CDS");
        });
    }

    // S2 - breach: W1 window minimum 0.36 < 0.40 (oracle) -> Breach; bound at the oracle value is not a breach (inclusive bounds, hand).
    [Test]
    [Category("Assumption")]
    public void AnalyzeGc_BreachFlag_FollowsTheBounds()
    {
        var row = Worked(W1);
        string cds = Str(row, "cds");
        double min = row.GetProperty("cdsGcWindow50")[0].GetDouble(), max = row.GetProperty("cdsGcWindow50")[1].GetDouble();
        Assert.Multiple(() =>
        {
            Assert.That(MrnaConstructAssembler.AnalyzeGc(cds, 50, 0.40, 0.60).Breach, Is.True, "window minimum 0.36 below 0.40");
            Assert.That(MrnaConstructAssembler.AnalyzeGc(cds, 50, 0.30, 0.55).Breach, Is.True, "window maximum 0.60 above 0.55");
            Assert.That(MrnaConstructAssembler.AnalyzeGc(cds, 50, min, max).Breach, Is.False, "bounds equal to the extremes: inclusive, no breach");
        });
    }

    // Hand case: GCGCATAT, window 4: GCGC 1.0, CGCA 0.75, GCAT 0.5, CATA 0.25, ATAT 0.0 -> min 0, max 1, global 0.5.
    [Test]
    public void AnalyzeGc_HandComputedWindows()
    {
        var r = MrnaConstructAssembler.AnalyzeGc("GCGCATAT", 4, 0.1, 0.9);
        Assert.Multiple(() =>
        {
            Assert.That(r.GlobalGc, Is.EqualTo(0.5).Within(1e-12), "4 of 8");
            Assert.That(r.MinWindowGc, Is.Zero.Within(1e-12), "window ATAT");
            Assert.That(r.MaxWindowGc, Is.EqualTo(1.0).Within(1e-12), "window GCGC");
            Assert.That(r.Breach, Is.True, "0 < 0.1 and 1 > 0.9");
        });
    }

    // A window larger than the CDS: the whole CDS is one window (TestSpec 2): min = max = global.
    [TestCase(8)]
    [TestCase(9)]
    [TestCase(1000)]
    public void AnalyzeGc_WindowAtLeastCdsLength_IsOneWindow(int window)
    {
        var r = MrnaConstructAssembler.AnalyzeGc("GCGCATAT", window, 0.3, 0.7);
        Assert.Multiple(() =>
        {
            Assert.That(r.MinWindowGc, Is.EqualTo(0.5).Within(1e-12), "one window = whole CDS");
            Assert.That(r.MaxWindowGc, Is.EqualTo(0.5).Within(1e-12), "one window = whole CDS");
            Assert.That(r.GlobalGc, Is.EqualTo(0.5).Within(1e-12), "global");
            Assert.That(r.Breach, Is.False, "0.5 inside 0.3..0.7");
        });
    }

    // All-GC and all-AT extremes.
    [Test]
    public void AnalyzeGc_UniformSequences()
    {
        var gc = MrnaConstructAssembler.AnalyzeGc("GGGCCC", 3, 0.0, 1.0);
        var at = MrnaConstructAssembler.AnalyzeGc("AAATTT", 3, 0.0, 1.0);
        Assert.Multiple(() =>
        {
            Assert.That(gc.MinWindowGc, Is.EqualTo(1.0).Within(1e-12), "all GC");
            Assert.That(at.MaxWindowGc, Is.Zero.Within(1e-12), "all AT");
        });
    }

    #endregion

    #region AnalyzeGc - argument contracts

    [Test]
    public void AnalyzeGc_ArgumentContracts()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc(null!, 50, 0.3, 0.7), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null cds");
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc("", 50, 0.3, 0.7), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty cds");
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc("GCGC", 0, 0.3, 0.7), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(), "window 0");
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc("GCGC", 2, 0.7, 0.3), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "min > max");
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc("GCGC", 2, double.NaN, 0.7), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "NaN bound");
            Assert.That(() => MrnaConstructAssembler.AnalyzeGc("GCXC", 2, 0.3, 0.7), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "non-ACGT character");
        });
    }

    #endregion
}
