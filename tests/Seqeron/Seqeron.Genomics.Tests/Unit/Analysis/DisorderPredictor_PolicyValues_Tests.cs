// DISORDER-REGION-001 / DISORDER-MORF-001 — audit A14.3: sourced replacements of unsourced policy values.
// ScoreMargin: mean TOP-IDP score minus the Campen et al. 2008 cut-off 0.542 (replaces the library "Confidence" rescaling as the quantity to read).
// Flavor: MobiDB-lite 3.0 region flavor (Necci et al. 2020; Das & Pappu 2013), identical to ClassifyRegionFlavorMobiDbLite on the region residues.
// MoRF Score: dip depth (0.5 - mean TOP-IDP score over the dip) / 0.5 (Cheng/Oldfield dip definition; value locked by DisorderPredictor_MoRF_Tests).

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_PolicyValues_Tests
{
#pragma warning disable CS0618 // legacy Confidence/label are checked on purpose against the obsolete overload (R2-A7.1)
    [Test]
    public void ScoreMargin_IsMeanScoreMinusCampenCutoff_AndLegacyConfidenceIsItsRescaling()
    {
        string seq = new string('P', 30);
        var region = DisorderPredictor.PredictDisorderRegions(seq).DisorderedRegions.Single();
        Assert.That(region.ScoreMargin, Is.EqualTo(region.MeanScore - 0.542).Within(1e-12));
        Assert.That(region.ScoreMargin, Is.GreaterThan(0));
        Assert.That(double.IsNaN(region.Confidence), Is.True, "the default result never reports the legacy confidence");
        Assert.That(double.IsNaN(DisorderPredictor.PredictDisorder(seq).DisorderedRegions.Single().Confidence), Is.True);

        var full = DisorderPredictor.PredictDisorderLegacyHeuristics(seq).DisorderedRegions.Single();
        Assert.That(full.ScoreMargin, Is.EqualTo(region.ScoreMargin).Within(1e-15));
        Assert.That(full.Confidence, Is.EqualTo(Math.Min(1.0, full.ScoreMargin / (1.0 - 0.542))).Within(1e-12));
    }

    [TestCase("P", DisorderPredictor.DisorderFlavor.ProlineRich)]            // fraction P = 1 >= 0.32, FCR 0
    [TestCase("E", DisorderPredictor.DisorderFlavor.NegativePolyelectrolyte)] // FCR 1 > 0.35, f- = 1, NCPR 1 > 0.35
    [TestCase("K", DisorderPredictor.DisorderFlavor.PositivePolyelectrolyte)]
    [TestCase("EK", DisorderPredictor.DisorderFlavor.Polyampholyte)]          // f+ = f- = 0.5, NCPR 0
    [TestCase("G", DisorderPredictor.DisorderFlavor.GlycineRich)]
    [TestCase("S", DisorderPredictor.DisorderFlavor.Polar)]
    public void Flavor_IsMobiDbLiteFlavorOfRegionSequence(string unit, DisorderPredictor.DisorderFlavor expected)
    {
        string seq = string.Concat(Enumerable.Repeat(unit, 40 / unit.Length));
        var regions = DisorderPredictor.PredictDisorderRegions(seq, minRegionLength: 5).DisorderedRegions;
        Assert.That(regions, Is.Not.Empty);
        foreach (var r in regions)
        {
            string sub = seq.Substring(r.Start, r.End - r.Start + 1);
            Assert.That(r.Flavor, Is.EqualTo(DisorderPredictor.ClassifyRegionFlavorMobiDbLite(sub)));
            Assert.That(r.Flavor, Is.EqualTo(expected));
        }
    }

    [Test]
    public void RegionType_IsTheFlavorName_AndLegacyLabelOnlyFromTheLegacyOverload()
    {
        var r = DisorderPredictor.PredictDisorderRegions(new string('E', 30)).DisorderedRegions.Single();
        Assert.That(r.RegionType, Is.EqualTo("NegativePolyelectrolyte"));
        Assert.That(r.Flavor, Is.EqualTo(DisorderPredictor.DisorderFlavor.NegativePolyelectrolyte));
        Assert.That(DisorderPredictor.PredictDisorderLegacyHeuristics(new string('E', 30)).DisorderedRegions.Single().RegionType,
            Is.EqualTo("Acidic"));
    }

    [Test]
    public void MoRFScore_IsDipDepth_RecomputedFromTheTopIdpProfile()
    {
        string seq = new string('P', 25) + new string('L', 30) + new string('P', 25);
        var morf = DisorderPredictor.PredictMoRFs(seq).Single();
        var res = DisorderPredictor.PredictDisorderRegions(seq).ResiduePredictions;
        double mean = Enumerable.Range(morf.Start, morf.End - morf.Start + 1).Average(i => res[i].DisorderScore);
        Assert.That(morf.Score, Is.EqualTo((0.5 - mean) / 0.5).Within(1e-12));
        Assert.That(morf.Score, Is.EqualTo(0.275934).Within(1e-6));
    }
}
