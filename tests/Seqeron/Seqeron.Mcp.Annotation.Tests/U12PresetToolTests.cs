using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>B11 F65: the U12 typing preset / thresholds reach predict_introns, predict_gene_structure (greedy) and detect_alternative_splicing.</summary>
[TestFixture]
public class U12PresetToolTests
{
    private static string C(int n) => new('C', n);
    private static string G(int n) => new('G', n);

    // GU-AG intron whose donor window scores 8.77 bits (> 7.0 balanced, < 9.0 strict).
    private static readonly string Weak = C(40) + C(30) + "GUAUCCAUUUGA" + G(20) + "UUCCUUAAC" + G(12) + "AG" + C(30) + C(40);

    private static bool AnyU12(PredictIntronsResult r) => r.Introns.Any(i => i.Type == "U12");

    [Test]
    public void PredictIntrons_Preset_StrictDropsWeakDonorU12_BalancedAndDefaultKeep_CaseInsensitive()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AnyU12(AnnotationTools.PredictIntrons(Weak, 30)), Is.True);
            Assert.That(AnyU12(AnnotationTools.PredictIntrons(Weak, 30, u12Preset: "Balanced")), Is.True);
            Assert.That(AnyU12(AnnotationTools.PredictIntrons(Weak, 30, u12Preset: "STRICT")), Is.False);
            Assert.That(AnyU12(AnnotationTools.PredictIntrons(Weak, 30, u12Preset: "strict", u12MinDonorBits: 5)), Is.True, "explicit bits override the preset");
        });
    }

    [Test]
    public void Presets_UnknownName_Throws_InAllThreeTools()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnnotationTools.PredictIntrons(Weak, 30, u12Preset: "loose"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.PredictGeneStructure(Weak, u12Preset: "loose"));
            Assert.Throws<ArgumentException>(() => AnnotationTools.DetectAlternativeSplicing(Weak, u12Preset: "loose"));
        });
    }

    [Test]
    public void GeneStructureGreedy_Preset_StrictRemovesU12Intron()
    {
        var balanced = AnnotationTools.PredictGeneStructure(Weak, minIntronLength: 40);
        var strict = AnnotationTools.PredictGeneStructure(Weak, minIntronLength: 40, u12Preset: "strict");
        Assert.Multiple(() =>
        {
            Assert.That(balanced.Introns.Any(i => i.Type == "U12"), Is.True);
            Assert.That(strict.Introns.Any(i => i.Type == "U12"), Is.False);
        });
    }

    [Test]
    public void DetectAlternativeSplicing_Thresholds_AcceptedAndNoU12ThresholdNeverAddsEvents()
    {
        var def = AnnotationTools.DetectAlternativeSplicing(Weak, minIntronLength: 40);
        var none = AnnotationTools.DetectAlternativeSplicing(Weak, minIntronLength: 40, u12MinDonorBits: 1000);
        Assert.That(none.Events.Count, Is.LessThanOrEqualTo(def.Events.Count));
    }
}
