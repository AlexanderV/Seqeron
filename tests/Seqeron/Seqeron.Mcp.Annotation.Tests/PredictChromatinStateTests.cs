using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class PredictChromatinStateTests
{
    // Signature order: h3k4me3, h3k4me1, h3k27ac, h3k36me3, h3k27me3, h3k9me3.

    [Test]
    public void PredictChromatinState_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.PredictChromatinState(1, 0, 0, 0, 0, 0, presenceThreshold: 0.5));
        // Signals must be in [0,1]; ValidateSignal throws ArgumentOutOfRangeException (an ArgumentException).
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.PredictChromatinState(-0.1, 0, 0, 0, 0, 0, presenceThreshold: 0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.PredictChromatinState(0, 1.5, 0, 0, 0, 0, presenceThreshold: 0.5));
    }

    [Test]
    public void PredictChromatinState_Binding_InvokesSuccessfully()
    {
        // EpigeneticsAnalyzer.PredictChromatinState (ChromHMM present/absent, threshold 0.5).
        Assert.Multiple(() =>
        {
            // H3K4me3 alone -> active promoter.
            Assert.That(AnnotationTools.PredictChromatinState(1, 0, 0, 0, 0, 0, presenceThreshold: 0.5).State,
                Is.EqualTo("ActivePromoter"));
            // H3K4me1 + H3K27ac -> active enhancer.
            Assert.That(AnnotationTools.PredictChromatinState(0, 1, 1, 0, 0, 0, presenceThreshold: 0.5).State,
                Is.EqualTo("ActiveEnhancer"));
            // H3K4me1 without H3K27ac -> weak enhancer.
            Assert.That(AnnotationTools.PredictChromatinState(0, 1, 0, 0, 0, 0, presenceThreshold: 0.5).State,
                Is.EqualTo("WeakEnhancer"));
            // H3K36me3 -> transcribed.
            Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 1, 0, 0, presenceThreshold: 0.5).State,
                Is.EqualTo("Transcribed"));
            // H3K27me3 -> Polycomb-repressed.
            Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 0, 1, 0, presenceThreshold: 0.5).State,
                Is.EqualTo("Repressed"));
            // H3K9me3 alone -> ZNF/Rpts under the default Roadmap18 model (posterior 0.4412 vs Het 0.4156, numpy).
            Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 1, presenceThreshold: 0.5).State,
                Is.EqualTo("ZnfRepeats"));
        });
    }

    [Test]
    public void PredictChromatinState_MethodParameter_SelectsDecoder()
    {
        // H3K9me3 alone: Roadmap18 → ZnfRepeats (ZNF/Rpts), Roadmap15 → Het.
        Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 1, 0.5, "Roadmap18").State, Is.EqualTo("ZnfRepeats"));
        Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 1, 0.5, "Roadmap15").State, Is.EqualTo("Heterochromatin"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 1, 0.5, "SignatureTable"));   // retired (R2-A7.3)
        // H3K27ac alone: EnhA2 in the 18-state model; ignored (→ Quies) by the 15-state model.
        Assert.That(AnnotationTools.PredictChromatinState(0, 0, 1, 0, 0, 0, presenceThreshold: 0.5).State, Is.EqualTo("ActiveEnhancer"));
        Assert.That(AnnotationTools.PredictChromatinState(0, 0, 1, 0, 0, 0, 0.5, "Roadmap15").State, Is.EqualTo("LowSignal"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 1, 0.5, "ChromHMM"));
    }

    [Test]
    public void PredictChromatinState_BivalentAndLowSignal()
    {
        // H3K4me3 + H3K27me3 -> bivalent promoter (checked before ActivePromoter).
        Assert.That(AnnotationTools.PredictChromatinState(1, 0, 0, 0, 1, 0, presenceThreshold: 0.5).State,
            Is.EqualTo("BivalentPromoter"));
        // H3K4me1 + H3K27me3 -> bivalent enhancer.
        Assert.That(AnnotationTools.PredictChromatinState(0, 1, 0, 0, 1, 0, presenceThreshold: 0.5).State,
            Is.EqualTo("BivalentEnhancer"));
        // No mark present -> low signal.
        Assert.That(AnnotationTools.PredictChromatinState(0, 0, 0, 0, 0, 0, presenceThreshold: 0.5).State,
            Is.EqualTo("LowSignal"));
    }
}
