using static Seqeron.Genomics.Annotation.EpigeneticsAnalyzer;

namespace Seqeron.Genomics.Tests.Mutation;

/// <summary>
/// EPIGEN-* mutation killers: exact-value and inclusive-boundary tests pinning rules whose
/// canonical tests only used range assertions, leaving relational / arithmetic mutants alive.
///
/// Evidence:
///  - ChromHMM present/absent binarization at an inclusive threshold (Ernst &amp; Kellis 2012).
///  - Roadmap Epigenomics single-mark → state mapping.
///  - Allele-specific-methylation imprinting score and DMR call (Barlow &amp; Bartolomei 2014).
///  - CpG / CHG / CHH context window definition (Krueger &amp; Andrews 2011, Bismark).
/// </summary>
[TestFixture]
public class EpigeneticsAnalyzerMutationTests
{
    private const double Tol = 1e-9;

    #region PredictChromatinState — inclusive presence threshold (signal == threshold)

    [Test]
    public void PredictChromatinState_K4me1ExactlyAtThreshold_IsWeakEnhancer()
    {
        // Signal exactly equal to the default 0.5 presence call must count as PRESENT (>=).
        var state = PredictChromatinState(0, 0.5, 0, 0, 0, 0, presenceThreshold: 0.5);
        Assert.That(state, Is.EqualTo(ChromatinState.WeakEnhancer)); // a '>' mutant ⇒ LowSignal
    }

    [Test]
    public void PredictChromatinState_K36me3ExactlyAtThreshold_IsTranscribed()
    {
        Assert.That(PredictChromatinState(0, 0, 0, 0.5, 0, 0, presenceThreshold: 0.5), Is.EqualTo(ChromatinState.Transcribed));
    }

    [Test]
    public void PredictChromatinState_K27me3ExactlyAtThreshold_IsRepressed()
    {
        Assert.That(PredictChromatinState(0, 0, 0, 0, 0.5, 0, presenceThreshold: 0.5), Is.EqualTo(ChromatinState.Repressed));
    }

    [Test]
    public void PredictChromatinState_K9me3ExactlyAtThreshold_IsPresent()
    {
        // signal == threshold is present: Roadmap18 (default) → the near-tie ZNF/Rpts. Below the threshold → Quies.
        Assert.That(PredictChromatinState(0, 0, 0, 0, 0, 0.5, presenceThreshold: 0.5), Is.EqualTo(ChromatinState.ZnfRepeats));
        Assert.That(PredictChromatinState(0, 0, 0, 0, 0, 0.49, presenceThreshold: 0.5), Is.EqualTo(ChromatinState.LowSignal));
    }

    [Test]
    public void AnnotateHistoneModifications_MarkExactlyAtThreshold_IsPresent()
    {
        // signal == threshold is present (guard is strict 'signal < threshold' ⇒ LowSignal only below).
        var mods = AnnotateHistoneModifications(new[] { (0, 10, "H3K4me3", 0.5) }, presenceThreshold: 0.5).ToList();
        Assert.That(mods, Has.Count.EqualTo(1));
        Assert.That(mods[0].PredictedState, Is.EqualTo(ChromatinState.ActivePromoter));
    }

    #endregion

    #region PredictImprintedGenes — Akbari 2022 Δ criterion: strict boundary (the retired legacy overload was deleted, R3-A8.1)

    [Test]
    public void PredictImprintedGenes_DifferenceExactlyAtAkbariCutoff_IsNotReported()
    {
        // |0.25 − 0.05| == 0.20 exactly (binary-exact): the strict '>' drops it; a '>=' mutant would report it.
        Assert.That(PredictImprintedGenes(new[] { ("g", 0, 10, 0.25, 0.05) }), Is.Empty);
        Assert.That(PredictImprintedGenes(new[] { ("g", 0, 10, 0.26, 0.05) }).Count(), Is.EqualTo(1));
    }

    // Sourced default (Akbari 2022, |Δ| > 0.20): score = |Δ|, HasDMR = criterion passed, origin = more-methylated parent.
    [Test]
    public void PredictImprintedGenes_AkbariDelta_ScoreIsAbsoluteDelta_BelowCutoffDropped()
    {
        Assert.That(PredictImprintedGenes(new[] { ("g", 0, 10, 0.6, 0.45) }), Is.Empty, "|Δ| = 0.15 <= 0.20");
        var gene = PredictImprintedGenes(new[] { ("g", 0, 10, 0.1, 0.9) }).Single();
        Assert.That(gene.ImprintingScore, Is.EqualTo(0.8).Within(Tol));
        Assert.That(gene.HasDMR, Is.True);
        Assert.That(gene.ParentalOrigin, Is.EqualTo("Paternal"));
    }

    #endregion

    #region GetMethylationContext — index guards

    [Test]
    public void GetMethylationContext_IndexEqualsLength_ReturnsNull()
    {
        // index == length must be rejected by the index>=length guard (a '>' mutant would
        // read past the end and throw).
        Assert.That(GetMethylationContext("ACGT", 4), Is.Null);
    }

    [Test]
    public void GetMethylationContext_TerminalCytosineNoDownstream_ReturnsNull()
    {
        // Last base is C with no downstream base: the 'index+1 >= length' guard returns null
        // (a '>' or 'index-1' mutant would read sequence[index+1] out of range).
        Assert.That(GetMethylationContext("AAAC", 3), Is.Null);
    }

    #endregion
}
