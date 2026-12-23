// MRNA-ASSEMBLE-001 - Stability slot of the construct (MRNA-STABILITY-001 composed, research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Source: Leppek K et al. 2022 Nat Commun 13:1536 (DegScore); Wayment-Steele HK et al. 2021 Nucleic Acids Res 49:10604 (SUP / AUP). The slot is
//         filled only on request (a second cubic fold of the transcript); the numbers are those of MrnaStability, nothing is recomputed here.
// ASSUMPTION: the CDS side is the CDS with its stops, the 5' side leader + 5'UTR, the 3' side 3'UTR + poly(A) (Evidence A9, ASSEMBLE option AssessStability).

using Seqeron.Genomics.MolTools;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_Stability_Tests
{
    private static readonly string[] Epitope = ["MKRTAAGLV"];

    // The slot is empty unless requested (no second fold in the default assembly).
    [Test]
    public void Assemble_Default_HasNoStabilityReport()
    {
        var c = MrnaConstructAssembler.Assemble(Epitope, new MrnaConstructOptions { AddMitd = false });
        Assert.That(c.Stability, Is.Null);
    }

    // Hand values: 9 residues + 1 TGA = 10 codons and 30 nt; the construct is 53 (leader + 5'UTR) + 30 + 295 (3'UTR) + 110 (poly(A)) = 488 nt (WHO INN 11889 lengths);
    // the GC fraction is counted by hand from the CDS characters, independent of the callee.
    [Test]
    [Category("Assumption")]
    public void Assemble_AssessStability_FillsTheReportOfTheConstruct()
    {
        var c = MrnaConstructAssembler.Assemble(Epitope, new MrnaConstructOptions { AddMitd = false, AssessStability = true });
        StabilityReport r = c.Stability!;
        int gc = c.Cds.Count(ch => ch is 'G' or 'C');
        Assert.Multiple(() =>
        {
            Assert.That(r, Is.Not.Null);
            Assert.That(c.Cds, Has.Length.EqualTo(30));
            Assert.That(r.DegScoreCds.Sequence, Has.Length.EqualTo(488));
            Assert.That(r.DegScoreCds.Sequence, Is.EqualTo(c.TranscriptRna));
            Assert.That(r.Translation.CodonCount, Is.EqualTo(10));
            Assert.That(r.Translation.GcFraction, Is.EqualTo(gc / 30.0).Within(1e-12));
            Assert.That(r.Limitations, Is.Not.Empty);
            Assert.That(r.Limitations[0], Does.Contain("not for clinical or diagnostic use"));
        });
    }

    // Differential against the unit: the slot equals AssessStability called with the documented slices of the transcript.
    [Test]
    public void Assemble_AssessStability_EqualsTheUnitOnTheTranscriptSlices()
    {
        var c = MrnaConstructAssembler.Assemble(Epitope, new MrnaConstructOptions { AddMitd = false, AssessStability = true });
        string dna = c.TranscriptDna;
        StabilityReport expected = MrnaStability.AssessStability(
            dna[c.Layout.Cds.Start..c.Layout.Cds.End], dna[..c.Layout.Cds.Start], dna[c.Layout.Cds.End..], CodonOptimizer.Human);
        Assert.Multiple(() =>
        {
            Assert.That(c.Stability!.DegScoreCds.Score, Is.EqualTo(expected.DegScoreCds.Score));
            Assert.That(c.Stability.DegScoreCds.EstimatedHalfLifeHours, Is.EqualTo(expected.DegScoreCds.EstimatedHalfLifeHours));
            Assert.That(c.Stability.Unpaired.MfeStructure, Is.EqualTo(expected.Unpaired.MfeStructure));
            Assert.That(c.Stability.Translation, Is.EqualTo(expected.Translation));
        });
    }
}
