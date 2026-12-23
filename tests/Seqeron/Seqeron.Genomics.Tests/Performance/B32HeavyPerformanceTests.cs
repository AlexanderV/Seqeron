// B32 (mRNA construct design) - heavy-tier performance / large-input cases of the batch.
// (research-grade, alpha, not for clinical or diagnostic use)
// These cases are the long-running ones of the batch's TestSpecs: they are part of the heavy tier (run once per batch,
// README docs/Validation/review-2026-09 "Heavy tier"), not of the per-WP targeted tier. They are NOT [Explicit]:
// the heavy tier runs the whole test project without a filter, so every case here executes there.
//
// MRNA-STABILITY-001 - S6 large-input guard (5 000 nt)
// Evidence: docs/Evidence/MRNA-STABILITY-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-STABILITY-001.md (S6)
// Source: McCaskill JS (1990) Biopolymers 29:1105 (O(n^3) partition function). https://doi.org/10.1002/bip.360290621
//         Wayment-Steele HK et al. (2021) Nucleic Acids Res 49:10604, eq. 4-7 (p_unpaired, AUP, SUP). https://doi.org/10.1093/nar/gkab764
// Measured runtimes of the repo engine (recorded 2026-12-23, MrnaStability_Unpaired_Tests S6 note): 1 000 nt about 9 s,
// 2 000 nt about 85 s, 5 000 nt about 20 min - cubic in the length, so the fast tier keeps 1 000 nt and this file holds 5 000 nt.

namespace Seqeron.Genomics.Tests.Performance;

[TestFixture]
[Category("Performance")]
[Category("MolTools")]
[NonParallelizable]
public class B32HeavyPerformanceTests
{
    #region MRNA-STABILITY-001 (S6) - CalculateUnpairedProfile on a 5 000-nt input

    // S6 - a 5 000-nt random sequence (fixed seed, deterministic) completes inside the engine's documented limits and
    // returns one probability per nucleotide with AUP in [0, 1] (INV-7). No wall-clock assertion: the bound of the
    // TestSpec row is "no hang", and the measured 20 min are a property of the O(n^3) engine, not of this unit.
    [Test]
    public void MrnaStability_CalculateUnpairedProfile_FiveThousandNucleotides_Completes()
    {
        const int n = 5000;
        var rng = new Random(3206);
        string seq = new(Enumerable.Range(0, n).Select(_ => "ACGU"[rng.Next(4)]).ToArray());

        var p = MrnaStability.CalculateUnpairedProfile(seq);

        Assert.That(p.PUnpaired.Count, Is.EqualTo(n), "one probability per nucleotide (Wayment-Steele eq. 4)");
        Assert.That(p.Aup, Is.InRange(0.0, 1.0), "INV-7: AUP is the mean of probabilities");
        Assert.That(p.Sup, Is.EqualTo(p.Aup * n).Within(1e-9), "INV-8: SUP = N * AUP (eq. 5-6)");
    }

    #endregion
}
