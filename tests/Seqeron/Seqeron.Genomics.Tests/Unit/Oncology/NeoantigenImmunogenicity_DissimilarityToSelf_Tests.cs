// ONCO-IMMUNOGEN-001 — dissimilarity to the self-proteome (Richman 2019)
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Source: Richman LP et al. (2019) Cell Syst 9:375, https://doi.org/10.1016/j.cels.2019.08.009 (a = 32, alignments >= 6).
// Oracle: immunogenicity_oracle.jsonl.gz rows `dissimilarity` (synthetic self-proteome stand-in, 2 sets x 7 peptides).

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_DissimilarityToSelf_Tests
{
    // M8 — 14 oracle rows. The oracle forms 1 - R_self in double precision (cancellation near R = 1 limits its own
    // relative accuracy to ~1e-9 for dissimilarity ~ 4.5e-7), so the comparison is relative 1e-9 plus the exact
    // closed form 1/(1+G) checked in DissimilarityToSelf_SmallValue_UsesComplementWithoutCancellation.
    [Test]
    public void DissimilarityToSelf_OracleRows_Match()
    {
        var rows = ImmunogenicityOracle.Rows("dissimilarity").ToList();
        Assert.That(rows, Has.Count.EqualTo(14));
        foreach (JsonElement r in rows)
        {
            string pep = r.GetProperty("peptide").GetString()!;
            List<string> self = r.GetProperty("self").EnumerateArray().Select(e => e.GetString()!).ToList();
            double expected = r.GetProperty("dissimilarity").GetDouble();
            double got = NeoantigenImmunogenicity.DissimilarityToSelf(pep, self);
            Assert.That(got, Is.EqualTo(expected).Within(Math.Max(expected * 1e-9, 1e-15)),
                $"{pep} vs {r.GetProperty("self_set").GetString()}: 1 - R_self at a = 32, min length 6 (Richman 2019; oracle)");
        }
    }

    // Hand computation (Evidence): best scores 32 and 30, a = 32: 1 - (1+e^-9.74)/(2+e^-9.74) = 0.49998526.
    [Test]
    public void DissimilarityToSelf_Scores32And30_HandComputation()
    {
        double e = Math.Exp(-4.86936 * 2.0);
        double expected = 1.0 - (1.0 + e) / (2.0 + e);
        double got = NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", ImmunogenicityOracle.SelfSet("no_score35"));
        Assert.That(got, Is.EqualTo(0.49998526144691735).Within(1e-12), "oracle value");
        Assert.That(got, Is.EqualTo(expected).Within(1e-9), "hand computation 1/(1 + G), G = 1 + e^(-k*2)");
    }

    [Test]
    public void DissimilarityToSelf_SmallValue_UsesComplementWithoutCancellation()
    {
        // best scores 35, 32, 30: G = e^(4.86936*3) + 1 + e^(-4.86936*2); dissimilarity = 1/(1+G)
        double g = Math.Exp(4.86936 * 3) + 1.0 + Math.Exp(-4.86936 * 2);
        double expected = 1.0 / (1.0 + g);
        double got = NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", ImmunogenicityOracle.SelfSet("full"));
        Assert.That(got, Is.EqualTo(expected).Within(expected * 1e-9), "Richman 2019: dissimilarity = 1 - R_self = Z^-1; Z = 1 + sum exp(-k(a - s))");
    }

    // M9 — minimum alignment length 6.
    [Test]
    public void DissimilarityToSelf_ShortAlignmentDropped_UnlessMinLengthOne()
    {
        List<string> self = ImmunogenicityOracle.SelfSet("full");
        Assert.That(NeoantigenImmunogenicity.DissimilarityToSelf("AWWWWWAAA", self), Is.EqualTo(1.0),
            "best score 55 over 5 residues is shorter than 6 -> dropped -> no alignment -> 1 (Richman 2019, length >= 6)");
        Assert.That(NeoantigenImmunogenicity.DissimilarityToSelf("AWWWWWAAA", self, minAlignmentLength: 1), Is.EqualTo(0.0).Within(1e-12),
            "without the filter score 55 >> a = 32 -> R_self = 1 -> dissimilarity 0 (oracle dissimilarity_no_minlen)");
    }

    // M10 — empty / no alignment -> 1.
    [Test]
    public void DissimilarityToSelf_EmptySelfOrNoAlignment_IsOne()
    {
        Assert.That(NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", Array.Empty<string>()), Is.EqualTo(1.0), "R_self = 0 -> 1 (paper scale: 1 = poor alignment)");
        Assert.That(NeoantigenImmunogenicity.DissimilarityToSelf("HHHHHHHHH", ImmunogenicityOracle.SelfSet("full")), Is.EqualTo(1.0), "no positive alignment");
    }

    // S2 / INV-5 — non-increasing when a self sequence is added.
    [Test]
    public void DissimilarityToSelf_AddingSelfSequence_NeverIncreases()
    {
        List<string> self = ImmunogenicityOracle.SelfSet("full");
        double prev = 1.0;
        for (int n = 0; n <= self.Count; n++)
        {
            double d = NeoantigenImmunogenicity.DissimilarityToSelf("LGDAVQRGW", self.Take(n).ToList());
            Assert.That(d, Is.InRange(0.0, 1.0));
            Assert.That(d, Is.LessThanOrEqualTo(prev), "INV-5");
            prev = d;
        }
    }

    // INV-5 — equals 1 - Foreignness-style R_self at a = 32 for a single self sequence with min length satisfied.
    [Test]
    public void DissimilarityToSelf_EqualsOneMinusRecognitionOfBestScores()
    {
        List<string> self = ImmunogenicityOracle.SelfSet("no_score35");
        var scores = self.Select(s => NeoantigenImmunogenicity.BestUngappedAlignment("LGDAVQRGW", s)).Where(a => a.Score > 0 && a.Length >= 6).Select(a => (double)a.Score).ToList();
        double r = NeoantigenImmunogenicity.RecognitionProbability(scores, 32.0, 4.86936);
        Assert.That(NeoantigenImmunogenicity.DissimilarityToSelf("LGDAVQRGW", self), Is.EqualTo(1.0 - r).Within(1e-12), "INV-5");
    }

    [Test]
    public void DissimilarityToSelf_InvalidInputs_Throw()
    {
        var self = new[] { "GILGFVFTLAAA" };
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.DissimilarityToSelf(null!, self));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", null!));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("", self));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", new[] { "GIL-FV" }));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", self, minAlignmentLength: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", self, k: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.DissimilarityToSelf("GILGFVFTL", self, a: double.NaN));
    }

    // M19 (part).
    [Test]
    public void DissimilarityConstants_MatchPublishedValues()
    {
        Assert.That(NeoantigenImmunogenicity.SelfDissimilarityA, Is.EqualTo(32.0), "Richman 2019 STAR Methods: a = 32");
        Assert.That(NeoantigenImmunogenicity.MinSelfAlignmentLength, Is.EqualTo(6), "Richman 2019: shortest alignment length 6");
    }
}
