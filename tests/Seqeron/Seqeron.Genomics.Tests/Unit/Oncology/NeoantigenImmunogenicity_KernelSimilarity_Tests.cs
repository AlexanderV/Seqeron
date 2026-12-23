// ONCO-IMMUNOGEN-001 — kernel similarity of a neopeptide to its wild-type counterpart (Bjerregaard 2017 via Shen 2012)
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Sources: Shen WJ et al. (2012) arXiv:1205.6031 (BLOSUM62-2 = Table 8, K1/K2/K3, correlation normalisation, beta_peptide 0.11387);
//          Bjerregaard AM et al. (2017) Front Immunol 8:1566.  Oracle rows: shen_kernel (10), shen_kernel_beta (1).

using System.Text.Json;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class NeoantigenImmunogenicity_KernelSimilarity_Tests
{
    // M17 — oracle rows within 1e-9.
    [Test]
    public void KernelSimilarity_OracleRows_Match()
    {
        var rows = ImmunogenicityOracle.Rows("shen_kernel").ToList();
        Assert.That(rows, Has.Count.EqualTo(10));
        foreach (JsonElement r in rows)
        {
            string f = r.GetProperty("f").GetString()!, g = r.GetProperty("g").GetString()!;
            Assert.That(NeoantigenImmunogenicity.KernelSimilarity(f, g, r.GetProperty("beta").GetDouble()), Is.EqualTo(r.GetProperty("similarity").GetDouble()).Within(1e-9),
                $"K^({f},{g}) with Shen Table 8 and beta {r.GetProperty("beta").GetDouble()} (oracle shen_kernel)");
        }
        JsonElement b1 = ImmunogenicityOracle.Rows("shen_kernel_beta").Single();
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity(b1.GetProperty("f").GetString()!, b1.GetProperty("g").GetString()!, 1.0),
            Is.EqualTo(b1.GetProperty("similarity").GetDouble()).Within(1e-9), "beta = 1 row (oracle shen_kernel_beta)");
    }

    // Evidence: GILGFVFTL vs GILGFVFTM = 0.99179662 at the default beta.
    [Test]
    public void KernelSimilarity_DefaultBeta_IsShenPeptideBeta()
    {
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity("GILGFVFTL", "GILGFVFTM"), Is.EqualTo(0.99179662).Within(1e-8), "Evidence recommendation 10 (beta = 0.11387, ASSUMPTION A1)");
        Assert.That(NeoantigenImmunogenicity.ShenPeptideBeta, Is.EqualTo(0.11387), "Shen 2012 eq. 10");
    }

    // M18 — hand value of two 1-mers at beta = 1 (Table 8: A-A 3.9029, W-W 38.1078, A-W 0.4165).
    [Test]
    public void KernelSimilarity_OneMersAlanineTryptophan_HandValue()
    {
        double expected = 0.4165 / Math.Sqrt(3.9029 * 38.1078);
        Assert.That(expected, Is.EqualTo(0.034150).Within(1e-6), "hand computation (Evidence)");
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity("A", "W", 1.0), Is.EqualTo(expected).Within(1e-6), "K^(x,y) = K(x,y)/sqrt(K(x,x)K(y,y)) (Shen 2012)");
    }

    // Hand computation of K3 over all k (Shen Step 3): with c = 3.9029^beta, K3(A^5,A^5) = sum_k (6-k)^2 c^k = 74.9499;
    // K3(A^5,A^4) = sum_{k=1..4} (6-k)(5-k) c^k, K3(A^4,A^4) = sum_{k=1..4} (5-k)^2 c^k.
    [Test]
    public void KernelSimilarity_PolyAlanine_MatchesClosedFormOfAllKmerSum()
    {
        double beta = NeoantigenImmunogenicity.ShenPeptideBeta;
        double c = Math.Pow(3.9029, beta);
        double k55 = 0, k54 = 0, k44 = 0;
        for (int k = 1; k <= 5; k++) k55 += (6 - k) * (6 - k) * Math.Pow(c, k);
        for (int k = 1; k <= 4; k++) { k54 += (6 - k) * (5 - k) * Math.Pow(c, k); k44 += (5 - k) * (5 - k) * Math.Pow(c, k); }
        Assert.That(k55, Is.EqualTo(74.9499).Within(1e-3), "Evidence hand computation 29.19 + 21.82 + 14.33 + 7.44 + 2.17");
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity("AAAAA", "AAAAA"), Is.EqualTo(1.0).Within(1e-12), "K^(x,x) = 1");
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity("AAAAA", "AAAA"), Is.EqualTo(k54 / Math.Sqrt(k55 * k44)).Within(1e-12),
            "different lengths allowed; all k from 1 to the shorter length, every k-mer pair with multiplicity (Shen 2012 K3)");
    }

    // INV-9 / C3 — symmetric, in (0, 1], 1 for identical.
    [Test]
    public void KernelSimilarity_IsSymmetricBoundedAndOneOnIdentity()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("shen_kernel"))
        {
            string f = r.GetProperty("f").GetString()!, g = r.GetProperty("g").GetString()!;
            double fg = NeoantigenImmunogenicity.KernelSimilarity(f, g), gf = NeoantigenImmunogenicity.KernelSimilarity(g, f);
            Assert.That(fg, Is.EqualTo(gf).Within(1e-12), $"INV-9 symmetry {f}/{g}");
            Assert.That(fg, Is.GreaterThan(0.0).And.LessThanOrEqualTo(1.0 + 1e-12), "INV-9 range (0, 1]");
            Assert.That(NeoantigenImmunogenicity.KernelSimilarity(f, f), Is.EqualTo(1.0).Within(1e-12), "INV-9 identity");
        }
    }

    // S12 — input contract.
    [Test]
    public void KernelSimilarity_InvalidInputs_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.KernelSimilarity(null!, "A"));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.KernelSimilarity("A", null!));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.KernelSimilarity("", "A"));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.KernelSimilarity("AXA", "AAA"));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.KernelSimilarity("A", "A", 0.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.KernelSimilarity("A", "A", -1.0));
        Assert.Throws<ArgumentOutOfRangeException>(() => NeoantigenImmunogenicity.KernelSimilarity("A", "A", double.NaN));
        Assert.That(NeoantigenImmunogenicity.KernelSimilarity("gilgfvftl", "GILGFVFTM"), Is.EqualTo(NeoantigenImmunogenicity.KernelSimilarity("GILGFVFTL", "GILGFVFTM")), "lower case accepted");
    }
}
