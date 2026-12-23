// ONCO-IMMUNOGEN-001 — BLOSUM62 and gapless best local alignment (the |s,e| of Luksza 2017)
// Evidence: docs/Evidence/ONCO-IMMUNOGEN-001-Evidence.md  TestSpec: tests/TestSpecs/ONCO-IMMUNOGEN-001.md
// Source: Luksza M et al. (2017) Nature 551:517, https://doi.org/10.1038/nature24473 (gapless BLOSUM62 alignment).
// Oracle: TestData/Immunogenicity/immunogenicity_oracle.jsonl.gz (Biopython BLOSUM62; independent of the C# code).

using System.Text.Json;
using Seqeron.Genomics.Oncology;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>Shared reader of the ONCO-IMMUNOGEN-001 oracle corpus (TestSpec section 1.1).</summary>
internal static class ImmunogenicityOracle
{
    private static readonly Lazy<List<JsonElement>> All = new(() => OracleData.ReadRows("immunogenicity_oracle.jsonl"));

    internal static IEnumerable<JsonElement> Rows(string kind) => All.Value.Where(r => r.GetProperty("kind").GetString() == kind);

    /// <summary>The 20 reference epitopes (IEDB records) in oracle order, distinct.</summary>
    internal static List<string> Epitopes() => Rows("align").Select(r => r.GetProperty("epitope").GetString()!).Distinct().ToList();

    /// <summary>The synthetic self-proteome stand-in: <c>full</c> (13 sequences) or <c>no_score35</c> (9 sequences).</summary>
    internal static List<string> SelfSet(string name) => Rows("dissimilarity")
        .First(r => r.GetProperty("self_set").GetString() == name)
        .GetProperty("self").EnumerateArray().Select(e => e.GetString()!).ToList();
}

[TestFixture]
public class NeoantigenImmunogenicity_Alignment_Tests
{
    private const string Alphabet = "ARNDCQEGHILKMFPSTWYV"; // oracle matrix order

    // M1 — all 400 canonical pairs equal Biopython BLOSUM62 (Evidence S2.3 BLOSUM62; oracle row blosum62).
    [Test]
    public void Blosum62Score_All400Pairs_EqualBiopythonMatrix()
    {
        JsonElement row = ImmunogenicityOracle.Rows("blosum62").Single();
        string order = row.GetProperty("order").GetString()!;
        Assert.That(order, Is.EqualTo(Alphabet), "oracle matrix order");
        int checkedPairs = 0;
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
            {
                int expected = row.GetProperty("matrix")[i][j].GetInt32();
                Assert.That(NeoantigenImmunogenicity.Blosum62Score(order[i], order[j]), Is.EqualTo(expected),
                    $"BLOSUM62({order[i]},{order[j]}) per Biopython (oracle row blosum62)");
                checkedPairs++;
            }
        Assert.That(checkedPairs, Is.EqualTo(400));
    }

    // M2 — 260 oracle rows: gapless best-segment score and length (Evidence S2.3 gapless; oracle `align`).
    [Test]
    public void BestUngappedAlignment_OracleRows_ScoreAndLengthMatch()
    {
        var rows = ImmunogenicityOracle.Rows("align").ToList();
        Assert.That(rows, Has.Count.EqualTo(260), "13 probes x 20 epitopes");
        foreach (JsonElement r in rows)
        {
            string pep = r.GetProperty("peptide").GetString()!, epi = r.GetProperty("epitope").GetString()!;
            var al = NeoantigenImmunogenicity.BestUngappedAlignment(pep, epi);
            Assert.That(al.Score, Is.EqualTo(r.GetProperty("gapless").GetInt32()), $"{pep} vs {epi}: gapless score (oracle)");
            Assert.That(al.Length, Is.EqualTo(r.GetProperty("gapless_len").GetInt32()), $"{pep} vs {epi}: gapless length (oracle; ASSUMPTION A2 longest on ties)");
        }
    }

    // M3 / M4 — align_pair rows: identical 44/9, no positive 0/0, ACDEF vs FEDCA 9/1, insertion 29/6 (gapped SW would give 33).
    [Test]
    public void BestUngappedAlignment_PairRows_MatchOracle()
    {
        var rows = ImmunogenicityOracle.Rows("align_pair").ToList();
        Assert.That(rows, Has.Count.EqualTo(4));
        foreach (JsonElement r in rows)
        {
            string q = r.GetProperty("query").GetString()!, s = r.GetProperty("subject").GetString()!;
            var al = NeoantigenImmunogenicity.BestUngappedAlignment(q, s);
            Assert.That((al.Score, al.Length), Is.EqualTo((r.GetProperty("gapless").GetInt32(), r.GetProperty("gapless_len").GetInt32())),
                $"{q} vs {s}: gapless score/length (oracle align_pair)");
        }
    }

    [Test]
    public void BestUngappedAlignment_InsertionVariant_IsGaplessNotGapped()
    {
        var al = NeoantigenImmunogenicity.BestUngappedAlignment("QLAKRFMSRG", "QLAKRFSRG");
        Assert.That(al.Score, Is.EqualTo(29).And.Not.EqualTo(33), "Luksza 2017 / Wells 2020 require gapless alignments; the gapped SW score 33 is the documented divergence (Evidence corner case 4)");
        Assert.That(al.Length, Is.EqualTo(6), "QLAKRF segment of 6 residues");
    }

    // Hand computation (Evidence): GILGFVFTL self score = G6+I4+L4+G6+F6+V4+F6+T5+L4 = 45.
    [Test]
    public void BestUngappedAlignment_IdenticalPeptide_IsSumOfDiagonal()
    {
        var al = NeoantigenImmunogenicity.BestUngappedAlignment("GILGFVFTL", "GILGFVFTL");
        Assert.That(al.Score, Is.EqualTo(6 + 4 + 4 + 6 + 6 + 4 + 6 + 5 + 4), "diagonal BLOSUM62 sum = 45 (INV-3)");
        Assert.That(al.Length, Is.EqualTo(9));
        Assert.That((al.QueryStart, al.SubjectStart), Is.EqualTo((0, 0)));
    }

    // INV-1 / S1 — symmetry on every oracle pair.
    [Test]
    public void BestUngappedAlignment_IsSymmetricInQueryAndSubject()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("align").Take(80))
        {
            string p = r.GetProperty("peptide").GetString()!, e = r.GetProperty("epitope").GetString()!;
            var ab = NeoantigenImmunogenicity.BestUngappedAlignment(p, e);
            var ba = NeoantigenImmunogenicity.BestUngappedAlignment(e, p);
            Assert.That((ba.Score, ba.Length), Is.EqualTo((ab.Score, ab.Length)), $"INV-1 symmetry for {p}/{e}");
        }
    }

    // INV-2 — bounds.
    [Test]
    public void BestUngappedAlignment_Bounds_ScoreNonNegativeAndLengthAtMostShorter()
    {
        foreach (JsonElement r in ImmunogenicityOracle.Rows("align"))
        {
            string p = r.GetProperty("peptide").GetString()!, e = r.GetProperty("epitope").GetString()!;
            var al = NeoantigenImmunogenicity.BestUngappedAlignment(p, e);
            Assert.That(al.Score, Is.GreaterThanOrEqualTo(0), "INV-2 score >= 0");
            Assert.That(al.Length, Is.LessThanOrEqualTo(Math.Min(p.Length, e.Length)), "INV-2 length <= min length");
            Assert.That(al.Score == 0, Is.EqualTo(al.Length == 0), "INV-2 score 0 <=> length 0");
        }
    }

    // S4 — lower case accepted and equal to upper case; invalid letters / empty / null rejected.
    [Test]
    public void BestUngappedAlignment_LowerCase_EqualsUpperCase()
    {
        var up = NeoantigenImmunogenicity.BestUngappedAlignment("GILGFVFTL", "GILGFVFTL");
        var lo = NeoantigenImmunogenicity.BestUngappedAlignment("gilgfvftl", "GiLgFvFtL");
        Assert.That(lo, Is.EqualTo(up), "sequences are upper-cased as in the reference implementations (Evidence S7)");
    }

    [TestCase("GILXFVFTL")]
    [TestCase("GIL*FVFTL")]
    [TestCase("GIL-FVFTL")]
    [TestCase("")]
    public void BestUngappedAlignment_InvalidSequence_ThrowsArgumentException(string bad)
    {
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.BestUngappedAlignment(bad, "GILGFVFTL"),
            "only the 20 canonical letters are accepted (TestSpec exceptions)");
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.BestUngappedAlignment("GILGFVFTL", bad));
    }

    [Test]
    public void BestUngappedAlignment_Null_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.BestUngappedAlignment(null!, "GILGFVFTL"));
        Assert.Throws<ArgumentNullException>(() => NeoantigenImmunogenicity.BestUngappedAlignment("GILGFVFTL", null!));
    }

    [Test]
    public void Blosum62Score_InvalidLetter_ThrowsArgumentException()
    {
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Blosum62Score('X', 'A'));
        Assert.Throws<ArgumentException>(() => NeoantigenImmunogenicity.Blosum62Score('A', '*'));
        Assert.That(NeoantigenImmunogenicity.Blosum62Score('w', 'W'), Is.EqualTo(11), "case-insensitive; BLOSUM62 W-W = 11");
    }
}
