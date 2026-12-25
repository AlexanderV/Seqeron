using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// CARD RGI protein variant, protein overexpression, rRNA gene variant models and <c>--include_nudge</c>
/// (META-RESIST-001). Expected values are the output of arpcard/rgi 6.0.8's own model classes with BLAST+ 2.12.0 on
/// these sequences (tools/review/oracles/B17/rgi_models_oracle.py).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_RgiModels_Tests
{
    private const string Reference = "YKNTARICGENSIPVEWIAHQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY";
    private const string WithH20I = "YKNTARICGENSIPVEWIAIQKGPGDFYYRFFAAHHGGLMHVHGHPLANQGFKDMLYWAY";
    private const string ThreeSubstitutions = "YKNTCRICGENSIPVEWIAHQKGPGDFYYSFFAAHHGGLMHVHGHPLANRGFKDMLYWAY";

    private const string Rrna =
        "GAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTGGGCATGGGTG";

    private static readonly (string, string)[] Proteins =
        [("ref", Reference), ("mut", WithH20I), ("five", ThreeSubstitutions)];

    private static readonly RgiModel[] ProteinModels =
    [
        new(RgiModelType.ProteinVariant, "1", Reference, "v", "c", 100) { Snps = ["H20I", "M40N"] },
        new(RgiModelType.ProteinOverexpression, "2", Reference, "o", "c", 100) { Snps = ["H20I", "M40N"] },
        new(RgiModelType.ProteinHomolog, "3", Reference, "h", "c", 500),
    ];

    private static string[] Summary(IEnumerable<RgiModelHit> hits) => hits
        .Select(h => $"{h.QueryId} {h.ModelId} {h.Category}{(h.Nudged ? " nudged" : "")} "
            + (h.Mutation is null ? "-" : $"{h.Mutation.Original}{h.Mutation.ReferencePosition}{h.Mutation.Change}"))
        .ToArray();

    [Test]
    public void ProteinModels_DefaultRun_MatchesRgi()
    {
        var hits = FindResistanceGenesByProteinModels(Proteins, ProteinModels).ToList();

        // RGI: the variant model needs the SNP; the overexpression model is never Perfect (6.0.8 compares against "").
        Assert.That(Summary(hits), Is.EqualTo(new[]
        {
            "ref 3 Perfect -", "ref 2 Strict -",
            "mut 1 Strict H20I", "mut 2 Strict H20I",
            "five 2 Strict -",
        }));
        Assert.Multiple(() =>
        {
            Assert.That(hits[0].BitScore, Is.EqualTo(129.413).Within(1e-3));
            Assert.That(hits[2].BitScore, Is.EqualTo(126.331).Within(1e-3));
            Assert.That(hits[2].EValue, Is.EqualTo(2.09081e-45).Within(1e-49));
            Assert.That(hits[2].Mutation!.QueryPosition, Is.EqualTo(20));
            Assert.That(hits[2].Mutation!.QueryChange, Is.EqualTo("I"));
            Assert.That(hits[3].Mutation!.QueryPosition, Is.Null);
        });
    }

    [Test]
    public void ProteinModels_IncludeLooseAndNudge_MatchRgi()
    {
        Assert.That(Summary(FindResistanceGenesByProteinModels(Proteins, ProteinModels, includeLoose: true))
            .Where(s => s.Contains(" 3 ")), Is.EqualTo(new[] { "ref 3 Perfect -", "mut 3 Loose -", "five 3 Loose -" }));

        // --include_nudge without --include_loose: hits at >= 95 % identity become Strict.
        Assert.That(Summary(FindResistanceGenesByProteinModels(Proteins, ProteinModels, includeNudge: true))
            .Where(s => s.Contains(" 3 ")), Is.EqualTo(new[]
            {
                "ref 3 Perfect -", "mut 3 Strict nudged -", "five 3 Strict nudged -",
            }));
    }

    [Test]
    public void ProteinVariant_SnpAtFirstAlignedResidue_IsNotReported()
    {
        // VariantModel.py requires sbjct_start < position: a SNP on the first aligned reference residue is ignored.
        var models = new[] { new RgiModel(RgiModelType.ProteinVariant, "1", Reference, "v", "c", 1) { Snps = ["M1Y", "K2Var"] } };

        Assert.That(FindResistanceGenesByProteinModels([("q", Reference)], models), Is.Empty);
        Assert.That(Summary(FindResistanceGenesByProteinModels([("q", "Y" + "R" + Reference[2..])], models)),
            Is.EqualTo(new[] { "q 1 Strict K2R" }));
    }

    [Test]
    public void RrnaModels_BothStrands_MatchRgi()
    {
        string mutated = Rrna[..59] + "T" + Rrna[60..];
        string forward = "ACGTTGCAAC" + mutated + "TTGACGGATC";
        string reverse = Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(forward);
        var models = new[] { new RgiModel(RgiModelType.RrnaGeneVariant, "4", Rrna, "r", "c", 150) { Snps = ["G60T"] } };

        var hits = FindResistanceGenesByRrnaModels([("fwd", forward), ("rev", reverse), ("wt", Rrna)], models)
            .OrderBy(h => h.QueryId, StringComparer.Ordinal).ToList();

        Assert.That(Summary(hits), Is.EqualTo(new[] { "fwd 4 Strict G60T", "rev 4 Strict G60T" }));
        Assert.Multiple(() =>
        {
            foreach (var hit in hits)
            {
                Assert.That(hit.BitScore, Is.EqualTo(217.178).Within(1e-3));
                Assert.That((hit.QueryStart, hit.QueryEnd, hit.SubjectStart), Is.EqualTo((11, 130, 1)));
                Assert.That((hit.Mutation!.QueryPosition, hit.Mutation.QueryChange), Is.EqualTo(((int?)60, "T")));
            }

            Assert.That(hits[1].IsReverseStrand, Is.True);
        });
    }

    [Test]
    public void Models_AreValidated()
    {
        var rrna = new RgiModel(RgiModelType.RrnaGeneVariant, "4", Rrna, "r", "c", 150) { Snps = ["G60T"] };
        var bad = new RgiModel(RgiModelType.ProteinVariant, "1", Reference, "v", "c", 1) { Snps = ["SL"] };

        Assert.Multiple(() =>
        {
            Assert.That(() => FindResistanceGenesByProteinModels(Proteins, [rrna]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => FindResistanceGenesByRrnaModels([], ProteinModels), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => FindResistanceGenesByProteinModels(Proteins, [bad]), NUnit.Framework.Throws.ArgumentException);
            // A variant model without SNPs is not in RGI's database.
            Assert.That(FindResistanceGenesByProteinModels(Proteins, [bad with { Snps = [] }]), Is.Empty);
        });
    }
}
