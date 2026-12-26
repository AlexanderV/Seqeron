// META-RESIST-001 — Antibiotic resistance gene detection.
// Evidence: docs/Evidence/META-RESIST-001-Evidence.md
// TestSpec: tests/TestSpecs/META-RESIST-001.md
// Expected values: cgecore 2.0.1 Blaster (ResFinder) with BLAST+ 2.12.0 blastn, and blastp + the arpcard/rgi
// HomologModel rules — tools/review/oracles/B17/resistance_oracle.py fixed.

using Seqeron.Genomics.Metagenomics;
using Category = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.RgiCategory;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

[TestFixture]
public class MetagenomicsAnalyzer_FindAntibioticResistanceGenes_Tests
{
    private const string GeneA =
        "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";
    private const string GeneB =
        "TGGCATTTTTATTACACTCAGAAACAGAACTCGGGTAATTTTGACAGGTCACGCAGAGGCGCGCCCTCCTGAAGTGCGTGGACACTCGCTATGAATCTCT";
    private const string GeneAAllele =
        "GCTAACGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";
    private const string TwoLoci =
        "GATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCAGCTAAAGACACTTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAATGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGACTTTACTTGCTGTGTCCACCCCATCGGACTCACCCTAAGTAACCGAATAATGCGTTCGCAGAGATTCATAGCGAGTGTCCACGCACTTCAGGAGGGCGCGCCTCTGCGTGACCTGTCAAAATTACCCGAGTTCTGTTTCTGAGTGTAATAAAAATGCCATCTATTGACTACGACGCGCTCATTC";
    private const string Indel =
        "GATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCAGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACCCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCT";
    private const string Edge70 =
        "CCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATG";
    private const string Edge50 =
        "CCTTGTCGGAGAGTTATGGAACAAGGACGCTGTCTGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCG";
    private const string SplitOneContig =
        "GATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCAGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGAGACTAGAAGACAGATAGTGCACACGACCGGCGTCGGAGAAACTCTATTTGCCGCCTGACAAGTCAATGCGATCCGTAGGGGCAGCGCAGTATGCCAAGACTATAGGCACTGTCGCATCACAAACGATTAACTGATAAATGAGCCCTTTATGACACGGGCATATGACTGGTTTACGATAGTATGTCCAACGGCGAGCTTTACATTTGCTGTGAGAGGTACAGGGATTAGTGAGAAGCCGTGCGTATCAATTCGTACCTTGGGGGTCGTTACCACTCTGTTCCCACGAGCGGCATTTCTGGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTCACCCTAAGTAACCGAATAATGCGTTCGC";
    private const string ExactContig =
        "GATTTACCCACTCTGCCAAACTCCAGCGCGGTCAGTTCCAGCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGTGATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGACTCACCCTAAGTAACCGAATAATGCGTTCGC";
    private const string Protein =
        "PWPPTYEQTSVQDPICNWRVMPVQVATNRREGVAPLPYETGISANPHFWNHLGTIANYDMDIMNAAEERSMMFNYEHLNI";
    private const string ProteinVariant =
        "PWPPTAEQTSVQDPIANWRVMPVQVGTNRREGVAPAPYETGISANAHFWNHLGTIGNYDMDIMNAGEERSMMFNYAHLNI";

    private static readonly (string, string, string, string)[] Db =
    {
        ("a", GeneA, "geneA", "beta-lactam"),
        ("b", GeneB, "geneB", "aminoglycoside"),
    };

    private static List<MetagenomicsAnalyzer.ResistanceHit> Find(
        string contig, double identity = 0.90, double coverage = 0.60)
        => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(new[] { ("c", contig) }, Db, identity, coverage).ToList();

    private static void AssertHit(
        MetagenomicsAnalyzer.ResistanceHit hit, string gene, int queryStart, int queryEnd,
        double identity, double coverage, int referenceStart, int referenceEnd)
    {
        Assert.Multiple(() =>
        {
            Assert.That(hit.ResistanceGene, Is.EqualTo(gene));
            Assert.That((hit.QueryStart, hit.QueryEnd), Is.EqualTo((queryStart, queryEnd)));
            Assert.That(hit.PercentIdentity, Is.EqualTo(identity).Within(1e-12));
            Assert.That(hit.Coverage, Is.EqualTo(coverage).Within(1e-12));
            Assert.That((hit.ReferenceStart, hit.ReferenceEnd), Is.EqualTo((referenceStart, referenceEnd)));
        });
    }

    [Test]
    public void FindAntibioticResistanceGenes_TwoGenesOneReverseStrand_BothReported()
    {
        var hits = Find(TwoLoci);

        Assert.That(hits, Has.Count.EqualTo(2), "ResFinder reports one best gene per locus, not per contig.");
        AssertHit(hits[0], "geneA", 41, 160, 0.975, 1.0, 1, 120);
        AssertHit(hits[1], "geneB", 191, 290, 1.0, 1.0, 1, 100);
        Assert.That((hits[0].IsReverseStrand, hits[1].IsReverseStrand), Is.EqualTo((false, true)));
        Assert.That(hits[1].AntibioticClass, Is.EqualTo("aminoglycoside"));
        Assert.That(hits[1].ReferenceId, Is.EqualTo("b"));
    }

    [Test]
    public void FindAntibioticResistanceGenes_Deletion_IsAlignedWithGaps()
    {
        var hit = Find(Indel).Single();

        AssertHit(hit, "geneA", 41, 157, 0.975, 0.975, 1, 120);
        Assert.That((hit.AlignmentLength, hit.Gaps), Is.EqualTo((120, 3)));
    }

    [Test]
    public void FindAntibioticResistanceGenes_ContigEdge_CoverageThresholdApplies()
    {
        AssertHit(Find(Edge70).Single(), "geneA", 36, 119, 1.0, 0.7, 1, 84);
        Assert.That(Find(Edge50), Is.Empty, "Coverage 0.5 is below 0.6.");
        AssertHit(Find(Edge50, coverage: 0.5).Single(), "geneA", 36, 95, 1.0, 0.5, 1, 60);
    }

    [Test]
    public void FindAntibioticResistanceGenes_SplitGene_CoverageIsCombined()
    {
        // Neither piece covers 90 % of the gene; together they cover all of it (blaster.py calculate_new_length).
        var hits = Find(SplitOneContig, coverage: 0.9);

        Assert.That(hits, Has.Count.EqualTo(2));
        AssertHit(hits[0], "geneA", 41, 91, 1.0, 1.0, 1, 51);
        AssertHit(hits[1], "geneA", 391, 460, 1.0, 1.0, 51, 120);
        Assert.That(hits.All(h => h.IsSplit), Is.True);
    }

    [Test]
    public void FindAntibioticResistanceGenes_OverlappingAlleles_BestIdentityWins()
    {
        var db = new[] { ("v", GeneAAllele, "allele", "k"), ("x", GeneA, "exact", "k") };
        var hit = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(new[] { ("c", ExactContig) }, db).Single();

        AssertHit(hit, "exact", 41, 160, 1.0, 1.0, 1, 120);
    }

    [Test]
    public void FindAntibioticResistanceGenes_IdentityThresholdAndCase()
    {
        Assert.That(Find(TwoLoci, identity: 0.98).Select(h => h.ResistanceGene), Is.EqualTo(new[] { "geneB" }));
        Assert.That(Find(ExactContig.ToLowerInvariant()).Single().PercentIdentity, Is.EqualTo(1.0));
    }

    [Test]
    public void FindAntibioticResistanceGenes_ShorterThanWordSize_NeedsSmallerWord()
    {
        var db = new[] { ("s", "CGTACGTTGA", "short", "k") };
        var contig = new[] { ("c", "CCCGTACGTTGACC") };

        Assert.That(MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contig, db), Is.Empty,
            "megablast word size 28: blastn reports nothing for a 10-bp gene.");
        Assert.That(MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contig, db, wordSize: 8).Single().Coverage,
            Is.EqualTo(1.0));
    }

    [Test]
    public void FindAntibioticResistanceGenes_LongInsertion_ReportedAsBlastPieces()
    {
        // blastn X-drop: two HSPs (contig 21-80 / gene 1-60 and contig 381-440 / gene 61-120), which cgecore
        // combines into one split gene with coverage 1.
        var db = new[] { ("g", "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCC", "geneC", "k") };
        var contig = new[] { ("c", "GCGGTTAACGGGGATGGCAAGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTGTACATTTTTTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTACCCAGTTCGAGCGCATAGGGAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCGTGGAAAAAACGTGACTCG") };

        var hits = MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contig, db).ToList();

        Assert.That(hits, Has.Count.EqualTo(2));
        AssertHit(hits[0], "geneC", 21, 80, 1.0, 1.0, 1, 60);
        AssertHit(hits[1], "geneC", 381, 440, 1.0, 1.0, 61, 120);
        Assert.That(hits.All(h => h.IsSplit), Is.True);
    }

    [Test]
    public void FindAntibioticResistanceGenes_RepeatedSegmentHsps_ShareOneCgecoreEntry()
    {
        // blastn reports 31 HSPs of contig 41-70 against every 30-bp window of the gene. cgecore keys a hit by
        // contig, query interval, gene and score, so only the last (gene 31-60, coverage 0.5) remains: cgecore
        // 2.0.1 Blaster reports nothing at coverage 0.6 and that one hit at 0.5.
        var db = new[] { ("g", new string('A', 60), "polyA", "k") };
        var contig = new[] { ("c", new string('C', 40) + new string('A', 30)) };

        Assert.That(MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contig, db), Is.Empty);
        AssertHit(MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contig, db, coverageThreshold: 0.5).Single(),
            "polyA", 41, 70, 1.0, 0.5, 31, 60);
    }

    // B17 A2-1: ResFinder keeps one BLAST database per antibiotic class, so near-identical genes of two classes are
    // both reported; in one database only the better one is (cgecore 2.0.1 Blaster, resfinder_run_fixture.py).
    [Test]
    public void FindAntibioticResistanceGenes_NearIdenticalGenesOfTwoClasses_BothReported()
    {
        const string aminoglycoside = "CCTACTACTCTCACCCCTTGCAAGAAATGGTTCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAGTCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAACCACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAAAAAACTAGATTTCTGGATAG";
        const string quinolone = "CCTACTACTCTCACCCCTTGCAAGAAATGGATCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAATCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAAACACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAACAAACTAGATTTCTGGATAG";
        const string contig = "TGAGAGTTTGCCAGTGCACCAAGTCCCGGACGTCGCCGCTCCTACTACTCTCACCCCTTGCAAGAAATGGTTCAGCTTCAAACAATCGAGATATTAAGACACGGTGTTAACAATACAATAGTCAGCAAAATAGTGTAAACTCGCCTTGAACAACTCGACGGTTCTCAAAACCACCACCAATTATCGCCAAGGTCTTGGGGTAGTAAGCGCCGTAGCTGAAAAAACTAGATTTCTGGATAGTGATGAAATGCAGATGCGAACGCTGAGTGTATGTCGGTCA";
        List<MetagenomicsAnalyzer.ResistanceHit> Run(string secondClass) => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(
            new[] { ("c1", contig) },
            new[] { ("a", aminoglycoside, "aac(9)-T", "aminoglycoside"), ("q", quinolone, "qnrT", secondClass) }).ToList();

        var twoClasses = Run("quinolone");
        var oneClass = Run("aminoglycoside");

        Assert.That(twoClasses, Has.Count.EqualTo(2));
        AssertHit(twoClasses[0], "aac(9)-T", 41, 240, 1.0, 1.0, 1, 200);
        AssertHit(twoClasses[1], "qnrT", 41, 240, 0.98, 1.0, 1, 200);
        Assert.That(oneClass.Select(h => h.ResistanceGene), Is.EqualTo(new[] { "aac(9)-T" }));
    }

    [Test]
    public void FindAntibioticResistanceGenes_DefaultThresholds_MatchResFinderValues()
    {
        Assert.Multiple(() =>
        {
            Assert.That(MetagenomicsAnalyzer.DefaultResistanceIdentityThreshold, Is.EqualTo(0.90));
            Assert.That(MetagenomicsAnalyzer.DefaultResistanceCoverageThreshold, Is.EqualTo(0.60));
            Assert.That(MetagenomicsAnalyzer.DefaultResistanceWordSize, Is.EqualTo(28));
            Assert.That(MetagenomicsAnalyzer.DefaultResistanceAllowedOverlap, Is.EqualTo(30));
        });
    }

    [Test]
    public void FindAntibioticResistanceGenes_InvalidArguments_Throw()
    {
        var contigs = new[] { ("c", ExactContig) };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(null!, Db));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, null!));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, Db, identityThreshold: 1.5));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, Db, coverageThreshold: -0.1));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, Db, identityThreshold: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, Db, wordSize: 0));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.FindAntibioticResistanceGenes(contigs, Db, allowedOverlap: -1));
        });
    }

    [Test]
    public void FindAntibioticResistanceGenes_EmptyInputs_NoHits()
    {
        Assert.That(Find(string.Empty), Is.Empty);
        Assert.That(Find(new string('N', 200)), Is.Empty);
    }

    // Bit scores: blastp 2.12.0 with default settings (-comp_based_stats 2), which RGI runs
    // (tools/review/oracles/B17/resistance_oracle.py).
    [TestCase("", "Perfect", 170.244, 1.0, 1.0)]
    [TestCase("flanked", "Perfect", 171.4, 1.0, 1.0)]
    [TestCase("variant", "Strict", 154.451, 0.9, 1.0)]
    [TestCase("fragment", "Loose", 66.6254, 1.0, 0.375)]
    public void FindResistanceGenesByProteinHomology_RgiParadigm(
        string kind, string category, double bitScore, double identity, double coverage)
    {
        string query = kind switch
        {
            "flanked" => "MKV" + Protein + "LLT*",
            "variant" => ProteinVariant,
            "fragment" => Protein[..30],
            _ => Protein,
        };
        var models = new[] { new MetagenomicsAnalyzer.ResistanceModel("m", Protein, "tet", "tetracycline", 150) };

        var hit = MetagenomicsAnalyzer
            .FindResistanceGenesByProteinHomology(new[] { ("q", query) }, models, includeLoose: true)
            .Single();

        Assert.Multiple(() =>
        {
            Assert.That(hit.Category.ToString(), Is.EqualTo(category));
            Assert.That(hit.BitScore, Is.EqualTo(bitScore).Within(1e-3));
            Assert.That(hit.PercentIdentity, Is.EqualTo(identity).Within(1e-12));
            Assert.That(hit.Coverage, Is.EqualTo(coverage).Within(1e-12));
        });
    }

    // A1-4: RGI classifies every HSP of a model (HomologModel.py); blastp reports two HSPs of this query against
    // the one model: 154.836 bits (query 1-80) and 78.9518 bits (query 101-140 = model 1-40).
    [Test]
    public void FindResistanceGenesByProteinHomology_ReportsEveryHspOfAModel()
    {
        string query = ProteinVariant + "MKVLAAGITGSGHHHHHSAE" + ProteinVariant[..40];
        var models = new[] { new MetagenomicsAnalyzer.ResistanceModel("m", Protein, "tet", "tetracycline", 50) };

        var hits = MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(new[] { ("two", query) }, models).ToList();

        Assert.That(hits.Select(h => h.Category), Is.EqualTo(new[] { Category.Strict, Category.Strict }));
        Assert.Multiple(() =>
        {
            Assert.That(hits[0].BitScore, Is.EqualTo(154.836).Within(1e-3));
            Assert.That((hits[0].QueryStart, hits[0].QueryEnd, hits[0].SubjectStart, hits[0].SubjectEnd), Is.EqualTo((1, 80, 1, 80)));
            Assert.That(hits[1].BitScore, Is.EqualTo(78.9518).Within(1e-3));
            Assert.That((hits[1].QueryStart, hits[1].QueryEnd, hits[1].SubjectStart, hits[1].SubjectEnd), Is.EqualTo((101, 140, 1, 40)));
            Assert.That(hits[1].Coverage, Is.EqualTo(0.5));
        });
    }

    [Test]
    public void FindResistanceGenesByProteinHomology_LooseHiddenByDefault_BestCategoryOnly()
    {
        var strict = new MetagenomicsAnalyzer.ResistanceModel("s", ProteinVariant, "v", "k", 100);
        var perfect = new MetagenomicsAnalyzer.ResistanceModel("p", Protein, "p", "k", 100);

        Assert.That(MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(
            new[] { ("q", Protein[..30]) }, new[] { perfect }), Is.Empty);
        var best = MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(
            new[] { ("q", Protein) }, new[] { strict, perfect }).Single();
        Assert.That((best.ModelId, best.Category), Is.EqualTo(("p", Category.Perfect)));
    }

    [Test]
    public void FindResistanceGenesByProteinHomology_InvalidArguments_Throw()
    {
        var models = Array.Empty<MetagenomicsAnalyzer.ResistanceModel>();
        var proteins = Array.Empty<(string, string)>();
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(null!, models));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(proteins, null!));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => MetagenomicsAnalyzer.FindResistanceGenesByProteinHomology(proteins, models, maxEValue: 0));
    }
}
