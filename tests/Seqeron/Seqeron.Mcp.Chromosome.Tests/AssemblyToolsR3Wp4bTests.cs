using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;
using SourceGa = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>R3-WP4b (A20-19): <c>format_delta</c>, <c>find_orf_segments</c>, <c>align_protein_to_window</c>, <c>classify_profile_domain_rows</c>, <c>genomescope_mixture_coefficients</c>.</summary>
[TestFixture]
public class AssemblyToolsR3Wp4bTests
{
    [Test]
    public void FormatDelta_WritesTheMummerDeltaLayout()
    {
        // MUMmer delta file: "ref query" / "NUCMER" / ">ref qry lenR lenQ" / "sR eR sQ eQ errors simErrors nonAlphas" / deltas / 0
        var a = new SourceGa.NucmerAlignment("r1", "q1", 1000, 900, 11, 110, 1, 100, 2, 2, 0, new[] { 5, -3 });
        var text = ChromosomeTools.FormatDelta(new[] { a }, "ref.fa", "qry.fa").Delta;
        Assert.That(text, Is.EqualTo("ref.fa qry.fa\nNUCMER\n>r1 q1 1000 900\n11 110 1 100 2 2 0\n5\n-3\n0\n"));
    }

    [Test]
    public void FormatDelta_NullThrows() =>
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatDelta(null!));

    [Test]
    public void FindOrfSegments_SplitsAtStops_WithOneBasedForwardCoordinates()
    {
        // ATG AAA TAA GGG CCC TGA: frame +1 = M K * G P *; segments MK (1-6) and GP (10-15)
        var r = ChromosomeTools.FindOrfSegments([new("c", "ATGAAATAAGGGCCCTGA")], minLength: 2);
        var plus1 = r.Items.Where(o => o.Frame == 1).OrderBy(o => o.Start).ToList();
        Assert.That(plus1.Select(o => (o.Start, o.End, o.Strand, o.Protein, o.TargetName)),
            Is.EqualTo(new[] { (1, 6, "+", "MK", "|c:1-6|+"), (10, 15, "+", "GP", "|c:10-15|+") }));
    }

    [Test]
    public void FindOrfSegments_GeneticCode_ChangesTheStops()
    {
        // TGA is a stop in table 1 and Trp in table 4 (Mycoplasma)
        var std = ChromosomeTools.FindOrfSegments([new("c", "ATGTGAAAA")], 1, 1).Items.Where(o => o.Frame == 1).Select(o => o.Protein).ToList();
        var myc = ChromosomeTools.FindOrfSegments([new("c", "ATGTGAAAA")], 1, 4).Items.Where(o => o.Frame == 1).Select(o => o.Protein).ToList();
        Assert.That(std, Is.EqualTo(new[] { "M", "K" }));
        Assert.That(myc, Is.EqualTo(new[] { "MWK" }));
    }

    [Test]
    public void FindOrfSegments_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindOrfSegments(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindOrfSegments([new("c", "ATG")], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindOrfSegments([new("c", "ATG")], 1, 999));
    }

    [Test]
    public void AlignProteinToWindow_ExactGene_AlignsAllResidues()
    {
        // protein MKVLA back-translated ATG AAA GTT CTG GCT: five identities, no intron, score = sum of BLOSUM62 diagonal (5 + 5 + 4 + 4 + 4 = 22)
        var r = ChromosomeTools.AlignProteinToWindow("MKVLA", "ATGAAAGTTCTGGCT");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That((r.NucStart, r.NucEnd, r.ResidueStart, r.ResidueEnd, r.Identities, r.Frameshifts), Is.EqualTo((0, 14, 0, 4, 5, 0)));
            Assert.That(r.Score, Is.EqualTo(22));
            Assert.That(r.Exons, Has.Count.EqualTo(1));
            Assert.That(r.Introns, Is.Empty);
        });
    }

    [Test]
    public void AlignProteinToWindow_NoPositiveAlignment_ReportsNotAligned()
    {
        Assert.That(ChromosomeTools.AlignProteinToWindow("WWWW", "AAAAAAAAAAAA").Aligned, Is.False);
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AlignProteinToWindow(null!, "ATG"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AlignProteinToWindow("M", null!));
    }

    private static ProfileDomainRowsInput Profile(string id, params HmmerDomainRowInput[] rows) => new(id, 15, 48, 4, rows);

    [Test]
    public void ClassifyProfileDomainRows_BuscoRules_SingleFragmentedMissing()
    {
        // BUSCO hmmer.py: matched HMM length >= mean - 2 sigma (40) with score >= cut-off = complete; shorter = fragment; no row = missing
        var r = ChromosomeTools.ClassifyProfileDomainRows(new[]
        {
            Profile("P1", new HmmerDomainRowInput("|c:1-300|+", 100, 50, 60, 1, 48, 1, 100)),
            Profile("P2", new HmmerDomainRowInput("|c:400-700|+", 100, 50, 60, 1, 10, 1, 30)),
            Profile("P3"),
        });
        Assert.That(r.Calls.Select(c => (c.ProfileId, c.Class)), Is.EqualTo(new[] { ("P1", "Single"), ("P2", "Fragmented"), ("P3", "Missing") }));
        Assert.That((r.Summary.TotalGenes, r.Summary.CompleteSingleCopy, r.Summary.Fragmented, r.Summary.Missing), Is.EqualTo((3, 1, 1, 1)));
        Assert.That(r.Calls[0].GeneIds, Is.EqualTo(new[] { "c:1-300" }));
        Assert.That(r.Calls[2].BestScore, Is.Null);
    }

    [Test]
    public void ClassifyProfileDomainRows_Release_SelectsTheRowHandlingOfBusco5Or6()
    {
        // mean 48, sigma 4: a single row hmm 1-40 is size 40 in BUSCO 6.1.0 (zeta 2.0, complete) and 39 in BUSCO 5.5.0 (hmm_to - hmm_from; zeta 2.25, fragment)
        var rows = new[] { Profile("P1", new HmmerDomainRowInput("g", 100, 50, 60, 1, 40, 1, 100)) };
        Assert.That(ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: true).Calls[0].Class, Is.EqualTo("Single"));
        Assert.That(ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: true, release: "busco6").Calls[0].Class, Is.EqualTo("Single"));
        Assert.That(ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: true, release: "busco5").Calls[0].Class, Is.EqualTo("Fragmented"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: true, release: "busco4"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: false, release: "busco5"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ClassifyProfileDomainRows(rows, proteinsMode: true, datasetVersion: "odb12", release: "busco5"));
    }

    [Test]
    public void ClassifyProfileDomainRows_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ClassifyProfileDomainRows(null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ClassifyProfileDomainRows(new[] { Profile("P1"), Profile("P1") }));
    }

    [Test]
    public void GenomeScopeMixtureCoefficients_Haploid_IsTheClosedForm()
    {
        // GenomeScope 2.0 predict1: alpha_1 = (1 - d) * (1 - r1)^k ... for ploidy 1 / topology 0 (no rates) the k-mer mass is p(1 + d) = 1 + d
        var r = ChromosomeTools.GenomeScopeMixtureCoefficients(1, 0, [], 21, 0.2);
        Assert.That(r.IsZeroModel, Is.False);
        double mass = r.Coefficients.Select((a, j) => (j + 1) * a).Sum();
        Assert.That(mass, Is.EqualTo(1.2).Within(1e-12));
        var unique = ChromosomeTools.GenomeScopeMixtureCoefficients(1, 0, [], 21, 0.2, uniquePart: true);
        Assert.That(unique.Coefficients.Select((a, j) => (j + 1) * a).Sum(), Is.EqualTo(0.8).Within(1e-12));
    }

    [Test]
    public void GenomeScopeMixtureCoefficients_Diploid_ConservesMass_AndRejectsBadArguments()
    {
        var r = ChromosomeTools.GenomeScopeMixtureCoefficients(2, 0, [0.01], 21, 0.1);
        Assert.That(r.Coefficients.Select((a, j) => (j + 1) * a).Sum(), Is.EqualTo(2 * 1.1).Within(1e-12));
        Assert.That(ChromosomeTools.GenomeScopeMixtureCoefficients(2, 0, [0.01], 21, 1.5).IsZeroModel, Is.True);
        Assert.Throws<ArgumentException>(() => ChromosomeTools.GenomeScopeMixtureCoefficients(2, 0, null!, 21, 0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.GenomeScopeMixtureCoefficients(7, 0, [], 21, 0.1));
    }
}

/// <summary><c>format_agp</c> (A20-15c): delegates to GenomeAssemblyAnalyzer.FormatAgp over analyze_scaffolds.</summary>
[TestFixture]
public class FormatAgpToolTests
{
    [Test]
    public void FormatAgp_WritesWAndNLines_WithTheCallersGapColumns()
    {
        var r = ChromosomeTools.FormatAgp([new("s1", "ACGTACGTAC" + new string('N', 12) + "ACGTAC")], "scaffold", true, "paired-ends");
        Assert.That(r.Agp, Is.EqualTo(
            "##agp-version\t2.1\n" +
            "s1\t1\t10\t1\tW\ts1_contig1\t1\t10\t+\n" +
            "s1\t11\t22\t2\tN\t12\tscaffold\tyes\tpaired-ends\n" +
            "s1\t23\t28\t3\tW\ts1_contig2\t1\t6\t+\n"));
        Assert.That(r.Objects, Is.EqualTo(1));
    }

    [Test]
    public void FormatAgp_HundredNIsAnUGap_AndTheVersionPragmaIsOptional()
    {
        var r = ChromosomeTools.FormatAgp([new("s1", "ACGTAC" + new string('N', 100) + "ACGTAC")], "contig", false, "na", includeVersionPragma: false);
        Assert.That(r.Agp, Does.Contain("\tU\t100\tcontig\tno\tna\n").And.Not.Contain("##agp-version"));
    }

    [Test]
    public void FormatAgp_InvalidArguments_Throw()
    {
        var s = new List<NamedSequence> { new("s1", "ACGTACGTACNNNNNNNNNNACGT") };
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatAgp(null!, "scaffold", true, "paired-ends"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatAgp(s, null!, true, "paired-ends"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatAgp(s, "scaffold", true, null!));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatAgp(s, "scaffold", true, "paired-ends", 0));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FormatAgp(s, "contig", true, "paired-ends"));
    }
}
