using System.IO.Compression;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// AMRFinderPlus <c>--organism</c> (META-RESIST-001, B17 WP23): point mutations of proteins and nucleotides, susceptible
/// proteins, suppression of the proteins common to the taxonomy group, <c>--mutation_all</c>, <c>--report_common</c>. Expected
/// reports are the output of the unmodified <c>amrfinder -O Escherichia --plus</c> 4.2.22 / BLAST+ 2.17.0 / HMMER 3.4 on the
/// fixture (database 2026-10-29.1; records of Escherichia only): tools/review/oracles/B17/amrfinder_organism_fixture.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_AmrOrganism_Tests
{
    private static MetagenomicsAnalyzer.AmrFinderDatabase _database = null!;
    private static MetagenomicsAnalyzer.AmrOrganismData _organisms = null!;

    [OneTimeSetUp]
    public void LoadDatabase()
    {
        _organisms = MetagenomicsAnalyzer.AmrOrganismData.Parse(Text("taxgroup.tsv"), Text("AMRProt-mutation.tsv"), Text("AMRProt-susceptible.tsv"),
            Text("AMRProt-suppress.tsv"), Text("AMRProt-susceptible.fa"),
            new Dictionary<string, (string, string)> { ["Escherichia"] = (Text("AMR_DNA-Escherichia.fa"), Text("AMR_DNA-Escherichia.tsv")) },
            Text("stx.prot"));
        using var reader = new StreamReader(new GZipStream(Open("AMR.LIB.gz"), CompressionMode.Decompress));
        _database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("fam.tsv"), Text("AMRProt.fa"), reader.ReadToEnd(), _organisms);
    }

    private static Stream Open(string name)
        => typeof(MetagenomicsAnalyzer_AmrOrganism_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.AmrFinderOrganism.{name}")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}.");

    private static string Text(string name)
    {
        using var reader = new StreamReader(Open(name));
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static List<(string Id, string Sequence)> Fasta(string name)
    {
        var lines = Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        var records = new List<(string, string)>();
        for (int i = 0; i + 1 < lines.Length; i += 2)
            records.Add((lines[i][1..], lines[i + 1]));
        return records;
    }

    private static MetagenomicsAnalyzer.AmrFinderOptions Options(bool reportCommon = false, bool mutationAll = false)
        => new() { Plus = true, Organism = "Escherichia", ReportCommon = reportCommon, MutationAll = mutationAll };

    private static string Tsv(IReadOnlyList<MetagenomicsAnalyzer.AmrFinderHit> hits, bool withContigs)
        => MetagenomicsAnalyzer.ToAmrFinderTsv(hits, withContigs, printNode: true);

    // expected line: amrfinder --list_organisms 4.2.22 on these tables (amrfinder_gff_oracle.py organisms)
    [Test]
    public void ToOrganismList_UnionOfThreeTables_SortedOrdinally()
    {
        var data = MetagenomicsAnalyzer.AmrOrganismData.Parse("#taxgroup\tgpipe_taxgroup\tn\nSalmonella\t-\t0\nescherichia\t-\t0\n",
            "#taxgroup\ta\tb\tc\td\te\tf\tg\nZymomonas\tA\t1\ts\ts\tC\tS\tN\nSalmonella\tA\t1\ts\ts\tC\tS\tN\n",
            "#taxgroup\ta\tb\tc\td\te\tf\nAcinetobacter_baumannii\tg\tA\t0\tC\tS\tN\n", null, null);

        Assert.That(data.ToOrganismList(),
            Is.EqualTo("Available --organism options: Acinetobacter_baumannii, Salmonella, Zymomonas, escherichia"));
    }

    [Test]
    public void FindAmrReport_ProteinPointMutations_EqualAmrFinderReport()
    {
        var report = MetagenomicsAnalyzer.FindAmrReport(_database, Fasta("prot.fa"), null, null, Options(mutationAll: true));

        Assert.That(Tsv(report.Hits, false), Is.EqualTo(Text("expected_prot.tsv")));
        Assert.That(Tsv(report.AllMutations, false), Is.EqualTo(Text("expected_all_prot.tsv")));
    }

    [Test]
    public void FindAmrReport_Contigs_PointMutationsOfProteinsAndNucleotides_EqualAmrFinderReport()
    {
        var report = MetagenomicsAnalyzer.FindAmrReport(_database, null, Fasta("dna.fa"), null, Options(mutationAll: true));

        Assert.That(Tsv(report.Hits, true), Is.EqualTo(Text("expected_dna.tsv")));
        Assert.That(Tsv(report.AllMutations, true), Is.EqualTo(Text("expected_all_dna.tsv")));
    }

    [Test]
    public void FindAmrReport_ReportCommon_ReportsTheSuppressedProtein()
    {
        var report = MetagenomicsAnalyzer.FindAmrReport(_database, Fasta("prot.fa"), null, null, Options(reportCommon: true));
        var withoutCommon = MetagenomicsAnalyzer.FindAmrReport(_database, Fasta("prot.fa"), null, null, Options());

        Assert.That(Tsv(report.Hits, false), Is.EqualTo(Text("expected_prot_report_common.tsv")));
        Assert.That(report.Hits.Any(h => h.ProteinId == "p07_arsB_suppressed"), Is.True);
        Assert.That(withoutCommon.Hits.Any(h => h.ProteinId == "p07_arsB_suppressed"), Is.False);
        Assert.That(withoutCommon.AllMutations, Is.Empty, "no --mutation_all, no table");
    }

    [Test]
    public void FindAmrReport_WithoutOrganism_ReportsNoPointMutation()
    {
        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, Fasta("prot.fa"), options: new() { Plus = true });

        Assert.That(hits.Select(h => h.ProteinId), Is.EqualTo(new[] { "p07_arsB_suppressed", "p09_bleO" }));
    }

    [Test]
    public void AmrOrganismData_Organisms_AreTheTaxonomyGroupsOfTheTables()
    {
        Assert.That(_organisms.Organisms, Is.EqualTo(new[] { "Escherichia" }));
        Assert.That(_organisms.Mutations, Has.Count.EqualTo(Text("AMRProt-mutation.tsv").Split('\n', StringSplitOptions.RemoveEmptyEntries).Length - 1));
        Assert.That(_organisms.Nucleotides["Escherichia"].Sequences, Has.Count.EqualTo(2));
        Assert.That(_organisms.StxProteins, Has.Count.EqualTo(160));
    }

    [Test]
    public void FindStxTyperHits_EqualsStxTyperReport()
    {
        // stxtyper -n dna.fa --amrfinder --print_node: the rows below its header; the report of amrfinder adds the rows to its own
        var hits = MetagenomicsAnalyzer.FindStxTyperHits(Fasta("dna.fa"), Text("stx.prot"));

        string[] expected = Text("expected_stxtyper.tsv").Split('\n').Skip(1).ToArray();
        string[] actual = Tsv(hits, true).Split('\n').Skip(1).ToArray();
        Assert.That(actual, Is.EqualTo(expected));
        Assert.That(hits.Select(h => h.Method), Is.EqualTo(new[] { "COMPLETE", "FRAMESHIFT" }));
        Assert.That(hits.Select(h => h.ElementSymbol), Is.EqualTo(new[] { "stx2a_operon", "stx2_operon" }));
    }

    [Test]
    public void FindAmrReport_EscherichiaWithPlus_NeedsTheStxTyperReferences()
    {
        var withoutStx = MetagenomicsAnalyzer.AmrOrganismData.Parse(Text("taxgroup.tsv"), Text("AMRProt-mutation.tsv"),
            Text("AMRProt-susceptible.tsv"), Text("AMRProt-suppress.tsv"), Text("AMRProt-susceptible.fa"),
            new Dictionary<string, (string, string)> { ["Escherichia"] = (Text("AMR_DNA-Escherichia.fa"), Text("AMR_DNA-Escherichia.tsv")) });
        using var reader = new StreamReader(new GZipStream(Open("AMR.LIB.gz"), CompressionMode.Decompress));
        var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("fam.tsv"), Text("AMRProt.fa"), reader.ReadToEnd(), withoutStx);

        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindAmrReport(database, null, Fasta("dna.fa"), null, Options()));
        var core = MetagenomicsAnalyzer.FindAmrReport(database, null, Fasta("dna.fa"), null, new() { Organism = "Escherichia" });
        Assert.That(core.Hits.Any(h => h.ElementSymbol == "gyrB_D426N"), Is.True, "without Plus StxTyper does not run");
    }

    [Test]
    public void FindStxTyperHits_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindStxTyperHits(null!, Text("stx.prot")));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.FindStxTyperHits(Fasta("dna.fa"), null!));
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindStxTyperHits(Fasta("dna.fa"), string.Empty));
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindStxTyperHits(Fasta("dna.fa"), ">p1\nMAAA*\n"));
    }

    [Test]
    public void FindAmrReport_InvalidOrganismOptions_Throw()
    {
        var proteins = Fasta("prot.fa");

        var unknown = Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindAmrReport(_database, proteins, null, null,
            new() { Organism = "Nonexistent_organism" }));
        Assert.That(unknown!.Message, Does.Contain("Possible organisms").And.Contain("Escherichia"));
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindAmrReport(_database, proteins, null, null, new() { ReportCommon = true }));
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.FindAmrReport(_database, proteins, null, null,
            new() { Organism = "Escherichia", ReportCommon = true }));
    }

    [Test]
    public void FindAmrReport_MutationAllWithoutOrganism_ScreensNoPointMutation()
    {
        // amrfinder.cpp: "--mutation_all option used without -O/--organism option. No point mutations will be screened"
        var report = MetagenomicsAnalyzer.FindAmrReport(_database, Fasta("prot.fa"), null, null, new() { Plus = true, MutationAll = true });

        Assert.That(report.AllMutations, Is.Empty);
        Assert.That(report.Hits.Select(h => h.ProteinId), Is.EqualTo(new[] { "p07_arsB_suppressed", "p09_bleO" }));
    }
}
