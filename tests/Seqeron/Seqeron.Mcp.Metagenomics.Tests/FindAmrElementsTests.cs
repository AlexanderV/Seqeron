using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.FindAmrElements (AMRFinderPlus). Expected reports: amrfinder 4.2.22 on the fixture database
// (tools/review/oracles/B17/amrfinder_fixture.py); the files are those of the library tests.
[TestFixture]
public class FindAmrElementsTests
{
    private string _directory = string.Empty;

    [OneTimeSetUp]
    public void WriteDatabase()
    {
        _directory = Directory.CreateTempSubdirectory("amr").FullName;
        File.WriteAllText(Path.Combine(_directory, "fam.tsv"), Text("fam.tsv"));
        File.WriteAllText(Path.Combine(_directory, "AMRProt.fa"), Text("AMRProt.fa"));
        using var library = new GZipStream(Open("AMR.LIB.gz"), CompressionMode.Decompress);
        using var file = File.Create(Path.Combine(_directory, "AMR.LIB"));
        library.CopyTo(file);
    }

    [OneTimeTearDown]
    public void DeleteDatabase() => Directory.Delete(_directory, recursive: true);

    private static Stream Open(string name, string set = "AmrFinder")
        => typeof(FindAmrElementsTests).Assembly.GetManifestResourceStream($"{set}.{name}")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}.");

    private static string Text(string name, string set = "AmrFinder")
    {
        using var reader = new StreamReader(Open(name, set));
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static List<GeneInput> Fasta(string name, string set = "AmrFinder")
    {
        var lines = Text(name, set).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        return Enumerable.Range(0, lines.Length / 2).Select(i => new GeneInput(lines[2 * i][1..], lines[2 * i + 1])).ToList();
    }

    // the report without the --print_node column of the fixture
    private static string Expected(string name, string set = "AmrFinder")
        => string.Concat(Text(name, set).Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(l => l[..l.LastIndexOf('\t')] + "\n"));

    [Test]
    public void FindAmrElements_Schema_ValidatesCorrectly()
    {
        var proteins = Fasta("prot.fa");
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements("", proteins));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(Path.Combine(_directory, "none"), proteins));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory, proteins, proteins));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsTools.FindAmrElements(_directory, proteins, minIdentity: 2));
    }

    [Test]
    public void FindAmrElements_Binding_InvokesSuccessfully()
    {
        var result = MetagenomicsTools.FindAmrElements(_directory, Fasta("prot.fa"), plus: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Report, Is.EqualTo(Expected("expected_prot.tsv")));
            Assert.That(result.Hits.First(h => h.ProteinId == "p01_allele").Method, Is.EqualTo("ALLELEP"));
        });
    }

    [Test]
    public void FindAmrElements_ContigsAndAnnotation_EqualsAmrFinderReport()
    {
        var loci = Text("loci.tsv").Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t'))
            .Select(f => new MetagenomicsAnalyzer.AmrCodingSequence(f[0], f[1], int.Parse(f[2]), int.Parse(f[3]), f[4] == "+"))
            .ToList();
        var located = loci.Select(l => l.ProteinId).ToHashSet();
        var proteins = Fasta("prot.fa").Where(p => located.Contains(p.GeneId)).ToList();

        var result = MetagenomicsTools.FindAmrElements(_directory, proteins, Fasta("dna.fa"), loci, plus: true);

        Assert.That(result.Report, Is.EqualTo(Expected("expected_both.tsv")));
    }

    // amrfinder -g gff --annotation_format genbank --pgap (amrfinder_gff_oracle.py fixture): the deflines are the geneIds
    [Test]
    public void FindAmrElements_GffFile_EqualsAmrFinderReport()
    {
        var sequences = Fasta("prot.fa").Concat(Fasta("dna.fa")).ToDictionary(r => r.GeneId.Split(' ')[0], r => r.Sequence);
        var records = Text("pgap.ids", "AmrGff").Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')).ToList();
        List<GeneInput> Records(string kind) => records.Where(f => f[0] == kind).Select(f => new GeneInput(f[1], sequences[f[2]])).ToList();
        string gff = Path.Combine(_directory, "annot.gff");
        File.WriteAllText(gff, Text("pgap.gff", "AmrGff"));

        var result = MetagenomicsTools.FindAmrElements(_directory, Records("P"), Records("C"), plus: false, gffFile: gff, pgap: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Report, Is.EqualTo(Expected("pgap.expected.tsv", "AmrGff")));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory, Records("P"), pgap: true));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory, gffFile: gff, contigs: Records("C")));
        });
    }

    // ---- --organism (WP23): the database directory also holds the organism tables of the AmrFinderOrganism fixture ----

    private string _organismDirectory = string.Empty;

    [Test]
    public void FindAmrElements_ListOrganisms_EqualsAmrFinder()
    {
        var result = MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), listOrganisms: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Report, Is.EqualTo("Available --organism options: Escherichia\n"));
            Assert.That(result.Organisms, Is.EqualTo(new[] { "Escherichia" }));
            Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory, listOrganisms: true));
        });
    }

    private string WriteOrganismDatabase()
    {
        if (_organismDirectory.Length > 0)
            return _organismDirectory;
        _organismDirectory = Directory.CreateTempSubdirectory("amr-organism").FullName;
        foreach (string name in new[] { "fam.tsv", "AMRProt.fa", "AMRProt-mutation.tsv", "AMRProt-susceptible.tsv", "AMRProt-susceptible.fa",
            "AMRProt-suppress.tsv", "taxgroup.tsv", "AMR_DNA-Escherichia.fa", "AMR_DNA-Escherichia.tsv", "stx.prot" })
            File.WriteAllText(Path.Combine(_organismDirectory, name), Text(name, "AmrFinderOrganism"));
        using var library = new GZipStream(Open("AMR.LIB.gz", "AmrFinderOrganism"), CompressionMode.Decompress);
        using var file = File.Create(Path.Combine(_organismDirectory, "AMR.LIB"));
        library.CopyTo(file);
        return _organismDirectory;
    }

    [OneTimeTearDown]
    public void DeleteOrganismDatabase()
    {
        if (_organismDirectory.Length > 0)
            Directory.Delete(_organismDirectory, recursive: true);
    }

    [Test]
    public void FindAmrElements_OrganismProteins_ReportPointMutationsAndMutationAll()
    {
        var result = MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), Fasta("prot.fa", "AmrFinderOrganism"), plus: true,
            organism: "Escherichia", mutationAll: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Report, Is.EqualTo(Expected("expected_prot.tsv", "AmrFinderOrganism")));
            Assert.That(result.MutationAllReport, Is.EqualTo(Expected("expected_all_prot.tsv", "AmrFinderOrganism")));
            Assert.That(result.Hits.Where(h => h.Method == "POINTP").Select(h => h.ElementSymbol),
                Is.EqualTo(new[] { "soxS_A12S", "gyrB_D426N", "gyrB_K447E", "acrR_G28R" }));
        });
    }

    [Test]
    public void FindAmrElements_OrganismContigs_ReportNucleotideMutationsAndStxTyper()
    {
        var result = MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), null, Fasta("dna.fa", "AmrFinderOrganism"), plus: true,
            organism: "Escherichia", mutationAll: true);

        Assert.Multiple(() =>
        {
            Assert.That(result.Report, Is.EqualTo(Expected("expected_dna.tsv", "AmrFinderOrganism")));
            Assert.That(result.MutationAllReport, Is.EqualTo(Expected("expected_all_dna.tsv", "AmrFinderOrganism")));
            Assert.That(result.Hits.Count(h => h.Method == "POINTN"), Is.EqualTo(3));
            Assert.That(result.Hits.Where(h => h.Subtype == "STX_TYPE").Select(h => h.Method), Is.EqualTo(new[] { "COMPLETE", "FRAMESHIFT" }));
        });
    }

    [Test]
    public void FindAmrElements_UnknownOrganismOrMissingTables_Throws()
    {
        var proteins = Fasta("prot.fa", "AmrFinderOrganism");
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), proteins, organism: "Nonexistent"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), proteins, organism: "Escherichia", reportCommon: true));
        // the plain fixture database has no organism tables
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.FindAmrElements(_directory, Fasta("prot.fa"), organism: "Escherichia"));
        Assert.That(MetagenomicsTools.FindAmrElements(WriteOrganismDatabase(), proteins, plus: true, organism: "Escherichia").MutationAllReport, Is.Null);
    }
}
