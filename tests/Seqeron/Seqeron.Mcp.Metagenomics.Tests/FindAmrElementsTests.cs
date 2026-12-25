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

    private static Stream Open(string name)
        => typeof(FindAmrElementsTests).Assembly.GetManifestResourceStream($"AmrFinder.{name}")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}.");

    private static string Text(string name)
    {
        using var reader = new StreamReader(Open(name));
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static List<GeneInput> Fasta(string name)
    {
        var lines = Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        return Enumerable.Range(0, lines.Length / 2).Select(i => new GeneInput(lines[2 * i][1..], lines[2 * i + 1])).ToList();
    }

    // the report without the --print_node column of the fixture
    private static string Expected(string name)
        => string.Concat(Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries)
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
}
