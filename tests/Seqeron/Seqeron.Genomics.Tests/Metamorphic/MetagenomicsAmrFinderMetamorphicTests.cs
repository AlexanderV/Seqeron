using System.IO.Compression;
using NUnit.Framework;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// AMRFinderPlus classification (F69, F75): the report is a sorted table of independent loci, so neither the order of
/// the input proteins nor proteins that resemble no reference change it. Database and proteins are the unit fixture
/// (tools/review/oracles/B17/amrfinder_fixture.py).
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class MetagenomicsAmrFinderMetamorphicTests
{
    private static Stream Open(string name)
        => typeof(MetagenomicsAmrFinderMetamorphicTests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.AmrFinder.{name}")!;

    private static string Text(Stream stream)
    {
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    [Test]
    public void FindAmrElements_ProteinOrderAndUnrelatedProteins_DoNotChangeTheReport()
    {
        var database = AmrFinderDatabase.Parse(Text(Open("fam.tsv")), Text(Open("AMRProt.fa")),
            Text(new GZipStream(Open("AMR.LIB.gz"), CompressionMode.Decompress)));
        var lines = Text(Open("prot.fa")).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        var proteins = Enumerable.Range(0, lines.Length / 2).Select(i => (Id: lines[2 * i][1..], Sequence: lines[2 * i + 1])).ToList();
        var random = new Random(51);
        var unrelated = Enumerable.Range(0, 3).Select(i => (Id: $"random{i}",
            Sequence: new string([.. Enumerable.Range(0, 250).Select(_ => "ACDEFGHIKLMNPQRSTVWY"[random.Next(20)])])));
        var options = new AmrFinderOptions { Plus = true };
        string Report(List<(string, string)> input)
            => ToAmrFinderTsv(FindAmrElements(database, input, options: options), withContigs: false);

        string direct = Report(proteins);
        string changed = Report(proteins.Concat(unrelated).OrderBy(_ => random.Next()).ToList());

        Assert.That(direct.Split('\n', StringSplitOptions.RemoveEmptyEntries), Has.Length.GreaterThan(1));
        Assert.That(changed, Is.EqualTo(direct));
    }
}
