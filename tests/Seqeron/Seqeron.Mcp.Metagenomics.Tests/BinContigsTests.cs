using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.BinContigs (deterministic GC-sorted k-means init).
// Reference values from Seqeron.Genomics.Tests MetagenomicsAnalyzer_GenomeBinning_Tests
// (length / GC-spread quality proxies; Teeling 2004 TETRA). MetaBAT 2: reference binary metabat2 2.15.
[TestFixture]
public class BinContigsTests
{
    // Repeating "GCTA" -> ~50% GC content.
    private static string MidGc(int length)
    {
        const string pattern = "GCTA";
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++)
            sb.Append(pattern[i % 4]);
        return sb.ToString();
    }

    private static ContigInput[] MidGcContigs(int count, int len, double coverage)
        => Enumerable.Range(0, count)
            .Select(i => new ContigInput($"contig_{i}", MidGc(len), coverage))
            .ToArray();

    [Test]
    public void BinContigs_Schema_ValidatesCorrectly()
    {
        // Empty input is defined (no bins), not an error.
        Assert.DoesNotThrow(() =>
            MetagenomicsTools.BinContigs(System.Array.Empty<ContigInput>()));

        // A well-formed call does not throw.
        Assert.DoesNotThrow(() =>
            MetagenomicsTools.BinContigs(MidGcContigs(10, 200000, 15.0), numBins: 1, minBinSize: 100000));
    }

    [Test]
    public void BinContigs_Binding_InvokesSuccessfully()
    {
        // Below minBinSize -> no bin reported.
        var tooSmall = MetagenomicsTools.BinContigs(
            new[] { new ContigInput("c1", MidGc(1000), 10.0) });
        Assert.That(tooSmall.Items, Is.Empty,
            "1000 bp < 500000 default minBinSize -> no bins.");

        // 10 x 200kb mid-GC contigs, numBins=1 -> a single bin.
        // TotalLength 2,000,000; Completeness = 2M/4M * 100 = 50.0; uniform GC -> Contamination 0;
        // GcContent = 0.5.
        var result = MetagenomicsTools.BinContigs(
            MidGcContigs(10, 200000, 15.0), numBins: 1, minBinSize: 100000);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items, Has.Count.EqualTo(1));
            var bin = result.Items[0];
            Assert.That(bin.TotalLength, Is.EqualTo(2_000_000.0));
            Assert.That(bin.Completeness, Is.EqualTo(50.0),
                "Completeness = min(2M/4M * 100, 100) = 50.0 (length proxy).");
            Assert.That(bin.Contamination, Is.EqualTo(0.0),
                "Uniform within-bin GC -> zero GC stddev -> contamination 0.");
            Assert.That(bin.GcContent, Is.EqualTo(0.5).Within(1e-9));
            Assert.That(bin.Coverage, Is.EqualTo(15.0).Within(1e-9));
            Assert.That(bin.ContigIds, Has.Count.EqualTo(10));
        });
    }

    [Test]
    public void BinContigs_MetaBat2_DispatchesToTheAnalyzer()
    {
        var random = new Random(7);
        string Contig(string bases) => new(Enumerable.Range(0, 3000).Select(_ => bases[random.Next(bases.Length)]).ToArray());
        var contigs = Enumerable.Range(0, 20)
            .Select(i => new ContigInput($"c{i}", Contig(i < 10 ? "AAAATTTGC" : "GGGGCCCAT"), i < 10 ? 10 : 80))
            .ToArray();

        var result = MetagenomicsTools.BinContigs(contigs, minBinSize: 10000, algorithm: "metabat2");
        var expected = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BinContigsMetaBat2(
            contigs.Select(c => new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MetaBatContig(
                c.ContigId, c.Sequence, new[] { c.Coverage })),
            new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MetaBat2Options { MinClusterSize = 10000 });

        Assert.That(result.Items.Select(b => string.Join(",", b.ContigIds)),
            Is.EqualTo(expected.Select(b => string.Join(",", b.ContigIds))).And.Not.Empty);
    }

    [Test]
    public void BinContigs_UnknownAlgorithm_Throws()
        => Assert.Throws<ArgumentException>(() =>
            MetagenomicsTools.BinContigs(MidGcContigs(1, 1000, 1.0), algorithm: "maxbin"));

    [Test]
    public void BinContigs_WithKmerDatabase_FillsPredictedTaxonomy()
    {
        var taxonomy = new[]
        {
            new TaxonNodeInput(1, "root", "no rank", 1),
            new TaxonNodeInput(2, "Bacteria", "superkingdom", 1),
        };
        var contigs = MidGcContigs(2, 1000, 5.0);
        var database = MetagenomicsTools.BuildKmerDatabase(
            new[] { new ReferenceGenomeInput(2, contigs[0].Sequence) }, taxonomy, k: 8).Entries;

        var result = MetagenomicsTools.BinContigs(
            contigs, numBins: 1, minBinSize: 1000, kmerDatabase: database, taxonomy: taxonomy, k: 8);

        Assert.That(result.Items.Single().PredictedTaxonomy, Is.EqualTo("Bacteria"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, kmerDatabase: database));
    }
}
