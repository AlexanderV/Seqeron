using System.Text;
using NUnit.Framework;
using Seqeron.Mcp.Metagenomics.Tools;

namespace Seqeron.Mcp.Metagenomics.Tests;

// Wraps MetagenomicsAnalyzer.BinContigsMetaBat2WithUnbinned (partitions: Seqeron.Genomics.Tests
// MetagenomicsAnalyzer_GenomeBinning_Tests / MetaBat2Binning_Tests, reference binary metabat2 2.15).
[TestFixture]
public class BinContigsTests
{
    // Repeating "GCTA" -> 50% GC content.
    private static string MidGc(int length)
    {
        const string pattern = "GCTA";
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++)
            sb.Append(pattern[i % 4]);
        return sb.ToString();
    }

    private static ContigInput[] RandomCommunity()
    {
        var random = new Random(7);
        string Contig(string bases) => new(Enumerable.Range(0, 3000).Select(_ => bases[random.Next(bases.Length)]).ToArray());
        return Enumerable.Range(0, 20)
            .Select(i => new ContigInput($"c{i}", Contig(i < 10 ? "AAAATTTGC" : "GGGGCCCAT"), i < 10 ? 10 : 80))
            .ToArray();
    }

    [Test]
    public void BinContigs_Schema_ValidatesCorrectly()
    {
        // Empty input is defined (no bins), not an error.
        var empty = MetagenomicsTools.BinContigs(System.Array.Empty<ContigInput>());
        Assert.That(empty.Items, Is.Empty);
        Assert.That(empty.Unbinned, Is.Empty);

        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(new[] { new ContigInput("c1", MidGc(10)) }));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsTools.BinContigs(RandomCommunity(), seed: -1));
    }

    [Test]
    public void BinContigs_Binding_InvokesSuccessfully()
    {
        var contigs = RandomCommunity()
            .Append(new ContigInput("tiny", MidGc(999), 10.0))
            .Append(new ContigInput("faint", MidGc(3000), 0.5))
            .ToArray();

        var result = MetagenomicsTools.BinContigs(contigs, minBinSize: 10000);
        var expected = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BinContigsMetaBat2WithUnbinned(
            contigs.Select(c => new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MetaBatContig(
                c.ContigId, c.Sequence, new[] { c.Coverage!.Value })),
            new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MetaBat2Options { MinClusterSize = 10000 });

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(b => string.Join(",", b.ContigIds)),
                Is.EqualTo(expected.Bins.Select(b => string.Join(",", b.ContigIds))).And.Not.Empty);
            Assert.That(result.Unbinned, Is.EqualTo(expected.Unbinned));
            Assert.That(result.TooShort, Is.EqualTo(new[] { "tiny" }));
            Assert.That(result.LowDepth, Is.EqualTo(new[] { "faint" }));
            Assert.That(result.Items.Select(b => b.Completeness), Is.All.Null);
        });
    }

    [Test]
    public void BinContigs_DepthFile_ReplacesContigDepths()
    {
        var contigs = RandomCommunity();
        var direct = MetagenomicsTools.BinContigs(contigs, minBinSize: 10000);
        var depth = "contigName\ts0\n" + string.Concat(contigs.Select(c => $"{c.ContigId}\t{c.Coverage}\n"));

        var result = MetagenomicsTools.BinContigs(
            contigs.Select(c => c with { Coverage = null }).ToArray(),
            minBinSize: 10000, depthFile: depth, depthFileMeanOnly: true);

        Assert.That(result.Items.Select(b => (string.Join(",", b.ContigIds), b.Coverage)),
            Is.EqualTo(direct.Items.Select(b => (string.Join(",", b.ContigIds), b.Coverage))).And.Not.Empty);
    }

    [Test]
    public void BinContigs_WithKmerDatabase_FillsPredictedTaxonomy()
    {
        var taxonomy = new[]
        {
            new TaxonNodeInput(1, "root", "no rank", 1),
            new TaxonNodeInput(2, "Bacteria", "superkingdom", 1),
        };
        // One long contig is a bin of its own.
        var contigs = new[] { new ContigInput("long", MidGc(200_000), 5.0) };
        var database = MetagenomicsTools.BuildKmerDatabase(
            new[] { new ReferenceGenomeInput(2, contigs[0].Sequence) }, taxonomy, k: 8).Entries;

        var result = MetagenomicsTools.BinContigs(
            contigs, kmerDatabase: database, taxonomy: taxonomy, k: 8);

        Assert.That(result.Items.Single().PredictedTaxonomy, Is.EqualTo("Bacteria"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, kmerDatabase: database));
    }

    [Test]
    public void BinContigs_Concoct_MatchesLibrary()
    {
        var contigs = RandomCommunity()
            .Append(new ContigInput("tiny", MidGc(999), 10.0))
            .Append(new ContigInput("nocov", MidGc(3000)))
            .ToArray();
        var options = new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ConcoctOptions { Clusters = 4 };

        var result = MetagenomicsTools.BinContigs(contigs, algorithm: "concoct", concoct: options);
        var expected = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BinContigsConcoct(
            contigs.Select(c => new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ConcoctContig(
                c.ContigId, c.Sequence, c.Coverage is { } x ? new[] { x } : null)),
            options);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(b => string.Join(",", b.ContigIds)),
                Is.EqualTo(expected.Bins.Select(b => string.Join(",", b.ContigIds))).And.Not.Empty);
            Assert.That(result.Unbinned, Is.EqualTo(new[] { "nocov" }));
            Assert.That(result.TooShort, Is.EqualTo(new[] { "tiny" }));
            Assert.That(result.LowDepth, Is.Empty);
        });
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, algorithm: "kmeans"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, concoct: options));
    }

    [Test]
    public void BinContigs_MaxBin2_MatchesLibrary()
    {
        var contigs = RandomCommunity();
        // Two marker genes, each on one contig of either composition: seeds c0 and c10.
        string table = string.Concat(new[] { ("m1", "c0"), ("m1", "c10"), ("m2", "c1"), ("m2", "c11") }.Select(h =>
            $"{h.Item2}_1_300_+ - 100 {h.Item1} - 100 1e-30 100.0 0.0 1 1 1e-30 1e-30 100.0 0.0 1 100 1 100 1 100 0.99 -\n"));
        var options = new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinOptions { MinBinSize = 0 };

        var result = MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2", markerDomtblout: table, maxbin: options);
        var expected = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BinContigsMaxBin(
            contigs.Select(c => new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinContig(
                c.ContigId, c.Sequence, new[] { c.Coverage!.Value })),
            Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.ParseHmmsearchDomtblout(table), options);

        Assert.Multiple(() =>
        {
            Assert.That(result.Items.Select(b => string.Join(",", b.ContigIds)),
                Is.EqualTo(expected.Bins.Select(b => string.Join(",", b.Bin.ContigIds))).And.Not.Empty);
            Assert.That(result.MaxBinBins!.Select(b => b.BinId), Is.EqualTo(result.Items.Select(b => b.BinId)));
            Assert.That(result.Unbinned, Is.EqualTo(expected.Unbinned));
        });
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, markerDomtblout: table));
    }

    // A database of Kraken 2 minimizers must be read as such: without minimizerLength it is rejected (A2-8).
    [Test]
    public void BinContigs_MinimizerDatabase_MatchesLibraryAndIsNotReadAsExactKmers()
    {
        var taxonomy = new[]
        {
            new TaxonNodeInput(1, "root", "no rank", 1),
            new TaxonNodeInput(2, "Bacteria", "superkingdom", 1),
        };
        var random = new Random(11);
        string genome = new(Enumerable.Range(0, 200_000).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var contigs = new[] { new ContigInput("long", genome, 5.0) };
        var references = new[] { new ReferenceGenomeInput(2, genome) };
        var database = MetagenomicsTools.BuildKmerDatabase(references, taxonomy, k: 20, minimizerLength: 12, minimizerSpaces: 0).Entries;

        var result = MetagenomicsTools.BinContigs(contigs, kmerDatabase: database, taxonomy: taxonomy, k: 20, minimizerLength: 12,
            minimizerSpaces: 0);

        Assert.That(result.Items.Single().PredictedTaxonomy, Is.EqualTo("Bacteria"));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, kmerDatabase: database, taxonomy: taxonomy));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, minimizerLength: 12));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.ClassifyReads(
            new[] { new ReadInput("r", genome[..100]) }, database, taxonomy, k: 20));
    }

    // markerHmm + markerProteins run the hmmsearch step (FindMaxBinMarkerHits) inside the tool (A2-9).
    [Test]
    public void BinContigs_MaxBin2_SearchesMarkerProfiles()
    {
        var contigs = RandomCommunity();
        const string amino = "ACDEFGHIKLMNPQRSTVWY";
        var random = new Random(3);
        string motif = new(Enumerable.Range(0, 40).Select(_ => amino[random.Next(20)]).ToArray());
        var proteins = new[] { "c0", "c10" }.Select(c => new ProteinInput($"{c}_1_120_+", motif)).ToArray();
        string hmm = SingleSequenceProfile("m1", motif, amino);
        var options = new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinOptions { MinBinSize = 0 };

        var result = MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2", markerHmm: hmm,
            markerProteins: proteins, markerTrustedCutoffs: false, maxbin: options);

        var hits = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.FindMaxBinMarkerHits(
            proteins.Select(p => (p.GeneId, p.ProteinSequence)).ToList(),
            new[] { Seqeron.Genomics.Analysis.Plan7ProfileHmm.Parse(hmm) }, useTrustedCutoffs: false);
        var expected = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.BinContigsMaxBin(
            contigs.Select(c => new Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinContig(
                c.ContigId, c.Sequence, new[] { c.Coverage!.Value })), hits, options);
        Assert.Multiple(() =>
        {
            Assert.That(hits.Select(h => h.GeneName), Is.EquivalentTo(proteins.Select(p => p.GeneId)));
            Assert.That(result.Items.Select(b => string.Join(",", b.ContigIds)),
                Is.EqualTo(expected.Bins.Select(b => string.Join(",", b.Bin.ContigIds))).And.Not.Empty);
            Assert.That(result.Unbinned, Is.EqualTo(expected.Unbinned));
        });
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(contigs, algorithm: "maxbin2", markerHmm: hmm));
        Assert.Throws<ArgumentException>(() => MetagenomicsTools.BinContigs(
            contigs, algorithm: "maxbin2", markerHmm: hmm, markerProteins: proteins, markerDomtblout: ""));
    }

    // Minimal HMMER3/f ASCII profile of one sequence: -ln probabilities, 0.9 on the residue of each match state.
    private static string SingleSequenceProfile(string name, string sequence, string alphabet)
    {
        static string P(double p) => (-Math.Log(p)).ToString("F5", System.Globalization.CultureInfo.InvariantCulture);
        string background = string.Join(" ", alphabet.Select(_ => P(0.05)));
        var text = new StringBuilder($"HMMER3/f [test]\nNAME  {name}\nLENG  {sequence.Length}\nALPH  amino\n"
            + "STATS LOCAL MSV -9.0 0.70\nSTATS LOCAL VITERBI -10.0 0.70\nSTATS LOCAL FORWARD -4.0 0.70\n"
            + $"HMM {string.Join(" ", alphabet.ToCharArray())}\n  m->m m->i m->d i->m i->i d->m d->d\n"
            + $"  COMPO {background}\n  {background}\n  {P(0.98)} {P(0.01)} {P(0.01)} {P(0.5)} {P(0.5)} 0.00000 *\n");
        for (int i = 0; i < sequence.Length; i++)
        {
            string match = string.Join(" ", alphabet.Select(a => P(a == sequence[i] ? 0.9 : 0.1 / 19)));
            string transitions = i == sequence.Length - 1
                ? $"{P(0.99)} {P(0.01)} * {P(0.5)} {P(0.5)} 0.00000 *"
                : $"{P(0.98)} {P(0.01)} {P(0.01)} {P(0.5)} {P(0.5)} {P(0.5)} {P(0.5)}";
            text.Append($"  {i + 1} {match} {i + 1} {sequence[i]} - - -\n  {background}\n  {transitions}\n");
        }

        return text.Append("//\n").ToString();
    }
}
