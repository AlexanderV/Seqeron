using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Metagenomics;
using Contig = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinContig;
using Hit = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinMarkerHit;
using Options = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.MaxBinOptions;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// META-BIN-001. BinContigsMaxBin (port of MaxBin 2.2.7, Wu et al. 2016). Expected bins: output of <c>run_MaxBin.pl</c> 2.2.7 with
/// its <c>src/MaxBin</c> binary (bioconda build) on the same contigs, abundances and marker hits,
/// <c>tools/review/oracles/B17/maxbin_oracle.py ... fixture</c>; that script also runs the broad differential check.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_MaxBin_Tests
{
    // Four genomes from the Park-Miller generator, mirrored in the oracle.
    private static List<Contig> Fixture()
    {
        var genomes = new (string Name, int[] Weights, int Count, double[] Level)[]
        {
            ("a", [40, 10, 10, 40], 6, [40.0, 5.0]),
            ("b", [10, 40, 40, 10], 6, [8.0, 30.0]),
            ("c", [35, 15, 35, 15], 6, [42.0, 6.0]),
            ("d", [15, 35, 15, 35], 2, [100.0, 100.0]),
        };
        long state = 1;
        string Sequence(int[] weights, int length)
        {
            var bases = new char[length];
            for (int j = 0; j < length; j++)
            {
                state = state * 48271 % 2147483647;
                long draw = state % 100;
                int b = 0;
                while (draw >= weights[b])
                    draw -= weights[b++];
                bases[j] = "ACGT"[b];
            }

            return new string(bases);
        }

        var contigs = new List<Contig>();
        foreach (var g in genomes)
        {
            for (int i = 0; i < g.Count; i++)
            {
                contigs.Add(new Contig($"{g.Name}{i}", Sequence(g.Weights, 20000 + (137 * i)),
                    [g.Level[0] + (i * 0.25), g.Level[1] + (i * 0.125)]));
            }
        }

        contigs.Add(new Contig("short", Sequence([25, 25, 25, 25], 800), [1.0, 1.0]));
        return contigs;
    }

    private static List<Hit> Hits()
    {
        var markers = new (string Name, int Length, string[] Contigs)[]
        {
            ("PGK", 101, ["a0", "b0"]),
            ("Ribosomal_L23", 110, ["a1", "b1"]),
            ("Ribosomal_L5", 120, ["b2", "a2"]),
            ("Ribosomal_L3", 130, ["a3", "c0"]),
            ("Ribosomal_L6", 140, ["a4", "c1"]),
            ("Ribosomal_S17", 150, ["c2", "a5"]),
        };
        return markers.SelectMany(m => m.Contigs.Select(c => new Hit($"{c}_1_{3 * m.Length}_+", m.Name, m.Length, 1, m.Length))).ToList();
    }

    private static string[] Ids(char genome, int count) => Enumerable.Range(0, count).Select(i => $"{genome}{i}").ToArray();

    [Test]
    public void BinContigsMaxBin_Fixture_EqualsMaxBin227()
    {
        var binning = MetagenomicsAnalyzer.BinContigsMaxBin(Fixture(), Hits());

        Assert.Multiple(() =>
        {
            Assert.That(binning.Bins.Select(b => b.Bin.BinId), Is.EqualTo(new[] { "bin.1", "bin.2", "bin.3" }));
            Assert.That(binning.Bins[0].Bin.ContigIds, Is.EqualTo(Ids('c', 6).Concat(Ids('d', 2))));
            Assert.That(binning.Bins[1].Bin.ContigIds, Is.EqualTo(Ids('a', 6)));
            Assert.That(binning.Bins[2].Bin.ContigIds, Is.EqualTo(Ids('b', 6)));
            Assert.That(binning.Bins.Select(b => b.Abundance[0]), Is.EqualTo(new[] { 56.86, 40.63, 8.63 }).Within(0.006));
            Assert.That(binning.Bins.Select(b => b.Abundance[1]), Is.EqualTo(new[] { 29.51, 5.32, 30.32 }).Within(0.006));
            Assert.That(binning.Bins.Select(b => b.MarkerCompleteness * 100), Is.EqualTo(new[] { 2.8, 5.6, 2.8 }).Within(0.05));
            Assert.That(binning.Bins.Select(b => b.GenomeSize), Is.EqualTo(new long[] { 162192, 122055, 122055 }));
            Assert.That(binning.Bins.Select(b => b.GcPercent), Is.EqualTo(new[] { 49.9, 20.0, 80.0 }).Within(0.05));
            Assert.That(binning.Unbinned, Is.Empty);
            Assert.That(binning.TooShort, Is.EqualTo(new[] { "short" }));
        });
    }

    [Test]
    public void BinContigsMaxBin_BinBelowMinimumSize_IsUnbinned()
    {
        var binning = MetagenomicsAnalyzer.BinContigsMaxBin(Fixture(), Hits(), new Options { MinBinSize = 150000 });

        Assert.Multiple(() =>
        {
            Assert.That(binning.Bins.Single().Bin.ContigIds, Is.EqualTo(Ids('c', 6).Concat(Ids('d', 2))));
            Assert.That(binning.Unbinned, Is.EquivalentTo(Ids('a', 6).Concat(Ids('b', 6))));
        });
    }

    // _getmarker.pl: without any marker hit (or only hits covering < 40 % of the model) the wrapper stops.
    [TestCase(1, 100)]
    [TestCase(1, 40)]
    public void BinContigsMaxBin_NoUsableMarker_Throws(int from, int to)
    {
        var hits = to == 100 ? new List<Hit>() : [new Hit("a0_1_300_+", "PGK", 100, from, to)];

        Assert.Throws<InvalidOperationException>(() => MetagenomicsAnalyzer.BinContigsMaxBin(Fixture(), hits));
    }

    [Test]
    public void BinContigsMaxBin_AllContigsTooShort_ReturnsNoBins()
    {
        var binning = MetagenomicsAnalyzer.BinContigsMaxBin(Fixture(), Hits(), new Options { MinContigLength = 30000 });

        Assert.Multiple(() =>
        {
            Assert.That(binning.Bins, Is.Empty);
            Assert.That(binning.TooShort, Has.Count.EqualTo(21));
        });
    }

    [Test]
    public void BinContigsMaxBin_InvalidInput_Throws()
    {
        var contig = new Contig("a", "ACGT", [1.0]);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigsMaxBin(null!, Hits()));
            Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.BinContigsMaxBin([contig], null!));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMaxBin([contig, contig], Hits()));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMaxBin([contig with { ContigId = "a b" }], Hits()));
            Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.BinContigsMaxBin([contig with { Abundance = [] }], Hits()));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.BinContigsMaxBin([contig with { Abundance = [-1.0] }], Hits()));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => MetagenomicsAnalyzer.BinContigsMaxBin([contig], Hits(), new Options { MaxIterations = 0 }));
        });
    }

    // A line of hmmsearch 3.4 --domtblout (PF00018 against the SRC SH3 domain).
    private const string Domtblout =
        "# target name        accession   tlen query name\n" +
        "ctg1_5_169_+         -             55 SH3_1                PF00018.35    48   2.6e-23   68.7   0.0   1   1   1.5e-23   2.9e-23   68.5   0.0     1    48     3    50     3    50 0.99 -\n";

    [Test]
    public void ParseHmmsearchDomtblout_ReadsQueryLengthAndModelCoordinates()
    {
        var hits = MetagenomicsAnalyzer.ParseHmmsearchDomtblout(Domtblout);

        Assert.That(hits, Is.EqualTo(new[] { new Hit("ctg1_5_169_+", "SH3_1", 48, 1, 48) }));
        Assert.Throws<FormatException>(() => MetagenomicsAnalyzer.ParseHmmsearchDomtblout("ctg - 55 SH3_1"));
    }

    [Test]
    public void FindMaxBinMarkerHits_EqualsHmmsearchCutTc()
    {
        var assembly = typeof(Plan7ProfileHmm).Assembly;
        using var reader = new StreamReader(assembly.GetManifestResourceStream("Seqeron.Genomics.Analysis.Resources.PF00018_SH3_1.hmm")!);
        var profile = Plan7ProfileHmm.Parse(reader.ReadToEnd());

        var hits = MetagenomicsAnalyzer.FindMaxBinMarkerHits(
            [("ctg1_5_169_+", "TFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAP"), ("ctg2_1_60_-", "MKKLLVVAGGSTTPQERNMMHHKKLL")],
            [profile]);

        Assert.That(hits, Is.EqualTo(MetagenomicsAnalyzer.ParseHmmsearchDomtblout(Domtblout)));
    }
}
