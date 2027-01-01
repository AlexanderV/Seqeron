using System.Reflection;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-REPEAT-001 R4-WP4 (A21-2 remainder, A21-31): WindowMasker unit-counts databases — generation
/// (<c>windowmasker -mk_counts</c>), the four formats ascii / binary / oascii / obinary, the <c>-convert</c> rewrite and the
/// <c>-ustat</c> use of a precomputed table by <see cref="FindRepetitiveRegions"/>.
/// Sources: NCBI C++ toolkit <c>src/algo/winmask</c> (<c>win_mask_gen_counts.cpp</c>, <c>seq_masker_ostat*.cpp</c>,
/// <c>seq_masker_istat*.cpp</c>, <c>seq_masker_istat_factory.cpp</c>, <c>seq_masker_uset_hash.cpp</c>,
/// <c>seq_masker_cache_boost.cpp</c>, <c>win_mask_counts_converter.cpp</c>). Oracle: the installed BLAST+ 2.12.0
/// <c>/usr/bin/windowmasker</c>, driven by <c>tools/review/oracles/B10/windowmasker_counts_parity.py</c>; its files (sha-256)
/// and masked intervals are locked in <c>TestData/Assembly/windowmasker_counts_oracle.jsonl.gz</c> (counts records: 14 corpora
/// with -unit / -genome_size / -t_low / -t_high / -smem / -meta / -checkdup variants; mask records: -ustat runs with
/// -window / -t_thres / -t_extend / -t_low / -t_high / -set_t_low / -set_t_high).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerCounts_Tests
{
    private sealed record CountsRecord(int Id, int Unit, long GenomeSize, int TLow, int THigh, int Smem, string Meta,
        List<(string, string)> Genome, List<(string, string)> Queries, Dictionary<string, string> Sha, int UnitEffective,
        int PTLow, int PTExtend, int PTThreshold, int PTHigh);

    private sealed record MaskRecord(int Counts, int Window, int TThres, int TExtend, int TLow, int THigh, int SetLow, int SetHigh,
        List<(string Id, int S, int E)> Intervals, List<(string Id, int S, int E)> ObinaryIntervals);

    private static readonly Lazy<(List<CountsRecord> Counts, List<MaskRecord> Masks)> Data = new(Load);

    private static (List<CountsRecord>, List<MaskRecord>) Load()
    {
        using var stream = OracleData.Open("windowmasker_counts_oracle.jsonl");
        using var reader = new StreamReader(stream);
        var counts = new List<CountsRecord>();
        var masks = new List<MaskRecord>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            List<(string, string)> Seqs(string p) => r.GetProperty(p).EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
            if (r.GetProperty("type").GetString() == "counts")
            {
                var p = r.GetProperty("params");
                counts.Add(new CountsRecord(r.GetProperty("id").GetInt32(), r.GetProperty("unit").GetInt32(), r.GetProperty("genomeSize").GetInt64(),
                    r.GetProperty("tLow").GetInt32(), r.GetProperty("tHigh").GetInt32(), r.GetProperty("smem").GetInt32(), r.GetProperty("meta").GetString()!,
                    Seqs("genome"), Seqs("queries"),
                    r.GetProperty("sha256").EnumerateObject().ToDictionary(x => x.Name, x => x.Value.GetString()!),
                    r.GetProperty("unitEffective").GetInt32(),
                    p.GetProperty("tLow").GetInt32(), p.GetProperty("tExtend").GetInt32(), p.GetProperty("tThreshold").GetInt32(), p.GetProperty("tHigh").GetInt32()));
            }
            else
            {
                var o = r.GetProperty("options");
                int V(string k) => o.TryGetProperty(k, out var v) ? v.GetInt32() : 0;
                masks.Add(new MaskRecord(r.GetProperty("counts").GetInt32(), V("window"), V("tThres"), V("tExtend"), V("tLow"), V("tHigh"), V("setLow"), V("setHigh"),
                    r.GetProperty("intervals").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetInt32(), x[2].GetInt32())).ToList(),
                    r.GetProperty("intervalsObinary").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetInt32(), x[2].GetInt32())).ToList()));
            }
        }

        return (counts, masks);
    }

    private static string Sha(byte[] b) => Convert.ToHexString(SHA256.HashData(b)).ToLowerInvariant();

    private static WindowMaskerCounts Generate(CountsRecord c) =>
        GenerateWindowMaskerCounts(c.Genome, c.Unit == 0 ? null : c.Unit, c.GenomeSize == 0 ? null : c.GenomeSize,
            c.TLow == 0 ? null : c.TLow, c.THigh == 0 ? null : c.THigh, metadata: c.Meta.Length == 0 ? null : c.Meta);

    private static readonly WindowMaskerCountsFormat[] Formats =
        [WindowMaskerCountsFormat.Ascii, WindowMaskerCountsFormat.Binary, WindowMaskerCountsFormat.OAscii, WindowMaskerCountsFormat.OBinary];

    private static IEnumerable<TestCaseData> CountsCases() =>
        Data.Value.Counts.Select(c => new TestCaseData(c.Id).SetName($"Counts_seed{c.Id}_unit{c.Unit}"));

    [TestCaseSource(nameof(CountsCases))]
    public void GenerateWindowMaskerCounts_FilesAreByteIdenticalToWindowMasker(int id)
    {
        var c = Data.Value.Counts.Single(x => x.Id == id);
        var got = Generate(c);
        Assert.Multiple(() =>
        {
            Assert.That(got.UnitSize, Is.EqualTo(c.UnitEffective));
            Assert.That((got.TLow, got.TExtend, got.TThreshold, got.THigh), Is.EqualTo((c.PTLow, c.PTExtend, c.PTThreshold, c.PTHigh)));
            foreach (var f in Formats)
                Assert.That(Sha(got.ToBytes(f, c.Smem)), Is.EqualTo(c.Sha[f.ToString().ToLowerInvariant()]), f.ToString());
        });
    }

    [TestCaseSource(nameof(CountsCases))]
    public void ParseWindowMaskerCounts_EveryFormatReadsBackTheSameTable(int id)
    {
        var c = Data.Value.Counts.Single(x => x.Id == id);
        var written = Generate(c);
        var entries = written.Entries().ToList();
        foreach (var f in Formats)
        {
            var read = ParseWindowMaskerCounts(written.ToBytes(f, c.Smem));
            Assert.That(read.UnitSize, Is.EqualTo(written.UnitSize), f.ToString());
            Assert.That((read.TLow, read.TExtend, read.TThreshold, read.THigh), Is.EqualTo((written.TLow, written.TExtend, written.TThreshold, written.THigh)), f.ToString());
            Assert.That(read.SourceFormat, Is.EqualTo(f));
            Assert.That(read.Metadata, Is.EqualTo(written.Metadata));
            Assert.That(read.Entries().ToList(), Is.EqualTo(entries), f.ToString());
        }
    }

    [TestCaseSource(nameof(CountsCases))]
    public void ConvertWindowMaskerCounts_RewritesEveryFormatWithTheSameUnits(int id)
    {
        var c = Data.Value.Counts.Single(x => x.Id == id);
        var written = Generate(c);
        var back = ConvertWindowMaskerCounts(ParseWindowMaskerCounts(written.ToBytes(WindowMaskerCountsFormat.OBinary, c.Smem)));
        Assert.That(back.ToAscii().Split('\n').Where(l => !l.StartsWith('#')).ToList(),
            Is.EqualTo(written.ToAscii().Split('\n').Where(l => !l.StartsWith('#')).ToList()));
    }

    private static IEnumerable<TestCaseData> MaskCases() =>
        Data.Value.Masks.Select((m, i) => new TestCaseData(i).SetName($"Mask_{i:D3}_counts{m.Counts}"));

    [TestCaseSource(nameof(MaskCases))]
    public void FindRepetitiveRegions_WithCountsTable_MatchesWindowMaskerUstat(int index)
    {
        var m = Data.Value.Masks[index];
        var c = Data.Value.Counts.Single(x => x.Id == m.Counts);
        var options = new WindowMaskerOptions
        {
            TLow = m.TLow == 0 ? null : m.TLow, THigh = m.THigh == 0 ? null : m.THigh,
            UseMinCount = m.SetLow == 0 ? null : m.SetLow, UseMaxCount = m.SetHigh == 0 ? null : m.SetHigh,
        };
        foreach (var f in Formats)
        {
            var t = ParseWindowMaskerCounts(Generate(c).ToBytes(f, c.Smem));
            var got = FindRepetitiveRegions(c.Queries, minCopies: m.TThres == 0 ? null : m.TThres, windowSize: m.Window == 0 ? null : m.Window,
                extendCopies: m.TExtend == 0 ? null : m.TExtend, options: options, counts: t).Select(r => (r.SequenceId, r.Start, r.End)).ToList();
            // -ustat on the obinary file uses the cache bit array (CSeqMaskerCacheBoost); the other formats the plain scores.
            var want = (f == WindowMaskerCountsFormat.OBinary ? m.ObinaryIntervals : m.Intervals).Select(x => (x.Id, x.S, x.E)).ToList();
            Assert.That(got, Is.EqualTo(want), f.ToString());
        }
    }

    [Test]
    public void FindRepetitiveRegions_WithCountsTable_AtLeastOneHundredCasesAndRealIntervals()
    {
        Assert.That(Data.Value.Masks.Count, Is.GreaterThanOrEqualTo(100));
        Assert.That(Data.Value.Masks.Sum(m => m.Intervals.Count), Is.GreaterThan(1000));
        Assert.That(Data.Value.Counts, Has.Count.GreaterThanOrEqualTo(14));
    }

    // Hand case: windowmasker -mk_counts -unit 3 on the 16-base sequence AACGTTAACGTTGGCC (BLAST+ 2.12.0): the canonical units AAC (hex 1) and
    // ACG (hex 6) occur 4 times each (AAC, GTT=rc(AAC), AAC, GTT; ACG, CGT=rc(ACG) twice each), every other unit < t_low; both percentiles land on 4.
    [Test]
    public void GenerateWindowMaskerCounts_TinyGenome_AsciiMatchesBinaryOutput()
    {
        var c = GenerateWindowMaskerCounts([("a", "AACGTTAACGTTGGCC")], unitSize: 3);
        Assert.Multiple(() =>
        {
            Assert.That(c.Entries().ToList(), Is.EqualTo(new List<(uint, int)> { (1u, 4), (6u, 4) }));
            Assert.That((c.TLow, c.TExtend, c.TThreshold, c.THigh), Is.EqualTo((4, 4, 4, 4)));
            Assert.That(c.ToAscii(), Does.StartWith("##windowmasker-statistics-format-version:ascii 1.0.0\n##windowmasker-statistics-algorithm-version:1.0.0\n##parameters:unit=3 t_low=4 t_high=4\n3\n1 4\n6 4\n\n# 12 ecodes\n# 1\t8\t66.6667\n"));
            Assert.That(Sha(Encoding.ASCII.GetBytes(c.ToAscii())), Is.EqualTo("ca0033d081ea9fa09c0e6af23ed200bb8010fc19b99c4c9f90e56e9722151b15"));
        });
    }

    [Test]
    public void GenerateWindowMaskerCounts_BadInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => GenerateWindowMaskerCounts([("a", "ACGTACGT")], unitSize: 17));
            // F5702: all-N is not bad input (windowmasker writes a table without units); no residue at all is
            Assert.Throws<ArgumentException>(() => GenerateWindowMaskerCounts([("a", "")], unitSize: 4));
            Assert.Throws<ArgumentException>(() => GenerateWindowMaskerCounts([("a", "ACGTACGT")], unitSize: 3, percentiles: [1.0, 2.0]));
            Assert.Throws<ArgumentException>(() => GenerateWindowMaskerCounts(Array.Empty<(string, string)>()));
        });
    }

    [Test]
    public void ParseWindowMaskerCounts_Malformed_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => ParseWindowMaskerCounts(new byte[] { 1, 2 }));
            // CSeqMaskerIstatAscii checks the parameters after the command-line overrides, i.e. when the table is used (F5702)
            Assert.Throws<InvalidDataException>(() => FindRepetitiveRegions([("a", "ACGTACGTAC")], counts: ParseWindowMaskerCounts("##a\n3\n1 2\n")), "no >t_* parameters");
            Assert.Throws<InvalidDataException>(() => ParseWindowMaskerCounts("17\n1 2\n>t_low 1\n>t_extend 1\n>t_threshold 1\n>t_high 1\n"), "unit size 17");
        });
    }

    [Test]
    public void FindRepetitiveRegions_WithCountsTable_RejectsPercentilesAndMismatchedPattern()
    {
        var c = GenerateWindowMaskerCounts([("a", "ACGTTGCAAACGTTGCAAACGTTGCAAC")], unitSize: 4);
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => FindRepetitiveRegions([("q", "ACGTTGCAAACGTTGCAAC")], counts: c, options: new WindowMaskerOptions { ThresholdPercentile = 99 }).ToList());
            Assert.Throws<ArgumentException>(() => FindRepetitiveRegions([("q", "ACGTTGCAAACGTTGCAAC")], counts: c, options: new WindowMaskerOptions { Pattern = "111" }).ToList());
        });
    }

    [Test]
    public void FindRepetitiveRegions_WithCountsTable_AllOnesPatternEqualsContiguous()
    {
        var (genome, queries) = (Data.Value.Counts[0].Genome, Data.Value.Counts[0].Queries);
        var c = GenerateWindowMaskerCounts(genome, unitSize: 6);
        var plain = FindRepetitiveRegions(queries, counts: c).ToList();
        var patterned = FindRepetitiveRegions(queries, counts: c, options: new WindowMaskerOptions { Pattern = "111111" }).ToList();
        Assert.That(patterned, Is.EqualTo(plain));
        Assert.That(plain, Is.Not.Empty);
    }

    [Test]
    public void FindRepetitiveRegions_WithCountsTable_UsesTheTableNotTheQuery()
    {
        // the genome's table masks a query with the genome's repeats; counting the query on its own gives different intervals
        var rec = Data.Value.Counts[0];
        var table = Generate(rec);
        bool differs = rec.Queries.Any(q =>
            !FindRepetitiveRegions([q], counts: table).SequenceEqual(FindRepetitiveRegions([q], rec.UnitEffective)));
        Assert.That(differs, Is.True);
    }
}
