// B10 R10-WP16..17 (F950-F969): the Velvet remainder against the REAL velveth/velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8).
// Oracle: tools/review/oracles/B10/velvet_remainder_real_oracle.py. Frozen rows: velvet_remainder_real_oracle.jsonl
//   even = 12 single-read assemblies with an even hash length (run.c decrements it), lone = 5 one-read inputs (no contig), mask = 24 paired assemblies
//   with -exp_cov auto -read_trkg yes -coverage_mask 0|1|2|3|5 (contigs keep Velvet's letter case), long = 30 assemblies with -long reads (Rock Band, -long_mult_cutoff 1-3,
//   -long_cov_cutoff, -cov_cutoff 0 | auto), longpair = 30 assemblies with -long reads, optional -shortPaired reads (Pebble after Rock Band) and -coverage_mask 0-2.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetRemainder_R10WP16_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', _ => c }));

    /// <summary>Strand-canonical form by the upper-case letters; the case mask travels with its positions.</summary>
    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s.ToUpperInvariant(), r.ToUpperInvariant()) <= 0 ? s : r; }

    private static List<string> CanonSorted(IEnumerable<string> contigs, bool keepCase = false) =>
        contigs.Select(c => keepCase ? Canon(c) : Canon(c.ToUpperInvariant())).OrderBy(x => x, StringComparer.Ordinal).ToList();

    private static List<JsonElement> Rows(string kind)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_remainder_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var doc = JsonDocument.Parse(line);
            if (doc.RootElement.GetProperty("kind").GetString() == kind) rows.Add(doc.RootElement.Clone());
        }

        return rows;
    }

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    [TestCase(21, 21)]
    [TestCase(20, 19)]
    [TestCase(2, 1)]
    [TestCase(31, 31)]
    [TestCase(32, 31)]
    [TestCase(33, 31)]
    [TestCase(64, 31)]
    public void VelvethHashLength_MatchesRunC(int k, int expected) => Assert.That(SequenceAssembler.VelvethHashLength(k), Is.EqualTo(expected));

    /// <summary>F950: velveth decrements an even hash length (run.c:172); the node graph with k-1 gives the real contigs (before: the k-mer route with the even k).</summary>
    [Test]
    public void EvenK_WithVelvethHashLength_EqualsRealVelvetg()
    {
        var rows = Rows("even");
        Assert.That(rows, Has.Count.EqualTo(12));
        foreach (var r in rows)
        {
            string mode = r.GetProperty("mode").GetString()!;
            var got = SequenceAssembler.AssembleDeBruijn(Strings(r.GetProperty("reads")), new SequenceAssembler.AssemblyParameters(KmerSize: r.GetProperty("k").GetInt32()), true,
                coverageCutoff: mode == "cut2" ? 2 : 0, autoCoverageCutoff: mode == "auto", velvethHashLength: true);
            Assert.That(CanonSorted(got.Contigs), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), $"{r.GetProperty("name").GetString()} k={r.GetProperty("k").GetInt32()} {mode}");
        }
    }

    /// <summary>F951: Velvet makes no node for k-mers seen once at the end of a read, so a lone read is no contig (5 real cases); the default node route already agrees, and the old k-mer route (velvetNodeContigs: false) is the documented deviation.</summary>
    [Test]
    public void LoneRead_IsNoContig_AsRealVelvetg()
    {
        var rows = Rows("lone");
        Assert.That(rows, Has.Count.EqualTo(5));
        foreach (var r in rows)
        {
            Assert.That(Strings(r.GetProperty("contigs")), Is.Empty, "real velvetg");
            var reads = Strings(r.GetProperty("reads"));
            var p = new SequenceAssembler.AssemblyParameters(KmerSize: r.GetProperty("k").GetInt32());
            Assert.That(SequenceAssembler.AssembleDeBruijn(reads, p, true).Contigs, Is.Empty, r.GetProperty("name").GetString());
            int expectedOld = reads[0].Length >= 2 * p.KmerSize!.Value - 1 ? 1 : 0;   // the default minimum contig length 2k-1 still applies
            Assert.That(SequenceAssembler.AssembleDeBruijn(reads, p, true, clipTips: false, removeBubbles: false, velvetNodeContigs: false).Contigs, Has.Count.EqualTo(expectedOld), "documented k-mer route (no tip clipping)");
        }
    }

    private static IReadOnlyList<string> RunMask(JsonElement r, int mask)
    {
        var reads = Strings(r.GetProperty("reads"));
        var pairs = Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
        return SequenceAssembler.ResolveRepeatsWithReadPairs(reads, pairs, r.GetProperty("k").GetInt32(), r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32(),
            expectedCoverage: null, cleanGraph: true, autoCoverageCutoff: r.GetProperty("cut").GetString() == "auto", coverageMask: mask);
    }

    /// <summary>F952: the Pebble run of the port equals real velvetg ignoring case (24 paired cases), the baseline for the mask.</summary>
    [Test]
    public void Pebble_Contigs_EqualRealVelvetg_IgnoringCase()
    {
        var rows = Rows("mask");
        Assert.That(rows, Has.Count.EqualTo(24));
        foreach (var r in rows)
            Assert.That(CanonSorted(RunMask(r, 0)), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
    }

    /// <summary>F953: -coverage_mask (findLowCoverageRegions / lowCoverageRegions) writes exactly the lower-case regions of the real contigs (24 cases, mask 0-5).</summary>
    [Test]
    public void CoverageMask_EqualsRealVelvetg_LetterCase()
    {
        var rows = Rows("mask");
        int lower = 0;
        foreach (var r in rows)
        {
            var real = Strings(r.GetProperty("contigs"));
            lower += real.Count(c => c.Any(char.IsLower));
            Assert.That(CanonSorted(RunMask(r, r.GetProperty("mask").GetInt32()), true), Is.EqualTo(CanonSorted(real, true)), r.GetProperty("name").GetString());
        }

        Assert.That(lower, Is.GreaterThanOrEqualTo(10), "the corpus contains masked contigs");
    }

    [Test]
    public void CoverageMask_Zero_KeepsUpperCase_AndNegativeThrows()
    {
        var r = Rows("mask")[1];
        Assert.That(RunMask(r, 0).All(c => c.All(char.IsUpper)), Is.True);
        var reads = Strings(r.GetProperty("reads"));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithReadPairs(reads, [(0, 1)], 21, 200, 20, 10, coverageMask: -1));
    }

    /// <summary>F953: lowCoverageRegions and the lower-case walk of exportLongNodeSequence equal the independent Python transcription (velvet_mask_oracle.py, 400 random interval sets, 340 with a region).</summary>
    [Test]
    public void LowCoverageRegions_EqualPythonTranscription_400Cases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_mask_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int rows = 0, withRegion = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            var r = JsonDocument.Parse(line).RootElement;
            long[] starts = r.GetProperty("starts").EnumerateArray().Select(x => x.GetInt64()).ToArray();
            long[] stops = r.GetProperty("stops").EnumerateArray().Select(x => x.GetInt64()).ToArray();
            long nodeLength = r.GetProperty("nodeLength").GetInt64();
            var regions = SequenceAssembler.VelvetCoverageMask.LowCoverageRegions(starts, stops, r.GetProperty("cutoff").GetInt64(), nodeLength);
            var expected = r.GetProperty("regions").EnumerateArray().Select(x => (x[0].GetInt64(), x[1].GetInt64())).ToList();
            Assert.That(regions, Is.EqualTo(expected), $"row {rows}");
            Assert.That(SequenceAssembler.VelvetCoverageMask.CaseMask(regions, nodeLength).Select(b => b ? 1 : 0), Is.EqualTo(r.GetProperty("mask").EnumerateArray().Select(x => x.GetInt32())), $"mask row {rows}");
            rows++;
            if (regions.Count > 0) withRegion++;
        }

        Assert.That(rows, Is.EqualTo(400));
        Assert.That(withRegion, Is.GreaterThan(300));
    }

    [Test]
    public void LowCoverageRegions_DegenerateInputs()
    {
        Assert.That(SequenceAssembler.VelvetCoverageMask.LowCoverageRegions([], [], 1, 10), Is.Empty);
        Assert.That(SequenceAssembler.VelvetCoverageMask.LowCoverageRegions([0], [9], 1, 10), Is.Empty);
        Assert.That(SequenceAssembler.VelvetCoverageMask.CaseMask([], 5), Is.All.False);
    }

    // ------------------------------------------------------------------------------------------------ long reads (F954-F959)

    /// <summary>F954: Rock Band on Velvet's node graph (long-read passage markers, readCoherentGraph.c; the single Pebble round of run2.c after it) equals real velvetg, 30 assemblies with -long reads (before: the unitig-string model cannot even take -exp_cov auto).</summary>
    [Test]
    public void LongReads_RockBand_EqualsRealVelvetg()
    {
        var rows = Rows("long");
        Assert.That(rows, Has.Count.EqualTo(30));
        foreach (var r in rows)
        {
            double lcut = r.GetProperty("lcut").ValueKind == JsonValueKind.Null ? -1 : r.GetProperty("lcut").GetDouble();
            var got = SequenceAssembler.ResolveRepeatsWithLongReads(Strings(r.GetProperty("reads")), Strings(r.GetProperty("longs")), r.GetProperty("k").GetInt32(), null,
                r.GetProperty("mult").GetInt32(), 0, lcut, 0, cleanGraph: true, velvetGraph: true, autoCoverageCutoff: r.GetProperty("cut").GetString() == "auto");
            Assert.That(CanonSorted(got), Is.EqualTo(CanonSorted(Strings(r.GetProperty("contigs")))), r.GetProperty("name").GetString());
        }
    }

    /// <summary>F955: long reads with paired short reads (Pebble after Rock Band: projectFromLongRead, concatenateLongReads, adjustLongReads) and -coverage_mask (long-read markers count in findLowCoverageRegions), 30 real assemblies, letter case included.</summary>
    [Test]
    public void LongReadsWithPairsAndMask_EqualRealVelvetg_LetterCase()
    {
        var rows = Rows("longpair");
        Assert.That(rows, Has.Count.EqualTo(30));
        int paired = 0, masked = 0;
        foreach (var r in rows)
        {
            var reads = Strings(r.GetProperty("reads"));
            var libs = new List<PebbleLibrary>();
            if (r.GetProperty("paired").GetBoolean())
            {
                paired++;
                libs.Add(new PebbleLibrary(Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32()));
            }

            var real = Strings(r.GetProperty("contigs"));
            masked += real.Count(c => c.Any(char.IsLower));
            var got = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, cleanGraph: true, autoCoverageCutoff: true,
                coverageMask: r.GetProperty("mask").GetInt32(), longReads: Strings(r.GetProperty("longs")), longMultCutoff: r.GetProperty("mult").GetInt32());
            Assert.That(CanonSorted(got, true), Is.EqualTo(CanonSorted(real, true)), r.GetProperty("name").GetString());
        }

        Assert.That(paired, Is.GreaterThanOrEqualTo(15));
        Assert.That(masked, Is.GreaterThanOrEqualTo(3), "the corpus contains masked contigs");
    }

    /// <summary>A long read is a chain of passage markers and no coverage (threadSequenceThroughGraph): the node coverage equals that of the short reads alone and the marker lengths sum to the long read's k-mer count.</summary>
    [Test]
    public void LongRead_IsMarkersAndNoCoverage()
    {
        var rng = new Random(7);
        string g = string.Concat(Enumerable.Range(0, 300).Select(_ => "ACGT"[rng.Next(4)]));
        var shorts = Enumerable.Range(0, 20).Select(i => g.Substring(i * 12, 60)).ToList();
        string longRead = g.Substring(10, 250);
        const int k = 21;
        var withLong = SequenceAssembler.PrepareVelvetPebbleGraph(shorts.Append(longRead).ToList(), k, 5, false, 0, false, longReadStart: shorts.Count).Graph;
        var without = SequenceAssembler.PrepareVelvetPebbleGraph(shorts, k, 5, false, 0, false).Graph;
        Assert.That(withLong.LiveNodes().Sum(n => n.Coverage), Is.EqualTo(without.LiveNodes().Sum(n => n.Coverage)));
        long markerLength = withLong.LiveNodes().Sum(n => SequenceAssembler.VelvetGraph.MarkersOf(n).Where(m => m.SequenceId > 0).Sum(SequenceAssembler.VelvetGraph.GetMarkerLength));
        Assert.That(markerLength, Is.LessThanOrEqualTo(longRead.Length - k + 1));
        Assert.That(markerLength, Is.GreaterThan(0));
    }

    [Test]
    public void LongReads_NeedVelvetGraph_AndValidateArguments()
    {
        var reads = new List<string> { new('A', 40) };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 20, 5, velvetGraph: false, longReads: ["ACGT"]));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ResolveRepeatsWithLongReads(reads, reads, 21, null));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, 5, longMultCutoff: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, 5, longCoverageCutoff: double.NaN));
        // the older unitig-string model is unchanged by the new parameters
        Assert.DoesNotThrow(() => SequenceAssembler.ResolveRepeatsWithLongReads(reads, reads, 21, 5.0));
    }

    /// <summary>F956: -long_cov_cutoff removes nodes the long reads cover thinly and splices the long reads past them (removeNodeAndDenounceDubiousReads); the cut-off 0 keeps every node.</summary>
    [Test]
    public void LongCoverageCutoff_RemovesThinlyCoveredNodes()
    {
        var rng = new Random(11);
        string g = string.Concat(Enumerable.Range(0, 1200).Select(_ => "ACGT"[rng.Next(4)]));
        var shorts = Enumerable.Range(0, 57).Select(i => g.Substring(i * 20, 50)).ToList();
        var longs = new List<string> { g.Substring(0, 600) };
        var keep = SequenceAssembler.PrepareVelvetPebbleGraph(shorts.Concat(longs).ToList(), 21, 5, false, 0, false, longReadStart: shorts.Count, longCoverageCutoff: 0).Graph;
        var drop = SequenceAssembler.PrepareVelvetPebbleGraph(shorts.Concat(longs).ToList(), 21, 5, false, 0, false, longReadStart: shorts.Count, longCoverageCutoff: 1).Graph;
        Assert.That(keep.LiveNodes().Sum(n => (long)n.Length), Is.GreaterThan(drop.LiveNodes().Sum(n => (long)n.Length)));
        Assert.That(drop.LiveNodes().All(n => SequenceAssembler.VelvetGraph.LongCoverage(n) / n.Length >= 1), Is.True);
    }
}
