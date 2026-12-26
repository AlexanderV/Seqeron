using System.Globalization;
using System.Text.Json;
using NUnit.Framework;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;
using PromerOptions = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.PromerOptions;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 R4-WP11c (A21-39, promer stages 2-4): protein match finder (<c>mummer -mumreference|-mum|-maxmatch -l</c> over the
/// translated, masked frames), <c>mgaps</c> clustering in amino-acid space, <c>postpro</c> extension (BLOSUM45/62/80), PROMER delta and cluster
/// output. Oracle tools/review/oracles/B10/promer_oracle.py: an independent end-to-end Python transcription of promer.pl, mummer.cpp/sparseSA.hpp
/// definitions, mgaps, postpro.cc and sw_align.* (160 cases: anchors, sorted clusters, alignments and the delta text compared exactly).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_PromerAlign_Tests
{
    private static List<JsonElement> Rows() => OracleData.ReadRows("Assembly.promer_oracle.jsonl");

    private static List<(string, string)> Recs(JsonElement e) => e.EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!)).ToList();

    private static PromerOptions Opts(JsonElement o) => new()
    {
        MinMatch = o.GetProperty("minMatch").GetInt32(),
        MinCluster = o.GetProperty("minCluster").GetInt32(),
        MaxGap = o.GetProperty("maxGap").GetInt32(),
        DiagonalFactor = o.GetProperty("diagFactor").GetDouble(),
        DiagonalDifference = o.GetProperty("fixed").GetInt32(),
        BreakLength = o.GetProperty("breakLen").GetInt32(),
        Matrix = o.GetProperty("matrix").GetInt32(),
        MaskLength = o.GetProperty("mask").GetInt32(),
        UniqueInBoth = o.GetProperty("mode").GetString() == "mum",
        MaxMatch = o.GetProperty("mode").GetString() == "maxmatch",
        Extend = o.GetProperty("extend").GetBoolean(),
        Optimize = o.GetProperty("optimize").GetBoolean(),
    };

    [Test]
    public void FindPromerAnchors_MatchOracle_AllMatchTypes()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.EqualTo(160));
        int total = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var got = FindPromerAnchors(Recs(c.GetProperty("refs")), Recs(c.GetProperty("qrys")), Opts(c.GetProperty("options")))
                .Select(a => (a.Query, a.QueryFrame, a.ReferenceStart, a.QueryStart, a.Length)).OrderBy(x => x.Query, StringComparer.Ordinal)
                .ThenBy(x => x.QueryFrame).ThenBy(x => x.QueryStart).ThenBy(x => x.ReferenceStart).ToList();
            var want = c.GetProperty("anchors").EnumerateArray()
                .Select(a => (a[0].GetString()!, a[1].GetInt32(), a[2].GetInt32(), a[3].GetInt32(), a[4].GetInt32())).OrderBy(x => x.Item1, StringComparer.Ordinal)
                .ThenBy(x => x.Item2).ThenBy(x => x.Item4).ThenBy(x => x.Item3).ToList();
            Assert.That(got, Is.EqualTo(want), $"case {i}");
            total += got.Count;
        }

        Assert.That(total, Is.GreaterThan(5000));
    }

    [Test]
    public void FindPromerClusters_MatchOracle()
    {
        int total = 0;
        foreach (var (c, i) in Rows().Select((c, i) => (c, i)))
        {
            var got = FindPromerClusters(Recs(c.GetProperty("refs")), Recs(c.GetProperty("qrys")), Opts(c.GetProperty("options")))
                .Select(x => $"{x.Reference}|{x.Query}|{x.ReferenceLength}|{x.QueryLength}|{x.ReferenceFrame}|{x.QueryFrame}|"
                    + string.Join(";", x.Matches.Select(m => $"{m.ReferenceStart},{m.QueryStart},{m.Length}"))).ToList();
            var want = c.GetProperty("clusters").EnumerateArray()
                .Select(x => $"{x[0].GetString()}|{x[1].GetString()}|{x[2].GetInt32()}|{x[3].GetInt32()}|{x[4].GetInt32()}|{x[5].GetInt32()}|"
                    + string.Join(";", x[6].EnumerateArray().Select(m => $"{m[0].GetInt32()},{m[1].GetInt32()},{m[2].GetInt32()}"))).ToList();
            Assert.That(got, Is.EqualTo(want), $"case {i}");
            total += got.Count;
        }

        Assert.That(total, Is.GreaterThan(1800));
    }

    [Test]
    public void PromerAlign_MatchesOracle_AlignmentsAndDeltaText()
    {
        int alignments = 0, withIndels = 0, reverse = 0;
        foreach (var (c, i) in Rows().Select((c, i) => (c, i)))
        {
            var got = PromerAlign(Recs(c.GetProperty("refs")), Recs(c.GetProperty("qrys")), Opts(c.GetProperty("options")));
            Assert.That(FormatPromerDelta(got), Is.EqualTo(c.GetProperty("delta").GetString()), $"case {i}");
            var want = c.GetProperty("alignments").EnumerateArray().ToList();
            Assert.That(got, Has.Count.EqualTo(want.Count), $"case {i}");
            for (int k = 0; k < got.Count; k++)
            {
                var a = got[k];
                var w = want[k];
                Assert.That(new object[] { a.Reference, a.Query, a.ReferenceStart, a.ReferenceEnd, a.QueryStart, a.QueryEnd, a.Errors, a.SimilarityErrors, a.NonAlphas },
                    Is.EqualTo(new object[] { w[0].GetString()!, w[1].GetString()!, w[2].GetInt32(), w[3].GetInt32(), w[4].GetInt32(), w[5].GetInt32(), w[6].GetInt32(), w[7].GetInt32(), w[8].GetInt32() }),
                    $"case {i} alignment {k}");
                Assert.That(a.Delta, Is.EqualTo(w[9].EnumerateArray().Select(d => d.GetInt32()).ToArray()), $"case {i} alignment {k}");
                if (a.Delta.Count > 0) withIndels++;
                if (a.ReferenceStart > a.ReferenceEnd || a.QueryStart > a.QueryEnd) reverse++;
            }

            alignments += got.Count;
        }

        Assert.That(alignments, Is.GreaterThan(1900));
        Assert.That(withIndels, Is.GreaterThan(1000));
        Assert.That(reverse, Is.GreaterThan(1200));
    }

    [Test]
    public void PromerAlign_ClusterTieOrder_MatchesRealPromerBinary()
    {
        // R16-WP2 (A23-1): real MUMmer 3.23 promer (prepro | mummer | mgaps | postpro of promer.pl, apt `mummer`) on 40 tie-stress inputs (one reference of repeated
        // coding blocks, a query holding every block in both orientations several times): many clusters of one synteny share the first reference start
        // (different query frames) and, with more than 16 clusters, libstdc++ std::sort (introsort) orders them differently from a stable sort. The expected
        // delta is the binary's own file (tools/review/oracles/B10/promer_real_oracle.py, PROMER_TIE=1 gen 31 40).
        var rows = OracleData.ReadRows("promer_real_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(40));
        int manyClusters = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            var opts = Opts(c.GetProperty("options"));
            var got = PromerAlign(refs, qrys, opts);
            Assert.That(FormatPromerDelta(got), Is.EqualTo(c.GetProperty("delta").GetString()), $"case {i}");
            if (FindPromerClusters(refs, qrys, opts).Count > 16)
                manyClusters++;
        }

        Assert.That(manyClusters, Is.GreaterThanOrEqualTo(35), "the introsort path (more than 16 clusters) is exercised");
    }

    [Test]
    public void PromerAlign_FrameRecoveredFromCoordinates_EqualsClusterFrame()
    {
        // show-coords recovers the frame from the delta coordinates (sA > eA = reverse, frame = 1 + (s + 2) % 3 on the forward strand):
        // every alignment's recovered frame must be a frame of some cluster of the same synteny.
        foreach (var (c, i) in Rows().Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            var opts = Opts(c.GetProperty("options"));
            var clusters = FindPromerClusters(refs, qrys, opts);
            foreach (var a in PromerAlign(refs, qrys, opts))
            {
                Assert.That(clusters.Any(x => x.Reference == a.Reference && x.Query == a.Query && x.ReferenceFrame == a.ReferenceFrame && x.QueryFrame == a.QueryFrame),
                    $"case {i}: no cluster in frames {a.ReferenceFrame}/{a.QueryFrame}");
                Assert.That(a.ReferenceFrame, Is.InRange(-3, 3).And.Not.Zero);
            }
        }
    }

    [Test]
    public void PromerAlign_HandWorked_SingleExactProtein_ForwardAndReverse()
    {
        // 26 codons coding a fixed peptide (no stops), query = identical copy: each frame aligns to itself with zero errors and no indels (hand-checked: frame 1 spans 1..78).
        const string dna = "ATGGCTAAAGAACTGCGTAACGTTGACCAGTTCATCGGTCACTGGAAAGGCGATTACCGTAAAGAACTGTTCCACTAC";
        var refs = new[] { ("r", dna) };
        var fwd = PromerAlign(refs, new[] { ("q", dna) });
        // a sequence aligns to itself in every frame whose translation has a 6-residue unique match: +1 (26 codons), +2 (25 codons), -1 (the same
        // codons read on the other strand): three alignments, in cluster order (sorted by the first reference amino-acid start, then the cluster order)
        Assert.That(fwd.Select(x => (x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd, x.ReferenceFrame, x.QueryFrame)),
            Is.EqualTo(new[] { (1, 78, 1, 78, 1, 1), (2, 76, 2, 76, 2, 2), (78, 1, 78, 1, -1, -1) }));
        Assert.That(fwd.All(x => x.Errors == 0 && x.SimilarityErrors == 0 && x.NonAlphas == 0 && x.Delta.Count == 0));

        string rc = new(dna.Reverse().Select(ch => ch switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var rev = PromerAlign(refs, new[] { ("q", rc) });
        Assert.That(rev.Select(x => (x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd, x.ReferenceFrame, x.QueryFrame)),
            Is.EqualTo(new[] { (78, 1, 1, 78, -1, 1), (1, 78, 78, 1, 1, -1), (2, 76, 77, 3, 2, -2) }),
            "a reverse-strand frame has start > end (PROMER sign convention); the reference coordinates reverse for the reverse reference frame");
        Assert.That(FormatPromerDelta(fwd, "r.fa", "q.fa"), Does.StartWith($"r.fa q.fa\nPROMER\n>r q {dna.Length} {dna.Length}\n1 {dna.Length} 1 {dna.Length} 0 0 0\n0\n2 76 2 76 0 0 0\n0\n"));
    }

    [Test]
    public void FormatPromerClusters_Layout()
    {
        const string dna = "ATGGCTAAAGAACTGCGTAACGTTGACCAGTTCATCGGTCACTGGAAAGGCGATTACCGTAAAGAACTGTTCCACTAC";
        var cl = FindPromerClusters(new[] { ("r", dna) }, new[] { ("q", dna) });
        string text = FormatPromerClusters(cl, "r.fa", "q.fa");
        Assert.That(text, Does.StartWith($"r.fa q.fa\nPROMER\n>r q {dna.Length} {dna.Length}\n 1  1\n"));
        Assert.That(text, Does.Contain($"       1        1 {(dna.Length / 3 * 3).ToString(CultureInfo.InvariantCulture),6}      -      -\n"));
    }

    [Test]
    public void PromerOptions_AreValidated()
    {
        var r = new[] { ("r", "ATGATGATGATG") };
        Assert.Throws<ArgumentOutOfRangeException>(() => FindPromerAnchors(r, r, new PromerOptions { MinMatch = 1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerAlign(r, r, new PromerOptions { Matrix = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerAlign(r, r, new PromerOptions { Matrix = 4 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerAlign(r, r, new PromerOptions { BreakLength = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => PromerAlign(r, r, new PromerOptions { BreakLength = 10001 }));
        Assert.Throws<ArgumentException>(() => PromerAlign(r, r, new PromerOptions { UniqueInBoth = true, MaxMatch = true }));
        Assert.Throws<ArgumentException>(() => PromerAlign(new[] { ("a", "ATG"), ("a", "ATG") }, r));
        Assert.Throws<ArgumentException>(() => PromerAlign(new[] { ("  ", "ATG") }, r));
        Assert.That(PromerAlign(Array.Empty<(string, string)>(), r), Is.Empty);
        Assert.That(PromerAlign(r, Array.Empty<(string, string)>()), Is.Empty);
    }
}
