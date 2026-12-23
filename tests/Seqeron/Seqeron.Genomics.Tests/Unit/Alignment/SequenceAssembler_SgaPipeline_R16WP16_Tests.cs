// ASSEMBLY-STRINGGRAPH-001 R16-WP16 (F1500-F1509) — AssembleStringGraph(reads) is the real SGA pipeline: sga preprocess -p 0, sga overlap (ED record order = the hits order
// of FindOverlapsFmIndex) and sga assemble (AssembleSgaAsqg: vertex hash order, assemble() step order, contig-N naming and strand).
// Sources opened (as text, jts/sga master / v0.10.15): SGA/preprocess.cpp (upper-case, ambiguous bases, --min-length 40), SGA/overlap.cpp (main, convertHitsToASQG),
//   SGA/OverlapCommon.cpp (parseHitsString: skip when the first id is ordinally lower, skip containments of reversed queries), Algorithm/OverlapAlgorithm.cpp (overlapRead:
//   reads shorter than -m return at once; overlapReadExact / overlapReadInexact block list order; terminateContainedBlocks uses m_pBWT / m_pRevBWT),
//   Algorithm/OverlapBlock.cpp (toOverlap), StringGraph/GraphSearchTree.h (buildWalksContainingVertex: std::set of node pointers).
// Oracle: tools/review/oracles/B10/sga_pipeline_real_oracle.py (real apt sga 0.10.15, one thread): raw reads -> reads.pp.asqg, -contigs.fa, -variants.fa, -graph.asqg.

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaPipeline_R16WP16_Tests
{
    private static List<string> Reads(System.Text.Json.JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(e => e.GetString()!).ToList();

    private static List<SgaRead> Named(System.Text.Json.JsonElement row)
        => Reads(row).Select((s, i) => new SgaRead("r" + i, s)).ToList();

    private static string StripInput(string asqg) => System.Text.RegularExpressions.Regex.Replace(asqg, "\tIN:Z:[^\t\n]*", "");

    private static AssemblyParameters Params(System.Text.Json.JsonElement row)
        => new(row.GetProperty("minOverlap").GetInt32(), 1.0 - row.GetProperty("errorRate").GetDouble(), null, null);

    /// <summary>sga overlap: the whole ASQG (header, VT incl. SS flags, every ED in the real record order) equals the real file on every case, exact and -e inexact.</summary>
    [Test]
    public void SgaOverlapAsqg_EqualsRealSgaOverlap_RecordForRecord()
    {
        int cases = 0, inexact = 0, dropped = 0, substrings = 0;
        foreach (var row in OracleData.ReadRows("sga_pipeline_real_oracle.jsonl"))
        {
            string name = row.GetProperty("name").GetString()!;
            var pp = SgaPreprocess(Named(row));
            double e = row.GetProperty("errorRate").GetDouble();
            string got = SgaOverlapAsqg(pp, row.GetProperty("minOverlap").GetInt32(), e);
            Assert.That(StripInput(got), Is.EqualTo(StripInput(row.GetProperty("asqg").GetString()!)), name);
            cases++;
            if (e > 0) inexact++;
            if (pp.Count < Reads(row).Count) dropped++;
            if (got.Contains("SS:i:1")) substrings++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(40));
        Assert.That(inexact, Is.GreaterThanOrEqualTo(8), "the corpus must contain -e overlaps");
        Assert.That(dropped, Is.GreaterThan(0), "the corpus must contain reads dropped by sga preprocess");
        Assert.That(substrings, Is.GreaterThan(0), "the corpus must contain substring reads (SS:i:1)");
    }

    /// <summary>The default of AssembleStringGraph: contigs (order, strand), variants and the final graph of the real sga assemble, byte for byte, from raw reads.</summary>
    [Test]
    public void AssembleStringGraph_Default_EqualsRealSga_PreprocessOverlapAssemble()
    {
        int cases = 0, multi = 0, withVariants = 0;
        foreach (var row in OracleData.ReadRows("sga_pipeline_real_oracle.jsonl"))
        {
            string name = row.GetProperty("name").GetString()!;
            var sga = AssembleSgaStringGraph(Reads(row), Params(row));
            Assert.That(sga.Sga.ContigsFasta, Is.EqualTo(row.GetProperty("contigs").GetString()), name + " contigs");
            Assert.That(sga.Sga.VariantsFasta, Is.EqualTo(row.GetProperty("variants").GetString()), name + " variants");
            Assert.That(sga.Sga.GraphAsqg, Is.EqualTo(row.GetProperty("graph").GetString()), name + " graph");

            var viaDefault = AssembleStringGraph(Reads(row), Params(row));
            Assert.That(viaDefault.Contigs, Is.EqualTo(sga.Result.Contigs), name + " AssembleStringGraph default = SGA route");
            cases++;
            if (sga.Sga.Contigs.Count > 1) multi++;
            if (sga.Sga.VariantsFasta.Length > 0) withVariants++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(40));
        Assert.That(multi, Is.GreaterThanOrEqualTo(15));
        Assert.That(withVariants, Is.GreaterThanOrEqualTo(8));
    }

    [Test]
    public void SgaPreprocess_UppercasesAndDropsShortAndAmbiguousReads_KeepsIdsAndOrder()
    {
        string ok = "acgtacgtacgtagctagctagctagctagcatcgatcgatcgatcgtagc";            // 52 bases, lower case
        string withN = "ACGTNCGTACGTAGCTAGCTAGCTAGCTAGCATCGATCGATCGATCGTAGC";
        string shortRead = "ACGTAGCTAGCTAGC";
        string exactly40 = new string('A', 20) + new string('C', 20);
        var kept = SgaPreprocess(new[] { new SgaRead("a", ok), new SgaRead("b", withN), new SgaRead("c", shortRead), new SgaRead("d", exactly40), new SgaRead("e", new string('A', 39)) });
        Assert.That(kept.Select(r => r.Id), Is.EqualTo(new[] { "a", "d" }));
        Assert.That(kept[0].Sequence, Is.EqualTo(ok.ToUpperInvariant()));
        Assert.That(SgaPreprocess(new[] { new SgaRead("x", "ACGTACGTAC") }, minLength: 10), Has.Count.EqualTo(1));
        Assert.Throws<ArgumentNullException>(() => SgaPreprocess(null!));
    }

    [Test]
    public void SgaOverlapAsqg_SmallKnownCase_HeaderVertexAndEdgeRecords()
    {
        // two 60-base reads overlapping by 45 on the same strand, and one read that is the reverse complement of the second
        var rng = new Random(5);
        string g = new(Enumerable.Range(0, 75).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = g[..60], b = g[15..];
        string text = SgaOverlapAsqg(new[] { new SgaRead("r1", a), new SgaRead("r0", b) }, 45);
        var lines = text.TrimEnd('\n').Split('\n');
        Assert.That(lines[0], Is.EqualTo("HT\tVN:i:1\tER:f:0\tOL:i:45\tIN:Z:reads.pp.fa\tCN:i:1\tTE:i:0"));
        Assert.That(lines[1], Is.EqualTo("VT\tr1\t" + a + "\tSS:i:0"));
        Assert.That(lines[2], Is.EqualTo("VT\tr0\t" + b + "\tSS:i:0"));
        // the record is written once, from the read whose id is not ordinally lower (r1 > r0): r1 suffix 15..59 = r0 prefix 0..44
        Assert.That(lines[3], Is.EqualTo("ED\tr1 r0 15 59 60 0 44 60 0 0"));
        Assert.That(lines, Has.Length.EqualTo(4));

        // the same overlap between a and the reverse complement of b is found through the reverse strand: both reads of the pair flip (isReverse 1)
        string rb = ReverseComplementForTest(b);
        string rcText = SgaOverlapAsqg(new[] { new SgaRead("r1", a), new SgaRead("r0", rb) }, 45);
        Assert.That(rcText.TrimEnd('\n').Split('\n').Single(l => l.StartsWith("ED")), Does.EndWith(" 1 0"));
    }

    private static string ReverseComplementForTest(string s)
        => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    /// <summary>Real inexact (-e) search: a read and the reverse complement of a read with one mismatch are a containment found on BOTH strands (F1500: terminateContainedBlocks must use the class BWTs, not the swapped arguments).</summary>
    [Test]
    public void FindOverlapsFmIndex_Inexact_ReverseComplementContainmentIsFoundFromBothQueryStrands()
    {
        var rng = new Random(11);
        string r = new(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string other = new(Enumerable.Range(0, 100).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string rc = ReverseComplementForTest(r);
        var res = FindOverlapsFmIndex(new[] { r, rc, other }, 45, 0.02, new FmOverlapOptions { IrreducibleOnly = true });
        var hits = res.Hits!.Where(h => h.Query == 0 && h.Target == 1).ToList();
        Assert.That(hits.Select(h => (h.QueryRev, h.TargetRev)), Is.EquivalentTo(new[] { (true, false), (false, true) }));
        Assert.That(hits.All(h => h.OverlapLength == 100 && h.Differences == 0), Is.True);
        // exact mode reports the same pair of hits
        var exact = FindOverlapsFmIndex(new[] { r, rc, other }, 45, 0.0, new FmOverlapOptions { IrreducibleOnly = true });
        Assert.That(exact.Hits!.Where(h => h.Query == 0 && h.Target == 1).Select(h => (h.QueryRev, h.TargetRev)), Is.EquivalentTo(new[] { (true, false), (false, true) }));
    }

    [Test]
    public void FindOverlapsFmIndex_Hits_ListEveryBlockEntryInOrder_ReadShorterThanMinOverlapIsSkipped()
    {
        var rng = new Random(3);
        string g = new(Enumerable.Range(0, 140).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = g[..80], b = g[40..120], c = g[70..];
        var res = FindOverlapsFmIndex(new[] { a, b, c, g[..25] }, 30, 0.0, new FmOverlapOptions { IrreducibleOnly = true });
        Assert.That(res.Hits!.Any(h => h.Query == 3), Is.False, "a read shorter than -m returns at once (OverlapAlgorithm::overlapRead)");
        Assert.That(res.Hits!.Where(h => h.Query == 0 && !h.QueryRev && !h.TargetRev).Select(h => (h.Target, h.OverlapLength)), Is.EquivalentTo(new[] { (1, 40) }));
        Assert.That(res.IsSubstring[3], Is.False, "no substring check for a read shorter than -m");
    }

    [Test]
    public void AssembleStringGraph_DefaultLayoutIsSga_ExplicitCompactUnitigKeepsTheOldRoute()
    {
        Assert.That(new StringGraphOptions().Layout, Is.Null);
        var rng = new Random(21);
        string g = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i + 100 <= 400; i += 25) reads.Add(g.Substring(i, 100));
        var p = new AssemblyParameters(45, 1.0, null, null);
        var sga = AssembleStringGraph(reads, p);
        var compact = AssembleStringGraph(reads, p, options: new StringGraphOptions { Layout = StringGraphLayout.CompactUnitig });
        Assert.Multiple(() =>
        {
            Assert.That(sga.Contigs, Has.Count.EqualTo(1));
            Assert.That(sga.Contigs[0] == g || sga.Contigs[0] == ReverseComplementForTest(g), Is.True);
            Assert.That(compact.Contigs, Has.Count.EqualTo(1));
            Assert.That(compact.Contigs[0], Is.EqualTo(string.CompareOrdinal(g, ReverseComplementForTest(g)) <= 0 ? g : ReverseComplementForTest(g)), "compact route: the ordinally smaller strand");
            Assert.That(AssembleSgaStringGraph(reads, p).Sga.Contigs[0].Id, Is.EqualTo("contig-0"));
        });
    }

    [Test]
    public void AssembleStringGraph_SingleStrandAndGapped_FallBackToCompactUnitig_ExplicitSgaThrows()
    {
        var rng = new Random(22);
        string g = new(Enumerable.Range(0, 300).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new[] { g[..150], g[100..250], g[150..] };
        var p = new AssemblyParameters(45, 1.0, null, null);
        Assert.That(AssembleStringGraph(reads, p, includeReverseComplement: false).Contigs, Is.EqualTo(new[] { g }));
        Assert.That(AssembleStringGraph(reads, new AssemblyParameters(20, 0.95, null, null), allowIndels: true).Contigs, Has.Count.EqualTo(1));
        var sga = new StringGraphOptions { Layout = StringGraphLayout.Sga };
        Assert.Throws<ArgumentException>(() => AssembleStringGraph(reads, p, includeReverseComplement: false, options: sga));
        Assert.Throws<ArgumentException>(() => AssembleStringGraph(reads, p, allowIndels: true, options: sga));
        Assert.Throws<ArgumentException>(() => AssembleSgaStringGraph(reads, p, new StringGraphOptions { Layout = StringGraphLayout.CompactUnitig }));
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_OptionsWithoutAnSgaSwitch_MustKeepTheirDefaults()
    {
        var reads = new[] { new string('A', 50), new string('C', 50) };
        foreach (var o in new[]
        {
            new StringGraphOptions { Fuzz = 5 }, new StringGraphOptions { MaxBubbleWalks = 4 }, new StringGraphOptions { MaxBubbleDistance = 100 },
            new StringGraphOptions { CumulativeIndelLength = false }, new StringGraphOptions { RemoveDuplicateEdges = false },
        })
            Assert.Throws<ArgumentException>(() => AssembleStringGraph(reads, options: o), "no switch in sga assemble");
        Assert.DoesNotThrow(() => AssembleStringGraph(reads, options: new StringGraphOptions { MinTipLength = 100, TipRounds = 2, BubbleRounds = 1, MaxEdges = 50, SmallRepeatResolveLength = 20 }));
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_ReadIds_AreTheVertexKeys_AndAreValidated()
    {
        var rng = new Random(23);
        string g = new(Enumerable.Range(0, 600).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i + 100 <= 600; i += 40) reads.Add(g.Substring(i, 100));
        var p = new AssemblyParameters(45, 1.0, null, null);
        var ids = reads.Select((_, i) => "read/" + i).ToList();
        var named = AssembleSgaStringGraph(reads, p, new StringGraphOptions { ReadIds = ids });
        Assert.That(named.Asqg, Does.Contain("VT\tread/0\t"));
        Assert.That(named.Sga.Contigs[0].Sequence, Is.EqualTo(AssembleSgaStringGraph(reads, p).Sga.Contigs[0].Sequence).Or.EqualTo(ReverseComplementForTest(AssembleSgaStringGraph(reads, p).Sga.Contigs[0].Sequence)));
        Assert.Throws<ArgumentException>(() => AssembleSgaStringGraph(reads, p, new StringGraphOptions { ReadIds = ids.Take(3).ToList() }));
        Assert.Throws<ArgumentException>(() => AssembleSgaStringGraph(reads, p, new StringGraphOptions { ReadIds = reads.Select(_ => "same").ToList() }));
        Assert.Throws<ArgumentException>(() => AssembleSgaStringGraph(reads, p, new StringGraphOptions { ReadIds = reads.Select(_ => "").ToList() }));
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_EmptyShortAndAmbiguousInputs()
    {
        Assert.That(AssembleStringGraph(Array.Empty<string>()).Contigs, Is.Empty);
        Assert.That(AssembleSgaStringGraph(Array.Empty<string>()).Sga.Contigs, Is.Empty);
        var none = AssembleStringGraph(new[] { "ACGTACGT", "ACGTNCGTACGTACGTACGTACGTACGTACGTACGTACGTACGT" });
        Assert.That(none.Contigs, Is.Empty, "reads shorter than 40 or with an ambiguous base are dropped by sga preprocess");
        Assert.That(none.TotalReads, Is.EqualTo(2));
        string read = "ACGTTGCAAGCTTCGATCGGATCCAGTTAGCCTAGGATTCGA";   // 42 bases, no overlap partner: one contig, no minimum contig length
        var noTips = new StringGraphOptions { MinTipLength = 0 };
        var dup = new[] { read, "acgttgcaagcttcgatcggatccagttagcctaggattcga" };
        Assert.That(AssembleStringGraph(dup, new AssemblyParameters(30, 1.0, null, null), options: noTips).Contigs, Has.Count.EqualTo(1), "real sga -m 30: an identical (lower-case) duplicate is a containment edge");
        Assert.That(AssembleStringGraph(dup, options: noTips).Contigs, Has.Count.EqualTo(2), "real sga -m 45: reads shorter than -m are not searched at all, both stay (two contig-N of 42 bases)");
        Assert.That(AssembleStringGraph(new[] { read, read.ToLowerInvariant() }).Contigs, Is.Empty, "the default -l 300 removes an island shorter than 300 bases");
        Assert.That(AssembleStringGraph(new[] { read }, new AssemblyParameters(MinContigLength: 100), options: noTips).Contigs, Is.Empty);
        Assert.Throws<ArgumentException>(() => AssembleStringGraph(new string[] { read, null! }));
    }

    [Test]
    public void AssembleStringGraph_SgaRoute_SummaryAndStats()
    {
        var row = OracleData.ReadRows("sga_pipeline_real_oracle.jsonl").First(r => r.GetProperty("variants").GetString()!.Length > 0);
        var (res, sum) = AssembleStringGraphWithSummary(Reads(row), Params(row));
        var sga = AssembleSgaStringGraph(Reads(row), Params(row));
        Assert.Multiple(() =>
        {
            Assert.That(res.TotalReads, Is.EqualTo(Reads(row).Count));
            Assert.That(res.AssembledReads, Is.InRange(0, res.TotalReads));
            Assert.That(res.Contigs, Is.EqualTo(sga.Sga.Contigs.Select(c => c.Sequence).ToList()));
            Assert.That(sum.Unitigs, Is.EqualTo(sga.Sga.Contigs.Count));
            Assert.That(sum.Bubbles, Is.GreaterThan(0));
            Assert.That(sum.BubbleReads, Is.GreaterThan(0));
            Assert.That(sum.Reads, Is.EqualTo(Reads(row).Count));
        });
    }

    /// <summary>B14: real <c>sga filter -t 1</c> (apt 0.10.15): the reads that pass, the discarded reads in discard order with their seqrank, for every flag combination of the corpus; which of several
    /// identical reads is kept is the first in input order (with more threads the claim order depends on thread timing; the one-thread run is the reference).</summary>
    [Test]
    public void SgaFilterReads_EqualsRealSgaFilter_OneThread_PassedAndDiscardedIds()
    {
        int cases = 0, duplicates = 0, kmers = 0;
        foreach (var row in OracleData.ReadRows("sga_filter_real_oracle.jsonl"))
        {
            var reads = row.GetProperty("reads").EnumerateArray().Select((e, i) => new SgaFilterInput("r" + i, e.GetString()!)).ToList();
            var flags = row.GetProperty("flags").EnumerateArray().Select(e => e.GetString()!).ToHashSet();
            var opt = new SgaFilterOptions(row.GetProperty("k").GetInt32(), row.GetProperty("x").GetInt32(), !flags.Contains("--no-kmer-check"), flags.Contains("--kmer-both-strand"),
                !flags.Contains("--no-duplicate-check"), flags.Contains("--substring-only"), flags.Contains("--homopolymer-check"), flags.Contains("--low-complexity-check"));
            var got = SgaFilterReads(reads, opt);
            string name = row.GetProperty("name").GetString()!;
            Assert.That(got.Reads.Where(r => r.Passed).Select(r => r.Id), Is.EqualTo(row.GetProperty("passed").EnumerateArray().Select(e => e.GetString()!)), name + " passed");
            Assert.That(got.Reads.Where(r => !r.Passed).Select(r => r.Id + ",seqrank=" + r.Rank), Is.EqualTo(row.GetProperty("discarded").EnumerateArray().Select(e => e.GetString()!)), name + " discarded");
            cases++;
            duplicates += got.FailedDuplicate;
            kmers += got.FailedKmer;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(30));
        Assert.That(duplicates, Is.GreaterThan(50));
        Assert.That(kmers, Is.GreaterThan(50));
    }

    /// <summary>A23-11 f: the vertex order of ProcessSgaAsqg / SgaGraphOptions is the real hash order by default; hashOrder = false is the earlier ascending id order.</summary>
    [Test]
    public void ProcessSgaAsqg_DefaultVertexOrder_IsTheSgaHashOrder_AscendingIdOrderIsExplicit()
    {
        Assert.That(new SgaGraphOptions().HashOrder, Is.True);
        var row = OracleData.ReadRows("sga_pipeline_real_oracle.jsonl").First(r => r.GetProperty("contigs").GetString()!.Split('>').Length > 4);
        string asqg = row.GetProperty("asqg").GetString()!;
        int m = row.GetProperty("minOverlap").GetInt32();
        var byDefault = ProcessSgaAsqg(asqg, m, fullAssemble: false, simplify: false, smoothingRounds: 0);
        var ascending = ProcessSgaAsqg(asqg, m, fullAssemble: false, simplify: false, smoothingRounds: 0, hashOrder: false);
        var ids = byDefault.Graph.Vertices.Select(v => v.Id).ToList();
        Assert.That(ascending.Graph.Vertices.Select(v => v.Id), Is.EqualTo(ids.OrderBy(x => x, StringComparer.Ordinal)));
        Assert.That(ids, Is.EquivalentTo(ascending.Graph.Vertices.Select(v => v.Id)));
        Assert.That(ids, Is.Not.EqualTo(ids.OrderBy(x => x, StringComparer.Ordinal).ToList()), "hash order differs from the sorted order");
        Assert.That(AssembleSgaAsqg(asqg, m).ContigsFasta, Is.EqualTo(row.GetProperty("contigs").GetString()));
    }
}
