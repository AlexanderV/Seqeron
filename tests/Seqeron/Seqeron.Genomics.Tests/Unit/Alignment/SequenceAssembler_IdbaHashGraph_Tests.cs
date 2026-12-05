// ASSEMBLY-DBG-001 R4-WP9a — IDBA-UD hash-graph read-adjacency edges, HashAligner + CorrectReads (AssembleDeBruijnMultiK, CorrectReadsIdba)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP9a addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: loneknightpy/idba master (read as text): release/idba_ud.cpp, assembly/assembly_utility.cpp (IterateHashGraph, InsertIterativeKmers,
//         InsertExistKmers, AlignReads, CorrectReads), graph/hash_graph.cpp (+ .h, hash_graph_vertex.h), misc/hash_aligner.h/.cpp;
//         Peng, Leung, Yiu & Chin 2012 Bioinformatics 28:1420.
// Oracle: tools/review/oracles/B10/idba_oracle.py — independent transcription of the C++ data structures (canonical k-mer vertex table,
//         4+4-bit edge masks, strand adaptors, InsertInternalKmers, seed-k-mer HashAligner index), 150 random cases embedded as
//         TestData/Assembly/idba_hashgraph_oracle.jsonl (genomes 300-700 bp with a repeat, reads 50-80 bp from both strands, 0.2-2 % errors,
//         uneven coverage, k series 2-4 sizes).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_IdbaHashGraph_Tests
{
    private static List<JsonElement> ResourceRows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static string Rc(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static string[] Canonical(IEnumerable<string> contigs) =>
        contigs.Select(c => string.CompareOrdinal(c, Rc(c)) <= 0 ? c : Rc(c)).OrderBy(c => c, StringComparer.Ordinal).ToArray();

    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static AssemblyResult RunRow(JsonElement c, bool? correctOverride = null, bool? firstOverride = null, bool edges = true)
    {
        var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
        var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        return AssembleDeBruijnMultiK(
            reads, ks, c.GetProperty("minLen").GetInt32(), c.GetProperty("minSupport").GetInt32(), true, clipTips: false, removeBubbles: false,
            readAdjacencyEdges: edges, correctReads: correctOverride ?? c.GetProperty("correct").GetBoolean(),
            correctionOptions: new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), c.GetProperty("maxMismatch").GetInt32(), c.GetProperty("seed").GetInt32()),
            firstIterationHashGraph: firstOverride ?? c.GetProperty("firstHash").GetBoolean(), minCount: c.GetProperty("minCount").GetInt32());
    }

    [Test]
    public void AssembleDeBruijnMultiK_MatchesIdbaHashGraphOracle()
    {
        int cases = 0, differsFromPlain = 0, corrected = 0, hashFirst = 0;
        foreach (var c in ResourceRows("idba_hashgraph_oracle.jsonl"))
        {
            var expected = c.GetProperty("exp").EnumerateArray().Select(x => x.GetString()!).ToArray();
            Assert.That(Canonical(RunRow(c).Contigs), Is.EqualTo(expected), $"case {cases}");
            if (!Canonical(RunRow(c, false, false).Contigs).SequenceEqual(expected)) differsFromPlain++;
            if (c.GetProperty("correct").GetBoolean()) corrected++;
            if (c.GetProperty("firstHash").GetBoolean()) hashFirst++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(differsFromPlain, Is.GreaterThanOrEqualTo(30), "correction / the hash-graph first iteration change the result in many cases");
        Assert.That(corrected, Is.GreaterThan(60));
        Assert.That(hashFirst, Is.GreaterThan(30));
    }

    [Test]
    public void AssembleDeBruijnMultiK_ReadAdjacencyEdges_DifferFromImplicitOverlapEdges_InSomeOracleCases()
    {
        int differ = 0, cases = 0;
        foreach (var c in ResourceRows("idba_hashgraph_oracle.jsonl"))
        {
            cases++;
            if (!Canonical(RunRow(c).Contigs).SequenceEqual(Canonical(RunRow(c, edges: false).Contigs)))
                differ++;
        }

        Assert.That(differ, Is.GreaterThan(0), $"the edge model is observable in {differ}/{cases} cases");
    }

    [Test]
    public void FirstIterationHashGraph_OverlapNoReadSpans_IsNotAnEdge()
    {
        // k = 9: read 1 ends with the k-mer K, read 2 starts with K[1..] + x: the two k-mers overlap by 8 but no read contains K + x
        var rng = new Random(77);
        string r1 = Rand(rng, 40);
        string r2 = r1[^8..] + (r1[^1] == 'A' ? 'C' : 'A') + Rand(rng, 30);
        var reads = new[] { r1, r2 };
        var implicitModel = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 9, MinContigLength: 0), true, arcsFromReadAdjacencyOnly: false);
        Assert.That(implicitModel.Contigs, Has.Count.EqualTo(1), "(k-1)-overlap model joins the reads");

        var idba = AssembleDeBruijnMultiK(reads, [9], 0, 1, true, firstIterationHashGraph: true, minCount: 1);
        Assert.That(Canonical(idba.Contigs), Is.EqualTo(Canonical(new[] { r1, r2 })), "IDBA hash graph: only read-adjacent k-mers are joined");
    }

    [Test]
    public void FirstIterationHashGraph_MinCount_DropsSingletonKmers()
    {
        string g = Rand(new Random(5), 90);
        var reads = new List<string> { g[..60], g[..60], g[30..] , g[30..] };
        var one = AssembleDeBruijnMultiK(reads, [11], 0, 1, true, firstIterationHashGraph: true, minCount: 1);
        var two = AssembleDeBruijnMultiK(reads, [11], 0, 1, true, firstIterationHashGraph: true, minCount: 3);
        Assert.That(one.TotalLength, Is.GreaterThan(0));
        Assert.That(two.TotalLength, Is.LessThanOrEqualTo(one.TotalLength));
        Assert.That(Canonical(one.Contigs), Is.EqualTo(Canonical(new[] { g })));
    }

    [Test]
    public void AssembleDeBruijnMultiK_SingleStrand_FallsBackToImplicitModel()
    {
        var rng = new Random(11);
        string g = Rand(rng, 200);
        var reads = Enumerable.Range(0, 30).Select(i => g.Substring(i * 5, 50)).ToList();
        var a = AssembleDeBruijnMultiK(reads, [11, 17], 0, 1, false, false, false);
        var b = AssembleDeBruijnMultiK(reads, [11, 17], 0, 1, false, false, false, readAdjacencyEdges: false, correctReads: false);
        Assert.That(a.Contigs, Is.EqualTo(b.Contigs));
    }

    // ------------------------------------------------------------------------------------------------------------
    // CorrectReadsIdba (AlignReads + CorrectReads)
    // ------------------------------------------------------------------------------------------------------------

    private static (string genome, List<string> reads) Simulate(int seed, int len, int readLen, int step, double errorRate, bool reverse)
    {
        var rng = new Random(seed);
        string g = Rand(rng, len);
        var reads = new List<string>();
        for (int s = 0; s + readLen <= len; s += step)
        {
            var chars = g.Substring(s, readLen).ToCharArray();
            for (int p = 0; p < chars.Length; p++)
                if (rng.NextDouble() < errorRate)
                    chars[p] = "ACGT".First(c => c != chars[p]);
            string r = new(chars);
            reads.Add(reverse && rng.Next(2) == 0 ? Rc(r) : r);
        }

        return (g, reads);
    }

    [Test]
    public void CorrectReadsIdba_MatchesHashAlignerCorrectReadsOracle()
    {
        // idba_oracle.py gencorrect: HashAligner (seed index, strand flip, max_records 1) + CorrectReads transcription, 140 cases
        int cases = 0, changed = 0;
        foreach (var c in ResourceRows("idba_correct_oracle.jsonl"))
        {
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var contigs = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var got = CorrectReadsIdba(reads, contigs, c.GetProperty("minContig").GetInt32(),
                new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), c.GetProperty("maxMismatch").GetInt32(),
                    c.GetProperty("seed").GetInt32(), c.GetProperty("minMatch").GetInt32()));
            Assert.That(got.Reads, Is.EqualTo(c.GetProperty("expReads").EnumerateArray().Select(x => x.GetString()!).ToArray()), $"reads {cases}");
            Assert.That(got.Contigs, Is.EqualTo(c.GetProperty("expContigs").EnumerateArray().Select(x => x.GetString()!).ToArray()), $"contigs {cases}");
            if (!got.Reads.SequenceEqual(reads) || !got.Contigs.SequenceEqual(contigs)) changed++;
            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(changed, Is.GreaterThan(100));
    }

    [Test]
    public void EstimateIdbaInsertDistance_MatchesEstimateDistanceOracle()
    {
        // idba_oracle.py genpairs: HashAligner + EstimateDistance (same contig/strand after mate-2 reverse complement) + Histgram::Trim(0.01), 130 cases
        int cases = 0, counted = 0;
        foreach (var c in ResourceRows("idba_insert_oracle.jsonl"))
        {
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var contigs = c.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).ToList();
            var got = EstimateIdbaInsertDistance(reads, contigs, c.GetProperty("minContig").GetInt32(),
                new IdbaCorrectionOptions(c.GetProperty("similar").GetDouble(), 3, c.GetProperty("seed").GetInt32()));
            Assert.That(got.Pairs, Is.EqualTo(c.GetProperty("expPairs").GetInt32()), $"pairs {cases}");
            var m = c.GetProperty("expMean");
            if (m.ValueKind == JsonValueKind.Null)
                Assert.That(double.IsNaN(got.Mean), Is.True, $"mean {cases}");
            else
            {
                Assert.That(got.Mean, Is.EqualTo(m.GetDouble()).Within(1e-9), $"mean {cases}");
                Assert.That(got.StdDev, Is.EqualTo(c.GetProperty("expSd").GetDouble()).Within(1e-9), $"sd {cases}");
                counted++;
            }

            cases++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(120));
        Assert.That(counted, Is.GreaterThan(100));
    }

    [Test]
    public void EstimateIdbaInsertDistance_ValidityRule_AndValidation()
    {
        // no aligned pair -> NaN -> invalid ("invalid insert distance" in idba_ud)
        var none = EstimateIdbaInsertDistance(["ACGTACGTACGTACGTACGTACGT", "TTTTTTTTTTTTTTTTTTTTTTTT"], ["GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"], 0, new IdbaCorrectionOptions(0.95, 3, 12));
        Assert.That(none.IsValid, Is.False);
        Assert.That(none.Pairs, Is.EqualTo(0));

        var rng = new Random(61);
        string g = Rand(rng, 600);
        var reads = new List<string>();
        for (int i = 0; i < 40; i++)
        {
            int s = rng.Next(0, 300);
            reads.Add(g.Substring(s, 50));
            reads.Add(Rc(g.Substring(s + 200 - 50, 50)));
        }

        var d = EstimateIdbaInsertDistance(reads, [g], 100, new IdbaCorrectionOptions(0.95, 3, 20));
        Assert.That(d.Mean, Is.EqualTo(200).Within(1e-9));
        Assert.That(d.StdDev, Is.EqualTo(0).Within(1e-9));
        Assert.That(d.IsValid, Is.True);
        Assert.Throws<ArgumentNullException>(() => EstimateIdbaInsertDistance(null!, [g]));
        Assert.Throws<ArgumentNullException>(() => EstimateIdbaInsertDistance(reads, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => EstimateIdbaInsertDistance(reads, [g], -1));
    }

    [Test]
    public void IdbaCorrectionOptions_DefaultsAreIdbaUdDefaults()
    {
        // idba_ud.cpp IDBAOption(): similar = 0.95, max_mismatch = 3, seed_kmer_size = 30; assembly_utility.h CorrectReads(..., min_match = 4); HashAligner(.., .., 2)
        var o = new IdbaCorrectionOptions();
        Assert.That((o.Similar, o.MaxMismatch, o.SeedKmerSize, o.MinMatch, IdbaCorrectionOptions.SeedStep), Is.EqualTo((0.95, 3, 30, 4, 2)));
    }

    [Test]
    public void CorrectReadsIdba_SubstitutionErrorsInDeepReads_AreCorrectedToTheContig()
    {
        var (g, reads) = Simulate(21, 400, 60, 3, 0.0, false);
        var bad = new List<string>(reads);
        // one substitution in the middle of read 40 (covered by many error-free reads)
        var chars = bad[40].ToCharArray();
        chars[30] = chars[30] == 'A' ? 'C' : 'A';
        bad[40] = new string(chars);

        var result = CorrectReadsIdba(bad, [g], minContigLength: 100, new IdbaCorrectionOptions(0.9, 3, 20));
        Assert.That(result.Reads[40], Is.EqualTo(reads[40]));
        Assert.That(result.Contigs[0], Is.EqualTo(g));
        Assert.That(result.CorrectedBases, Is.EqualTo(1));
        Assert.That(result.CorrectedReads, Is.GreaterThanOrEqualTo(1));
        Assert.That(result.AlignedReads, Is.EqualTo(reads.Count));
    }

    [Test]
    public void CorrectReadsIdba_WrongContigBase_IsReplacedByTheReadConsensus()
    {
        var (g, reads) = Simulate(22, 300, 60, 2, 0.0, true);
        var chars = g.ToCharArray();
        chars[150] = chars[150] == 'G' ? 'T' : 'G';
        var result = CorrectReadsIdba(reads, [new string(chars)], 100, new IdbaCorrectionOptions(0.9, 3, 20));
        Assert.That(result.Contigs[0], Is.EqualTo(g), "the contig error is outvoted > 4:1 by the reads of both strands");
        Assert.That(result.ConfirmedBases, Is.GreaterThan(250));
    }

    [Test]
    public void CorrectReadsIdba_ContigShorterThanMinContig_IsNotIndexed_AndReadsStayUnchanged()
    {
        var (g, reads) = Simulate(23, 150, 60, 5, 0.0, false);
        var result = CorrectReadsIdba(reads, [g], minContigLength: 200, new IdbaCorrectionOptions(0.9, 3, 20));
        Assert.That(result.AlignedReads, Is.EqualTo(0));
        Assert.That(result.Reads, Is.EqualTo(reads));
        Assert.That(result.Contigs[0], Is.EqualTo(g));
    }

    [Test]
    public void CorrectReadsIdba_ReadWithTwoPlacements_IsDiscarded()
    {
        var rng = new Random(31);
        string unit = Rand(rng, 80);
        string contig = Rand(rng, 100) + unit + Rand(rng, 100) + unit + Rand(rng, 100); // exact repeat of 80 bases
        string read = unit[10..70];
        var result = CorrectReadsIdba([read], [contig], 100, new IdbaCorrectionOptions(0.95, 3, 20));
        Assert.That(result.AlignedReads, Is.EqualTo(0), "max_records = 1: a read with two accepted placements is not aligned");
    }

    [Test]
    public void CorrectReadsIdba_MatchThreshold_IsTruncatedSimilarTimesLength()
    {
        // 40-base read, similar 0.95 -> (int)(38.0) = 38 matches needed, i.e. at most 2 mismatches; 3 mismatches do not align
        var rng = new Random(41);
        string contig = Rand(rng, 300);
        string exact = contig.Substring(100, 40);
        string Mutate(string s, params int[] pos)
        {
            var c = s.ToCharArray();
            foreach (int p in pos) c[p] = c[p] == 'A' ? 'C' : 'A';
            return new string(c);
        }

        var o = new IdbaCorrectionOptions(0.95, 3, 16);
        Assert.That(CorrectReadsIdba([Mutate(exact, 3, 20)], [contig], 100, o).AlignedReads, Is.EqualTo(1));
        Assert.That(CorrectReadsIdba([Mutate(exact, 3, 20, 33)], [contig], 100, o).AlignedReads, Is.EqualTo(0));
    }

    [Test]
    public void CorrectReadsIdba_Validation()
    {
        Assert.Throws<ArgumentNullException>(() => CorrectReadsIdba(null!, ["ACGT"]));
        Assert.Throws<ArgumentNullException>(() => CorrectReadsIdba(["ACGT"], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsIdba(["ACGT"], ["ACGT"], -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsIdba(["ACGT"], ["ACGT"], 0, new IdbaCorrectionOptions(Similar: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsIdba(["ACGT"], ["ACGT"], 0, new IdbaCorrectionOptions(Similar: 1.5)));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsIdba(["ACGT"], ["ACGT"], 0, new IdbaCorrectionOptions(MaxMismatch: -1)));
        Assert.Throws<ArgumentOutOfRangeException>(() => CorrectReadsIdba(["ACGT"], ["ACGT"], 0, new IdbaCorrectionOptions(SeedKmerSize: 0)));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [3, 5], 0, 1, minCount: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [3, 5], 0, 1, correctionOptions: new IdbaCorrectionOptions(Similar: 2)));
        var empty = CorrectReadsIdba([], ["ACGT"]);
        Assert.That(empty.AlignedReads, Is.EqualTo(0));
    }

    [Test]
    public void AssembleDeBruijnMultiK_CorrectionIsTheIdentity_OnErrorFreeReads()
    {
        var (_, reads) = Simulate(51, 400, 60, 2, 0.0, true);
        var opts = new IdbaCorrectionOptions(0.9, 3, 20);
        var with = AssembleDeBruijnMultiK(reads, [15, 21, 27], 50, 1, true, false, false, correctionOptions: opts);
        var without = AssembleDeBruijnMultiK(reads, [15, 21, 27], 50, 1, true, false, false, correctReads: false);
        Assert.That(with.Contigs, Is.EqualTo(without.Contigs));
        Assert.That(with.TotalLength, Is.GreaterThan(0));
    }
}
