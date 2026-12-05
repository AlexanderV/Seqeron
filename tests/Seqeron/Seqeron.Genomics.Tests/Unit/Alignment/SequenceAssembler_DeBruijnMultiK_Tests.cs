// ASSEMBLY-DBG-001 R1-WP27b (A2-6b) — IDBA-UD iterative multi-k de Bruijn assembly (AssembleDeBruijnMultiK)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R1-WP27b addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Peng, Leung, Yiu & Chin 2012 Bioinformatics 28:1420 (IDBA-UD); idba_ud.cpp main loop and assembly_utility.cpp
//         IterateHashGraph / InsertIterativeKmers (loneknightpy/idba, read as text).
// Oracle: tools/review/oracles/B10/multik_oracle.py (node-centric k-mer-set transcription of the implicit-edge model, `readAdjacencyEdges: false, correctReads: false`; IDBA's hash-graph edges and CorrectReads: SequenceAssembler_IdbaHashGraph_Tests), 60 random cases embedded as
//         TestData/Assembly/multik_dbg_oracle.jsonl (59 of them differ from the first-k assembly).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnMultiK_Tests
{
    private static IEnumerable<JsonElement> ResourceRows(string name)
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

    private static string[] Canonical(IEnumerable<string> contigs, bool double_) =>
        contigs.Select(c => double_ ? (string.CompareOrdinal(c, Rc(c)) <= 0 ? c : Rc(c)) : c)
            .OrderBy(c => c, StringComparer.Ordinal).ToArray();

    [Test]
    public void AssembleDeBruijnMultiK_MatchesIdbaUdKmerSetOracle()
    {
        int cases = 0, extended = 0;
        foreach (var c in ResourceRows("multik_dbg_oracle.jsonl"))
        {
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var ks = c.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            bool dbl = c.GetProperty("double").GetBoolean();
            var got = AssembleDeBruijnMultiK(reads, ks, c.GetProperty("minLen").GetInt32(), c.GetProperty("minSupport").GetInt32(),
                dbl, clipTips: false, removeBubbles: false, readAdjacencyEdges: false, correctReads: false);
            var expected = c.GetProperty("exp").EnumerateArray().Select(x => x.GetString()!).ToArray();
            Assert.That(Canonical(got.Contigs, dbl), Is.EqualTo(expected), $"case {cases}");
            cases++;
            var single = AssembleDeBruijnMultiK(reads, ks.Take(1).ToList(), c.GetProperty("minLen").GetInt32(), 1, dbl, false, false, readAdjacencyEdges: false, correctReads: false);
            if (!Canonical(single.Contigs, dbl).SequenceEqual(expected)) extended++;
        }

        Assert.That(cases, Is.EqualTo(60));
        Assert.That(extended, Is.GreaterThanOrEqualTo(50), "the iteration changes the first-k assembly in almost every case");
    }

    [Test]
    public void AssembleDeBruijnMultiK_SingleSize_IsAssembleDeBruijn()
    {
        string g = "ATGCGTACGTTAGCCGATAGGCTAACGTTGCAATCGGATCCATGGCAT";
        var reads = new[] { g[..30], g[10..40], g[18..] };
        var multi = AssembleDeBruijnMultiK(reads, [9], 0);
        var plain = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 9, MinContigLength: 0), true, arcsFromReadAdjacencyOnly: false);
        Assert.That(multi.Contigs, Is.EqualTo(plain.Contigs));
        Assert.That((multi.TotalReads, multi.AssembledReads, multi.N50, multi.LongestContig, multi.TotalLength),
            Is.EqualTo((plain.TotalReads, plain.AssembledReads, plain.N50, plain.LongestContig, plain.TotalLength)));
    }

    [Test]
    public void AssembleDeBruijnMultiK_ContigsOfSmallerKAreContained_AndRepeatNeighbourhoodExtends()
    {
        // genome with a 14-base repeat R: at k = 9 the repeat branches the graph, the k = 15 step joins what the reads span
        var rng = new Random(7);
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string r = Rand(14), g = Rand(60) + r + Rand(60) + r + Rand(60);
        var reads = new List<string>();
        for (int s = 0; s + 50 <= g.Length; s += 3) reads.Add(g.Substring(s, 50));
        var k9 = AssembleDeBruijnMultiK(reads, [9], 0, 1, false, false, false);
        var multi = AssembleDeBruijnMultiK(reads, [9, 15, 21], 0, 1, false, false, false);
        Assert.That(multi.Contigs.Count, Is.LessThan(k9.Contigs.Count));
        Assert.That(multi.LongestContig, Is.GreaterThan(k9.LongestContig));
        Assert.That(multi.Contigs.All(c => g.Contains(c)), Is.True, "every contig is a substring of the genome (error-free, forward reads)");
        Assert.That(multi.AssembledReads, Is.EqualTo(reads.Count));
    }

    [Test]
    public void AssembleDeBruijnMultiK_MinSupportDropsLowSupportIterativeKmers()
    {
        var rng = new Random(3);
        string g = new(Enumerable.Range(0, 120).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string> { g[..40], g[30..70], g[60..100], g[80..] }; // each junction is covered once
        var one = AssembleDeBruijnMultiK(reads, [11, 19], 0, 1, false, false, false);
        var two = AssembleDeBruijnMultiK(reads, [11, 19], 0, 2, false, false, false);
        Assert.That(one.Contigs.Count, Is.LessThanOrEqualTo(two.Contigs.Count));
        Assert.That(two.TotalLength, Is.LessThanOrEqualTo(one.TotalLength));
    }

    [Test]
    public void AssembleDeBruijnMultiK_Validation()
    {
        Assert.Throws<ArgumentNullException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], []));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [1, 3]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [5, 5]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [7, 5]));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [3, 5], -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AssembleDeBruijnMultiK(["ACGTACGT"], [3, 5], 0, 0));
        Assert.That(AssembleDeBruijnMultiK([], [3, 5]).Contigs, Is.Empty);
    }
}
