// ASSEMBLY-DBG-001 R2-WP4 (A19-14) — Velvet read-consecutive arcs (AssembleDeBruijn arcsFromReadAdjacencyOnly)
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R2-WP4 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 preGraphConstruction.c (connectPreNodes / connectPreNodeToTheNext -> createPreArc_pg along each read),
//         concatenatedPreGraph.c (node merge), graphStats.c (-cov_cutoff). Zerbino & Birney 2008, Genome Res 18:821.
// Oracle: tools/review/oracles/B10/dbg_read_arcs_oracle.py (independent node-centric transcription), 400 simulated read sets
//         (repeats, both strands, k-mer-length / short reads, errors, -cov_cutoff) embedded as TestData/Assembly/dbg_read_arcs_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ReadArcs_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("dbg_read_arcs_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Reads(JsonElement row) => row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();

    private static AssemblyResult Run(IReadOnlyList<string> reads, int k, bool dbl, double cut = 0, bool arcs = true, bool clean = false) =>
        AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: k, MinContigLength: 1), dbl,
            clipTips: clean, coverageCutoff: cut, removeBubbles: clean, arcsFromReadAdjacencyOnly: arcs);

    [Test]
    public void ReadArcs_MatchIndependentVelvetOracle_400Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        foreach (var row in rows)
        {
            var got = Run(Reads(row), row.GetProperty("k").GetInt32(), row.GetProperty("dbl").GetBoolean(), row.GetProperty("cut").GetInt32());
            var want = row.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).OrderBy(s => s, StringComparer.Ordinal).ToList();
            Assert.That(got.Contigs.OrderBy(s => s, StringComparer.Ordinal).ToList(), Is.EqualTo(want),
                $"k={row.GetProperty("k").GetInt32()} dbl={row.GetProperty("dbl").GetBoolean()} cut={row.GetProperty("cut").GetInt32()} reads={string.Join(",", Reads(row))}");
        }
    }

    [Test]
    public void KmerLengthReads_OverlappingByKMinus1_AreNotJoined_ButAreInTheOverlapGraph()
    {
        // Two reads of exactly k = 4 bases that overlap by k-1 = 3: no read spans the (k+1)-mer ACGTT.
        var reads = new[] { "ACGT", "CGTT" };
        var p = new AssemblyParameters(KmerSize: 4, MinContigLength: 1);
        Assert.That(AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false).Contigs, Is.EqualTo(new[] { "ACGTT" }));
        var velvet = AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false).Contigs;
        Assert.That(velvet.OrderBy(s => s, StringComparer.Ordinal), Is.EqualTo(new[] { "ACGT", "CGTT" }));
    }

    [Test]
    public void ReadsOverlappingByK_AreJoined()
    {
        var reads = new[] { "ACGTA", "CGTAC" }; // each read spans one arc (ACGT->CGTA, CGTA->GTAC); they share the k-mer CGTA
        var p = new AssemblyParameters(KmerSize: 4, MinContigLength: 1);
        var got = AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: true).Contigs;
        // read 1 spans ACGT->CGTA, read 2 spans CGTA->GTAC; the shared k-mer CGTA joins them
        Assert.That(got, Is.EqualTo(new[] { "ACGTAC" }));
    }

    private static bool DistinctOnBothStrands(string g, int len)
    {
        string rc = new(g.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
        var all = Enumerable.Range(0, g.Length - len + 1).SelectMany(i => new[] { g.Substring(i, len), rc.Substring(i, len) }).ToList();
        return all.Distinct().Count() == all.Count;
    }

    [Test]
    public void FullWindowReads_GiveTheSameContigsAsTheOverlapGraph_WithCleaningOn()
    {
        // Every (k+1)-window of the genome as a read: all (k-1)-overlaps are read-consecutive, so both arc rules agree,
        // also through tip clipping, Tour Bus and the coverage cut-off.
        var rng = new Random(7);
        for (int t = 0; t < 40; t++)
        {
            int k = new[] { 10, 12, 14 }[t % 3];
            string g;
            do
            {
                g = string.Concat(Enumerable.Range(0, 90 + t).Select(_ => "ACGT"[rng.Next(4)]));
            }
            while (!DistinctOnBothStrands(g, k - 1)); // distinct (k-1)-mers on both strands: every (k-1)-overlap is read-consecutive
            var reads = new List<string>();
            for (int i = 0; i + k + 1 <= g.Length; i++)
                reads.Add(g.Substring(i, k + 1));
            var p = new AssemblyParameters(KmerSize: k, MinContigLength: 1);
            foreach (bool dbl in new[] { true, false })
            {
                var a = AssembleDeBruijn(reads, p, dbl, coverageCutoff: t % 2, arcsFromReadAdjacencyOnly: false);
                var b = AssembleDeBruijn(reads, p, dbl, coverageCutoff: t % 2);
                Assert.That(b.Contigs.OrderBy(s => s, StringComparer.Ordinal), Is.EqualTo(a.Contigs.OrderBy(s => s, StringComparer.Ordinal)));
            }
        }
    }

    [Test]
    public void ReadArcs_ContigsAreSubstringsOfTheGenome_WithCleaningOn()
    {
        // Error-free reads of a repeat-free genome: whatever the cleaning removes, every contig is genomic (either strand).
        var rng = new Random(11);
        for (int t = 0; t < 30; t++)
        {
            string g;
            do
            {
                g = string.Concat(Enumerable.Range(0, 200).Select(_ => "ACGT"[rng.Next(4)]));
            }
            while (!DistinctOnBothStrands(g, 12)); // no palindromic k-mer (even k) that would join the two strands
            var reads = Enumerable.Range(0, 60).Select(_ => g.Substring(rng.Next(0, 160), 40)).ToList();
            string rcg = new(g.Reverse().Select(c => "TGCA"["ACGT".IndexOf(c)]).ToArray());
            var res = Run(reads, 12, true, 0, arcs: true, clean: true); // even k: no self-complementary (k-1)-mer, so no hairpin joins the strands
            Assert.That(res.Contigs, Is.Not.Empty);
            foreach (string c in res.Contigs)
                Assert.That(g.Contains(c) || rcg.Contains(c), Is.True, $"t={t} contig={c} genome={g}");
        }
    }

    // R3-WP2 (A20-1): the default is Velvet's read-consecutive arcs (connectPreNodes); the textbook k-mer-composition graph
    // is the explicit arcsFromReadAdjacencyOnly: false mode / AssembleDeBruijnFromKmerComposition.
    // Oracle: dbg_read_arcs_oracle.py (ReadArcs_MatchIndependentVelvetOracle_400Cases runs the default); reference arcs
    // for reads ACGT, CGTT (k=4): Velvet gives {ACGT, CGTT} (no read spans ACGTT), the Rosalind BA3M graph gives ACGTT.
    [Test]
    public void ReadArcs_IsTheDefault_AndTheKmerCompositionModeGivesTheTextbookGraph()
    {
        var reads = new[] { "ACGT", "CGTT" };
        var p = new AssemblyParameters(KmerSize: 4, MinContigLength: 1);
        var byDefault = AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false).Contigs;
        Assert.That(byDefault, Is.EqualTo(AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: true).Contigs));
        Assert.That(byDefault.OrderBy(s => s, StringComparer.Ordinal), Is.EqualTo(new[] { "ACGT", "CGTT" }));
        Assert.That(AssembleDeBruijnFromKmerComposition(reads, p).Contigs, Is.EqualTo(new[] { "ACGTT" }));
        Assert.That(AssembleDeBruijn(reads, p, false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false).Contigs, Is.EqualTo(new[] { "ACGTT" }));
    }

    [Test]
    public void KmerComposition_RosalindBA3M_Example()
    {
        // Rosalind BA3K/BA3M sample 3-mer composition (reads of length k; the library works on distinct k-mers, so the duplicate ATG of the Rosalind listing is one edge) -> contigs.
        var kmers = new[] { "ATG", "TGT", "TGG", "CAT", "GGA", "GAT", "AGA" };
        var p = new AssemblyParameters(KmerSize: 3, MinContigLength: 1);
        var got = AssembleDeBruijnFromKmerComposition(kmers, p).Contigs.OrderBy(s => s, StringComparer.Ordinal).ToList();
        Assert.That(got, Is.EqualTo(new[] { "AGA", "ATG", "CAT", "GAT", "TGGA", "TGT" }));
    }
}
