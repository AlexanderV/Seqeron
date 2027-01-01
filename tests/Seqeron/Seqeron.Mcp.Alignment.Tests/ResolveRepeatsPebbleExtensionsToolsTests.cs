using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R4-WP7b/c/d options of <c>resolve_repeats_with_read_pairs</c> / <c>resolve_repeats_with_long_reads</c>: they delegate to SequenceAssembler (oracles: pebble_ext_oracle.py, rockband_oracle.py longcov).</summary>
[TestFixture]
public class ResolveRepeatsPebbleExtensionsToolsTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static (ReadPairDto[] Pairs, string Genome) Library(Random rng, string genome, int count, int ins, int sd, string? forbid = null)
    {
        var pairs = new List<ReadPairDto>();
        while (pairs.Count < count)
        {
            int fl = Math.Max(72, ins + rng.Next(-sd, sd + 1)), st = rng.Next(0, genome.Length - fl + 1);
            string frag = genome.Substring(st, fl);
            string r1 = frag[..36], r2 = Rc(frag)[..36];
            if (forbid is not null && (forbid.Contains(r1) || forbid.Contains(r2))) continue;
            pairs.Add(new ReadPairDto(r1, r2));
        }

        return (pairs.ToArray(), genome);
    }

    // F5701: -max_branch_length / -max_divergence / -max_gap_count reach both entry points
    [Test]
    public void Binding_BubbleOptions_ReachTheCore()
    {
        var rng = new Random(5);
        string left = Rand(rng, 200), right = Rand(rng, 200);
        string a = left + "A" + right, b = left + "C" + right;   // one SNP: a bubble of two 21 bp branches
        var reads = Enumerable.Range(0, (a.Length - 60) / 3).SelectMany(i => new[] { a.Substring(3 * i, 60), a.Substring(3 * i, 60), b.Substring(3 * i, 60) }).ToArray();

        var popped = AlignmentTools.ResolveRepeatsWithLongReads([], 21, 20, shortReads: reads);
        var kept = AlignmentTools.ResolveRepeatsWithLongReads([], 21, 20, shortReads: reads, maxBranchLength: 0);
        var pairsKept = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, 200, 20, 20, extraReads: reads, maxDivergence: 0, maxGapCount: 0);

        Assert.Multiple(() =>
        {
            Assert.That(popped.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLongReads(reads, [], 21, 20)));
            Assert.That(kept.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLongReads(reads, [], 21, 20, maxBranchLength: 0)));
            Assert.That(kept.Contigs, Is.Not.EqualTo(popped.Contigs));
            Assert.That(pairsKept.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 21, 20, maxDivergence: 0, maxGapCount: 0)));
        });
    }

    [Test]
    public void Binding_SecondLibraryAndOptions_DelegateToCore_AndJumpMakesAGap()
    {
        var rng = new Random(23);
        string left = Rand(rng, 330), hole = Rand(rng, 30), right = Rand(rng, 330);
        string genome = left + hole + right;
        // reads that touch the hole are dropped: a coverage hole bridged only by the pairs
        var all = new List<ReadPairDto>();
        while (all.Count < 220)
        {
            int fl = 280 + rng.Next(-20, 21), st = rng.Next(0, genome.Length - fl + 1);
            if (st < left.Length + hole.Length && st + 36 > left.Length) continue;
            if (st + fl - 36 < left.Length + hole.Length && st + fl > left.Length) continue;
            string frag = genome.Substring(st, fl);
            all.Add(new ReadPairDto(frag[..36], Rc(frag)[..36]));
        }

        double cov = all.Count * 2 * 22.0 / genome.Length;
        var plain = AlignmentTools.ResolveRepeatsWithReadPairs(all.ToArray(), 15, 280, 20, cov, scaffolding: false);
        var jumped = AlignmentTools.ResolveRepeatsWithReadPairs(all.ToArray(), 15, 280, 20, cov);
        Assert.That(plain.Contigs.Any(c => c.Contains('N')), Is.False);
        Assert.That(jumped.Contigs.Any(c => c.Contains('N')), Is.True, "-scaffolding yes joins the two nodes with N");

        var reads = all.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var lib = new PebbleLibrary(Enumerable.Range(0, all.Count).Select(i => (2 * i, 2 * i + 1)).ToList(), 280, 20);
        Assert.That(jumped.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [lib], 15, cov)));

        // second library, mate-pair flag, orientation: binding == core
        var (second, _) = Library(rng, genome, 80, 600, 40);
        var secondSame = second.Select(p => new ReadPairDto(Rc(p.Read1), p.Read2)).ToArray();
        var r = AlignmentTools.ResolveRepeatsWithReadPairs(all.ToArray(), 15, 280, 20, cov, pairs2: secondSame, insertLength2: 600, insertStdDev2: 40,
            matePair2: true, sameStrand2: true, singleReadConnections: false);
        var all2 = reads.Concat(secondSame.SelectMany(p => new[] { p.Read1, p.Read2 })).ToList();
        var lib2 = new PebbleLibrary(Enumerable.Range(0, secondSame.Length).Select(i => (reads.Count + 2 * i, reads.Count + 2 * i + 1)).ToList(), 600, 40, true, ReadPairOrientation.SameStrand);
        Assert.That(r.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(all2, [lib, lib2], 15, cov, singleReadConnections: false)));
        // R4-WP13: a second library without an insert length is estimated (Velvet estimateLibraryInsertLength), not rejected; an explicit 0 still is
        Assert.DoesNotThrow(() => AlignmentTools.ResolveRepeatsWithReadPairs(all.ToArray(), 15, 280, 20, cov, pairs2: second));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(all.ToArray(), 15, 280, 20, cov, pairs2: second, insertLength2: -1));
    }

    [Test]
    public void Binding_EstimatedInsertAutoCoverageAndLocalCorrection_DelegateToCore()
    {
        // R4-WP13: omitted insertLength / expectedCoverage = Velvet's estimateLibraryInsertLength / -exp_cov auto; localCorrection = correctGraphLocally
        var rng = new Random(37);
        string genome = Rand(rng, 260) + Rand(rng, 40) + Rand(rng, 260);
        var (pairs, _) = Library(rng, genome, 160, 150, 8);
        var reads = pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var lib = new PebbleLibrary(Enumerable.Range(0, pairs.Length).Select(i => (2 * i, 2 * i + 1)).ToList(), null, null);

        var auto = AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 15);
        Assert.That(auto.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [lib], 15, null)));
        var noLocal = AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 15, localCorrection: false);
        Assert.That(noLocal.Contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [lib], 15, null, localCorrection: false)));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 15, expectedCoverage: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs, 15, insertLength: -1));
    }

    [Test]
    public void Binding_LongReadCleaningOptions_DelegateToCore()
    {
        var rng = new Random(31);
        string genome = Rand(rng, 400);
        var shortReads = new List<string>();
        for (int p = 0; p + 50 <= genome.Length; p += 4) shortReads.Add(genome.Substring(p, 50));
        var longReads = new List<string>();
        for (int p = 0; p + 200 <= genome.Length; p += 25) longReads.Add(genome.Substring(p, 200));
        longReads.Add(Rand(rng, 200));
        double cov = 12;
        var tool = AlignmentTools.ResolveRepeatsWithLongReads(longReads.ToArray(), 15, cov, shortReads.ToArray(), longCoverageCutoff: 1, coverageCutoff: 1, cleanGraph: true);
        var core = SequenceAssembler.ResolveRepeatsWithLongReads(shortReads, longReads, 15, cov, 2, 0, 1, 1, true);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithLongReads(longReads.ToArray(), 15, cov, coverageCutoff: -1));
    }
}
