// Continuation of AssemblyDeBruijnFuzzTests.cs (R16-WP19 C4 file split: broad-fuzz region, unchanged).
using System.Text;

namespace Seqeron.Genomics.Tests.Fuzzing;

public partial class AssemblyDeBruijnFuzzTests
{
    #region BE — Broad fuzz: arbitrary reads × k never crash, always well-formed, always terminate

    [Test]
    [CancelAfter(30_000)]
    public void AssembleDeBruijn_RandomReadsAndK_NeverThrows_WellFormed_Terminates()
    {
        var rng = new Random(143_004);
        for (int trial = 0; trial < 1500; trial++)
        {
            int k = rng.Next(2, 9);
            int count = rng.Next(0, 8);
            // Read lengths straddle k (some shorter → skipped, some longer → contribute k-mers).
            var reads = Enumerable.Range(0, count)
                                  .Select(_ => RandomRead(rng, rng.Next(0, k + 14)))
                                  .ToList();

            var graph = SequenceAssembler.BuildDeBruijnGraph(reads, k);
            EdgeCount(graph).Should().Be(ExpectedEdgeCount(reads, k),
                "INV-02: total edges = total k-mers chopped (reads < k contribute 0, INV-03)");

            var result = SingleStrand(
                reads, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));

            AssertWellFormed(result, reads, k);
            result.TotalReads.Should().Be(count, "TotalReads reflects the input count");
        }
    }

    // Determinism over arbitrary reads: repeated invocation on the SAME input, and on any permutation
    // of the reads, is byte-identical (§5.2 — the graph is built from the sorted distinct k-mer set).
    [Test]
    [CancelAfter(30_000)]
    public void AssembleDeBruijn_ArbitraryReads_FixedInputDeterministic()
    {
        var rng = new Random(143_005);
        for (int trial = 0; trial < 400; trial++)
        {
            int k = rng.Next(2, 7);
            int count = rng.Next(1, 7);
            var reads = Enumerable.Range(0, count)
                                  .Select(_ => RandomRead(rng, rng.Next(0, k + 10)))
                                  .ToList();
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);

            var a = SingleStrand(reads, prm).Contigs;
            var b = SingleStrand(reads, prm).Contigs;
            a.Should().Equal(b, "the same input produces byte-identical contigs (deterministic, §5.2)");
            var permuted = SingleStrand(reads.OrderBy(_ => rng.Next()).ToList(), prm).Contigs;
            permuted.Should().Equal(a, "read order cannot change the distinct k-mer set");
        }
    }

    // Unitigs partition the distinct k-mer set (Chikhi et al. 2016; BA3M: every edge lies on
    // exactly one maximal non-branching path): over all contigs every distinct input k-mer is
    // spelled exactly once and no other k-mer appears.
    [Test]
    [CancelAfter(30_000)]
    public void AssembleDeBruijn_RandomReads_ContigsPartitionDistinctKmers()
    {
        var rng = new Random(143_006);
        for (int trial = 0; trial < 600; trial++)
        {
            int k = rng.Next(2, 9);
            var reads = Enumerable.Range(0, rng.Next(1, 7))
                                  .Select(_ => RandomRead(rng, rng.Next(0, k + 14)))
                                  .ToList();
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);

            var expected = reads.SelectMany(r => Enumerable.Range(0, Math.Max(0, r.Length - k + 1)).Select(i => r.Substring(i, k)))
                                .Distinct().OrderBy(s => s, StringComparer.Ordinal).ToList();
            var spelled = SingleStrand(reads, prm).Contigs
                .SelectMany(c => Enumerable.Range(0, c.Length - k + 1).Select(i => c.Substring(i, k)))
                .OrderBy(s => s, StringComparer.Ordinal).ToList();

            spelled.Should().Equal(expected, "each distinct k-mer lies on exactly one maximal non-branching path");
        }
    }

    // Velvet graph cleaning (R1-WP5, A2-1/A2-2): cleaning only ever removes unitigs, so every k-mer (and, double-stranded,
    // its reverse complement) of a cleaned assembly is a k-mer of the uncleaned one; random cut-offs / tip lengths /
    // strand models / even k never throw and stay deterministic.
    [Test]
    [CancelAfter(60_000)]
    public void AssembleDeBruijn_RandomCleaning_OnlyRemovesKmers_AndIsDeterministic()
    {
        var rng = new Random(143_007);
        for (int trial = 0; trial < 500; trial++)
        {
            int k = rng.Next(2, 10);
            var reads = Enumerable.Range(0, rng.Next(1, 9))
                                  .Select(_ => RandomRead(rng, rng.Next(0, k + 16)))
                                  .ToList();
            bool both = rng.Next(2) == 0;
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            double cutoff = rng.Next(3) == 0 ? 0 : rng.Next(1, 8) / 2.0;

            var full = SequenceAssembler.AssembleDeBruijn(reads, prm, both, clipTips: false, removeBubbles: false, velvethHashLength: false);
            var cleaned = SequenceAssembler.AssembleDeBruijn(reads, prm, both, rng.Next(2) == 0, rng.Next(0, 3 * k), cutoff, rng.Next(2) == 0, velvethHashLength: false);
            var again = SequenceAssembler.AssembleDeBruijn(reads, prm, both, true, velvethHashLength: false);

            var allowed = new HashSet<string>(KmersOf(full.Contigs, k), StringComparer.Ordinal);
            if (both)
                allowed.UnionWith(allowed.ToList().Select(ReverseComplementOf));
            KmersOf(cleaned.Contigs, k).Should().OnlyContain(x => allowed.Contains(x), "cleaning never invents k-mers");
            KmersOf(again.Contigs, k).Should().OnlyContain(x => allowed.Contains(x));
            SequenceAssembler.AssembleDeBruijn(reads, prm, both, true, velvethHashLength: false).Contigs.Should().Equal(again.Contigs, "deterministic");
        }
    }

    private static IEnumerable<string> KmersOf(IEnumerable<string> contigs, int k) =>
        contigs.SelectMany(c => Enumerable.Range(0, Math.Max(0, c.Length - k + 1)).Select(i => c.Substring(i, k)));

    private static string ReverseComplementOf(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    // Ground truth (planted errors): a repeat-free genome (no (k-1)-mer shared by the genome and its reverse complement,
    // so its unitig graph is one path) is tiled by error-free reads, every one present twice and in random orientation,
    // plus one single-substitution copy per tile whose first or last base is wrong (a one-k-mer tip, multiplicity 1 against
    // the true arc's 2). Velvet tip clipping must return exactly the error-free genome (reported as the smaller strand);
    // without clipping the tips stay as extra unitigs.
    [Test]
    [CancelAfter(60_000)]
    public void AssembleDeBruijn_PlantedTips_ClippingRecoversTheErrorFreeGenome()
    {
        var rng = new Random(143_008);
        int recovered = 0;
        for (int trial = 0; trial < 300; trial++)
        {
            int k = new[] { 9, 11, 13 }[rng.Next(3)];
            string genome = RandomRead(rng, rng.Next(70, 140));
            var vertices = Enumerable.Range(0, genome.Length - k + 2).Select(i => genome.Substring(i, k - 1)).ToList();
            var vertexSet = new HashSet<string>(vertices.Concat(vertices.Select(ReverseComplementOf)));
            if (vertexSet.Count != 2 * vertices.Count)
                continue; // not repeat-free (also excludes self-complementary vertices)

            int readLength = rng.Next(k + 6, k + 20);
            var reads = new List<string>();
            var truth = new HashSet<string>(KmersOf(new[] { genome }, k).Concat(KmersOf(new[] { ReverseComplementOf(genome) }, k)));
            int tips = 0;
            var errorVertices = new HashSet<string>();
            var begins = new HashSet<int>();
            for (int start = 0; start < genome.Length; start += rng.Next(2, 6))
            {
                int begin = Math.Min(start, genome.Length - readLength);
                if (!begins.Add(begin))
                    continue;
                string read = genome.Substring(begin, readLength);
                reads.Add(Orient(rng, read));
                reads.Add(Orient(rng, read));

                int pos = rng.Next(2) == 0 ? 0 : readLength - 1;
                char wrong;
                do wrong = "ACGT"[rng.Next(4)]; while (wrong == read[pos]);
                string bad = string.Concat(read.AsSpan(0, pos), wrong.ToString(), read.AsSpan(pos + 1));
                // the erroneous k-mer must be new on both strands, else it would not be a tip
                var erroneous = KmersOf(new[] { bad }, k).Where(x => !truth.Contains(x)).ToList();
                if (erroneous.Count != 1 || erroneous.Any(x => truth.Contains(ReverseComplementOf(x))))
                    continue;
                // Seqeron's arcs are (k-1)-overlaps between unitigs (Velvet's only join consecutive k-mers of a read): a source tip
                // and a sink tip at the same genome vertex would be cross-linked into a tangle that is no tip. Keep the planted
                // errors vertex-disjoint and attached to distinct genome vertices (either strand).
                if (new[] { erroneous[0][..^1], erroneous[0][1..] }.Count(vertexSet.Contains) != 1)
                    continue; // a tip is attached to the genome at exactly one vertex (else it bridges two loci)
                var ends = new[] { erroneous[0][..^1], erroneous[0][1..] }.SelectMany(v => new[] { v, ReverseComplementOf(v) }).ToList();
                if (ends.Any(v => errorVertices.Contains(v)) || ends.Any(v => v == ReverseComplementOf(v)))
                    continue; // (a self-complementary vertex would turn the erroneous k-mer into a hairpin bridge, not a tip)
                errorVertices.UnionWith(ends);  // genome attachment vertices are in `ends` as well: one error per vertex
                reads.Add(Orient(rng, bad));
                tips++;
            }

            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            string expected = string.CompareOrdinal(genome, ReverseComplementOf(genome)) <= 0 ? genome : ReverseComplementOf(genome);
            var clipped = SequenceAssembler.AssembleDeBruijn(reads, prm);
            clipped.Contigs.Should().Equal(new[] { expected }, "tips of one k-mer (< 2k) with multiplicity 1 are clipped; trial " + trial);

            if (tips > 0)
            {
                var unclipped = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false);
                unclipped.Contigs.Count.Should().BeGreaterThan(1, "the unclipped graph keeps the erroneous branches");
            }

            recovered++;
        }

        recovered.Should().BeGreaterThan(100, "enough repeat-free genomes were generated to make the property meaningful");
    }

    // Ground truth (planted bubbles, Velvet Tour Bus): a repeat-free genome (as above) is tiled by error-free reads, each present
    // three times in random orientation; one extra read carries a variant haplotype (1-3 substitutions within 3 bp, the variant
    // k-mers are new on both strands, at least k error-free bases on each side) at multiplicity 1. The variant is a complete
    // bubble of 2k-ish bases with the lower multiplicity, so Velvet's Tour Bus (comparePaths: LCS >= length - 3, divergence 0.3 here (default 0.2),
    // path <= 100 bp) merges it into the genome branch: the result is exactly the error-free genome. Without bubble removal the
    // genome is not recovered.
    [Test]
    [CancelAfter(60_000)]
    public void AssembleDeBruijn_PlantedBubbles_RemovalRecoversTheErrorFreeGenome()
    {
        var rng = new Random(143_009);
        int recovered = 0, explicitRecovered = 0, readOrderRecovered = 0;
        for (int trial = 0; trial < 300; trial++)
        {
            int k = new[] { 9, 11, 13 }[rng.Next(3)];
            string genome = RandomRead(rng, rng.Next(110, 125));
            var vertices = Enumerable.Range(0, genome.Length - k + 2).Select(i => genome.Substring(i, k - 1)).ToList();
            var vertexSet = new HashSet<string>(vertices.Concat(vertices.Select(ReverseComplementOf)));
            if (vertexSet.Count != 2 * vertices.Count)
                continue; // not repeat-free (also excludes self-complementary vertices)

            // both flanks of the bubble at least 2k k-mers long (shorter dead-end flanks are tips and are clipped first)
            int position = rng.Next(3 * k + 4, genome.Length - 3 * k - 8);
            var variant = genome.ToCharArray();
            int substitutions = rng.Next(1, 4);
            var offsets = Enumerable.Range(1, 2).OrderBy(_ => rng.Next()).Take(substitutions - 1).Prepend(0).ToList();
            foreach (int offset in offsets)
            {
                int p = position + offset;
                char wrong;
                do wrong = "ACGT"[rng.Next(4)]; while (wrong == genome[p]);
                variant[p] = wrong;
            }

            string variantGenome = new(variant);
            string variantRead = variantGenome.Substring(position - k - 2, 2 * k + 8);
            var truth = new HashSet<string>(KmersOf(new[] { genome, ReverseComplementOf(genome) }, k));
            var novel = KmersOf(new[] { variantRead }, k).ToList();
            if (novel.Count(x => !truth.Contains(x)) < k || novel.Any(x => !truth.Contains(x) && truth.Contains(ReverseComplementOf(x))))
                continue;
            var reads = new List<string>();
            int readLength = rng.Next(k + 6, k + 20);
            for (int start = 0; start < genome.Length; start += rng.Next(2, 6))
            {
                string read = genome.Substring(Math.Min(start, genome.Length - readLength), readLength);
                for (int copy = 0; copy < 3; copy++)
                    reads.Add(Orient(rng, read));
            }

            reads.Add(Orient(rng, variantRead));
            // Velvet starts the tour bus at the node with the highest outgoing arc multiplicity (ties: arbitrary heap order); extra
            // copies (more than any tiling coverage) of a read ending at the first substitution make the arc into the bubble the heaviest, so the walk starts upstream.
            string anchor = genome.Substring(position - k - 6, k + 7);
            for (int copy = 0; copy < 80; copy++)
                reads.Add(Orient(rng, anchor));
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            string expected = string.CompareOrdinal(genome, ReverseComplementOf(genome)) <= 0 ? genome : ReverseComplementOf(genome);

            // precondition: the uncleaned unitig graph is exactly one simple bubble (flank, two branches, flank); Seqeron's arcs are
            // (k-1)-overlaps, so a variant that also overlaps the genome's other strand would build a larger tangle
            if (SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false).Contigs.Count != 4)
                continue;

            // R4-WP8b: Velvet's extractSequence compares the two branches alone (the join node is not part of the paths): three adjacent substitutions
            // differ in 3 of k + 2 >= 11 characters (0.27 > Velvet's default 0.2), so the divergence limit (-max_divergence) is raised to 0.3 for this property.
            // The unitig-graph model (explicitTourBus: false) always recovers the genome (the invariant of the earlier WPs). Velvet's explicit port does so only when the walk
            // starts upstream of the bubble: the arc into the bubble and its twin arc have the same multiplicity, so which strand starts first is decided by the heap order
            // of the node numbering (pair, +n before -n; Velvet numbers in read order, here by spelling) and updateNodeStatus then marks the twin as done (setNodeStatus), so
            // the bubble is entered from the downstream side, whose join node is already visited: it stays (exactly the four unmerged contigs, never anything else).
            var legacy = SequenceAssembler.AssembleDeBruijn(reads, prm, true, true, 0, 0, false, true, 100, 0.3, 3, true, false);
            legacy.Contigs.Should().Equal(new[] { expected }, "the lower-multiplicity variant branch is merged into the genome (unitig model); trial " + trial);
            // R7-WP2: Velvet's own node numbering (read order, F710) vs the unitig numbering (ordinal spelling) of F545
            var removed = SequenceAssembler.AssembleDeBruijn(reads, prm, true, true, 0, 0, false, true, 100, 0.3, 3, true, true, readOrderNodeNumbering: false);
            var readOrder = SequenceAssembler.AssembleDeBruijn(reads, prm, true, true, 0, 0, false, true, 100, 0.3, 3, true, true, readOrderNodeNumbering: true);
            if (readOrder.Contigs.SequenceEqual(new[] { expected }))
                readOrderRecovered++;
            else
                readOrder.Contigs.OrderBy(c => c, StringComparer.Ordinal).Should().Equal(
                    SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false).Contigs.OrderBy(c => c, StringComparer.Ordinal),
                    "an unmerged bubble stays exactly as the raw graph (read-order numbering); trial " + trial);
            if (removed.Contigs.SequenceEqual(new[] { expected }))
                explicitRecovered++;
            else
                removed.Contigs.OrderBy(c => c, StringComparer.Ordinal).Should().Equal(
                    SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false).Contigs.OrderBy(c => c, StringComparer.Ordinal),
                    "an unmerged bubble stays exactly as the raw graph; trial " + trial);
            SequenceAssembler.AssembleDeBruijn(reads, prm, true, removeBubbles: false).Contigs
                .Should().NotEqual(new[] { expected }, "without the tour bus the variant branch stays (or the short flank is clipped as a tip)");
            recovered++;
        }

        recovered.Should().BeGreaterThan(100, "enough repeat-free genomes were generated to make the property meaningful");
        TestContext.Out.WriteLine($"PlantedBubbles: trials {recovered}, unitig numbering recovered {explicitRecovered}, read-order numbering recovered {readOrderRecovered}");
        explicitRecovered.Should().BeGreaterThan(80, "about half of the bubbles are entered from upstream (123 of 240 for this seed, unitig numbering)");
        readOrderRecovered.Should().BeGreaterThan(200, "with Velvet's read-order numbering the Tour Bus starts upstream of the bubble in every trial (240 of 240 for this seed; the unitig numbering 123)");
    }

    // Tour Bus never invents sequence: on random reads (both strand models, any k, tip clipping on/off, cut-off) the k-mers of
    // the contigs are a subset of the k-mers of the reads (and their reverse complements), the run is deterministic and the
    // paths limit knobs (maxBubbleLength 0 = nothing can merge) give the bubble-free result.
    [Test]
    [CancelAfter(60_000)]
    public void AssembleDeBruijn_RandomBubbleRemoval_OnlyRemovesKmers_AndIsDeterministic()
    {
        var rng = new Random(143_010);
        for (int trial = 0; trial < 500; trial++)
        {
            int k = rng.Next(3, 10);
            var reads = Enumerable.Range(0, rng.Next(2, 10))
                                  .Select(_ => RandomRead(rng, rng.Next(k, k + 18)))
                                  .ToList();
            bool both = rng.Next(2) == 0;
            bool clip = rng.Next(2) == 0;
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            double divergence = new[] { 0.0, 0.2, 0.5, 1.0 }[rng.Next(4)];
            int gaps = rng.Next(0, 6);
            int length = rng.Next(0, 4) == 0 ? rng.Next(0, 30) : 100;

            var raw = SequenceAssembler.AssembleDeBruijn(reads, prm, both, clipTips: false, removeBubbles: false, velvethHashLength: false);
            // R10-WP2 (F812): the default is now Velvet's node graph (velvetNodeContigs), whose contigs may span a re-pointed arc and so contain k-mers no read has;
            // this property is the k-mer route's (explicit false), the node route has its own oracle (SequenceAssembler_VelvetNodeContigs_Tests).
            var bubbles = SequenceAssembler.AssembleDeBruijn(reads, prm, both, clip, 0, 0, false, true, length, divergence, gaps, velvetNodeContigs: false, velvethHashLength: false);
            var again = SequenceAssembler.AssembleDeBruijn(reads, prm, both, clip, 0, 0, false, true, length, divergence, gaps, velvetNodeContigs: false, velvethHashLength: false);
            var allowed = new HashSet<string>(KmersOf(raw.Contigs, k), StringComparer.Ordinal);
            if (both)
                allowed.UnionWith(allowed.ToList().Select(ReverseComplementOf));
            KmersOf(bubbles.Contigs, k).Should().OnlyContain(x => allowed.Contains(x), "bubble removal never invents k-mers");
            again.Contigs.Should().Equal(bubbles.Contigs, "deterministic");

            if (length == 0)
            {
                // nothing fits a zero-length branch: the result is the tip-clipped graph
                var none = SequenceAssembler.AssembleDeBruijn(reads, prm, both, clip, 0, 0, false, false, velvethHashLength: false);
                bubbles.Contigs.Should().Equal(none.Contigs, "maxBubbleLength 0 merges nothing");
            }
        }
    }

    // R4-WP8 (A21-29): Tour Bus on indel / palindromic / equal-coverage bubbles (unequal aligned lengths split nodes, a slow node that is the
    // twin of a fast node folds, equal arrival times go to Velvet's Fibonacci-heap order). Properties: never invents k-mers, deterministic,
    // independent of the order of the reads (nodes are numbered by spelling, not by read order), no exception, with and without a cut-off.
    [Test]
    [CancelAfter(90_000)]
    public void AssembleDeBruijn_IndelAndPalindromeBubbles_VelvetTourBus_IsOrderIndependent_AndOnlyRemovesKmers()
    {
        var rng = new Random(143_540);
        for (int trial = 0; trial < 400; trial++)
        {
            int k = new[] { 5, 7, 9 }[rng.Next(3)];
            string arm = RandomRead(rng, rng.Next(k + 3, k + 12));
            string genome = RandomRead(rng, rng.Next(8, 20)) + arm + RandomRead(rng, rng.Next(0, 3)) + ReverseComplementOf(arm) + RandomRead(rng, rng.Next(8, 20));
            if (rng.Next(2) == 0)
                genome = RandomRead(rng, rng.Next(50, 100));
            int at = rng.Next(k + 2, genome.Length - k - 2);
            string variant = rng.Next(3) switch
            {
                0 => genome.Remove(at, rng.Next(1, 4)),
                1 => genome.Insert(at, RandomRead(rng, rng.Next(1, 4))),
                _ => genome[..at] + (genome[at] == 'A' ? 'C' : 'A') + genome[(at + 1)..],
            };
            int readLength = rng.Next(k + 5, k + 15);
            int depthGenome = rng.Next(2, 6), depthVariant = rng.Next(0, 3) == 0 ? depthGenome : rng.Next(1, 3);
            var reads = new List<string>();
            foreach (var (source, depth) in new[] { (genome, depthGenome), (variant, depthVariant) })
            {
                for (int i = 0; i < Math.Max(1, depth * source.Length / readLength) + 2; i++)
                    reads.Add(Orient(rng, source.Substring(rng.Next(0, Math.Max(1, source.Length - readLength)), Math.Min(readLength, source.Length))));
            }

            bool clip = rng.Next(2) == 0;
            double cutoff = rng.Next(3) == 0 ? 2 : 0;
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            var raw = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false);
            var run = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clip, 0, cutoff, false, true, 100, 0.2, 3, arcsFromReadAdjacencyOnly: false);
            var shuffled = reads.OrderBy(_ => rng.Next()).ToList();
            var again = SequenceAssembler.AssembleDeBruijn(shuffled, prm, true, clip, 0, cutoff, false, true, 100, 0.2, 3, arcsFromReadAdjacencyOnly: false);

            var allowed = new HashSet<string>(KmersOf(raw.Contigs, k), StringComparer.Ordinal);
            allowed.UnionWith(allowed.ToList().Select(ReverseComplementOf));
            KmersOf(run.Contigs, k).Should().OnlyContain(x => allowed.Contains(x), "bubble removal never invents k-mers");
            again.Contigs.OrderBy(c => c, StringComparer.Ordinal).Should().Equal(run.Contigs.OrderBy(c => c, StringComparer.Ordinal), "the Tour Bus order does not depend on the order of the reads");
        }
    }

    // R4-WP8b (A21-29 remainder): the explicit node / arc Tour Bus (Velvet's graph.c arcs, Dijkstra identity swap, empty paths, ticket-list merging, in-run
    // concatenation) on genomes with several SNP / 1-9 base indel variants, both arc models, with and without clipping / cut-off: never throws, deterministic
    // and independent of the read order, never invents a k-mer.
    [Test]
    [CancelAfter(120_000)]
    public void AssembleDeBruijn_ExplicitTourBus_NeverThrows_AndKeepsInputKmers()
    {
        var rng = new Random(143_545);
        for (int trial = 0; trial < 300; trial++)
        {
            int k = new[] { 5, 7, 9, 11 }[rng.Next(4)];
            string genome = RandomRead(rng, rng.Next(60, 140));
            var sources = new List<(string Seq, int Depth)> { (genome, rng.Next(3, 7)) };
            for (int v = 0, variants = rng.Next(1, 4); v < variants; v++)
            {
                string variant = genome;
                for (int edits = rng.Next(1, 4); edits > 0; edits--)
                {
                    int at = rng.Next(k + 1, Math.Max(k + 2, variant.Length - k - 4));
                    variant = rng.Next(3) switch
                    {
                        0 => variant.Remove(at, Math.Min(rng.Next(1, 10), variant.Length - at - 1)),
                        1 => variant.Insert(at, RandomRead(rng, rng.Next(1, 10))),
                        _ => variant[..at] + (variant[at] == 'A' ? 'C' : 'A') + variant[(at + 1)..],
                    };
                }

                sources.Add((variant, rng.Next(1, 5)));
            }

            int readLength = rng.Next(k + 5, k + 18);
            var reads = new List<string>();
            foreach (var (source, depth) in sources)
            {
                for (int i = 0; i < Math.Max(1, depth * source.Length / readLength) + 2; i++)
                    reads.Add(Orient(rng, source.Substring(rng.Next(0, Math.Max(1, source.Length - readLength)), Math.Min(readLength, source.Length))));
            }

            bool arcs = rng.Next(2) == 0, clip = rng.Next(3) != 0;
            double cutoff = rng.Next(4) == 0 ? 2 : 0;
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
            var raw = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: arcs);
            double divergence = rng.Next(2) == 0 ? 0.2 : 0.5;
            var run = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clip, 0, cutoff, false, true, 100, divergence, 3, arcs, true, velvetNodeContigs: false);   // k-mer route (F812: the node route may span re-pointed arcs)
            var shuffled = reads.OrderBy(_ => rng.Next()).ToList();
            var allowed = new HashSet<string>(KmersOf(raw.Contigs, k), StringComparer.Ordinal);
            allowed.UnionWith(allowed.ToList().Select(ReverseComplementOf));
            KmersOf(run.Contigs, k).Should().OnlyContain(x => allowed.Contains(x), "the explicit Tour Bus never invents k-mers (read-order numbering, F710)");
            run.Contigs.Should().OnlyContain(c => c.Length >= k - 1);
            // R7-WP2: Velvet's node ids follow the read order, so the Tour Bus order (and the strand that starts it) depends on it, as in Velvet; only the
            // unitig numbering (nodes numbered by spelling, readOrderNodeNumbering: false) is independent of the order of the reads.
            var unitig = SequenceAssembler.AssembleDeBruijn(reads, prm, true, clip, 0, cutoff, false, true, 100, divergence, 3, arcs, true, false);
            var unitigAgain = SequenceAssembler.AssembleDeBruijn(shuffled, prm, true, clip, 0, cutoff, false, true, 100, divergence, 3, arcs, true, false);
            unitigAgain.Contigs.OrderBy(c => c, StringComparer.Ordinal).Should().Equal(unitig.Contigs.OrderBy(c => c, StringComparer.Ordinal), "nodes are numbered by spelling, not by read order");
            var shuffledRun = SequenceAssembler.AssembleDeBruijn(shuffled, prm, true, clip, 0, cutoff, false, true, 100, divergence, 3, arcs, true, velvetNodeContigs: false);
            KmersOf(shuffledRun.Contigs, k).Should().OnlyContain(x => allowed.Contains(x), "the explicit Tour Bus never invents k-mers (shuffled read order)");
        }
    }

    private static string Orient(Random rng, string read) => rng.Next(2) == 0 ? read : ReverseComplementOf(read);

    #endregion
}
