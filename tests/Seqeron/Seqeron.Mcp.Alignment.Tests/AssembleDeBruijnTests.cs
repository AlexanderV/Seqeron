using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class AssembleDeBruijnTests
{
    [Test]
    public void AssembleDeBruijn_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AlignmentTools.AssembleDeBruijn(new[] { "AAACCC", "AACCCG" }, 3, 3));
        // Empty read set yields an empty assembly (no throw).
        var empty = AlignmentTools.AssembleDeBruijn(Array.Empty<string>(), 3, 3);
        Assert.That(empty.Contigs, Is.Empty);
        Assert.That(empty.TotalLength, Is.EqualTo(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(new[] { "ACGT" }, 1, 1));
    }

    [Test]
    public void AssembleDeBruijn_ArcsFromReadAdjacencyOnly_DelegatesVelvetReadConsecutiveArcs()
    {
        // Two k = 4 reads overlapping by k-1: the overlap graph joins them, Velvet's read-consecutive arcs do not (R2-WP4, A19-14).
        var reads = new[] { "ACGT", "CGTT" };
        // R3-WP2 (A20-1): Velvet arcs are the default; arcsFromReadAdjacencyOnly: false is the textbook k-mer-composition mode.
        var textbook = AlignmentTools.AssembleDeBruijn(reads, 4, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false,
            arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
        var velvet = AlignmentTools.AssembleDeBruijn(reads, 4, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, velvethHashLength: false);
        Assert.That(textbook.Contigs, Is.EqualTo(new[] { "ACGTT" }));
        Assert.That(velvet.Contigs.OrderBy(c => c, StringComparer.Ordinal), Is.EqualTo(new[] { "ACGT", "CGTT" }));
    }

    [Test]
    public void AssembleDeBruijn_ExplicitTourBus_DelegatesVelvetExplicitNodeArcGraph()
    {
        // R4-WP8b: Velvet's extractSequence does not compare the join node: a 7-character branch with one mismatch has divergence 1/7 = 0.1429,
        // so maxBubbleDivergence 0.14 keeps the bubble (4 contigs) and 0.15 merges it; the earlier unitig model (explicitTourBus: false) also compared
        // the 24-character join node (divergence 1/31) and merged both.
        const string genome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
        var variant = genome.ToCharArray();
        variant[30] = 'A';
        var reads = new List<string>();
        for (int copy = 0; copy < 3; copy++)
            for (int start = 0; start + 24 <= genome.Length; start += 3)
                reads.Add(genome.Substring(start, 24));
        string v = new(variant);
        for (int start = 0; start + 24 <= v.Length; start += 3)
            reads.Add(v.Substring(start, 24));
        var r = reads.ToArray();

        var kept = AlignmentTools.AssembleDeBruijn(r, 7, 1, clipTips: false, maxBubbleDivergence: 0.14, arcsFromReadAdjacencyOnly: false);
        var merged = AlignmentTools.AssembleDeBruijn(r, 7, 1, clipTips: false, maxBubbleDivergence: 0.15, arcsFromReadAdjacencyOnly: false);
        var unitig = AlignmentTools.AssembleDeBruijn(r, 7, 1, clipTips: false, maxBubbleDivergence: 0.14, arcsFromReadAdjacencyOnly: false, explicitTourBus: false);
        Assert.Multiple(() =>
        {
            Assert.That(kept.Contigs, Has.Length.EqualTo(4));
            Assert.That(merged.Contigs, Has.Length.EqualTo(1));
            Assert.That(unitig.Contigs, Has.Length.EqualTo(1));
        });
    }

    [Test]
    public void AssembleDeBruijn_ReadOrderNodeNumbering_DelegatesAndAReadEndStretchIsDropped()
    {
        // R7-WP2 (F710-F712) / R10-WP8 (F880): readOrderNodeNumbering (default true) runs the Tour Bus on Velvet's read-order graph and, with the node contigs (default),
        // the k-mers seen once at the end of a read have no node: a lone read gives no contig, as real velvetg 1.2.10 ("Final graph has 0 nodes"); false = the unitig
        // numbering and the k-mer route keep it (a lone read assembles to itself).
        const string read = "CCGTAATGCCTTTCCCTAACAGAG";
        string reverse = new(read.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var velvet = AlignmentTools.AssembleDeBruijn(new[] { read }, 7, 1, clipTips: false, readOrderNodeNumbering: true);
        Assert.That(velvet.Contigs, Is.Empty);
        var unitig = AlignmentTools.AssembleDeBruijn(new[] { read }, 7, 1, clipTips: false, readOrderNodeNumbering: false);
        Assert.That(unitig.Contigs, Has.Length.EqualTo(1));
        Assert.That(unitig.Contigs[0], Is.AnyOf(read, reverse));
    }

    [Test]
    public void AssembleDeBruijn_VelvetNodeContigs_DelegatesAndALoneReadHasNoNodeContig()
    {
        // R8-WP1 (F732) / R10-WP2 (F812) / R10-WP8 (F880): velvetNodeContigs (default true) keeps the assembly on Velvet's node graph for every odd-k read-order assembly,
        // so the stretch of k-mers seen once at the end of a read (a lone read) is not a contig; false = the k-mer route keeps it.
        const string read = "CCGTAATGCCTTTCCCTAACAGAG";
        var off = AlignmentTools.AssembleDeBruijn(new[] { read }, 7, 1, clipTips: false, velvetNodeContigs: false);
        var on = AlignmentTools.AssembleDeBruijn(new[] { read }, 7, 1, clipTips: false);
        Assert.That(on.Contigs, Is.Empty);
        Assert.That(off.Contigs, Has.Length.EqualTo(1));
    }

    [Test]
    public void AssembleDeBruijn_VelvetNodeContigs_DefaultIsVelvetsNodeGraph_OracleCase()
    {
        // velvet_numbering_oracle.py expected_nodes (independent transcription of run2.c): 27 reads, k = 5, one merged bubble. Default = the oracle's node contigs;
        // false = the earlier k-mer route (a documented deviation, different contigs).
        var reads = "TGGCCCCGAAACC,CGCTGCCGTGATG,GGTTTCGGGGCCA,CGCTGCCGTGATG,TGTCCCAGATATA,CGCACACATAAAG,TATATATGGGACA,TCACATATATATG,ATGTCCCATATAT,TCGGGGCCAGCCT,ATGTGTGAGTTCG,ACGCTGCCGTGAT,GATGTCCCATATA,AAAGGGTGGCCCC,ATAAAGGGTGGCC,CCATATATATGTG,CGAAACCACGCTG,GTCCCATATATAT,CTGCCGTGATGTC,GAACTCACACATA,ATATATATGTGAC,CCCGAAACCACGC,TGGCCCCGAAACC,ATATATCGGACAT,ATATATGTGACCC,CTCCGAAACCACG,GGCCCCGAAACCT".Split(',');
        var expected = new[] { "ATATA", "ATATG", "CATAAAGGGTGGCCCCGA", "CCCAGATA", "CCCATA", "CCGAAACCACGCTGCCGTGATGTCCC", "GAACTCAC", "GTCAC", "TCCGA" };
        var def = AlignmentTools.AssembleDeBruijn(reads, 5, 1, clipTips: false);
        var on = AlignmentTools.AssembleDeBruijn(reads, 5, 1, clipTips: false, velvetNodeContigs: true);
        var off = AlignmentTools.AssembleDeBruijn(reads, 5, 1, clipTips: false, velvetNodeContigs: false);
        Assert.That(def.Contigs.OrderBy(c => c, StringComparer.Ordinal), Is.EqualTo(expected));
        Assert.That(on.Contigs, Is.EqualTo(def.Contigs));
        Assert.That(off.Contigs.OrderBy(c => c, StringComparer.Ordinal), Is.Not.EqualTo(expected));
    }

    [Test]
    public void AssembleDeBruijn_Binding_InvokesSuccessfully()
    {
        // Overlapping reads share the 4-mers GGCG/GCGT, counted once: one non-branching path (single-strand model).
        var r = AlignmentTools.AssembleDeBruijn(new[] { "ATGGCGT", "GGCGTGCA" }, 4, 4, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
        Assert.Multiple(() =>
        {
            Assert.That(r.Contigs, Is.EqualTo(new[] { "ATGGCGTGCA" }));
            Assert.That(r.TotalReads, Is.EqualTo(2));
            Assert.That(r.LongestContig, Is.EqualTo(10));
            Assert.That(r.TotalLength, Is.EqualTo(10));
            Assert.That(r.N50, Is.EqualTo(10));
        });
    }

    [Test]
    public void AssembleDeBruijn_BranchingGraph_EmitsUnitigs()
    {
        // k=3: AA and CC carry self-loops (branch nodes), so the contigs are the maximal
        // non-branching paths AAA, AACC, CCC, CCG (Compeau & Pevzner BA3M; Python oracle, single strand).
        var r = AlignmentTools.AssembleDeBruijn(new[] { "AAACCC", "AACCCG" }, 3, 3, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false);
        Assert.Multiple(() =>
        {
            Assert.That(r.Contigs, Is.EqualTo(new[] { "AAA", "AACC", "CCC", "CCG" }));
            Assert.That(r.TotalLength, Is.EqualTo(13));
            Assert.That(r.LongestContig, Is.EqualTo(4));
        });
    }

    [Test]
    public void AssembleDeBruijn_ReverseComplement_JoinsStrands()
    {
        var r = AlignmentTools.AssembleDeBruijn(new[] { "GATTACAGGT", "TAAGGACCTG" }, 5, 1, includeReverseComplement: true);
        Assert.That(r.Contigs, Is.EqualTo(new[] { "GATTACAGGTCCTTA" }));
    }

    [Test]
    public void AssembleDeBruijn_DefaultIsDoubleStranded_AndFalseIsReachable()
    {
        // A2-4: Velvet records every k-mer with its reverse complement; the default of includeReverseComplement is true.
        var reads = new[] { "GATTACAGGT", "TAAGGACCTG" };
        var byDefault = AlignmentTools.AssembleDeBruijn(reads, 5, 1);
        var single = AlignmentTools.AssembleDeBruijn(reads, 5, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false);
        Assert.Multiple(() =>
        {
            Assert.That(byDefault.Contigs, Is.EqualTo(new[] { "GATTACAGGTCCTTA" }));
            Assert.That(byDefault.AssembledReads, Is.EqualTo(2));
            Assert.That(single.Contigs, Is.EqualTo(new[] { "GATTACAGGT", "TAAGGACCTG" }));
        });
    }

    [Test]
    public void AssembleDeBruijn_NonAcgtSymbols_AreReadAsA()
    {
        // A2-5: Velvet velvetifySequence + writeNucleotide (N and every other non-ACGT symbol -> A).
        var r = AlignmentTools.AssembleDeBruijn(new[] { "ACGTNGGTCA" }, 4, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
        Assert.That(r.Contigs, Is.EqualTo(new[] { "ACGTAGGTCA" }));
    }

    // A2-2 (Velvet clipTips_pg + clipTipsHard): the unit-test genome G (50 nt, k = 7) is read at 2x coverage by two
    // reads plus one erroneous read whose last base differs (a one-k-mer tip). wp5_oracle.py (literal Velvet transcription).
    private const string TipGenome = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACTTGTTGGCCCA";

    private static readonly string[] TipReads =
    {
        "GCTAAAGACAATTACATAACATACACGTCAGCACGA", "GCTAAAGACAATTACATAACATACACGTCAGCACGA",
        "CATAACATACACGTCAGCACGAAACTTGTTGGCCCA", "CATAACATACACGTCAGCACGAAACTTGTTGGCCCA",
        "GCTAAAGACAATTACATAACATACACGTCC",
    };

    [Test]
    public void AssembleDeBruijn_TipClipping_IsOnByDefault_AndFalseKeepsTheTip()
    {
        var clipped = AlignmentTools.AssembleDeBruijn(TipReads, 7, 1);
        var unclipped = AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false);
        Assert.Multiple(() =>
        {
            Assert.That(clipped.Contigs, Is.EqualTo(new[] { TipGenome }));
            Assert.That(unclipped.Contigs, Is.EqualTo(new[]
            {
                "CACGTCAGCACGAAACTTGTTGGCCCA", "CACGTCC", "GACGTGTATGTTATGTAATTGTCTTTAGC",
            }));
        });
    }

    [Test]
    public void AssembleDeBruijn_MinTipLength_IsInKmers_AndZeroMeansTwoK()
    {
        // The erroneous tail is a single k-mer: minTipLength 1 keeps it (1 < 1 is false), 2 clips it (Velvet: length < cutoff).
        // velvetNodeContigs: false = the k-mer route (the node route of F880 drops a stretch seen once at a read end by itself, which this tip test is about).
        var keep = AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, minTipLength: 1, velvetNodeContigs: false);
        var clip = AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, minTipLength: 2, velvetNodeContigs: false);
        Assert.Multiple(() =>
        {
            Assert.That(keep.Contigs.Count, Is.EqualTo(3));
            Assert.That(clip.Contigs, Is.EqualTo(new[] { TipGenome }));
        });
    }

    [Test]
    public void AssembleDeBruijn_CoverageCutoff_UsesIntegerQuotientOfCoverageAndLength()
    {
        // Velvet graphStats.c: getTotalCoverage(node) / getNodeLength(node) is an integer division (7 / 2 = 3), so the
        // unitig ACGT (k = 3, coverage 4 + 3, length 2) goes at a cut-off of 3.5 but stays at 3.
        var reads = new[] { "ACGT", "ACGT", "ACGT", "ACG", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC", "GGCATTAGC" };
        var removed = AlignmentTools.AssembleDeBruijn(reads, 3, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, coverageCutoff: 3.5, arcsFromReadAdjacencyOnly: false);
        var kept = AlignmentTools.AssembleDeBruijn(reads, 3, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, coverageCutoff: 3, arcsFromReadAdjacencyOnly: false);
        Assert.Multiple(() =>
        {
            Assert.That(removed.Contigs, Is.EqualTo(new[] { "GCATTAGC", "GGC" }));
            Assert.That(kept.Contigs, Is.EqualTo(new[] { "ACGT", "GCATTAGC", "GGC" }));
        });
    }

    [Test]
    public void AssembleDeBruijn_AutoCoverageCutoff_IsHalfTheLengthWeightedMedianCoverage()
    {
        // Velvet estimated_cov: unitigs A (length 11, coverage 3 per k-mer), B and C (length 2, coverage 1): weighted
        // median 3 -> cut-off 1.5; B and C go. An unweighted median (1 -> cut-off 0.5) would keep them.
        var reads = new[] { "GAATTCAGGTCCAC", "GAATTCAGGTCCAC", "GAATTCAGGTCCAC", "ACATG", "GCTGG" };
        var auto = AlignmentTools.AssembleDeBruijn(reads, 4, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, autoCoverageCutoff: true, arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
        var off = AlignmentTools.AssembleDeBruijn(reads, 4, 1, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false, velvethHashLength: false);
        Assert.Multiple(() =>
        {
            Assert.That(auto.Contigs, Is.EqualTo(new[] { "GAATTCAGGTCCAC" }));
            Assert.That(off.Contigs, Is.EqualTo(new[] { "ACATG", "GAATTCAGGTCCAC", "GCTGG" }));
        });
    }

    [Test]
    public void AssembleDeBruijn_InvalidCleaningParameters_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, minTipLength: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, coverageCutoff: -0.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, coverageCutoff: double.NaN));
    }

    // R1-WP14 (Velvet Tour Bus): 60-nt genome tiled 3x by 24-nt reads (step 6) plus one variant copy (C -> A at index 30), k = 7.
    private const string BubbleGenome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";

    private static string[] BubbleReads()
    {
        static string[] Tiles(string g) => Enumerable.Range(0, 7).Select(i => g.Substring(i * 6, 24)).Append(g[^24..]).ToArray();
        string variant = BubbleGenome[..30] + "A" + BubbleGenome[31..];
        return Enumerable.Repeat(Tiles(BubbleGenome), 3).SelectMany(t => t).Concat(Tiles(variant)).ToArray();
    }

    [Test]
    public void AssembleDeBruijn_BubbleRemoval_IsDefault_AndParametersAreReachable()
    {
        var reads = BubbleReads();
        var byDefault = AlignmentTools.AssembleDeBruijn(reads, 7, 1);
        var off = AlignmentTools.AssembleDeBruijn(reads, 7, 1, removeBubbles: false, arcsFromReadAdjacencyOnly: false);
        // R4-WP8b: Velvet's extractSequence compares the two 7-character branches (not the join node): length below 7 / divergence below 1 - 6/7 = 0.1429 keep the bubble.
        var tooShort = AlignmentTools.AssembleDeBruijn(reads, 7, 1, maxBubbleLength: 6);
        var strict = AlignmentTools.AssembleDeBruijn(reads, 7, 1, maxBubbleDivergence: 0.14);
        var noGaps = AlignmentTools.AssembleDeBruijn(reads, 7, 1, maxBubbleGaps: 0);
        // R7-WP2 (F710-F713): with Velvet's read-order node ids the oracle (velvet_numbering_oracle.py: pre-graph numbering + Tour Bus) starts the walk on the other strand
        // of this bubble (0 merges, the raw 4 contigs); the unitig numbering (ordinal spelling) started upstream and merged it.
        var unitigNumbering = AlignmentTools.AssembleDeBruijn(reads, 7, 1, readOrderNodeNumbering: false);
        Assert.Multiple(() =>
        {
            Assert.That(byDefault.Contigs, Has.Length.EqualTo(4));
            Assert.That(unitigNumbering.Contigs, Is.EqualTo(new[] { "AAGCACCCTCTCCTCGGACTCAGGGGCCGGGGTTGGAGTGAGCAGTGTAGACTGTGATCC" }));
            Assert.That(byDefault.TotalReads, Is.EqualTo(32));
            Assert.That(off.Contigs, Has.Length.EqualTo(4));
            Assert.That(tooShort.Contigs, Is.EqualTo(off.Contigs));
            Assert.That(strict.Contigs, Is.EqualTo(off.Contigs));
            Assert.That(noGaps.Contigs, Is.EqualTo(off.Contigs));
        });
    }

    [Test]
    public void AssembleDeBruijn_InvalidBubbleParameters_Throw()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, maxBubbleLength: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, maxBubbleGaps: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.AssembleDeBruijn(TipReads, 7, 1, maxBubbleDivergence: 1.5));
    }
}
