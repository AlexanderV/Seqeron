using System.Text;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Assembly area — De Bruijn Graph (DBG) assembly
/// (ASSEMBLY-DBG-001): the k-mer de Bruijn graph builder
/// <see cref="SequenceAssembler.BuildDeBruijnGraph(IReadOnlyList{string}, int)"/> and
/// the unitig (maximal non-branching path) assembler
/// <see cref="SequenceAssembler.AssembleDeBruijn(IReadOnlyList{string}, SequenceAssembler.AssemblyParameters?)"/>.
///
/// ───────────────────────────────────────────────────────────────────────────
/// What fuzzing verifies
/// ───────────────────────────────────────────────────────────────────────────
/// Fuzzing feeds degenerate, boundary and out-of-domain inputs to a unit and asserts
/// the code NEVER fails in an undisciplined way: no hang / infinite loop (the
/// non-branching-path walk must ALWAYS terminate, including on isolated cycles and on
/// repeat-rich reads), no negative-length substring or
/// IndexOutOfRange (notably when k &gt; read length, where the chop bound
/// i ∈ [0, |r|−k] is empty), no state corruption, and no nondeterministic contig
/// output. Every input must resolve to EITHER a well-formed, theory-correct result OR
/// a *documented, intentional* validation exception (ArgumentOutOfRangeException for
/// k &lt; 2 — contract §3.3, §6.1; null/empty reads → empty result, §6.1). A raw
/// runtime exception, a hang, a contig containing characters not present in the input,
/// a contig shorter than k−1, or an order-dependent contig set is a bug, not a passing
/// test. — docs/ADVANCED_TESTING_CHECKLIST.md §8 "Fuzzing".
///
/// ───────────────────────────────────────────────────────────────────────────
/// Unit: ASSEMBLY-DBG-001 — De Bruijn Graph Assembly
/// Checklist: docs/checklists/03_FUZZING.md, row 143.
/// Algorithm doc: docs/algorithms/Assembly/De_Bruijn_Graph_Assembly.md
/// Fuzz strategy exercised for THIS unit:
///   • BE = Boundary Exploitation — the degenerate boundaries called out in the
///          checklist row:
///          – k &gt; READ LENGTH: every read shorter than k → the chop bound
///            i ∈ [0, |r|−k] is EMPTY (INV-03), so NO k-mers, an empty graph, and an
///            empty contig list; NO negative-length Substring / IndexOutOfRange,
///            NO hang (§6.1 "Read length &lt; k", INV-03).
///          – SINGLE READ (length ≥ k, no repeated (k-1)-mer): the graph is a simple
///            path → exactly ONE contig that reconstructs the read verbatim
///            (INV-04, §4.1 spelling), no crash.
///          – ALL-IDENTICAL READS: many copies of the same read contribute the SAME
///            distinct k-mers (coverage adds no edges — Velvet) → the contigs are
///            exactly those of one copy, independent of read count and order, with NO
///            infinite loop; guarded with [CancelAfter].
/// — docs/checklists/03_FUZZING.md §Description (BE = Boundary Exploitation:
///   граничні значення 0, -1, MaxInt, empty).
///
/// ───────────────────────────────────────────────────────────────────────────
/// The contract under test (De_Bruijn_Graph_Assembly.md §2, §3, §6)
/// ───────────────────────────────────────────────────────────────────────────
/// BuildDeBruijnGraph: every length-k substring r[i..i+k] of a read is a directed
/// edge from its left (k-1)-mer r[i..i+k-1] (prefix) to its right (k-1)-mer
/// r[i+1..i+k] (suffix); nodes are the distinct (k-1)-mers; the graph is a MULTIGRAPH
/// (a repeated k-mer → a repeated edge, INV-02). Total #edges = total #k-mers chopped
/// (INV-02). A read of length &lt; k contributes ZERO edges (INV-03). k &lt; 2 throws
/// ArgumentOutOfRangeException (§3.3, §6.1); null/empty reads → empty graph (§3.3).
///   SequenceAssembler.BuildDeBruijnGraph(IReadOnlyList&lt;string&gt; reads, int k)
///   → Dictionary&lt;string, List&lt;string&gt;&gt;  (out-adjacency multimap)
///
/// AssembleDeBruijn: builds the DBG of the DISTINCT (upper-cased) k-mers, spells every
/// maximal non-branching path and isolated cycle (Compeau & Pevzner BA3M) as p₀ +
/// last-char(p_i), then drops contigs shorter than MinContigLength. A read with no
/// repeated (k-1)-mer is one contig equal to the read (INV-04); every distinct input k-mer
/// lies in exactly one contig (INV-05). null/empty reads → empty result (§6.1). The graph
/// is built from the ordinally sorted k-mer set → DETERMINISTIC, read-order- and
/// copy-count-independent output (§4.2, §5.2).
///   SequenceAssembler.AssembleDeBruijn(
///       IReadOnlyList&lt;string&gt; reads, AssemblyParameters? parameters = null)
///   → AssemblyResult (Contigs, TotalReads, N50, LongestContig, TotalLength)
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyDeBruijnFuzzTests
{
    // Canonical DNA alphabet for fuzzed reads (k-mers are taken verbatim, case-sensitive — §3.3).
    private static readonly char[] DnaAlphabet = { 'A', 'C', 'G', 'T' };

    #region Helpers

    // These tests lock the single-strand textbook model (Rosalind BA3K/BA3M: contigs = maximal
    // non-branching paths of the forward k-mer graph; their invariants and oracle values are for
    // that graph). AssembleDeBruijn is double-stranded by default (Velvet, A2-4), so they pass
    // includeReverseComplement: false explicitly; the double-stranded default is covered in
    // SequenceAssembler_AssembleDeBruijn_Tests (#region Double-stranded default).
    private static SequenceAssembler.AssemblyResult SingleStrand(
        IReadOnlyList<string> reads, SequenceAssembler.AssemblyParameters? parameters)
        => SequenceAssembler.AssembleDeBruijn(reads, parameters, includeReverseComplement: false, clipTips: false, removeBubbles: false, arcsFromReadAdjacencyOnly: false, velvethHashLength: false); // BA3M k-mer-composition model (k as given, not velveth's hash length)

    /// <summary>A fuzzed read of the given length over the DNA alphabet.</summary>
    private static string RandomRead(Random rng, int length)
    {
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++)
            sb.Append(DnaAlphabet[rng.Next(DnaAlphabet.Length)]);
        return sb.ToString();
    }

    /// <summary>
    /// Independent oracle for the EDGE COUNT of <see cref="SequenceAssembler.BuildDeBruijnGraph"/>:
    /// the total number of edges equals the total number of k-mers chopped from all reads,
    /// Σ max(0, |r| − k + 1) (INV-02; INV-03 makes reads shorter than k contribute 0).
    /// </summary>
    private static int ExpectedEdgeCount(IReadOnlyList<string> reads, int k)
        => reads.Where(r => r != null).Sum(r => Math.Max(0, r.Length - k + 1));

    /// <summary>Total edges actually stored in the out-adjacency multimap.</summary>
    private static int EdgeCount(Dictionary<string, List<string>> graph)
        => graph.Values.Sum(list => list.Count);

    /// <summary>
    /// Asserts every emitted contig is WELL-FORMED per the documented contract,
    /// regardless of the (possibly degenerate) input:
    ///   • length ≥ k−1 — a spelled walk emits at least its first (k-1)-mer node (§4.1);
    ///   • composed only of characters present in the supplied reads (contigs are
    ///     spelled from (k-1)-mer nodes, which are read substrings — §2.2);
    ///   • the recorded statistics are consistent: TotalLength = Σ contig lengths,
    ///     LongestContig = max contig length (INV-06).
    /// </summary>
    private static void AssertWellFormed(
        SequenceAssembler.AssemblyResult result, IReadOnlyList<string> reads, int k)
    {
        var alphabet = reads.Where(r => r != null).SelectMany(r => r).ToHashSet();

        foreach (string contig in result.Contigs)
        {
            contig.Length.Should().BeGreaterThanOrEqualTo(k - 1,
                "a spelled path emits at least its first (k-1)-mer node (§4.1)");
            contig.All(ch => alphabet.Contains(ch)).Should().BeTrue(
                "a contig is spelled from (k-1)-mer nodes that are read substrings (§2.2)");
        }

        result.TotalLength.Should().Be(result.Contigs.Sum(c => c.Length),
            "INV-06: TotalLength = Σ contig lengths");
        if (result.Contigs.Count > 0)
        {
            result.LongestContig.Should().Be(result.Contigs.Max(c => c.Length),
                "INV-06: LongestContig = max contig length");
        }
    }

    #endregion

    #region ASSEMBLY-DBG-001 — De Bruijn Graph Assembly (BE: k>read length, single read, all-identical reads)

    #region Positive sanity — documented contig generation

    // Documented worked example (§7.1), DNA form (Velvet maps every non-ACGT symbol to A, so the
    // textbook letters A/B become A/C): AAACCCA, k=3 → unitigs AAA, AACC, CCA, CCC.
    [Test]
    public void AssembleDeBruijn_WorkedExample_ReconstructsGenome()
    {
        var reads = new[] { "AAACCCA" };

        var result = SingleStrand(
            reads, new SequenceAssembler.AssemblyParameters(KmerSize: 3, MinContigLength: 1));

        // AA and BB carry self-loops, so they are branch nodes (not 1-in-1-out): BA3M splits there.
        result.Contigs.Should().Equal(new[] { "AAA", "AACC", "CCA", "CCC" },
            "contigs are the maximal non-branching paths (Compeau & Pevzner BA3M; §7.1)");
        AssertWellFormed(result, reads, 3);
    }

    // A single read spanning a known genome whose (k-1)-mer walk is UNIQUE (no repeated (k-1)-mer
    // anywhere) reconstructs the genome verbatim as one contig, and every input k-mer is a
    // contiguous substring of it (INV-04, INV-05). Tiling the same genome with overlapping reads
    // gives the same distinct k-mer set and therefore the same single contig.
    [Test]
    public void AssembleDeBruijn_UniqueWalkGenome_ReconstructsExactlyWithKmerCoverage()
    {
        const string genome = "GACAAATCATGGTTAACATCCCACCTGAGC"; // (k-1)=4-mer walk is unique at k=5
        const int k = 5;
        var reads = new[] { genome };

        var result = SingleStrand(
            reads, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));

        result.Contigs.Should().ContainSingle("a repeat-free genome is one non-branching path");
        result.Contigs[0].Should().Be(genome, "the single non-branching path spells the genome (INV-04)");

        var tiled = SingleStrand(
            new[] { genome[..14], genome[8..22], genome[16..] },
            new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));
        tiled.Contigs.Should().Equal(new[] { genome }, "overlapping reads share k-mers, which are counted once (Velvet)");

        // INV-05: each input k-mer is a contiguous substring of the (exactly reconstructed) contig.
        for (int i = 0; i + k <= genome.Length; i++)
            result.Contigs[0].Should().Contain(genome.Substring(i, k), "INV-05: every k-mer is covered");

        AssertWellFormed(result, reads, k);
    }

    // BuildDeBruijnGraph: documented node/edge construction ((k-1)-mer nodes, k-mer edges, multigraph).
    [Test]
    public void BuildDeBruijnGraph_WorkedExample_ProducesDocumentedNodesAndEdges()
    {
        var graph = SequenceAssembler.BuildDeBruijnGraph(new[] { "AAABBBA" }, 3);

        // Edges: AA→AA, AA→AB, AB→BB, BB→BB, BB→BA  (5 k-mers → 5 edges, INV-02).
        EdgeCount(graph).Should().Be(5, "INV-02: #edges = #k-mers chopped");
        graph["AA"].Should().BeEquivalentTo("AA", "AB");
        graph["AB"].Should().BeEquivalentTo("BB");
        graph["BB"].Should().BeEquivalentTo("BB", "BA");
    }

    #endregion

    #region BE — Boundary: k > read length (no k-mers; empty graph; no negative substring / IndexOutOfRange)

    // k strictly greater than the read length → chop bound i ∈ [0, |r|−k] is empty → empty graph.
    [Test]
    public void BuildDeBruijnGraph_KGreaterThanReadLength_EmptyGraph_NoCrash()
    {
        var graph = SequenceAssembler.BuildDeBruijnGraph(new[] { "AC" }, 5);

        graph.Should().BeEmpty("a read shorter than k contributes no k-mers (INV-03), no negative-length Substring");
    }

    // k > read length for the assembler → no edges → no contigs, empty result, no IndexOutOfRange.
    [Test]
    public void AssembleDeBruijn_KGreaterThanReadLength_EmptyResult()
    {
        var reads = new[] { "ACGTA" };

        var result = SingleStrand(
            reads, new SequenceAssembler.AssemblyParameters(KmerSize: 10, MinContigLength: 1));

        result.Contigs.Should().BeEmpty("no read reaches length k → no k-mers → no contigs (INV-03)");
        result.TotalReads.Should().Be(1, "TotalReads still reflects the input count");
        AssertWellFormed(result, reads, 10);
    }

    // k exactly one larger than EVERY read (the immediate boundary) → still empty, no off-by-one crash.
    [Test]
    public void BuildDeBruijnGraph_KOneMoreThanLongestRead_EmptyGraph()
    {
        var reads = new[] { "ACGT", "AC", "ACGTA" }; // longest = 5
        var graph = SequenceAssembler.BuildDeBruijnGraph(reads, 6);

        graph.Should().BeEmpty("k = longestRead + 1 → no read can be chopped (boundary of INV-03)");
    }

    // Fuzz: for ANY random reads, choosing k strictly larger than every read never throws and yields
    // an empty graph and an empty assembly (the k > read-length boundary, swept over many shapes).
    [Test]
    public void AssembleDeBruijn_KAboveAllReadLengths_AlwaysEmpty_NeverThrows()
    {
        var rng = new Random(143_001);
        for (int trial = 0; trial < 600; trial++)
        {
            int count = rng.Next(1, 6);
            var reads = Enumerable.Range(0, count).Select(_ => RandomRead(rng, rng.Next(0, 12))).ToList();
            int maxLen = reads.Max(r => r.Length);
            // Strictly above every read AND ≥ 2 (the k < 2 boundary throws and is tested separately).
            int k = Math.Max(2, maxLen + rng.Next(1, 5));

            var graph = SequenceAssembler.BuildDeBruijnGraph(reads, k);
            graph.Should().BeEmpty("every read is shorter than k → no k-mers (INV-03)");

            var result = SingleStrand(
                reads, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));
            result.Contigs.Should().BeEmpty("no k-mers → no contigs");
            AssertWellFormed(result, reads, k);
        }
    }

    // k < 2 is the documented validation boundary: ArgumentOutOfRangeException (NOT silent / not a crash).
    [Test]
    public void BuildDeBruijnGraph_KBelowTwo_ThrowsArgumentOutOfRange()
    {
        Action act = () => SequenceAssembler.BuildDeBruijnGraph(new[] { "ACGT" }, 1);

        act.Should().Throw<ArgumentOutOfRangeException>(
            "k must be ≥ 2 so (k-1)-mer nodes are non-empty (§3.3, §6.1)");
    }

    #endregion

    #region BE — Boundary: single read (simple path ⇒ one contig reconstructing the read)

    // A single read with a UNIQUE (k-1)-mer walk → one contig equal to the read (INV-04).
    [Test]
    public void AssembleDeBruijn_SingleReadUniqueWalk_ReconstructsRead()
    {
        const string read = "ACGTACTGACATG"; // distinct 3-mers ⇒ one non-branching path at k=4
        const int k = 4;

        var result = SingleStrand(
            new[] { read }, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));

        result.Contigs.Should().ContainSingle("a single read is one connected component → one contig");
        result.Contigs[0].Should().Be(read, "a single non-branching path reconstructs the read verbatim (INV-04)");
        AssertWellFormed(result, new[] { read }, k);
    }

    // A single read of length EXACTLY k → exactly one k-mer → a single edge → contig == the read.
    [Test]
    public void AssembleDeBruijn_SingleReadLengthEqualsK_ReconstructsRead()
    {
        const string read = "ACGT";
        const int k = 4;

        var result = SingleStrand(
            new[] { read }, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));

        result.Contigs.Should().ContainSingle("one k-mer → one edge → one contig");
        result.Contigs[0].Should().Be(read, "the lone edge spells the whole read (INV-05)");
    }

    // Fuzz: a single random read with no repeated (k-1)-mer reconstructs itself; every input
    // k-mer is a substring of the contig (INV-05); never throws, always well-formed.
    [Test]
    public void AssembleDeBruijn_SingleRandomRead_ReconstructsOrCoversKmers()
    {
        var rng = new Random(143_002);
        int reconstructed = 0;
        for (int trial = 0; trial < 800; trial++)
        {
            int k = rng.Next(2, 8);
            int len = rng.Next(k, k + 20); // length ≥ k so at least one k-mer exists
            string read = RandomRead(rng, len);

            var result = SingleStrand(
                new[] { read }, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1));

            AssertWellFormed(result, new[] { read }, k);

            // INV-05: every input k-mer must appear in SOME emitted contig.
            for (int i = 0; i + k <= read.Length; i++)
            {
                string kmer = read.Substring(i, k);
                result.Contigs.Any(c => c.Contains(kmer)).Should().BeTrue(
                    "INV-05: every input k-mer is a substring of an emitted contig");
            }

            // When the (k-1)-mers along the read are all distinct, the walk is unique → exact read.
            var nodes = Enumerable.Range(0, read.Length - (k - 1) + 1)
                                  .Select(i => read.Substring(i, k - 1)).ToList();
            if (nodes.Distinct().Count() == nodes.Count)
            {
                result.Contigs.Should().ContainSingle("unique (k-1)-mer walk → one contig");
                result.Contigs[0].Should().Be(read, "a single non-branching path reconstructs the read (INV-04)");
                reconstructed++;
            }
        }

        reconstructed.Should().BeGreaterThan(0, "the fuzz corpus must include unique-walk reads (sanity on coverage)");
    }

    #endregion

    #region BE — Boundary: all-identical reads (collapsed graph; deterministic; no hang / no infinite loop)

    // Many copies of the SAME read: BuildDeBruijnGraph (the textbook k-mer-composition multigraph)
    // gets copies × #k-mers edges (INV-02), but the assembler uses the DISTINCT k-mers (Velvet:
    // redundancy does not add nodes), so every copy count reconstructs the read exactly and
    // deterministically.
    [Test]
    [CancelAfter(20_000)]
    public void AssembleDeBruijn_AllIdenticalReads_OneComponentDeterministicTerminates()
    {
        const string read = "ACGTACTGAC"; // distinct (k-1)-mers at k=4 (1 copy reconstructs exactly)
        const int k = 4;
        var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);

        for (int copies = 1; copies <= 50; copies++)
        {
            var reads = Enumerable.Repeat(read, copies).ToList();

            var graph = SequenceAssembler.BuildDeBruijnGraph(reads, k);
            EdgeCount(graph).Should().Be(copies * (read.Length - k + 1),
                "INV-02: identical reads add repeated (multi-)edges, edge count = copies × #k-mers");

            var result = SingleStrand(reads, prm);

            result.Contigs.Should().Equal(new[] { read }, "coverage does not change the distinct k-mer set (INV-04)");
            AssertWellFormed(result, reads, k);

            // Determinism: re-running on the identical input is byte-identical.
            SingleStrand(reads, prm).Contigs
                .Should().Equal(result.Contigs, "a fixed input produces byte-identical contigs (§5.2)");
        }
    }

    // Determinism across read ORDER: shuffling identical (and merely duplicated) reads must not
    // change the emitted contig set (graph built from the sorted distinct k-mer set, §4.2, §5.2).
    [Test]
    [CancelAfter(20_000)]
    public void AssembleDeBruijn_DuplicatedReads_OrderIndependentContigs()
    {
        var rng = new Random(143_003);
        for (int trial = 0; trial < 300; trial++)
        {
            int k = rng.Next(3, 6);
            string read = RandomRead(rng, rng.Next(k, k + 12));
            int copies = rng.Next(2, 8);
            var reads = Enumerable.Repeat(read, copies).ToList();

            var baseline = SingleStrand(
                reads, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1)).Contigs;

            for (int shuffle = 0; shuffle < 3; shuffle++)
            {
                var permuted = reads.OrderBy(_ => rng.Next()).ToList();
                var contigs = SingleStrand(
                    permuted, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1)).Contigs;

                contigs.Should().BeEquivalentTo(baseline,
                    "the contig set is deterministic and order-independent (§4.2, §5.2)");
            }
        }
    }

    // An all-identical read whose (k-1)-mers REPEAT internally (a cyclic / repeat-rich read) is the
    // worst case for the path walk — it MUST terminate (no infinite loop on the cycle).
    [Test]
    [CancelAfter(20_000)]
    public void AssembleDeBruijn_IdenticalRepeatRichReads_TerminateAndCoverKmers()
    {
        // Tandem repeat: the k-mers ACAC/CACA form an isolated 2-cycle ACA→CAC→ACA.
        const string read = "ACACACACACACAC"; // 2-periodic ⇒ repeated (k-1)-mers at k=4
        const int k = 4;
        var reads = Enumerable.Repeat(read, 30).ToList();

        var prm = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1);
        var result = SingleStrand(reads, prm);

        AssertWellFormed(result, reads, k);
        result.Contigs.Should().Equal(new[] { "ACACA" }, "the isolated cycle ACA→CAC→ACA is spelled once from its smallest node (BA3M; Python oracle)");
        // The cyclic, multi-parallel-edge graph must not hang and must be deterministic for a fixed input.
        SingleStrand(reads, prm).Contigs
            .Should().Equal(result.Contigs, "a fixed repeat-rich input is deterministic (§5.2), no hang on the cycle");
    }

    #endregion

    #region BE — Boundary: empty / null reads (documented empty result, no crash)

    [Test]
    public void AssembleDeBruijn_EmptyReads_EmptyResult()
    {
        var result = SingleStrand(
            Array.Empty<string>(), new SequenceAssembler.AssemblyParameters(KmerSize: 3, MinContigLength: 1));

        result.Contigs.Should().BeEmpty("empty reads → empty assembly (§6.1)");
        result.TotalReads.Should().Be(0);
    }

    [Test]
    public void AssembleDeBruijn_NullReads_EmptyResult()
    {
        var result = SingleStrand(
            null!, new SequenceAssembler.AssemblyParameters(KmerSize: 3, MinContigLength: 1));

        result.Contigs.Should().BeEmpty("null reads → empty assembly (§6.1, ASSUMPTION-2)");
    }

    [Test]
    public void BuildDeBruijnGraph_NullAndEmptyReads_EmptyGraph()
    {
        SequenceAssembler.BuildDeBruijnGraph(null!, 3).Should().BeEmpty("null reads → empty graph (§3.3)");
        SequenceAssembler.BuildDeBruijnGraph(Array.Empty<string>(), 3).Should().BeEmpty("empty reads → empty graph");
    }

    // Reads that are all empty strings (length 0 < k) contribute nothing — boundary of INV-03.
    [Test]
    public void AssembleDeBruijn_AllEmptyStringReads_EmptyResult()
    {
        var reads = new[] { "", "", "" };

        var result = SingleStrand(
            reads, new SequenceAssembler.AssemblyParameters(KmerSize: 3, MinContigLength: 1));

        result.Contigs.Should().BeEmpty("zero-length reads are shorter than k → no k-mers (INV-03)");
        result.TotalReads.Should().Be(3, "TotalReads still counts the (empty) inputs");
    }

    #endregion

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

    #endregion
}
