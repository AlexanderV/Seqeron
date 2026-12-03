using FsCheck;
using FsCheck.Fluent;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Property-based tests for sequence/genome assembly algorithms (SequenceAssembler).
/// Verifies invariants from the literature each algorithm implements.
///
/// Test Units: ASSEMBLY-CONSENSUS-001, ASSEMBLY-CORRECT-001, ASSEMBLY-COVER-001, ASSEMBLY-DBG-001, ASSEMBLY-MERGE-001, ASSEMBLY-OLC-001, ASSEMBLY-SCAFFOLD-001, ASSEMBLY-STATS-001, ASSEMBLY-TRIM-001
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Assembly")]
public class AssemblyProperties
{
    /// <summary>Generates 2..5 equal-length DNA reads (gap-free) over {A,C,G,T}.</summary>
    private static Arbitrary<string[]> AlignedReadsArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            int rows = 2 + rng.Next(4);   // 2..5 reads
            int len = 3 + rng.Next(6);    // length 3..8
            const string bases = "ACGT";
            var reads = new string[rows];
            for (int r = 0; r < rows; r++)
            {
                var chars = new char[len];
                for (int i = 0; i < len; i++) chars[i] = bases[rng.Next(4)];
                reads[r] = new string(chars);
            }
            return reads;
        }).ToArbitrary();

    #region ASSEMBLY-CONSENSUS-001: R: length = longest read; P: each committed position = majority base; D: deterministic

    // ComputeConsensus follows Biopython dumb_consensus / EMBOSS cons: per column, tally non-gap
    // residues; emit the unique maximum residue when its frequency ≥ threshold, otherwise the
    // ambiguous symbol 'N'. Consensus length equals the longest read.

    /// <summary>
    /// INV-1 (R): The consensus length equals the longest input read (the full alignment width).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Consensus_Length_EqualsLongestRead()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            int longest = reads.Max(r => r.Length);
            int len = SequenceAssembler.ComputeConsensus(reads).Length;
            return (len == longest).Label($"consensus length {len} ≠ longest read {longest}");
        });
    }

    /// <summary>
    /// INV-2 (P): Every emitted character is either the ambiguous symbol or a residue actually
    /// observed in that column — the consensus never invents a base.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Consensus_EachChar_IsAmbiguousOrObserved()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            string consensus = SequenceAssembler.ComputeConsensus(reads);
            for (int pos = 0; pos < consensus.Length; pos++)
            {
                if (consensus[pos] == 'N') continue;
                var column = reads.Where(r => pos < r.Length).Select(r => char.ToUpperInvariant(r[pos])).ToHashSet();
                if (!column.Contains(consensus[pos]))
                    return false.Label($"position {pos}: '{consensus[pos]}' not present in column");
            }
            return true.Label("all columns consistent");
        });
    }

    /// <summary>
    /// INV-3 (P, majority rule): when one base occupies a strict majority of a column (count &gt; half
    /// the non-gap residues), the default-threshold (0.5) consensus must emit exactly that base.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Consensus_StrictMajorityColumn_EmitsMajorityBase()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            string consensus = SequenceAssembler.ComputeConsensus(reads);
            for (int pos = 0; pos < consensus.Length; pos++)
            {
                var column = reads.Where(r => pos < r.Length).Select(r => char.ToUpperInvariant(r[pos])).ToList();
                var grouped = column.GroupBy(c => c).Select(g => (Base: g.Key, Count: g.Count())).ToList();
                var top = grouped.OrderByDescending(g => g.Count).First();
                bool strictMajority = top.Count * 2 > column.Count;
                if (strictMajority && consensus[pos] != top.Base)
                    return false.Label($"position {pos}: majority '{top.Base}' but consensus '{consensus[pos]}'");
            }
            return true.Label("all columns consistent");
        });
    }

    /// <summary>
    /// INV-4 (D): Consensus computation is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Consensus_IsDeterministic()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
            (SequenceAssembler.ComputeConsensus(reads) == SequenceAssembler.ComputeConsensus(reads))
                .Label("ComputeConsensus must be deterministic"));
    }

    /// <summary>
    /// INV-5 (positive/boundary controls): unanimous columns reproduce the read; tied columns and
    /// the empty input behave per the dumb_consensus rule.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Consensus_GoldenAndBoundaryCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.ComputeConsensus(new[] { "ACGT", "ACGT", "ACGT" }), Is.EqualTo("ACGT"),
                "unanimous columns yield the agreed base");
            // Two reads disagree at every column → ties → all ambiguous.
            Assert.That(SequenceAssembler.ComputeConsensus(new[] { "AA", "CC" }), Is.EqualTo("NN"),
                "tied columns emit the ambiguous symbol");
            Assert.That(SequenceAssembler.ComputeConsensus(Array.Empty<string>()), Is.EqualTo(""),
                "empty input yields an empty consensus");
            // Gap symbols are skipped: column 1 has only 'A' (the dash is ignored) → committed.
            Assert.That(SequenceAssembler.ComputeConsensus(new[] { "A-", "AA" }), Is.EqualTo("AA"),
                "gaps are excluded from the column tally");
        });
    }

    #endregion

    #region ASSEMBLY-CORRECT-001: P: corrected reads keep length/count; M: more coverage → fewer errors; D: deterministic

    // ErrorCorrectReads is Musket/Quake two-sided k-mer-spectrum correction (Liu et al. 2013; Kelley
    // et al. 2010): a k-mer is trusted when its multiplicity ≥ cut-off; an untrusted position is
    // changed to the unique base that makes its leftmost and rightmost covering k-mers trusted (Musket
    // stage 1). Corrections are single-base substitutions, so length and read count are preserved.

    private static int Hamming(string a, string b)
    {
        int d = 0;
        for (int i = 0; i < a.Length; i++) if (a[i] != b[i]) d++;
        return d;
    }

    /// <summary>
    /// INV-1 (P): Correction preserves the read count and every read's length (substitution-only model).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Correct_PreservesCountAndLengths()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            var corrected = SequenceAssembler.ErrorCorrectReads(reads, kmerSize: 3, minKmerFrequency: 2);
            bool ok = corrected.Count == reads.Length
                      && corrected.Select((c, i) => c.Length == reads[i].Length).All(x => x);
            return ok.Label("read count or a read length changed during correction");
        });
    }

    /// <summary>
    /// INV-2 (P, no spurious corrections): error-free data (all reads identical, fully solid) is
    /// returned unchanged — correction never edits a base covered by a trusted k-mer.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Correct_ErrorFreeData_IsUnchanged()
    {
        return Prop.ForAll(DnaReadArbitrary(20), seq =>
        {
            var reads = Enumerable.Repeat(seq, 4).ToArray();
            var corrected = SequenceAssembler.ErrorCorrectReads(reads, kmerSize: 5, minKmerFrequency: 2);
            return corrected.All(c => c == seq).Label("a correction was applied to error-free data");
        });
    }

    /// <summary>
    /// INV-3 (D): Error correction is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Correct_IsDeterministic()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            var a = SequenceAssembler.ErrorCorrectReads(reads, kmerSize: 3, minKmerFrequency: 2);
            var b = SequenceAssembler.ErrorCorrectReads(reads, kmerSize: 3, minKmerFrequency: 2);
            return a.SequenceEqual(b).Label("ErrorCorrectReads must be deterministic");
        });
    }

    /// <summary>
    /// INV-4 (M, coverage → correction): a single substitution error is recovered when many correct
    /// copies make the true k-mers solid, but is left uncorrected at coverage too low for the true
    /// k-mers to be trusted — more coverage yields fewer residual errors.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Correct_HigherCoverage_RemovesMoreErrors()
    {
        // Non-repetitive (distinct 5-mers) so a true k-mer's multiplicity tracks coverage, not
        // internal periodicity — the coverage effect is then isolated.
        const string truth = "TTGACCAGTCGAATGCCTAG";
        // One erroneous copy: substitute the base at position 10 (A→C).
        char[] e = truth.ToCharArray();
        e[10] = e[10] == 'C' ? 'G' : 'C';
        string erroneous = new string(e);

        // Low coverage: 1 correct + 1 erroneous (true k-mers seen once < cut-off 2).
        var low = new[] { truth, erroneous };
        var lowCorrected = SequenceAssembler.ErrorCorrectReads(low, kmerSize: 5, minKmerFrequency: 2);
        int lowErrors = Hamming(lowCorrected[1], truth);

        // High coverage: 4 correct + 1 erroneous (true k-mers solid, error k-mers rare).
        var high = new[] { truth, truth, truth, truth, erroneous };
        var highCorrected = SequenceAssembler.ErrorCorrectReads(high, kmerSize: 5, minKmerFrequency: 2);
        int highErrors = Hamming(highCorrected[4], truth);

        Assert.Multiple(() =>
        {
            Assert.That(highErrors, Is.LessThan(lowErrors), "more coverage must reduce residual errors");
            Assert.That(highErrors, Is.EqualTo(0), "sufficient coverage must recover the true sequence");
            Assert.That(lowErrors, Is.EqualTo(1), "insufficient coverage must leave the error uncorrected");
        });
    }

    /// <summary>
    /// INV-5 (boundary): k &lt; 1 throws; reads shorter than k are returned unchanged (upper-cased).
    /// </summary>
    [Test]
    [Category("Property")]
    public void Correct_Boundaries()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SequenceAssembler.ErrorCorrectReads(new[] { "ACGT" }, kmerSize: 0));
            var shortReads = SequenceAssembler.ErrorCorrectReads(new[] { "acg" }, kmerSize: 5, minKmerFrequency: 2);
            Assert.That(shortReads, Is.EqualTo(new[] { "ACG" }), "reads shorter than k are upper-cased and unchanged");
        });
    }

    /// <summary>Generates a single DNA read of the given length.</summary>
    private static Arbitrary<string> DnaReadArbitrary(int len) =>
        Gen.Elements('A', 'C', 'G', 'T').ArrayOf().Where(a => a.Length >= len)
            .Select(a => new string(a, 0, len)).ToArbitrary();

    #endregion

    #region ASSEMBLY-COVER-001: R: depth ≥ 0; P: Σ depth = total placed bases (mean = bases/ref length); D: deterministic

    // CalculateCoverage places each read at its best ungapped match (≥ minOverlap matches) and
    // increments per-base depth over the spanned, end-clipped interval (SAMtools depth model). The
    // mean depth is the total placed bases divided by the reference length.

    private const int CoverMinOverlap = 5;

    /// <summary>Generates a 30 bp reference and 1..5 reads that are exact substrings of it (so they place).</summary>
    private static Arbitrary<(string reference, string[] reads)> CoverageInputArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            const string bases = "ACGT";
            int refLen = 30;
            var refChars = new char[refLen];
            for (int i = 0; i < refLen; i++) refChars[i] = bases[rng.Next(4)];
            string reference = new string(refChars);

            int n = 1 + rng.Next(5);
            var reads = new string[n];
            for (int r = 0; r < n; r++)
            {
                int len = 5 + rng.Next(6);               // 5..10
                int start = rng.Next(refLen - len + 1);   // fits fully within the reference
                reads[r] = reference.Substring(start, len);
            }
            return (reference, reads);
        }).ToArbitrary();

    /// <summary>
    /// INV-1 (R): The depth array has one entry per reference base and every entry is non-negative.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Coverage_DepthsAreNonNegative()
    {
        return Prop.ForAll(DnaReadArbitrary(30), AlignedReadsArbitrary(), (reference, reads) =>
        {
            int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: CoverMinOverlap);
            return (depth.Length == reference.Length && depth.All(d => d >= 0))
                .Label("depth array length wrong or a negative depth produced");
        });
    }

    /// <summary>
    /// INV-2 (P): For reads that place fully (here, exact substrings), the total depth equals the sum
    /// of read lengths, so the mean depth equals total placed bases ÷ reference length.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Coverage_TotalDepth_EqualsPlacedBases()
    {
        return Prop.ForAll(CoverageInputArbitrary(), input =>
        {
            var (reference, reads) = input;
            int[] depth = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: CoverMinOverlap);
            long totalDepth = depth.Sum();
            long placedBases = reads.Sum(r => (long)r.Length);
            double meanDepth = (double)totalDepth / reference.Length;
            return (totalDepth == placedBases
                    && Math.Abs(meanDepth - (double)placedBases / reference.Length) < 1e-9)
                .Label($"Σdepth={totalDepth} ≠ placed bases={placedBases}");
        });
    }

    /// <summary>
    /// INV-3 (D): Coverage computation is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Coverage_IsDeterministic()
    {
        return Prop.ForAll(CoverageInputArbitrary(), input =>
        {
            var (reference, reads) = input;
            var a = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: CoverMinOverlap);
            var b = SequenceAssembler.CalculateCoverage(reference, reads, minOverlap: CoverMinOverlap);
            return a.SequenceEqual(b).Label("CalculateCoverage must be deterministic");
        });
    }

    /// <summary>
    /// INV-4 (boundary): no reads → all-zero depth; a read longer than the reference cannot place.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Coverage_Boundaries()
    {
        const string reference = "ACGTACGTACGTACGT";
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.CalculateCoverage(reference, Array.Empty<string>(), minOverlap: CoverMinOverlap),
                Is.All.Zero, "no reads must give zero depth everywhere");
            var tooLong = SequenceAssembler.CalculateCoverage(reference, new[] { reference + "ACGT" }, minOverlap: CoverMinOverlap);
            Assert.That(tooLong.Sum(), Is.EqualTo(0), "a read longer than the reference cannot be placed");
        });
    }

    #endregion

    #region ASSEMBLY-DBG-001: P: reconstructs an unambiguous genome; M: larger k → ≤ branching; R: result fields consistent; D: deterministic

    // AssembleDeBruijn decomposes reads into distinct k-mers (edges of a (k-1)-mer graph) and spells
    // every maximal non-branching path (Compeau & Pevzner BA3K/BA3M; Velvet). Reconstruction is exact
    // when no (k-1)-mer repeats (the graph is one simple path). Larger k makes (k-1)-mers more
    // specific, removing the repeat-induced branch nodes.

    // The properties below are about the forward (single-strand textbook) graph; the default of AssembleDeBruijn
    // is double-stranded (Velvet), so the single-strand model is selected explicitly.
    private static SequenceAssembler.AssemblyResult Dbg(string[] reads, int k) =>
        SequenceAssembler.AssembleDeBruijn(reads,
            new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 1),
            includeReverseComplement: false, clipTips: false, removeBubbles: false);

    private static string ReverseComplementOf(string seq) =>
        new string(seq.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static int BranchNodeCount(string seq, int k) =>
        SequenceAssembler.BuildDeBruijnGraph(new[] { seq }, k).Values.Count(v => v.Distinct().Count() >= 2);

    /// <summary>
    /// INV-DS (M): the default, double-stranded graph (Velvet twin nodes) is strand symmetric — assembling the reverse
    /// complements of the reads yields the same contigs (odd k: no k-mer is its own reverse complement).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Dbg_DoubleStrandedDefault_IsStrandSymmetric()
    {
        return Prop.ForAll(DnaReadArbitrary(25), DnaReadArbitrary(25), (a, b) =>
        {
            var prm = new SequenceAssembler.AssemblyParameters(KmerSize: 7, MinContigLength: 1);
            var forward = SequenceAssembler.AssembleDeBruijn(new[] { a, b }, prm, includeReverseComplement: true, clipTips: false, removeBubbles: false).Contigs;
            var reverse = SequenceAssembler.AssembleDeBruijn(new[] { ReverseComplementOf(a), ReverseComplementOf(b) }, prm, includeReverseComplement: true, clipTips: false, removeBubbles: false).Contigs;

            return forward.OrderBy(c => c, StringComparer.Ordinal).SequenceEqual(reverse.OrderBy(c => c, StringComparer.Ordinal))
                .Label($"strand asymmetry: [{string.Join(",", forward)}] vs [{string.Join(",", reverse)}]");
        });
    }

    /// <summary>
    /// INV-1 (P): When a sequence has no repeated (k-1)-mer its de Bruijn graph is a simple path, so
    /// its single maximal non-branching path reconstructs exactly that sequence as a single contig.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Dbg_UnambiguousSequence_IsReconstructedExactly()
    {
        return Prop.ForAll(DnaReadArbitrary(25), seq =>
        {
            const int k = 10; // (k-1)=9-mer nodes
            var km1mers = Enumerable.Range(0, seq.Length - (k - 1) + 1).Select(i => seq.Substring(i, k - 1));
            bool unambiguous = km1mers.Distinct().Count() == seq.Length - (k - 1) + 1;
            if (!unambiguous)
                return true.Label("skip: repeated (k-1)-mer");

            var contigs = Dbg(new[] { seq }, k).Contigs;
            return (contigs.Count == 1 && contigs[0] == seq)
                .Label($"reconstruction failed: got [{string.Join(",", contigs)}], expected {seq}");
        });
    }

    /// <summary>
    /// INV-2 (M): Increasing k removes repeat-induced branching. A sequence with a repeated 4-mer
    /// branches at k=5 (4-mer nodes) but the branch disappears once the (k-1)-mer is longer than the
    /// repeat (k=9, 8-mer nodes).
    /// </summary>
    [Test]
    [Category("Property")]
    public void Dbg_LargerK_ReducesBranching()
    {
        const string seq = "AAAATTTTAAAACCCC"; // 4-mer "AAAA" repeats at offsets 0 and 8
        int branchSmallK = BranchNodeCount(seq, 5);
        int branchLargeK = BranchNodeCount(seq, 9);

        Assert.Multiple(() =>
        {
            Assert.That(branchSmallK, Is.GreaterThan(0), "the repeated 4-mer must branch at k=5");
            Assert.That(branchLargeK, Is.LessThan(branchSmallK), "larger k must not increase branching");
            Assert.That(branchLargeK, Is.EqualTo(0), "an 8-mer node no longer captures the 4-mer repeat");
        });
    }

    /// <summary>
    /// INV-3 (R): Reported assembly statistics are internally consistent — total length equals the
    /// sum of contig lengths and the longest-contig length equals the maximum contig length.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Dbg_ResultFields_AreConsistent()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            var result = Dbg(reads, 4);
            int sum = result.Contigs.Sum(c => c.Length);
            int max = result.Contigs.Count == 0 ? 0 : result.Contigs.Max(c => c.Length);
            return (result.TotalLength == sum && result.LongestContig == max
                    && result.Contigs.All(c => c.Length >= 1))
                .Label($"inconsistent stats: TotalLength={result.TotalLength} vs {sum}, LongestContig={result.LongestContig} vs {max}");
        });
    }

    /// <summary>
    /// INV-4 (D): De Bruijn assembly is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Dbg_IsDeterministic()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
            Dbg(reads, 4).Contigs.SequenceEqual(Dbg(reads, 4).Contigs)
                .Label("AssembleDeBruijn must be deterministic"));
    }

    /// <summary>
    /// INV-5 (boundary): empty input yields an empty assembly; k &lt; 2 is rejected by the graph builder.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Dbg_Boundaries()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Dbg(Array.Empty<string>(), 4).Contigs, Is.Empty, "no reads → no contigs");
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.BuildDeBruijnGraph(new[] { "ACGT" }, 1));
        });
    }

    #endregion

    #region ASSEMBLY-MERGE-001: P: merged length ≥ longer contig; P: result is a superstring (overlap collapsed once); D: deterministic

    // MergeContigs collapses a known suffix/prefix overlap of length l so the shared region appears
    // once: merged = contig1 + contig2[l:], length |c1|+|c2|−l (Langmead SCS notes). l = 0 is plain
    // concatenation; l < 0 or l > min length is not an overlap and throws (F-MERGE-1).

    private static string RandDna(Random rng, int len)
    {
        const string bases = "ACGT";
        var chars = new char[len];
        for (int i = 0; i < len; i++) chars[i] = bases[rng.Next(4)];
        return new string(chars);
    }

    /// <summary>Two random contigs plus an arbitrary (possibly invalid) overlap length 0..15.</summary>
    private static Arbitrary<(string c1, string c2, int overlap)> MergeArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            return (RandDna(rng, 3 + rng.Next(8)), RandDna(rng, 3 + rng.Next(8)), rng.Next(0, 16));
        }).ToArbitrary();

    /// <summary>A pair sharing a genuine overlap g: c1 = prefix+g, c2 = g+suffix, overlap = |g|.</summary>
    private static Arbitrary<(string c1, string c2, int overlap)> GenuineOverlapArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            int l = 1 + rng.Next(5);
            string g = RandDna(rng, l);
            string c1 = RandDna(rng, rng.Next(6)) + g;
            string c2 = g + RandDna(rng, rng.Next(6));
            return (c1, c2, l);
        }).ToArbitrary();

    /// <summary>
    /// INV-1 (P): The merged length is |c1|+|c2|−l for a valid overlap 0 ≤ l ≤ min length (an
    /// out-of-range l throws ArgumentOutOfRangeException), and is never shorter than the longer contig.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Merge_Length_IsCorrectAndAtLeastLongerContig()
    {
        return Prop.ForAll(MergeArbitrary(), t =>
        {
            var (c1, c2, l) = t;
            bool validOverlap = l >= 0 && l <= Math.Min(c1.Length, c2.Length);
            if (!validOverlap)
            {
                try { SequenceAssembler.MergeContigs(c1, c2, l); }
                catch (ArgumentOutOfRangeException) { return true.Label("out-of-range overlap rejected"); }
                return false.Label($"overlap {l} outside [0, min length] must throw");
            }

            string merged = SequenceAssembler.MergeContigs(c1, c2, l);
            int expected = c1.Length + c2.Length - l;
            return (merged.Length == expected && merged.Length >= Math.Max(c1.Length, c2.Length))
                .Label($"merged length {merged.Length} ≠ expected {expected}");
        });
    }

    /// <summary>
    /// INV-2 (P, superstring): for a genuine suffix/prefix overlap the merged contig contains both
    /// inputs — c1 is its prefix and c2 is its suffix — with the shared region collapsed once.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Merge_GenuineOverlap_YieldsSuperstring()
    {
        return Prop.ForAll(GenuineOverlapArbitrary(), t =>
        {
            var (c1, c2, l) = t;
            string merged = SequenceAssembler.MergeContigs(c1, c2, l);
            return (merged.StartsWith(c1, StringComparison.Ordinal)
                    && merged.EndsWith(c2, StringComparison.Ordinal)
                    && merged.Length == c1.Length + c2.Length - l)
                .Label($"merge of overlap {l}: '{merged}' is not a superstring of '{c1}' and '{c2}'");
        });
    }

    /// <summary>
    /// INV-3 (D): Merging is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Merge_IsDeterministic()
    {
        return Prop.ForAll(MergeArbitrary(), t =>
        {
            var (c1, c2, l) = t;
            l = Math.Min(l, Math.Min(c1.Length, c2.Length)); // keep the overlap in range
            return (SequenceAssembler.MergeContigs(c1, c2, l) == SequenceAssembler.MergeContigs(c1, c2, l))
                .Label("MergeContigs must be deterministic");
        });
    }

    /// <summary>
    /// INV-4 (boundary): overlap 0 concatenates, negative and over-long overlaps throw; the
    /// canonical Langmead trace BAA + AAB at overlap 2 collapses to BAAB.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Merge_BoundaryAndGoldenCases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.MergeContigs("BAA", "AAB", 2), Is.EqualTo("BAAB"), "overlap collapsed once");
            Assert.That(SequenceAssembler.MergeContigs("ACGT", "TGCA", 0), Is.EqualTo("ACGTTGCA"), "no overlap → concat");
            Assert.That(() => SequenceAssembler.MergeContigs("ACGT", "TGCA", -1),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "negative overlap → rejected");
            Assert.That(() => SequenceAssembler.MergeContigs("AC", "GT", 5),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(), "overlap > shorter contig → rejected");
        });
    }

    #endregion

    #region ASSEMBLY-OLC-001: R: every read ends up in a contig; P: reported overlaps ≥ minOverlap; P: clean tiling reconstructs the genome; D: deterministic

    // AssembleOLC follows Overlap-Layout-Consensus (Compeau et al. 2011; Langmead OLC notes): find
    // suffix/prefix overlaps ≥ minOverlap, greedily chain reads by best overlap, emit the merged
    // superstring of each chain.

    private static SequenceAssembler.AssemblyResult Olc(string[] reads, int minOverlap) =>
        SequenceAssembler.AssembleOLC(reads,
            new SequenceAssembler.AssemblyParameters(MinOverlap: minOverlap, MinIdentity: 0.9, MinContigLength: 1));

    /// <summary>
    /// INV-1 (P, reconstruction): a clean overlapping tiling of a non-repetitive genome is
    /// reassembled into the original sequence as a single contig.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Olc_CleanTiling_ReconstructsGenome()
    {
        const string genome = "TTGACCAGTCGAATGCCTAGGCATTACGGT"; // 30 bp, non-repetitive
        // Windows of length 12, step 6 → consecutive reads overlap by 6.
        var reads = new[]
        {
            genome.Substring(0, 12),
            genome.Substring(6, 12),
            genome.Substring(12, 12),
            genome.Substring(18, 12),
        };
        var contigs = Olc(reads, minOverlap: 5).Contigs;

        Assert.That(contigs, Has.Count.EqualTo(1));
        Assert.That(contigs[0], Is.EqualTo(genome), "clean tiling must reconstruct the genome");
    }

    /// <summary>
    /// INV-2 (P): Every reported overlap is at least minOverlap and at most the shorter read length
    /// (a suffix/prefix overlap cannot exceed either read).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Olc_ReportedOverlaps_MeetMinOverlap()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            const int minOverlap = 3;
            var overlaps = SequenceAssembler.FindAllOverlaps(reads, minOverlap, 0.9);
            bool ok = overlaps.All(o =>
                o.OverlapLength >= minOverlap &&
                o.OverlapLength <= Math.Min(reads[o.ReadIndex1].Length, reads[o.ReadIndex2].Length));
            return ok.Label("an overlap was below minOverlap or longer than a read");
        });
    }

    /// <summary>
    /// INV-3 (R): With reads present and no length filter, the assembly produces at least one contig
    /// and every contig has positive length (each read is placed in some contig).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Olc_ProducesAtLeastOneContig()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
        {
            var contigs = Olc(reads, minOverlap: 3).Contigs;
            return (contigs.Count >= 1 && contigs.All(c => c.Length >= 1))
                .Label($"expected ≥1 non-empty contig, got {contigs.Count}");
        });
    }

    /// <summary>
    /// INV-4 (D): OLC assembly is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Olc_IsDeterministic()
    {
        return Prop.ForAll(AlignedReadsArbitrary(), reads =>
            Olc(reads, 3).Contigs.SequenceEqual(Olc(reads, 3).Contigs)
                .Label("AssembleOLC must be deterministic"));
    }

    /// <summary>
    /// INV-5 (boundary): empty input yields an empty assembly.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Olc_EmptyInput_YieldsNoContigs()
    {
        Assert.That(Olc(Array.Empty<string>(), 3).Contigs, Is.Empty);
    }

    #endregion

    #region ASSEMBLY-SCAFFOLD-001: P: each contig placed exactly once; P: order respects links; R: gap sizes ≥ 0; D: deterministic

    // Scaffold orders contigs along paired-end link paths, separating consecutive contigs by a run of
    // gap characters (ABySS 2.0, Jackman et al. 2017). A non-positive gap estimate is emitted as the
    // GenBank unknown-gap length (100). Each contig is placed in at most one scaffold.

    /// <summary>Generates 2..5 gap-free (ACGT) contigs and up to 4 random links (distinct, in-range endpoints) over their indices.</summary>
    private static Arbitrary<(string[] contigs, (int, int, int)[] links)> ScaffoldArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            int n = 2 + rng.Next(4);
            var contigs = new string[n];
            for (int i = 0; i < n; i++) contigs[i] = RandDna(rng, 4 + rng.Next(5));

            int m = rng.Next(5);
            var links = new (int, int, int)[m];
            for (int k = 0; k < m; k++)
            {
                int c1 = rng.Next(n);
                int c2 = (c1 + 1 + rng.Next(n - 1)) % n; // a self-link is invalid input (A5-6)
                links[k] = (c1, c2, rng.Next(-2, 150));
            }
            return (contigs, links);
        }).ToArbitrary();

    /// <summary>
    /// INV-1 (P): Every contig is placed exactly once. Contigs contain no gap character, so the
    /// non-gap characters of all scaffolds equal the total contig length minus the collapsed
    /// overlaps; an overlap is collapsed only for a negative estimate d, by −d bases (Jackman et al.
    /// 2017; ABySS MergeContigs), so total − Σ(−d over negative links) ≤ stripped ≤ total; every
    /// contig still occurs verbatim (forward links, agreeing overlap) in some scaffold.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Scaffold_PlacesEachContigExactlyOnce()
    {
        return Prop.ForAll(ScaffoldArbitrary(), input =>
        {
            var (contigs, links) = input;
            var scaffolds = SequenceAssembler.Scaffold(contigs, links);
            long stripped = scaffolds.Sum(s => s.Count(ch => ch != 'N'));
            long total = contigs.Sum(c => (long)c.Length);
            long maxCollapsed = links.Where(l => l.Item3 < 0).Sum(l => -(long)l.Item3);
            bool verbatim = contigs.All(c => scaffolds.Any(s => s.Contains(c)));
            return (stripped <= total && stripped >= total - maxCollapsed && verbatim)
                .Label($"contig content {stripped} vs total {total} (collapse ≤ {maxCollapsed}); verbatim={verbatim}");
        });
    }

    /// <summary>
    /// INV-2 (R): Every maximal run of the gap character has positive length — gaps are never negative
    /// (a non-positive estimate becomes the 100-character unknown gap).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Scaffold_GapRuns_ArePositive()
    {
        return Prop.ForAll(ScaffoldArbitrary(), input =>
        {
            var (contigs, links) = input;
            var scaffolds = SequenceAssembler.Scaffold(contigs, links);
            foreach (string s in scaffolds)
            {
                int run = 0;
                foreach (char ch in s)
                {
                    if (ch == 'N') run++;
                    else { if (run < 0) return false.Label("negative gap"); run = 0; }
                }
            }
            // A gap-free contig set never starts/ends a scaffold with 'N'.
            bool noEdgeGaps = scaffolds.All(s => s.Length == 0 || (s[0] != 'N' && s[^1] != 'N'));
            return noEdgeGaps.Label("a scaffold began or ended with a gap");
        });
    }

    /// <summary>
    /// INV-3 (P, order respects links): a link chain 0→1→2 places the contigs in that order with the
    /// requested gap sizes; a non-positive gap becomes the 100-character unknown gap.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Scaffold_LinkChain_PreservesOrderAndGaps()
    {
        var contigs = new[] { "AAAA", "CCCC", "GGGG" };
        var links = new[] { (0, 1, 3), (1, 2, -1) };
        var scaffolds = SequenceAssembler.Scaffold(contigs, links);

        Assert.That(scaffolds, Has.Count.EqualTo(1));
        Assert.That(scaffolds[0], Is.EqualTo("AAAA" + new string('N', 3) + "CCCC" + new string('N', 100) + "GGGG"),
            "scaffold must follow link order with the requested (and unknown) gaps");
    }

    /// <summary>
    /// INV-4 (D): Scaffolding is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Scaffold_IsDeterministic()
    {
        return Prop.ForAll(ScaffoldArbitrary(), input =>
        {
            var (contigs, links) = input;
            return SequenceAssembler.Scaffold(contigs, links)
                .SequenceEqual(SequenceAssembler.Scaffold(contigs, links))
                .Label("Scaffold must be deterministic");
        });
    }

    /// <summary>
    /// INV-5 (boundary): with no links every contig becomes its own single-contig scaffold, in order.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Scaffold_NoLinks_OneScaffoldPerContig()
    {
        var contigs = new[] { "ACGT", "TTTT", "GGCC" };
        var scaffolds = SequenceAssembler.Scaffold(contigs, Array.Empty<(int, int, int)>());
        Assert.That(scaffolds, Is.EqualTo(contigs));
    }

    #endregion

    #region ASSEMBLY-STATS-001: R: N50 ≥ 0 and within length range; P: total length = Σ contig lengths; M: longer contigs → higher N50; D: deterministic

    // N50 is the length of the shortest contig in the smallest set of longest contigs covering ≥ 50%
    // of the assembly (Miller, Koren & Sutton 2010). Total length is the sum of contig lengths.

    private static Arbitrary<int[]> LengthsArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            int n = 1 + rng.Next(6);
            var arr = new int[n];
            for (int i = 0; i < n; i++) arr[i] = 1 + rng.Next(1000);
            return arr;
        }).ToArbitrary();

    /// <summary>
    /// INV-1 (R): N50 is non-negative and, for a non-empty assembly, lies within the contig-length
    /// range (it is itself one of the contig lengths).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Stats_N50_IsWithinLengthRange()
    {
        return Prop.ForAll(LengthsArbitrary(), lengths =>
        {
            int n50 = GenomeAssemblyAnalyzer.CalculateN50(lengths);
            return (n50 >= lengths.Min() && n50 <= lengths.Max())
                .Label($"N50={n50} outside [{lengths.Min()},{lengths.Max()}]");
        });
    }

    /// <summary>
    /// INV-2 (P): Total assembly length equals the sum of contig lengths, and the largest/smallest
    /// contig metrics match the extremes.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Stats_TotalLength_EqualsSumOfContigs()
    {
        return Prop.ForAll(LengthsArbitrary(), lengths =>
        {
            var seqs = lengths.Select((len, i) => ($"c{i}", new string('A', len)));
            var stats = GenomeAssemblyAnalyzer.CalculateStatistics(seqs);
            return (stats.TotalLength == lengths.Sum(l => (long)l)
                    && stats.LargestContig == lengths.Max()
                    && stats.SmallestContig == lengths.Min()
                    && stats.TotalSequences == lengths.Length)
                .Label($"total {stats.TotalLength} ≠ Σ {lengths.Sum(l => (long)l)}");
        });
    }

    /// <summary>
    /// INV-3 (M): N50 grows with contig length — scaling every contig by a constant scales N50 by the
    /// same constant (longer contigs ⇒ proportionally larger N50).
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Stats_N50_ScalesWithContigLength()
    {
        return Prop.ForAll(LengthsArbitrary(), lengths =>
        {
            int n50 = GenomeAssemblyAnalyzer.CalculateN50(lengths);
            int n50Scaled = GenomeAssemblyAnalyzer.CalculateN50(lengths.Select(l => l * 3).ToArray());
            return (n50Scaled == 3 * n50).Label($"N50 scaling broken: {n50Scaled} ≠ 3×{n50}");
        });
    }

    /// <summary>
    /// INV-4 (D): Statistics are deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Stats_AreDeterministic()
    {
        return Prop.ForAll(LengthsArbitrary(), lengths =>
            (GenomeAssemblyAnalyzer.CalculateN50(lengths) == GenomeAssemblyAnalyzer.CalculateN50(lengths))
                .Label("CalculateN50 must be deterministic"));
    }

    /// <summary>
    /// INV-5 (golden/boundary): the textbook N50 of {2,3,4,5,6} is 5; an empty assembly has N50 0.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Stats_GoldenAndBoundary()
    {
        Assert.Multiple(() =>
        {
            // Sorted desc 6,5,4,3,2 (total 20); cumulative reaches ≥50% (10) at 5 → N50 = 5.
            Assert.That(GenomeAssemblyAnalyzer.CalculateN50(new[] { 2, 3, 4, 5, 6 }), Is.EqualTo(5));
            Assert.That(GenomeAssemblyAnalyzer.CalculateN50(Array.Empty<int>()), Is.EqualTo(0));
        });
    }

    #endregion

    #region ASSEMBLY-TRIM-001: P: trimmed read is a substring no longer than the original; M: higher cutoff → shorter reads; D: deterministic

    // QualityTrimReads applies the cutadapt/BWA running-sum trimming to the 3' end (single cutoff = cutadapt -q C) and drops reads
    // whose surviving window is shorter than minLength. A higher quality cutoff can only shrink the
    // kept window; a cutoff < 1 disables trimming.

    /// <summary>Generates 1..4 reads of length 30 with random Phred+33 qualities (Q 0..40).</summary>
    private static Arbitrary<(string seq, string qual)[]> TrimReadsArbitrary() =>
        Gen.Choose(0, int.MaxValue).Select(seed =>
        {
            var rng = new Random(seed);
            int n = 1 + rng.Next(4);
            const int len = 30;
            var reads = new (string, string)[n];
            for (int r = 0; r < n; r++)
            {
                var seq = new char[len];
                var qual = new char[len];
                for (int i = 0; i < len; i++)
                {
                    seq[i] = "ACGT"[rng.Next(4)];
                    qual[i] = (char)(33 + rng.Next(41)); // Phred 0..40
                }
                reads[r] = (new string(seq), new string(qual));
            }
            return reads;
        }).ToArbitrary();

    /// <summary>
    /// INV-1 (P): With no length filter, each trimmed read is a substring of its source read and no
    /// longer than it — trimming only removes end bases, never adds or substitutes any.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Trim_Result_IsShorterSubstringOfSource()
    {
        return Prop.ForAll(TrimReadsArbitrary(), reads =>
        {
            var trimmed = SequenceAssembler.QualityTrimReads(reads, minQuality: 20, minLength: 0);
            // minLength:0 keeps one output per read, in order.
            for (int i = 0; i < reads.Length; i++)
            {
                if (trimmed[i].Length > reads[i].seq.Length) return false.Label("trimmed longer than source");
                if (trimmed[i].Length > 0 && !reads[i].seq.Contains(trimmed[i], StringComparison.Ordinal))
                    return false.Label($"read {i}: trimmed not a substring of source");
            }
            return true.Label("all trimmed reads are shorter substrings");
        });
    }

    /// <summary>
    /// INV-2 (P, count): the number of surviving reads never exceeds the input count.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Trim_SurvivorCount_DoesNotExceedInput()
    {
        return Prop.ForAll(TrimReadsArbitrary(), reads =>
        {
            var trimmed = SequenceAssembler.QualityTrimReads(reads, minQuality: 20, minLength: 10);
            return (trimmed.Count <= reads.Length).Label($"more survivors ({trimmed.Count}) than reads ({reads.Length})");
        });
    }

    /// <summary>
    /// INV-3 (M): A higher quality cutoff yields reads no longer than a lower cutoff — the kept window
    /// shrinks monotonically with the cutoff.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Trim_HigherCutoff_ProducesShorterReads()
    {
        return Prop.ForAll(TrimReadsArbitrary(), reads =>
        {
            var low = SequenceAssembler.QualityTrimReads(reads, minQuality: 2, minLength: 0);
            var mid = SequenceAssembler.QualityTrimReads(reads, minQuality: 20, minLength: 0);
            var high = SequenceAssembler.QualityTrimReads(reads, minQuality: 40, minLength: 0);
            for (int i = 0; i < reads.Length; i++)
            {
                if (!(high[i].Length <= mid[i].Length && mid[i].Length <= low[i].Length))
                    return false.Label($"read {i}: lengths not monotone ({low[i].Length},{mid[i].Length},{high[i].Length})");
            }
            return true.Label("trimmed lengths monotone in cutoff");
        });
    }

    /// <summary>
    /// INV-4 (D): Trimming is deterministic.
    /// </summary>
    [FsCheck.NUnit.Property]
    public Property Trim_IsDeterministic()
    {
        return Prop.ForAll(TrimReadsArbitrary(), reads =>
            SequenceAssembler.QualityTrimReads(reads, 20, 10)
                .SequenceEqual(SequenceAssembler.QualityTrimReads(reads, 20, 10))
                .Label("QualityTrimReads must be deterministic"));
    }

    /// <summary>
    /// INV-5 (golden/boundary): a uniformly high-quality read is kept intact; an all-low-quality read
    /// is trimmed away; a cutoff &lt; 1 disables trimming and keeps the full read.
    /// </summary>
    [Test]
    [Category("Property")]
    public void Trim_GoldenAndBoundary()
    {
        const string seq = "ACGTACGTACGTACGTACGT"; // 20 bp
        string high = new string('I', 20); // Phred 40
        string low = new string('!', 20);  // Phred 0

        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.QualityTrimReads(new[] { (seq, high) }, minQuality: 20, minLength: 10),
                Is.EqualTo(new[] { seq }), "uniformly high quality is kept intact");
            Assert.That(SequenceAssembler.QualityTrimReads(new[] { (seq, low) }, minQuality: 20, minLength: 10),
                Is.Empty, "all-low-quality read is trimmed away and dropped");
            Assert.That(SequenceAssembler.QualityTrimReads(new[] { (seq, low) }, minQuality: 0, minLength: 10),
                Is.EqualTo(new[] { seq }), "cutoff < 1 disables trimming");
        });
    }

    #endregion
}
