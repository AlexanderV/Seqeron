// Continuation of AssemblyProperties.cs (R16-WP19 C4 file split: ASSEMBLY-SCAFFOLD-001 / STATS-001 / TRIM-001 regions, unchanged).
using FsCheck;
using FsCheck.Fluent;

namespace Seqeron.Genomics.Tests.Properties;

public partial class AssemblyProperties
{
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
