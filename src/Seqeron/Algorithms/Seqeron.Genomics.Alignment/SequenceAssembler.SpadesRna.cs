using System.Globalization;
using Seqeron.Genomics.Infrastructure;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;
using static Seqeron.Genomics.Alignment.SequenceAssembler.PeExtend;

namespace Seqeron.Genomics.Alignment;

// spades.py --rna (rnaSPAdes), ablab/spades v3.15.5: the config layers simplification.info + mda_mode.info + rna_mode.info (spades_iteration_stage.add_configs), the k list of
// spades_stage.rna_k_values, the RNA graph passes (construction.cpp EarlyATClipper, simplification.cpp InitialCleaningRNA / "AT Tips", ss_edge_split.cpp), the per-library strand
// coverage of pair_info_count.cpp, the multi-path extenders of extenders_logic.cpp and the gene / isoform names of io_support.hpp.

/// <summary>The <c>--ss</c> option of <c>spades.py --rna</c>: the strand specificity of the RNA-Seq libraries.</summary>
public enum SpadesStrandSpecificity
{
    /// <summary>Not strand-specific (default).</summary>
    None = 0,

    /// <summary><c>--ss fr</c>: the first read (after the library orientation) has the orientation of the transcript.</summary>
    Forward = 1,

    /// <summary><c>--ss rf</c>: the first read is antisense to the transcript.</summary>
    Reverse = 2,
}

/// <summary>One record of <c>transcripts.fasta</c> (or of a filtered variant).</summary>
/// <param name="Name">The SPAdes record name <c>NODE_&lt;n&gt;_length_&lt;l&gt;_cov_&lt;c&gt;_g&lt;gene&gt;_i&lt;isoform&gt;</c>.</param>
/// <param name="Sequence">The transcript (gaps as runs of N).</param>
/// <param name="Gene">The gene number: transcripts that share an edge longer than 300 bases form one gene.</param>
/// <param name="Isoform">The number of the isoform within its gene, in output order.</param>
/// <param name="Coverage">Average (k+1)-mer coverage of the path.</param>
public sealed record SpadesTranscript(string Name, string Sequence, int Gene, int Isoform, double Coverage);

/// <summary>Result of <see cref="SequenceAssembler.AssembleDeBruijnSpadesRna"/>.</summary>
/// <param name="Transcripts"><c>transcripts.fasta</c> (the <c>path_cleaning</c> filtration).</param>
/// <param name="SoftFilteredTranscripts"><c>soft_filtered_transcripts.fasta</c> (<c>soft_path_cleaning</c>).</param>
/// <param name="HardFilteredTranscripts"><c>hard_filtered_transcripts.fasta</c> (<c>hard_path_cleaning</c>).</param>
/// <param name="KSizes">The k values that were used.</param>
public sealed record SpadesRnaResult(
    IReadOnlyList<SpadesTranscript> Transcripts, IReadOnlyList<SpadesTranscript> SoftFilteredTranscripts, IReadOnlyList<SpadesTranscript> HardFilteredTranscripts, IReadOnlyList<int> KSizes)
{
    /// <summary>The files of the run (<c>transcripts.fasta</c>, <c>.paths</c>, the filtered sets, graphs); null without <c>outputFiles</c> or when no k stage ran.</summary>
    public SpadesOutputFiles? Files { get; init; }
}

public static partial class SequenceAssembler
{
    #region SPAdes --rna (rnaSPAdes)

    /// <summary><c>options_storage.RNA_MIN_K</c>, <c>RNA_MAX_LOWER_K</c> and <c>MAX_K</c>.</summary>
    private const int SpadesRnaMinK = 29, SpadesRnaMaxLowerK = 55, SpadesMaxK = 127;

    /// <summary><c>rna_mode.info</c> <c>min_edge_length_for_is_count</c>.</summary>
    internal const int SpadesRnaPairInfoMinEdgeLength = 500;

    /// <summary><c>rna_mode.info</c> <c>simp.tc</c> / <c>simp.dead_end</c>.</summary>
    private const string SpadesRnaTipCondition = "{ mmm 3 tc_lb 4, cb 100000, rctc 0.5 } { tc_lb 2, cb 1, rctc 10000 }";
    private const string SpadesRnaDeadEndCondition = "{ tc_lb 3.5, cb 2 }";

    /// <summary><c>TranscriptNameGenerator(g, min_edge_len = 300)</c>.</summary>
    private const int SpadesRnaGeneEdgeLength = 300;

    /// <summary>
    /// The <c>-k auto</c> list of <c>spades.py --rna</c> (<c>spades_stage.rna_k_values</c>): the upper k is about half the read length, the lower k about a third of it (between 29 and 55), both odd;
    /// one k when they cross.
    /// </summary>
    /// <param name="readLength">The read length of <see cref="SpadesRnaReadLength"/>.</param>
    public static IReadOnlyList<int> SpadesRnaAutoKSizes(int readLength)
    {
        int upper = readLength / 2 - 1;
        if (upper % 2 == 0) upper--;
        int lower = Math.Min(Math.Max(readLength / 3, SpadesRnaMinK), SpadesRnaMaxLowerK);
        if (lower % 2 == 0) lower--;
        bool iterative = upper > lower;
        if (upper < SpadesRnaMinK && readLength > SpadesRnaMinK) upper = SpadesRnaMinK;
        if (upper > SpadesMaxK) upper = SpadesMaxK;
        return iterative ? new[] { lower, upper } : new[] { upper };
    }

    /// <summary>
    /// The read length of the RNA k list (<c>support.get_reads_length</c>): the smallest over the read files of the longest of the first 10,000 reads of each file (not the largest, as for the other modes).
    /// </summary>
    public static int SpadesRnaReadLength(IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary>? libraries = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var lengths = new List<int>();
        var inLibrary = new bool[reads.Count];
        void Sample(IEnumerable<int> indices)
        {
            var sample = indices.Take(SpadesReadLengthSample).ToList();
            if (sample.Count > 0) lengths.Add(sample.Max(i => reads[i]?.Length ?? 0));
        }

        foreach (var library in libraries ?? Array.Empty<SpadesPairedLibrary>())
        {
            if (library.Type == SpadesLibraryType.SingleReads)
            {
                var own = (library.SingleReadIndices ?? Array.Empty<int>()).Where(i => i >= 0 && i < reads.Count).ToList();
                foreach (int i in own.Concat(library.MergedReadIndices ?? Array.Empty<int>()))
                    if (i >= 0 && i < reads.Count) inLibrary[i] = true;
                Sample(own);
                continue;
            }

            IEnumerable<(int, int)> pairs = library.Pairs ?? Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1));
            var list = pairs.Where(p => p.Item1 >= 0 && p.Item2 >= 0 && p.Item1 < reads.Count && p.Item2 < reads.Count).ToList();
            foreach (var (a, b) in list) { inLibrary[a] = true; inLibrary[b] = true; }
            foreach (int i in library.MergedReadIndices ?? Array.Empty<int>())        // rna_k_values: get_reads_length ignores "merged reads"
                if (i >= 0 && i < reads.Count) inLibrary[i] = true;
            Sample(list.Select(p => p.Item1));
            Sample(list.Select(p => p.Item2));
        }

        Sample(Enumerable.Range(0, reads.Count).Where(i => !inLibrary[i]));
        return lengths.Count == 0 ? 0 : lengths.Min();
    }

    /// <summary>The <c>simp</c> options of <c>mda_mode.info</c> + <c>rna_mode.info</c> that are not engine values.</summary>
    internal static SpadesSimplificationOptions SpadesRnaSimplification() => new()
    {
        FinalTipClipperCondition = "{ tc_lb 3.5, cb 100000, rctc 10000 }",       // mda_mode.info final_tc
        FinalBulgeRemover = true,
        ComplexBulgeRemover = true,
        DeadEndCondition = SpadesRnaDeadEndCondition,
        RelativeCoverageEcRemover = true,
        RelativeCoverageEcMaxLength = 30,
        RelativeCoverageEcRatio = 1.0,
        RelativeCoverageComponentRemover = true,
        RelativeCoverageComponentGap = 20.0,
        RelativeCoverageComponentMaxCoverageCoefficient = 5.0,
        HiddenEcRelativeThreshold = 5.0,
    };

    /// <summary>The engine values of <c>rna_mode.info</c>: <c>br</c> (max_coverage 1e6, max_relative_coverage 1e5), <c>ec { ec_lb 30, icb 200, rcec_cb 1.0 }</c>, the tip clipper condition and no init cleaning.</summary>
    private static SpadesConfig SpadesRnaConfig(SpadesSimplificationOptions options)
        => new(3.0, 100, 1000000.0, 100000.0, 3, 0.1, 1000, 3000, false, -1.0, false, options)
        {
            Rna = true,
            TipConditionText = SpadesRnaTipCondition,
            EcTipCoefficient = null,
            EcLengthBonus = 30,
            CycleEcBound = 200.0,
            EcRelativeCoverage = 1.0,
            InitTipClipper = false,
            InitEcRemover = false,
            FinalBrMaxCoverage = 1000000.0,
            FinalBrRelativeCoverage = 100000.0,
        };

    /// <summary>The <c>pe.params</c> of <c>mda_mode.info</c> + <c>rna_mode.info</c>.</summary>
    internal static SpadesPathExtendOptions SpadesRnaPathExtendOptions() => new()
    {
        SingleThreshold = 0.05,
        WeightThreshold = 0.6,
        OldScaffoldingMode = true,
        UnevenDepth = true,
        MultiPathExtend = true,
        MaxPathDifference = 0,
        OverlapRemoval = false,
        LoopTraversal = false,
        PathFiltrations = new[] { SpadesPathFiltration.Default, SpadesPathFiltration.Soft, SpadesPathFiltration.Hard },
    };

    /// <summary>The pair-info options of a call that gives none: those of the mode; with <c>--rna</c> the strand specificity (<c>--ss</c>) of the simplification options
    /// (<c>spades_iteration_stage.py</c> writes <c>ss { ss_enabled, antisense }</c> into the one config every stage reads). PathExtend takes it from the pair-info result.</summary>
    private static SpadesPairInfoOptions SpadesDefaultPairOptions(SpadesAssemblyMode mode, SpadesSimplificationOptions? options)
    {
        var preset = SpadesPairInfoOptions.ForMode(mode);
        return mode == SpadesAssemblyMode.Rna && options is { StrandSpecificity: not SpadesStrandSpecificity.None }
            ? preset with { StrandSpecificity = options.StrandSpecificity }
            : preset;
    }

    /// <summary>The input restrictions of <c>spades.py --rna</c>: paired-end and unpaired reads, trusted / untrusted contigs, PacBio and Nanopore; no mate pairs, no Sanger reads, no <c>tslr</c> or <c>path-extend-contigs</c> library, no <c>--careful</c>.</summary>
    private static void ValidateSpadesRna(IReadOnlyList<SpadesPairedLibrary> libraries, IReadOnlyList<SpadesContigLibrary>? contigLibraries, bool careful)
    {
        if (careful)
            throw new ArgumentException("spades.py: you cannot specify --mismatch-correction or --careful in RNA-Seq mode!", nameof(careful));
        if (libraries.Any(l => IsSpadesMatePair(l.Type)) || (contigLibraries?.Any(l => l.Type is SpadesContigLibraryType.Sanger or SpadesContigLibraryType.Tslr or SpadesContigLibraryType.PathExtendContigs) ?? false))
            throw new ArgumentException("spades.py: you cannot specify any data types except paired-end, single, trusted-contigs, untrusted-contigs, pacbio, nanopore, fl-rna in RNA-Seq mode!", nameof(libraries));
    }

    /// <summary>
    /// <c>spades.py --rna</c> (rnaSPAdes) on reads: transcripts, their soft- and hard-filtered variants and the SPAdes record names with gene and isoform numbers. BayesHammer does not run in RNA mode
    /// (<c>--only-assembler</c> is implied).
    /// </summary>
    /// <param name="reads">The reads (consecutive mates for a paired library without explicit pairs).</param>
    /// <param name="libraries">Paired-end libraries over <paramref name="reads"/>; reads in no library are unpaired (<c>-s</c>). May be null or empty.</param>
    /// <param name="kSizes">Strictly increasing odd k values; null = <c>-k auto</c> (<see cref="SpadesRnaAutoKSizes"/>).</param>
    /// <param name="strandSpecificity"><c>--ss fr</c> / <c>--ss rf</c>.</param>
    /// <param name="coverageCutoff"><c>--cov-cutoff</c>.</param>
    /// <param name="contigLibraries"><c>--trusted-contigs</c> / <c>--untrusted-contigs</c> libraries.</param>
    /// <param name="readCoverageThreshold"><c>--read-cov-threshold</c> (<see cref="SpadesSimplificationOptions.ReadCoverageThreshold"/>).</param>
    /// <param name="outputFiles">Also return the files <c>spades.py</c> writes (<see cref="SpadesRnaResult.Files"/>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">A library type that RNA mode refuses; reads without nucleotides, or no (k+1)-mer in the reads and contigs of a k stage.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Invalid k sizes, libraries or strand specificity; reads too short for <c>-k auto</c>.</exception>
    public static SpadesRnaResult AssembleDeBruijnSpadesRna(
        IReadOnlyList<string> reads, IReadOnlyList<SpadesPairedLibrary>? libraries = null, IReadOnlyList<int>? kSizes = null,
        SpadesStrandSpecificity strandSpecificity = SpadesStrandSpecificity.None, SpadesCoverageCutoff? coverageCutoff = null,
        IReadOnlyList<SpadesContigLibrary>? contigLibraries = null, bool outputFiles = false, int readCoverageThreshold = 0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfNegative(readCoverageThreshold);
        if (!Enum.IsDefined(strandSpecificity)) throw new ArgumentOutOfRangeException(nameof(strandSpecificity), strandSpecificity, "Unknown strand specificity.");
        libraries ??= Array.Empty<SpadesPairedLibrary>();
        var empty = Array.Empty<SpadesTranscript>();
        if (reads.Count == 0) return new SpadesRnaResult(empty, empty, empty, kSizes ?? Array.Empty<int>());
        var k = kSizes ?? ResolveSpadesKSizes(null, reads, libraries, SpadesAssemblyMode.Rna);
        const SpadesAssemblyMode mode = SpadesAssemblyMode.Rna;
        var extended = AssembleDeBruijnSpadesPathExtend(reads, k, libraries,
            options: SpadesRnaSimplification() with { StrandSpecificity = strandSpecificity, ReadCoverageThreshold = readCoverageThreshold },
            pairOptions: SpadesPairInfoOptions.ForMode(mode) with { StrandSpecificity = strandSpecificity },
            pathExtendOptions: SpadesRnaPathExtendOptions() with { StrandSpecificity = strandSpecificity },
            mode: mode, coverageCutoff: coverageCutoff, contigLibraries: contigLibraries);
        // no edge survives construction and simplification (e.g. one read pair): spades.py ends normally and writes no transcripts
        if (extended.Distances.PairInfo.Edges.Count == 0) return new SpadesRnaResult(empty, empty, empty, k);

        var g = new PeGraph(new SpadesDeGraph(extended.Distances.PairInfo.Edges), extended.Distances.PairInfo.VertexPositions);
        var soft = extended.FilteredPaths.TryGetValue("soft", out var s) ? s : (IReadOnlyList<SpadesPathExtendPath>)Array.Empty<SpadesPathExtendPath>();
        var hard = extended.FilteredPaths.TryGetValue("hard", out var h) ? h : (IReadOnlyList<SpadesPathExtendPath>)Array.Empty<SpadesPathExtendPath>();
        return new SpadesRnaResult(SpadesTranscriptNames(g, extended.Scaffolds.Count > 0 ? extended.Scaffolds : extended.Contigs),
            SpadesTranscriptNames(g, soft), SpadesTranscriptNames(g, hard), k)
        {
            Files = outputFiles && extended.Distances.PairInfo.Edges.Count > 0 ? SpadesOutput(extended, mode, false, reads, libraries) : null,
        };
    }

    /// <summary>
    /// <c>TranscriptNameGenerator</c>: paths (with their reverse complements) that traverse a common edge longer than 300 are one gene (<c>TranscriptToGeneJoiner</c>, union-find); gene numbers are
    /// assigned in output order and the isoforms of a gene are counted in output order.
    /// </summary>
    private static IReadOnlyList<SpadesTranscript> SpadesTranscriptNames(PeGraph g, IReadOnlyList<SpadesPathExtendPath> paths)
    {
        var geneSets = new DisjointSets(paths.Count);

        var first = new Dictionary<int, int>();
        for (int i = 0; i < paths.Count; i++)
        {
            foreach (int e in paths[i].Edges)
            {
                foreach (int x in new[] { e, g.Conj(e) })
                {
                    if (g.Length(x) <= SpadesRnaGeneEdgeLength) continue;
                    if (!first.TryAdd(x, i)) geneSets.Union(first[x], i);
                }
            }
        }

        var genes = new Dictionary<int, int>();
        var isoforms = new Dictionary<int, int>();
        var result = new List<SpadesTranscript>(paths.Count);
        for (int i = 0; i < paths.Count; i++)
        {
            int root = geneSets.Find(i);
            if (!genes.TryGetValue(root, out int gene)) genes[root] = gene = genes.Count;
            int isoform = isoforms.GetValueOrDefault(root);
            isoforms[root] = isoform + 1;
            var p = paths[i];
            string name = string.Create(CultureInfo.InvariantCulture, $"NODE_{i + 1}_length_{p.Sequence.Length}_cov_{p.Coverage:F6}_g{gene}_i{isoform}");
            result.Add(new SpadesTranscript(name, p.Sequence, gene, isoform, p.Coverage));
        }

        return result;
    }

    // ------------------------------------------------------------------ strand coverage (SSCoverageFiller)

    private sealed partial class SpadesGraph
    {
        /// <summary>
        /// <c>SSCoverageFiller</c> over every read of one library: the number of mapped (k+1)-mers per edge divided by the edge length; without strand specificity each mapping counts for the edge and its
        /// conjugate.
        /// </summary>
        public Dictionary<int, double> StrandCoverage(IEnumerable<string> reads, bool symmetric)
        {
            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            var counts = new Dictionary<int, long>();
            foreach (string read in reads)
            {
                foreach (var m in MapSequence(read, k1, index))
                {
                    long n = m.mapEnd - m.mapStart;
                    counts[m.edge] = counts.GetValueOrDefault(m.edge) + n;
                    if (symmetric) counts[_edges[m.edge].Conj] = counts.GetValueOrDefault(_edges[m.edge].Conj) + n;
                }
            }

            return counts.ToDictionary(kv => kv.Key, kv => (double)kv.Value / Length(kv.Key));
        }

        // ------------------------------------------------------------ SSEdgeSplit
        private const int SsBinSize = 50, SsMinEdgeLength = 200;                     // rna_mode.info ss_coverage_splitter
        private const double SsMinEdgeCoverage = 5, SsCoverageMargin = 5, SsMinFlankingCoverage = 2;

        /// <summary>
        /// <c>SSEdgeSplit</c> (strand-specific data only): the read (k+1)-mers are counted in bins of 50 along every long covered edge and an edge whose coverage and reverse-complement coverage cross is
        /// split at the crossing (<c>SSCoverageSplitter</c>).
        /// </summary>
        public void SplitStrandSpecificEdges(IEnumerable<string> reads)
        {
            ClearIdState();                                       // SSEdgeSplit stage
            var bins = new Dictionary<int, long[]>();
            var firstBin = new Dictionary<int, int>();
            foreach (int e in EdgeIds)
            {
                if (e == Conj(e) || Length(e) < SsMinEdgeLength || !XMath.Ge(Cov(e), SsMinEdgeCoverage)) continue;
                bins[e] = new long[Length(e) / SsBinSize + 1];
                firstBin[e] = e < Conj(e) ? SsBinSize : Length(e) % SsBinSize;
            }

            int k1 = _k + 1;
            var index = BuildEdgeIndex();
            NormalizeKmerMap();
            foreach (string read in reads)
            {
                foreach (var m in MapSequence(read, k1, index))
                {
                    if (!bins.TryGetValue(m.edge, out var b)) continue;
                    int lpos = m.mapStart - firstBin[m.edge], rpos = m.mapEnd - firstBin[m.edge];
                    int left = lpos < 0 ? 0 : lpos / SsBinSize + 1, right = rpos < 0 ? 0 : rpos / SsBinSize + 1;
                    if (left == right)
                    {
                        b[left] += m.mapEnd - m.mapStart;
                        continue;
                    }

                    b[left] += lpos < 0 ? -lpos : SsBinSize - lpos % SsBinSize;
                    // on a conjugate edge whose length is a multiple of the bin size the end of the edge lands one past the last bin with nothing to add (SPAdes writes that zero out of bounds)
                    if (right < b.Length) b[right] += rpos % SsBinSize;
                    for (int i = left + 1; i < right; i++) b[i] += SsBinSize;
                }
            }

            var breaks = new List<(int Edge, int Position)>();
            foreach (var (e, b) in bins.OrderBy(x => x.Key))
            {
                if (e < Conj(e)) continue;
                int pos = DetectStrandSplit(b, bins[Conj(e)]);
                if (pos != 0) breaks.Add((e, pos));
            }

            DetachEdgeIndex();        // SSEdgeSplit detaches and clears the index before it splits
            foreach (var (e, pos) in breaks) SplitEdge(e, pos);
        }

        /// <summary><c>SSCoverageSplitter::DetectEdgeSplit</c>.</summary>
        private static int DetectStrandSplit(long[] cov, long[] conj)
        {
            static bool Different(double a, double b)
            {
                if (XMath.Eq(a, 0.0) && XMath.Eq(b, 0.0)) return false;
                return XMath.Gr(a, b)
                    ? XMath.Ge(a, SsMinFlankingCoverage) && XMath.Ge(a, b * SsCoverageMargin)
                    : XMath.Ge(b, SsMinFlankingCoverage) && XMath.Ge(b, a * SsCoverageMargin);
            }

            int lastWhole = cov.Length - 2;
            double front = (double)cov[0] / SsBinSize, back = (double)cov[lastWhole] / SsBinSize;
            double conjFront = (double)conj[1] / SsBinSize, conjBack = (double)conj[^1] / SsBinSize;
            if (!Different(front, back) || !Different(conjFront, conjBack) || !Different(front, conjBack) || !Different(conjFront, back)) return 0;
            bool descends = XMath.Gr(front, back);
            if (descends)
            {
                if (XMath.Ls(front, conjBack) || XMath.Ls(conjFront, back)) return 0;
            }
            else if (XMath.Gr(front, conjBack) || XMath.Gr(conjFront, back))
            {
                return 0;
            }

            int index = 0;
            while (index < cov.Length && !(descends ? cov[index] < conj[cov.Length - 1 - index] : cov[index] > conj[cov.Length - 1 - index])) index++;
            return index == cov.Length ? 0 : index * SsBinSize;
        }

        // ------------------------------------------------------------ InitialCleaningRNA
        /// <summary><c>ATCondition(g, max_AT_percentage 0.8, check_tip)</c>: one nucleotide makes up more than 80 % of the edge (of the tip part without the junction k-mer with <paramref name="checkTip"/>).</summary>
        private bool LowComplexity(int e, bool checkTip)
        {
            string seq = _edges[e].Seq;
            int start = 0, end = Length(e) + _k;
            if (checkTip)
            {
                if (OutCount(En(e)) == 0) start = _k;
                else if (InCount(St(e)) == 0) end = Length(e);
                else return false;
            }

            Span<int> counts = stackalloc int[4];
            for (int i = start; i < end; i++) counts["ACGT".IndexOf(seq[i])]++;
            int max = Math.Max(Math.Max(counts[0], counts[1]), Math.Max(counts[2], counts[3]));
            return XMath.Gr(max, 0.8 * (end - start));
        }

        /// <summary><c>LowComplexityTipClipperInstance</c>: tips of at most 200 (k+1)-mers that are mostly one nucleotide.</summary>
        private PersistentAlgo NewLowComplexityTipClipper() => new OneShot(this, e => Length(e) <= 200 && LowComplexity(e, true));

        /// <summary>
        /// <c>GraphSimplifier::InitialCleaningRNA</c>: the poly-A/T short-edge remover, the poly-A/T tip clipper and <c>RemoveHiddenLoopEC</c> (<c>ECLoopRemover</c>: every edge that is a loop or starts where its
        /// conjugate starts is removed; one with a flanking coverage jump is cut at the low side instead).
        /// </summary>
        private void InitialCleaningRna(double ecBound, double relativeThreshold)
        {
            var shortEdges = new OneShot(this, e => Length(e) <= 1 && LowComplexity(e, false));
            var tips = NewLowComplexityTipClipper();
            _algos.Add(shortEdges);
            _algos.Add(tips);
            shortEdges.Run(true);
            tips.Run(true);
            DetachAll();

            var queue = new SpadesEdgeQueue(this, _ => 0.0, true, false);
            _queues.Add(queue);
            foreach (int e in EdgeIds) queue.Push(e);
            while (!queue.IsEnd)
            {
                int e = queue.Top;
                queue.Erase(e);
                if (St(e) != En(e) && St(e) != En(e).Conj) continue;
                double inCov = FlankCov(e), outCov = FlankCov(Conj(e));
                bool badStart = inCov * relativeThreshold < outCov && inCov < ecBound;
                bool badEnd = !badStart && outCov * relativeThreshold < inCov && outCov < ecBound;
                if ((badStart || badEnd) && Length(e) > _k && e != Conj(e))
                {
                    var (first, second) = SplitEdge(e, badEnd ? Length(e) - _k : _k);
                    DeleteEdge(badEnd ? second : first);
                }
                else
                {
                    DeleteEdge(e);
                }
            }

            _queues.Remove(queue);
        }

        // ------------------------------------------------------------ MismatchShallNotPass::CorrectNucls
        /// <summary>
        /// <c>CorrectNucls</c> with the graph operations of the reference: per position, from the last one, the (k+1)-mer around it is split off, the corrected (k+1)-mer is added and the two are glued; then the
        /// chain is compressed again. The new edge ids decide which strand of the edge is the canonical one, which shows in the orientation of the output.
        /// </summary>
        private void CorrectNucls(int e, IReadOnlyList<int> positions, char[] corrected)
        {
            int edge = e;
            for (int m = positions.Count - 1; m >= 0; m--)
            {
                int position = positions[m];
                if (position + 1 < Length(edge)) edge = SplitEdge(edge, position + 1).first;
                int mismatch = edge;
                if (position > _k) (edge, mismatch) = SplitEdge(edge, position - _k);
                var d = _edges[mismatch];
                string fixedSeq = d.Seq[.._k] + corrected[position] + d.Seq.Substring(_k + 1, _k);
                int added = AddPair(d.Start, d.End, fixedSeq, 0);
                FireAdd(added);
                int glued = GlueEdgePair(mismatch, added, false);
                if (position <= _k) edge = glued;
            }

            CompressVertices(new[] { En(edge) });        // Compressor::CompressVertexEdgeId: the longest unbranching path through the vertex
        }

        // ------------------------------------------------------------ EarlyLowComplexityClipperProcessor
        /// <summary>
        /// <c>EarlyLowComplexityClipperProcessor(index, 0.8, 10, 200)</c> on the extension index of the (k+1)-mers: first the links of length one out of a junction k-mer of which one nucleotide makes up at
        /// least 80 % (into a junction or a dead end), then the low-complexity tips of fewer than 200 k-mers.
        /// </summary>
        private static Dictionary<string, long> EarlyLowComplexityClip(Dictionary<string, long> cnt, int k)
        {
            const double ratio = 0.8;
            const int minLength = 10, maxLength = 200;
            var outm = new Dictionary<string, HashSet<char>>(StringComparer.Ordinal);
            var inm = new Dictionary<string, HashSet<char>>(StringComparer.Ordinal);
            static HashSet<char> Links(Dictionary<string, HashSet<char>> map, string v)
            {
                if (!map.TryGetValue(v, out var s)) map[v] = s = new HashSet<char>();
                return s;
            }

            HashSet<char> Out(string v) => Links(outm, v);
            HashSet<char> In(string v) => Links(inm, v);
            foreach (string w in cnt.Keys)
            {
                foreach (string x in new[] { w, ReverseComplement(w) })
                {
                    Out(x[..k]).Add(x[k]);
                    In(x[1..]).Add(x[0]);
                }
            }

            bool Junction(string v) => In(v).Count != 1 || Out(v).Count != 1;
            var verts = outm.Keys.Concat(inm.Keys).Select(v => string.CompareOrdinal(v, ReverseComplement(v)) <= 0 ? v : ReverseComplement(v))
                .Distinct(StringComparer.Ordinal).OrderBy(v => v, StringComparer.Ordinal).ToList();

            static int MaxCount(string s)
            {
                Span<int> counts = stackalloc int[4];
                foreach (char c in s) counts["ACGT".IndexOf(c)]++;
                return Math.Max(Math.Max(counts[0], counts[1]), Math.Max(counts[2], counts[3]));
            }

            var links = new List<(string From, char Next)>();
            foreach (string v in verts)
            {
                foreach (string s in new[] { v, ReverseComplement(v) })
                {
                    if (!Junction(s) || XMath.Ls(MaxCount(s), k * ratio)) continue;
                    foreach (char c in "ACGT")
                    {
                        if (!Out(s).Contains(c)) continue;
                        string next = s[1..] + c;
                        if (Junction(next) || Out(next).Count == 0) links.Add((s, c));
                    }
                }
            }

            foreach (var (s, c) in links)
            {
                string next = s[1..] + c;
                Out(s).Remove(c);
                In(next).Remove(s[0]);
                Out(ReverseComplement(next)).Remove(Comp(s[0]));
                In(ReverseComplement(s)).Remove(Comp(c));
            }

            var roots = new List<string>();
            foreach (string v in verts)
            {
                foreach (string s in new[] { v, ReverseComplement(v) })
                {
                    if (Out(s).Count != 0 || In(s).Count != 1) continue;
                    var counts = new int[4];
                    var tip = new List<string>();
                    string x = s;
                    do
                    {
                        tip.Add(x);
                        counts["ACGT".IndexOf(x[k - 1])]++;
                        x = In(x).First() + x[..(k - 1)];
                    }
                    while (tip.Count < maxLength && !Junction(x));

                    if (In(x).Count == 0 || !Junction(x)) continue;
                    for (int i = tip.Count - 1; i < minLength; i++)
                        if (k - 1 - i >= 0) counts["ACGT".IndexOf(x[k - 1 - i])]++;
                    int max = Math.Max(Math.Max(counts[0], counts[1]), Math.Max(counts[2], counts[3]));
                    if (XMath.Ls(max, Math.Max(tip.Count, minLength) * ratio)) continue;
                    roots.Add(x);
                    foreach (string y in tip)
                    {
                        foreach (string z in new[] { y, ReverseComplement(y) })
                        {
                            Out(z).Clear();
                            In(z).Clear();
                        }
                    }
                }
            }

            // RemoveInconsistentForwardLinks
            foreach (string s in roots)
            {
                foreach (char c in Out(s).ToList())
                {
                    if (In(s[1..] + c).Contains(s[0])) continue;
                    Out(s).Remove(c);
                    In(ReverseComplement(s)).Remove(Comp(c));
                }
            }

            var result = new Dictionary<string, long>(StringComparer.Ordinal);
            foreach (var (w, c) in cnt)
                if (Out(w[..k]).Contains(w[k]) && In(w[1..]).Contains(w[0]))
                    result[w] = c;
            return result;
        }
    }

    // ------------------------------------------------------------------ multi-path extension
    internal static partial class PeExtend
    {
        /// <summary>
        /// <c>RNAExtensionChooser</c>: an <c>ExcludingExtensionChooser</c> that also ignores the simple tail of the path after its last merge point, and unlike <c>SimpleExtensionChooser</c> does not look for
        /// missing ideal info. SPAdes passes a <c>PreserveSimplePathsAnalyzer</c>, but <c>ExcludingExtensionChooser</c> stores it by value as <c>PathAnalyzer</c>, so its override never runs; the plain
        /// trivial-and-bulge walk is what SPAdes executes.
        /// </summary>
        internal sealed class RnaChooser : SimpleChooser
        {
            public RnaChooser(PeGraph g, PathCoverWeightCounter wc, double threshold, double priority) : base(g, wc, threshold, priority) { }

            protected override HashSet<int> Exclude(PePath path, List<(int Edge, int Distance)> edges)
            {
                var toExclude = new HashSet<int>();
                ExcludeTrivialWithBulges(_g, path, toExclude);
                if (edges.Count < 2) return toExclude;
                int i = path.Size - 1;
                while (i > 0)
                {
                    if (_g.InCount(_g.Start(path.At(i))) > 1) break;
                    toExclude.Add(i);
                    i--;
                }

                if (i == 0) toExclude.Clear();
                return toExclude;
            }
        }

        /// <summary><c>SimpleCoverageExtensionChooser</c>: at the second of two consecutive splits the branch whose strand coverage matches the branch of the path.</summary>
        internal sealed class CoverageChooser : IExtensionChooser
        {
            private const double Margin = 2.0, MaxVariation = 10.0, MinUpperCoverage = 2.0;        // rna_mode.info simple_coverage_resolver
            private readonly PeGraph _g;
            private readonly IReadOnlyDictionary<int, double> _coverage;

            public CoverageChooser(PeGraph g, IReadOnlyDictionary<int, double> coverage) { _g = g; _coverage = coverage; }

            public bool WeightCounterBased => false;

            private double Cov(int e, bool reverse) => _coverage.GetValueOrDefault(reverse ? _g.Conj(e) : e);

            private static bool Similar(double a, double b, double threshold)
                => !XMath.Eq(a, 0.0) && !XMath.Eq(b, 0.0) && XMath.Le(XMath.Gr(a, b) ? a / b : b / a, threshold);

            private static bool Enough(double low, double high) => XMath.Eq(low, 0.0) || XMath.Ge(high, MinUpperCoverage);

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                var none = new List<(int, int)>();
                if (edges.Count != 2) return none;
                int index = path.Size - 1;
                while (index > 0 && _g.InCount(_g.Start(path.At(index))) != 2) index--;
                if (index == 0) return none;
                int atSplit = path.At(index - 1);
                bool reverse = XMath.Ls(Cov(atSplit, false), Cov(atSplit, true));
                int other = -1;
                foreach (int e in _g.Incoming(_g.End(atSplit)))
                {
                    if (e == atSplit) continue;
                    other = e;
                    break;
                }

                if (other < 0) return none;
                double covPath = Cov(atSplit, reverse), covOther = Cov(other, reverse);
                double cov1 = Cov(edges[0].Edge, reverse), cov2 = Cov(edges[1].Edge, reverse);
                if (Similar(covPath, covOther, Margin) || Similar(cov1, cov2, Margin)) return none;
                double highPath = Math.Max(covPath, covOther), lowPath = Math.Min(covPath, covOther);
                double highEx = Math.Max(cov1, cov2), lowEx = Math.Min(cov1, cov2);
                if (!Enough(lowPath, highPath) || !Enough(lowEx, highEx)) return none;
                var result = new List<(int, int)>();
                if (XMath.Gr(covPath, covOther))
                {
                    if (Similar(highPath, highEx, MaxVariation)) result.Add((XMath.Gr(cov1, cov2) ? edges[0].Edge : edges[1].Edge, 0));
                }
                else if (Similar(lowPath, lowEx, MaxVariation))
                {
                    result.Add((XMath.Ls(cov1, cov2) ? edges[0].Edge : edges[1].Edge, 0));
                }

                return result;
            }
        }

        /// <summary>
        /// <c>LongReadsRNAExtensionChooser</c> (unpaired, long-read and contig libraries of RNA mode): the extensions that a path of the library takes after the same history through an edge of at least
        /// <c>min_significant_overlap</c>, when the best of them weighs at least <c>filtering</c>.
        /// </summary>
        internal sealed class RnaLongReadsChooser : IExtensionChooser
        {
            private readonly PeGraph _g;
            private readonly PeCoverMap _cov;
            private readonly double _filtering;
            private readonly int _minOverlap;

            public RnaLongReadsChooser(PeGraph g, PeCoverMap cov, double filtering, int minSignificantOverlap)
            {
                _g = g; _cov = cov; _filtering = filtering; _minOverlap = minSignificantOverlap;
            }

            public bool WeightCounterBased => false;

            private bool UniqueBackPath(PePath path, int pos)
            {
                for (int i = pos; i >= 0; i--)
                    if (_g.Length(path.At(i)) >= _minOverlap) return true;
                return false;
            }

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                if (edges.Count == 0) return edges;
                var weights = new SortedDictionary<int, double>();
                foreach (var (e, _) in edges) weights.TryAdd(e, 0.0);
                var supported = new HashSet<int>();
                foreach (var support in _cov.Covering(path.Back))
                {
                    foreach (int pos in support.FindAll(path.Back))
                    {
                        if (pos >= support.Size - 1 || PeLong.FirstNotEqualPosition(path, path.Size - 1, support, pos) != -1) continue;
                        if (!UniqueBackPath(support, pos)) continue;
                        int next = support.At(pos + 1);
                        weights[next] = weights.GetValueOrDefault(next) + support.Weight;
                        supported.Add(next);
                    }
                }

                if (weights.Count < 1 || weights.Values.Max() < _filtering) supported.Clear();
                return edges.Where(e => supported.Contains(e.Edge)).ToList();
            }
        }

        /// <summary><c>MultiExtender</c>: a <c>SimpleExtender</c> that follows both edges of a simple bulge, the second one in a new path (which is not extended further).</summary>
        internal sealed class MultiExtender : SimpleExtender
        {
            public MultiExtender(PeGraph g, PeCoverMap map, IExtensionChooser chooser, long isz, double weightThreshold) : base(g, map, chooser, false, isz, weightThreshold) { }

            protected override bool AddCandidates(PePath path, List<(int Edge, int Distance)> cands)
            {
                if (cands.Count == 0) return false;
                if ((EdgeInShortLoop(G, path.Back) || EdgeInShortLoop(G, cands[^1].Edge)) && Chooser.WeightCounterBased) return false;
                if (cands.Count == 2)
                {
                    string v = G.Start(cands[0].Edge), u = G.End(cands[0].Edge);
                    if (cands.Any(c => G.Start(c.Edge) != v || G.End(c.Edge) != u)) return false;
                    var fork = path.Clone();
                    fork.PushBack(cands[1].Edge, new Gap(cands[1].Distance));
                    Storage!.Add(fork);
                }
                else if (cands.Count != 1)
                {
                    return false;
                }

                path.PushBack(cands[0].Edge, new Gap(cands[0].Distance));
                return true;
            }
        }
    }

    #endregion
}
