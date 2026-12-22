using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// SGA front end of `sga assemble`: `sga preprocess -p 0` (SGA/preprocess.cpp: upper-case, discard reads with ambiguous bases or shorter than --min-length 40)
// and `sga overlap` (SGA/overlap.cpp main + convertHitsToASQG, Algorithm/OverlapBlock.cpp toOverlap, OverlapCommon.cpp parseHitsString). Sources opened as text
// (jts/sga master, raw.githubusercontent.com, nothing built or run). The ED record order of the real program is the hits order of FindOverlapsFmIndex
// (reads in input order; per read the block list order of OverlapAlgorithm::overlapReadExact/Inexact; per block the suffix array ranks).

/// <summary>A read of the SGA pipeline: its identifier (the hash key of the vertex) and sequence.</summary>
/// <param name="Id">Read identifier.</param>
/// <param name="Sequence">Read sequence.</param>
public readonly record struct SgaRead(string Id, string Sequence);

/// <summary>The whole SGA route of <see cref="SequenceAssembler.AssembleSgaStringGraph"/>.</summary>
/// <param name="Result">Contigs (in <c>-contigs.fa</c> order, SGA strand) and statistics; reads = input reads, assembled reads = summed contig coverage.</param>
/// <param name="Summary">Stage sizes (<see cref="SequenceAssembler.StringGraphSummary"/>).</param>
/// <param name="Sga">The <c>sga assemble</c> result: contig ids and coverage, <c>-variants.fa</c>, <c>-graph.asqg</c>.</param>
/// <param name="Asqg">The <c>sga overlap</c> ASQG the assembly started from.</param>
/// <param name="RmdupRemoved">Reads removed by the <c>sga rmdup</c> step (duplicate / substring check of <c>sga filter</c>) that the pipeline runs only when the real <c>sga overlap</c> would abort on a substring read (0 otherwise).</param>
public sealed record SgaStringGraphAssembly(SequenceAssembler.AssemblyResult Result, SequenceAssembler.StringGraphSummary Summary, SgaAssembleResult Sga, string Asqg, int RmdupRemoved = 0);

public static partial class SequenceAssembler
{
    #region SGA preprocess and overlap (ASQG writer)

    /// <summary>The default <c>sga preprocess --min-length</c>.</summary>
    public const int SgaDefaultMinReadLength = 40;

    /// <summary>
    /// <c>sga preprocess -p 0</c> with its defaults: sequences are upper-cased, reads shorter than <paramref name="minLength"/> (<c>-m</c>, 40) and reads with an ambiguous base
    /// (anything but A, C, G, T; no <c>--permute-ambiguous</c>) are discarded, the others keep their identifier and input order. Quality trimming, the dust filter and the
    /// primer screen of the real program are not modelled (reads carry no qualities; the screen only drops reads containing the Illumina adapter/primer strings).
    /// </summary>
    public static IReadOnlyList<SgaRead> SgaPreprocess(IReadOnlyList<SgaRead> reads, int minLength = SgaDefaultMinReadLength)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var kept = new List<SgaRead>();
        foreach (var r in reads)
        {
            if (r.Sequence is null) throw new ArgumentException("A read sequence is null.", nameof(reads));
            string s = SequenceCase.ToUpperAscii(r.Sequence);
            if (s.Length < minLength || s.Any(c => c is not ('A' or 'C' or 'G' or 'T'))) continue;
            kept.Add(new SgaRead(r.Id, s));
        }

        return kept;
    }

    /// <summary>
    /// The ASQG file of <c>sga overlap -m minOverlap [-e errorRate]</c> on already preprocessed reads (index built with <c>sga index</c>): header
    /// <c>HT VN:i:1 ER OL IN CN:i:1 TE</c>, one <c>VT id seq SS:i:n</c> per read in input order (<c>SS</c> = the read is a substring of another), then the <c>ED</c> records in the order of the
    /// hits file: an overlap is written when the query id is not ordinally lower than the target id (<c>parseHitsString</c>), a containment only when the query is not reversed.
    /// </summary>
    /// <param name="reads">Preprocessed reads (A, C, G, T; unique ids).</param>
    /// <param name="minOverlap"><c>-m</c> (default 45).</param>
    /// <param name="errorRate"><c>-e</c> (default 0 = exact).</param>
    /// <param name="irreducibleOnly">true (default, <c>overlap.cpp</c> <c>bIrreducibleOnly</c>): transitive overlaps are not written; false = <c>--exhaustive</c>.</param>
    /// <param name="inputName">The <c>IN:Z:</c> header value.</param>
    /// <param name="seedLength"><c>-l</c> (0 = computed).</param>
    /// <param name="seedStride"><c>-s</c>.</param>
    /// <param name="maxSeeds">Abort the search of a read with more live seeds (−1 = never).</param>
    public static string SgaOverlapAsqg(
        IReadOnlyList<SgaRead> reads, int minOverlap = 45, double errorRate = 0.0, bool irreducibleOnly = true, string inputName = "reads.pp.fa",
        int seedLength = 0, int seedStride = 0, int maxSeeds = -1)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var seqs = reads.Select(r => r.Sequence).ToList();
        var res = seqs.Count == 0
            ? new FmOverlapResult(Array.Empty<Overlap>(), Array.Empty<bool>(), Array.Empty<(int, int)>(), Array.Empty<bool>(), Array.Empty<int>(), Array.Empty<FmHit>())
            : FindOverlapsFmIndex(seqs, minOverlap, errorRate, new FmOverlapOptions
            {
                IrreducibleOnly = irreducibleOnly, SeedLength = seedLength, SeedStride = seedStride, MaxSeeds = maxSeeds,
            });
        var sb = new StringBuilder();
        sb.Append("HT\tVN:i:1\tER:f:").Append(FormatCFloat((float)errorRate)).Append("\tOL:i:").Append(minOverlap).Append("\tIN:Z:").Append(inputName)
          .Append("\tCN:i:1\tTE:i:").Append(irreducibleOnly ? 0 : 1).Append('\n');
        for (int i = 0; i < reads.Count; i++)
            sb.Append("VT\t").Append(reads[i].Id).Append('\t').Append(reads[i].Sequence).Append("\tSS:i:").Append(res.IsSubstring[i] ? 1 : 0).Append('\n');
        foreach (var h in res.Hits!)
        {
            string idQ = reads[h.Query].Id, idT = reads[h.Target].Id;
            int lq = seqs[h.Query].Length, lt = seqs[h.Target].Length;
            bool containment = h.OverlapLength >= lq || h.OverlapLength >= lt;
            if (string.CompareOrdinal(idQ, idT) < 0 || (containment && h.QueryRev)) continue;
            int s1 = lq - h.OverlapLength, e1 = lq - 1, s2 = 0, e2 = h.OverlapLength - 1;
            if (h.QueryRev) (s1, e1) = (lq - 1 - e1, lq - 1 - s1);
            if (h.TargetRev) (s2, e2) = (lt - 1 - e2, lt - 1 - s2);
            sb.Append("ED\t").Append(idQ).Append(' ').Append(idT).Append(' ').Append(s1).Append(' ').Append(e1).Append(' ').Append(lq).Append(' ')
              .Append(s2).Append(' ').Append(e2).Append(' ').Append(lt).Append(' ').Append(h.QueryRev != h.TargetRev ? 1 : 0).Append(' ').Append(h.Differences).Append('\n');
        }

        return sb.ToString();
    }


    /// <summary>
    /// The real SGA pipeline from reads to contigs, the default of <see cref="AssembleStringGraph(IEnumerable{string}, AssemblyParameters?, bool, bool, OverlapAlignment.Scoring?, StringGraphOptions?)"/>:
    /// <c>sga preprocess -p 0</c> (<see cref="SgaPreprocess"/>: reads shorter than 40 bases or with an ambiguous base are dropped, the rest upper-cased), <c>sga index</c> + <c>sga overlap -m MinOverlap -e 1 - MinIdentity</c>
    /// (<see cref="SgaOverlapAsqg"/>, irreducible overlaps, the ED record order of the real program) and <c>sga assemble</c> (<see cref="AssembleSgaAsqg"/>: <c>-m</c>, <c>-x</c> = TipRounds, <c>-l</c> = MinTipLength,
    /// <c>-b</c> = BubbleRounds, <c>-d/-g/--max-indel</c>, <c>-r</c> = SmallRepeatResolveLength, <c>--max-edges</c>). Contigs come out in the order and on the strand of the real <c>-contigs.fa</c>.
    /// Uses <see cref="StringGraphOptions.ReadIds"/> (default <c>r0, r1, ...</c>) as the vertex ids. Where the real <c>sga overlap</c> exits ("substring read found ... run sga rmdup", an irreducible-overlap search that meets a substring read),
    /// the duplicate / substring reads are removed as <c>sga rmdup</c> / <c>sga filter --no-kmer-check</c> do and the overlap step is run again (<see cref="SgaStringGraphAssembly.RmdupRemoved"/>).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Invalid thresholds or options.</exception>
    /// <exception cref="ArgumentException">A read is null, <see cref="StringGraphOptions.ReadIds"/> has the wrong length or duplicates, or an option without a <c>sga assemble</c> switch has a non-default value.</exception>
    public static SgaStringGraphAssembly AssembleSgaStringGraph(
        IEnumerable<string> reads, AssemblyParameters? parameters = null, StringGraphOptions? options = null)
    {
        var (minOverlap, minIdentity, minContigLength) = (parameters ?? DefaultParameters).ResolveStringGraph();
        ValidateOverlapThresholds(minOverlap, minIdentity);
        var opt = options ?? new StringGraphOptions();
        if (opt.Layout == StringGraphLayout.CompactUnitig)
            throw new ArgumentException("AssembleSgaStringGraph runs the SGA route; Layout = CompactUnitig belongs to AssembleStringGraph.", nameof(options));
        ArgumentOutOfRangeException.ThrowIfNegative(opt.Fuzz);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleWalks);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleDistance);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MinTipLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.TipRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.BubbleRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxBubbleIndelLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MaxEdges);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.FmSeedLength);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.FmSeedStride);
        if (double.IsNaN(opt.MaxBubbleDivergence) || opt.MaxBubbleDivergence < 0 ||
            double.IsNaN(opt.MaxBubbleGapDivergence) || opt.MaxBubbleGapDivergence < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "Bubble divergence limits must be non-negative.");
        var list = reads?.ToList() ?? new List<string>();
        RequireNoNullReads(list, nameof(reads));
        return AssembleSgaPipeline(list, new ResolvedOverlapParameters(minOverlap, minIdentity), minContigLength, opt);
    }

    private static SgaStringGraphAssembly AssembleSgaPipeline(List<string> list, ResolvedOverlapParameters param, int minContigLength, StringGraphOptions options)
    {
        var opt = options;
        var def = new StringGraphOptions();
        if (opt.Fuzz != def.Fuzz || opt.CumulativeIndelLength != def.CumulativeIndelLength || opt.MaxBubbleWalks != def.MaxBubbleWalks
            || opt.MaxBubbleDistance != def.MaxBubbleDistance || opt.RemoveDuplicateEdges != def.RemoveDuplicateEdges)
            throw new ArgumentException(
                "Fuzz, CumulativeIndelLength, MaxBubbleWalks, MaxBubbleDistance and RemoveDuplicateEdges have no switch in sga assemble; use Layout = CompactUnitig to change them.", "options");
        int n = list.Count;
        var ids = opt.ReadIds;
        if (ids != null)
        {
            if (ids.Count != n) throw new ArgumentException("ReadIds needs exactly one id per read.", "options");
            if (ids.Any(string.IsNullOrEmpty) || ids.Distinct(StringComparer.Ordinal).Count() != n)
                throw new ArgumentException("ReadIds must be non-empty and unique.", "options");
        }

        var raw = new List<SgaRead>(n);
        for (int i = 0; i < n; i++)
            raw.Add(new SgaRead(ids is null ? "r" + i.ToString(CultureInfo.InvariantCulture) : ids[i], list[i]));
        var pp = SgaPreprocess(raw);
        double errorRate = 1.0 - param.MinIdentity;
        string asqg;
        int rmdupRemoved = 0;
        try
        {
            asqg = SgaOverlapAsqg(pp, param.MinOverlap, errorRate, true, seedLength: opt.FmSeedLength, seedStride: opt.FmSeedStride, maxSeeds: opt.FmMaxSeeds);
        }
        catch (InvalidOperationException)
        {
            // The real `sga overlap` exits here ("substring read found during overlap computation. Please run sga rmdup before sga overlap"; _processIrreducibleBlocksExactIterative).
            // Do what it asks: `sga rmdup` = the duplicate / substring check of `sga filter` (SgaFilterReads without the k-mer check), then index and overlap again.
            var filtered = SgaFilterReads(pp.Select(r => new SgaFilterInput(r.Id, r.Sequence)).ToList(), new SgaFilterOptions(CheckKmer: false));
            var survivors = new HashSet<string>(filtered.Reads.Where(r => r.Passed).Select(r => r.Id), StringComparer.Ordinal);
            var before = pp.Count;
            pp = pp.Where(r => survivors.Contains(r.Id)).ToList();
            rmdupRemoved = before - pp.Count;
            asqg = SgaOverlapAsqg(pp, param.MinOverlap, errorRate, true, seedLength: opt.FmSeedLength, seedStride: opt.FmSeedStride, maxSeeds: opt.FmMaxSeeds);
        }

        var sga = AssembleSgaAsqg(asqg, param.MinOverlap, opt.MaxEdges, true, opt.TipRounds, opt.MinTipLength, opt.BubbleRounds,
            opt.MaxBubbleDivergence, opt.MaxBubbleGapDivergence, opt.MaxBubbleIndelLength, opt.SmallRepeatResolveLength > 0 ? opt.SmallRepeatResolveLength : -1);
        var kept = sga.Contigs.Where(c => c.Sequence.Length >= minContigLength).ToList();
        int assembled = Math.Min(n, kept.Sum(c => c.Coverage));
        var result = CalculateStats(kept.Select(c => c.Sequence).ToList(), n, assembled);
        int edges = asqg.Count(c => c == '\n') - 1 - pp.Count;
        var g = sga.Graph;
        var summary = new StringGraphSummary(n, g.IdenticalRemoved + g.ContainedRemoved + rmdupRemoved, edges, edges, g.TipReads, g.SimpleBubblesRemoved + g.ComplexBubblesRemoved,
            g.BubbleReads, sga.Contigs.Count, g.ComplexBubblesRemoved, 0, 0, g.DuplicateEdgesRemoved);
        return new SgaStringGraphAssembly(result, summary, sga, asqg, rmdupRemoved);
    }

    #endregion
}
