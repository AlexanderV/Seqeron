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
public readonly record struct SgaRead(string Id, string Sequence)
{
    /// <summary>Phred+33 quality string (same length as <see cref="Sequence"/>), or null. Used by the quality trim / filter of <c>sga preprocess</c>.</summary>
    public string? Quality { get; init; }
}

/// <summary>The <c>sga preprocess</c> switches of <see cref="SequenceAssembler.SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/>; the defaults are those of the program.</summary>
public sealed record SgaPreprocessOptions
{
    /// <summary><c>-m/--min-length</c> (40): reads shorter than this after clipping and trimming are discarded (an empty read always).</summary>
    public int MinLength { get; init; } = SequenceAssembler.SgaDefaultMinReadLength;

    /// <summary>The primer screen, on by default (false = <c>--no-primer-check</c>).</summary>
    public bool PrimerCheck { get; init; } = true;

    /// <summary><c>--dust</c>: discard low-complexity reads (also switched on by a non-null <see cref="DustThreshold"/>).</summary>
    public bool DustFilter { get; init; }

    /// <summary><c>--dust-threshold</c> (null = not given; the program's value is then 4.0): a read with a dust score of at least this is discarded. As in the program, giving the threshold switches the dust filter on, with or without <see cref="DustFilter"/>.</summary>
    public double? DustThreshold { get; init; }

    /// <summary><c>-q/--quality-trim</c> (0 = off): 3' soft clip of reads that carry a quality string.</summary>
    public int QualityTrim { get; init; }

    /// <summary><c>-f/--quality-filter</c> (−1 = off): discard a read with more than this many bases of Phred score ≤ 3 (after trimming).</summary>
    public int QualityFilter { get; init; } = -1;

    /// <summary><c>-h/--hard-clip</c> (0 = off): keep only the first this many bases.</summary>
    public int HardClip { get; init; }

    /// <summary><c>--phred64</c>: the input qualities are Phred+64; they are converted to Phred+33 before every quality step and in the output.</summary>
    public bool Phred64 { get; init; }

    /// <summary><c>--discard-quality</c>: the quality steps use the qualities, the output carries none.</summary>
    public bool DiscardQuality { get; init; }

    /// <summary><c>--permute-ambiguous</c>: every IUPAC ambiguity code (and '.', read as N) is replaced by one of its bases drawn with <c>rand()</c> instead of discarding the read.</summary>
    public bool PermuteAmbiguous { get; init; }

    /// <summary><c>-r/--remove-adapter-fwd</c>: the first exact occurrence is cut out of the read (needs <see cref="AdapterReverse"/>).</summary>
    public string? AdapterForward { get; init; }

    /// <summary><c>-c/--remove-adapter-rev</c>: searched only when <see cref="AdapterForward"/> does not occur; the string is used as given (not reverse complemented).</summary>
    public string? AdapterReverse { get; init; }

    /// <summary><c>--min-gc</c> (null = 0): giving either GC bound switches the GC filter on; a read whose G+C fraction is below it is discarded.</summary>
    public double? MinGc { get; init; }

    /// <summary><c>--max-gc</c> (null = 1): a read whose G+C fraction is above it is discarded.</summary>
    public double? MaxGc { get; init; }

    /// <summary><c>-s/--sample</c> (1 = off): keep a read (or pair) that passed with this probability (<c>rand()/(RAND_MAX+1.0f) &lt; s</c>).</summary>
    public double SampleFraction { get; init; } = 1.0;

    /// <summary><c>--seed</c> of <c>srand</c>, used by <see cref="PermuteAmbiguous"/> and <see cref="SampleFraction"/>; 0 (default) = the current time, as the program does.</summary>
    public uint Seed { get; init; }

    /// <summary><c>--suffix</c>: appended to the identifier of every kept read. In the paired modes the program appends it only to pairs whose two identifiers are equal (before <c>/1</c>, <c>/2</c>).</summary>
    public string? Suffix { get; init; }
}

/// <summary>Output of the paired modes of <c>sga preprocess</c> (<c>-p 1</c>, <c>-p 2</c>).</summary>
/// <param name="Reads">The pairs with both reads kept, interleaved (the <c>-o</c> stream).</param>
/// <param name="Orphans">Reads that passed while their mate failed (the <c>--pe-orphans</c> file).</param>
/// <param name="MismatchedPairReads">Number of reads in pairs whose identifiers are not of the <c>/1,/2</c>, <c>A,B</c> or <c>f,r</c> form (the program only warns and counts them).</param>
public sealed record SgaPreprocessPairedResult(IReadOnlyList<SgaRead> Reads, IReadOnlyList<SgaRead> Orphans, int MismatchedPairReads);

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

    // Util/PrimerScreen.cpp: the (partial) primers of the Sanger PCR-free library prep (Kozarewa et al. 2009).
    private static readonly string[] SgaPrimers = { "AATGATACGGCGACCACCGAGATCTACA", "GATCGGAAGAGCGGTTCAGCAGGAATGC" };

    /// <summary><c>sga preprocess -p 0</c> with its defaults and <c>-m</c> = <paramref name="minLength"/>; see <see cref="SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/>.</summary>
    public static IReadOnlyList<SgaRead> SgaPreprocess(IReadOnlyList<SgaRead> reads, int minLength = SgaDefaultMinReadLength) =>
        SgaPreprocess(reads, new SgaPreprocessOptions { MinLength = minLength });

    /// <summary>
    /// <c>sga preprocess -p 0</c> (<c>SGA/preprocess.cpp</c> <c>processRead</c>, in its order): sequences are upper-cased; the adapter is cut out (<c>-r</c>/<c>-c</c>); ambiguity codes are
    /// permuted (<c>--permute-ambiguous</c>) and reads with any other symbol than A, C, G, T are discarded; qualities are converted from Phred+64 (<c>--phred64</c>) and checked; then hard clip
    /// (<c>-h</c>), 3' quality trim (<c>-q</c>), quality filter (<c>-f</c>), dust filter (<c>--dust</c>), GC filter (<c>--min-gc</c>/<c>--max-gc</c>), the primer screen
    /// (on by default: the read is discarded when its first 14 bases, or the whole read if shorter, occur in one of the two Sanger PCR-free primers; forward strand only),
    /// <c>--discard-quality</c>, the minimum length and, for survivors, <c>--sample</c> and <c>--suffix</c>. Survivors keep their input order. Paired input:
    /// <see cref="SgaPreprocessPaired"/> (<c>-p 1</c>) and <see cref="SgaPreprocessInterleaved"/> (<c>-p 2</c>).
    /// </summary>
    /// <exception cref="ArgumentException">A read sequence is null, its quality string has another length or a score outside 0..60 of the declared encoding (the real program exits), or only one adapter is given.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A negative <see cref="SgaPreprocessOptions.MinLength"/>, <see cref="SgaPreprocessOptions.QualityTrim"/> or <see cref="SgaPreprocessOptions.HardClip"/>, or a NaN threshold or fraction.</exception>
    public static IReadOnlyList<SgaRead> SgaPreprocess(IReadOnlyList<SgaRead> reads, SgaPreprocessOptions options)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var random = SgaPreprocessRandom(options);
        var kept = new List<SgaRead>();
        foreach (var r in reads)
        {
            // Short-circuit as in the program: a failed read draws no sampling number.
            if (SgaProcessRead(r, options, random) is { } read && SgaSamplePass(options, random))
                kept.Add(string.IsNullOrEmpty(options.Suffix) ? read : read with { Id = read.Id + options.Suffix });
        }

        return kept;
    }

    /// <summary>
    /// <c>sga preprocess -p 1</c>: the i-th read of <paramref name="reads1"/> pairs with the i-th of <paramref name="reads2"/> (surplus reads of the longer list are ignored, as the program does).
    /// Equal identifiers get <see cref="SgaPreprocessOptions.Suffix"/> and then <c>/1</c>, <c>/2</c>. A pair is written when both reads pass; otherwise the passing one is an orphan.
    /// <see cref="SgaPreprocessOptions.SampleFraction"/> samples pairs (orphans included).
    /// </summary>
    /// <exception cref="ArgumentException">As <see cref="SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/>, or an empty identifier.</exception>
    public static SgaPreprocessPairedResult SgaPreprocessPaired(IReadOnlyList<SgaRead> reads1, IReadOnlyList<SgaRead> reads2, SgaPreprocessOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads1);
        ArgumentNullException.ThrowIfNull(reads2);
        return SgaPreprocessPairs(Enumerable.Range(0, Math.Min(reads1.Count, reads2.Count)).Select(i => (reads1[i], reads2[i])), options ?? new SgaPreprocessOptions());
    }

    /// <summary><c>sga preprocess -p 2</c>: <see cref="SgaPreprocessPaired"/> on one interleaved list (an odd last read is ignored).</summary>
    public static SgaPreprocessPairedResult SgaPreprocessInterleaved(IReadOnlyList<SgaRead> reads, SgaPreprocessOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        return SgaPreprocessPairs(Enumerable.Range(0, reads.Count / 2).Select(i => (reads[2 * i], reads[2 * i + 1])), options ?? new SgaPreprocessOptions());
    }

    private static SgaPreprocessPairedResult SgaPreprocessPairs(IEnumerable<(SgaRead, SgaRead)> pairs, SgaPreprocessOptions options)
    {
        var random = SgaPreprocessRandom(options);
        var kept = new List<SgaRead>();
        var orphans = new List<SgaRead>();
        int mismatched = 0;
        foreach (var (first, second) in pairs)
        {
            string? id1 = first.Id, id2 = second.Id;
            if (string.IsNullOrEmpty(id1) || string.IsNullOrEmpty(id2))
                throw new ArgumentException("Paired reads need non-empty identifiers.", nameof(pairs));
            if (id1 == id2)
                (id1, id2) = (id1 + options.Suffix + "/1", id2 + options.Suffix + "/2");
            if (SgaPairId(id2) != id1 || SgaPairId(id1) != id2) mismatched += 2;
            var p1 = SgaProcessRead(first with { Id = id1 }, options, random);
            var p2 = SgaProcessRead(second with { Id = id2 }, options, random);
            if (!SgaSamplePass(options, random)) continue;
            if (p1 is { } a && p2 is { } b)
            {
                kept.Add(a);
                kept.Add(b);
            }
            else if ((p1 ?? p2) is { } orphan)
            {
                orphans.Add(orphan);
            }
        }

        return new SgaPreprocessPairedResult(kept, orphans, mismatched);
    }

    // Util/Util.cpp getPairID: the identifier of the mate ("" when the last character names no end).
    private static string SgaPairId(string id)
    {
        char? mate = id[^1] switch { 'A' => 'B', 'B' => 'A', '1' => '2', '2' => '1', 'f' => 'r', 'r' => 'f', _ => null };
        return mate is null ? string.Empty : id[..^1] + mate;
    }

    // Validates the options and seeds rand() as preprocessMain does.
    private static GlibcRandom SgaPreprocessRandom(SgaPreprocessOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MinLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.QualityTrim);
        ArgumentOutOfRangeException.ThrowIfNegative(options.HardClip);
        if (options.DustThreshold is double.NaN) throw new ArgumentOutOfRangeException(nameof(options), "The dust threshold is NaN.");
        if (double.IsNaN(options.SampleFraction) || options.MinGc is double.NaN || options.MaxGc is double.NaN)
            throw new ArgumentOutOfRangeException(nameof(options), "The sample fraction or a GC bound is NaN.");
        if (string.IsNullOrEmpty(options.AdapterForward) != string.IsNullOrEmpty(options.AdapterReverse))
            throw new ArgumentException("Forward and reverse adapter sequences are both necessary to perform adapter removal.", nameof(options));
        return new GlibcRandom(options.Seed != 0 ? options.Seed : unchecked((uint)DateTimeOffset.UtcNow.ToUnixTimeSeconds()));
    }

    private static bool SgaSamplePass(SgaPreprocessOptions options, GlibcRandom random) =>
        options.SampleFraction >= 1.0 || (float)random.Next() / 2147483648f < options.SampleFraction;

    // preprocess.cpp processRead; null = the read is discarded.
    private static SgaRead? SgaProcessRead(SgaRead r, SgaPreprocessOptions options, GlibcRandom random)
    {
        if (r.Sequence is null) throw new ArgumentException("A read sequence is null.", nameof(r));
        string s = SequenceCase.ToUpperAscii(r.Sequence);
        string? q = string.IsNullOrEmpty(r.Quality) ? null : r.Quality;

        if (!string.IsNullOrEmpty(options.AdapterForward))
        {
            string adapter = options.AdapterForward;
            int found = s.IndexOf(adapter, StringComparison.Ordinal);
            if (found < 0)
            {
                adapter = options.AdapterReverse!;
                found = s.IndexOf(adapter, StringComparison.Ordinal);
            }

            if (found >= 0)
            {
                if (q is not null && q.Length == s.Length) q = q.Remove(found, adapter.Length);
                s = s.Remove(found, adapter.Length);
            }
        }

        if (options.PermuteAmbiguous)
        {
            var symbols = s.ToCharArray();
            for (int i = 0; i < symbols.Length; i++)
            {
                if (symbols[i] == '.') symbols[i] = 'N';
                string? bases = symbols[i] switch
                {
                    'M' => "AC", 'R' => "AG", 'W' => "AT", 'S' => "CG", 'Y' => "CT", 'K' => "GT",
                    'V' => "ACG", 'H' => "ACT", 'D' => "AGT", 'B' => "CGT", 'N' => "ACGT", _ => null,
                };
                if (bases is not null) symbols[i] = bases[random.Next() % bases.Length];
            }

            s = new string(symbols);
        }

        if (s.Any(c => c is not ('A' or 'C' or 'G' or 'T'))) return null;

        if (q is not null)
        {
            if (options.Phred64) q = string.Create(q.Length, q, static (span, source) =>
            {
                for (int i = 0; i < span.Length; i++) span[i] = (char)(source[i] - 31);
            });
            if (q.Length != s.Length || q.Any(c => c is < '!' or > ']'))
                throw new ArgumentException($"Read '{r.Id}' has a quality string of the wrong length or out of the Phred+{(options.Phred64 ? 64 : 33)} range 0..60.", nameof(r));
        }

        if (options.HardClip > 0 && s.Length > options.HardClip)
            (s, q) = (s[..options.HardClip], q?[..options.HardClip]);
        if (options.QualityTrim > 0 && q is not null)
        {
            int end = SgaSoftClipEnd(q, options.QualityTrim);
            (s, q) = (s[..end], q[..end]);
        }

        if (options.QualityFilter >= 0 && q is not null && q.Count(c => c - 33 <= 3) > options.QualityFilter) return null;
        // preprocess.cpp: --dust-threshold sets bDustFilter as --dust does
        if ((options.DustFilter || options.DustThreshold is not null) && !(SgaDustScore(s) < (options.DustThreshold ?? 4.0))) return null;
        if (options.MinGc is not null || options.MaxGc is not null)
        {
            double gc = (double)s.Count(c => c is 'G' or 'C') / s.Length; // NaN for an empty read: passes here, fails the length test
            if (gc < (options.MinGc ?? 0.0) || gc > (options.MaxGc ?? 1.0)) return null;
        }

        if (options.PrimerCheck)
        {
            string head = s.Length > 14 ? s[..14] : s;
            if (SgaPrimers.Any(p => p.Contains(head, StringComparison.Ordinal))) return null;
        }

        if (options.DiscardQuality) q = null;
        if (s.Length == 0 || s.Length < options.MinLength) return null;
        return new SgaRead(r.Id, s) { Quality = q };
    }

    // preprocess.cpp softClip (bwa's formula without bwa's minimum length): the number of bases to keep.
    private static int SgaSoftClipEnd(string quality, int threshold)
    {
        if (quality.Length == 0 || quality[^1] - 33 >= threshold) return quality.Length;
        int end = 0;
        long sum = 0, max = 0;
        for (int i = quality.Length - 1; i >= 0; i--)
        {
            sum += threshold - (quality[i] - 33);
            if (sum > max) (max, end) = (sum, i);
        }

        return end;
    }

    // Util/Util.cpp calculateDustScore: sum of c(c-1)/2 over the trimers starting at 0 .. length-4 (the last one is not counted), divided by length-2.
    private static double SgaDustScore(string s)
    {
        if (s.Length < 3) return 0.0;
        var counts = new int[64];
        long sum = 0;
        for (int i = 0; i + 3 < s.Length; i++)
        {
            int code = (Code(s[i]) << 4) | (Code(s[i + 1]) << 2) | Code(s[i + 2]);
            sum += counts[code]++;
        }

        return (double)sum / (s.Length - 2);

        static int Code(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };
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
    /// <param name="targetReads"><c>-f/--target-file</c> (null = off): the reads are searched in the FM-index of these reads instead of their own. <c>VT</c> records are still
    /// written for <paramref name="reads"/> only, <c>SS</c> comes from the search in the target index, and every hit whose ids differ is written (no query / target order or
    /// containment de-duplication, so a record can appear twice), as <c>overlap.cpp</c> does for a target file. Index errors (an empty file) make the real program fail.</param>
    public static string SgaOverlapAsqg(
        IReadOnlyList<SgaRead> reads, int minOverlap = 45, double errorRate = 0.0, bool irreducibleOnly = true, string inputName = "reads.pp.fa",
        int seedLength = 0, int seedStride = 0, int maxSeeds = -1, IReadOnlyList<SgaRead>? targetReads = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        if (targetReads is { Count: 0 })
            throw new ArgumentException("A target file needs at least one read (sga index fails on an empty file).", nameof(targetReads));
        var seqs = reads.Select(r => r.Sequence).ToList();
        var targets = targetReads ?? reads;
        var targetSeqs = targetReads is null ? seqs : targetReads.Select(r => r.Sequence).ToList();
        var search = new FmOverlapOptions
        {
            IrreducibleOnly = irreducibleOnly, SeedLength = seedLength, SeedStride = seedStride, MaxSeeds = maxSeeds,
        };
        FmOverlapResult res;
        if (seqs.Count == 0)
            res = new FmOverlapResult(Array.Empty<Overlap>(), Array.Empty<bool>(), Array.Empty<(int, int)>(), Array.Empty<bool>(), Array.Empty<int>(), Array.Empty<FmHit>());
        else if (targetReads is null)
            res = FindOverlapsFmIndex(seqs, minOverlap, errorRate, search);
        else
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(minOverlap, 2);
            if (double.IsNaN(errorRate) || errorRate < 0 || errorRate >= 1)
                throw new ArgumentOutOfRangeException(nameof(errorRate), errorRate, "The error rate must be in [0, 1).");
            ArgumentOutOfRangeException.ThrowIfNegative(seedLength);
            res = FmSearchReads(new ReadFmIndex(targetSeqs), seqs, minOverlap, errorRate, search, queriesAreTargets: false);
        }
        var sb = new StringBuilder();
        sb.Append("HT\tVN:i:1\tER:f:").Append(FormatCFloat((float)errorRate)).Append("\tOL:i:").Append(minOverlap).Append("\tIN:Z:").Append(inputName)
          .Append("\tCN:i:1\tTE:i:").Append(irreducibleOnly ? 0 : 1).Append('\n');
        for (int i = 0; i < reads.Count; i++)
            sb.Append("VT\t").Append(reads[i].Id).Append('\t').Append(reads[i].Sequence).Append("\tSS:i:").Append(res.IsSubstring[i] ? 1 : 0).Append('\n');
        foreach (var h in res.Hits!)
        {
            string idQ = reads[h.Query].Id, idT = targets[h.Target].Id;
            int lq = seqs[h.Query].Length, lt = targetSeqs[h.Target].Length;
            bool containment = h.OverlapLength >= lq || h.OverlapLength >= lt;
            if (string.Equals(idQ, idT, StringComparison.Ordinal)) continue;   // parseHitsString: queryInfo.id != targetInfo.id
            if (targetReads is null && (string.CompareOrdinal(idQ, idT) < 0 || (containment && h.QueryRev))) continue;   // bCheckIDs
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
    /// <c>sga preprocess -p 0</c> (<see cref="SgaPreprocess(IReadOnlyList{SgaRead}, SgaPreprocessOptions)"/> with <see cref="StringGraphOptions.Preprocess"/>: reads shorter than 40 bases, with an ambiguous base or starting like a PCR-free primer are dropped, the rest upper-cased), <c>sga index</c> + <c>sga overlap -m MinOverlap -e 1 - MinIdentity</c>
    /// (<see cref="SgaOverlapAsqg"/>, irreducible overlaps, the ED record order of the real program) and <c>sga assemble</c> (<see cref="AssembleSgaAsqg"/>: <c>-m</c>, <c>-x</c> = TipRounds, <c>-l</c> = MinTipLength,
    /// <c>-b</c> = BubbleRounds, <c>-d/-g/--max-indel</c>, <c>-r</c> = SmallRepeatResolveLength, <c>--max-edges</c>, <c>--transitive-reduction</c> = SgaTransitiveReduction). Contigs come out in the order and on the strand of the real <c>-contigs.fa</c>.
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
        var pp = SgaPreprocess(raw, opt.Preprocess ?? new SgaPreprocessOptions());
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
            opt.MaxBubbleDivergence, opt.MaxBubbleGapDivergence, opt.MaxBubbleIndelLength, opt.SmallRepeatResolveLength > 0 ? opt.SmallRepeatResolveLength : -1,
            transitiveReduction: opt.SgaTransitiveReduction);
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
