using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Parameters of <see cref="RepeatLibraryAnnotator"/>. Defaults follow RepeatMasker's "general search" recipe
/// (RepeatMasker 4.x source, <c>%searchRecipes</c>: matrix 20p43g, gap_init -30, insertion/deletion extension -6/-5,
/// bandwidth 14, minscore 225) with the one simplification stated for <see cref="Scoring"/>; the overlap rule is the
/// cross_match <c>-masklevel 80</c> default (phrap documentation). They are a documented analogue, not RepeatMasker.
/// </summary>
public sealed record RepeatAnnotationOptions
{
    /// <summary>
    /// Match / mismatch / affine gap scores (a gap of length k scores <c>GapOpen + k·GapExtend</c>). Default
    /// +9 / −12 / −25 / −5: the match and the transition/transversion-averaged mismatch of RepeatMasker's
    /// 20p43g matrix (A/C/G/T diagonal +9…+10; transitions −4…−8, transversions −15…−17) and gap_init −30,
    /// extension −5 (= −25 + k·(−5)). A match/mismatch matrix cannot express the transition/transversion split or
    /// the GC-dependent matrix selection, so scores are not numerically equal to RepeatMasker's.
    /// </summary>
    public ScoringMatrix Scoring { get; init; } = new(Match: 9, Mismatch: -12, GapOpen: -25, GapExtend: -5);

    /// <summary>Minimum local-alignment score of a reported hit. Default 225 (RepeatMasker <c>-cutoff</c> default
    /// for a custom library; scale of <see cref="Scoring"/>).</summary>
    public int MinScore { get; init; } = 225;

    /// <summary>k-mer length of the exact-match seeds that nominate candidate regions (4..12). Default 11
    /// (RepeatMasker's search recipes use word sizes 8, 9, 11, 13).</summary>
    public int SeedLength { get; init; } = 11;

    /// <summary>Minimum number of seeds on one diagonal band for a candidate region (≥ 1). Default 2.</summary>
    public int MinSeedHits { get; init; } = 2;

    /// <summary>Seeds whose diagonals differ by at most this many positions belong to one candidate region (the
    /// alignment band of RepeatMasker's recipe: 14). Used for seed clustering only; the alignment itself is unbanded.</summary>
    public int Bandwidth { get; init; } = 14;

    /// <summary>Seeds of one diagonal band more than this many bases apart on the consensus start a new candidate
    /// region (keeps tandem / low-complexity seed chains from becoming one huge alignment window). Default 250.</summary>
    public int MaxSeedGap { get; init; } = 250;

    /// <summary>Consensus/sequence bases added on each side of a candidate region before local alignment, so that
    /// the alignment can extend beyond the seeded core. Default 100.</summary>
    public int WindowPadding { get; init; } = 100;

    /// <summary>cross_match <c>-masklevel</c> (0..101, default 80): a hit is reported only if at least
    /// (100 − MaskLevel)% of its aligned bases are not inside any higher-scoring reported hit; 0 keeps only the
    /// best hit per region, 101 reports every hit.</summary>
    public int MaskLevel { get; init; } = 80;

    /// <summary>Seed k-mers occurring more often than this in the scanned sequence are ignored (poly-A / simple
    /// repeats; keeps the seed step linear). Default 10 000.</summary>
    public int MaxSeedOccurrences { get; init; } = 10_000;

    /// <summary>
    /// Skip a candidate region that is already covered (≥ <see cref="MaskLevel"/>%) by a retained hit whose score is
    /// at least <see cref="DominanceMargin"/> × the candidate's ungapped lower-bound score. Candidates are aligned in
    /// descending order of that lower bound, so the many near-identical subfamily consensuses of an already
    /// annotated copy (Alu, L1, ...) are not aligned again. A speed heuristic, not part of RepeatMasker; set false
    /// to align every candidate. Default true.
    /// </summary>
    public bool PruneDominated { get; init; } = true;

    /// <summary>Score ratio used by <see cref="PruneDominated"/> (≥ 1). Default 1.5.</summary>
    public double DominanceMargin { get; init; } = 1.5;

    /// <summary>Upper bound of dynamic-programming cells of one alignment (memory guard). A longer candidate is
    /// aligned in consensus slices of <see cref="SliceLength"/> and reported as consecutive hits. Default 3 000 000.</summary>
    public long MaxAlignmentCells { get; init; } = 3_000_000;

    /// <summary>Consensus slice length used when a candidate exceeds <see cref="MaxAlignmentCells"/>. Default 1000.</summary>
    public int SliceLength { get; init; } = 1000;
}

/// <summary>
/// One annotated interspersed-repeat copy.
/// </summary>
/// <param name="Name">Library family name.</param>
/// <param name="RepeatClass">Class (SINE, LINE, LTR, DNA, ...).</param>
/// <param name="Family">Sub-class (Alu, L1, ...) or null.</param>
/// <param name="Accession">Dfam accession or null.</param>
/// <param name="Start">0-based inclusive start in the scanned sequence.</param>
/// <param name="End">0-based exclusive end in the scanned sequence.</param>
/// <param name="Strand">'+' (copy matches the consensus as written) or '-' (RepeatMasker "C": copy matches the
/// reverse complement of the consensus).</param>
/// <param name="Score">Smith-Waterman-Gotoh score under <see cref="RepeatAnnotationOptions.Scoring"/>.</param>
/// <param name="PercentIdentity">100 · identical columns / alignment columns (gap columns count as non-identical).</param>
/// <param name="LibraryStart">0-based inclusive start of the aligned part on the consensus as written.</param>
/// <param name="LibraryEnd">0-based exclusive end of the aligned part on the consensus as written.</param>
/// <param name="LibraryLength">Consensus length.</param>
public sealed record RepeatLibraryHit(
    string Name,
    string RepeatClass,
    string? Family,
    string? Accession,
    int Start,
    int End,
    char Strand,
    int Score,
    double PercentIdentity,
    int LibraryStart,
    int LibraryEnd,
    int LibraryLength)
{
    /// <summary>"Class/Family" label.</summary>
    public string Label => Family is null ? RepeatClass : RepeatClass + "/" + Family;
}

/// <summary>
/// Annotates interspersed repeats by local alignment against a repeat-consensus library (RepeatMasker / Dfam
/// consensus-based approach; Smit, Hubley &amp; Green, RepeatMasker Open-4.0; Dfam, Storer et al. 2021 Mob DNA 12:2).
/// Each consensus is searched on both strands. Candidate regions are nominated by exact k-mer seeds shared by the
/// consensus and the scanned sequence (clustered by diagonal), then aligned with the canonical affine-gap
/// Smith-Waterman-Gotoh <see cref="SequenceAligner.LocalAlignAffine(string, string, ScoringMatrix?)"/>; alignments
/// scoring at least <see cref="RepeatAnnotationOptions.MinScore"/> are kept and overlaps between consensuses are
/// resolved by the cross_match <c>-masklevel</c> rule.
/// </summary>
/// <remarks>
/// Not RepeatMasker: no GC-dependent transition/transversion matrices, no CpG or complexity adjustment, no
/// iterative excision of old/young elements, no simple-repeat or low-complexity masking (use
/// <c>FindRepetitiveElements</c>), no joining of fragments of one element. Seeding can miss copies diverged below
/// <see cref="RepeatAnnotationOptions.MinSeedHits"/> shared k-mers; sensitivity versus a plain Smith-Waterman scan is
/// measured in <c>docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md</c>.
/// </remarks>
public static class RepeatLibraryAnnotator
{
    /// <summary>
    /// Annotates <paramref name="sequence"/> against the library file at <paramref name="libraryPath"/>
    /// (<see cref="RepeatLibrary.Load"/>).
    /// </summary>
    public static IReadOnlyList<RepeatLibraryHit> AnnotateRepeats(
        string sequence, string libraryPath, RepeatAnnotationOptions? options = null)
        => AnnotateRepeats(sequence, RepeatLibrary.Load(libraryPath), options);

    /// <summary>
    /// Annotates <paramref name="sequence"/> (case-insensitive; non-ACGT symbols never seed a hit) against
    /// <paramref name="library"/>. Hits are ordered by start, then by score (descending).
    /// </summary>
    /// <exception cref="ArgumentNullException">sequence or library is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its documented range.</exception>
    public static IReadOnlyList<RepeatLibraryHit> AnnotateRepeats(
        string sequence, IReadOnlyList<RepeatConsensus> library, RepeatAnnotationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(library);
        var o = options ?? new RepeatAnnotationOptions();
        Validate(o);
        if (sequence.Length == 0 || library.Count == 0) return Array.Empty<RepeatLibraryHit>();

        string query = SequenceCase.ToUpperAscii(sequence);
        var index = SeedIndex.Build(query, o.SeedLength, o.MaxSeedOccurrences);

        // Phase 1: seed every consensus on both strands into candidate regions with an ungapped lower-bound score.
        var regions = new List<Region>();
        for (int i = 0; i < library.Count; i++)
        {
            string fwd = SequenceCase.ToUpperAscii(library[i].Sequence);
            if (fwd.Length < o.SeedLength) continue;
            ScanStrand(query, index, i, fwd, false, o, regions);
            ScanStrand(query, index, i, DnaSequence.GetReverseComplementString(fwd), true, o, regions);
        }

        // Phase 2: align candidates, strongest lower bound first.
        regions.Sort(static (a, b) => b.UngappedScore.CompareTo(a.UngappedScore));
        var candidates = new List<RepeatLibraryHit>();
        var bestAt = new int[query.Length];
        foreach (var region in regions)
        {
            if (o.PruneDominated && o.MaskLevel <= 100 && IsDominated(region, bestAt, o)) continue;
            var consensus = library[region.ConsensusIndex];
            string fwd = SequenceCase.ToUpperAscii(consensus.Sequence);
            string oriented = region.Minus ? DnaSequence.GetReverseComplementString(fwd) : fwd;
            int before = candidates.Count;
            AlignCluster(query, region, consensus, oriented, o, candidates);
            for (int h = before; h < candidates.Count; h++)
                for (int p = candidates[h].Start; p < candidates[h].End; p++)
                    if (candidates[h].Score > bestAt[p]) bestAt[p] = candidates[h].Score;
        }

        return ResolveOverlaps(candidates, o.MaskLevel);
    }

    private static bool IsDominated(Region r, int[] bestAt, RepeatAnnotationOptions o)
    {
        int length = r.QueryEnd - r.QueryStart;
        double needed = r.UngappedScore * o.DominanceMargin;
        int covered = 0;
        for (int p = r.QueryStart; p < r.QueryEnd; p++)
            if (bestAt[p] >= needed) covered++;
        return o.MaskLevel == 100 ? covered == length : covered * 100.0 > o.MaskLevel * (double)length;
    }

    private static void Validate(RepeatAnnotationOptions o)
    {
        ArgumentNullException.ThrowIfNull(o.Scoring);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MinScore, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.SeedLength, 4);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.SeedLength, 12);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MinSeedHits, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.Bandwidth, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaxSeedGap, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.WindowPadding, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaskLevel, 0);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(o.MaskLevel, 101);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaxSeedOccurrences, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MaxAlignmentCells, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.SliceLength, o.SeedLength);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.DominanceMargin, 1.0);
        if (o.Scoring.Match <= 0)
            throw new ArgumentOutOfRangeException(nameof(o), "Scoring.Match must be positive");
    }

    private const int MaxWindowExpansions = 4;

    private readonly record struct Seed(int Diagonal, int QueryPos, int ConsensusPos);

    /// <summary>A candidate region: a diagonal cluster of seeds of one consensus orientation.</summary>
    private readonly record struct Region(
        int ConsensusIndex, bool Minus, int ConsMin, int ConsMax, int DiagMin, int DiagMax,
        int QueryStart, int QueryEnd, int UngappedScore, int SeedCount);

    private static void ScanStrand(
        string query, SeedIndex index, int consensusIndex, string oriented, bool minus,
        RepeatAnnotationOptions o, List<Region> output)
    {
        var seeds = new List<Seed>();
        index.ForEachHit(oriented, (cpos, q) => seeds.Add(new Seed(q - cpos, q, cpos)));
        if (seeds.Count < o.MinSeedHits) return;

        seeds.Sort(static (a, b) => a.Diagonal != b.Diagonal ? a.Diagonal.CompareTo(b.Diagonal) : a.QueryPos.CompareTo(b.QueryPos));

        int begin = 0;
        for (int i = 1; i <= seeds.Count; i++)
        {
            if (i < seeds.Count && seeds[i].Diagonal - seeds[i - 1].Diagonal <= o.Bandwidth) continue;
            if (i - begin >= o.MinSeedHits)
                AddRegions(query, oriented, seeds.GetRange(begin, i - begin), consensusIndex, minus, o, output);
            begin = i;
        }
    }

    // A diagonal-band group is split along the consensus wherever two consecutive seeds are more than MaxSeedGap apart.
    private static void AddRegions(
        string query, string oriented, List<Seed> group, int consensusIndex, bool minus,
        RepeatAnnotationOptions o, List<Region> output)
    {
        group.Sort(static (a, b) => a.ConsensusPos.CompareTo(b.ConsensusPos));
        int begin = 0;
        for (int i = 1; i <= group.Count; i++)
        {
            if (i < group.Count && group[i].ConsensusPos - (group[i - 1].ConsensusPos + o.SeedLength) <= o.MaxSeedGap) continue;
            if (i - begin >= o.MinSeedHits)
                AddRegion(query, oriented, group.GetRange(begin, i - begin), consensusIndex, minus, o, output);
            begin = i;
        }
    }

    // Candidate = seeds sorted by consensus position. It needs >= MinScore/Match consensus bases covered by seeds
    // (an alignment scoring MinScore holds at least that many matches; the seeded ones are those that are certain),
    // and gets an ungapped lower-bound score: the best ungapped local segment on the most seeded diagonal.
    private static void AddRegion(
        string query, string oriented, List<Seed> byCons, int consensusIndex, bool minus,
        RepeatAnnotationOptions o, List<Region> output)
    {
        int k = o.SeedLength;
        int cmin = int.MaxValue, cmax = int.MinValue, dmin = int.MaxValue, dmax = int.MinValue;
        int qmin = int.MaxValue, qmax = int.MinValue;
        int covered = 0, coveredUpTo = int.MinValue;
        var perDiagonal = new Dictionary<int, int>();
        foreach (var s in byCons)
        {
            cmin = Math.Min(cmin, s.ConsensusPos);
            cmax = Math.Max(cmax, s.ConsensusPos + k);
            dmin = Math.Min(dmin, s.Diagonal);
            dmax = Math.Max(dmax, s.Diagonal);
            qmin = Math.Min(qmin, s.QueryPos);
            qmax = Math.Max(qmax, s.QueryPos + k);
            int from = Math.Max(s.ConsensusPos, coveredUpTo);
            if (s.ConsensusPos + k > from) covered += s.ConsensusPos + k - from;
            coveredUpTo = Math.Max(coveredUpTo, s.ConsensusPos + k);
            perDiagonal[s.Diagonal] = perDiagonal.GetValueOrDefault(s.Diagonal) + 1;
        }
        if ((long)covered * o.Scoring.Match < o.MinScore) return;

        int bestDiagonal = perDiagonal.MaxBy(static kv => kv.Value).Key;
        int ungapped = UngappedScore(query, oriented, bestDiagonal, Math.Max(0, cmin - o.WindowPadding),
            Math.Min(oriented.Length, cmax + o.WindowPadding), o.Scoring);
        output.Add(new Region(consensusIndex, minus, cmin, cmax, dmin, dmax, qmin, qmax, ungapped, byCons.Count));
    }

    // Best ungapped local-alignment segment (Kadane) of the consensus against the query on one diagonal.
    private static int UngappedScore(string query, string oriented, int diagonal, int from, int to, ScoringMatrix scoring)
    {
        int best = 0, run = 0;
        for (int c = from; c < to; c++)
        {
            int q = c + diagonal;
            if (q < 0 || q >= query.Length) continue;
            run = Math.Max(0, run + (oriented[c] == query[q] ? scoring.Match : scoring.Mismatch));
            if (run > best) best = run;
        }
        return best;
    }

    private static void AlignCluster(
        string query, Region r, RepeatConsensus consensus, string oriented,
        RepeatAnnotationOptions o, List<RepeatLibraryHit> output)
    {
        char strand = r.Minus ? '-' : '+';
        long width = r.ConsMax - r.ConsMin + 2L * o.WindowPadding;
        long cells = width * (width + (r.DiagMax - r.DiagMin) + 2L * o.Bandwidth);
        if (cells <= o.MaxAlignmentCells)
        {
            AlignRegion(query, consensus, oriented, strand, r.ConsMin, r.ConsMax, r.DiagMin, r.DiagMax, o, output);
            return;
        }

        // Memory guard: align consecutive consensus slices of the cluster separately (seeds re-derived per slice).
        int sliceStart = r.ConsMin;
        while (sliceStart < r.ConsMax)
        {
            int sliceEnd = Math.Min(r.ConsMax, sliceStart + o.SliceLength);
            AlignRegion(query, consensus, oriented, strand, sliceStart, sliceEnd, r.DiagMin, r.DiagMax, o, output);
            sliceStart = sliceEnd;
        }
    }

    private static void AlignRegion(
        string query, RepeatConsensus consensus, string oriented, char strand,
        int cmin, int cmax, int dmin, int dmax, RepeatAnnotationOptions o, List<RepeatLibraryHit> output)
    {
        // The window is the seeded core plus WindowPadding; an alignment that reaches a window edge which is not a
        // sequence end is re-run with doubled padding (at most MaxWindowExpansions times, within MaxAlignmentCells),
        // so that unseeded flanks and gaps between seed clusters of a diverged copy are not cut off.
        int pad = o.WindowPadding;
        AlignmentResult aln;
        int cs, ce, qs, qe;
        int attempt = 0;
        while (true)
        {
            cs = Math.Max(0, cmin - pad);
            ce = Math.Min(oriented.Length, cmax + pad);
            qs = Math.Max(0, cs + dmin - o.Bandwidth);
            qe = Math.Min(query.Length, ce + dmax + o.Bandwidth);
            if (qe <= qs || ce <= cs) return;

            aln = SequenceAligner.LocalAlignAffine(
                oriented.Substring(cs, ce - cs), query.Substring(qs, qe - qs), o.Scoring);
            if (aln.StartPosition1 < 0 || aln.Score < o.MinScore) break;

            bool touchesEdge =
                (aln.StartPosition1 == 0 && cs > 0) || (aln.EndPosition1 + 1 == ce - cs && ce < oriented.Length) ||
                (aln.StartPosition2 == 0 && qs > 0) || (aln.EndPosition2 + 1 == qe - qs && qe < query.Length);
            long nextCells = (ce - cs + 2L * Math.Max(pad, 1)) * (qe - qs + 2L * Math.Max(pad, 1));
            if (!touchesEdge || ++attempt > MaxWindowExpansions || nextCells > o.MaxAlignmentCells) break;
            pad = Math.Max(pad, 1) * 2;
        }
        if (aln.Score < o.MinScore || aln.StartPosition1 < 0) return;

        int matches = 0;
        for (int i = 0; i < aln.AlignedSequence1.Length; i++)
        {
            char a = aln.AlignedSequence1[i];
            if (a != '-' && a == aln.AlignedSequence2[i]) matches++;
        }

        int libStart = cs + aln.StartPosition1;
        int libEnd = cs + aln.EndPosition1 + 1;
        int clen = oriented.Length;
        if (strand == '-') (libStart, libEnd) = (clen - libEnd, clen - libStart);

        output.Add(new RepeatLibraryHit(
            consensus.Name, consensus.RepeatClass, consensus.Family, consensus.Accession,
            Start: qs + aln.StartPosition2,
            End: qs + aln.EndPosition2 + 1,
            Strand: strand,
            Score: aln.Score,
            PercentIdentity: 100.0 * matches / aln.AlignedSequence1.Length,
            LibraryStart: libStart,
            LibraryEnd: libEnd,
            LibraryLength: clen));
    }

    /// <summary>
    /// cross_match <c>-masklevel</c>: highest score first (ties: longer hit, then earlier start/name/strand for
    /// determinism); a hit is kept when at least (100 − maskLevel)% of its bases lie outside every kept
    /// higher-scoring hit. Identical (name, strand, coordinates) duplicates from overlapping windows are dropped.
    /// </summary>
    private static List<RepeatLibraryHit> ResolveOverlaps(List<RepeatLibraryHit> candidates, int maskLevel)
    {
        var ordered = candidates
            .OrderByDescending(h => h.Score)
            .ThenByDescending(h => h.End - h.Start)
            .ThenBy(h => h.Start)
            .ThenBy(h => h.Name, StringComparer.Ordinal)
            .ThenBy(h => h.Strand)
            .ToList();

        var kept = new List<RepeatLibraryHit>();
        var seen = new HashSet<(string, char, int, int)>();
        foreach (var hit in ordered)
        {
            if (!seen.Add((hit.Name, hit.Strand, hit.Start, hit.End))) continue;
            if (maskLevel <= 100 && kept.Count > 0)
            {
                int length = hit.End - hit.Start;
                int free = length - CoveredBases(hit, kept);
                bool keep = maskLevel == 100 ? free > 0 : free * 100.0 >= (100 - maskLevel) * (double)length;
                if (!keep) continue;
            }
            kept.Add(hit);
        }
        return kept.OrderBy(h => h.Start).ThenByDescending(h => h.Score).ToList();
    }

    private static int CoveredBases(RepeatLibraryHit hit, List<RepeatLibraryHit> kept)
    {
        var spans = new List<(int s, int e)>();
        foreach (var k in kept)
        {
            int s = Math.Max(hit.Start, k.Start), e = Math.Min(hit.End, k.End);
            if (s < e) spans.Add((s, e));
        }
        if (spans.Count == 0) return 0;
        spans.Sort();
        int total = 0, curS = spans[0].s, curE = spans[0].e;
        foreach (var (s, e) in spans.Skip(1))
        {
            if (s <= curE) { curE = Math.Max(curE, e); }
            else { total += curE - curS; curS = s; curE = e; }
        }
        return total + curE - curS;
    }

    /// <summary>Counting-sort k-mer index of the scanned sequence (ACGT k-mers only).</summary>
    private sealed class SeedIndex
    {
        private readonly int _k;
        private readonly int[] _start;
        private readonly int[] _positions;

        private SeedIndex(int k, int[] start, int[] positions)
        {
            _k = k;
            _start = start;
            _positions = positions;
        }

        public static SeedIndex Build(string query, int k, int maxOccurrences)
        {
            int size = 1 << (2 * k);
            var counts = new int[size + 1];
            EnumerateCodes(query, k, (_, code) => counts[code + 1]++);
            for (int i = 0; i < size; i++)
            {
                if (counts[i + 1] > maxOccurrences) counts[i + 1] = 0; // skipped: low-complexity / over-frequent
                counts[i + 1] += counts[i];
            }
            var positions = new int[counts[size]];
            var fill = new int[size];
            EnumerateCodes(query, k, (pos, code) =>
            {
                int n = counts[code + 1] - counts[code];
                if (n == 0) return;
                positions[counts[code] + fill[code]++] = pos;
            });
            return new SeedIndex(k, counts, positions);
        }

        /// <summary>Calls <paramref name="onHit"/>(consensusPos, queryPos) for every shared k-mer occurrence.</summary>
        public void ForEachHit(string consensus, Action<int, int> onHit)
        {
            EnumerateCodes(consensus, _k, (pos, code) =>
            {
                for (int i = _start[code]; i < _start[code + 1]; i++) onHit(pos, _positions[i]);
            });
        }

        private static void EnumerateCodes(string s, int k, Action<int, int> onKmer)
        {
            int mask = (1 << (2 * k)) - 1;
            int code = 0, valid = 0;
            for (int i = 0; i < s.Length; i++)
            {
                int b = s[i] switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => -1 };
                if (b < 0) { valid = 0; code = 0; continue; }
                code = ((code << 2) | b) & mask;
                if (++valid >= k) onKmer(i - k + 1, code);
            }
        }
    }
}
