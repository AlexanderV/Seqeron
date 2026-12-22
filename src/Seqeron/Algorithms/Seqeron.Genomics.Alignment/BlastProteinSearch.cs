namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The NCBI BLAST+ <c>blastp</c> search of one protein query against a protein database (BLOSUM62), built from the B10 engine classes
/// that the <c>tblastn</c> marker search already uses: the neighbourhood word index and two-hit seeding, the preliminary gapped
/// X-drop stage (<see cref="BlastProteinExtension"/>), the composition-based statistics redo (<see cref="BlastCompositionRedo"/>,
/// <see cref="BlastCompositionAdjustment"/>: <c>-comp_based_stats 1 / 2 / 3</c>) and the traceback. It exists so that
/// <see cref="AlignmentSignificance"/> can state the score, bit score and E-value of every HSP exactly as <c>blastp</c> prints them
/// under each <c>-comp_based_stats</c> mode (the values of <see cref="AlignmentSignificance.SpougeSignificance"/> are those of mode 0
/// for a given raw score; modes 1 - 3 change the score itself through the realignment with the composition-adjusted matrix).
/// </summary>
public static class BlastProteinSearch
{
    /// <summary>Protein word size of <c>blastp</c> (<c>-word_size 3</c>).</summary>
    public const int WordSize = 3;

    /// <summary>Default neighbourhood threshold (<c>-threshold 11</c>, BLOSUM62).</summary>
    public const int DefaultThreshold = 11;

    /// <summary>Default two-hit window (<c>-window_size 40</c>).</summary>
    public const int DefaultWindow = 40;

    /// <summary>The subject letters of the neighbourhood: ARNDCQEGHILKMFPSTWYVBZX*.</summary>
    private const int SubjectAlphabet = 24;

    private const int QueryAlphabet = 20;

    /// <summary>One HSP as <c>blastp</c> reports it.</summary>
    /// <param name="SubjectId">Identifier of the subject sequence.</param>
    /// <param name="QueryStart">1-based first query residue.</param>
    /// <param name="QueryEnd">1-based last query residue.</param>
    /// <param name="SubjectStart">1-based first subject residue.</param>
    /// <param name="SubjectEnd">1-based last subject residue.</param>
    /// <param name="Score">Raw score (after composition-based statistics: the realigned score divided by the scale factor, rounded).</param>
    /// <param name="BitScore">Bit score of <see cref="Score"/> (<c>(lambda * score - ln K) / ln 2</c> with the gapped BLOSUM62 parameters).</param>
    /// <param name="EValue">E-value.</param>
    /// <param name="Identities">Identical aligned pairs.</param>
    /// <param name="Positives">Aligned pairs with a positive score.</param>
    /// <param name="Columns">Alignment length.</param>
    public readonly record struct Hit(string SubjectId, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Score,
        double BitScore, double EValue, int Identities, int Positives, int Columns)
    {
        /// <summary>The edit script of the alignment (substitution / deletion / insertion runs): lets the caller count identities and positives on other residues (the sequences the object manager shows for a shared identifier). Not part of the equality.</summary>
        internal IReadOnlyList<(byte Op, int Count)>? Script { get; init; }

        /// <summary>Equality of the reported values (the edit script is not compared).</summary>
        public bool Equals(Hit other) => SubjectId == other.SubjectId && QueryStart == other.QueryStart && QueryEnd == other.QueryEnd && SubjectStart == other.SubjectStart && SubjectEnd == other.SubjectEnd
            && Score == other.Score && BitScore.Equals(other.BitScore) && EValue.Equals(other.EValue) && Identities == other.Identities && Positives == other.Positives && Columns == other.Columns;

        /// <inheritdoc />
        public override int GetHashCode() => HashCode.Combine(SubjectId, QueryStart, QueryEnd, SubjectStart, SubjectEnd, Score, HashCode.Combine(BitScore, EValue, Identities, Positives, Columns));
    }

    /// <summary>Low-complexity (SEG) filter of the query: <c>-seg "window locut hicut"</c> (the <c>-seg yes</c> values are 12, 2.2, 2.5).</summary>
    /// <param name="Window">SEG window length.</param>
    /// <param name="Locut">Trigger complexity.</param>
    /// <param name="Hicut">Extension complexity.</param>
    public sealed record SegOptions(int Window = 12, double Locut = 2.2, double Hicut = 2.5);

    /// <summary>Search options.</summary>
    /// <param name="CompositionBasedStatistics"><c>-comp_based_stats</c>: 0 none, 1 scale the matrix, 2 conditional, 3 unconditional adjustment.</param>
    /// <param name="EValue"><c>-evalue</c>.</param>
    /// <param name="GapOpen"><c>-gapopen</c>.</param>
    /// <param name="GapExtend"><c>-gapextend</c>.</param>
    /// <param name="Threshold"><c>-threshold</c> (null = the default of the matrix, <see cref="BlastScoringMatrix.SuggestedThreshold"/>).</param>
    /// <param name="Window"><c>-window_size</c> (two-hit window, 0 = one-hit mode; null = the default of the matrix, <see cref="BlastScoringMatrix.SuggestedWindow"/>).</param>
    /// <param name="WordSize"><c>-word_size</c>.</param>
    /// <param name="Matrix"><c>-matrix</c>.</param>
    /// <param name="XDropUngap"><c>-xdrop_ungap</c> in bits.</param>
    /// <param name="XDropGap"><c>-xdrop_gap</c> in bits.</param>
    /// <param name="XDropGapFinal"><c>-xdrop_gap_final</c> in bits.</param>
    /// <param name="Ungapped"><c>-ungapped</c> (needs <c>-comp_based_stats 0</c>).</param>
    /// <param name="DatabaseSize"><c>-dbsize</c>: the database length used for the statistics (0 = the real length).</param>
    /// <param name="SearchSpace"><c>-searchsp</c>: the effective search space (0 = computed).</param>
    /// <param name="Seg">The SEG filter of the query (null = <c>-seg no</c>).</param>
    /// <param name="SoftMasking"><c>-soft_masking</c>: masks only hide words from the lookup table; false masks the query residues themselves with X.</param>
    /// <param name="LowercaseMasking"><c>-lcase_masking</c>: lowercase query residues are masked.</param>
    /// <param name="MaxTargetSeqs"><c>-max_target_seqs</c>.</param>
    /// <param name="MaxHsps"><c>-max_hsps</c> (0 = unlimited).</param>
    /// <param name="QueryCoverageHspPercent"><c>-qcov_hsp_perc</c>: HSPs covering less of the query are dropped (0 = off, at most 100).</param>
    /// <param name="CullingLimit"><c>-culling_limit</c>: at most that many HSPs may cover any query position (0 = off); excludes the best-hit options.</param>
    /// <param name="BestHitOverhang"><c>-best_hit_overhang</c> (0 .. 0.5 exclusive; null = off, or 0.1 when only the score edge is given).</param>
    /// <param name="BestHitScoreEdge"><c>-best_hit_score_edge</c> (0 .. 0.5 exclusive; null = off, or 0.1 when only the overhang is given).</param>
    /// <param name="SubjectBestHit"><c>-subject_besthit</c>: drops the HSPs of a subject whose query range lies inside that of a better one (range difference 3).</param>
    /// <param name="SmithWatermanTraceback"><c>-use_sw_tback</c>: the traceback is the Smith-Waterman realignment of the composition-adjustment code.</param>
    /// <param name="PerSubjectStatistics"><c>-subject</c> mode: every subject is its own database (length, one sequence) for the statistics and the cut-off score.</param>
    /// <param name="UnifiedPValues"><c>-comp_based_stats &lt;n&gt;u</c>: the E-values of the composition-adjusted redo combine the p-value of the alignment with the composition p-value of the pair (needs composition statistics 1 - 3).</param>
    /// <param name="NextQueryLength">With <paramref name="UnifiedPValues"/>: the length of the query whose context follows the searched query's in the run (null for the last query). <c>blast_kappa.c</c> reads the
    /// context at <c>context_index</c> after its loop over the frames, i.e. that of the NEXT query (<c>s_HitlistEvaluateAndPurge</c> / <c>s_AdjustEvaluesForComposition</c>); behind the last query it is
    /// a read past the end of the context array (valgrind: invalid read, 16 bytes after a block of size 32), so the E-values of the last query of a run depend on heap garbage (undefined behaviour,
    /// F505) and the search throws <see cref="NotSupportedException"/> as soon as that context would be read.</param>
    public readonly record struct Options(BlastCompositionAdjustment.Mode CompositionBasedStatistics = BlastCompositionAdjustment.Mode.Conditional,
        double EValue = 10.0, int GapOpen = 11, int GapExtend = 1, int? Threshold = null, int? Window = null, int WordSize = BlastProteinSearch.WordSize, string Matrix = BlastScoringMatrix.DefaultName,
        double XDropUngap = BlastProteinExtension.UngappedXDropBits, double XDropGap = BlastProteinExtension.GappedXDropBits, double XDropGapFinal = BlastProteinExtension.FinalXDropBits,
        bool Ungapped = false, long DatabaseSize = 0, long SearchSpace = 0, SegOptions? Seg = null, bool SoftMasking = false, bool LowercaseMasking = false,
        int MaxTargetSeqs = 500, int MaxHsps = 0, double QueryCoverageHspPercent = 0, int CullingLimit = 0, double? BestHitOverhang = null, double? BestHitScoreEdge = null,
        bool SubjectBestHit = false, bool SmithWatermanTraceback = false, bool PerSubjectStatistics = false, bool UnifiedPValues = false, int? NextQueryLength = null);

    // the letters of the engine: ARNDCQEGHILKMFPSTWYVBZX* and U (scored as C), O (as X), J (leucine or isoleucine); the tblastn table of B10 uses the first 24 only
    private const string EngineLetters = "ARNDCQEGHILKMFPSTWYVBZX*UOJ";

    private const int EngineAlphabet = 27;

    private static int LetterCode(char c, int alphabet)
    {
        int i = EngineLetters.IndexOf(c);
        return i >= 0 && i < alphabet ? i : -1;
    }

    /// <summary>
    /// BLAST+ neighbouring words (<c>blast_aalookup.c</c> <c>s_AddWordHitsCore</c>) over the whole subject alphabet: a query word is
    /// indexed under every subject word whose matrix score reaches <paramref name="threshold"/>, and under itself even when its
    /// self-score is below it. The tblastn table (<see cref="BuildNeighborhoodIndex"/>) does not seed query words with B / Z / X letters, the blastp one (<see cref="BuildWordIndex"/>) does, as <c>BlastLookupIndexQueryExactMatches</c> does.
    /// </summary>
    public static List<int>?[] BuildNeighborhoodIndex(string query, int threshold)
    {
        var index = new List<int>?[SubjectAlphabet * SubjectAlphabet * SubjectAlphabet];
        foreach (var (word, offset) in NeighborWords(query, WordSize, threshold, null, null, QueryAlphabet, SubjectAlphabet))
            (index[word] ??= []).Add(offset);
        return index;
    }

    /// <summary>
    /// The lookup table of a <c>blastp</c> search of any word size up to 5 (<c>BlastAaLookupTable</c>): the subject word codes (base 27 over the letters of
    /// <c>ARNDCQEGHILKMFPSTWYVBZX*UOJ</c>) mapped to the query offsets that seed them, built from the neighbouring words of the query words
    /// whose residues are not masked (soft masking hides a word from the table; the query itself stays unmasked).
    /// </summary>
    /// <param name="query">The query (upper case).</param>
    /// <param name="threshold">Neighbourhood threshold (0 = exact words only).</param>
    /// <param name="wordSize">Word length (2 .. 5).</param>
    /// <param name="matrix">The matrix (null = BLOSUM62).</param>
    /// <param name="masked">Per query residue: true when the residue is masked for the lookup table (null = none).</param>
    public static Dictionary<int, List<int>> BuildWordIndex(string query, int threshold, int wordSize, BlastScoringMatrix? matrix, bool[]? masked)
    {
        var index = new Dictionary<int, List<int>>();
        foreach (var (word, offset) in NeighborWords(query, wordSize, threshold, matrix, masked, EngineAlphabet, EngineAlphabet))
        {
            if (!index.TryGetValue(word, out var list))
                index[word] = list = [];
            list.Add(offset);
        }
        return index;
    }

    private static IEnumerable<(int Word, int Offset)> NeighborWords(string query, int wordSize, int threshold, BlastScoringMatrix? matrix, bool[]? masked, int queryAlphabet, int subjectAlphabet)
    {
        var scores = (matrix ?? BlastScoringMatrix.Get(null)).ExtendedScores;
        // row_max of s_AddWordHits: the largest score of a query letter against any subject letter
        var rowMax = new int[subjectAlphabet];
        var subjectScores = new int[subjectAlphabet, subjectAlphabet];
        for (int a = 0; a < subjectAlphabet; a++)
        {
            rowMax[a] = int.MinValue;
            for (int b = 0; b < subjectAlphabet; b++)
            {
                subjectScores[a, b] = scores[a, b];
                rowMax[a] = Math.Max(rowMax[a], subjectScores[a, b]);
            }
        }
        var word = new int[wordSize];
        for (int i = 0; i + wordSize <= query.Length; i++)
        {
            bool skip = false;
            var codes = new int[wordSize];
            int self = 0;
            for (int k = 0; k < wordSize; k++)
            {
                codes[k] = LetterCode(query[i + k], queryAlphabet);
                if (codes[k] < 0 || (masked is not null && masked[i + k])) { skip = true; break; }
                self += subjectScores[codes[k], codes[k]];
            }
            if (skip)
                continue;
            if (threshold <= 0 || self < threshold)
                yield return (Pack(codes, subjectAlphabet), i);
            if (threshold <= 0)
                continue;
            int max = 0;
            for (int k = 0; k < wordSize; k++)
                max += rowMax[codes[k]];
            var found = new List<int>();
            Recurse(codes, subjectScores, rowMax, threshold, word, 0, max, found, subjectAlphabet);
            foreach (int w in found)
                yield return (w, i);
        }
    }

    private static void Recurse(int[] query, int[,] scores, int[] rowMax, int threshold, int[] word, int pos, int score, List<int> found, int alphabet)
    {
        score -= rowMax[query[pos]];
        if (pos == query.Length - 1)
        {
            for (int c = 0; c < alphabet; c++)
            {
                if (score + scores[query[pos], c] >= threshold)
                {
                    word[pos] = c;
                    found.Add(Pack(word, alphabet));
                }
            }
            return;
        }
        for (int c = 0; c < alphabet; c++)
        {
            if (score + scores[query[pos], c] >= threshold)
            {
                word[pos] = c;
                Recurse(query, scores, rowMax, threshold, word, pos + 1, score + scores[query[pos], c], found, alphabet);
            }
        }
    }

    private static int Pack(int[] word, int alphabet)
    {
        int code = 0;
        foreach (int c in word)
            code = (code * alphabet) + c;
        return code;
    }

    /// <summary>Word hits of one subject in subject-scan order (subject offset ascending, then query offset ascending).</summary>
    public static IEnumerable<(int S, int Q)> WordHits(string subject, List<int>?[] index)
    {
        for (int j = 0; j + WordSize <= subject.Length; j++)
        {
            int a = LetterCode(subject[j], SubjectAlphabet), b = LetterCode(subject[j + 1], SubjectAlphabet), c = LetterCode(subject[j + 2], SubjectAlphabet);
            if (a < 0 || b < 0 || c < 0)
                continue;
            var positions = index[(((a * SubjectAlphabet) + b) * SubjectAlphabet) + c];
            if (positions is null)
                continue;
            foreach (int i in positions)
                yield return (j, i);
        }
    }

    /// <summary><see cref="WordHits(string, List{int}?[])"/> for the table of <see cref="BuildWordIndex"/> and any word size.</summary>
    public static IEnumerable<(int S, int Q)> WordHits(string subject, Dictionary<int, List<int>> index, int wordSize)
    {
        for (int j = 0; j + wordSize <= subject.Length; j++)
        {
            int code = 0;
            bool valid = true;
            for (int k = 0; k < wordSize; k++)
            {
                int c = LetterCode(subject[j + k], EngineAlphabet);
                if (c < 0) { valid = false; break; }
                code = (code * EngineAlphabet) + c;
            }
            if (!valid || !index.TryGetValue(code, out var positions))
                continue;
            foreach (int i in positions)
                yield return (j, i);
        }
    }

    /// <summary>
    /// <c>blastp -db</c> of one query against the subjects (the database length is the sum of their lengths, or <c>-dbsize</c>; with
    /// <see cref="Options.PerSubjectStatistics"/> every subject is its own database, as <c>-subject</c> searches it): every HSP with its
    /// score, bit score and E-value under the requested options, subjects ordered by their best E-value as
    /// the report orders them and the HSPs of a subject by <see cref="BlastProteinExtension.CompareByScore"/>. The stages are those of the program:
    /// the preliminary gapped stage per subject, the preliminary HSP writer (the collector, <c>-culling_limit</c> or <c>-best_hit_*</c>), the traceback
    /// (or the composition-based redo / Smith-Waterman traceback), the post-traceback pipe of the same filters, the E-value order and
    /// <c>-max_hsps</c>, <c>-qcov_hsp_perc</c>, <c>-subject_besthit</c>.
    /// </summary>
    public static List<Hit> Search(string query, IReadOnlyList<(string Id, string Sequence)> database, Options? searchOptions = null)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        var options = searchOptions ?? new Options();
        if (options.Matrix is null)
            options = options with { Matrix = BlastScoringMatrix.DefaultName };
        var matrix = BlastScoringMatrix.Get(options.Matrix);
        // an ungapped search ignores the gap costs (the program accepts any pair)
        if (!options.Ungapped && !BlastStatistics.HasProteinGapCosts(matrix.Name, options.GapOpen, options.GapExtend))
            throw new ArgumentException($"Gap costs {options.GapOpen}/{options.GapExtend} are not supported for {matrix.Name}.", nameof(searchOptions));
        if (options.Ungapped && options.CompositionBasedStatistics != BlastCompositionAdjustment.Mode.None)
            throw new ArgumentException("Composition-adjusted searches are not supported with an ungapped search (use -comp_based_stats 0).", nameof(searchOptions));
        if (options.WordSize is < 2 or > 7)
            throw new NotSupportedException("Only word sizes 2 .. 7 are supported.");
        if (options.QueryCoverageHspPercent is < 0 or > 100)
            throw new ArgumentException("-qcov_hsp_perc must be between 0 and 100.", nameof(searchOptions));
        if (options.CullingLimit < 0)
            throw new ArgumentException("-culling_limit must be 0 or more.", nameof(searchOptions));
        if (options.BestHitOverhang is { } overhang && (overhang <= 0 || overhang >= 0.5))
            throw new ArgumentException("-best_hit_overhang must be above 0 and below 0.5.", nameof(searchOptions));
        if (options.BestHitScoreEdge is { } edge && (edge <= 0 || edge >= 0.5))
            throw new ArgumentException("-best_hit_score_edge must be above 0 and below 0.5.", nameof(searchOptions));
        if (options.CullingLimit > 0 && (options.BestHitOverhang is not null || options.BestHitScoreEdge is not null))
            throw new ArgumentException("-culling_limit excludes -best_hit_overhang and -best_hit_score_edge.", nameof(searchOptions));
        int threshold = options.Threshold ?? matrix.SuggestedThreshold;
        int window = options.Window ?? matrix.SuggestedWindow;
        var mode = options.CompositionBasedStatistics;

        // query masks: lowercase residues (-lcase_masking) and SEG (-seg); soft masking hides them from the lookup table only, hard masking turns them into X
        string upper = query.ToUpperInvariant();
        var masked = new bool[upper.Length];
        bool anyMask = false;
        if (options.LowercaseMasking)
        {
            for (int i = 0; i < query.Length; i++)
                if (char.IsLower(query[i])) { masked[i] = true; anyMask = true; }
        }
        if (options.Seg is { } seg)
        {
            foreach (var (b, e) in BlastSeg.FindSegments(BlastCompositionAdjustment.Encode(upper), seg.Window, seg.Locut, seg.Hicut))
                for (int i = b; i <= e; i++) { masked[i] = true; anyMask = true; }
        }
        string q = upper;
        if (anyMask && !options.SoftMasking)
        {
            var chars = upper.ToCharArray();
            for (int i = 0; i < chars.Length; i++)
                if (masked[i]) chars[i] = 'X';
            q = new string(chars);
        }
        // pyrrolysine O is replaced by X in the query for the alignment scores ("One or more O characters replaced by X"); the identities and positives are counted on the original letters
        q = q.Replace('O', 'X');
        // the lookup table never indexes a word that touches a masked residue, in hard masking too (the lookup segments are the complement of the mask)
        bool[]? lookupMask = anyMask ? masked : null;

        int m = q.Length;
        if (options.Ungapped)
            return SearchUngapped(q, upper, database, options, matrix, window, lookupMask, threshold);
        string matrixName = matrix.Name;
        var stats = BlastStatistics.GetProteinGappedParameters(matrixName, options.GapOpen, options.GapExtend);
        var spouge = BlastStatistics.GetProteinSpougeParameters(matrixName, options.GapOpen, options.GapExtend);
        long totalLength = 0;
        foreach (var s in database)
            totalLength += s.Sequence.Length;
        // BlastHitSavingParametersUpdate: comp_based_stats 2 / 3 stretch the E-value of the cut-off score and of the preliminary reap by 5.
        double stretch = mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
        long searchSpace = options.SearchSpace;
        // a -subject search: the cut-off subject length is the shortest subject (s_MultiSeqGetMinLength, at least BLAST_SEQSRC_MINLENGTH)
        long minSubjectLength = Math.Max(database.Count == 0 ? 0 : database.Min(x => x.Sequence.Length), BlastProteinExtension.BlastSeqSrcMinLength);
        var ungappedBlock = BlastUngappedKarlin.Compute(q, matrix);
        // The parameters of a subject: a database search uses one set (cut-off subject length BLAST_SEQSRC_MINLENGTH = 10, database length), a -subject search (BLAST_OneSubjectUpdateParameters)
        // one set per subject, the subject as its own database (length of the subject, one sequence).
        SubjectParameters ParametersFor(int subjectLength)
        {
            long dbLength = Math.Max(options.DatabaseSize > 0 ? options.DatabaseSize : totalLength, 1);
            long cutoffSubject = options.PerSubjectStatistics ? minSubjectLength : BlastProteinExtension.BlastSeqSrcMinLength;
            var ps = BlastProteinExtension.ComputeParameters(m, 0, dbLength, options.EValue, false, ungappedBlock, stretch, cutoffSubject, options.GapOpen, options.GapExtend, matrix,
                options.XDropUngap, options.XDropGap, options.XDropGapFinal, options.WordSize, searchSpace);
            // blastp with E-value <= 10: approximate score-only gapped extension while the best ungapped HSP is below 0.68 of the cut-off
            ps = ps with { RestrictedAlign = options.EValue <= BlastProteinExtension.RestrictedAlignmentWorstEValue };
            return new SubjectParameters(ps, dbLength);
        }
        SubjectParameters? shared = options.PerSubjectStatistics ? null : ParametersFor(0);
        // -searchsp: E-value = searchsp * e^(-lambda * S + ln K) of the gapped block (BLAST_KarlinStoE_simple), no finite-size correction
        double EValueOf(double score, int subjectLength, double lambda, long dbLength) => searchSpace > 0
            ? searchSpace * Math.Exp((-lambda * score) + Math.Log(stats.K))
            : BlastStatistics.SpougeEValue(score, spouge, m, subjectLength, dbLength);
        var seeds = SeedFinder(q.ToUpperInvariant(), threshold, options.WordSize, matrix, lookupMask);
        double prelimE = options.EValue * (searchSpace > 0 ? 1.0 : stretch);

        // ---- stage 1: the preliminary gapped stage of every subject (blast_engine.c), in database order
        var prelims = new List<PrelimList>();
        for (int k = 0; k < database.Count; k++)
        {
            var (id, subject) = database[k];
            if (subject.Length < options.WordSize)
                continue;
            var sp = shared ?? ParametersFor(subject.Length);
            const int frame = 1;
            var found = BlastProteinExtension.PreliminaryFrame(q, subject, frame, seeds(subject.ToUpperInvariant()), window, sp.Ps, options.GapOpen, options.GapExtend);
            if (found.Count == 0)
                continue;
            // Blast_HSPListSortByScore, then s_Blast_HSPListReapByPrelimEvalue
            BlastProteinExtension.StableSort(found, BlastProteinExtension.CompareByScore);
            // the prelim engine (s_BlastSearchEngineCore) removes the HSPs inside the widened query range of a better one of the subject before anything is stored
            if (options.SubjectBestHit && found.Count > 1)
                found = [.. BlastHspFilters.SubjectBestHit(found.Select(h => (h.QStart, h.QEnd)).ToList()).Select(i => found[i])];
            var list = new List<PrelimHsp>();
            foreach (var h in found)
            {
                double e = EValueOf(h.Score, subject.Length, stats.Lambda, sp.DbLength);
                if (e <= prelimE)
                    list.Add(new PrelimHsp(h, e));
            }
            if (list.Count > 0)
                prelims.Add(new PrelimList(k, id, subject, sp, list));
        }

        // ---- stage 1b: the preliminary HSP writer
        prelims = ApplyPrelimWriter(prelims, options, m, mode != BlastCompositionAdjustment.Mode.None);

        // ---- stage 2: the traceback (or the composition-based redo) of every subject that is left
        var results = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        // -use_sw_tback: Blast_RedoAlignmentCore keeps the redone subjects in a heap (BlastCompo_Heap) that also decides whether a Smith-Waterman search of a subject is worth it
        // (the unified p-values of -comp_based_stats <n>u use it as well: it keeps the subjects by their composition-adjusted E-value, the Smith-Waterman pre-check compares the unadjusted E-value of the new alignment with it)
        var heap = options.SmithWatermanTraceback || options.UnifiedPValues ? new CompoHeap(Math.Max(options.MaxTargetSeqs, 1), InclusionEValue) : null;
        // (-subject runs every subject as its own search, there is no hit list to order) the redo of a database reads the matches in the order of the hit list (Blast_HSPListsSortByEvalue of the stream: best E-value, the score of the first HSP, the ordinal id)
        var redoOrder = heap is null || options.PerSubjectStatistics ? prelims : prelims.OrderBy(x => x, Comparer<PrelimList>.Create((a, b) =>
            CompareLists(a.Hsps.Min(x => x.EValue), a.Hsps[0].Hsp.Score, a.Order, b.Hsps.Min(x => x.EValue), b.Hsps[0].Hsp.Score, b.Order))).ToList();
        foreach (var pl in redoOrder)
        {
            var sp = pl.Parameters;
            var prelim = pl.Hsps.Select(x => x.Hsp).ToList();
            var hits = new List<Hit>();
            if (heap is not null)
            {
                if (heap.EarlyTermination(pl.Hsps.Min(x => x.EValue)))
                    continue;
                BlastCompositionRedo.SmithWatermanSettings? sw = null;
                if (options.SmithWatermanTraceback)
                {
                    long swSearchSpace = searchSpace > 0 ? searchSpace : EffectiveSearchSpace(stats, m, sp.DbLength, database.Count);
                    sw = new BlastCompositionRedo.SmithWatermanSettings(stats.K, swSearchSpace, options.EValue, (e, score) => heap.WouldInsert(e, score, pl.Order));
                }

                var redone = Redo(q, pl.Subject, prelim, stats, spouge, sp.DbLength, database.Count, options, sp.Ps, matrix, searchSpace, upper, sw);
                if (redone.Hits.Count > 0)
                    heap.Insert(redone.BestEValue, redone.BestScore, pl.Order, (pl.Id, redone.Hits.Select(x => ToHit(pl.Id, x.Hsp, x.EValue, stats)).ToList()));
                continue;
            }

            if (mode != BlastCompositionAdjustment.Mode.None)
            {
                foreach (var (h, e) in Redo(q, pl.Subject, prelim, stats, spouge, sp.DbLength, database.Count, options, sp.Ps, matrix, searchSpace, upper, null).Hits)
                    hits.Add(ToHit(pl.Id, h, e, stats));
            }
            else
            {
                foreach (var h in BlastProteinExtension.Traceback(q, prelim, sp.Ps, options.GapOpen, options.GapExtend, upper))
                {
                    double e = EValueOf(h.Score, pl.Subject.Length, stats.Lambda, sp.DbLength);
                    if (e <= options.EValue)
                        hits.Add(ToHit(pl.Id, h, e, stats));
                }
            }
            if (hits.Count > 0)
                results.Add((pl.Order, pl.Id, hits.Min(x => x.EValue), hits));
        }

        if (heap is not null)
        {
            foreach (var r in heap.Records)
                results.Add((r.SubjectIndex, r.Payload.Id, r.Payload.Hits.Min(x => x.EValue), r.Payload.Hits));
        }

        return Conclude(results, options, m);
    }

    // CSetupFactory::CreateHspWriter: best hit (without overhang), culling (limit + 3 above one), or the collector (the best prelim_hitlist_size subjects)
    private static List<PrelimList> ApplyPrelimWriter(List<PrelimList> prelims, Options options, int queryLength, bool compositionBased)
    {
        int prelimHitlistSize = PrelimHitlistSize(Math.Max(options.MaxTargetSeqs, 1), compositionBased);
        if (options.BestHitOverhang is not null || options.BestHitScoreEdge is not null)
        {
            double scoreEdge = options.BestHitScoreEdge ?? BlastHspFilters.BestHitScoreEdgeDefault;
            return PrunePrelim(RegroupPrelim(prelims, BlastHspFilters.BestHit(PrelimStream(prelims), queryLength, 0.0, scoreEdge)), prelimHitlistSize);
        }

        if (options.CullingLimit > 0)
        {
            int cullingMax = options.CullingLimit > 1 ? options.CullingLimit + 3 : options.CullingLimit;
            return RegroupPrelim(prelims, BlastHspFilters.Culling(PrelimStream(prelims), queryLength, cullingMax));
        }

        return PrunePrelim(prelims, prelimHitlistSize);
    }

    // Blast_RunTracebackSearch after the traceback of every subject: the hit list keeps the best hitlist_size subjects, the post-traceback pipe (the same
    // filters with the real limits, HSPs of a subject by E-value), the E-value order of the subjects, s_FilterBlastResults.
    private static List<Hit> Conclude(List<(int Order, string Id, double BestE, List<Hit> Hits)> results, Options options, int queryLength)
    {
        int hitlistSize = Math.Max(options.MaxTargetSeqs, 1);
        var kept = SortSubjects(results).Take(hitlistSize).ToList();
        bool bestHit = options.BestHitOverhang is not null || options.BestHitScoreEdge is not null;
        if (bestHit || options.CullingLimit > 0)
        {
            var stream = new List<BlastHspFilters.Item<Hit>>();
            foreach (var f in kept)
            {
                var byEValue = f.Hits.OrderBy(h => h.EValue).ToList();
                stream.AddRange(byEValue.Select(h => HitItem(f.Order, h)));
            }

            var survivors = bestHit
                ? BlastHspFilters.BestHit(stream, queryLength, options.BestHitOverhang ?? BlastHspFilters.BestHitOverhangDefault, options.BestHitScoreEdge ?? BlastHspFilters.BestHitScoreEdgeDefault)
                : BlastHspFilters.Culling(stream, queryLength, options.CullingLimit);
            kept = SortSubjects(RegroupResults(kept, survivors));
        }

        // with the unified p-values many HSPs of a subject share one E-value (the combined p-value saturates): the filters above saw them in the order of the redo (scaled score), the report sorts them by E-value, score and position
        return FinishResults(kept, options, queryLength, bestHit || options.CullingLimit > 0 || options.UnifiedPValues);
    }

    private sealed record SubjectParameters(BlastProteinExtension.Parameters Ps, long DbLength);

    private sealed record PrelimHsp(BlastProteinExtension.Hsp Hsp, double EValue);

    private sealed record PrelimList(int Order, string Id, string Subject, SubjectParameters Parameters, List<PrelimHsp> Hsps);

    /// <summary><c>GetPrelimHitlistSize</c> (blast_hits.c): 1050 subjects for a composition-based search with the default list, else twice the list (10 at least, list + 50 at most).</summary>
    internal static int PrelimHitlistSize(int hitlistSize, bool compositionBased)
    {
        if (compositionBased)
            return hitlistSize <= 500 ? 1050 : (hitlistSize * 2) + 50;
        return Math.Min(Math.Max(2 * hitlistSize, 10), hitlistSize + 50);
    }

    private static IEnumerable<BlastHspFilters.Item<PrelimHsp>> PrelimStream(List<PrelimList> prelims)
    {
        foreach (var pl in prelims)
            foreach (var h in pl.Hsps)
                yield return new BlastHspFilters.Item<PrelimHsp>(h, pl.Order, h.Hsp.QStart, h.Hsp.QEnd, h.Hsp.Score, h.Hsp.SStart, h.EValue);
    }

    // the survivors of a preliminary filter back into per-subject lists (sorted by score again, as the writers' Final does)
    private static List<PrelimList> RegroupPrelim(List<PrelimList> before, List<BlastHspFilters.Item<PrelimHsp>> survivors)
    {
        var bySubject = new Dictionary<int, List<PrelimHsp>>();
        foreach (var s in survivors)
        {
            if (!bySubject.TryGetValue(s.SubjectId, out var list))
                bySubject[s.SubjectId] = list = [];
            list.Add(s.Payload);
        }
        var result = new List<PrelimList>();
        foreach (var pl in before)
        {
            if (!bySubject.TryGetValue(pl.Order, out var list))
                continue;
            BlastProteinExtension.StableSort(list, (a, b) => BlastProteinExtension.CompareByScore(a.Hsp, b.Hsp));
            result.Add(pl with { Hsps = list });
        }
        return result;
    }

    // the collector (Blast_HitListUpdate): the best prelim_hitlist_size subjects in the order of s_EvalueCompareHSPLists
    private static List<PrelimList> PrunePrelim(List<PrelimList> lists, int size)
    {
        if (lists.Count <= size)
            return lists;
        var ordered = new List<PrelimList>(lists);
        ordered.Sort((a, b) => CompareLists(a.Hsps.Min(x => x.EValue), a.Hsps[0].Hsp.Score, a.Order, b.Hsps.Min(x => x.EValue), b.Hsps[0].Hsp.Score, b.Order));
        var keep = new HashSet<int>(ordered.Take(size).Select(x => x.Order));
        return [.. lists.Where(x => keep.Contains(x.Order))];
    }

    private static BlastHspFilters.Item<Hit> HitItem(int order, Hit h) =>
        new(h, order, h.QueryStart - 1, h.QueryEnd, h.Score, h.SubjectStart - 1, h.EValue);

    private static List<(int Order, string Id, double BestE, List<Hit> Hits)> RegroupResults(List<(int Order, string Id, double BestE, List<Hit> Hits)> before, List<BlastHspFilters.Item<Hit>> survivors)
    {
        var bySubject = new Dictionary<int, List<Hit>>();
        foreach (var s in survivors)
        {
            if (!bySubject.TryGetValue(s.SubjectId, out var list))
                bySubject[s.SubjectId] = list = [];
            list.Add(s.Payload);
        }
        var result = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        foreach (var f in before)
        {
            if (!bySubject.TryGetValue(f.Order, out var list))
                continue;
            BlastProteinExtension.StableSort(list, CompareReportedScore);
            result.Add((f.Order, f.Id, list.Min(x => x.EValue), list));
        }
        return result;
    }

    // the order in which the HSPs of a subject are reported: E-value ascending, then the printed score descending, subject start ascending, subject end descending,
    // query start ascending, query end descending
    private static int CompareDisplay(Hit x, Hit y)
    {
        int c = x.EValue.CompareTo(y.EValue);
        return c != 0 ? c : CompareReportedScore(x, y);
    }

    // the Final of the culling and best-hit writers sorts the HSPs of a subject by Blast_HSPListSortByScore: the reported (normalised) score, then subject start
    // ascending, subject end descending, query start ascending, query end descending (the composition-adjusted ties of the scaled score are lost)
    private static int CompareReportedScore(Hit x, Hit y)
    {
        int c = y.Score.CompareTo(x.Score);
        if (c != 0) return c;
        c = x.SubjectStart.CompareTo(y.SubjectStart);
        if (c != 0) return c;
        c = y.SubjectEnd.CompareTo(x.SubjectEnd);
        if (c != 0) return c;
        c = x.QueryStart.CompareTo(y.QueryStart);
        return c != 0 ? c : y.QueryEnd.CompareTo(x.QueryEnd);
    }

    // s_EvalueCompareHSPLists: best E-value (two values below 1e-180 are equal), then the score of the first HSP (higher first), then the ordinal id, higher first
    private static int CompareLists(double bestA, int scoreA, int orderA, double bestB, int scoreB, int orderB)
    {
        const double epsilon = 1.0e-180;
        if (!(bestA < epsilon && bestB < epsilon))
        {
            if (bestA < bestB) return -1;
            if (bestA > bestB) return 1;
        }
        if (scoreA != scoreB) return scoreA > scoreB ? -1 : 1;
        return orderB.CompareTo(orderA);
    }

    /// <summary>
    /// What <c>s_FilterBlastResults</c> and the final pruning do after the hit list is in E-value order: <c>-max_hsps</c> keeps the first HSPs of every subject,
    /// <c>-qcov_hsp_perc</c> deletes the HSPs whose query coverage (percent of the query length, 0.5 added below 99) is under the limit and the subjects left
    /// without an HSP, <c>-subject_besthit</c> deletes the HSPs inside the widened query range of an earlier HSP. The order of the subjects is not recomputed.
    /// </summary>
    private static List<Hit> FinishResults(List<(int Order, string Id, double BestE, List<Hit> Hits)> subjects, Options options, int queryLength, bool displayByEValue)
    {
        var result = new List<Hit>();
        foreach (var f in subjects)
        {
            var hits = f.Hits;
            if (options.MaxHsps > 0 && hits.Count > options.MaxHsps)
                hits = hits.GetRange(0, options.MaxHsps);
            if (options.QueryCoverageHspPercent > 0)
            {
                hits = [.. hits.Where(h => !(Coverage(h, queryLength) < options.QueryCoverageHspPercent))];
                // s_FilterBlastResults frees the HSP list of a subject left without an HSP and then hands the same (freed) pointer to Blast_HSPListSubjectBestHit:
                // valgrind reports an invalid read of the freed list (B09 WP114h F501), the answer depends on the freed memory
                if (hits.Count == 0 && options.SubjectBestHit)
                    throw new NotSupportedException("-qcov_hsp_perc with -subject_besthit: blastp 2.12.0 reads the freed HSP list of a subject whose HSPs were all removed by the coverage filter (undefined behaviour).");
            }

            if (options.SubjectBestHit && hits.Count > 1)
            {
                var keep = BlastHspFilters.SubjectBestHit(hits.Select(h => (h.QueryStart - 1, h.QueryEnd)).ToList());
                hits = [.. keep.Select(i => hits[i])];
            }
            // after a post-traceback filter the list is in the order of its Final (reported score, then positions: the max_hsps cut and the coverage test
            // saw that order); the HSPs of a subject are reported by E-value
            if (displayByEValue)
                hits = [.. hits.OrderBy(h => h, Comparer<Hit>.Create(CompareDisplay))];
            // s_BlastHSP2SeqAlign (blast_seqalign.cpp): an HSP whose printed score is 0 yields no alignment and is not reported
            result.AddRange(hits.Where(h => h.Score != 0));
        }
        return result;
    }

    // Blast_HSPGetQueryCoverage
    private static double Coverage(Hit h, int queryLength)
    {
        double pct = 0;
        if (queryLength > 0)
        {
            pct = 100.0 * (h.QueryEnd - (h.QueryStart - 1)) / queryLength;
            if (pct < 99)
                pct += 0.5;
        }
        return pct;
    }

    /// <summary>
    /// <c>s_EvalueCompareHSPLists</c>: subjects by best E-value (two values below 1e-180 are equal), then by the score of the first HSP (higher first),
    /// then by the ordinal id of the subject, <b>higher first</b> (<c>BLAST_CMP(h2-&gt;oid, h1-&gt;oid)</c>). The ungapped E-value does not depend on the subject length, so ties are common there.
    /// </summary>
    private static List<(int Order, string Id, double BestE, List<Hit> Hits)> SortSubjects(List<(int Order, string Id, double BestE, List<Hit> Hits)> found)
    {
        var list = new List<(int Order, string Id, double BestE, List<Hit> Hits)>(found);
        list.Sort((a, b) => CompareLists(a.BestE, a.Hits[0].Score, a.Order, b.BestE, b.Hits[0].Score, b.Order));
        return list;
    }

    // ---------------- compressed-alphabet lookup table (-word_size 6 and 7) ----------------

    // NCBIstdaa letters in code order: the rows of the frequency ratios
    private const string StdaaLetters = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";

    // s_alphabet10 (word size 7) and s_alphabet15 (word size 6) of blast_stat.c (Edgar 2004, PMID 14729922): the groups of letters of one compressed letter
    private static readonly string[] Alphabet10 = ["IJLMV", "AST", "BDENZ", "KQR", "G", "FY", "P", "H", "C", "W"];
    private static readonly string[] Alphabet15 = ["ST", "IJV", "LM", "KR", "EQZ", "A", "G", "BD", "P", "N", "F", "Y", "H", "C", "W"];

    /// <summary>
    /// The seed finder of a <c>blastp</c> query: for the word sizes 2 .. 5 the neighbourhood table of <see cref="BuildWordIndex"/>, for the
    /// word sizes 6 and 7 the compressed-alphabet table (<see cref="BuildCompressedIndex"/>), which BLAST+ selects for any word size above 5.
    /// </summary>
    private static Func<string, IEnumerable<(int S, int Q)>> SeedFinder(string query, int threshold, int wordSize, BlastScoringMatrix matrix, bool[]? masked)
    {
        if (wordSize <= 5)
        {
            var index = BuildWordIndex(query, threshold, wordSize, matrix, masked);
            return subject => WordHits(subject, index, wordSize);
        }
        var compressed = BuildCompressedIndex(query, threshold, wordSize, matrix, masked, out var table, out int size);
        return subject => CompressedWordHits(subject, compressed, wordSize, table, size);
    }

    /// <summary>
    /// <c>BlastCompressedAaLookupTableNew</c> (<c>blast_aalookup.c</c>, <c>SCompressedAlphabetNew</c> of <c>blast_stat.c</c>) for the word sizes 6 (15 letters)
    /// and 7 (10 letters): the 28 x n score matrix of the compressed letters (100 / λ_ungapped times the log of the frequency ratio of the query letter and the
    /// group, weighted by the background of the group's letters), the neighbouring words of every query word at the threshold times 100,
    /// the exact word when its self score is below it. Query words with a letter outside the compressed alphabet (X, U, O, *) are not indexed.
    /// </summary>
    public static Dictionary<int, List<int>> BuildCompressedIndex(string query, int threshold, int wordSize, BlastScoringMatrix matrix, bool[]? masked,
        out int[] compressTable, out int alphabetSize)
    {
        var groups = wordSize == 7 ? Alphabet10 : Alphabet15;
        int size = groups.Length;
        alphabetSize = size;
        compressTable = new int[128];
        Array.Fill(compressTable, -1);
        for (int g = 0; g < size; g++)
            foreach (char c in groups[g])
                compressTable[c] = g;

        double lambda = BlastStatistics.GetProteinUngappedParameters(matrix.Name).Lambda;
        double scale = 100.0 / lambda;
        // Blast_ResFreqStdComp: the Robinson and Robinson background of the 20 standard letters, normalised; 0 for the others
        var prob = new double[128];
        for (int i = 0; i < 20; i++)
            prob[ProteinAligner.Labels[i]] = BlastUngappedKarlin.Background[i];
        var conditional = new double[128];
        foreach (var group in groups)
        {
            double sum = 0;
            foreach (char c in group) sum += prob[c];
            foreach (char c in group) conditional[c] = prob[c] / sum;
        }
        // scores[a, c]: a over the NCBIstdaa letters that have a compressed letter
        var scores = new int[128, size];
        var rowMax = new int[128];
        double minFrequency = -32768.0 / scale;
        foreach (var group in groups)
        {
            foreach (char a in group)
            {
                int row = StdaaLetters.IndexOf(a);
                rowMax[a] = int.MinValue;
                for (int c = 0; c < size; c++)
                {
                    double val = 0;
                    foreach (char aa in groups[c])
                        val += matrix.FrequencyRatios[(row * 28) + StdaaLetters.IndexOf(aa)] * conditional[aa];
                    val = val < 1e-8 ? minFrequency : Math.Log(val);
                    double x = val * scale;
                    x += x >= 0.0 ? 0.5 : -0.5;
                    scores[a, c] = (int)(long)x;
                    rowMax[a] = Math.Max(rowMax[a], scores[a, c]);
                }
            }
        }

        int limit = (int)(100.0 * threshold);
        var index = new Dictionary<int, List<int>>();
        var letters = new char[wordSize];
        var word = new int[wordSize];
        var suffix = new int[wordSize + 1];
        for (int i = 0; i + wordSize <= query.Length; i++)
        {
            bool skip = false;
            int self = 0;
            for (int k = 0; k < wordSize; k++)
            {
                char ch = query[i + k];
                if (ch >= 128 || compressTable[ch] < 0 || (masked is not null && masked[i + k])) { skip = true; break; }
                letters[k] = ch;
                self += scores[ch, compressTable[ch]];
            }
            if (skip)
                continue;
            if (limit == 0 || self < limit)
            {
                int code = 0, mul = 1;
                for (int k = 0; k < wordSize; k++) { code += compressTable[letters[k]] * mul; mul *= size; }
                Add(index, code, i);
            }
            if (limit == 0)
                continue;
            suffix[wordSize] = 0;
            for (int k = wordSize - 1; k >= 0; k--)
                suffix[k] = suffix[k + 1] + rowMax[letters[k]];
            Neighbors(index, scores, letters, suffix, size, limit, word, 0, 0, i);
        }
        return index;
    }

    private static void Add(Dictionary<int, List<int>> index, int code, int offset)
    {
        if (!index.TryGetValue(code, out var list))
            index[code] = list = [];
        list.Add(offset);
    }

    private static void Neighbors(Dictionary<int, List<int>> index, int[,] scores, char[] letters, int[] suffix, int size, int limit, int[] word, int pos, int score, int offset)
    {
        for (int c = 0; c < size; c++)
        {
            int next = score + scores[letters[pos], c];
            if (next + suffix[pos + 1] < limit)
                continue;
            word[pos] = c;
            if (pos == letters.Length - 1)
            {
                int code = 0, mul = 1;
                for (int k = 0; k < word.Length; k++) { code += word[k] * mul; mul *= size; }
                Add(index, code, offset);
            }
            else
            {
                Neighbors(index, scores, letters, suffix, size, limit, word, pos + 1, next, offset);
            }
        }
    }

    private static IEnumerable<(int S, int Q)> CompressedWordHits(string subject, Dictionary<int, List<int>> index, int wordSize, int[] table, int size)
    {
        for (int j = 0; j + wordSize <= subject.Length; j++)
        {
            int code = 0, mul = 1;
            bool valid = true;
            for (int k = 0; k < wordSize; k++)
            {
                char ch = subject[j + k];
                int c = ch < 128 ? table[ch] : -1;
                if (c < 0) { valid = false; break; }
                code += c * mul;
                mul *= size;
            }
            if (!valid || !index.TryGetValue(code, out var positions))
                continue;
            foreach (int q in positions)
                yield return (j, q);
        }
    }

    // blastp -ungapped: the ungapped extents of the two-hit scan are the HSPs; their E-values come from the sum statistics of the even-gap
    // linking (BLAST_LinkHsps / s_BlastEvenGapLinkHSPs, do_sum_stats is on for ungapped searches) with the query-specific ungapped Karlin block.
    private static List<Hit> SearchUngapped(string q, string unmaskedQuery, IReadOnlyList<(string Id, string Sequence)> database, Options options,
        BlastScoringMatrix matrix, int window, bool[]? lookupMask, int threshold)
    {
        int m = q.Length;
        var u = BlastUngappedKarlin.Compute(q, matrix);
        var standard = BlastStatistics.GetProteinUngappedParameters(matrix.Name);
        var kbp = new BlastStatistics.Parameters(0, 0, int.MaxValue, int.MaxValue, u.Lambda, u.K, u.H, standard.Alpha, standard.Beta, false);
        long total = 0;
        foreach (var s in database)
            total += s.Sequence.Length;
        long dbLength = options.DatabaseSize > 0 ? options.DatabaseSize : total;
        // BLAST_CalcEffLengths with the ungapped block: the length adjustment of the database and the effective search space (or -searchsp)
        int adjustment = BlastStatistics.ComputeLengthAdjustment(kbp, m, Math.Max(dbLength, 1), Math.Max(database.Count, 1));
        long effSearchSpace = options.SearchSpace > 0
            ? options.SearchSpace
            : Math.Max(dbLength - ((long)database.Count * adjustment), 1) * (m - adjustment);
        // BlastHitSavingParametersUpdate (BLAST_Cutoffs on the ungapped block) and BlastInitialWordParametersUpdate (gap trigger)
        double ln2 = Math.Log(2);
        int cutoffMax = options.EValue > 0
            ? Math.Max((int)Math.Ceiling(Math.Log(u.K * effSearchSpace / Math.Max(options.EValue, 1.0e-297)) / u.Lambda), 1)
            : 1;
        int gapTrigger = (int)((BlastProteinExtension.GapTriggerBits * ln2 + u.LogK) / u.Lambda);
        int cutoff = Math.Min(gapTrigger, cutoffMax);
        int xInit = (int)Math.Ceiling(options.XDropUngap * ln2 / u.Lambda);
        var ps = new BlastProteinExtension.Parameters(xInit, cutoff, 0, 0, cutoff, matrix.ExtendedScores, options.WordSize);
        var seeds = SeedFinder(q.ToUpperInvariant(), threshold, options.WordSize, matrix, lookupMask);
        byte[] counted = BlastProteinExtension.Codes(unmaskedQuery);
        var prelims = new List<PrelimList>();
        for (int k = 0; k < database.Count; k++)
        {
            var (id, subject) = database[k];
            if (subject.Length < options.WordSize)
                continue;
            var hsps = BlastProteinExtension.UngappedHsps(q, subject, 1, seeds(subject.ToUpperInvariant()), window, ps);
            // Blast_HSPListGetEvalues (no sum statistics: the C++ API creates the hit-saving options of a gapped search, whose do_sum_stats is off,
            // and -ungapped does not turn it on): E = effective search space * e^(-lambda * S + ln K)
            var list = new List<PrelimHsp>();
            foreach (var h in hsps)
            {
                double e = effSearchSpace * Math.Exp((-u.Lambda * h.Score) + u.LogK);
                if (e <= options.EValue)
                    list.Add(new PrelimHsp(h, e));
            }

            if (list.Count > 0)
                prelims.Add(new PrelimList(k, id, subject, new SubjectParameters(ps, dbLength), list));
        }

        var found = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        foreach (var pl in ApplyPrelimWriter(prelims, options, m, false))
        {
            var hits = new List<Hit>();
            foreach (var (h, e) in pl.Hsps)
            {
                BlastProteinExtension.Tally(h, counted, matrix.ExtendedScores);
                hits.Add(ToHit(pl.Id, h, e, kbp));
            }

            found.Add((pl.Order, pl.Id, hits.Min(x => x.EValue), hits));
        }

        return Conclude(found, options, m);
    }

    /// <summary>
    /// The XML report of blastp prints an E-value below 1e-180 as 0 (measured: 3.4e-180 is printed, 4.5e-261 and 3.6e-311 are printed as 0; 1e-180 is the epsilon of
    /// <c>s_EvalueComp</c> of <c>blast_hits.c</c> below which two E-values are equal).
    /// </summary>
    public const double ReportedEValueFloor = 1.0e-180;

    private static Hit ToHit(string id, BlastProteinExtension.Hsp h, double e, BlastStatistics.Parameters stats) =>
        new(id, h.QStart + 1, h.QEnd, h.SStart + 1, h.SEnd, h.Score, BlastStatistics.BitScore(h.Score, stats), e < ReportedEValueFloor ? 0.0 : e, h.Identities, h.Positives, h.Columns) { Script = h.Script };

    // Blast_RedoAlignmentCore for one subject (blast_kappa.c): realign every preliminary HSP with the composition-adjusted scaled matrix,
    // remove contained HSPs, give E-values from the scaled scores, keep those at or below the E-value cut-off and normalise the scores.
    private static RedoResult Redo(string query, string subject, List<BlastProteinExtension.Hsp> prelim,
        BlastStatistics.Parameters stats, BlastStatistics.SpougeParameters spouge, long dbLength, long dbSequences, Options options, BlastProteinExtension.Parameters ps,
        BlastScoringMatrix matrix, long searchSpace, string unmaskedQuery, BlastCompositionRedo.SmithWatermanSettings? smithWaterman)
    {
        var result = new List<(BlastProteinExtension.Hsp, double)>();
        int m = query.Length;
        int scale = options.CompositionBasedStatistics == BlastCompositionAdjustment.Mode.None ? 1 : BlastCompositionRedo.ScalingFactor;
        var proteins = new Dictionary<int, string> { [prelim[0].Frame] = subject };
        var settings = new BlastCompositionRedo.Settings(options.CompositionBasedStatistics, stats.Lambda, ps.GappedCutoff, false, options.GapOpen, options.GapExtend,
            TranslatedSubject: false, Matrix: matrix, FinalXDropBits: options.XDropGapFinal, ExtensionFinalXDrop: ps.FinalXDrop, UnifiedPValues: options.UnifiedPValues);
        double compositionPValue;
        var aligned = smithWaterman is null
            ? BlastCompositionRedo.RedoOneMatch(query, prelim, proteins, settings, out compositionPValue)
            : BlastCompositionRedo.RedoOneMatchSmithWaterman(query, prelim, subject, settings, smithWaterman, out compositionPValue);
        // s_HitlistEvaluateAndPurge: the E-values of the subject combine the alignment p-value with the composition p-value of the pair (s_AdjustEvaluesForComposition); that function reads the
        // query context at context_index (one past the frame loop = the next query's) even for an empty list of alignments
        bool unifiedAdjustment = options.UnifiedPValues && compositionPValue >= 0 && compositionPValue <= 1;
        int nextQueryLength = 0;
        if (unifiedAdjustment)
        {
            nextQueryLength = options.NextQueryLength ?? throw new NotSupportedException(
                "undefined behaviour: blastp 2.12.0 -comp_based_stats <n>u reads the query context after the last query of the run (out of the array, valgrind: invalid read), so the E-values of the last query depend on heap garbage.");
        }

        if (aligned.Count == 0)
            return new RedoResult(result, double.MaxValue, 0);
        aligned.Sort((x, y) =>
        {
            int c = y.ScaledScore.CompareTo(x.ScaledScore);
            if (c != 0) return c;
            c = x.Hsp.SStart.CompareTo(y.Hsp.SStart);
            if (c != 0) return c;
            c = y.Hsp.SEnd.CompareTo(x.Hsp.SEnd);
            if (c != 0) return c;
            c = x.Hsp.QStart.CompareTo(y.Hsp.QStart);
            return c != 0 ? c : y.Hsp.QEnd.CompareTo(x.Hsp.QEnd);
        });
        if (aligned.Count > 1)
            BlastCompositionRedo.ReapContained(aligned);
        var eValues = new double[aligned.Count];
        for (int i = 0; i < aligned.Count; i++)
            eValues[i] = searchSpace > 0
                ? searchSpace * Math.Exp((-(stats.Lambda / scale) * aligned[i].ScaledScore) + Math.Log(stats.K))
                : BlastStatistics.SpougeEValue(aligned[i].ScaledScore / (double)scale, spouge, m, subject.Length, dbLength);
        if (unifiedAdjustment)
        {
            int lengthAdjustment = nextQueryLength > 0 ? BlastStatistics.ComputeLengthAdjustment(stats, nextQueryLength, dbLength, dbSequences) : 0;
            long effectiveSearchSpace = searchSpace;
            if (effectiveSearchSpace <= 0)
                effectiveSearchSpace = nextQueryLength > 0 ? EffectiveSearchSpace(stats, nextQueryLength, dbLength, dbSequences) : 0;
            BlastUnifiedPValues.AdjustEValues(eValues, compositionPValue, nextQueryLength, subject.Length, lengthAdjustment, effectiveSearchSpace);
        }

        if (eValues.Min() > options.EValue)
            return new RedoResult(result, double.MaxValue, 0);
        byte[] q = BlastProteinExtension.Codes(unmaskedQuery);
        double bestE = double.MaxValue;
        int bestScore = 0;
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > options.EValue)
                continue;
            if (result.Count == 0)
                bestScore = aligned[i].ScaledScore;
            bestE = Math.Min(bestE, eValues[i]);
            var h = aligned[i].Hsp;
            double x = aligned[i].ScaledScore / (double)scale;
            h.Score = (int)(x + (x >= 0 ? 0.5 : -0.5));
            BlastProteinExtension.Tally(h, q, ps.ScoreMatrix);
            result.Add((h, eValues[i]));
        }

        return new RedoResult(result, bestE, bestScore);
    }

    private sealed record RedoResult(List<(BlastProteinExtension.Hsp Hsp, double EValue)> Hits, double BestEValue, int BestScore);

    /// <summary><c>PSI_INCLUSION_ETHRESH</c>: <c>Blast_RedoAlignmentCore</c> keeps every redone subject with an E-value up to it, whatever the size of the list.</summary>
    private const double InclusionEValue = 0.002;

    // BLAST_ComputeLengthAdjustment and the effective search space of the query context (BLAST_CalcEffLengths)
    private static long EffectiveSearchSpace(BlastStatistics.Parameters stats, int queryLength, long dbLength, long sequences)
    {
        int adjustment = BlastStatistics.ComputeLengthAdjustment(stats, queryLength, dbLength, sequences);
        long effectiveDb = dbLength - (sequences * adjustment);
        if (effectiveDb <= 0)
            effectiveDb = 1;
        return effectiveDb * (queryLength - adjustment);
    }

    /// <summary><c>BlastCompo_Heap</c> (compo_heap.c): the redone subjects of one query, the worst one is replaced once the list holds <c>heapThreshold</c> subjects, unless both are below <c>ecutoff</c>.</summary>
    private sealed class CompoHeap(int threshold, double ecutoff)
    {
        public sealed record Record(double BestEValue, int BestScore, int SubjectIndex, (string Id, List<Hit> Hits) Payload);

        private readonly List<Record> _records = [];

        public IReadOnlyList<Record> Records => _records;

        private double WorstEValue => _records.Count == 0 ? 0.0 : _records.Max(r => r.BestEValue);

        // s_CompoHeapRecordCompare: a is worse than b
        private static bool Worse(Record a, Record b)
        {
            int c = a.BestEValue.CompareTo(b.BestEValue);
            if (c == 0)
                c = b.BestScore.CompareTo(a.BestScore);
            if (c == 0)
                c = b.SubjectIndex.CompareTo(a.SubjectIndex);
            return c > 0;
        }

        private Record Root()
        {
            var root = _records[0];
            foreach (var r in _records)
            {
                if (Worse(r, root))
                    root = r;
            }

            return root;
        }

        // BlastCompo_EarlyTermination for one query
        public bool EarlyTermination(double evalue) => _records.Count >= threshold && WorstEValue <= ecutoff && evalue > 5 * ecutoff;

        public bool WouldInsert(double evalue, int score, int subjectIndex)
        {
            if (_records.Count < threshold || evalue <= ecutoff || evalue < WorstEValue)
                return true;
            return Worse(Root(), new Record(evalue, score, subjectIndex, default));
        }

        // BlastCompo_HeapInsert: the record joins unless it is the worse one when the list is full (it then replaces the worst)
        public void Insert(double evalue, int score, int subjectIndex, (string Id, List<Hit> Hits) payload)
        {
            var record = new Record(evalue, score, subjectIndex, payload);
            if (!WouldInsert(evalue, score, subjectIndex))
                return;
            if (_records.Count < threshold || (evalue <= ecutoff && WorstEValue <= ecutoff))
            {
                _records.Add(record);
                return;
            }

            var root = Root();
            if (Worse(root, record))
            {
                _records.Remove(root);
                _records.Add(record);
            }
        }
    }
}
