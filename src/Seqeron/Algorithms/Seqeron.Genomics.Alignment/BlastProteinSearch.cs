using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The NCBI BLAST+ <c>blastp</c> search of one protein query against a protein database: the neighbourhood word lookup
/// (<c>blast_aalookup.c</c>; full alphabet for the word sizes 2 - 5, compressed alphabet for 6 and 7 and, on request, 5), the two-hit
/// ungapped and preliminary gapped X-drop stages (<see cref="BlastProteinExtension"/>), the composition-based statistics redo or the
/// Smith-Waterman traceback (<see cref="BlastCompositionRedo"/>, <see cref="BlastCompositionAdjustment"/>:
/// <c>-comp_based_stats 0 / 1 / 2 / 3</c>, <c>-use_sw_tback</c>), SEG and soft / lowercase masking of the query
/// (<see cref="BlastSeg"/>), the HSP filters and the E-values as <c>blastp</c> prints them. It is the one protein search of the
/// library: <see cref="AlignmentSignificance"/>, <see cref="BlastpRun"/>, the translated search, orthology, antimicrobial-resistance
/// and functional-prediction callers and the translated protein-marker search (lookup table) use it.
/// </summary>
/// <remarks>
/// The defaults are those of the <c>blastp</c> command line: <c>-evalue 10 -threshold 11 -window_size 40 -comp_based_stats 2
/// -seg no -max_target_seqs 500</c>, BLOSUM62 11/1, word size 3. Residues: <c>U</c> scores as <c>C</c>, <c>O</c> as <c>X</c>,
/// <c>J</c> as leucine or isoleucine, symbols outside <c>ARNDCQEGHILKMFPSTWYVBZX*UOJ</c> are not seeded and read as <c>X</c>.
/// Queries longer than 10002 residues are not split into overlapping chunks as <c>blastp</c> does.
/// </remarks>
public static class BlastProteinSearch
{
    /// <summary>Protein word size of <c>blastp</c> (<c>-word_size 3</c>).</summary>
    public const int WordSize = 3;

    /// <summary>Default neighbourhood threshold (<c>-threshold 11</c>, BLOSUM62).</summary>
    public const int DefaultThreshold = 11;

    /// <summary>Default two-hit window (<c>-window_size 40</c>).</summary>
    public const int DefaultWindow = 40;

    /// <summary>
    /// The XML report of blastp prints an E-value below 1e-180 as 0 (measured: 3.4e-180 is printed, 4.5e-261 and 3.6e-311 are printed as 0; 1e-180 is the epsilon of
    /// <c>s_EvalueComp</c> of <c>blast_hits.c</c> below which two E-values are equal).
    /// </summary>
    public const double ReportedEValueFloor = 1.0e-180;

    /// <summary>Search settings; the defaults are the <c>blastp</c> defaults.</summary>
    public sealed record Options
    {
        /// <summary><c>-comp_based_stats</c>: 0 none, 1 scale the matrix, 2 conditional (default), 3 unconditional adjustment.</summary>
        public BlastCompositionAdjustment.Mode CompositionBasedStatistics { get; init; } = BlastCompositionAdjustment.Mode.Conditional;

        /// <summary><c>-evalue</c>: largest reported E-value (default 10).</summary>
        public double MaxEValue { get; init; } = 10.0;

        /// <summary><c>-gapopen</c> (default 11).</summary>
        public int GapOpen { get; init; } = 11;

        /// <summary><c>-gapextend</c> (default 1).</summary>
        public int GapExtend { get; init; } = 1;

        /// <summary>
        /// <c>-threshold</c>: neighbourhood word score T; null = the default of the matrix (<see cref="BlastScoringMatrix.SuggestedThreshold"/>,
        /// 11 for BLOSUM62), or 19.3 for word size 5 on the compressed alphabet (<see cref="CompressedAlphabet"/>).
        /// </summary>
        public double? NeighborhoodThreshold { get; init; }

        /// <summary><c>-window_size</c>: two-hit window A (0 = one-hit mode; null = the default of the matrix, <see cref="BlastScoringMatrix.SuggestedWindow"/>).</summary>
        public int? TwoHitWindow { get; init; }

        /// <summary><c>-word_size</c> (2 .. 7; default 3).</summary>
        public int WordSize { get; init; } = BlastProteinSearch.WordSize;

        /// <summary>
        /// Word size 5 on the 15-letter compressed alphabet (default false). The word sizes 6 and 7 always use a compressed alphabet, the
        /// word sizes 2 - 4 never. The versions of BLAST+ differ at word size 5: 2.12.0 seeds it on the full alphabet (measured), 2.17.0
        /// (<c>blastp-fast</c>, <c>-word_size 5</c>; <c>blast_args.cpp</c>: threshold 19.3) on the compressed one.
        /// </summary>
        public bool CompressedAlphabet { get; init; }

        /// <summary><c>-matrix</c> (BLOSUM45 / 50 / 62 / 80 / 90, PAM30 / 70 / 250; default BLOSUM62).</summary>
        public string Matrix { get; init; } = BlastScoringMatrix.DefaultName;

        /// <summary><c>-xdrop_ungap</c> in bits.</summary>
        public double XDropUngap { get; init; } = BlastProteinExtension.UngappedXDropBits;

        /// <summary><c>-xdrop_gap</c> in bits.</summary>
        public double XDropGap { get; init; } = BlastProteinExtension.GappedXDropBits;

        /// <summary><c>-xdrop_gap_final</c> in bits.</summary>
        public double XDropGapFinal { get; init; } = BlastProteinExtension.FinalXDropBits;

        /// <summary><c>-ungapped</c> (needs <c>-comp_based_stats 0</c>).</summary>
        public bool Ungapped { get; init; }

        /// <summary><c>-dbsize</c>: the database length used by the cut-offs and E-values; null = the length of the database.</summary>
        public long? EffectiveDatabaseLength { get; init; }

        /// <summary><c>-searchsp</c>: the effective search space (0 = computed).</summary>
        public long SearchSpace { get; init; }

        /// <summary>
        /// <c>-seg</c>: the SEG filter of the query (null = <c>-seg no</c>, the default; <c>new SegOptions()</c> = <c>-seg yes</c>, 12 2.2 2.5).
        /// The search runs SEG as <c>blast_seg.c</c> does (<see cref="SegCompatibility.BlastPlus"/>), whatever
        /// <see cref="SegOptions.Compatibility"/> says.
        /// </summary>
        public SegOptions? Seg { get; init; }

        /// <summary><c>-soft_masking</c>: masked residues only hide words from the lookup table; false masks the query residues themselves with X.</summary>
        public bool SoftMasking { get; init; }

        /// <summary><c>-lcase_masking</c>: lowercase query residues are masked.</summary>
        public bool LowercaseMasking { get; init; }

        /// <summary><c>-max_target_seqs</c>: largest number of subjects reported (default 500; <see cref="int.MaxValue"/> keeps every subject).</summary>
        public int MaxTargetSequences { get; init; } = 500;

        /// <summary><c>-max_hsps</c> (0 = unlimited).</summary>
        public int MaxHsps { get; init; }

        /// <summary><c>-qcov_hsp_perc</c>: HSPs covering less of the query are dropped (0 = off, at most 100).</summary>
        public double QueryCoverageHspPercent { get; init; }

        /// <summary><c>-culling_limit</c>: at most that many HSPs may cover any query position (0 = off); excludes the best-hit options.</summary>
        public int CullingLimit { get; init; }

        /// <summary><c>-best_hit_overhang</c> (0 .. 0.5 exclusive; null = off, or 0.1 when only the score edge is given).</summary>
        public double? BestHitOverhang { get; init; }

        /// <summary><c>-best_hit_score_edge</c> (0 .. 0.5 exclusive; null = off, or 0.1 when only the overhang is given).</summary>
        public double? BestHitScoreEdge { get; init; }

        /// <summary><c>-subject_besthit</c>: drops the HSPs of a subject whose query range lies inside that of a better one (range difference 3).</summary>
        public bool SubjectBestHit { get; init; }

        /// <summary><c>-use_sw_tback</c>: the traceback is the Smith-Waterman realignment of the composition-adjustment code.</summary>
        public bool SmithWatermanTraceback { get; init; }

        /// <summary>
        /// Not a <c>blastp</c> option: no word seeding. The preliminary alignment of every subject is its optimal Smith-Waterman alignment
        /// with the plain matrix, and every significant non-overlapping alignment (Waterman and Eggert) of the pair is reported by the
        /// Smith-Waterman traceback. Needs <see cref="SmithWatermanTraceback"/>; time grows with query length x database length.
        /// </summary>
        public bool Exhaustive { get; init; }

        /// <summary><c>-subject</c> mode: every subject is its own database (length, one sequence) for the statistics and the cut-off score.</summary>
        public bool PerSubjectStatistics { get; init; }

        /// <summary><c>-comp_based_stats &lt;n&gt;u</c>: the E-values of the composition-adjusted redo combine the p-value of the alignment with the composition p-value of the pair (needs composition statistics 1 - 3).</summary>
        public bool UnifiedPValues { get; init; }

        /// <summary>
        /// With <see cref="UnifiedPValues"/>: the length of the query whose context follows the searched query's in the run (null for the last query). <c>blast_kappa.c</c> reads the
        /// context at <c>context_index</c> after its loop over the frames, i.e. that of the NEXT query (<c>s_HitlistEvaluateAndPurge</c> / <c>s_AdjustEvaluesForComposition</c>); behind the last query it is
        /// a read past the end of the context array (valgrind: invalid read, 16 bytes after a block of size 32), so the E-values of the last query of a run depend on heap garbage (undefined behaviour,
        /// F505) and the search throws <see cref="NotSupportedException"/> as soon as that context would be read.
        /// </summary>
        public int? NextQueryLength { get; init; }
    }

    /// <summary>One HSP as <c>blastp</c> reports it; coordinates are 0-based and inclusive.</summary>
    /// <param name="SubjectIndex">Index of the subject in the database.</param>
    /// <param name="Score">Raw score (after composition-based statistics: the realigned score divided by the scale factor, rounded).</param>
    /// <param name="BitScore">Bit score of <paramref name="Score"/> (<c>(lambda * score - ln K) / ln 2</c> with the gapped parameters of the matrix).</param>
    /// <param name="EValue">Expect value (0 below <see cref="ReportedEValueFloor"/>).</param>
    /// <param name="QueryStart">First aligned query residue.</param>
    /// <param name="QueryEnd">Last aligned query residue.</param>
    /// <param name="SubjectStart">First aligned subject residue.</param>
    /// <param name="SubjectEnd">Last aligned subject residue.</param>
    /// <param name="Identities">Columns with identical residues (of the unmasked query).</param>
    /// <param name="Positives">Columns with a positive score.</param>
    /// <param name="Gaps">Gap columns.</param>
    /// <param name="Columns">Alignment length.</param>
    public sealed record Hit(int SubjectIndex, int Score, double BitScore, double EValue, int QueryStart, int QueryEnd,
        int SubjectStart, int SubjectEnd, int Identities, int Positives, int Gaps, int Columns)
    {
        /// <summary>The query row of the alignment (gaps '-', masked residues 'X'), as BLAST+ writes <c>Hsp_qseq</c>.</summary>
        public string AlignedQuery { get; init; } = string.Empty;

        /// <summary>The subject row of the alignment (gaps '-'), as BLAST+ writes <c>Hsp_hseq</c>.</summary>
        public string AlignedSubject { get; init; } = string.Empty;

        /// <summary>The edit script of the alignment (substitution / deletion / insertion runs): lets the caller count identities and positives on other residues (the sequences the object manager shows for a shared identifier). Not part of the equality.</summary>
        internal IReadOnlyList<(byte Op, int Count)>? Script { get; init; }

        /// <summary>Equality of the reported values (the edit script is not compared).</summary>
        public bool Equals(Hit? other) => other is not null && SubjectIndex == other.SubjectIndex && Score == other.Score && BitScore.Equals(other.BitScore)
            && EValue.Equals(other.EValue) && QueryStart == other.QueryStart && QueryEnd == other.QueryEnd && SubjectStart == other.SubjectStart
            && SubjectEnd == other.SubjectEnd && Identities == other.Identities && Positives == other.Positives && Gaps == other.Gaps
            && Columns == other.Columns && AlignedQuery == other.AlignedQuery && AlignedSubject == other.AlignedSubject;

        /// <inheritdoc />
        public override int GetHashCode() => HashCode.Combine(SubjectIndex, Score, QueryStart, QueryEnd, SubjectStart, SubjectEnd,
            HashCode.Combine(BitScore, EValue, Identities, Positives, Gaps, Columns), HashCode.Combine(AlignedQuery, AlignedSubject));
    }

    /// <summary>
    /// Searches <paramref name="query"/> against every sequence of <paramref name="database"/> (<c>blastp -db</c>).
    /// </summary>
    /// <returns>Subjects ordered by their best E-value (two values below 1e-180 are equal; then score, then the later database position first,
    /// as BLAST+ orders ties), the HSPs of one subject as the report orders them.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="query"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentException">If a combination of settings is one <c>blastp</c> refuses.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a setting is out of range.</exception>
    /// <exception cref="NotSupportedException">If the word size is outside 2 .. 7, or the search reaches behaviour of <c>blastp</c> that is undefined.</exception>
    public static IReadOnlyList<Hit> Search(string query, IReadOnlyList<string> database, Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        var subjects = new Database(database);
        return Run(query, subjects.Sequences, subjects.Length, options ?? new Options());
    }

    /// <summary>A protein database that can be searched by many queries (safe for concurrent searches).</summary>
    public sealed class Database
    {
        internal string[] Sequences { get; }

        /// <summary>Total number of residues (the database length of the E-values).</summary>
        public long Length { get; }

        /// <summary>Creates the database; sequences are read case-insensitively, empty ones are never hit.</summary>
        /// <exception cref="ArgumentNullException">If <paramref name="sequences"/> is null.</exception>
        public Database(IReadOnlyList<string> sequences)
        {
            ArgumentNullException.ThrowIfNull(sequences);
            Sequences = [.. sequences.Select(s => SequenceCase.ToUpperAscii(s ?? string.Empty))];
            Length = Sequences.Sum(s => (long)s.Length);
        }

        /// <inheritdoc cref="BlastProteinSearch.Search(string, IReadOnlyList{string}, Options?)"/>
        public IReadOnlyList<Hit> Search(string query, Options? options = null)
        {
            ArgumentNullException.ThrowIfNull(query);
            return Run(query, Sequences, Length, options ?? new Options());
        }
    }

    // the refusals of the program (argument ranges first, then the combinations)
    private static BlastScoringMatrix Validate(Options options)
    {
        if (!(options.MaxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxEValue, "The E-value threshold must be positive.");
        if (options.NeighborhoodThreshold is { } t && !(t > 0))
            throw new ArgumentOutOfRangeException(nameof(options), t, "The neighbourhood threshold must be positive (blastp: \"Non-zero threshold required\").");
        if (options.TwoHitWindow < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.TwoHitWindow, "The two-hit window must be 0 or more.");
        if (options.MaxTargetSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxTargetSequences, "At least one target is needed.");
        if (options.EffectiveDatabaseLength is <= 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.EffectiveDatabaseLength, "The database length must be positive.");
        if (options.SearchSpace < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.SearchSpace, "The search space must be 0 or more.");
        var matrix = BlastScoringMatrix.Get(options.Matrix);
        // an ungapped search ignores the gap costs (the program accepts any pair)
        if (!options.Ungapped && !BlastStatistics.HasProteinGapCosts(matrix.Name, options.GapOpen, options.GapExtend))
            throw new ArgumentException($"Gap costs {options.GapOpen}/{options.GapExtend} are not supported for {matrix.Name}.", nameof(options));
        if (options.Ungapped && options.CompositionBasedStatistics != BlastCompositionAdjustment.Mode.None)
            throw new ArgumentException("Composition-adjusted searches are not supported with an ungapped search (use -comp_based_stats 0).", nameof(options));
        if (options.WordSize is < 2 or > 7)
            throw new NotSupportedException("Only word sizes 2 .. 7 are supported.");
        if (options.CompressedAlphabet && options.WordSize < BlastCompressedWords.WordSize)
            throw new ArgumentException("The compressed alphabet needs word size 5, 6 or 7.", nameof(options));
        if (options.QueryCoverageHspPercent is < 0 or > 100)
            throw new ArgumentException("-qcov_hsp_perc must be between 0 and 100.", nameof(options));
        if (options.CullingLimit < 0)
            throw new ArgumentException("-culling_limit must be 0 or more.", nameof(options));
        if (options.BestHitOverhang is { } overhang && (overhang <= 0 || overhang >= 0.5))
            throw new ArgumentException("-best_hit_overhang must be above 0 and below 0.5.", nameof(options));
        if (options.BestHitScoreEdge is { } edge && (edge <= 0 || edge >= 0.5))
            throw new ArgumentException("-best_hit_score_edge must be above 0 and below 0.5.", nameof(options));
        if (options.CullingLimit > 0 && (options.BestHitOverhang is not null || options.BestHitScoreEdge is not null))
            throw new ArgumentException("-culling_limit excludes -best_hit_overhang and -best_hit_score_edge.", nameof(options));
        if (options.Exhaustive && (!options.SmithWatermanTraceback || options.Ungapped))
            throw new ArgumentException("An exhaustive search needs the Smith-Waterman traceback of a gapped search.", nameof(options));
        return matrix;
    }

    // the letters of the engine: ARNDCQEGHILKMFPSTWYVBZX* and U (scored as C), O (as X), J (leucine or isoleucine); the tblastn table of B10 uses the first 24 only
    private const string EngineLetters = "ARNDCQEGHILKMFPSTWYVBZX*UOJ";

    private const int EngineAlphabet = 27;

    private static int LetterCode(char c)
    {
        int i = EngineLetters.IndexOf(c);
        return i >= 0 && i < EngineAlphabet ? i : -1;
    }

    /// <summary>
    /// The lookup table of a word size up to 5 on the full alphabet (<c>BlastAaLookupTable</c>): the subject word codes (base 27 over the
    /// letters of <c>ARNDCQEGHILKMFPSTWYVBZX*UOJ</c>) mapped to the query offsets that seed them, built from the neighbouring words of the
    /// query words whose residues are not masked (soft masking hides a word from the table; the query itself stays unmasked). A query
    /// word is indexed under every subject word whose matrix score reaches <paramref name="threshold"/>, and under itself even when its
    /// self-score is below it (<c>blast_aalookup.c</c> <c>s_AddWordHitsCore</c>); query words with B, Z or X are seeded like any other.
    /// Shared with the translated protein-marker search (<c>tblastn</c>).
    /// </summary>
    /// <param name="query">The query (upper case).</param>
    /// <param name="threshold">Neighbourhood threshold (0 = exact words only).</param>
    /// <param name="wordSize">Word length (2 .. 5).</param>
    /// <param name="matrix">The matrix (null = BLOSUM62).</param>
    /// <param name="masked">Per query residue: true when the residue is masked for the lookup table (null = none).</param>
    public static Dictionary<int, List<int>> BuildWordIndex(string query, int threshold, int wordSize, BlastScoringMatrix? matrix, bool[]? masked)
    {
        ArgumentNullException.ThrowIfNull(query);
        var index = new Dictionary<int, List<int>>();
        foreach (var (word, offset) in NeighborWords(query, wordSize, threshold, matrix, masked))
        {
            if (!index.TryGetValue(word, out var list))
                index[word] = list = [];
            list.Add(offset);
        }
        return index;
    }

    private static IEnumerable<(int Word, int Offset)> NeighborWords(string query, int wordSize, int threshold, BlastScoringMatrix? matrix, bool[]? masked)
    {
        var scores = (matrix ?? BlastScoringMatrix.Get(null)).ExtendedScores;
        // row_max of s_AddWordHits: the largest score of a query letter against any subject letter
        var rowMax = new int[EngineAlphabet];
        var subjectScores = new int[EngineAlphabet, EngineAlphabet];
        for (int a = 0; a < EngineAlphabet; a++)
        {
            rowMax[a] = int.MinValue;
            for (int b = 0; b < EngineAlphabet; b++)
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
                codes[k] = LetterCode(query[i + k]);
                if (codes[k] < 0 || (masked is not null && masked[i + k])) { skip = true; break; }
                self += subjectScores[codes[k], codes[k]];
            }
            if (skip)
                continue;
            if (threshold <= 0 || self < threshold)
                yield return (Pack(codes), i);
            if (threshold <= 0)
                continue;
            int max = 0;
            for (int k = 0; k < wordSize; k++)
                max += rowMax[codes[k]];
            var found = new List<int>();
            Recurse(codes, subjectScores, rowMax, threshold, word, 0, max, found);
            foreach (int w in found)
                yield return (w, i);
        }
    }

    private static void Recurse(int[] query, int[,] scores, int[] rowMax, int threshold, int[] word, int pos, int score, List<int> found)
    {
        score -= rowMax[query[pos]];
        if (pos == query.Length - 1)
        {
            for (int c = 0; c < EngineAlphabet; c++)
            {
                if (score + scores[query[pos], c] >= threshold)
                {
                    word[pos] = c;
                    found.Add(Pack(word));
                }
            }
            return;
        }
        for (int c = 0; c < EngineAlphabet; c++)
        {
            if (score + scores[query[pos], c] >= threshold)
            {
                word[pos] = c;
                Recurse(query, scores, rowMax, threshold, word, pos + 1, score + scores[query[pos], c], found);
            }
        }
    }

    private static int Pack(int[] word)
    {
        int code = 0;
        foreach (int c in word)
            code = (code * EngineAlphabet) + c;
        return code;
    }

    /// <summary>Word hits of one subject (upper case) against a table of <see cref="BuildWordIndex"/>, in subject-scan order (subject offset ascending, then query offset ascending).</summary>
    public static IEnumerable<(int S, int Q)> WordHits(string subject, Dictionary<int, List<int>> index, int wordSize)
    {
        ArgumentNullException.ThrowIfNull(subject);
        ArgumentNullException.ThrowIfNull(index);
        return Scan(subject, index, wordSize);

        static IEnumerable<(int S, int Q)> Scan(string subject, Dictionary<int, List<int>> index, int wordSize)
        {
            for (int j = 0; j + wordSize <= subject.Length; j++)
            {
                int code = 0;
                bool valid = true;
                for (int k = 0; k < wordSize; k++)
                {
                    int c = LetterCode(subject[j + k]);
                    if (c < 0) { valid = false; break; }
                    code = (code * EngineAlphabet) + c;
                }
                if (!valid || !index.TryGetValue(code, out var positions))
                    continue;
                foreach (int i in positions)
                    yield return (j, i);
            }
        }
    }

    // the seed finder of a query: the full-alphabet table, or the compressed-alphabet one (BLAST_FillLookupTableOptions: always above word size 5)
    private static Func<string, IEnumerable<(int S, int Q)>> SeedFinder(string query, double? requestedThreshold, Options options, BlastScoringMatrix matrix, bool[]? masked)
    {
        int wordSize = options.WordSize;
        bool compressed = wordSize > BlastCompressedWords.WordSize || (options.CompressedAlphabet && wordSize == BlastCompressedWords.WordSize);
        double threshold = requestedThreshold
            ?? (compressed && wordSize == BlastCompressedWords.WordSize ? BlastCompressedWords.DefaultThreshold : matrix.SuggestedThreshold);
        if (!compressed)
        {
            // blast_aalookup.c keeps the threshold as an integer
            var index = BuildWordIndex(query, (int)threshold, wordSize, matrix, masked);
            return subject => WordHits(subject, index, wordSize);
        }
        var words = new BlastCompressedWords(wordSize, matrix);
        var lookup = words.BuildLookup(query, masked, threshold);
        return subject => words.WordHits(subject, lookup);
    }

    // the rows of an alignment from its edit script
    internal static (string Query, string Subject) AlignedRows(string query, string subject, BlastProteinExtension.Hsp h)
    {
        var queryRow = new System.Text.StringBuilder(h.Columns);
        var subjectRow = new System.Text.StringBuilder(h.Columns);
        int q = h.QStart, s = h.SStart;
        foreach (var (op, n) in h.Script!)
        {
            for (int k = 0; k < n; k++)
            {
                queryRow.Append(op == BlastProteinExtension.OpDel ? '-' : char.ToUpperInvariant(query[q++]));
                subjectRow.Append(op == BlastProteinExtension.OpIns ? '-' : char.ToUpperInvariant(subject[s++]));
            }
        }

        return (queryRow.ToString(), subjectRow.ToString());
    }

    // The search: the preliminary gapped stage per subject, the preliminary HSP writer (the collector, -culling_limit or -best_hit_*), the traceback
    // (or the composition-based redo / Smith-Waterman traceback), the post-traceback pipe of the same filters, the E-value order and
    // -max_hsps, -qcov_hsp_perc, -subject_besthit.
    private static List<Hit> Run(string query, string[] database, long totalLength, Options options)
    {
        var matrix = Validate(options);
        int window = options.TwoHitWindow ?? matrix.SuggestedWindow;
        var mode = options.CompositionBasedStatistics;
        if (query.Length < options.WordSize || totalLength == 0)
            return [];

        // query masks: lowercase residues (-lcase_masking) and SEG (-seg); soft masking hides them from the lookup table only, hard masking turns them into X
        string upper = SequenceCase.ToUpperAscii(query);
        var masked = new bool[upper.Length];
        bool anyMask = false;
        if (options.LowercaseMasking)
        {
            for (int i = 0; i < query.Length; i++)
                if (char.IsLower(query[i])) { masked[i] = true; anyMask = true; }
        }
        if (options.Seg is { Window: > 0 } seg) // blastp accepts a window of 0 or less and masks nothing
        {
            foreach (var (b, e) in BlastSeg.FindSegments(BlastCompositionAdjustment.Encode(upper), seg with { Compatibility = SegCompatibility.BlastPlus }))
                for (int i = b; i <= e; i++) { masked[i] = true; anyMask = true; }
        }
        // Hsp_qseq of the report shows every masked residue as X, hard or soft masking alike
        string shown = upper;
        if (anyMask)
        {
            var chars = upper.ToCharArray();
            for (int i = 0; i < chars.Length; i++)
                if (masked[i]) chars[i] = 'X';
            shown = new string(chars);
        }
        // pyrrolysine O is replaced by X in the query for the alignment scores ("One or more O characters replaced by X"); the identities and positives are counted on the original letters
        string q = (options.SoftMasking ? upper : shown).Replace('O', 'X');
        // the lookup table never indexes a word that touches a masked residue, in hard masking too (the lookup segments are the complement of the mask)
        bool[]? lookupMask = anyMask ? masked : null;
        var rows = new Rows(upper, shown, database);

        int m = q.Length;
        if (options.Ungapped)
            return SearchUngapped(q, rows, options, matrix, window, lookupMask, totalLength);
        string matrixName = matrix.Name;
        var stats = BlastStatistics.GetProteinGappedParameters(matrixName, options.GapOpen, options.GapExtend);
        var spouge = BlastStatistics.GetProteinSpougeParameters(matrixName, options.GapOpen, options.GapExtend);
        // BlastHitSavingParametersUpdate: comp_based_stats 2 / 3 stretch the E-value of the cut-off score and of the preliminary reap by 5.
        double stretch = mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
        long searchSpace = options.SearchSpace;
        // a -subject search: the cut-off subject length is the shortest subject (s_MultiSeqGetMinLength, at least BLAST_SEQSRC_MINLENGTH)
        long minSubjectLength = Math.Max(database.Length == 0 ? 0 : database.Min(x => x.Length), BlastProteinExtension.BlastSeqSrcMinLength);
        var ungappedBlock = BlastUngappedKarlin.Compute(q, matrix);
        // The parameters of a subject: a database search uses one set (cut-off subject length BLAST_SEQSRC_MINLENGTH = 10, database length), a -subject search (BLAST_OneSubjectUpdateParameters)
        // one set per subject, the subject as its own database (length of the subject, one sequence).
        SubjectParameters ParametersFor(int subjectLength)
        {
            long dbLength = options.EffectiveDatabaseLength ?? Math.Max(totalLength, 1);
            long cutoffSubject = options.PerSubjectStatistics ? minSubjectLength : BlastProteinExtension.BlastSeqSrcMinLength;
            var ps = BlastProteinExtension.ComputeParameters(m, 0, dbLength, options.MaxEValue, false, ungappedBlock, stretch, cutoffSubject, options.GapOpen, options.GapExtend, matrix,
                options.XDropUngap, options.XDropGap, options.XDropGapFinal, options.WordSize, searchSpace);
            // blastp with E-value <= 10: approximate score-only gapped extension while the best ungapped HSP is below 0.68 of the cut-off
            ps = ps with { RestrictedAlign = options.MaxEValue <= BlastProteinExtension.RestrictedAlignmentWorstEValue };
            return new SubjectParameters(ps, dbLength);
        }
        SubjectParameters? shared = options.PerSubjectStatistics ? null : ParametersFor(0);
        // -searchsp: E-value = searchsp * e^(-lambda * S + ln K) of the gapped block (BLAST_KarlinStoE_simple), no finite-size correction
        double EValueOf(double score, int subjectLength, double lambda, long dbLength) => searchSpace > 0
            ? searchSpace * Math.Exp((-lambda * score) + Math.Log(stats.K))
            : BlastStatistics.SpougeEValue(score, spouge, m, subjectLength, dbLength);
        var seeds = options.Exhaustive ? null : SeedFinder(q, options.NeighborhoodThreshold, options, matrix, lookupMask);
        var exhaustive = options.Exhaustive ? new ExhaustiveStage(q, matrix, options.GapOpen, options.GapExtend) : null;
        double prelimE = options.MaxEValue * (searchSpace > 0 ? 1.0 : stretch);

        // ---- stage 1: the preliminary gapped stage of every subject (blast_engine.c), in database order
        var prelims = new List<PrelimList>();
        for (int k = 0; k < database.Length; k++)
        {
            var subject = database[k];
            if (subject.Length < (seeds is null ? 1 : options.WordSize))
                continue;
            var sp = shared ?? ParametersFor(subject.Length);
            const int frame = 1;
            var found = seeds is null
                ? exhaustive!.Preliminary(subject, frame)
                : BlastProteinExtension.PreliminaryFrame(q, subject, frame, seeds(subject), window, sp.Ps, options.GapOpen, options.GapExtend);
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
                prelims.Add(new PrelimList(k, subject, sp, list));
        }

        // ---- stage 1b: the preliminary HSP writer
        prelims = ApplyPrelimWriter(prelims, options, m, mode != BlastCompositionAdjustment.Mode.None);

        // ---- stage 2: the traceback (or the composition-based redo) of every subject that is left
        var results = new List<(int Order, double BestE, List<Hit> Hits)>();
        // -use_sw_tback: Blast_RedoAlignmentCore keeps the redone subjects in a heap (BlastCompo_Heap) that also decides whether a Smith-Waterman search of a subject is worth it
        // (the unified p-values of -comp_based_stats <n>u use it as well: it keeps the subjects by their composition-adjusted E-value, the Smith-Waterman pre-check compares the unadjusted E-value of the new alignment with it)
        var heap = options.SmithWatermanTraceback || options.UnifiedPValues ? new CompoHeap(options.MaxTargetSequences, InclusionEValue) : null;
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
                    long swSearchSpace = searchSpace > 0 ? searchSpace : EffectiveSearchSpace(stats, m, sp.DbLength, database.Length);
                    sw = new BlastCompositionRedo.SmithWatermanSettings(stats.K, swSearchSpace, options.MaxEValue, (e, score) => heap.WouldInsert(e, score, pl.Order), AllAlignments: options.Exhaustive);
                }

                var redone = Redo(q, pl.Subject, prelim, stats, spouge, sp.DbLength, database.Length, options, sp.Ps, matrix, searchSpace, rows.Upper, sw);
                if (redone.Hits.Count > 0)
                    heap.Insert(redone.BestEValue, redone.BestScore, pl.Order, redone.Hits.Select(x => rows.ToHit(pl.Order, x.Hsp, x.EValue, stats)).ToList());
                continue;
            }

            if (mode != BlastCompositionAdjustment.Mode.None)
            {
                foreach (var (h, e) in Redo(q, pl.Subject, prelim, stats, spouge, sp.DbLength, database.Length, options, sp.Ps, matrix, searchSpace, rows.Upper, null).Hits)
                    hits.Add(rows.ToHit(pl.Order, h, e, stats));
            }
            else
            {
                foreach (var h in BlastProteinExtension.Traceback(q, prelim, sp.Ps, options.GapOpen, options.GapExtend, rows.Upper))
                {
                    double e = EValueOf(h.Score, pl.Subject.Length, stats.Lambda, sp.DbLength);
                    if (e <= options.MaxEValue)
                        hits.Add(rows.ToHit(pl.Order, h, e, stats));
                }
            }
            if (hits.Count > 0)
                results.Add((pl.Order, hits.Min(x => x.EValue), hits));
        }

        if (heap is not null)
        {
            foreach (var r in heap.Records)
                results.Add((r.SubjectIndex, r.Payload.Min(x => x.EValue), r.Payload));
        }

        return Conclude(results, options, m);
    }

    // CSetupFactory::CreateHspWriter: best hit (without overhang), culling (limit + 3 above one), or the collector (the best prelim_hitlist_size subjects)
    private static List<PrelimList> ApplyPrelimWriter(List<PrelimList> prelims, Options options, int queryLength, bool compositionBased)
    {
        int prelimHitlistSize = PrelimHitlistSize(options.MaxTargetSequences, compositionBased);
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
    private static List<Hit> Conclude(List<(int Order, double BestE, List<Hit> Hits)> results, Options options, int queryLength)
    {
        int hitlistSize = options.MaxTargetSequences;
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

    private sealed record PrelimList(int Order, string Subject, SubjectParameters Parameters, List<PrelimHsp> Hsps);

    /// <summary><c>GetPrelimHitlistSize</c> (blast_hits.c): 1050 subjects for a composition-based search with the default list, else twice the list (10 at least, list + 50 at most).</summary>
    internal static int PrelimHitlistSize(int hitlistSize, bool compositionBased)
    {
        // saturated: a caller may ask for every subject (int.MaxValue)
        long size = Math.Min(Math.Max(2L * hitlistSize, 10), hitlistSize + 50L);
        if (compositionBased)
            size = hitlistSize <= 500 ? 1050 : (2L * hitlistSize) + 50;
        return (int)Math.Min(size, int.MaxValue);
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
        new(h, order, h.QueryStart, h.QueryEnd + 1, h.Score, h.SubjectStart, h.EValue);

    private static List<(int Order, double BestE, List<Hit> Hits)> RegroupResults(List<(int Order, double BestE, List<Hit> Hits)> before, List<BlastHspFilters.Item<Hit>> survivors)
    {
        var bySubject = new Dictionary<int, List<Hit>>();
        foreach (var s in survivors)
        {
            if (!bySubject.TryGetValue(s.SubjectId, out var list))
                bySubject[s.SubjectId] = list = [];
            list.Add(s.Payload);
        }
        var result = new List<(int Order, double BestE, List<Hit> Hits)>();
        foreach (var f in before)
        {
            if (!bySubject.TryGetValue(f.Order, out var list))
                continue;
            BlastProteinExtension.StableSort(list, CompareReportedScore);
            result.Add((f.Order, list.Min(x => x.EValue), list));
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
    private static List<Hit> FinishResults(List<(int Order, double BestE, List<Hit> Hits)> subjects, Options options, int queryLength, bool displayByEValue)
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
                var keep = BlastHspFilters.SubjectBestHit(hits.Select(h => (h.QueryStart, h.QueryEnd + 1)).ToList());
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
            pct = 100.0 * (h.QueryEnd + 1 - h.QueryStart) / queryLength;
            if (pct < 99)
                pct += 0.5;
        }
        return pct;
    }

    /// <summary>
    /// <c>s_EvalueCompareHSPLists</c>: subjects by best E-value (two values below 1e-180 are equal), then by the score of the first HSP (higher first),
    /// then by the ordinal id of the subject, <b>higher first</b> (<c>BLAST_CMP(h2-&gt;oid, h1-&gt;oid)</c>). The ungapped E-value does not depend on the subject length, so ties are common there.
    /// </summary>
    private static List<(int Order, double BestE, List<Hit> Hits)> SortSubjects(List<(int Order, double BestE, List<Hit> Hits)> found)
    {
        var list = new List<(int Order, double BestE, List<Hit> Hits)>(found);
        list.Sort((a, b) => CompareLists(a.BestE, a.Hits[0].Score, a.Order, b.BestE, b.Hits[0].Score, b.Order));
        return list;
    }

    // blastp -ungapped: the ungapped extents of the two-hit scan are the HSPs; their E-values come from the sum statistics of the even-gap
    // linking (BLAST_LinkHsps / s_BlastEvenGapLinkHSPs, do_sum_stats is on for ungapped searches) with the query-specific ungapped Karlin block.
    private static List<Hit> SearchUngapped(string q, Rows rows, Options options,
        BlastScoringMatrix matrix, int window, bool[]? lookupMask, long totalLength)
    {
        int m = q.Length;
        var u = BlastUngappedKarlin.Compute(q, matrix);
        var standard = BlastStatistics.GetProteinUngappedParameters(matrix.Name);
        var kbp = new BlastStatistics.Parameters(0, 0, int.MaxValue, int.MaxValue, u.Lambda, u.K, u.H, standard.Alpha, standard.Beta, false);
        var database = rows.Database;
        long dbLength = options.EffectiveDatabaseLength ?? totalLength;
        // BLAST_CalcEffLengths with the ungapped block: the length adjustment of the database and the effective search space (or -searchsp)
        int adjustment = BlastStatistics.ComputeLengthAdjustment(kbp, m, Math.Max(dbLength, 1), Math.Max(database.Length, 1));
        long effSearchSpace = options.SearchSpace > 0
            ? options.SearchSpace
            : Math.Max(dbLength - ((long)database.Length * adjustment), 1) * (m - adjustment);
        // BlastHitSavingParametersUpdate (BLAST_Cutoffs on the ungapped block) and BlastInitialWordParametersUpdate (gap trigger)
        double ln2 = Math.Log(2);
        int cutoffMax = options.MaxEValue > 0
            ? Math.Max((int)Math.Ceiling(Math.Log(u.K * effSearchSpace / Math.Max(options.MaxEValue, 1.0e-297)) / u.Lambda), 1)
            : 1;
        int gapTrigger = (int)((BlastProteinExtension.GapTriggerBits * ln2 + u.LogK) / u.Lambda);
        int cutoff = Math.Min(gapTrigger, cutoffMax);
        int xInit = (int)Math.Ceiling(options.XDropUngap * ln2 / u.Lambda);
        var ps = new BlastProteinExtension.Parameters(xInit, cutoff, 0, 0, cutoff, matrix.ExtendedScores, options.WordSize);
        var seeds = SeedFinder(q, options.NeighborhoodThreshold, options, matrix, lookupMask);
        byte[] counted = BlastProteinExtension.Codes(rows.Upper);
        var prelims = new List<PrelimList>();
        for (int k = 0; k < database.Length; k++)
        {
            var subject = database[k];
            if (subject.Length < options.WordSize)
                continue;
            var hsps = BlastProteinExtension.UngappedHsps(q, subject, 1, seeds(subject), window, ps);
            // Blast_HSPListGetEvalues (no sum statistics: the C++ API creates the hit-saving options of a gapped search, whose do_sum_stats is off,
            // and -ungapped does not turn it on): E = effective search space * e^(-lambda * S + ln K)
            var list = new List<PrelimHsp>();
            foreach (var h in hsps)
            {
                double e = effSearchSpace * Math.Exp((-u.Lambda * h.Score) + u.LogK);
                if (e <= options.MaxEValue)
                    list.Add(new PrelimHsp(h, e));
            }

            if (list.Count > 0)
                prelims.Add(new PrelimList(k, subject, new SubjectParameters(ps, dbLength), list));
        }

        var found = new List<(int Order, double BestE, List<Hit> Hits)>();
        foreach (var pl in ApplyPrelimWriter(prelims, options, m, false))
        {
            var hits = new List<Hit>();
            foreach (var (h, e) in pl.Hsps)
            {
                BlastProteinExtension.Tally(h, counted, matrix.ExtendedScores);
                hits.Add(rows.ToHit(pl.Order, h, e, kbp));
            }

            found.Add((pl.Order, hits.Min(x => x.EValue), hits));
        }

        return Conclude(found, options, m);
    }


    // what a reported HSP needs besides the alignment: the query as the report shows it and the subjects
    private sealed record Rows(string Upper, string Shown, string[] Database)
    {
        public Hit ToHit(int index, BlastProteinExtension.Hsp h, double e, BlastStatistics.Parameters stats)
        {
            var (alignedQuery, alignedSubject) = AlignedRows(Shown, Database[index], h);
            int gaps = 0;
            foreach (var (op, n) in h.Script!)
            {
                if (op != BlastProteinExtension.OpSub)
                    gaps += n;
            }

            return new Hit(index, h.Score, BlastStatistics.BitScore(h.Score, stats), e < ReportedEValueFloor ? 0.0 : e,
                h.QStart, h.QEnd - 1, h.SStart, h.SEnd - 1, h.Identities, h.Positives, gaps, h.Columns)
            {
                Script = h.Script,
                AlignedQuery = alignedQuery,
                AlignedSubject = alignedSubject,
            };
        }
    }

    // Options.Exhaustive: the optimal plain-matrix Smith-Waterman alignment of the pair stands for the preliminary HSP
    private sealed class ExhaustiveStage(string query, BlastScoringMatrix matrix, int gapOpen, int gapExtend)
    {
        private readonly byte[] _query = [.. BlastCompositionAdjustment.Encode(query).Select(c => c == BlastCompositionAdjustment.Selenocysteine ? (byte)BlastCompositionAdjustment.CChar : c)];
        private readonly int[,] _matrix = BlastCompositionAdjustment.StdAaMatrix(matrix);

        public List<BlastProteinExtension.Hsp> Preliminary(string subject, int frame)
        {
            byte[] data = BlastCompositionAdjustment.Encode(subject);
            var none = new BlastSmithWaterman.ForbiddenRanges(_query.Length);
            var (score, sEnd, qEnd) = BlastSmithWaterman.ScoreOnly(data, _query, _matrix, gapOpen, gapExtend, none);
            if (score <= 0)
                return [];
            var (_, sStart, qStart) = BlastSmithWaterman.FindStart(data, _query, _matrix, gapOpen, gapExtend, sEnd, qEnd, score, none);
            return [new BlastProteinExtension.Hsp
            {
                Score = score, QStart = qStart, QEnd = qEnd + 1, SStart = sStart, SEnd = sEnd + 1, Frame = frame, Subject = BlastProteinExtension.Codes(subject),
            }];
        }
    }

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
            TranslatedSubject: false, Matrix: matrix, FinalXDropBits: options.XDropGapFinal, ExtensionFinalXDrop: ps.FinalXDrop, UnifiedPValues: options.UnifiedPValues)
        {
            SegCompatibility = SegCompatibility.BlastPlus, // blast_kappa.c filters the subject with blast_seg.c
        };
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

        if (eValues.Min() > options.MaxEValue)
            return new RedoResult(result, double.MaxValue, 0);
        byte[] q = BlastProteinExtension.Codes(unmaskedQuery);
        double bestE = double.MaxValue;
        int bestScore = 0;
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > options.MaxEValue)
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
        public sealed record Record(double BestEValue, int BestScore, int SubjectIndex, List<Hit> Payload);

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
            return Worse(Root(), new Record(evalue, score, subjectIndex, []));
        }

        // BlastCompo_HeapInsert: the record joins unless it is the worse one when the list is full (it then replaces the worst)
        public void Insert(double evalue, int score, int subjectIndex, List<Hit> payload)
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
