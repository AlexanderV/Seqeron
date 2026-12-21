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
        double BitScore, double EValue, int Identities, int Positives, int Columns);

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
    public readonly record struct Options(BlastCompositionAdjustment.Mode CompositionBasedStatistics = BlastCompositionAdjustment.Mode.Conditional,
        double EValue = 10.0, int GapOpen = 11, int GapExtend = 1, int? Threshold = null, int? Window = null, int WordSize = BlastProteinSearch.WordSize, string Matrix = BlastScoringMatrix.DefaultName,
        double XDropUngap = BlastProteinExtension.UngappedXDropBits, double XDropGap = BlastProteinExtension.GappedXDropBits, double XDropGapFinal = BlastProteinExtension.FinalXDropBits,
        bool Ungapped = false, long DatabaseSize = 0, long SearchSpace = 0, SegOptions? Seg = null, bool SoftMasking = false, bool LowercaseMasking = false,
        int MaxTargetSeqs = 500, int MaxHsps = 0);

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
    /// <c>blastp -db</c> of one query against the subjects (the database length is the sum of their lengths, or <c>-dbsize</c>): every HSP with its
    /// score, bit score and E-value under the requested options, subjects ordered by their best E-value as
    /// the report orders them and the HSPs of a subject by <see cref="BlastProteinExtension.CompareByScore"/>.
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
        long dbLength = 0;
        foreach (var s in database)
            dbLength += s.Sequence.Length;
        if (options.DatabaseSize > 0)
            dbLength = options.DatabaseSize;
        dbLength = Math.Max(dbLength, 1);
        // BlastHitSavingParametersUpdate: comp_based_stats 2 / 3 stretch the E-value of the cut-off score and of the preliminary reap by 5.
        double stretch = mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
        var ps = BlastProteinExtension.ComputeParameters(m, 0, dbLength, options.EValue, false, BlastUngappedKarlin.Compute(q, matrix), stretch,
            BlastProteinExtension.BlastSeqSrcMinLength, options.GapOpen, options.GapExtend, matrix, options.XDropUngap, options.XDropGap, options.XDropGapFinal, options.WordSize, options.SearchSpace);
        // blastp with E-value <= 10: approximate score-only gapped extension while the best ungapped HSP is below 0.68 of the cut-off
        ps = ps with { RestrictedAlign = options.EValue <= BlastProteinExtension.RestrictedAlignmentWorstEValue };
        // -searchsp: E-value = searchsp · e^(−λS + ln K) of the gapped block (BLAST_KarlinStoE_simple), no finite-size correction
        long searchSpace = options.SearchSpace;
        double EValueOf(double score, int subjectLength, double lambda) => searchSpace > 0
            ? searchSpace * Math.Exp((-lambda * score) + Math.Log(stats.K))
            : BlastStatistics.SpougeEValue(score, spouge, m, subjectLength, dbLength);
        var seeds = SeedFinder(q.ToUpperInvariant(), threshold, options.WordSize, matrix, lookupMask);
        var found = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        for (int k = 0; k < database.Count; k++)
        {
            var (id, subject) = database[k];
            if (subject.Length < options.WordSize)
                continue;
            const int frame = 1;
            var prelim = BlastProteinExtension.PreliminaryFrame(q, subject, frame, seeds(subject.ToUpperInvariant()), window, ps, options.GapOpen, options.GapExtend);
            if (prelim.Count == 0)
                continue;
            // s_Blast_HSPListReapByPrelimEvalue
            double prelimE = options.EValue * (searchSpace > 0 ? 1.0 : stretch);
            prelim = [.. prelim.Where(h => EValueOf(h.Score, subject.Length, stats.Lambda) <= prelimE)];
            if (prelim.Count == 0)
                continue;
            var hits = new List<Hit>();
            if (mode != BlastCompositionAdjustment.Mode.None)
            {
                foreach (var (h, e) in Redo(q, subject, prelim, stats, spouge, dbLength, options, ps, matrix, searchSpace, upper))
                    hits.Add(ToHit(id, h, e, stats));
            }
            else
            {
                foreach (var h in BlastProteinExtension.Traceback(q, prelim, ps, options.GapOpen, options.GapExtend, upper))
                {
                    double e = EValueOf(h.Score, subject.Length, stats.Lambda);
                    if (e <= options.EValue)
                        hits.Add(ToHit(id, h, e, stats));
                }
            }
            if (options.MaxHsps > 0 && hits.Count > options.MaxHsps)
                hits = hits.GetRange(0, options.MaxHsps);
            if (hits.Count > 0)
                found.Add((k, id, hits.Min(x => x.EValue), hits));
        }
        var result = new List<Hit>();
        foreach (var f in SortSubjects(found).Take(Math.Max(options.MaxTargetSeqs, 1)))
            result.AddRange(f.Hits);
        return result;
    }

    /// <summary>
    /// <c>s_EvalueCompareHSPLists</c>: subjects by best E-value (two values below 1e-180 are equal), then by the score of the first HSP (higher first),
    /// then by the ordinal id of the subject, <b>higher first</b> (<c>BLAST_CMP(h2-&gt;oid, h1-&gt;oid)</c>). The ungapped E-value does not depend on the subject length, so ties are common there.
    /// </summary>
    private static List<(int Order, string Id, double BestE, List<Hit> Hits)> SortSubjects(List<(int Order, string Id, double BestE, List<Hit> Hits)> found)
    {
        var list = new List<(int Order, string Id, double BestE, List<Hit> Hits)>(found);
        list.Sort((a, b) =>
        {
            const double epsilon = 1.0e-180;
            if (!(a.BestE < epsilon && b.BestE < epsilon))
            {
                if (a.BestE < b.BestE) return -1;
                if (a.BestE > b.BestE) return 1;
            }
            int sa = a.Hits[0].Score, sb = b.Hits[0].Score;
            if (sa != sb) return sa > sb ? -1 : 1;
            return b.Order.CompareTo(a.Order);
        });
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
        var found = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        for (int k = 0; k < database.Count; k++)
        {
            var (id, subject) = database[k];
            if (subject.Length < options.WordSize)
                continue;
            var hsps = BlastProteinExtension.UngappedHsps(q, subject, 1, seeds(subject.ToUpperInvariant()), window, ps);
            if (hsps.Count == 0)
                continue;
            // Blast_HSPListGetEvalues (no sum statistics: the C++ API creates the hit-saving options of a gapped search, whose do_sum_stats is off,
            // and -ungapped does not turn it on): E = effective search space * e^(-lambda * S + ln K)
            var eValues = new double[hsps.Count];
            for (int i = 0; i < hsps.Count; i++)
                eValues[i] = effSearchSpace * Math.Exp((-u.Lambda * hsps[i].Score) + u.LogK);
            var hits = new List<Hit>();
            for (int i = 0; i < hsps.Count; i++)
            {
                if (eValues[i] > options.EValue)
                    continue;
                BlastProteinExtension.Tally(hsps[i], counted, matrix.ExtendedScores);
                hits.Add(ToHit(id, hsps[i], eValues[i], kbp));
            }
            if (options.MaxHsps > 0 && hits.Count > options.MaxHsps)
                hits = hits.GetRange(0, options.MaxHsps);
            if (hits.Count > 0)
                found.Add((k, id, hits.Min(x => x.EValue), hits));
        }
        var result = new List<Hit>();
        foreach (var f in SortSubjects(found).Take(Math.Max(options.MaxTargetSeqs, 1)))
            result.AddRange(f.Hits);
        return result;
    }

    /// <summary>
    /// The XML report of blastp prints an E-value below 1e-180 as 0 (measured: 3.4e-180 is printed, 4.5e-261 and 3.6e-311 are printed as 0; 1e-180 is the epsilon of
    /// <c>s_EvalueComp</c> of <c>blast_hits.c</c> below which two E-values are equal).
    /// </summary>
    public const double ReportedEValueFloor = 1.0e-180;

    private static Hit ToHit(string id, BlastProteinExtension.Hsp h, double e, BlastStatistics.Parameters stats) =>
        new(id, h.QStart + 1, h.QEnd, h.SStart + 1, h.SEnd, h.Score, BlastStatistics.BitScore(h.Score, stats), e < ReportedEValueFloor ? 0.0 : e, h.Identities, h.Positives, h.Columns);

    // Blast_RedoAlignmentCore for one subject (blast_kappa.c): realign every preliminary HSP with the composition-adjusted scaled matrix,
    // remove contained HSPs, give E-values from the scaled scores, keep those at or below the E-value cut-off and normalise the scores.
    private static List<(BlastProteinExtension.Hsp Hsp, double EValue)> Redo(string query, string subject, List<BlastProteinExtension.Hsp> prelim,
        BlastStatistics.Parameters stats, BlastStatistics.SpougeParameters spouge, long dbLength, Options options, BlastProteinExtension.Parameters ps,
        BlastScoringMatrix matrix, long searchSpace, string unmaskedQuery)
    {
        var result = new List<(BlastProteinExtension.Hsp, double)>();
        int m = query.Length;
        int scale = BlastCompositionRedo.ScalingFactor;
        var proteins = new Dictionary<int, string> { [prelim[0].Frame] = subject };
        var settings = new BlastCompositionRedo.Settings(options.CompositionBasedStatistics, stats.Lambda, ps.GappedCutoff, false, options.GapOpen, options.GapExtend,
            TranslatedSubject: false, Matrix: matrix, FinalXDropBits: options.XDropGapFinal, ExtensionFinalXDrop: ps.FinalXDrop);
        var aligned = BlastCompositionRedo.RedoOneMatch(query, prelim, proteins, settings);
        if (aligned.Count == 0)
            return result;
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
        if (eValues.Min() > options.EValue)
            return result;
        byte[] q = BlastProteinExtension.Codes(unmaskedQuery);
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > options.EValue)
                continue;
            var h = aligned[i].Hsp;
            double x = aligned[i].ScaledScore / (double)scale;
            h.Score = (int)(x + (x >= 0 ? 0.5 : -0.5));
            BlastProteinExtension.Tally(h, q, ps.ScoreMatrix);
            result.Add((h, eValues[i]));
        }
        return result;
    }
}
