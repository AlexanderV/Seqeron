namespace Seqeron.Genomics.Alignment;

/// <summary>
/// A BLAST+ <c>blastp</c> database search (BLOSUM62, gap existence 11, extension 1, word size 3, or word sizes 5 to 7 as
/// <c>blastp-fast</c>): neighbourhood-word lookup (<c>blast_aalookup.c</c>), two-hit ungapped and gapped X-drop extension (<see cref="BlastProteinExtension"/>), composition-based
/// statistics (<see cref="BlastCompositionRedo.RedoOneProteinMatch"/>), optional SEG filtering of the query
/// (<see cref="BlastSeg"/>) and Spouge E-values over the whole database (<see cref="BlastStatistics.SpougeEValue"/>).
/// All HSPs of every subject are returned.
/// As <c>blastp</c>, a search with <c>-evalue</c> at most 10 runs the preliminary gapped stage in its restricted form
/// (<c>restricted_align</c>), so the HSPs reported for a small <see cref="Options.MaxEValue"/> are not always those of a
/// larger one filtered by E-value.
/// </summary>
/// <remarks>
/// The defaults are those of the <c>blastp</c> command line: <c>-evalue 10 -threshold 11 -window_size 40 -comp_based_stats 2
/// -seg no -max_target_seqs 500</c>. Residues outside the BLOSUM62 alphabet of <see cref="ProteinAligner"/> (J, O, U and other
/// symbols) are read as X; queries longer than 10002 residues are not split into overlapping chunks as <c>blastp</c> does.
/// </remarks>
public static class BlastProteinSearch
{

    /// <summary>Settings of a search; the defaults are the <c>blastp</c> defaults.</summary>
    public sealed record Options
    {
        /// <summary><c>-comp_based_stats</c> (default 2, conditional compositional score matrix adjustment).</summary>
        public BlastCompositionAdjustment.Mode CompositionBasedStatistics { get; init; } = BlastCompositionAdjustment.Mode.Conditional;

        /// <summary><c>-seg yes</c>: the low-complexity segments of the query (SEG 12 2.2 2.5) are replaced by X and
        /// not seeded (default no).</summary>
        public bool SegFilterQuery { get; init; }

        /// <summary><c>-soft_masking true</c>: the segments found by <see cref="SegFilterQuery"/> are only left out of the word
        /// lookup table; the statistics, extensions and alignments use the unmasked query (default false: hard masking, as
        /// <c>blastp</c>). Without <see cref="SegFilterQuery"/> it has no effect.</summary>
        public bool SoftMasking { get; init; }

        /// <summary><c>-use_sw_tback</c>: the final alignments of a subject selected by the word-seeded preliminary search are
        /// Smith-Waterman alignments (<see cref="BlastCompositionRedo.ProteinQuery"/>): one if the subject has one preliminary
        /// HSP, else successive non-overlapping ones (default no).</summary>
        public bool SmithWatermanTraceback { get; init; }

        /// <summary><c>-evalue</c>: largest reported E-value (default 10).</summary>
        public double MaxEValue { get; init; } = 10.0;

        /// <summary><c>-threshold</c>: neighbourhood word score T (default 11).</summary>
        public int NeighborhoodThreshold { get; init; } = 11;

        /// <summary><c>-window_size</c>: two-hit window A (default 40).</summary>
        public int TwoHitWindow { get; init; } = 40;

        /// <summary><c>-max_target_seqs</c>: largest number of subjects reported (default 500).</summary>
        public int MaxTargetSequences { get; init; } = 500;

        /// <summary><c>-word_size</c>: 3 (default), 5, 6 or 7 (long words, see <see cref="WordRules"/>; their threshold is
        /// <see cref="CompressedThreshold"/>).</summary>
        public int WordSize { get; init; } = BlastProteinExtension.WordSize;

        private readonly double? _compressedThreshold;

        /// <summary><c>-threshold</c> of word sizes 5 to 7. Unset, it is what BLAST+ takes under <see cref="WordRules"/>:
        /// 19.3 / 21 / 20.25 (<see cref="BlastLongWordRules.Current"/>) or 11 (<see cref="BlastLongWordRules.BlastPlus212"/>).</summary>
        public double CompressedThreshold
        {
            get => _compressedThreshold ?? BlastCompressedWords.DefaultThreshold(WordSize, WordRules, programDefault: 11);
            init => _compressedThreshold = value;
        }

        /// <summary>The BLAST+ release whose word sizes 5 to 7 are followed (default: 2.16.0 and later).</summary>
        public BlastLongWordRules WordRules { get; init; } = BlastLongWordRules.Current;

        /// <summary><c>-dbsize</c>: database length used by the cut-offs and E-values; null = the length of the database.</summary>
        public long? EffectiveDatabaseLength { get; init; }
    }

    /// <summary>One high-scoring segment pair; coordinates are 0-based and inclusive.</summary>
    /// <param name="SubjectIndex">Index of the subject in the database.</param>
    /// <param name="Score">Raw score (after composition adjustment: the rescaled score rounded).</param>
    /// <param name="BitScore">Bit score.</param>
    /// <param name="EValue">Expect value over the whole database.</param>
    /// <param name="QueryStart">First aligned query residue.</param>
    /// <param name="QueryEnd">Last aligned query residue.</param>
    /// <param name="SubjectStart">First aligned subject residue.</param>
    /// <param name="SubjectEnd">Last aligned subject residue.</param>
    /// <param name="Identities">Columns with identical residues (of the unfiltered query).</param>
    /// <param name="Positives">Columns with a positive BLOSUM62 score.</param>
    /// <param name="Gaps">Gap columns.</param>
    /// <param name="Columns">Alignment length.</param>
    public sealed record Hit(int SubjectIndex, int Score, double BitScore, double EValue, int QueryStart, int QueryEnd,
        int SubjectStart, int SubjectEnd, int Identities, int Positives, int Gaps, int Columns)
    {
        /// <summary>The query row of the alignment (gaps '-'), as BLAST+ writes <c>Hsp_qseq</c>.</summary>
        public string AlignedQuery { get; init; } = string.Empty;

        /// <summary>The subject row of the alignment (gaps '-'), as BLAST+ writes <c>Hsp_hseq</c>.</summary>
        public string AlignedSubject { get; init; } = string.Empty;
    }

    /// <summary>
    /// Searches <paramref name="query"/> against every sequence of <paramref name="database"/>.
    /// </summary>
    /// <returns>Subjects ordered by their best E-value (then score, then later database position first, as BLAST+ orders ties), the HSPs of one subject by
    /// score.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="query"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a setting is out of range.</exception>
    public static IReadOnlyList<Hit> Search(string query, IReadOnlyList<string> database, Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        return new Database(database).Search(query, options);
    }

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

    /// <summary>A protein database that can be searched by many queries.</summary>
    public sealed class Database
    {
        private readonly string[] _sequences;

        /// <summary>Total number of residues (the database length of the E-values).</summary>
        public long Length { get; }

        /// <summary>Creates the database; sequences are read case-insensitively, empty ones are never hit.</summary>
        /// <exception cref="ArgumentNullException">If <paramref name="sequences"/> is null.</exception>
        public Database(IReadOnlyList<string> sequences)
        {
            ArgumentNullException.ThrowIfNull(sequences);
            _sequences = [.. sequences.Select(s => SequenceCase.ToUpperAscii(s ?? string.Empty))];
            Length = _sequences.Sum(s => (long)s.Length);
        }

        /// <inheritdoc cref="BlastProteinSearch.Search(string, IReadOnlyList{string}, Options?)"/>
        public IReadOnlyList<Hit> Search(string query, Options? options = null)
        {
            ArgumentNullException.ThrowIfNull(query);
            options ??= new Options();
            Validate(options);
            query = SequenceCase.ToUpperAscii(query);
            int wordLength = options.WordSize;
            if (query.Length < wordLength || Length == 0)
                return [];
            long databaseLength = options.EffectiveDatabaseLength ?? Length;

            var segments = options.SegFilterQuery
                ? BlastSeg.FindSegments(BlastCompositionAdjustment.Encode(query),
                    new SegOptions { Compatibility = SegCompatibility.BlastPlus })
                : [];
            char[] residues = query.ToCharArray();
            if (!options.SoftMasking)
                foreach (var (begin, end) in segments)
                    Array.Fill(residues, 'X', begin, end - begin + 1);
            // blast_setup.c BLAST_MainSetUp: with mask_at_hash the query keeps its residues and only the lookup segments shrink
            string masked = segments.Count == 0 ? query : new string(residues);
            var excluded = new bool[query.Length];
            foreach (var (begin, end) in segments)
                Array.Fill(excluded, true, begin, end - begin + 1);

            var mode = options.CompositionBasedStatistics;
            // BlastHitSavingParametersUpdate: comp_based_stats 2/3 stretch the preliminary E-value by 5
            double stretch = mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
            var parameters = BlastProteinExtension.ComputeParametersForSubjectLength(query.Length, BlastProteinExtension.BlastSeqSrcMinLength,
                databaseLength, options.MaxEValue, sumStatistics: false, BlastUngappedKarlin.Compute(masked, onlyStandardResidues: false), stretch);
            var index = wordLength == BlastProteinExtension.WordSize ? BuildLookup(masked, excluded, options.NeighborhoodThreshold) : null;
            var longWords = index is null ? BlastCompressedWords.For(wordLength, options.WordRules) : null;
            var compressed = longWords?.BuildLookup(masked, excluded, options.CompressedThreshold);
            var gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);
            var spouge = BlastStatistics.GetBlosum62SpougeParameters(ProteinAligner.DefaultGapOpen, ProteinAligner.DefaultGapExtend);
            byte[] queryCodes = BlastProteinExtension.Codes(query);

            var smithWaterman = options.SmithWatermanTraceback ? new BlastCompositionRedo.ProteinQuery(masked, mode) : null;

            var subjects = new List<(double EValue, int Score, int Index, List<Hit> Hits)>();
            for (int s = 0; s < _sequences.Length; s++)
            {
                string subject = _sequences[s];
                if (subject.Length < wordLength)
                    continue;

                var wordHits = longWords is not null ? longWords.WordHits(subject, compressed!) : WordHits(subject, index!);
                var preliminary = BlastProteinExtension.PreliminaryFrame(masked, subject, 0, wordHits,
                    options.TwoHitWindow, parameters, wordLength,
                    restrictedAlignment: options.MaxEValue <= BlastProteinExtension.RestrictedAlignmentWorstEValue);
                preliminary.RemoveAll(h => BlastStatistics.SpougeEValue(h.Score, spouge, query.Length, subject.Length, databaseLength)
                    > options.MaxEValue * stretch);
                if (preliminary.Count == 0)
                    continue;

                var hits = new List<Hit>();
                if (smithWaterman is not null)
                {
                    var best = preliminary.Order(Comparer<BlastProteinExtension.Hsp>.Create(BlastProteinExtension.CompareByScore)).First();
                    var seed = new BlastCompositionRedo.ProteinAlignmentResult(best.Score, best.QStart, best.QEnd - 1,
                        best.SStart, best.SEnd - 1, 0, 0);
                    // Blast_RedoOneMatchSmithWaterman: the Karlin-Altschul E-value over the effective search space
                    foreach (var (a, operations) in smithWaterman.Traceback(subject, seed,
                        score => BlastStatistics.EValue(score, gapped, query.Length, databaseLength, _sequences.Length) < options.MaxEValue,
                        preliminary.Count > 1))
                    {
                        double eValue = BlastStatistics.SpougeEValue(a.Score, spouge, query.Length, subject.Length, databaseLength);
                        if (eValue > options.MaxEValue)
                            continue;
                        var h = new BlastProteinExtension.Hsp
                        {
                            QStart = a.QueryStart,
                            QEnd = a.QueryEnd + 1,
                            SStart = a.SubjectStart,
                            SEnd = a.SubjectEnd + 1,
                            Subject = BlastProteinExtension.Codes(subject),
                            Script = RunLengths(operations),
                        };
                        Add(h, a.ReportedScore, eValue);
                    }
                }
                else if (mode == BlastCompositionAdjustment.Mode.None)
                {
                    foreach (var h in BlastProteinExtension.Traceback(masked, preliminary, parameters))
                    {
                        double eValue = BlastStatistics.SpougeEValue(h.Score, spouge, query.Length, subject.Length, databaseLength);
                        if (eValue <= options.MaxEValue)
                            Add(h, h.Score, eValue);
                    }
                }
                else
                {
                    var byScore = preliminary.Order(Comparer<BlastProteinExtension.Hsp>.Create(BlastProteinExtension.CompareByScore)).ToList();
                    var aligned = BlastCompositionRedo.RedoOneProteinMatch(masked, subject, byScore,
                        new BlastCompositionRedo.Settings(mode, gapped.Lambda, parameters.GappedCutoff, SumStatistics: false));
                    aligned = [.. aligned.Order(Comparer<BlastCompositionRedo.Aligned>.Create((x, y) =>
                    {
                        int c = y.ScaledScore.CompareTo(x.ScaledScore);
                        return c != 0 ? c : BlastProteinExtension.CompareByScore(x.Hsp, y.Hsp);
                    }))];
                    BlastCompositionRedo.ReapContained(aligned);
                    foreach (var a in aligned)
                    {
                        double score = a.ScaledScore / (double)BlastCompositionRedo.ScalingFactor;
                        double eValue = BlastStatistics.SpougeEValue(score, spouge, query.Length, subject.Length, databaseLength);
                        if (eValue <= options.MaxEValue)
                            Add(a.Hsp, (int)Math.Round(score, MidpointRounding.AwayFromZero), eValue);
                    }
                }

                if (hits.Count > 0)
                    subjects.Add((hits.Min(h => h.EValue), hits.Max(h => h.Score), s, hits));

                void Add(BlastProteinExtension.Hsp h, int rawScore, double eValue)
                {
                    BlastProteinExtension.Tally(h, queryCodes);
                    var (alignedQuery, alignedSubject) = AlignedRows(query, subject, h);
                    hits.Add(new Hit(s, rawScore, BlastStatistics.BitScore(rawScore, gapped), eValue,
                        h.QStart, h.QEnd - 1, h.SStart, h.SEnd - 1, CountIdentities(alignedQuery, alignedSubject), h.Positives,
                        h.Script!.Where(o => o.Op != BlastProteinExtension.OpSub).Sum(o => o.Count), h.Columns)
                    {
                        AlignedQuery = alignedQuery,
                        AlignedSubject = alignedSubject,
                    });
                }
            }

            // s_EvalueComp: E-values below 1e-180 compare as equal
            subjects.Sort((x, y) =>
            {
                int c = x.EValue < 1e-180 && y.EValue < 1e-180 ? 0 : x.EValue.CompareTo(y.EValue);
                if (c != 0) return c;
                c = y.Score.CompareTo(x.Score);
                return c != 0 ? c : y.Index.CompareTo(x.Index); // s_EvalueCompareHSPLists: larger oid first
            });
            return [.. subjects.Take(options.MaxTargetSequences).SelectMany(s => s.Hits)];
        }

        // blastp compares the letters (U-U and X-X are identical, J against O is not). Tally counts on the scoring
        // codes, where J, O, U and X are one symbol.
        private static int CountIdentities(string alignedQuery, string alignedSubject)
        {
            int identities = 0;
            for (int i = 0; i < alignedQuery.Length; i++)
            {
                if (alignedQuery[i] == alignedSubject[i])
                    identities++;
            }

            return identities;
        }

        private static List<(byte Op, int Count)> RunLengths(List<byte> operations)
        {
            var script = new List<(byte Op, int Count)>();
            foreach (byte op in operations)
            {
                if (script.Count > 0 && script[^1].Op == op)
                    script[^1] = (op, script[^1].Count + 1);
                else
                    script.Add((op, 1));
            }

            return script;
        }

        private static void Validate(Options options)
        {
            if (!(options.MaxEValue > 0))
                throw new ArgumentOutOfRangeException(nameof(options), options.MaxEValue, "The E-value threshold must be positive.");
            if (options.NeighborhoodThreshold < 1)
                throw new ArgumentOutOfRangeException(nameof(options), options.NeighborhoodThreshold, "The threshold must be positive.");
            if (options.WordSize != BlastProteinExtension.WordSize && !BlastCompressedWords.Supports(options.WordSize))
                throw new ArgumentOutOfRangeException(nameof(options), options.WordSize, "The word size must be 3, 5, 6 or 7.");
            if (!(options.CompressedThreshold > 0))
                throw new ArgumentOutOfRangeException(nameof(options), options.CompressedThreshold, "The threshold must be positive.");
            if (options.EffectiveDatabaseLength is <= 0)
                throw new ArgumentOutOfRangeException(nameof(options), options.EffectiveDatabaseLength, "The database length must be positive.");
            if (options.TwoHitWindow < options.WordSize)
                throw new ArgumentOutOfRangeException(nameof(options), options.TwoHitWindow, "The two-hit window must hold a word.");
            if (options.MaxTargetSequences < 1)
                throw new ArgumentOutOfRangeException(nameof(options), options.MaxTargetSequences, "At least one target is needed.");
        }

        // blast_aalookup.c: every subject word that scores at least T against a query word points to the query offset; a query
        // word whose self-score is below T is also indexed for its exact matches. Words overlapping a filtered segment are not
        // indexed (BLAST_ComplementMaskLocations).
        internal static List<int>?[] BuildLookup(string query, bool[] excluded, int threshold)
        {
            int letters = ProteinAligner.Labels.Length;
            var index = new List<int>?[letters * letters * letters];
            byte[] q = BlastProteinExtension.Codes(query);
            var matrix = new int[letters, letters];
            var rowMax = new int[letters];
            for (int i = 0; i < letters; i++)
            {
                rowMax[i] = int.MinValue;
                for (int j = 0; j < letters; j++)
                {
                    matrix[i, j] = BlastProteinExtension.Matrix[i, j];
                    rowMax[i] = Math.Max(rowMax[i], matrix[i, j]);
                }
            }

            const int WordLength = BlastProteinExtension.WordSize;
            var neighbours = new Dictionary<int, List<int>>();
            for (int i = 0; i + WordLength <= q.Length; i++)
            {
                if (excluded[i] || excluded[i + 1] || excluded[i + 2])
                    continue;
                int a = q[i], b = q[i + 1], c = q[i + 2];
                int key = (a * letters + b) * letters + c;
                if (!neighbours.TryGetValue(key, out var words))
                {
                    neighbours[key] = words = [];
                    if (matrix[a, a] + matrix[b, b] + matrix[c, c] < threshold)
                        words.Add(key);
                    for (int x = 0; x < letters; x++)
                    {
                        if (matrix[a, x] + rowMax[b] + rowMax[c] < threshold) continue;
                        for (int y = 0; y < letters; y++)
                        {
                            int score = matrix[a, x] + matrix[b, y];
                            if (score + rowMax[c] < threshold) continue;
                            for (int z = 0; z < letters; z++)
                                if (score + matrix[c, z] >= threshold)
                                    words.Add((x * letters + y) * letters + z);
                        }
                    }
                }
                foreach (int word in words)
                    (index[word] ??= []).Add(i);
            }
            return index;
        }

        // Word hits in subject-scan order (subject offset ascending, then query offset ascending).
        private static IEnumerable<(int S, int Q)> WordHits(string subject, List<int>?[] index)
        {
            const int WordLength = BlastProteinExtension.WordSize;
            int letters = ProteinAligner.Labels.Length;
            byte[] s = BlastProteinExtension.Codes(subject);
            for (int j = 0; j + WordLength <= s.Length; j++)
            {
                var positions = index[(s[j] * letters + s[j + 1]) * letters + s[j + 2]];
                if (positions is null)
                    continue;
                foreach (int i in positions)
                    yield return (j, i);
            }
        }
    }
}
