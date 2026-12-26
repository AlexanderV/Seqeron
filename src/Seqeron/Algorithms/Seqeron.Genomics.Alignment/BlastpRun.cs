using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The command line of <c>blastp</c> (NCBI BLAST+ 2.12.0) as the options the engine does not take directly: <c>-task</c> (the presets <c>blastp</c>, <c>blastp-short</c>,
/// <c>blastp-fast</c>), <c>-query_loc</c>, <c>-parse_deflines</c> and every option of <see cref="BlastProteinSearch.Options"/>, with the program's defaults and refusals.
/// A null member is "not given on the command line".
/// </summary>
public sealed record BlastpArguments
{
    /// <summary><c>-task</c>: blastp (default), blastp-short or blastp-fast.</summary>
    public string? Task { get; init; }

    /// <summary><c>-matrix</c>; when given without gap costs the gap costs of the matrix are used (<see cref="BlastScoringMatrix.DefaultGapCosts"/>).</summary>
    public string? Matrix { get; init; }

    /// <summary><c>-gapopen</c>.</summary>
    public int? GapOpen { get; init; }

    /// <summary><c>-gapextend</c>.</summary>
    public int? GapExtend { get; init; }

    /// <summary><c>-comp_based_stats</c> (0 - 3; default 2; the program reads the first digit only, any other first digit means 0).</summary>
    public int? CompBasedStats { get; init; }

    /// <summary>
    /// <c>-comp_based_stats</c> as the text of the command line (it overrides <see cref="CompBasedStats"/>): the program reads the first character (<c>0 F f</c> none, <c>1</c>, <c>D d 2 T t</c> conditional,
    /// <c>3</c>; any other first character means none) and the second character: <c>u</c> or <c>U</c> switches the unified p-values on when composition statistics are on (<see cref="UnifiedPValues"/>).
    /// </summary>
    public string? CompBasedStatsText { get; init; }

    /// <summary><c>-comp_based_stats &lt;n&gt;u</c>: unified p-values (the second character of the option text; no effect when the first character selects no composition statistics).</summary>
    public bool UnifiedPValues { get; init; }

    /// <summary>The mode and the unified p-value switch of the text of <c>-comp_based_stats</c> (blastp: <c>s_SetCompositionBasedStats</c>).</summary>
    public static (int Mode, bool UnifiedPValues) ParseCompBasedStats(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        if (text.StartsWith('-'))
            throw new ArgumentException("-comp_based_stats: a value starting with '-' is read as an option.");
        int mode = text.Length == 0 ? 0 : text[0] switch
        {
            '1' => 1,
            'D' or 'd' or '2' or 'T' or 't' => 2,
            '3' => 3,
            _ => 0,
        };
        return (mode, mode != 0 && text.Length > 1 && (text[1] is 'u' or 'U'));
    }

    /// <summary><c>-evalue</c> (default 10).</summary>
    public double? EValue { get; init; }

    /// <summary><c>-word_size</c>.</summary>
    public int? WordSize { get; init; }

    /// <summary><c>-threshold</c>.</summary>
    public int? Threshold { get; init; }

    /// <summary><c>-window_size</c>.</summary>
    public int? WindowSize { get; init; }

    /// <summary><c>-xdrop_ungap</c> in bits.</summary>
    public double? XDropUngap { get; init; }

    /// <summary><c>-xdrop_gap</c> in bits.</summary>
    public double? XDropGap { get; init; }

    /// <summary><c>-xdrop_gap_final</c> in bits.</summary>
    public double? XDropGapFinal { get; init; }

    /// <summary><c>-ungapped</c>.</summary>
    public bool Ungapped { get; init; }

    /// <summary><c>-dbsize</c>.</summary>
    public long DbSize { get; init; }

    /// <summary><c>-searchsp</c>.</summary>
    public long SearchSpace { get; init; }

    /// <summary><c>-seg</c> (null = no).</summary>
    public SegOptions? Seg { get; init; }

    /// <summary><c>-soft_masking</c>.</summary>
    public bool SoftMasking { get; init; }

    /// <summary><c>-lcase_masking</c>.</summary>
    public bool LowercaseMasking { get; init; }

    /// <summary><c>-max_target_seqs</c> (default 500).</summary>
    public int? MaxTargetSeqs { get; init; }

    /// <summary><c>-max_hsps</c> (0 = unlimited).</summary>
    public int? MaxHsps { get; init; }

    /// <summary><c>-qcov_hsp_perc</c> (0 - 100).</summary>
    public double? QueryCoverageHspPercent { get; init; }

    /// <summary><c>-culling_limit</c>.</summary>
    public int? CullingLimit { get; init; }

    /// <summary><c>-best_hit_overhang</c>.</summary>
    public double? BestHitOverhang { get; init; }

    /// <summary><c>-best_hit_score_edge</c>.</summary>
    public double? BestHitScoreEdge { get; init; }

    /// <summary><c>-subject_besthit</c>.</summary>
    public bool SubjectBestHit { get; init; }

    /// <summary><c>-use_sw_tback</c>.</summary>
    public bool UseSwTback { get; init; }

    /// <summary><c>-query_loc start-stop</c> (1-based, inclusive; applied to every query).</summary>
    public string? QueryLoc { get; init; }

    /// <summary><c>-parse_deflines</c>.</summary>
    public bool ParseDeflines { get; init; }

    /// <summary>The names of the tasks <c>-task</c> accepts.</summary>
    public static IReadOnlyList<string> Tasks { get; } = ["blastp", "blastp-fast", "blastp-short"];

    private static readonly Regex Location = new(@"^(\d+)-(\d+)$", RegexOptions.CultureInvariant | RegexOptions.NonBacktracking);

    /// <summary>
    /// The options of the engine under the task preset and the arguments, refusing what the program refuses
    /// (<c>blastp-short</c>: PAM30, gap costs 9 / 1, word size 2, no filters; <c>blastp-fast</c>: word size 6, threshold 21 and the compressed alphabet of the lookup table).
    /// </summary>
    /// <exception cref="ArgumentException">An argument the program refuses.</exception>
    public BlastProteinSearch.Options ToOptions()
    {
        string task = Task ?? "blastp";
        if (!Tasks.Contains(task))
            throw new ArgumentException($"Unknown task '{task}'; supported: {string.Join(", ", Tasks)}.");
        bool isShort = task == "blastp-short";
        bool isFast = task == "blastp-fast";
        var matrix = BlastScoringMatrix.Get(Matrix ?? (isShort ? "PAM30" : BlastScoringMatrix.DefaultName));
        (int open, int extend) = matrix.DefaultGapCosts;
        if (Matrix is null && isShort)
            (open, extend) = (9, 1);
        if (EValue is <= 0 || (EValue is { } ev && double.IsNaN(ev)))
            throw new ArgumentException("-evalue must be greater than zero (blastp: \"expect value or cutoff score must be greater than zero\").");
        // the program reads the first character of the -comp_based_stats text only (0 F f: none, 1: Hybrid, D d 2 T t: matrix adjustment, 3: forced full) and treats any other
        // first character as "none" (so 4 and 5 are accepted and run without an adjustment); a negative number is not a value but an unknown option
        int comp;
        bool unified = UnifiedPValues;
        if (CompBasedStatsText is not null)
        {
            (comp, bool textUnified) = ParseCompBasedStats(CompBasedStatsText);
            unified |= textUnified;
        }
        else
        {
            comp = CompBasedStats ?? 2;
            if (comp < 0)
                throw new ArgumentException("-comp_based_stats must not be negative.");
            comp = comp.ToString(CultureInfo.InvariantCulture)[0] is var first and >= '1' and <= '3' ? first - '0' : 0;
        }

        unified &= comp != 0;
        if (Threshold is < 0)
            throw new ArgumentException("-threshold must be 0 or more.");
        if (Threshold == 0)
            throw new ArgumentException("-threshold: non-zero threshold required (blastp: \"Non-zero threshold required\").");
        if (WindowSize is < 0)
            throw new ArgumentException("-window_size must be 0 or more.");
        int? threshold = Threshold ?? (isFast ? 21 : null);
        int wordSize = BlastProteinSearch.WordSize;
        if (isShort)
            wordSize = 2;
        else if (isFast)
            wordSize = 6;
        wordSize = WordSize ?? wordSize;
        double qcov = QueryCoverageHspPercent ?? 0;
        if (qcov is < 0 or > 100)
            throw new ArgumentException("-qcov_hsp_perc must be between 0 and 100.");
        if ((CullingLimit ?? 0) < 0)
            throw new ArgumentException("-culling_limit must not be negative.");
        if (CullingLimit is not null && (BestHitOverhang is not null || BestHitScoreEdge is not null))
            throw new ArgumentException("-culling_limit excludes -best_hit_overhang and -best_hit_score_edge.");
        if (MaxTargetSeqs is < 1)
            throw new ArgumentException("-max_target_seqs must be 1 or more.");
        if (MaxHsps is < 1)
            throw new ArgumentException("-max_hsps must be 1 or more.");
        if (UseSwTback && Ungapped)
            throw new NotSupportedException("-use_sw_tback with -ungapped: blastp 2.12.0 ends with a segmentation fault (no result).");
        double? overhang = BestHitOverhang;
        double? edge = BestHitScoreEdge;
        if (overhang is not null || edge is not null)
        {
            overhang ??= BlastHspFilters.BestHitOverhangDefault;
            edge ??= BlastHspFilters.BestHitScoreEdgeDefault;
        }

        return new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = (BlastCompositionAdjustment.Mode)comp,
            MaxEValue = EValue ?? 10.0,
            GapOpen = GapOpen ?? open,
            GapExtend = GapExtend ?? extend,
            NeighborhoodThreshold = threshold,
            TwoHitWindow = WindowSize,
            WordSize = wordSize,
            Matrix = matrix.Name,
            XDropUngap = XDropUngap ?? BlastProteinExtension.UngappedXDropBits,
            XDropGap = XDropGap ?? BlastProteinExtension.GappedXDropBits,
            XDropGapFinal = XDropGapFinal ?? BlastProteinExtension.FinalXDropBits,
            Ungapped = Ungapped,
            EffectiveDatabaseLength = DbSize == 0 ? null : DbSize, // -dbsize 0 is the real length
            SearchSpace = SearchSpace,
            Seg = Seg,
            SoftMasking = SoftMasking,
            LowercaseMasking = LowercaseMasking,
            MaxTargetSequences = MaxTargetSeqs ?? 500,
            MaxHsps = MaxHsps ?? 0,
            QueryCoverageHspPercent = qcov,
            CullingLimit = CullingLimit ?? 0,
            BestHitOverhang = overhang,
            BestHitScoreEdge = edge,
            SubjectBestHit = SubjectBestHit,
            SmithWatermanTraceback = UseSwTback,
            UnifiedPValues = unified,
        };
    }

    /// <summary>
    /// Parses <c>-query_loc start-stop</c>: the 1-based inclusive range, the stop clamped to the query length. A start beyond the query is not an error here:
    /// the program drops such a query from a multi-query run (start above length + 1) or reports an empty iteration (start = length + 1), see <see cref="BlastpRun.Run"/>.
    /// </summary>
    /// <exception cref="ArgumentException">The range the program refuses (format, start not above 0, stop not above start).</exception>
    public static (int Start, int Stop) ParseQueryLoc(string text, int queryLength)
    {
        var match = Location.Match(text);
        if (!match.Success)
            throw new ArgumentException($"-query_loc '{text}': Format: start-stop.");
        if (!long.TryParse(match.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out long start) || !long.TryParse(match.Groups[2].Value, NumberStyles.None, CultureInfo.InvariantCulture, out long stop))
            throw new ArgumentException($"-query_loc '{text}': the range is too large.");
        if (start <= 0 || stop <= 0)
            throw new ArgumentException($"-query_loc '{text}': the range elements must be above 0.");
        if (start > stop)
            throw new ArgumentException($"-query_loc '{text}': the start is larger than the stop.");
        if (start == stop)
            throw new ArgumentException($"-query_loc '{text}': the range cannot be empty.");
        return ((int)start, (int)Math.Min(stop, queryLength));
    }
}

/// <summary>One reported HSP with the identifiers of its subject.</summary>
/// <param name="HitId"><c>Hit_id</c>.</param>
/// <param name="HitDef"><c>Hit_def</c>.</param>
/// <param name="HitAccession"><c>Hit_accession</c>.</param>
/// <param name="Hsp">The HSP (0-based inclusive coordinates; the query ones relative to the whole query, also under <c>-query_loc</c>).</param>
/// <param name="HitLength"><c>Hit_len</c>: the length of the sequence the report shows for the subject.</param>
public sealed record BlastpRow(string HitId, string HitDef, string HitAccession, BlastProteinSearch.Hit Hsp, int HitLength = 0);

/// <summary>The result of one query: <c>Iteration_query-ID</c>, <c>Iteration_query-def</c>, <c>Iteration_query-len</c> and the HSPs.</summary>
/// <param name="QueryId"><c>Iteration_query-ID</c>.</param>
/// <param name="QueryDef"><c>Iteration_query-def</c>.</param>
/// <param name="QueryLength"><c>Iteration_query-len</c> (the length of the searched range under <c>-query_loc</c>).</param>
/// <param name="Rows">The HSPs in report order.</param>
/// <param name="Message"><c>Iteration_message</c> of a query the program could not read (a query that shares its identifier with a shorter earlier query): <paramref name="Rows"/> is empty; null for a normal iteration.</param>
/// <param name="Undefined">True when the program's result for this query is undefined (it reads memory behind its query-context array, see <see cref="BlastProteinSearch.Options.NextQueryLength"/>): <paramref name="Rows"/> is empty and means nothing.</param>
public sealed record BlastpIteration(string QueryId, string QueryDef, int QueryLength, IReadOnlyList<BlastpRow> Rows, bool Undefined = false, string? Message = null);

/// <summary>
/// <c>blastp</c> of FASTA queries against a database (<c>-db</c>: one database of all subjects) or a FASTA file (<c>-subject</c>: every subject is its own database)
/// with the full command line (<see cref="BlastpArguments"/>). Every query is searched independently, as the program does.
/// </summary>
public static class BlastpRun
{
    /// <summary>Runs the queries; refuses (<see cref="NotSupportedException"/>) a run in which the program's result is undefined for a query (see <see cref="RunDefined"/>).</summary>
    /// <param name="queries">Query deflines (without the leading '&gt;') and sequences.</param>
    /// <param name="subjects">Subject deflines and sequences.</param>
    /// <param name="subjectMode"><c>-subject</c> (true) or <c>-db</c> (false, a database made without <c>-parse_seqids</c>).</param>
    /// <param name="arguments">The command line.</param>
    public static List<BlastpIteration> Run(IReadOnlyList<(string Defline, string Sequence)> queries, IReadOnlyList<(string Defline, string Sequence)> subjects, bool subjectMode, BlastpArguments arguments)
    {
        var result = RunDefined(queries, subjects, subjectMode, arguments);
        if (result.Any(i => i.Undefined))
            throw new NotSupportedException("undefined behaviour: blastp 2.12.0 -comp_based_stats <n>u reads the query context after the last query of the run (out of the array, valgrind: invalid read), so the E-values of the last query depend on heap garbage; use RunDefined to get the other queries.");
        return result;
    }

    // the XML writer of the program fails (message on stderr, a truncated report) at a title with a character above 255: the whole run is refused
    private static void RequirePrintable(BlastDefline.Parsed id)
    {
        if (id.UnprintableTitle)
            throw new ArgumentException($"The title of '{id.FastaId}' holds a character reference above 255: the XML writer of the program fails at it.");
    }

    private static string PatentTitle(BlastDefline.ObjectId patent) => $"Sequence {patent.Number.ToString(CultureInfo.InvariantCulture)} from Patent {patent.Text} {patent.Name}";

    private static string DropNonNucleotideLetters(string sequence) => new(sequence.Where(c => "ABCDGHKMNRSTUVWYabcdghkmnrstuvwy".Contains(c, StringComparison.Ordinal)).ToArray());

    /// <summary>
    /// Runs the queries and marks (<see cref="BlastpIteration.Undefined"/>) a query whose result the program does not define: with unified p-values (<c>-comp_based_stats &lt;n&gt;u</c>) <c>blast_kappa.c</c>
    /// adjusts the E-values of query k with the context of query k + 1, which for the last query of the run is memory behind the context array. The other queries are answered as the program answers them.
    /// </summary>
    public static List<BlastpIteration> RunDefined(IReadOnlyList<(string Defline, string Sequence)> queries, IReadOnlyList<(string Defline, string Sequence)> subjects, bool subjectMode, BlastpArguments arguments)
    {
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(subjects);
        ArgumentNullException.ThrowIfNull(arguments);
        var options = arguments.ToOptions() with { PerSubjectStatistics = subjectMode };
        // identifiers first: a defline the program cannot read refuses the whole run
        var subjectIds = new List<BlastDefline.Parsed>();
        int generatedSubjects = 0;
        for (int k = 0; k < subjects.Count; k++)
        {
            var (defline, _) = subjects[k];
            if (!subjectMode)
                subjectIds.Add(new BlastDefline.Parsed($"gnl|BL_ORD_ID|{k}", $"gnl|BL_ORD_ID|{k}", k.ToString(CultureInfo.InvariantCulture), BlastDefline.DatabaseTitle(defline)) { Registered = [BlastDefline.GeneralId("BL_ORD_ID", k)], Asked = BlastDefline.GeneralId("BL_ORD_ID", k) });
            else if (arguments.ParseDeflines)
            {
                var parsed = BlastDefline.Parse(defline, generatedSubjects + 1, true);
                generatedSubjects += parsed.Generated ? 1 : 0;
                subjectIds.Add(parsed);
            }
            else
                subjectIds.Add(BlastDefline.UnparsedSubject(defline, k + 1));
        }

        var queryIds = new List<BlastDefline.Parsed>();
        int generatedQueries = 0;
        for (int k = 0; k < queries.Count; k++)
        {
            if (!arguments.ParseDeflines)
            {
                queryIds.Add(BlastDefline.Unparsed(queries[k].Defline, $"Query_{k + 1}"));
                continue;
            }

            var parsed = BlastDefline.Parse(queries[k].Defline, generatedQueries + 1, false);
            generatedQueries += parsed.Generated ? 1 : 0;
            queryIds.Add(parsed);
        }

        // a query whose defline holds an identifier twice is left out of the run by the program; with no query left it refuses
        if (queryIds.Any(i => i.Duplicate))
        {
            queries = queries.Where((_, k) => !queryIds[k].Duplicate).ToList();
            queryIds.RemoveAll(i => i.Duplicate);
            if (queries.Count == 0)
                throw new ArgumentException("Empty CBlastQueryVector");
        }

        if (queryIds[0].Unresolved)
            throw new ArgumentException($"Cannot resolve {queryIds[0].FastaId}: unknown");
        if (!subjectMode && queryIds.Any(i => i.Unresolved))
            throw new ArgumentException("DB contains no accession info.");

        // a nucleotide identifier makes the sequence a nucleotide one (CFastaReader::xSetSeqMol): the letters that are no nucleotide code are dropped and the rest is searched as protein (not in a makeblastdb database)
        int nq = queries.Count;
        var all = queryIds.Concat(subjectIds).ToList();
        var own = queries.Select((q, k) => queryIds[k].Molecule == BlastMolecule.Nucleotide ? DropNonNucleotideLetters(q.Sequence) : q.Sequence)
            .Concat(subjects.Select((s, k) => subjectMode && subjectIds[k].Molecule == BlastMolecule.Nucleotide ? DropNonNucleotideLetters(s.Sequence) : s.Sequence)).ToList();

        // a patent title generated from the identifier ("Sequence N from Patent C P") is written from the identifier the object manager holds for the handle: where a subject registers the same patent identifier in another case, its spelling
        for (int k = 0; k < nq; k++)
        {
            var own_patent = all[k].Registered.LastOrDefault(r => r.Kind == BlastDefline.ObjectKind.Patent);
            if (own_patent.Kind != BlastDefline.ObjectKind.Patent || all[k].Title != PatentTitle(own_patent))
                continue;
            for (int j = nq; j < all.Count; j++)
            {
                foreach (var held in all[j].Registered)
                {
                    if (held.Kind == BlastDefline.ObjectKind.Patent && held.Number == own_patent.Number && string.Equals(held.Text, own_patent.Text, StringComparison.OrdinalIgnoreCase)
                        && string.Equals(held.Name, own_patent.Name, StringComparison.OrdinalIgnoreCase) && (held.Text != own_patent.Text || held.Name != own_patent.Name))
                        all[k] = all[k] with { Title = PatentTitle(held) };
                }
            }
        }

        // the object manager resolves a sequence by its identifier: a sequence whose identifier another sequence of the run holds is read from that sequence. The residues of the search come from the first sequence with the very same
        // handle in the search scope (queries among the queries; subjects among the subjects under -subject), the sequence that the report names (title, identifier, length, the residues of the identity count) is the first
        // sequence of the display scope (queries, then subjects) with a matching identifier
        var display = new int[all.Count];
        var searchSource = new int[all.Count];
        var registrations = new BlastDefline.Registrations(subjectIds.Concat(queryIds));
        // the scope resolves the identifier of a subject when the report reaches it: it reads the first subject of that identifier that the report has named before (a subject named earlier stays the name of the later ones)
        var resolvedSubjects = new bool[all.Count];
        var namedSubjects = new List<int>();
        void Name(int index)
        {
            if (index < nq || display[index] != index || resolvedSubjects[index])
                return;
            resolvedSubjects[index] = true;
            // the very same handle: the first subject that holds it; another identifier of the same accession and version: the subject that was named first
            display[index] = BlastDefline.ResolveHolder(all, index, nq, all.Count);
            if (display[index] != index)
            {
                // the holder of the handle is read as it was itself resolved
                int holder = display[index];
                Name(holder);
                display[index] = display[holder];
            }

            if (display[index] == index)
                display[index] = BlastDefline.ResolveIndex(all, index, nq, all.Count, BlastDefline.Relation.Ordered, namedSubjects.Contains);
            if (display[index] == index)
                namedSubjects.Add(index);
        }

        for (int i = 0; i < all.Count; i++)
        {
            // a query is looked up among the queries (CSeq_id::Match); a subject first among the queries (every text identifier type is searched), then among the earlier subjects (CSeq_id::CompareOrdered)
            if (i < nq)
                display[i] = BlastDefline.ResolveIndex(all, i, 0, i, BlastDefline.Relation.Iteration);
            else
            {
                // a subject among the queries: the query that holds the very same handle (the first one), else - the handles being matched in the order of their memory addresses, which no input determines - the last query a text identifier
                // of the subject matches; the subjects among themselves are resolved while the report is written (below)
                display[i] = BlastDefline.ResolveIndex(all, i, 0, nq, BlastDefline.Relation.Search);
                if (display[i] == i)
                    display[i] = BlastDefline.ResolveMatching(all, i, nq, searchSource);

            }

            // the search scope of a query holds the queries, that of a subject the subjects (a database has no identifiers the object manager reads)
            searchSource[i] = i;
            if (i < nq)
                searchSource[i] = BlastDefline.ResolveIndex(all, i, 0, i, BlastDefline.Relation.Search);
            else if (subjectMode)
                searchSource[i] = BlastDefline.ResolveIndex(all, i, nq, i, BlastDefline.Relation.Search);
        }

        // the subjects searched: a subject that is another subject's duplicate is that subject's residues cut to its own length (a longer one makes the program fail while it sets the subjects up)
        var subjectSearch = new string[subjects.Count];
        for (int j = 0; j < subjects.Count; j++)
        {
            int source = searchSource[nq + j] - nq;
            if (source == j)
            {
                subjectSearch[j] = own[nq + j];
                continue;
            }

            string first = own[nq + source];
            if (own[nq + j].Length > first.Length)
                throw new ArgumentException($"SetupSubjects_OMF() - CSeqVector_CI: cannot locate segment at {first.Length}");
            subjectSearch[j] = first[..own[nq + j].Length];
        }

        var database = new BlastProteinSearch.Database(subjectSearch);
        var errors = new string?[nq];
        var queryList = new List<string>();
        for (int k = 0; k < nq; k++)
        {
            int source = searchSource[k];
            if (source == k)
            {
                queryList.Add(own[k]);
                continue;
            }

            // the program reads the range of the query from the sequence it resolves the identifier to: a range that ends behind it is an error iteration
            int readEnd = own[k].Length;
            if (arguments.QueryLoc is { } readRange)
                readEnd = Math.Min(BlastpArguments.ParseQueryLoc(readRange, own[k].Length).Stop, own[k].Length);
            if (readEnd > own[source].Length)
            {
                int failedAt = own[source].Length;
                if (arguments.QueryLoc is { } failedRange)
                {
                    var (failedStart, failedStop) = BlastpArguments.ParseQueryLoc(failedRange, failedAt);
                    failedAt = failedStop - failedStart + 1;
                }

                errors[k] = failedAt.ToString(CultureInfo.InvariantCulture);
                queryList.Add(string.Empty);
                continue;
            }

            // the residues are those of the sequence the identifier resolves to; the lower-case mask (-lcase_masking) is that of the query's own letters
            string residues = own[source][..Math.Min(own[k].Length, own[source].Length)];
            queryList.Add(string.Create(residues.Length, (residues, own[k]), static (span, state) =>
            {
                for (int i = 0; i < span.Length; i++)
                    span[i] = char.IsAsciiLetterLower(state.Item2[i]) ? char.ToLowerInvariant(state.residues[i]) : char.ToUpperInvariant(state.residues[i]);
            }));
        }

        // the query ranges: a query whose range starts beyond its end + 1 is dropped from the run (no context), the others are the contexts of the run in order
        var ranges = new List<(int Index, string Query, int Offset, bool Empty)>();
        for (int k = 0; k < queryList.Count; k++)
        {
            string query = queryList[k];
            int offset = 0;
            if (arguments.QueryLoc is { } loc && errors[k] is null)
            {
                var (start, stop) = BlastpArguments.ParseQueryLoc(loc, query.Length);
                if (start > query.Length + 1)
                    continue;
                if (start == query.Length + 1)
                {
                    ranges.Add((k, string.Empty, 0, true));
                    continue;
                }

                query = query[(start - 1)..stop];
                offset = start - 1;
            }

            ranges.Add((k, query, offset, false));
        }

        var matrixScores = BlastScoringMatrix.Get(options.Matrix).ExtendedScores;
        var result = new List<BlastpIteration>();
        bool emptyRange = false;
        for (int r = 0; r < ranges.Count; r++)
        {
            var (k, query, offset, empty) = ranges[r];
            var shown = all[display[k]];
            if (empty)
            {
                emptyRange = true;
                RequirePrintable(shown);
                result.Add(new BlastpIteration(shown.Label, shown.Title, 0, []));
                continue;
            }

            RequirePrintable(shown);
            if (queryIds[k].Unresolved)
            {
                result.Add(new BlastpIteration(queryIds[k].Label, queryIds[k].Title, query.Length, []));
                continue;
            }

            if (errors[k] is { } failure)
            {
                // the message names the query by its own label and the title of the sequence it was read from; a text longer than 35 characters is cut to 25 and ends in ".. "
                var origin = all[searchSource[k]];
                string label = queryIds[k].MessageLabel ?? queryIds[k].Label;
                string raw = origin.RawTitle ?? origin.Title;
                raw = raw.TrimEnd();
                string text = raw.Length == 0 ? label : $"{label} {raw}";
                if (text.Length > 35)
                    text = text[..25] + ".. ";
                int errorLength = own[display[k]].Length;
                if (arguments.QueryLoc is { } errorRange)
                {
                    var (errorStart, errorStop) = BlastpArguments.ParseQueryLoc(errorRange, errorLength);
                    errorLength = Math.Max(0, errorStop - errorStart + 1);
                }

                result.Add(new BlastpIteration(shown.Label, shown.Title, errorLength, [], Message: $"{text}:  {text}: CSeqVector_CI: cannot locate segment at {failure}  No hits found"));
                continue;
            }

            // blastp 2.12.0 with unified p-values reads the context of the next query of the run (none behind the last)
            var searchOptions = options with { NextQueryLength = r + 1 < ranges.Count ? ranges[r + 1].Query.Length : null };
            var rows = new List<BlastpRow>();
            IReadOnlyList<BlastProteinSearch.Hit> hits;
            try
            {
                hits = database.Search(query, searchOptions);
            }
            catch (NotSupportedException e) when (options.UnifiedPValues && r + 1 == ranges.Count && e.Message.StartsWith("undefined behaviour", StringComparison.Ordinal))
            {
                result.Add(new BlastpIteration(shown.Label, shown.Title, query.Length, [], Undefined: true));
                continue;
            }

            // under -subject the alignments are not grouped by subject: the report joins the consecutive alignments whose subject identifier matches (CSeq_id::Match) that of the first one into one hit
            int hitSubject = -1;
            foreach (var h in hits)
            {
                int j = h.SubjectIndex;
                if (!(subjectMode && hitSubject >= 0 && all[nq + hitSubject].Asked is { } first && all[nq + j].Asked is { } next && BlastDefline.SameIteration(first, next)))
                    hitSubject = j;
                Name(nq + j);
                Name(nq + hitSubject);
                var id = all[display[nq + hitSubject]];
                RequirePrintable(id);
                string shownSubject = own[display[nq + hitSubject]];
                var hsp = h with { QueryStart = h.QueryStart + offset, QueryEnd = h.QueryEnd + offset };
                // the identities of the report are counted on the residues of the query as it was searched and on the sequence the report shows for the subject
                string countedSubject = own[display[nq + j]];
                if (countedSubject != subjectSearch[j])
                {
                    // an alignment that runs past the end of the sequence the report shows: the subject row of the report is that sequence from the start of the range, one residue per column (CountContiguous)
                    var queryCodes = BlastProteinExtension.Codes(queryList[k]);

                    var subjectCodes = BlastProteinExtension.Codes(countedSubject);
                    bool pastEnd = h.SubjectEnd + 1 > countedSubject.Length;
                    var (identities, positives, columns) = pastEnd
                        ? BlastProteinExtension.CountContiguous(h.Script!, h.QueryStart + offset, h.SubjectStart, queryCodes, subjectCodes, matrixScores)
                        : BlastProteinExtension.Count(h.Script!, h.QueryStart + offset, h.SubjectStart, queryCodes, subjectCodes, matrixScores);
                    string subjectRow = pastEnd
                        ? countedSubject.Substring(Math.Min(h.SubjectStart, countedSubject.Length), Math.Clamp(countedSubject.Length - h.SubjectStart, 0, columns))
                        : BlastProteinSearch.AlignedRows(query, countedSubject, new BlastProteinExtension.Hsp
                        {
                            QStart = h.QueryStart, SStart = h.SubjectStart, Columns = h.Columns, Script = [.. h.Script!],
                        }).Subject;
                    hsp = hsp with { Identities = identities, Positives = positives, Columns = columns, AlignedSubject = subjectRow.ToUpperInvariant() };
                }

                // a sequence of the run that is named like a database sequence (gnl|BL_ORD_ID|k) has no identifier of its own: the report gives it the first word of its title
                string hitId = id.Asked is { Kind: BlastDefline.ObjectKind.General } named && string.Equals(named.Text, "BL_ORD_ID", StringComparison.Ordinal) && display[nq + hitSubject] < nq
                    ? id.Title.Split(' ')[0]
                    : id.FastaId;
                string hitAccession = id.Accession;
                (hitId, hitAccession) = registrations.Spell(hitId, hitAccession, id);

                rows.Add(new BlastpRow(hitId, id.Title, hitAccession, hsp, shownSubject.Length));
            }

            int shownLength = query.Length;
            if (display[k] != k)
            {
                // the length is that of the sequence the report shows, cut to the range of -query_loc
                shownLength = own[display[k]].Length;
                if (arguments.QueryLoc is { } range)
                {
                    var (start, stop) = BlastpArguments.ParseQueryLoc(range, shownLength);
                    shownLength = Math.Max(0, stop - start + 1);
                }
            }

            result.Add(new BlastpIteration(shown.Label, shown.Title, shownLength, rows));
        }

        for (int n = 0; n < result.Count; n++)
        {
            if (result[n].Rows.Count == 0 && result[n].Message is null && !result[n].Undefined)
                result[n] = result[n] with { Message = "No hits found" };
        }

        // no query with a non-empty range: the program stops ("Sequence contains no data" / "Empty CBlastQueryVector")
        if (arguments.QueryLoc is not null && (result.Count == 0 || (emptyRange && result.All(i => i.QueryLength == 0))))
            throw new ArgumentException($"-query_loc '{arguments.QueryLoc}': no query has a non-empty range; the program stops without a result.");
        return result;
    }
}
