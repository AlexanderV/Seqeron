using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Mcp.Alignment.Tools;

public partial class AlignmentTools
{
    public const string SignificanceParamDescription = "true: add the BLAST+ statistics of the score (bitScore, eValue, pValue and the Karlin-Altschul parameters) to the result. Protein matrices of the NCBI tables (BLOSUM45 / 50 / 62 / 90, PAM30 / 70 / 250 with the gap costs the tables list, e.g. BLOSUM62 existence 11 extension 1 = gapOpen -11, gapExtend -1) get Spouge's finite-size E-value exactly as blastp -comp_based_stats 0; match / mismatch with the blastn reward / penalty pairs and gap costs of the tables (e.g. 2 / -3 with gapOpen -5, gapExtend -2) the length-adjusted Karlin-Altschul E-value as blastn -task blastn. Costs outside the tables are refused (default false).";
    public const string DbLengthParamDescription = "With significance: the length of the database the subject (sequence2) belongs to, for the E-value (default: the length of sequence2, a pairwise comparison, as blastp / blastn -subject).";
    private const string DbSequencesParamDescription = "With significance on nucleotides: the number of sequences of the database (default 1).";

    /// <summary>Adds the BLAST+ significance of the score of <paramref name="d"/> (a local alignment) when <paramref name="significance"/> is true.</summary>
    public static AlignmentResultDto WithSignificance(AlignmentResultDto d, bool significance, string? matrix, int match, int mismatch, double gapOpen, double gapExtend, int length1, int length2, long? dbLength, long dbSequences)
    {
        if (!significance)
            return d;
        if (dbLength is < 1)
            throw new ArgumentOutOfRangeException(nameof(dbLength), "dbLength must be at least 1.");
        if (dbSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(dbSequences), "dbSequences must be at least 1.");
        if (d.Score <= 0 || d.AlignedSequence1.Length == 0)
            return d;
        double score = d.ExactScore != 0 ? d.ExactScore : d.Score;
        var sub = ResolveMatrix(matrix);
        AlignmentSignificanceResult r;
        if (sub is not null)
        {
            r = AlignmentSignificance.ForMatrix(score, new MatrixScoring(sub, gapOpen, gapExtend), length1, length2, dbLength ?? 0);
        }
        else
        {
            int existence = RequireInteger(-gapOpen, nameof(gapOpen)), extension = RequireInteger(-gapExtend, nameof(gapExtend));
            r = AlignmentSignificance.ForNucleotide(score, new ScoringMatrix(match, mismatch, -existence, -extension), length1, dbLength ?? length2, dbSequences);
        }

        return d with { Significance = new AlignmentSignificanceDto(r.BitScore, r.EValue, r.PValue, r.Method, r.Parameters.Lambda, r.Parameters.K, r.Parameters.H, r.LengthAdjustment, r.SearchSpace) };
    }

    [McpServerTool(Name = "local_align_zscore", Title = "Pairwise — Shuffle Z-score of a Local Alignment", ReadOnly = true)]
    [Description("The shuffle Z-score of the best local alignment score of two sequences (the idea of EMBOSS prss and FASTA ssearch): sequence2 is shuffled `shuffles` times (a seeded Fisher-Yates shuffle, reproducible), every shuffle is aligned locally to sequence1 with the same linear-gap scoring as local_align, and z = (score - mean) / standard deviation of the shuffled scores. A large z (above about 5-8) means the score is far above what the composition of the sequences gives by chance. Use local_align_affine / local_align / water_align with significance=true for the analytic bit score and E-value of the Karlin-Altschul statistics.")]
    public static AlignmentZScoreResult LocalAlignZScore(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence (the one that is shuffled).")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap score charged per gap position (<= 0; the linear model of local_align).")] double gapExtend = -1,
        [Description("Number of shuffles (>= 2; default 1000).")] int shuffles = 1000,
        [Description("Seed of the shuffles (default 1).")] int seed = 1,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));
        if (shuffles < 2)
            throw new ArgumentOutOfRangeException(nameof(shuffles), "shuffles must be at least 2.");
        var scoring = new ScoringMatrix(match, mismatch, 0, RequireInteger(gapExtend, nameof(gapExtend)));
        var (score, mean, sd, z) = AlignmentSignificance.ShuffleZScore(sequence1, sequence2, scoring, shuffles, seed, cancellationToken);
        return new AlignmentZScoreResult(score, mean, sd, z, shuffles, seed);
    }

    [McpServerTool(Name = "blastp_significance", Title = "BLAST+ blastp — Score, Bit Score and E-value of Every HSP (matrices, comp_based_stats 0-3, tasks, search options)", ReadOnly = true)]
    [Description("Every HSP that NCBI BLAST+ 2.12 `blastp [-task blastp|blastp-short|blastp-fast] -db|-subject -matrix M -evalue E -gapopen G -gapextend X -comp_based_stats 0|1|2|3[u] [-seg ..] [-soft_masking ..] [-lcase_masking] [-word_size W] [-threshold T] [-window_size N] [-dbsize D] [-searchsp S] [-xdrop_ungap/-xdrop_gap/-xdrop_gap_final X] [-ungapped] [-max_target_seqs N] [-max_hsps N] [-qcov_hsp_perc P] [-culling_limit N] [-best_hit_overhang F] [-best_hit_score_edge F] [-subject_besthit] [-use_sw_tback] [-query_loc A-B] [-parse_deflines]` reports for protein queries against subject proteins, with the score, bit score and E-value exactly as blastp prints them (byte for byte over the oracle of the installed program: BLOSUM62 comp_based_stats 0-3, BLOSUM45/50/62/80/90 and PAM30/70/250 with the gap costs of the NCBI table, and every option above varied one family at a time and together). Mode 0 = no adjustment, 1 = scaled matrix, 2 = conditional composition-based adjustment (the blastp default), 3 = unconditional adjustment; modes 1-3 realign every preliminary HSP with the composition-adjusted matrix. Without gap costs, word size and threshold the program's values apply (task presets: blastp-short = PAM30, 9/1, word size 2, no filters; blastp-fast = word size 6, threshold 21; -matrix alone = the gap costs of the matrix). -use_sw_tback replaces the X-drop traceback by the Smith-Waterman realignment of the composition-adjustment code (and stops with the program's own `Traceback failed` where the program does). -ungapped (mode 0 only, as the program) reports the ungapped HSPs with plain Karlin-Altschul E-values (no sum statistics). Word sizes 6 and 7 use the compressed-alphabet lookup of the program. -searchsp replaces the finite-size correction by the Karlin-Altschul E-value of that search space; -dbsize changes the database length of the statistics only. The default database length is the sum of the subject lengths. Query lowercase letters are masked only with lcaseMasking. Subjects are `id:SEQUENCE` strings, or FASTA text (fastaSubjects) with real deflines; fastaQueries runs several queries (each is searched independently, as the program does); subjectMode = `-subject FASTA` (every subject is its own database for the cut-off, the E-value uses the total length). parseDeflines reads the sequence identifiers as `-parse_deflines` does: every typed form (lcl, gnl, gi, bbs, bbm, gim, gb, emb, dbj, tpg, tpe, tpd, ref, sp, tr, pir, prf, gpp, nat, pat, pgp, pdb), chains of identifiers with the program's choice of the best one, bare accessions (the accession table was measured from the program: the type of the accession decides the tag and whether the letters that are no nucleotide code are dropped), ranges `id:from-to`, and the title clean-up (TPA prefixes, entities, punctuation, the defaults). compBasedStatsText `2u` / `1u` / `3u` = `-comp_based_stats <n>u` (unified p-values): the last query of the run is undefined in the program (it reads memory behind its query-context array), so it is reported with undefined = true.")]
    public static BlastpSignificanceResult BlastpSignificance(
        [Description("Query protein sequence (lowercase letters are masked when lcaseMasking is true). Ignored when fastaQueries is given.")] string query,
        [Description("Subject proteins as `id:SEQUENCE` strings (the database; its length is the sum of their lengths). Ignored when fastaSubjects is given.")] string[] subjects,
        [Description("-comp_based_stats: 0 none, 1 scale the matrix, 2 conditional adjustment (default), 3 unconditional adjustment.")] int compBasedStats = 2,
        [Description("-evalue threshold (default 10).")] double eValue = 10,
        [Description("-gapopen (positive BLAST convention; default: the program's value for the task and matrix, 11 for BLOSUM62).")] int? gapOpen = null,
        [Description("-gapextend (positive BLAST convention; default: the program's value for the task and matrix, 1 for BLOSUM62).")] int? gapExtend = null,
        [Description("-matrix: BLOSUM62 (default; PAM30 for blastp-short), BLOSUM45, BLOSUM50, BLOSUM80, BLOSUM90, PAM30, PAM70 or PAM250; the gap costs must be one of the NCBI table of the matrix (unless ungapped).")] string? matrix = null,
        [Description("-word_size, 2 to 7 (default 3; 2 for blastp-short, 6 for blastp-fast; 6 and 7 use the compressed-alphabet lookup).")] int? wordSize = null,
        [Description("-threshold: neighbouring-word score (default: 11 for BLOSUM62, 14 BLOSUM45, 12 BLOSUM80, 16 PAM30, 14 PAM70; 21 for blastp-fast; the program's value of the matrix when omitted).")] int? threshold = null,
        [Description("-window_size: two-hit window, 0 = one-hit mode (default: 40 for BLOSUM62, 60 BLOSUM45, 25 BLOSUM80, 15 PAM30, 20 PAM70; the program's value of the matrix when omitted).")] int? windowSize = null,
        [Description("-xdrop_ungap in bits (default 7).")] double xdropUngap = 7,
        [Description("-xdrop_gap in bits (default 15).")] double xdropGap = 15,
        [Description("-xdrop_gap_final in bits (default 25).")] double xdropGapFinal = 25,
        [Description("-ungapped: report ungapped HSPs (needs compBasedStats 0).")] bool ungapped = false,
        [Description("-dbsize: database length used for the statistics (0 = the real length).")] long dbSize = 0,
        [Description("-searchsp: effective search space (0 = computed by the program's rule).")] long searchSpace = 0,
        [Description("-seg: null or `no` (default) none, `yes` = `12 2.2 2.5`, or `window locut hicut` (e.g. `12 2.2 2.5`).")] string? seg = null,
        [Description("-soft_masking: masks only hide words from the lookup table (default false = masked query residues become X).")] bool softMasking = false,
        [Description("-lcase_masking: mask the lowercase residues of the query.")] bool lcaseMasking = false,
        [Description("-max_target_seqs (default 500).")] int maxTargetSeqs = 500,
        [Description("-max_hsps per subject (0 = unlimited, default).")] int maxHsps = 0,
        [Description("-task: blastp (default), blastp-short or blastp-fast.")] string? task = null,
        [Description("-qcov_hsp_perc: the HSPs must cover this percentage of the query (0 - 100, default 0).")] double? qcovHspPerc = null,
        [Description("-culling_limit: delete an HSP when this many better HSPs cover its query range (0 = off; excludes the best-hit options).")] int? cullingLimit = null,
        [Description("-best_hit_overhang: best-hit filter, 0 - 0.5 exclusive (0.1 when only the score edge is given).")] double? bestHitOverhang = null,
        [Description("-best_hit_score_edge: best-hit filter, 0 - 0.5 exclusive (0.1 when only the overhang is given).")] double? bestHitScoreEdge = null,
        [Description("-subject_besthit: delete the HSPs of a subject that lie in the query range of a better HSP of the same subject.")] bool subjectBestHit = false,
        [Description("-use_sw_tback: Smith-Waterman traceback (needs a gapped search).")] bool useSwTback = false,
        [Description("-query_loc `start-stop` (1-based, inclusive): search that range of every query; coordinates stay those of the whole query.")] string? queryLoc = null,
        [Description("-subject mode: the subjects are a FASTA file, every subject is its own database for the cut-off score (the E-value uses their total length).")] bool subjectMode = false,
        [Description("-parse_deflines: read the sequence identifiers of the deflines (the identifiers are then those of the NCBI sequence-id grammar).")] bool parseDeflines = false,
        [Description("-comp_based_stats as the program reads its text, in place of compBasedStats: the first character is the mode (0 F f none, 1, 2 D d T t, 3), a second character u or U switches the unified p-values on (`2u`, `3U`; the E-values of the composition-adjusted alignments are then combined with the alignment p-value). With unified p-values the program reads the context of the NEXT query for every query, and behind the last query of a run that is memory it does not own: the last query of a run is then reported as undefined (its iteration has undefined = true and no hits), so give at least two queries.")] string? compBasedStatsText = null,
        [Description("The queries as FASTA text (`>defline` lines and sequences); several queries are searched independently.")] string? fastaQueries = null,
        [Description("The subjects as FASTA text (`>defline` lines and sequences), in place of subjects.")] string? fastaSubjects = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        if (fastaQueries is null)
            RequireSequence(query, nameof(query));
        var db = new List<(string Id, string Sequence)>();
        var fastaDb = fastaSubjects is null ? null : ParseFasta(fastaSubjects, nameof(fastaSubjects)).Select(x => (x.Defline, Sequence: x.Sequence.ToUpperInvariant())).ToList();
        if (fastaDb is null)
        {
            ArgumentNullException.ThrowIfNull(subjects);
            if (subjects.Length == 0)
                throw new ArgumentException("At least one subject is required.", nameof(subjects));
            foreach (string s in subjects)
            {
                int i = s?.IndexOf(':', StringComparison.Ordinal) ?? -1;
                if (i <= 0 || i == s!.Length - 1)
                    throw new ArgumentException($"Subject '{s}' is not of the form id:SEQUENCE.", nameof(subjects));
                db.Add((s[..i], s[(i + 1)..].ToUpperInvariant()));
            }
        }
        else if (fastaDb.Count == 0)
        {
            throw new ArgumentException("fastaSubjects holds no sequence.", nameof(fastaSubjects));
        }

        if (compBasedStats is < 0 or > 3)
            throw new ArgumentOutOfRangeException(nameof(compBasedStats), "compBasedStats must be 0, 1, 2 or 3.");
        if (compBasedStatsText is not null && compBasedStatsText.Length == 0)
            throw new ArgumentException("compBasedStatsText must not be empty.", nameof(compBasedStatsText));

        var arguments = new BlastpArguments
        {
            Task = task,
            Matrix = string.IsNullOrWhiteSpace(matrix) ? null : matrix.Trim().ToUpperInvariant(),
            GapOpen = gapOpen,
            GapExtend = gapExtend,
            CompBasedStats = compBasedStats,
            CompBasedStatsText = compBasedStatsText,
            EValue = eValue,
            WordSize = wordSize,
            Threshold = threshold,
            WindowSize = windowSize,
            XDropUngap = xdropUngap,
            XDropGap = xdropGap,
            XDropGapFinal = xdropGapFinal,
            Ungapped = ungapped,
            DbSize = dbSize,
            SearchSpace = searchSpace,
            Seg = ParseSeg(seg),
            SoftMasking = softMasking,
            LowercaseMasking = lcaseMasking,
            MaxTargetSeqs = maxTargetSeqs,
            MaxHsps = maxHsps == 0 ? null : maxHsps,
            QueryCoverageHspPercent = qcovHspPerc,
            CullingLimit = cullingLimit,
            BestHitOverhang = bestHitOverhang,
            BestHitScoreEdge = bestHitScoreEdge,
            SubjectBestHit = subjectBestHit,
            UseSwTback = useSwTback,
            QueryLoc = queryLoc,
            ParseDeflines = parseDeflines,
        };
        var options = arguments.ToOptions();
        int reportedMode = compBasedStatsText is null ? compBasedStats : BlastpArguments.ParseCompBasedStats(compBasedStatsText).Mode;
        long databaseLength = fastaDb?.Sum(x => (long)x.Sequence.Length) ?? db.Sum(x => (long)x.Sequence.Length);

        bool fastaRun = subjectMode || parseDeflines || arguments.UnifiedPValues || options.UnifiedPValues || queryLoc is not null || fastaQueries is not null || fastaSubjects is not null;
        if (!fastaRun)
        {
            var hits = AlignmentSignificance.BlastpSignificance(query, db, options);
            var dto = hits.Select(h => new BlastpHspDto(h.SubjectId, h.QueryStart, h.QueryEnd, h.SubjectStart, h.SubjectEnd, h.Score, h.BitScore, h.EValue, h.Identities, h.Positives, h.Columns)).ToArray();
            return new BlastpSignificanceResult(dto, dto.Length, reportedMode, eValue, options.GapOpen, options.GapExtend, databaseLength, options.Matrix, ungapped);
        }

        var queries = fastaQueries is null ? [(string.Empty, query)] : ParseFasta(fastaQueries, nameof(fastaQueries));
        if (queries.Count == 0)
            throw new ArgumentException("fastaQueries holds no sequence.", nameof(fastaQueries));
        var subjectList = fastaDb ?? db.Select(x => (x.Id, x.Sequence)).ToList();
        var iterations = BlastpRun.RunDefined(queries, subjectList, subjectMode, arguments);
        var iterationDtos = iterations.Select(it => new BlastpIterationDto(it.QueryId, it.QueryDef, it.QueryLength,
            [.. it.Rows.Select(r => new BlastpHitDto(r.HitId, r.HitDef, r.HitAccession, new BlastpHspDto(r.HitId, r.Hsp.QueryStart, r.Hsp.QueryEnd, r.Hsp.SubjectStart, r.Hsp.SubjectEnd, r.Hsp.Score, r.Hsp.BitScore, r.Hsp.EValue, r.Hsp.Identities, r.Hsp.Positives, r.Hsp.Columns)))], it.Undefined)).ToArray();
        var all = iterationDtos.SelectMany(x => x.Hits).Select(h => h.Hsp).ToArray();
        return new BlastpSignificanceResult(all, all.Length, reportedMode, eValue, options.GapOpen, options.GapExtend, databaseLength, options.Matrix, ungapped, iterationDtos, options.UnifiedPValues);
    }

    // FASTA text: '>' lines are deflines (without the '>'), the lines below are the residues (spaces and digits-free), several sequences allowed
    private static List<(string Defline, string Sequence)> ParseFasta(string text, string parameter)
    {
        ArgumentNullException.ThrowIfNull(text);
        var result = new List<(string, string)>();
        string? defline = null;
        var residues = new System.Text.StringBuilder();
        void Flush()
        {
            if (defline is null)
                return;
            if (residues.Length == 0)
                throw new ArgumentException($"The FASTA sequence '{defline}' is empty.", parameter);
            result.Add((defline, residues.ToString()));
            residues.Clear();
        }

        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('>'))
            {
                Flush();
                defline = line[1..];
            }
            else if (line.Trim().Length > 0)
            {
                if (defline is null)
                    throw new ArgumentException("FASTA text must start with a '>' defline.", parameter);
                residues.Append(string.Concat(line.Where(c => !char.IsWhiteSpace(c))));
            }
        }

        Flush();
        return result;
    }

    private static BlastProteinSearch.SegOptions? ParseSeg(string? seg)
    {
        if (string.IsNullOrWhiteSpace(seg) || seg.Trim().Equals("no", StringComparison.OrdinalIgnoreCase))
            return null;
        if (seg.Trim().Equals("yes", StringComparison.OrdinalIgnoreCase))
            return new BlastProteinSearch.SegOptions();
        var f = seg.Split([' ', ',', '\t'], StringSplitOptions.RemoveEmptyEntries);
        var ci = System.Globalization.CultureInfo.InvariantCulture;
        if (f.Length != 3 || !int.TryParse(f[0], System.Globalization.NumberStyles.Integer, ci, out int window)
            || !double.TryParse(f[1], System.Globalization.NumberStyles.Float, ci, out double locut)
            || !double.TryParse(f[2], System.Globalization.NumberStyles.Float, ci, out double hicut))
            throw new ArgumentException($"seg '{seg}' is not `no`, `yes` or `window locut hicut`.", nameof(seg));
        return new BlastProteinSearch.SegOptions(window, locut, hicut);
    }

    [McpServerTool(Name = "tblastn_sum_statistics", Title = "BLAST+ tblastn — Sum Statistics of Several HSPs of One Subject", ReadOnly = true)]
    [Description("The sum statistics of several HSPs of one subject nucleotide sequence as `tblastn -sum_stats true` (the tblastn default) computes them: individual BLOSUM62 Spouge E-values with the subject length divided by 3 a second time and by the gap decay divisor, then the greedy linking of consistent HSPs into sets whose combined E-value is lower (BlastSumStatistics.LinkUnevenGap). blastp has no sum statistics. Each HSP is `queryStart,queryEnd,subjectStart,subjectEnd,score,frame` (0-based, end exclusive, protein coordinates of the translated frame; frame +1..+3 / -1..-3). HSPs whose individual E-value exceeds preLinkEValue come back with setSize 0 and eValue -1.")]
    public static SumStatisticsResult TblastnSumStatistics(
        [Description("HSPs as `queryStart,queryEnd,subjectStart,subjectEnd,score,frame` strings (0-based, end exclusive).")] string[] hsps,
        [Description("Query length in residues.")] int queryLength,
        [Description("Length of the subject nucleotide sequence.")] long subjectNucleotides,
        [Description("Total nucleotides of the database (default: the subject length).")] long? databaseNucleotides = null,
        [Description("Number of subject sequences of the database (default 1).")] long databaseSequences = 1,
        [Description("-gapopen (positive BLAST convention, default 11).")] int gapOpen = 11,
        [Description("-gapextend (positive BLAST convention, default 1).")] int gapExtend = 1,
        [Description("Pre-link E-value filter (default 10).")] double preLinkEValue = 10)
    {
        ArgumentNullException.ThrowIfNull(hsps);
        if (queryLength < 1)
            throw new ArgumentOutOfRangeException(nameof(queryLength), "queryLength must be at least 1.");
        if (subjectNucleotides < 1)
            throw new ArgumentOutOfRangeException(nameof(subjectNucleotides), "subjectNucleotides must be at least 1.");
        if (databaseSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(databaseSequences), "databaseSequences must be at least 1.");
        var list = new List<AlignmentSignificance.TranslatedHsp>();
        foreach (string h in hsps)
        {
            var f = (h ?? string.Empty).Split(',');
            if (f.Length != 6 || !f.All(x => int.TryParse(x.Trim(), System.Globalization.NumberStyles.Integer, System.Globalization.CultureInfo.InvariantCulture, out _)))
                throw new ArgumentException($"HSP '{h}' is not queryStart,queryEnd,subjectStart,subjectEnd,score,frame.", nameof(hsps));
            int[] v = [.. f.Select(x => int.Parse(x.Trim(), System.Globalization.CultureInfo.InvariantCulture))];
            if (v[5] == 0 || Math.Abs(v[5]) > 3)
                throw new ArgumentException($"HSP '{h}': frame must be +1..+3 or -1..-3.", nameof(hsps));
            list.Add(new AlignmentSignificance.TranslatedHsp(v[0], v[1], v[2], v[3], v[4], v[5]));
        }

        var linked = AlignmentSignificance.SumStatistics(list, queryLength, subjectNucleotides, databaseNucleotides ?? subjectNucleotides, databaseSequences, gapOpen, gapExtend, preLinkEValue);
        var dto = linked.Select(l => new LinkedHspDto(l.SetSize == 0 ? -1 : l.EValue, l.SetSize)).ToArray();
        return new SumStatisticsResult(dto, dto.Count(l => l.SetSize > 1), gapOpen, gapExtend);
    }

    [McpServerTool(Name = "fasta_shuffle_significance", Title = "FASTA ssearch36 / prss36 - Shuffle Statistics (Z-score, bits, E(1)) of a Protein or Nucleotide Pair", ReadOnly = true)]
    [Description("The PRSS procedure of the FASTA package as `ssearch36 -T 1 -q [-n] -k K -s MATRIX -f -OPEN -g -EXT -z Z -v W query library` runs it for two sequences (prss36 is a link to ssearch36; EMBOSS 6.6.0 has no prss): the library sequence is shuffled K + 1 times (window W > 0: only inside windows of W residues) with the program's own Park-Miller generator seeded by the clock microsecond reading (usec % 65535, made odd), every shuffle is aligned to the query by Smith-Waterman (a gap of n residues costs open + n * extend), and the kept scores give the statistics of the branch the program takes: maximum likelihood of an extreme-value distribution (Lambda, K; -z 1, 2, 4, 5), unscaled normal statistics (-z 0, and the fall-back for shuffled scores spanning fewer than 10 points or a failed fit), the Altschul/Gish parameters (-z 3, and fewer than 10 shuffles; measured from the program for the 16 built-in protein matrices and gap pairs and for the four classes of nucleotide matrices; pairs for which the program prints nothing and scores with uninitialised memory are refused) or, with -z 6, the maximum-likelihood fit of the length-and-composition model (a0, a1, a2, b1; the score line gets comp and H). zStatistics 10 .. 19 and 20 .. 26 are the flags of the program with a further shuffled library entry in the scan (10 .. 16) and the final statistics of 0 .. 6 (20 is the unscaled normal; 21 .. 26 need at least 3 shuffles). With nucleotide = true the search is `ssearch36 -n`: DNA (or, with rna, RNA) alphabet of the program, the default +5/-4 matrix (or matchScore/mismatchScore = -r, a matrix file text = -s FILE, or a built-in protein matrix name read as nucleotide matrix), gap costs 12 / 4, strands both (forward and reverse complement, one score line each) / forward (-3) / reverse (-i). The score of the unshuffled pair gets its Z-score (50 + 10 z), bit score and E(1). Returns the lines the program prints (`Statistics: (shuffled [K]) MLE statistics: Lambda= ..;  K=..` / `Unscaled statistics: mu= ..  var=..; Lambda= ..` / `Altschul/Gish params: n0: .. Lambda: .. K: .. H: ..` / `MLE-2 statistics: a0= ..` and ` s-w opt: .. Z-score: .. bits: .. E(1): ..`), the `Parameters:` line of nucleotide runs and the branch; exact over the oracle rows measured from the installed ssearch36 36.3.8i. A library of SEVERAL sequences (library = FASTA text starting with `>`; eCutoff = -E, range = -M, databaseSize = -Z, histogram = -H) is the full search `ssearch36 -T 1 -q query library`: the statistics come from the scores of the library sequences (length-dependent regression -z 1 / 4 / 5, censored maximum likelihood, -z 21 .. 26 second estimate from the shuffled best sequences, a sample of more than 60000 sequences, sequences longer than 44990 / 149990 residues cut into overlapping pieces), `library` of the result holds the lines between `Library:` and `Algorithm:`, the sampling counts and every score (title, length, strand, score, Z-score, bits, E-value, E2, the score line) in the order of the program, and the scalar members describe the best score. Refused (not approximated): where the program crashes, never ends or reads uninitialised memory (a gap pair without Altschul/Gish parameters, a nucleotide matrix with a non-negative expected score where the statistics need its Karlin parameters, -z 21 .. 26 with fewer than 3 shuffles, a -z 6 fit that does not end, scores spanning more than 255), a protein matrix that is not built in (-z 3), -z above 26. reportOptions switches on the PRINTED REPORT: the whole standard output and standard error of `ssearch36 -T 1 <reportOptions> query library` (the header, the histogram block, the list of the best scores, every alignment with its score line, the footer; every output format `-m 0 .. 5, 7, 8, 8C, 8CC, 8CD, 8CB, 9, 9c, 9C, 9B, 9d, 9D, 9i, 9I, 10, A`, the display options `-w -W -a -b -d -L -C -X -3 -i -U`, the scoring and statistics options `-s -f -g -r -z -k -Z -F -E -H -M -N -v`) is returned in `report` / `reportErrors`, byte for byte as the installed program prints it (CPU-time numbers are 0.000, the clock is the one of reportUnixSeconds); the other scoring parameters of this tool are ignored then, give them as options. Formats and options that are not ported, and the cases where the program crashes, are refused, never approximated. With reportOptions the HTML (`-m 6`), lav (`-m 11`) and BLAST (`-m B`, `-m BB`) formats, the output files of `-O file` and `-m F<format> file` (their text is returned in `reportFiles`), `-z 6` reports with the program's `statistics method: 6 not yet supported` warnings, protein matrix files (matrixFile / matrixFileName: `-s FILE`), matrix names with an offset or mass-spectrometry suffix (`-s BL50+2`, `-s VT10-MS`; a name that is not a built-in matrix and not a given file prints the program's warning and uses BL50), `-r` on a protein query, and libraries in the GenBank / EMBL / PIR / GCG / NBRF formats (libraryType = the type digit of `file 2`, library text given as it is) with the `file:start-stop` subsets of query and library (querySubset, librarySubset) are the program's own output. `-S` with lower-case residues and the extended alphabets of the program (protein and nucleotide: B Z X J O U * and a hyphen, the all-lower-case-query warning), two outputs that name one file (`-O f` with `-m \"F6 f\"`, two `-m F` with one name: every output is a buffered stream with its own file position, the later write wins and leaves the NUL holes of the program) and a library subset that starts behind the end of a sequence (negative sequence length counted in the database size, the next sequence starts inside the previous one, the unsigned database length of the statistics) are the program's own output too; the runs in which the program writes before its sequence buffer or scans the text of a header line as residues are refused.")]
    public static FastaShuffleSignificanceResult FastaShuffleSignificance(
        [Description("Query sequence (protein, or nucleotide with nucleotide = true).")] string query,
        [Description("Library sequence (the one that is shuffled), or the text of a FASTA file of several sequences (it starts with `>`): then the statistics are those of a library of several sequences as `ssearch36 -T 1 -q query library` prints them (length-dependent regression, censored maximum-likelihood fit, histogram processing, the second estimate of -z 21 .. 26, sampling of more than 60000 sequences, the pieces of a sequence longer than 44 990 (protein) / 149 990 (nucleotide) residues) and the result carries the `library` member with every score.")] string library,
        [Description("Built-in FASTA matrix: BL50 (default for protein), BL62, BL80, P250, OPT5, VT200, VT160, P120, VT120, VT80, MD40, VT40, MD20, VT20, MD10, VT10. With nucleotide = true the default is the +5/-4 DNA matrix; a name given here is read as nucleotide matrix.")] string? matrix = null,
        [Description("-f as a positive number: the gap open penalty (default 10 for protein, 12 for nucleotide; a gap of n residues costs open + n * extend).")] int? gapOpen = null,
        [Description("-g as a positive number: the gap extension penalty (default 2 for protein, 4 for nucleotide).")] int? gapExtend = null,
        [Description("-k: the number of shuffles (default 500; fewer than 10 gives the Altschul/Gish parameters, more than 1000 is processed in the program's result-buffer order).")] int shuffles = 500,
        [Description("The microsecond field (0 - 999999) of the clock reading that seeds the program's generators; the program reads the real clock, so its result varies from run to run, here the seed is given (default 0).")] int microseconds = 0,
        [Description("-z: 0 unscaled normal statistics, 1 regression on length (default; one library sequence: maximum likelihood), 2 maximum likelihood, 3 Altschul/Gish parameters, 4 and 5 as 1 for one library sequence, 6 maximum likelihood with length and composition (a0, a1, a2, b1), 10 .. 16 as 0 .. 6 with one more shuffled entry in the scan, 20 .. 26 as 10 .. 16 for the final statistics (20 = unscaled normal).")] int zStatistics = 1,
        [Description("-v: shuffle window in residues (0 = shuffle the whole sequence, default).")] int shuffleWindow = 0,
        [Description("-n: the sequences are nucleotides (ssearch36 -n; false = protein).")] bool nucleotide = false,
        [Description("Nucleotide: the strands compared: both (default), forward (-3) or reverse (-i, the reverse complement only).")] string strands = "both",
        [Description("Nucleotide: -U, RNA query (forward strand only, asymmetric default matrix).")] bool rna = false,
        [Description("Nucleotide: -r MATCH/MISMATCH, the match score (give matchScore and mismatchScore together).")] int? matchScore = null,
        [Description("Nucleotide: -r MATCH/MISMATCH, the mismatch score.")] int? mismatchScore = null,
        [Description("Nucleotide: -s FILE, the text of a scoring-matrix file (residue letters line, then one row per letter).")] string? matrixFile = null,
        [Description("Nucleotide: the name the program prints for the matrix file (the path on its command line, default `matrix`).")] string? matrixFileName = null,
        [Description("Library of several sequences (FASTA text) only: -E, the E-value above which the program lists no score (default 10 for protein, 2 for nucleotide); it also decides how many best library sequences are shuffled for the second estimate of -z 21 .. 26.")] double? eCutoff = null,
        [Description("Library of several sequences only: -M low-high, only the library sequences of that length are scored and counted (`100-300`, `-300` and `0-300` at most 300, `100-0` at least 100).")] string? range = null,
        [Description("Library of several sequences only: -Z, the database size of the E-values (default the number of library sequences).")] long? databaseSize = null,
        [Description("Library of several sequences only: -H, the printed histogram of the Z-scores and the Kolmogorov-Smirnov line are part of `library.block` (default false: the program of the Debian package prints none).")] bool histogram = false,
        [Description("The options of `ssearch36 -T 1` as on the command line (e.g. `-m 9c -w 80 -E 0.01`, a value with a space in double quotes: `-E \"10 0.1\"`): the result then carries the printed report of the program in `report` (query and library are the two files; a text without `>` is read as one sequence). The other scoring options of this tool are ignored; the scalar members of the result stay empty.")] string? reportOptions = null,
        [Description("With reportOptions: the clock in seconds since 1970-01-01 UTC that the `start: .. done: ..` line prints (default 1767225600 = Thu Jan  1 00:00:00 2026).")] long reportUnixSeconds = 1767225600,
        [Description("With reportOptions: the format type of the library file as the program takes it from `library 2` (0 FASTA, 1 GenBank, 2 PIR, 3 EMBL, 5 NBRF / VMS, 6 GCG, 7 FASTQ); the library text is then given to the program as it is, whatever its first character.")] int? libraryType = null,
        [Description("With reportOptions: `start-stop` (1-based, `-stop` and `start-` allowed) = the program's `library:start-stop` subset of every library sequence (a sequence that ends before the start has a negative length: the program counts it in the database size, scores it not and starts the next sequence inside the previous one; modelled byte for byte, and refused where the program writes before its buffer or scans the text of a header line as residues).")] string? librarySubset = null,
        [Description("With reportOptions: `start-stop` = the program's `query:start-stop` subset of the query.")] string? querySubset = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(query, nameof(query));
        RequireSequence(library, nameof(library));
        if (microseconds is < 0 or > 999999)
            throw new ArgumentOutOfRangeException(nameof(microseconds), "microseconds must be between 0 and 999999.");
        if (reportOptions is not null)
            return RunPrintedReport(query, library, reportOptions, microseconds, reportUnixSeconds, matrixFile, matrixFileName, libraryType, librarySubset, querySubset);
        int seed = FastaShuffleStatistics.SeedFromMicroseconds(microseconds);
        if (library.TrimStart().StartsWith('>'))
            return RunLibraryShuffle(query, ParseLibraryFasta(library), matrix, gapOpen, gapExtend, shuffles, seed, zStatistics, shuffleWindow, nucleotide, strands, rna, matchScore, mismatchScore, matrixFile, matrixFileName,
                new FastaShuffleStatistics.LibrarySettings { ECut = eCutoff, Range = range, DatabaseSize = databaseSize, Histogram = histogram });
        if (eCutoff is not null || range is not null || databaseSize is not null || histogram)
            throw new ArgumentException("eCutoff, range, databaseSize and histogram belong to a library of several sequences (FASTA text starting with '>').");
        if (nucleotide)
            return RunNucleotideShuffle(query, library, matrix, gapOpen, gapExtend, shuffles, seed, zStatistics, shuffleWindow, strands, rna, matchScore, mismatchScore, matrixFile, matrixFileName);

        if (strands != "both" || rna || matchScore is not null || mismatchScore is not null || matrixFile is not null || matrixFileName is not null)
            throw new ArgumentException("strands, rna, matchScore, mismatchScore, matrixFile and matrixFileName belong to nucleotide = true.");
        int open = gapOpen ?? 10, extend = gapExtend ?? 2;
        var m = FastaBuiltInMatrices.Get(matrix ?? "BL50");
        var options = new FastaShuffleStatistics.Options { Matrix = m, GapOpen = open, GapExtend = extend, Shuffles = shuffles, ZFlag = zStatistics, Window = shuffleWindow };
        var e = FastaShuffleStatistics.Run(query, library, options, seed, seed);
        return new FastaShuffleSignificanceResult(e.Score, e.QueryLength, e.LibraryLength, e.Shuffles, e.Lambda, e.K, e.ZScore, e.BitScore, e.EValue, m.Name, open, extend, seed, e.StatisticsLine, e.ScoreLine, e.Branch.ToString(), zStatistics, shuffleWindow,
            Composition: e.Composition, Entropy: e.Entropy, Hits: [HitOf(e)]);
    }

    // the printed report of ssearch36 (WP114g): the options are the command line of the program, query and library its two files
    private static FastaShuffleSignificanceResult RunPrintedReport(string query, string library, string reportOptions, int microseconds, long unixSeconds, string? matrixFile, string? matrixFileName, int? libraryType, string? librarySubset, string? querySubset)
    {
        var argv = new List<string> { "ssearch36", "-T", "1" };
        argv.AddRange(SplitCommandLine(reportOptions));
        static string Subset(string? text, string what)
        {
            if (text is null)
                return string.Empty;
            if (!System.Text.RegularExpressions.Regex.IsMatch(text, @"^\d*-?\d*$") || text.Length == 0)
                throw new ArgumentException(what + " must be start-stop, -stop or start-.", what);
            return ":" + text;
        }

        if (libraryType is < 0 or > 9)
            throw new ArgumentOutOfRangeException(nameof(libraryType), "libraryType is one digit.");
        argv.Add("query.fa" + Subset(querySubset, nameof(querySubset)));
        argv.Add("library.fa" + Subset(librarySubset, nameof(librarySubset)) + (libraryType is { } t ? " " + t.ToString(System.Globalization.CultureInfo.InvariantCulture) : string.Empty));
        string AsFasta(string text, string title) => text.TrimStart().StartsWith('>') ? text : ">" + title + "\n" + text.Trim() + "\n";
        var files = new Dictionary<string, string>(StringComparer.Ordinal) { ["query.fa"] = AsFasta(query, "query"), ["library.fa"] = libraryType is null ? AsFasta(library, "library") : library };
        if (matrixFile is not null)
            files[matrixFileName ?? "matrix"] = matrixFile;
        var r = Ssearch36Report.Run(new Ssearch36Request { Argv = argv, Files = files, Microseconds = microseconds, UnixSeconds = unixSeconds });
        return new FastaShuffleSignificanceResult(0, 0, 0, 0, 0, 0, 0, 0, 0, string.Empty, 0, 0, FastaShuffleStatistics.SeedFromMicroseconds(microseconds), string.Empty, string.Empty, string.Empty, 0, 0,
            Report: r.StdOut, ReportErrors: r.StdErr, ReportExitCode: r.ExitCode, ReportFiles: r.OutputFiles.Count == 0 ? null : r.OutputFiles.ToDictionary(x => x.Key, x => x.Value, StringComparer.Ordinal));
    }

    private static List<string> SplitCommandLine(string text)
    {
        var tokens = new List<string>();
        var cur = new System.Text.StringBuilder();
        bool have = false;
        char quote = '\0';
        foreach (char c in text)
        {
            if (quote != '\0')
            {
                if (c == quote)
                    quote = '\0';
                else
                    cur.Append(c);
            }
            else if (c is '"' or '\'')
            {
                quote = c;
                have = true;
            }
            else if (char.IsWhiteSpace(c))
            {
                if (have || cur.Length > 0)
                    tokens.Add(cur.ToString());
                cur.Clear();
                have = false;
            }
            else
            {
                cur.Append(c);
            }
        }

        if (quote != '\0')
            throw new ArgumentException("reportOptions has an unterminated quote.", nameof(text));
        if (have || cur.Length > 0)
            tokens.Add(cur.ToString());
        return tokens;
    }

    private static FastaShuffleHitDto HitOf(FastaShuffleStatistics.Estimate e) =>
        new(e.ReverseStrand ? "reverse" : "forward", e.Score, e.ZScore, e.BitScore, e.EValue, e.ScoreLine, e.Composition, e.Entropy);

    private static FastaShuffleStatistics.NucleotideOptions NucleotideOptionsOf(int? gapOpen, int? gapExtend, int? matchScore, int? mismatchScore, string? matrixFile, string? matrixFileName, string? matrix,
        string strands, bool rna, int shuffles, int zStatistics, int shuffleWindow)
    {
        var strandMode = (strands ?? "both").ToLowerInvariant() switch
        {
            "both" => FastaShuffleStatistics.NucleotideStrands.Both,
            "forward" => FastaShuffleStatistics.NucleotideStrands.Forward,
            "reverse" => FastaShuffleStatistics.NucleotideStrands.Reverse,
            _ => throw new ArgumentException("strands must be both, forward or reverse.", nameof(strands)),
        };
        return new FastaShuffleStatistics.NucleotideOptions
        {
            GapOpen = gapOpen,
            GapExtend = gapExtend,
            Match = matchScore,
            Mismatch = mismatchScore,
            MatrixFileText = matrixFile,
            MatrixFileName = matrixFileName,
            ProteinMatrix = matrix,
            Strands = strandMode,
            Rna = rna,
            Shuffles = shuffles,
            ZFlag = zStatistics,
            Window = shuffleWindow,
        };
    }

    private static FastaShuffleSignificanceResult RunNucleotideShuffle(string query, string library, string? matrix, int? gapOpen, int? gapExtend, int shuffles, int seed, int zStatistics, int shuffleWindow,
        string strands, bool rna, int? matchScore, int? mismatchScore, string? matrixFile, string? matrixFileName)
    {
        var options = NucleotideOptionsOf(gapOpen, gapExtend, matchScore, mismatchScore, matrixFile, matrixFileName, matrix, strands, rna, shuffles, zStatistics, shuffleWindow);
        var r = FastaShuffleStatistics.RunNucleotide(query, library, options, seed, seed);
        var first = r.Hits[0];
        string name = r.Parameters.Substring(0, r.Parameters.IndexOf(" matrix (", StringComparison.Ordinal));
        string[] gaps = r.Parameters.Substring(r.Parameters.LastIndexOf(' ') + 1).Split('/');
        int open = Math.Abs(int.Parse(gaps[0], System.Globalization.CultureInfo.InvariantCulture)), extend = Math.Abs(int.Parse(gaps[1], System.Globalization.CultureInfo.InvariantCulture));
        return new FastaShuffleSignificanceResult(first.Score, first.QueryLength, first.LibraryLength, first.Shuffles, first.Lambda, first.K, first.ZScore, first.BitScore, first.EValue, name, open, extend, seed,
            first.StatisticsLine, first.ScoreLine, first.Branch.ToString(), zStatistics, shuffleWindow,
            Nucleotide: true, ParametersLine: "Parameters: " + r.Parameters, Composition: first.Composition, Entropy: first.Entropy, Hits: [.. r.Hits.Select(HitOf)]);
    }

    /// <summary>The records of a FASTA text as the program reads a library: the title is the text after <c>&gt;</c>, lines starting with <c>;</c> or <c>#</c> are comments, blanks inside the residues are dropped.</summary>
    private static List<FastaShuffleStatistics.LibrarySequence> ParseLibraryFasta(string text)
    {
        var records = new List<FastaShuffleStatistics.LibrarySequence>();
        string? name = null;
        var residues = new System.Text.StringBuilder();
        void Flush()
        {
            if (name is not null)
                records.Add(new FastaShuffleStatistics.LibrarySequence(name, residues.ToString()));
            residues.Clear();
        }

        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('>'))
            {
                Flush();
                name = line[1..];
            }
            else if (line.Length > 0 && line[0] is not (';' or '#') && name is not null)
            {
                foreach (char c in line)
                    if (!char.IsWhiteSpace(c))
                        residues.Append(c);
            }
        }

        Flush();
        return records;
    }

    private static FastaShuffleSignificanceResult RunLibraryShuffle(string query, List<FastaShuffleStatistics.LibrarySequence> records, string? matrix, int? gapOpen, int? gapExtend, int shuffles, int seed, int zStatistics, int shuffleWindow,
        bool nucleotide, string strands, bool rna, int? matchScore, int? mismatchScore, string? matrixFile, string? matrixFileName, FastaShuffleStatistics.LibrarySettings settings)
    {
        FastaShuffleStatistics.LibraryEstimate r;
        string matrixName;
        int open, extend;
        string? parameters = null;
        if (nucleotide)
        {
            var options = NucleotideOptionsOf(gapOpen, gapExtend, matchScore, mismatchScore, matrixFile, matrixFileName, matrix, strands, rna, shuffles, zStatistics, shuffleWindow);
            r = FastaShuffleStatistics.RunNucleotideLibrary(query, records, options, settings, seed, seed);
            parameters = "Parameters: " + r.Parameters;
            matrixName = r.Parameters!.Substring(0, r.Parameters.IndexOf(" matrix (", StringComparison.Ordinal));
            string[] gaps = r.Parameters.Substring(r.Parameters.LastIndexOf(' ') + 1).Split('/');
            open = Math.Abs(int.Parse(gaps[0], System.Globalization.CultureInfo.InvariantCulture));
            extend = Math.Abs(int.Parse(gaps[1], System.Globalization.CultureInfo.InvariantCulture));
        }
        else
        {
            if (strands != "both" || rna || matchScore is not null || mismatchScore is not null || matrixFile is not null || matrixFileName is not null)
                throw new ArgumentException("strands, rna, matchScore, mismatchScore, matrixFile and matrixFileName belong to nucleotide = true.");
            open = gapOpen ?? 10;
            extend = gapExtend ?? 2;
            var m = FastaBuiltInMatrices.Get(matrix ?? "BL50");
            matrixName = m.Name;
            var options = new FastaShuffleStatistics.Options { Matrix = m, GapOpen = open, GapExtend = extend, Shuffles = shuffles, ZFlag = zStatistics, Window = shuffleWindow };
            r = FastaShuffleStatistics.RunLibrary(query, records, options, settings, seed, seed);
        }

        var hits = new FastaShuffleLibraryHitDto[r.Hits.Count];
        for (int i = 0; i < hits.Length; i++)
        {
            var h = r.Hits[i];
            hits[i] = new FastaShuffleLibraryHitDto(h.Name, h.Length, h.ReverseStrand ? "reverse" : "forward", h.Score, h.ZScore, h.BitScore, h.EValue, h.SecondEValue, r.ScoreLine(i), h.Composition, h.Entropy, i < r.Listed);
        }

        var best = r.Hits.Count > 0 ? r.Hits[0] : null;
        string statistics = r.Branch is null ? string.Empty : "Statistics: " + r.StatisticsText;
        var library = new FastaShuffleLibraryDto([.. r.Block], r.SecondStatisticsText is null ? null : " Statistics E2: " + r.SecondStatisticsText, r.SecondBranch?.ToString(), r.SampledFrom, r.SampledOf, r.SampledTo, r.ECut, r.ListEntries, r.Listed, hits);
        return new FastaShuffleSignificanceResult(best?.Score ?? 0, r.QueryLength, best?.Length ?? 0, shuffles, r.Lambda, r.K, best?.ZScore ?? 0, best?.BitScore ?? 0, best?.EValue ?? 0, matrixName, open, extend, seed,
            statistics, best is null ? string.Empty : r.ScoreLine(0), r.Branch?.ToString() ?? string.Empty, zStatistics, shuffleWindow,
            Nucleotide: nucleotide, ParametersLine: parameters, Composition: best?.Composition, Entropy: best?.Entropy, Hits: null, Library: library);
    }
}
