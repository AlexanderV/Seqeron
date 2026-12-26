using System.ComponentModel;
using ModelContextProtocol.Server;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>
/// MCP tools for sequence alignment, approximate pattern matching, and
/// genome assembly operations.
/// </summary>
[McpServerToolType]
public partial class AlignmentTools
{
    public const string GapModelDescription =
        "'linear' (default): every gap position costs gapExtend and gapOpen is ignored; totalScore is the column sum of pairs (gap-gap columns 0). " +
        "'affine': gap runs cost gapOpen + k * gapExtend; the pairwise / profile alignments use affine (Gotoh) dynamic programming and totalScore is the sum of pairs with " +
        "natural affine gap costs (Altschul 1989: each pair of rows is projected out of the alignment, gap-gap columns skipped, every gap run of the projection pays gapOpen once). " +
        "For two sequences the affine result is an optimal pairwise alignment; for three or more sequences every method is a heuristic.";

    public const string GapOpenDescription =
        "Gap-open penalty. Used only with gapModel='affine' (a gap of length k then costs gapOpen + k * gapExtend, Gotoh); ignored by the default linear model. May be fractional only with a substitution matrix (type='protein' or matrix).";

    public const string GapExtendDescription =
        "Gap penalty per gap position (linear model: every gap position; affine model: the per-position part of gapOpen + k * gapExtend). May be fractional (e.g. -0.5) only with a substitution matrix (type='protein' or matrix).";

    public const string MsaTypeDescription =
        "Sequence type: 'dna' (default; A, C, G, T scored with match/mismatch) or 'protein' (amino-acid sequences scored with the substitution matrix, default BLOSUM62; match/mismatch are then ignored). " +
        "The protein path shares the dynamic programs, merge, profile and objective code of the DNA path (no second implementation).";

    public const string MsaMatrixDescription =
        "Optional substitution matrix: any built-in protein matrix by EMBOSS or NCBI name (BLOSUM62, PAM250, EBLOSUM45, EPAM120, ...) for type='protein', a nucleotide matrix (EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4) for type='dna'. When given (or type='protein'), match/mismatch are ignored, residues are scored by the published table " +
        "(case-insensitive, any symbol of the matrix), gapOpen/gapExtend may be fractional (EMBOSS needle numbers gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E) and the result also carries the real-valued exactTotalScore " +
        "(totalScore = rounded). Verified against independent Python implementations of every method, Biopython 1.88 pairwise optima and exhaustive enumeration of tiny sets.";

    // Utility holder for static MCP tools; never instantiated (S1118).
    private AlignmentTools() { }

    #region SequenceAligner

    [McpServerTool(Name = "global_align", Title = "Pairwise — Global Alignment (Needleman–Wunsch)", ReadOnly = true)]
    [Description("Performs global pairwise alignment using the Needleman–Wunsch dynamic programming algorithm (aligns full length of both sequences end-to-end). Linear gap model: every gap position costs gapExtend; gapOpen is IGNORED by this tool (use global_align_affine for gapOpen + k·gapExtend). With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto GlobalAlign(
        [Description("First sequence (DNA, uppercased internally).")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(TrimEndGapsParamDescription)] bool trimEndGaps = false)
    {
        return FormatPair(GlobalAlignCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, cancellationToken), format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2, trimEndGaps: trimEndGaps);
    }

    private static AlignmentResultDto GlobalAlignCore(
        [Description("First sequence (DNA, uppercased internally).")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));

        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlign(sequence1, sequence2, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend)));

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlign(sequence1, sequence2, scoring);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "local_align", Title = "Pairwise — Local Alignment (Smith–Waterman)", ReadOnly = true)]
    [Description("Performs local pairwise alignment using the Smith–Waterman algorithm (finds best-scoring substring alignment, with zero floor). Linear gap model: every gap position costs gapExtend; gapOpen is IGNORED by this tool (use local_align_affine for gapOpen + k·gapExtend). With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto LocalAlign(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(SignificanceParamDescription + " This linear-gap tool has gap existence 0 and extension -gapExtend (the linear rows of the blastn tables).")] bool significance = false,
        [Description(DbLengthParamDescription)] long? dbLength = null,
        [Description(DbSequencesParamDescription)] long dbSequences = 1)
    {
        var dto = WithSignificance(LocalAlignCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, cancellationToken), significance, matrix, match, mismatch, 0, gapExtend, sequence1.Length, sequence2.Length, dbLength, dbSequences);
        return FormatPair(dto, format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2);
    }

    private static AlignmentResultDto LocalAlignCore(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));

        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlign(sequence1, sequence2, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend)));

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlign(sequence1, sequence2, scoring);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "semi_global_align", Title = "Pairwise — Semi-Global (Fitting) Alignment", ReadOnly = true)]
    [Description("Performs semi-global (fitting / glocal) pairwise alignment with free end gaps in sequence2 by default (endGaps = 'Fitting'; useful for fitting a shorter query into a longer reference); the optional endGaps parameter selects any of the 16 end-gap policies (overlap / suffix-prefix in both orientations, sequence2 inside sequence1, all four ends free = EMBOSS needle's default -endweight N, none = global; Biopython PairwiseAligner left/right_insertion/deletion_score = 0, parasail sg_* variants). Linear gap model: every gap position costs gapExtend; gapOpen is IGNORED by this tool (use semi_global_align_affine for gapOpen + k·gapExtend). With the default endGaps startPosition2/endPosition2 report the fitted interval of sequence2 (0-based inclusive; the free flanks lie outside it; an empty interval has endPosition2 = startPosition2 - 1) and startPosition1/endPosition1 span the whole query; for any endGaps they are the consumed intervals of each sequence. With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Matrix mode accepts protein sequences (no DNA validation). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto SemiGlobalAlign(
        [Description("Query sequence (typically shorter; any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Reference sequence (typically longer; any letters, uppercased internally).")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(EndGapsParamDescription)] string? endGaps = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(TrimEndGapsParamDescription)] bool trimEndGaps = false)
    {
        return FormatPair(SemiGlobalAlignCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, endGaps, cancellationToken), format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2, queryFirst: true, trimEndGaps: trimEndGaps);
    }

    private static AlignmentResultDto SemiGlobalAlignCore(
        [Description("Query sequence (typically shorter; any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Reference sequence (typically longer; any letters, uppercased internally).")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score (ignored by this linear-gap tool; kept for schema compatibility). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(EndGapsParamDescription)] string? endGaps = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        var ends = ResolveEndGaps(endGaps);
        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlign(RequireSequence(sequence1, nameof(sequence1)), RequireSequence(sequence2, nameof(sequence2)),
                new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend), ends));

        // R14-2: any string (N, IUPAC, protein letters) like global_align / local_align: the string overload of the library, not the strict ACGT DnaSequence
        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlign(RequireSequence(sequence1, nameof(sequence1)), RequireSequence(sequence2, nameof(sequence2)), scoring, ends);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "alignment_statistics", Title = "Alignment — Statistics", ReadOnly = true)]
    [Description("Computes identity / similarity / gap statistics for a pairwise alignment (EMBOSS needle convention: every percentage is over the full alignment length, gap columns included; a column is a gap column when either row has '-'; residues compared case-insensitively). Similarity counts columns with a POSITIVE substitution score (BLAST positives): with matrix = BLOSUM62 | PAM250 | EDNAFULL the published residue-pair table is used, otherwise the scalar match/mismatch model (similarity = identity for match > 0 >= mismatch). Also returns positives and gapOpens (number of gap runs, BLAST gapopen) and the BLAST+ report values: blastPositives (identities + non-identical positives), the INTEGER percentages of the BLAST pairwise report (blastIdentityPercent, blastPositivesPercent, blastGapPercent: round half up, never 100 unless every column matches; NCBI GetPercentMatch), blastPident (tabular pident, 3 decimals) and blastReport (' Identities = a/L (p%), [Positives = b/L (q%),] Gaps = g/L (r%)'; Positives only with a protein matrix).")]
    public static AlignmentStatisticsDto AlignmentStatistics(
        [Description("Aligned representation of sequence1 (with '-' gaps).")] string alignedSequence1,
        [Description("Aligned representation of sequence2 (with '-' gaps).")] string alignedSequence2,
        [Description("Optional substitution matrix deciding which non-gap columns are similar: any built-in matrix by EMBOSS or NCBI name - BLOSUM62, PAM250, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500 (protein) or EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4 (IUPAC DNA). Omit to use match/mismatch.")] string? matrix = null,
        [Description("Scalar model (used when matrix is omitted): score of an identical pair; the pair is 'similar' iff this is > 0.")] int match = 1,
        [Description("Scalar model (used when matrix is omitted): score of a non-identical pair; the pair is 'similar' iff this is > 0.")] int mismatch = -1)
    {
        var ar = ToPairwise(alignedSequence1, alignedSequence2);
        var sub = ResolveMatrix(matrix);
        var s = sub is null
            ? global::Seqeron.Genomics.Alignment.SequenceAligner.CalculateStatistics(
                ar, new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, 0, 0))
            : global::Seqeron.Genomics.Alignment.SequenceAligner.CalculateStatistics(ar, sub);
        return new AlignmentStatisticsDto(
            s.Matches, s.Mismatches, s.Gaps, s.AlignmentLength,
            s.Identity, s.Similarity, s.GapPercent, s.Positives, s.GapOpens,
            s.BlastPositives, s.BlastPercentIdentity, s.BlastPercentPositives, s.BlastPercentGaps,
            s.BlastTabularPidentText, s.ToBlastString(protein: sub is not null && !sub.IsNucleotide));
    }

    [McpServerTool(Name = "format_alignment", Title = "Alignment — Pretty Format", ReadOnly = true)]
    [Description("Renders a pairwise alignment as three-line blocks in the EMBOSS needle/water (srspair) style: the markup line has '|' for identical columns, ':' for similar columns (positive substitution score), '.' for mismatches and ' ' for gap columns; wrapped to a configurable line width. matrix (BLOSUM62 | PAM250 | EDNAFULL) or the scalar match/mismatch decide which mismatches are similar.")]
    public static FormatAlignmentResult FormatAlignment(
        [Description("Aligned representation of sequence1.")] string alignedSequence1,
        [Description("Aligned representation of sequence2.")] string alignedSequence2,
        [Description("Maximum characters per line in the formatted output (>= 1).")] int lineWidth = 60,
        [Description("Optional substitution matrix deciding which non-gap columns are similar: any built-in matrix by EMBOSS or NCBI name (BLOSUM62, PAM250, EBLOSUM45, EPAM120, EDNAFULL, ...). Omit to use match/mismatch.")] string? matrix = null,
        [Description("Scalar model (used when matrix is omitted): score of an identical pair.")] int match = 1,
        [Description("Scalar model (used when matrix is omitted): score of a non-identical pair; > 0 marks mismatches ':' (similar).")] int mismatch = -1)
    {
        if (string.IsNullOrEmpty(alignedSequence1))
            throw new ArgumentException("Aligned sequence cannot be null or empty.", nameof(alignedSequence1));
        if (string.IsNullOrEmpty(alignedSequence2))
            throw new ArgumentException("Aligned sequence cannot be null or empty.", nameof(alignedSequence2));
        if (lineWidth < 1)
            throw new ArgumentOutOfRangeException(nameof(lineWidth), "lineWidth must be >= 1.");

        var ar = ToPairwise(alignedSequence1, alignedSequence2);
        var sub = ResolveMatrix(matrix);
        var formatted = sub is null
            ? global::Seqeron.Genomics.Alignment.SequenceAligner.FormatAlignment(
                ar, lineWidth, new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, 0, 0))
            : global::Seqeron.Genomics.Alignment.SequenceAligner.FormatAlignment(ar, lineWidth, sub);
        return new FormatAlignmentResult(formatted);
    }

    private static global::Seqeron.Genomics.Infrastructure.AlignmentResult ToPairwise(string alignedSequence1, string alignedSequence2)
    {
        if (string.IsNullOrEmpty(alignedSequence1))
            throw new ArgumentException("Aligned sequence cannot be null or empty.", nameof(alignedSequence1));
        if (string.IsNullOrEmpty(alignedSequence2))
            throw new ArgumentException("Aligned sequence cannot be null or empty.", nameof(alignedSequence2));
        if (alignedSequence1.Length != alignedSequence2.Length)
            throw new ArgumentException("Aligned sequences must have equal length.", nameof(alignedSequence2));

        return new global::Seqeron.Genomics.Infrastructure.AlignmentResult(
            alignedSequence1, alignedSequence2, 0,
            global::Seqeron.Genomics.Infrastructure.AlignmentType.Global,
            0, 0, 0, 0);
    }

    public const string MatrixParamDescription =
        "Optional substitution matrix: any built-in matrix by EMBOSS, NCBI or Biopython name - BLOSUM62, PAM250, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500, BLASTP (BLOSUM62 with the residues U = selenocysteine, O = pyrrolysine and J = leucine / isoleucine, as blastp scores them), GONNET1992, JONES, DAYHOFF, MDM78, BENNER6 / 22 / 74, JOHNSON, RISLER, GENETIC, FENG, LEVIN, MCLACHLAN, RAO, STR (protein; the fractional ones are scored exactly) or EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4, BLASTN, MEGABLAST, HOXD70, TRANS (IUPAC DNA); or THE TEXT of a matrix instead of a name: several lines in the NCBI / EMBOSS / Biopython data-file format (a header line of symbols, then one row per symbol: the symbol and its scores; # lines are comments; scores may be decimals). When given, match/mismatch are ignored, residues are scored by the published table (any protein or IUPAC symbol of the matrix; case-insensitive) and gapOpen/gapExtend may be fractional (the EMBOSS needle/water models: gapOpen = -(G - E), gapExtend = -E for -gapopen G -gapextend E). The result then also carries the real-valued exactScore.";

    /// <summary>
    /// The pairwise tools DELEGATE to the library, whose contract (F39) accepts an empty sequence (the all-gap alignment of the other sequence;
    /// no top-N / empty co-optimal alignments for the local tools) - the tool only refuses a missing (null) value.
    /// </summary>
    public static string RequireSequence(string sequence, string name) =>
        sequence ?? throw new ArgumentException("Sequence is required (null); an empty string is accepted and aligns to all gaps.", name);

    public static int RequireInteger(double value, string name) =>
        value == Math.Round(value) && Math.Abs(value) <= int.MaxValue
            ? (int)value
            : throw new ArgumentException($"{name} = {value} is not an integer: fractional gap scores need a substitution matrix (parameter 'matrix').", name);

    private const string EndGapsParamDescription =
        "Which end gaps are free (default 'Fitting' = the classic semi-global: free leading/trailing sequence2 residues). Comma-separated, case-insensitive names of the flags FreeStart1 (leading sequence1 residues free), FreeEnd1 (trailing sequence1), FreeStart2 (leading sequence2), FreeEnd2 (trailing sequence2) or of a preset: None (= global, all end gaps penalised; result tagged Global), Fitting (FreeStart2+FreeEnd2; sequence1 inside sequence2; parasail sg_dx, Biopython end_insertion_score=0), FittingSequence2 (FreeStart1+FreeEnd1; sequence2 inside sequence1; sg_qx), OverlapSuffix1Prefix2 (FreeStart1+FreeEnd2: a suffix of sequence1 overlaps a prefix of sequence2; sg_qb_de), OverlapSuffix2Prefix1 (FreeEnd1+FreeStart2; sg_qe_db), All (all four free; parasail sg, EMBOSS needle's default -endweight N). Example: 'FreeStart1,FreeEnd2'. startPosition1/endPosition1 and startPosition2/endPosition2 are the consumed intervals of each sequence (the free flanks lie outside them; an empty interval has end = start - 1); a free flank is shown against '-' in the aligned rows.";

    private static global::Seqeron.Genomics.Infrastructure.EndGaps ResolveEndGaps(string? value)
    {
        if (string.IsNullOrWhiteSpace(value))
            return global::Seqeron.Genomics.Infrastructure.EndGaps.Fitting;
        var ends = global::Seqeron.Genomics.Infrastructure.EndGaps.None;
        foreach (var token in value.Split(new[] { ',', '|', '+', ' ' }, StringSplitOptions.RemoveEmptyEntries))
        {
            if (char.IsDigit(token[0]) || !Enum.TryParse<global::Seqeron.Genomics.Infrastructure.EndGaps>(token, ignoreCase: true, out var flag))
                throw new ArgumentException(
                    $"Unknown endGaps '{token}'. Use None, Fitting, FittingSequence2, OverlapSuffix1Prefix2, OverlapSuffix2Prefix1, All or a comma-separated list of FreeStart1, FreeEnd1, FreeStart2, FreeEnd2.", nameof(value));
            ends |= flag;
        }
        return ends;
    }

    public static global::Seqeron.Genomics.Infrastructure.SubstitutionMatrix? ResolveMatrix(string? name)
    {
        if (string.IsNullOrWhiteSpace(name))
            return null;
        // R14-8: a text with a line break is the matrix itself (NCBI / EMBOSS / Biopython format), not a name
        if (name.Contains('\n') || name.Contains('\r'))
            return global::Seqeron.Genomics.Infrastructure.SubstitutionMatrix.Parse(name, "USER");
        return global::Seqeron.Genomics.Infrastructure.SubstitutionMatrix.TryGet(name, out var m)
            ? m
            : throw new ArgumentException($"Unknown matrix '{name}'. Supported: the EMBOSS data matrices (EBLOSUM30 ... EBLOSUM90, EBLOSUM62-12, EBLOSUMN, EPAM10 ... EPAM500, EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4) and their NCBI names (BLOSUM62, PAM250, BLOSUM45, PAM30, NUC.4.4, ...), the Biopython matrices BLASTN, BLASTP, FENG, HOXD70, LEVIN, MCLACHLAN, MEGABLAST, RAO, STR, TRANS and the fractional BENNER6 / 22 / 74, DAYHOFF, GENETIC, GONNET1992, JOHNSON, JONES, MDM78, RISLER, or the text of a matrix (several lines).", nameof(name));
    }

    [McpServerTool(Name = "global_align_affine", Title = "Pairwise — Global Alignment, Affine Gaps (Gotoh)", ReadOnly = true)]
    [Description("Global pairwise alignment with affine gap costs (Gotoh 1982): a gap of length k scores gapOpen + k·gapExtend (the BLAST+ / Biopython open_gap_score = gapOpen + gapExtend convention), so BLAST scoring (match 2, mismatch -3, gapOpen -5, gapExtend -2) can be applied. Border gaps are charged an opening each (Flouri et al. 2015). Equals Biopython PairwiseAligner(mode='global') and parasail nw_trace. With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto GlobalAlignAffine(
        [Description("First sequence (DNA, uppercased internally).")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(TrimEndGapsParamDescription)] bool trimEndGaps = false)
    {
        return FormatPair(GlobalAlignAffineCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, cancellationToken), format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2, trimEndGaps: trimEndGaps);
    }

    private static AlignmentResultDto GlobalAlignAffineCore(
        [Description("First sequence (DNA, uppercased internally).")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));

        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlignAffine(sequence1, sequence2, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend)));

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlignAffine(sequence1, sequence2, scoring);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "local_align_affine", Title = "Pairwise — Local Alignment, Affine Gaps (Smith–Waterman–Gotoh)", ReadOnly = true)]
    [Description("Local pairwise alignment with affine gap costs (Smith–Waterman 1981 with Gotoh 1982 gaps): a gap of length k scores gapOpen + k·gapExtend; zero floor. Equals Biopython PairwiseAligner(mode='local') and parasail sw_trace. With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto LocalAlignAffine(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(SignificanceParamDescription)] bool significance = false,
        [Description(DbLengthParamDescription)] long? dbLength = null,
        [Description(DbSequencesParamDescription)] long dbSequences = 1)
    {
        var dto = WithSignificance(LocalAlignAffineCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, cancellationToken), significance, matrix, match, mismatch, gapOpen, gapExtend, sequence1.Length, sequence2.Length, dbLength, dbSequences);
        return FormatPair(dto, format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2);
    }

    private static AlignmentResultDto LocalAlignAffineCore(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));

        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffine(sequence1, sequence2, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend)));

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffine(sequence1, sequence2, scoring);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "local_align_top_n", Title = "Pairwise — Top-N Non-Intersecting Local Alignments (Waterman–Eggert)", ReadOnly = true)]
    [Description("Waterman–Eggert (1987, J Mol Biol 197:723) declumping: the best local alignment, then the best local alignment that shares no ALIGNED RESIDUE PAIR with it, then the best sharing no pair with either, ... up to maxAlignments alignments of score >= minScore (and always > 0) - the definition of EMBOSS matcher -alternatives N (Huang-Miller SIM) and FASTA lalign. An aligned pair is a diagonal column (a_i opposite b_j); gap columns are not pairs, so two reported alignments may cross through a gap column but never align the same two residues. Alignment 1 is exactly local_align (affine = false) / local_align_affine (affine = true); scores are non-increasing; ties between co-optimal alignments are broken, as local_align does (first maximal cell in row-major order, traceback diagonal > up > left, M > X > Y), so on tie-rich inputs a later alignment can differ from matcher's (its score is always the true maximum of the remaining problem); the order of EMBOSS matcher (Huang-Miller SIM) is offered by the matcher_align tool of the EMBOSS pairwise server. affine = false: linear gaps (every gap position costs gapExtend, gapOpen ignored); affine = true: a gap of length k costs gapOpen + k*gapExtend (EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E). With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table, gaps may be fractional and minScore/exactScore are real scores. Returns alignments (same fields as local_align) in the order found; fewer than maxAlignments when nothing positive >= minScore is left (empty list when no pair scores > 0). Memory: up to 25,000,000 cells ((len1+1)*(len2+1)) the original recomputation scheme (matrices kept, only cells whose value can change are recomputed after each report; O(len1*len2) memory); ABOVE that (e.g. two 5-20 kb sequences) the same alignments - identical rows, scores, coordinates, order and ties - are computed in exact LINEAR SPACE (O(len1 + len2) memory per alignment: one run of the Hirschberg / Myers-Miller / Huang-Miller locate-then-solve local program per reported alignment with the aligned pairs of the earlier ones forbidden, the SIM / EMBOSS matcher scheme), so the running time grows with maxAlignments (about one extra local alignment per reported alignment) while the memory does not (20 kb x 20 kb: tens of MB instead of 1.6 GB); the linear-space program needs non-positive gap scores (a positive gap score on such an input is rejected with a clear error).")]
    public static LocalAlignmentListResult LocalAlignTopN(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Maximum number of alignments to report (>= 1).")] int maxAlignments = 10,
        [Description("Smallest accepted score (inclusive); alignments scoring <= 0 are never reported. Real number (fractional with matrix).")] double minScore = 0,
        [Description("false = linear gap model (gapExtend per gap position); true = affine (gapOpen + k*gapExtend).")] bool affine = false,
        [Description("Score for matching base (ignored with matrix).")] int match = 1,
        [Description("Score for mismatching base (ignored with matrix).")] int mismatch = -1,
        [Description("Gap-open score (affine = true only; ignored by the linear model). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));
        var sub = ResolveMatrix(matrix);
        if (sub is not null)
        {
            var ms = new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend);
            return ToAlignmentListDto(affine
                ? global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffineTopN(sequence1, sequence2, ms, maxAlignments, minScore)
                : global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignTopN(sequence1, sequence2, ms, maxAlignments, minScore));
        }

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        int min = (int)Math.Clamp(Math.Ceiling(minScore), int.MinValue, int.MaxValue);
        return ToAlignmentListDto(affine
            ? global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffineTopN(sequence1, sequence2, scoring, maxAlignments, min)
            : global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignTopN(sequence1, sequence2, scoring, maxAlignments, min));
    }

    [McpServerTool(Name = "local_align_co_optimal", Title = "Pairwise — All Co-Optimal Local Alignments", ReadOnly = true)]
    [Description("Enumerates ALL distinct local alignments whose score equals the Smith–Waterman optimum (the set Biopython PairwiseAligner(mode='local').align(a, b) iterates; equal on 1 345 oracle pairs), capped at maxAlignments because the number of co-optimal alignments grows exponentially with repeats (tandem repeats, long gap-placement ties). Every alignment ends with an aligned pair, begins right after a zero-score cell, and is not a zero-score extension of a shorter optimal alignment (Biopython rule). Order is deterministic: end cell in row-major order, then diagonal > up > left (affine: M > X > Y) at each branch, so the first alignment equals local_align / local_align_affine. affine = false: linear gaps (gapExtend per position, gapOpen ignored); affine = true: gapOpen + k*gapExtend. With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table and gaps may be fractional (exactScore is the real score). Returns alignments (same fields as local_align); empty list when no pair scores > 0. O(len1*len2) memory: inputs above 25,000,000 cells ((len1+1)*(len2+1)) are rejected with a clear error.")]
    public static LocalAlignmentListResult LocalAlignCoOptimal(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Cap on the number of alignments returned (>= 1).")] int maxAlignments = 100,
        [Description("false = linear gap model (gapExtend per gap position); true = affine (gapOpen + k*gapExtend).")] bool affine = false,
        [Description("Score for matching base (ignored with matrix).")] int match = 1,
        [Description("Score for mismatching base (ignored with matrix).")] int mismatch = -1,
        [Description("Gap-open score (affine = true only; ignored by the linear model). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));
        var sub = ResolveMatrix(matrix);
        if (sub is not null)
        {
            var ms = new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend);
            return ToAlignmentListDto(affine
                ? global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffineCoOptimal(sequence1, sequence2, ms, maxAlignments)
                : global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignCoOptimal(sequence1, sequence2, ms, maxAlignments));
        }

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        return ToAlignmentListDto(affine
            ? global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignAffineCoOptimal(sequence1, sequence2, scoring, maxAlignments)
            : global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignCoOptimal(sequence1, sequence2, scoring, maxAlignments));
    }

    [McpServerTool(Name = "global_align_co_optimal", Title = "Pairwise — All Co-Optimal Global Alignments", ReadOnly = true)]
    [Description("Enumerates ALL distinct co-optimal GLOBAL (Needleman–Wunsch / Gotoh) alignments - the set Biopython PairwiseAligner(mode='global').align(a, b) iterates; equal as a set on 1 920 oracle pairs covering all 16 end-gap policies, linear and affine gaps, scalar and BLOSUM62 scoring with fractional gaps, plus exhaustive enumeration of every column sequence of tiny inputs - capped at maxAlignments because the number of co-optimal alignments grows exponentially with ties (tandem repeats, long gap-placement ties). An alignment is a gapped column sequence; distinct gapped rows are listed once; an alignment is optimal when its score (substitution columns + gaps; leading/trailing gap columns of a FREE end cost 0) is maximal. Order is deterministic: end cell (last row ascending, then last column ascending when end gaps are free), then diagonal > up > left (affine: M > X > Y) at each branch of the traceback, so the first alignment equals global_align / global_align_affine / semi_global_align(_affine) with the same endGaps. affine = false: linear gaps (every gap position costs gapExtend, gapOpen ignored); affine = true: a gap of length k scores gapOpen + k*gapExtend (a gap in one row directly followed by a gap in the other row is two runs). endGaps (default 'None' = global; any of the 16 end-gap policies, as semi_global_align) selects which end gaps are free; startPosition/endPosition are the consumed intervals of each alignment. With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table and gaps may be fractional (exactScore is the real score). An empty sequence has the single all-gap alignment. O(len1*len2) memory: inputs above 25,000,000 cells ((len1+1)*(len2+1)) are rejected with a clear error (use global_align, which falls back to linear space, when one optimal alignment is enough).")]
    public static LocalAlignmentListResult GlobalAlignCoOptimal(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Cap on the number of alignments returned (>= 1).")] int maxAlignments = 100,
        [Description("false = linear gap model (gapExtend per gap position); true = affine (gapOpen + k*gapExtend).")] bool affine = false,
        [Description("Score for matching base (ignored with matrix).")] int match = 1,
        [Description("Score for mismatching base (ignored with matrix).")] int mismatch = -1,
        [Description("Gap-open score (affine = true only; ignored by the linear model). May be fractional when matrix is given.")] double gapOpen = -2,
        [Description("Gap score charged per gap position (<= 0). May be fractional when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description("Which end gaps are free; default 'None' = global (all end gaps penalised). " + EndGapsParamDescription)] string? endGaps = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));
        var ends = string.IsNullOrWhiteSpace(endGaps) ? global::Seqeron.Genomics.Infrastructure.EndGaps.None : ResolveEndGaps(endGaps);
        var sub = ResolveMatrix(matrix);
        if (sub is not null)
        {
            var ms = new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend);
            return ToAlignmentListDto(affine
                ? global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignAffineCoOptimal(sequence1, sequence2, ms, ends, maxAlignments)
                : global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignCoOptimal(sequence1, sequence2, ms, ends, maxAlignments));
        }

        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        return ToAlignmentListDto(affine
            ? global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignAffineCoOptimal(sequence1, sequence2, scoring, ends, maxAlignments)
            : global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignCoOptimal(sequence1, sequence2, scoring, ends, maxAlignments));
    }

    [McpServerTool(Name = "semi_global_align_affine", Title = "Pairwise — Semi-Global (Fitting) Alignment, Affine Gaps", ReadOnly = true)]
    [Description("Semi-global (fitting) pairwise alignment with affine gap costs: by default sequence1 is aligned end to end inside sequence2 (free leading/trailing sequence2 residues, endGaps = 'Fitting'); the optional endGaps parameter selects any of the 16 end-gap policies (overlap / suffix-prefix in both orientations, sequence2 inside sequence1, all four ends free = EMBOSS needle's default -endweight N, none = global); a gap of length k scores gapOpen + k·gapExtend, a free end gap 0. Equals Biopython PairwiseAligner(mode='global', end_insertion_score=0 for the default; left/right_insertion/deletion_score = 0 in general) and parasail sg_dx (sg_* variants). With the default endGaps startPosition2/endPosition2 report the fitted interval of sequence2 (0-based inclusive; the free flanks lie outside it; an empty interval has endPosition2 = startPosition2 - 1) and startPosition1/endPosition1 span the whole query; for any endGaps they are the consumed intervals of each sequence. With matrix = BLOSUM62 | PAM250 | EDNAFULL the alignment is scored by that published residue-pair table (protein or IUPAC DNA, any symbol of the matrix) instead of match/mismatch and gapOpen/gapExtend may be fractional (EMBOSS needle/water 6.6.0 = Biopython PairwiseAligner = parasail on >1000 oracle rows; EMBOSS -gapopen G -gapextend E = gapOpen -(G - E), gapExtend -E); exactScore is then the real-valued score (score = rounded). Matrix mode accepts protein sequences (no DNA validation). Memory: inputs above 25,000,000 dynamic-programming cells ((len1+1)*(len2+1), e.g. two 5 kb sequences) are aligned automatically in exact LINEAR SPACE (Hirschberg 1975 / Myers-Miller 1988 / Huang-Miller 1991-style locate-then-solve) - the returned score, rows and coordinates are identical to the full-matrix result (ties included), only the running time grows (about 1.3-2x) and the memory stays O(len1 + len2) instead of O(len1 * len2) (20 kb x 20 kb affine: 111 MB peak instead of 4.8 GB).")]
    public static AlignmentResultDto SemiGlobalAlignAffine(
        [Description("Query sequence (typically shorter; any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Reference sequence (typically longer; any letters, uppercased internally).")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(EndGapsParamDescription)] string? endGaps = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(TrimEndGapsParamDescription)] bool trimEndGaps = false)
    {
        return FormatPair(SemiGlobalAlignAffineCore(sequence1, sequence2, match, mismatch, gapOpen, gapExtend, matrix, endGaps, cancellationToken), format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2, queryFirst: true, trimEndGaps: trimEndGaps);
    }

    private static AlignmentResultDto SemiGlobalAlignAffineCore(
        [Description("Query sequence (typically shorter; any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Reference sequence (typically longer; any letters, uppercased internally).")] string sequence2,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description("Gap-open score added once per gap run (negative = penalty). May be fractional when matrix is given; EMBOSS gapopen G / gapextend E = gapOpen -(G - E), gapExtend -E.")] double gapOpen = -2,
        [Description("Gap score per gap position, in addition to gapOpen for the first one. May be fractional (e.g. -0.5) when matrix is given.")] double gapExtend = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description(EndGapsParamDescription)] string? endGaps = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        var ends = ResolveEndGaps(endGaps);
        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignAffine(RequireSequence(sequence1, nameof(sequence1)), RequireSequence(sequence2, nameof(sequence2)),
                new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend), ends));

        // R14-2: any string (N, IUPAC, protein letters) like global_align / local_align: the string overload of the library, not the strict ACGT DnaSequence
        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignAffine(RequireSequence(sequence1, nameof(sequence1)), RequireSequence(sequence2, nameof(sequence2)), scoring, ends);
        return ToAlignmentDto(r);
    }

    [McpServerTool(Name = "general_gap_align", Title = "Pairwise — General Gap-Cost Alignment (Waterman–Smith–Beyer)", ReadOnly = true)]
    [Description("Pairwise alignment with an ARBITRARY gap-cost function (Waterman–Smith–Beyer 1976): the score of a gap of length k is gapScores[k-1], so concave (logarithmic, square-root), convex (quadratic), capped, step-wise or any other gap model can be used instead of linear/affine. Every maximal gap run is charged once (a run is never split), the model of Biopython PairwiseAligner with a callable gap_score (1.88, global and local: equal on 960 oracle pairs with 8 gap-function families). mode = global (Needleman–Wunsch), local (Smith–Waterman) or semi_global (free end gaps chosen by endGaps; default Fitting). gapScores are scores (<= 0 = penalty) for k = 1 .. max(length1, length2) (at least that many values; extra values are ignored); a value of -Infinity is not expressible in JSON, use a very large penalty. O(m·n·(m+n)) time: practical to a few hundred residues; a table that is linear or affine (gapScores[k-1] = w1 + (k-1)·e) is recognised and aligned with the O(m·n) linear/affine programs (same score). With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table instead of match/mismatch (protein or IUPAC DNA); exactScore is the real-valued score (score = rounded). Coordinates as global_align / local_align / semi_global_align. Limit: a non-affine gap function needs O(m*n) memory (33 bytes per cell) and O(m*n*(m+n)) time, so (len1+1)*(len2+1) above 4,000,000 cells (about 2,000 x 2,000) is rejected with a clear error; linear and affine functions are delegated to the linear-space programs and have no limit.")]
    public static AlignmentResultDto GeneralGapAlign(
        [Description("First sequence (any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Second sequence (any letters, uppercased internally).")] string sequence2,
        [Description("Gap scores: gapScores[k-1] is the score of a gap of length k (negative = penalty), for k = 1 .. max(length1, length2) at least.")] double[] gapScores,
        [Description("Alignment mode: global, local or semi_global.")] string mode = "global",
        [Description("Score for matching base (ignored with matrix).")] int match = 1,
        [Description("Score for mismatching base (ignored with matrix).")] int mismatch = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description("semi_global only: which end gaps are free, see semi_global_align (default 'Fitting').")] string? endGaps = null,
        [Description(PairFormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default,
        [Description(TrimEndGapsParamDescription)] bool trimEndGaps = false)
    {
        return FormatPair(GeneralGapAlignCore(sequence1, sequence2, gapScores, mode, match, mismatch, matrix, endGaps, cancellationToken), format, sequence1.Length, sequence2.Length, names, sequence1: sequence1, sequence2: sequence2, queryFirst: mode.Trim().StartsWith("semi", StringComparison.OrdinalIgnoreCase), trimEndGaps: trimEndGaps);
    }

    private static AlignmentResultDto GeneralGapAlignCore(
        [Description("First sequence (any letters - N, IUPAC, protein - uppercased internally).")] string sequence1,
        [Description("Second sequence (any letters, uppercased internally).")] string sequence2,
        [Description("Gap scores: gapScores[k-1] is the score of a gap of length k (negative = penalty), for k = 1 .. max(length1, length2) at least.")] double[] gapScores,
        [Description("Alignment mode: global, local or semi_global.")] string mode = "global",
        [Description("Score for matching base (ignored with matrix).")] int match = 1,
        [Description("Score for mismatching base (ignored with matrix).")] int mismatch = -1,
        [Description(MatrixParamDescription)] string? matrix = null,
        [Description("semi_global only: which end gaps are free, see semi_global_align (default 'Fitting').")] string? endGaps = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        ArgumentNullException.ThrowIfNull(gapScores);
        RequireSequence(sequence1, nameof(sequence1));
        RequireSequence(sequence2, nameof(sequence2));
        int needed = Math.Max(sequence1.Length, sequence2.Length);
        if (gapScores.Length < needed)
            throw new ArgumentException($"gapScores needs at least max(length1, length2) = {needed} values, got {gapScores.Length}.", nameof(gapScores));
        foreach (var g in gapScores)
            if (double.IsNaN(g) || double.IsInfinity(g))
                throw new ArgumentException("gapScores must be finite numbers.", nameof(gapScores));
        Func<int, double> w = k => gapScores[k - 1];

        var ends = ResolveEndGaps(endGaps);
        var kind = (mode ?? "global").Trim().ToLowerInvariant().Replace("-", "_");
        if (kind is not ("global" or "local" or "semi_global" or "semiglobal"))
            throw new ArgumentException($"Unknown mode '{mode}'. Use global, local or semi_global.", nameof(mode));

        var sub = ResolveMatrix(matrix);
        if (sub is not null)
            return ToAlignmentDto(kind switch
            {
                "global" => global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlignGeneralGap(sequence1, sequence2, w, sub),
                "local" => global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignGeneralGap(sequence1, sequence2, w, sub),
                _ => global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignGeneralGap(sequence1, sequence2, w, sub, ends),
            });

        // R14-2: any string (N, IUPAC, protein letters), like global_align / local_align
        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, 0, 0);
        return ToAlignmentDto(kind switch
        {
            "global" => global::Seqeron.Genomics.Alignment.SequenceAligner.GlobalAlignGeneralGap(sequence1, sequence2, w, scoring),
            "local" => global::Seqeron.Genomics.Alignment.SequenceAligner.LocalAlignGeneralGap(sequence1, sequence2, w, scoring),
            _ => global::Seqeron.Genomics.Alignment.SequenceAligner.SemiGlobalAlignGeneralGap(sequence1, sequence2, w, scoring, ends),
        });
    }

    [McpServerTool(Name = "multiple_align_muscle", Title = "MSA — MUSCLE 3.8 (port of the program)", ReadOnly = true)]
    [Description("MUSCLE 3.8.1551's multiple alignment (Edgar 2004, NAR 32:1792; muscle -in x.fa -out y.fa), ported step by step from the program's source: letters upper-cased, gaps / white space dropped, letters outside the alphabet replaced by the wildcard (X protein, N nucleotide), a leading M of a protein aligned as X and restored (methionine hack); first guide tree from a k-mer distance (distance1: kmer6_6 over the six MAFFT residue groups for proteins, kmer4_6 for nucleotides, kmer20_3, kmer20_4, kbit20_3, pwkimura, pwscoredist) clustered by UPGMB (0.1 x average + 0.9 x minimum linkage; cluster1: upgma, upgmamin, upgmamax, neighborjoining) and rooted (root1 pseudo / midlongestspan / minavgleafdist), ClustalW tree weights (weight1: none, henikoff, henikoffpb, gsc, clustalw, threeway), profile-profile dynamic programming with position-specific gap open / close penalties and half-open terminal gaps (termGaps half / full / ext), the log-expectation score (VTML200 likelihood ratios, center -0.52, gap open -2.9) for proteins or MUSCLE's nucleotide sum-of-pairs score (BLASTZ matrix, gap open -400) for DNA / RNA (scoreModel sp = PAM200, sv = VTML240 for proteins, a matrix file replaces the matrix of the SP score); maxIters >= 2 rebuilds the tree from the distances of the draft (distance2 pctidkimura / pctidlog / edit / scoredist, cluster2, root2) and realigns only the subtrees whose leaf sets changed (maxTrees); maxIters >= 3 adds maxIters - 2 rounds of restricted-partition refinement (every guide-tree edge splits the sequences in two, the two profiles are re-aligned and kept when the objective score objScore sp / dp / xp / ps / spf / spm improves, inside the blocks between anchor columns unless anchors = false). The program's own default is maxIters 8 (params.cpp g_uMaxIters = 8; verified with the installed muscle3, whose -help text 'default 16' is stale: a plain run writes the rows of -maxiters 8, not 16); the default here is 2 (draft + tree refinement), pass maxIters = 8 for the program's behaviour. Options accepted but without effect, because the 3.8.1551 source compiles them out: diags / diags1 / diags2 / diagLength / diagBreak / diagMargin, hydro / hydroFactor / tomHydro, gapOpen2 / gapExtend2 / gapAmbig; maxMb / maxHours (resource limits). useTree = a rooted binary Newick tree with edge lengths whose labels are the names (skips the tree refinement); clusterOnly / computeWeights stop early. Rows are returned in input order (treeOrder = the order muscle writes) with the files the program can write (tree1, tree2, distance matrices, weights). totalScore is the natural affine sum of pairs (BLOSUM62 10 / 0.2 for proteins, EDNAFULL 10 / 0.5 for nucleotides), not MUSCLE's objective. VERIFICATION: maxIters 1 and 2 with the option set of the first Docker round (le / sp / sv, gapOpen / gapExtend / center, distance1 kmer6_6, cluster1 / cluster2 upgma*, sueff, maxTrees 0) equal the MUSCLE 3.8.1551 binary built from the same source on 420 / 420 user-run sets (rows and output order). Everything else (maxIters >= 3, objScore, weights, the other distances, neighborjoining and roots, anchors, termGaps, brenner, useTree, the tree / distance / weight files) is verified against the same binary on 630 further user-run sets (committed oracle muscle3_r2_oracle.tsv): rows in the written order, files and the program's refusals equal; the user matrix (matrix) is verified for proteins with a '*' column (the file without it and nucleotides: round 3).")]
    public static MuscleRunResultDto MultipleAlignMuscle(
        [Description("Sequences to align (at least one, none empty): letters, '-', '.' and white space only.")] string[] sequences,
        [Description("'auto' (default; MUSCLE's guess: nucleotide when >= 95 % of the first 100 residues are A, C, G, T, U or N), 'protein', 'dna' or 'rna' (MUSCLE -seqtype).")] string type = "auto",
        [Description("MUSCLE -maxiters (at least 1): 1 = progressive draft, 2 (default) = plus tree refinement, 3 and above = plus restricted-partition refinement iterations (the program's default is 8: pass 8 for a plain 'muscle -in x.fa'; the -help text 'default 16' of 3.8.1551 is stale).")] int maxIters = 2,
        [Description("Profile-profile score (-le / -sp / -sv / -spn): 'default' (LE for proteins, SPN for nucleotides), 'le', 'sp' (PAM200), 'sv' (VTML240), 'spn'. A score of the wrong alphabet is replaced like the program does (SPN for nucleotides, LE for proteins).")] string scoreModel = "default",
        [Description("MUSCLE -gapopen (a negative score; default -2.9 LE, -1439 SP, -300 SV, -400 SPN DNA, -420 RNA).")] double? gapOpen = null,
        [Description("MUSCLE -gapextend (default 0).")] double? gapExtend = null,
        [Description("MUSCLE -center (default -0.52 LE, 0 otherwise, -300 RNA).")] double? center = null,
        [Description("MUSCLE -distance1: 'default' (kmer6_6 protein, kmer4_6 nucleotide), 'kmer6_6', 'kmer4_6' (nucleotides only), 'kmer20_3', 'kmer20_4', 'kbit20_3', 'pwkimura', 'pwscoredist' (protein only). kmer20_3 / kmer20_4 / kbit20_3 need sequences of at least 4 residues (the program reads outside its buffer for shorter ones).")] string distance1 = "default",
        [Description("MUSCLE -cluster1 (first guide tree): 'upgmb' (default), 'upgma', 'upgmamin', 'upgmamax' or 'neighborjoining'.")] string cluster1 = "upgmb",
        [Description("MUSCLE -cluster2 (tree of iteration 2): 'upgmb' (default), 'upgma', 'upgmamin', 'upgmamax' or 'neighborjoining'.")] string cluster2 = "upgmb",
        [Description("MUSCLE -sueff (default 0.1): weight of the average linkage in UPGMB.")] float sueff = 0.1f,
        [Description("MUSCLE -maxtrees (default 1): 0 switches the tree refinement of iteration 2 off; more than 1 repeats it only for a weighting other than ClustalW.")] int maxTrees = 1,
        [Description("true: rows in the order muscle writes them (depth-first leaf order of the final guide tree, -group) instead of the input order.")] bool treeOrder = false,
        [Description("MUSCLE -distance2 (distance of the aligned pairs of iteration 2): 'default' (pctidkimura), 'pctidkimura', 'pctidlog', 'edit', 'scoredist' (protein only).")] string distance2 = "default",
        [Description("MUSCLE -root1: 'pseudo' (default: the root of the clustering), 'midlongestspan' or 'minavgleafdist'.")] string root1 = "pseudo",
        [Description("MUSCLE -root2 (tree of iteration 2): 'pseudo', 'midlongestspan' or 'minavgleafdist'.")] string root2 = "pseudo",
        [Description("MUSCLE -weight1 (sequence weights of the progressive stage): 'clustalw' (default), 'none', 'henikoff', 'henikoffpb', 'gsc', 'threeway'.")] string weight1 = "clustalw",
        [Description("MUSCLE -weight2 (sequence weights of the refinement): same values as weight1.")] string weight2 = "clustalw",
        [Description("MUSCLE -objscore (refinement objective): 'spm' (default: xp up to 100 sequences, spf above), 'sp', 'dp', 'xp', 'ps' (LE score only), 'spf'.")] string objScore = "spm",
        [Description("MUSCLE -termgaps: 'half' (default), 'full', 'ext'.")] string termGaps = "half",
        [Description("MUSCLE -anchors (true, default) / -noanchors (false): refine inside the blocks between anchor columns.")] bool anchors = true,
        [Description("MUSCLE -anchorspacing (default 32).")] int anchorSpacing = 32,
        [Description("MUSCLE -smoothwindow (odd, default 7).")] int smoothWindow = 7,
        [Description("MUSCLE -smoothscoreceil (default 3 LE, 200 SP, 90 SV, 999 SPN).")] double? smoothScoreCeil = null,
        [Description("MUSCLE -minbestcolscore (default 2 LE, 300 SP, 130 SV, 90 SPN).")] double? minBestColScore = null,
        [Description("MUSCLE -minsmoothscore (default 1 LE, 125 SP, 40 SV, 90 SPN).")] double? minSmoothScore = null,
        [Description("MUSCLE -brenner: build the root alignment by aligning every sequence to the root profile.")] bool brenner = false,
        [Description("MUSCLE -diags1 (no effect: compiled out of 3.8.1551; -diags sets diags1 and diags2).")] bool diags1 = false,
        [Description("MUSCLE -diags2 (no effect).")] bool diags2 = false,
        [Description("MUSCLE -diaglength (default 24; no effect).")] int diagLength = 24,
        [Description("MUSCLE -diagbreak (default 1; no effect).")] int diagBreak = 1,
        [Description("MUSCLE -diagmargin (default 5; no effect).")] int diagMargin = 5,
        [Description("MUSCLE -hydro (default 5; no effect).")] int hydro = 5,
        [Description("MUSCLE -hydrofactor (default 1.2; no effect).")] double hydroFactor = 1.2,
        [Description("MUSCLE -tomhydro (no effect).")] bool tomHydro = false,
        [Description("MUSCLE -gapopen2 (no effect).")] double? gapOpen2 = null,
        [Description("MUSCLE -gapextend2 (no effect).")] double? gapExtend2 = null,
        [Description("MUSCLE -gapambig (no effect).")] double? gapAmbig = null,
        [Description("MUSCLE -maxmb (no effect on the result).")] int? maxMb = null,
        [Description("MUSCLE -maxhours (no effect on the result).")] double? maxHours = null,
        [Description("MUSCLE -matrix: the text of a score matrix file (NCBI format) replacing the matrix of the SP score. For DNA/RNA the program reads the file under the nucleotide alphabet (the A/C/G/T entries of the matrix) and then runs with the amino-acid SP score.")] string? matrix = null,
        [Description("MUSCLE -usetree: a rooted binary Newick tree with edge lengths, leaf labels = names; skips the first tree and the tree refinement.")] string? useTree = null,
        [Description("FASTA labels of the sequences (default s0, s1, ...): the leaf names of useTree and of the returned trees.")] string[]? names = null,
        [Description("MUSCLE -clusteronly with -tree1: return only the first guide tree (tree1), no alignment.")] bool clusterOnly = false,
        [Description("MUSCLE -computeweights: stop after the progressive alignment and return the weights file instead of an alignment.")] bool computeWeights = false,
        [Description("MUSCLE -stable: the 3.8.1551 program refuses it (\"-stable not supported in this version of muscle\"), so true is rejected; treeOrder = false (default) already returns the rows in input order.")] bool stable = false,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        var options = BuildMuscleOptions(type, maxIters, scoreModel, gapOpen, gapExtend, center, distance1, distance2, cluster1, cluster2, root1, root2, sueff, maxTrees, weight1, weight2, objScore, termGaps,
            anchors, anchorSpacing, smoothWindow, smoothScoreCeil, minBestColScore, minSmoothScore) with
        {
            TreeOrder = treeOrder,
            Brenner = brenner,
            Diags1 = diags1,
            Diags2 = diags2,
            DiagLength = diagLength,
            DiagBreak = diagBreak,
            DiagMargin = diagMargin,
            Hydro = hydro,
            HydroFactor = hydroFactor,
            TomHydro = tomHydro,
            GapOpen2 = gapOpen2,
            GapExtend2 = gapExtend2,
            GapAmbig = gapAmbig,
            MaxMb = maxMb,
            MaxHours = maxHours,
            UserMatrix = matrix,
            UserTree = useTree,
            SequenceNames = names,
            ClusterOnly = clusterOnly,
            ComputeWeights = computeWeights,
            Stable = stable,
        };
        var r = WrapNotSupported(() => global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleRun(sequences, options));
        var a = r.Alignment;
        return new MuscleRunResultDto(a.AlignedSequences, a.Consensus, a.TotalScore, a.ExactTotalScore, r.Names.ToArray(), r.OutputOrder.ToArray(), r.Tree1, r.Tree2, r.DistanceMatrix1, r.DistanceMatrix2, r.WeightsFile, r.ReferenceBehaviourUndefined);
    }

    [McpServerTool(Name = "muscle_msa_command", Title = "MSA — MUSCLE 3.8 command lines on alignments (-profile, -refine, -spscore, -ppscore, -maketree, -refinew, -sw)", ReadOnly = true)]
    [Description("The other command lines of MUSCLE 3.8.1551 that work on existing alignments, ported from the source: mode 'profile' (muscle -profile -in1 a -in2 b: profile-profile alignment of two alignments, rows of alignment followed by those of alignment2), 'refine' (-refine: maxIters rounds of restricted-partition refinement of an alignment, the program's default is 8), 'spscore' (-spscore: the sum-of-pairs objective score of an alignment, 'SP=%.4g'), 'ppscore' (-ppscore: the profile-profile score of two alignments of equal length; nucleotides only), 'maketree' (-maketree: the guide tree of an alignment as a Newick file text; the program never parses -distance2 in this mode, the distance is always pctidkimura), 'refinew' (-refinew: every window of refineWindow columns re-aligned from scratch with the full pipeline; nucleotides only), 'sw' (-sw: the local Smith-Waterman alignment of two profiles, residues outside the local alignment in lower case and padded with '.'; nucleotides only; needs distance1 pctidkimura when a profile has two or more sequences). For proteins the program never initialises the score matrix in ppscore / refinew / sw and crashes, so those modes are rejected for proteins; mode 'profdb' (-profdb) is always rejected: the program never initialises the alphabet there and crashes. The sequence weights are weight1 (default ClustalW weights of a guide tree built from the alignment with cluster2 / distance2 / root1 or root2). VERIFICATION STATUS: implemented from the program's source and verified against the MUSCLE 3.8.1551 binary on the second Docker round (committed oracle muscle3_r2_oracle.tsv: rows, trees, scores and refusals equal on every recorded set; protein ppscore / sw / refinew and profdb are refused because the program crashes).")]
    public static MuscleCommandResultDto MuscleMsaCommand(
        [Description("Mode: 'profile', 'refine', 'spscore', 'ppscore', 'maketree', 'refinew', 'sw' or 'profdb' (always rejected, the program crashes).")] string mode,
        [Description("The (first) alignment: equal-length rows, '-' = gap.")] string[] alignment,
        [Description("The second alignment (profile, ppscore, sw).")] string[]? alignment2 = null,
        [Description("'auto' (MUSCLE's guess from the alignment), 'protein', 'dna' or 'rna'.")] string type = "auto",
        [Description("MUSCLE -maxiters for refine / refinew (default 8, the program's).")] int maxIters = 8,
        [Description("'default', 'le', 'sp', 'sv', 'spn' (profile-profile score).")] string scoreModel = "default",
        [Description("MUSCLE -gapopen.")] double? gapOpen = null,
        [Description("MUSCLE -gapextend.")] double? gapExtend = null,
        [Description("MUSCLE -center.")] double? center = null,
        [Description("MUSCLE -distance1 (tree of the sw profiles; also the first tree of refinew).")] string distance1 = "default",
        [Description("MUSCLE -distance2 (guide tree of an alignment): 'default' (pctidkimura), 'pctidlog', 'edit', 'scoredist'.")] string distance2 = "default",
        [Description("MUSCLE -cluster1.")] string cluster1 = "upgmb",
        [Description("MUSCLE -cluster2 (guide tree of an alignment): 'upgmb', 'upgma', 'upgmamin', 'upgmamax', 'neighborjoining'.")] string cluster2 = "upgmb",
        [Description("MUSCLE -root1 (profile / ppscore / sw trees).")] string root1 = "pseudo",
        [Description("MUSCLE -root2 (refine / spscore / maketree tree).")] string root2 = "pseudo",
        [Description("MUSCLE -weight1 (sequence weights): 'clustalw' (default), 'none', 'henikoff', 'henikoffpb', 'gsc', 'threeway'.")] string weight1 = "clustalw",
        [Description("MUSCLE -weight2.")] string weight2 = "clustalw",
        [Description("MUSCLE -objscore (refinement objective).")] string objScore = "spm",
        [Description("MUSCLE -termgaps.")] string termGaps = "half",
        [Description("MUSCLE -anchors (true) / -noanchors (false).")] bool anchors = true,
        [Description("MUSCLE -refinewindow (refinew, default 200).")] int refineWindow = 200,
        [Description("MUSCLE -fromwindow (refinew).")] int fromWindow = 0,
        [Description("MUSCLE -towindow (refinew; 0 = the last window).")] int toWindow = 0,
        [Description("MUSCLE -windowoffset (refinew).")] int windowOffset = 0,
        [Description("FASTA labels of the rows (default s0, s1, ...), the leaf names of the maketree tree.")] string[]? names = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        var options = BuildMuscleOptions(type, maxIters, scoreModel, gapOpen, gapExtend, center, distance1, distance2, cluster1, cluster2, root1, root2, 0.1f, 1, weight1, weight2, objScore, termGaps,
            anchors, 32, 7, null, null, null) with
        {
            RefineWindow = refineWindow,
            FromWindow = fromWindow,
            ToWindow = toWindow,
            WindowOffset = windowOffset,
            SequenceNames = names,
        };
        if (alignment == null || alignment.Length == 0)
            throw new ArgumentException("alignment must contain at least one row.", nameof(alignment));
        string[] Second() => alignment2 is { Length: > 0 } ? alignment2 : throw new ArgumentException("alignment2 is required for this mode.");
        switch ((mode ?? "").Trim().ToLowerInvariant())
        {
            case "profile":
                return new MuscleCommandResultDto(global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleProfileAlign(alignment, Second(), options), null, null);
            case "refine":
                return new MuscleCommandResultDto(global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleRefine(alignment, options), null, null);
            case "spscore":
                return new MuscleCommandResultDto([], global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleScoreAlignment(alignment, options), null);
            case "ppscore":
                return new MuscleCommandResultDto([], WrapNotSupported(() => global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleProfileScore(alignment, Second(), options)), null);
            case "maketree":
                return new MuscleCommandResultDto([], null, global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleGuideTree(alignment, options));
            case "refinew":
                return new MuscleCommandResultDto(WrapNotSupported(() => global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleRefineWindows(alignment, options)), null, null);
            case "sw":
                return new MuscleCommandResultDto(WrapNotSupported(() => global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleLocalAlign(alignment, Second(), options)), null, null);
            case "profdb":
                return new MuscleCommandResultDto(WrapNotSupported(() => global::Seqeron.Genomics.Alignment.SequenceAligner.MuscleProfileDatabase(alignment, Second(), options)), null, null);
            default:
                throw new ArgumentException("mode must be 'profile', 'refine', 'spscore', 'ppscore', 'maketree', 'refinew', 'sw' or 'profdb'.", nameof(mode));
        }
    }

    private static T WrapNotSupported<T>(Func<T> run)
    {
        try
        {
            return run();
        }
        catch (NotSupportedException ex)
        {
            throw new ArgumentException(ex.Message, ex);
        }
    }

    private static global::Seqeron.Genomics.Infrastructure.MuscleOptions BuildMuscleOptions(string? type, int maxIters, string? scoreModel, double? gapOpen, double? gapExtend, double? center,
        string? distance1, string? distance2, string? cluster1, string? cluster2, string? root1, string? root2, float sueff, int maxTrees, string? weight1, string? weight2, string? objScore,
        string? termGaps, bool anchors, int anchorSpacing, int smoothWindow, double? smoothScoreCeil, double? minBestColScore, double? minSmoothScore)
    {
        static T Pick<T>(string? v, string name, string dflt, params (string Key, T Value)[] map)
        {
            string key = (v ?? dflt).Trim().ToLowerInvariant();
            foreach (var (k, value) in map)
                if (k == key)
                    return value;
            throw new ArgumentException($"must be one of: {string.Join(", ", map.Select(m => m.Key))}.", name);
        }

        var cl = new (string, global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod)[]
        {
            ("upgmb", global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod.Upgmb), ("upgma", global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod.Upgma),
            ("upgmamin", global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod.UpgmaMin), ("upgmamax", global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod.UpgmaMax),
            ("neighborjoining", global::Seqeron.Genomics.Infrastructure.MuscleClusterMethod.NeighborJoining),
        };
        var roots = new (string, global::Seqeron.Genomics.Infrastructure.MuscleRoot)[]
        {
            ("pseudo", global::Seqeron.Genomics.Infrastructure.MuscleRoot.Pseudo), ("midlongestspan", global::Seqeron.Genomics.Infrastructure.MuscleRoot.MidLongestSpan),
            ("minavgleafdist", global::Seqeron.Genomics.Infrastructure.MuscleRoot.MinAvgLeafDist),
        };
        var weights = new (string, global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight)[]
        {
            ("clustalw", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.ClustalW), ("none", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.None),
            ("henikoff", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.Henikoff), ("henikoffpb", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.HenikoffPb),
            ("gsc", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.Gsc), ("threeway", global::Seqeron.Genomics.Infrastructure.MuscleSeqWeight.ThreeWay),
        };
        var distances = new (string, global::Seqeron.Genomics.Infrastructure.MuscleDistance)[]
        {
            ("default", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Default), ("kmer6_6", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Kmer6_6),
            ("kmer4_6", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Kmer4_6), ("kmer20_3", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Kmer20_3),
            ("kmer20_4", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Kmer20_4), ("kbit20_3", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Kbit20_3),
            ("pctidkimura", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PctIdKimura), ("pctid_kimura", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PctIdKimura),
            ("pctidlog", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PctIdLog), ("pctid_log", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PctIdLog),
            ("pwkimura", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PwKimura), ("pwscoredist", global::Seqeron.Genomics.Infrastructure.MuscleDistance.PwScoreDist),
            ("scoredist", global::Seqeron.Genomics.Infrastructure.MuscleDistance.ScoreDist), ("edit", global::Seqeron.Genomics.Infrastructure.MuscleDistance.Edit),
        };
        return new global::Seqeron.Genomics.Infrastructure.MuscleOptions
        {
            SequenceType = Pick(type, nameof(type), "auto", ("auto", global::Seqeron.Genomics.Infrastructure.MuscleSequenceType.Auto), ("protein", global::Seqeron.Genomics.Infrastructure.MuscleSequenceType.Protein),
                ("dna", global::Seqeron.Genomics.Infrastructure.MuscleSequenceType.Dna), ("rna", global::Seqeron.Genomics.Infrastructure.MuscleSequenceType.Rna)),
            MaxIterations = maxIters,
            ScoreModel = Pick(scoreModel, nameof(scoreModel), "default", ("default", global::Seqeron.Genomics.Infrastructure.MuscleScoreModel.Default), ("le", global::Seqeron.Genomics.Infrastructure.MuscleScoreModel.LogExpectation),
                ("sp", global::Seqeron.Genomics.Infrastructure.MuscleScoreModel.SumOfPairs), ("sv", global::Seqeron.Genomics.Infrastructure.MuscleScoreModel.SumOfPairsVtml),
                ("spn", global::Seqeron.Genomics.Infrastructure.MuscleScoreModel.SumOfPairsNucleotide)),
            GapOpen = gapOpen,
            GapExtend = gapExtend,
            Center = center,
            Distance1 = Pick(distance1, nameof(distance1), "default", distances),
            Distance2 = Pick(distance2, nameof(distance2), "default", distances),
            Cluster1 = Pick(cluster1, nameof(cluster1), "upgmb", cl),
            Cluster2 = Pick(cluster2, nameof(cluster2), "upgmb", cl),
            Root1 = Pick(root1, nameof(root1), "pseudo", roots),
            Root2 = Pick(root2, nameof(root2), "pseudo", roots),
            Sueff = sueff,
            MaxTrees = maxTrees,
            Weight1 = Pick(weight1, nameof(weight1), "clustalw", weights),
            Weight2 = Pick(weight2, nameof(weight2), "clustalw", weights),
            ObjectiveScore = Pick(objScore, nameof(objScore), "spm", ("spm", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Spm), ("sp", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Sp),
                ("dp", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Dp), ("xp", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Xp), ("ps", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Ps),
                ("spf", global::Seqeron.Genomics.Infrastructure.MuscleObjectiveScore.Spf)),
            TermGaps = Pick(termGaps, nameof(termGaps), "half", ("half", global::Seqeron.Genomics.Infrastructure.MuscleTermGaps.Half), ("full", global::Seqeron.Genomics.Infrastructure.MuscleTermGaps.Full),
                ("ext", global::Seqeron.Genomics.Infrastructure.MuscleTermGaps.Ext)),
            Anchors = anchors,
            AnchorSpacing = anchorSpacing,
            SmoothWindow = smoothWindow,
            SmoothScoreCeil = smoothScoreCeil,
            MinBestColScore = minBestColScore,
            MinSmoothScore = minSmoothScore,
        };
    }

    #endregion

    #region ApproximateMatcher

    [McpServerTool(Name = "find_with_mismatches", Title = "Approximate — Find with Mismatches (Hamming)", ReadOnly = true)]
    [Description("Finds all occurrences of pattern inside sequence allowing up to maxMismatches substitutions (Hamming-style, fixed-length window). Reports each match position, matched substring, mismatch count, and 0-based mismatch positions.")]
    public static ApproximateMatchListResult FindWithMismatches(
        [Description("Sequence to search in.")] string sequence,
        [Description("Pattern to find.")] string pattern,
        [Description("Maximum number of allowed mismatches (>= 0).")] int maxMismatches)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (string.IsNullOrEmpty(pattern))
            throw new ArgumentException("Pattern cannot be null or empty.", nameof(pattern));
        if (maxMismatches < 0)
            throw new ArgumentOutOfRangeException(nameof(maxMismatches), "maxMismatches must be >= 0.");

        var items = new List<ApproximateMatchDto>();
        foreach (var m in global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindWithMismatches(
            sequence, pattern, maxMismatches))
        {
            items.Add(ToApproximateMatchDto(m));
        }
        return new ApproximateMatchListResult(items.ToArray());
    }

    [McpServerTool(Name = "find_with_edits", Title = "Approximate — Find with Edits (Levenshtein)", ReadOnly = true)]
    [Description("Finds all approximate matches of pattern in sequence allowing up to maxEdits Levenshtein edits (insertions, deletions, substitutions) with variable-length sliding windows of length pattern.Length ± maxEdits.")]
    public static ApproximateMatchListResult FindWithEdits(
        [Description("Sequence to search in.")] string sequence,
        [Description("Pattern to find.")] string pattern,
        [Description("Maximum allowed edit distance (>= 0).")] int maxEdits)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (string.IsNullOrEmpty(pattern))
            throw new ArgumentException("Pattern cannot be null or empty.", nameof(pattern));
        if (maxEdits < 0)
            throw new ArgumentOutOfRangeException(nameof(maxEdits), "maxEdits must be >= 0.");

        var items = new List<ApproximateMatchDto>();
        foreach (var m in global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindWithEdits(
            sequence, pattern, maxEdits))
        {
            items.Add(ToApproximateMatchDto(m));
        }
        return new ApproximateMatchListResult(items.ToArray());
    }

    [McpServerTool(Name = "find_edit_end_positions", Title = "Approximate — Edit End Positions (Sellers)", ReadOnly = true)]
    [Description("Sellers (1980) k-differences search: reports every 0-based end position j in sequence at which some substring ending at j is within maxEdits Levenshtein edits of pattern, with that minimum distance (case-insensitive; Myers bit-parallel engine). Ordered by increasing end position. Optional insertionCost/deletionCost/substitutionCost (default 1) switch to the weighted Sellers DP (pattern = s1, text window = s2, rapidfuzz weights convention); maxEdits is then the maximum weighted cost.")]
    public static EditEndPositionsResult FindEditEndPositions(
        [Description("Sequence to search in.")] string sequence,
        [Description("Pattern to find.")] string pattern,
        [Description("Maximum allowed edit distance (>= 0); the maximum weighted cost when costs are given.")] int maxEdits,
        [Description("Cost of a text character absent from the pattern (insertion into the pattern, >= 0; default 1).")] int insertionCost = 1,
        [Description("Cost of a pattern character absent from the text (deletion from the pattern, >= 0; default 1).")] int deletionCost = 1,
        [Description("Cost of a substitution (>= 0; default 1).")] int substitutionCost = 1)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (string.IsNullOrEmpty(pattern))
            throw new ArgumentException("Pattern cannot be null or empty.", nameof(pattern));
        if (maxEdits < 0)
            throw new ArgumentOutOfRangeException(nameof(maxEdits), "maxEdits must be >= 0.");

        var costs = ToEditCosts(insertionCost, deletionCost, substitutionCost);
        var positions = costs == global::Seqeron.Genomics.Alignment.EditCosts.Unit
            ? global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindEditEndPositions(sequence, pattern, maxEdits)
            : global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindEditEndPositions(sequence, pattern, maxEdits, costs);
        var items = positions
            .Select(e => new EditEndPositionItem(e.EndPosition, e.Distance))
            .ToArray();
        return new EditEndPositionsResult(items);
    }

    [McpServerTool(Name = "edit_alignment", Title = "Approximate — Edit (Levenshtein) Alignment", ReadOnly = true)]
    [Description("Optimal global unit-cost (Levenshtein) alignment of query against target in edlib's convention: operations '=' match, 'X' mismatch, 'I' query character absent from the target, 'D' target character absent from the query; returns the distance, extended and standard CIGAR, gapped strings and substitution positions. Case-sensitive. linearSpace=true uses Hirschberg's O(m+n)-space algorithm (same distance, possibly a different co-optimal path). Optional insertionCost/deletionCost/substitutionCost (default 1) give a weighted alignment with rapidfuzz Levenshtein weights semantics (query = s1, target = s2: 'D' costs insertionCost, 'I' deletionCost, 'X' substitutionCost); distance is then the weighted cost.")]
    public static EditAlignmentDto EditAlignment(
        [Description("Query sequence (alignment rows).")] string query,
        [Description("Target sequence (alignment columns).")] string target,
        [Description("Use Hirschberg's linear-space algorithm instead of the full-matrix diagonal-first traceback (default false).")] bool linearSpace = false,
        [Description("Cost of inserting a target character, i.e. a 'D' column (>= 0; default 1).")] int insertionCost = 1,
        [Description("Cost of deleting a query character, i.e. an 'I' column (>= 0; default 1).")] int deletionCost = 1,
        [Description("Cost of a substitution, i.e. an 'X' column (>= 0; default 1).")] int substitutionCost = 1)
    {
        if (string.IsNullOrEmpty(query))
            throw new ArgumentException("Query cannot be null or empty.", nameof(query));
        if (string.IsNullOrEmpty(target))
            throw new ArgumentException("Target cannot be null or empty.", nameof(target));

        var costs = ToEditCosts(insertionCost, deletionCost, substitutionCost);
        bool unit = costs == global::Seqeron.Genomics.Alignment.EditCosts.Unit;
        var a = (linearSpace, unit) switch
        {
            (true, true) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetEditAlignmentLinearSpace(query, target),
            (false, true) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetEditAlignment(query, target),
            (true, false) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetEditAlignmentLinearSpace(query, target, costs),
            (false, false) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetEditAlignment(query, target, costs),
        };
        return new EditAlignmentDto(
            a.Distance, a.Operations, a.Cigar, a.StandardCigar,
            a.AlignedQuery, a.AlignedTarget, a.SubstitutionPositions.ToArray(), a.HasIndels);
    }

    private static global::Seqeron.Genomics.Alignment.EditCosts ToEditCosts(int insertionCost, int deletionCost, int substitutionCost)
    {
        if (insertionCost < 0)
            throw new ArgumentOutOfRangeException(nameof(insertionCost), "insertionCost must be >= 0.");
        if (deletionCost < 0)
            throw new ArgumentOutOfRangeException(nameof(deletionCost), "deletionCost must be >= 0.");
        if (substitutionCost < 0)
            throw new ArgumentOutOfRangeException(nameof(substitutionCost), "substitutionCost must be >= 0.");
        return new global::Seqeron.Genomics.Alignment.EditCosts(insertionCost, deletionCost, substitutionCost);
    }

    [McpServerTool(Name = "damerau_levenshtein_distance", Title = "Approximate — Damerau–Levenshtein Distance", ReadOnly = true)]
    [Description("Edit distance with adjacent transpositions. variant 'unrestricted' (default) is the true Damerau–Levenshtein metric (Lowrance & Wagner 1975; DL(CA,ABC)=2); 'osa' is the optimal string alignment (restricted) distance where no substring is edited twice (OSA(CA,ABC)=3). Case-sensitive. Optional insertionCost/deletionCost/substitutionCost/transpositionCost (default 1) give the weighted distance (sequence1 = s1 transformed into sequence2: insertion adds a sequence2 character, deletion removes a sequence1 character); 'unrestricted' requires 2*transpositionCost >= insertionCost + deletionCost (Lowrance-Wagner exactness condition).")]
    public static DamerauDistanceResult DamerauLevenshteinDistance(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("'unrestricted' (true Damerau–Levenshtein, default) or 'osa' (optimal string alignment).")] string variant = "unrestricted",
        [Description("Cost of inserting a sequence2 character (>= 0; default 1).")] int insertionCost = 1,
        [Description("Cost of deleting a sequence1 character (>= 0; default 1).")] int deletionCost = 1,
        [Description("Cost of a substitution (>= 0; default 1).")] int substitutionCost = 1,
        [Description("Cost of swapping two adjacent characters (>= 0; default 1; 'unrestricted' needs 2*transpositionCost >= insertionCost + deletionCost).")] int transpositionCost = 1)
    {
        if (string.IsNullOrEmpty(sequence1))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence1));
        if (string.IsNullOrEmpty(sequence2))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence2));

        string v = ParseDamerauVariant(variant);
        var costs = ToDamerauCosts(insertionCost, deletionCost, substitutionCost, transpositionCost, v);
        bool unit = costs == global::Seqeron.Genomics.Alignment.DamerauCosts.Unit;
        int distance = (v, unit) switch
        {
            ("unrestricted", true) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.DamerauLevenshteinDistance(sequence1, sequence2),
            ("unrestricted", false) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.DamerauLevenshteinDistance(sequence1, sequence2, costs),
            (_, true) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.OptimalStringAlignmentDistance(sequence1, sequence2),
            (_, false) => global::Seqeron.Genomics.Alignment.ApproximateMatcher.OptimalStringAlignmentDistance(sequence1, sequence2, costs),
        };
        return new DamerauDistanceResult(distance, v);
    }

    [McpServerTool(Name = "damerau_alignment", Title = "Approximate — Damerau–Levenshtein Alignment (Edit Script)", ReadOnly = true)]
    [Description("Optimal transposition-aware edit script turning sequence1 into sequence2 (Lowrance & Wagner 1975 trace). variant 'unrestricted' (default, true Damerau–Levenshtein: a transposition block a_k..a_i -> b_l..b_j deletes the characters between the swapped pair and inserts b_(l+1..j-1) between them) or 'osa' (adjacent swaps only). Returns the distance (summed cost), a compact script ('=' match, 'X' substitution, 'I' sequence1 character deleted, 'D' sequence2 character inserted, 'T' transposition followed by one 'i' per character deleted and one 'd' per character inserted inside the block) and the operations with 0-based positions and costs. Optional weighted costs as in damerau_levenshtein_distance. Case-sensitive. O(m*n) time and space.")]
    public static DamerauAlignmentDto DamerauAlignment(
        [Description("Source sequence (s1).")] string sequence1,
        [Description("Target sequence (s2).")] string sequence2,
        [Description("'unrestricted' (true Damerau–Levenshtein, default) or 'osa' (optimal string alignment).")] string variant = "unrestricted",
        [Description("Cost of inserting a sequence2 character (>= 0; default 1).")] int insertionCost = 1,
        [Description("Cost of deleting a sequence1 character (>= 0; default 1).")] int deletionCost = 1,
        [Description("Cost of a substitution (>= 0; default 1).")] int substitutionCost = 1,
        [Description("Cost of swapping two adjacent characters (>= 0; default 1; 'unrestricted' needs 2*transpositionCost >= insertionCost + deletionCost).")] int transpositionCost = 1)
    {
        if (string.IsNullOrEmpty(sequence1))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence1));
        if (string.IsNullOrEmpty(sequence2))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence2));

        string v = ParseDamerauVariant(variant);
        var costs = ToDamerauCosts(insertionCost, deletionCost, substitutionCost, transpositionCost, v);
        var a = v == "unrestricted"
            ? global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetDamerauLevenshteinAlignment(sequence1, sequence2, costs)
            : global::Seqeron.Genomics.Alignment.ApproximateMatcher.GetOptimalStringAlignment(sequence1, sequence2, costs);
        var ops = a.Operations
            .Select(o => new DamerauOperationDto(
                o.Kind.ToString().ToLowerInvariant(), o.SourcePosition, o.SourceLength, o.TargetPosition, o.TargetLength, o.Cost))
            .ToArray();
        return new DamerauAlignmentDto(a.Distance, v, a.Script, a.TranspositionCount, ops);
    }

    private static string ParseDamerauVariant(string variant)
    {
        string v = (variant ?? string.Empty).Trim().ToLowerInvariant();
        if (v != "unrestricted" && v != "osa")
            throw new ArgumentException("Variant must be 'unrestricted' or 'osa'.", nameof(variant));
        return v;
    }

    private static global::Seqeron.Genomics.Alignment.DamerauCosts ToDamerauCosts(
        int insertionCost, int deletionCost, int substitutionCost, int transpositionCost, string variant)
    {
        var edit = ToEditCosts(insertionCost, deletionCost, substitutionCost);
        if (transpositionCost < 0)
            throw new ArgumentOutOfRangeException(nameof(transpositionCost), "transpositionCost must be >= 0.");
        if (variant == "unrestricted" && 2L * transpositionCost < (long)insertionCost + deletionCost)
            throw new ArgumentException(
                "variant 'unrestricted' requires 2*transpositionCost >= insertionCost + deletionCost (Lowrance & Wagner 1975); use variant 'osa'.",
                nameof(transpositionCost));
        return new global::Seqeron.Genomics.Alignment.DamerauCosts(edit, transpositionCost);
    }

    [McpServerTool(Name = "find_best_match", Title = "Approximate — Find Best (Minimum Hamming)", ReadOnly = true)]
    [Description("Returns the single best (minimum-Hamming-distance) fixed-length window of pattern inside sequence. Stops early on perfect (distance=0) match.")]
    public static FindBestMatchResult FindBestMatch(
        [Description("Sequence to search in.")] string sequence,
        [Description("Pattern to find.")] string pattern)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (string.IsNullOrEmpty(pattern))
            throw new ArgumentException("Pattern cannot be null or empty.", nameof(pattern));

        var m = global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindBestMatch(
            sequence, pattern);
        if (m is null)
            return new FindBestMatchResult(null);
        return new FindBestMatchResult(ToApproximateMatchDto(m.Value));
    }

    [McpServerTool(Name = "frequent_kmers_with_mismatches", Title = "K-mers — Frequent with Mismatches", ReadOnly = true)]
    [Description("Finds the most-frequent k-mers within sequence allowing up to d mismatches (counts each k-mer plus all its DNA neighbors at Hamming distance ≤ d). Returns all k-mers tied for the maximum count.")]
    public static FrequentKmersResult FrequentKmersWithMismatches(
        [Description("Sequence to analyze.")] string sequence,
        [Description("K-mer length (> 0).")] int k,
        [Description("Maximum mismatches in neighborhood (>= 0).")] int d)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (k <= 0)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be > 0.");
        if (d < 0)
            throw new ArgumentOutOfRangeException(nameof(d), "d must be >= 0.");

        var items = new List<FrequentKmerItem>();
        foreach (var t in global::Seqeron.Genomics.Alignment.ApproximateMatcher.FindFrequentKmersWithMismatches(
            sequence, k, d))
        {
            items.Add(new FrequentKmerItem(t.Kmer, t.Count));
        }
        return new FrequentKmersResult(items.ToArray());
    }

    [McpServerTool(Name = "frequent_kmers_with_mismatches_and_revcomp", Title = "K-mers — Frequent with Mismatches + Reverse Complements", ReadOnly = true)]
    [Description("Frequent words with mismatches and reverse complements (ROSALIND BA1J): all DNA k-mers P maximising Count_d(sequence, P) + Count_d(sequence, reverseComplement(P)), ties included; the set is closed under reverse complement. Items sorted by k-mer (ordinal).")]
    public static FrequentKmersResult FrequentKmersWithMismatchesAndRevcomp(
        [Description("Sequence to analyze.")] string sequence,
        [Description("K-mer length (> 0).")] int k,
        [Description("Maximum mismatches in neighborhood (>= 0).")] int d)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence cannot be null or empty.", nameof(sequence));
        if (k <= 0)
            throw new ArgumentOutOfRangeException(nameof(k), "k must be > 0.");
        if (d < 0)
            throw new ArgumentOutOfRangeException(nameof(d), "d must be >= 0.");

        // The library leaves the order unspecified; sort for a deterministic tool output.
        var items = global::Seqeron.Genomics.Alignment.ApproximateMatcher
            .FindFrequentKmersWithMismatchesAndReverseComplements(sequence, k, d)
            .OrderBy(t => t.Kmer, StringComparer.Ordinal)
            .Select(t => new FrequentKmerItem(t.Kmer, t.Count))
            .ToArray();
        return new FrequentKmersResult(items);
    }

    #endregion

    #region SequenceAssembler

    private const int SourceOlcMinOverlap = global::Seqeron.Genomics.Alignment.SequenceAssembler.OlcDefaultMinOverlap;
    private const double SourceOlcMinIdentity = global::Seqeron.Genomics.Alignment.SequenceAssembler.OlcDefaultMinIdentity;
    private const int SourceOlcMinContigLength = global::Seqeron.Genomics.Alignment.SequenceAssembler.OlcDefaultMinContigLength;
    private const int SourceDbgKmerSize = global::Seqeron.Genomics.Alignment.SequenceAssembler.DeBruijnDefaultKmerSize;
    private const int SourceIdbaMinContigLength = global::Seqeron.Genomics.Alignment.SequenceAssembler.IdbaDefaultMinContigLength;

    [McpServerTool(Name = "assemble_olc", Title = "Assembly — Overlap-Layout-Consensus", ReadOnly = true)]
    [Description("Assembles input reads into contigs using the overlap–layout–consensus approach: detects pairwise suffix–prefix overlaps above thresholds (seed-prefiltered, output identical to the all-pairs scan), builds the overlap graph, lays out contigs (GREEDY, Blum et al. 1994), takes the per-column majority consensus, and reports N50 / longest / total length. Single-strand shortest-common-superstring model by default; set includeReverseComplement = true for double-stranded reads (Myers 2005 bidirected string graph: both orientations of every read are nodes, an edge is consumed with its twin, each contig/reverse-complement pair is reported once). Overlaps are ungapped (Hamming) by default; allowIndels = true builds the overlap graph from affine-gap suffix/prefix overlap alignments (ABySS alignOverlap scoring: match 5, mismatch -4, gap open -12, gap extend -4; an overlap needs matches >= minOverlap and matches/columns >= minIdentity, edges are taken by descending matches) and takes the consensus of a multiple alignment glued from the pairwise alignments of consecutive reads (all pairs are aligned, O(N^2 L^2)). Opt-in pruneTips removes error-induced dead-end branches before the layout (SGA SGTrimVisitor rule on the transitively reduced overlap graph: units with no edge at one end shorter than minTipLength, default 300, up to tipRounds rounds); off by default (greedy_scs has no pruning).")]
    public static AssemblyResultDto AssembleOlc(
        [Description("Input sequence reads.")] string[] reads,
        [Description("Minimum overlap length to accept (bp). Default 20: a Seqeron convenience (= ABySS MergeContigs minOverlap); the OLC reference (GREEDY, Langmead greedy_scs) has no minimum.")] int minOverlap = SourceOlcMinOverlap,
        [Description("Minimum identity ratio for an overlap to be accepted (0.0-1.0). Default 0.9: a Seqeron convenience (= ABySS MergeContigs minIdentity); the OLC reference has none.")] double minIdentity = SourceOlcMinIdentity,
        [Description("K-mer size (unused by OLC path; part of shared assembly parameters).")] int kmerSize = 31,
        [Description("Minimum contig length to keep (bp). Default 100: a Seqeron convenience; the OLC reference has none.")] int minContigLength = SourceOlcMinContigLength,
        [Description("Treat reads as double-stranded DNA (Myers 2005 bidirected overlap graph): overlaps between a read and the reverse complement of another join into one contig; each contig/reverse-complement pair is reported once (as the smaller string). Default false = single-strand GREEDY shortest-common-superstring model (Blum 1994).")] bool includeReverseComplement = false,
        [Description("Allow insertions/deletions in overlaps (affine-gap overlap alignment, gapped multiple-alignment consensus). Default false = ungapped Hamming overlaps.")] bool allowIndels = false,
        [Description("allowIndels only: score of a compatible column (default 5, ABySS).")] double? matchScore = null,
        [Description("allowIndels only: score of an incompatible column (default -4, ABySS).")] double? mismatchScore = null,
        [Description("allowIndels only: score of the first column of a gap, <= 0 (default -12, ABySS).")] double? gapOpen = null,
        [Description("allowIndels only: score of each further gap column, <= 0 (default -4, ABySS).")] double? gapExtend = null,
        [Description("Opt-in terminal-branch (tip) pruning before the greedy layout (Langmead OLC notes p.26: error-induced dead-end branches should be pruned; precise rule = SGA SGTrimVisitor on the transitively reduced overlap graph, Myers 2005). Default false: the OLC reference (greedy_scs) has no pruning.")] bool pruneTips = false,
        [Description("pruneTips only: a unit with a dead end shorter than this many bases is removed (SGA assemble -l, default 300).")] int minTipLength = global::Seqeron.Genomics.Alignment.SequenceAssembler.OlcDefaultTipLength,
        [Description("pruneTips only: maximum tip-removal rounds (SGA assemble -x, default 10).")] int tipRounds = global::Seqeron.Genomics.Alignment.SequenceAssembler.OlcDefaultTipRounds)
    {
        var scoring = BuildOverlapScoring(matchScore, mismatchScore, gapOpen, gapExtend);
        if (scoring is not null && !allowIndels)
            throw new ArgumentException("The overlap scoring options apply only with allowIndels = true.", nameof(allowIndels));
        var p = new global::Seqeron.Genomics.Alignment.SequenceAssembler.AssemblyParameters(
            minOverlap, minIdentity, kmerSize, minContigLength);
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleOLC(
            reads ?? Array.Empty<string>(), p, includeReverseComplement, allowIndels, scoring, pruneTips, minTipLength, tipRounds);
        return ToAssemblyDto(r);
    }

    [McpServerTool(Name = "estimate_idba_insert_distance", Title = "Assembly — IDBA-UD insert-size estimate", ReadOnly = true)]
    [Description("idba_ud EstimateDistance: aligns mate pairs (read 2i, read 2i + 1) to the contigs with IDBA's HashAligner and reports the mean and standard deviation of the pair distance histogram after the 1 % trim, the number of pairs used and whether idba_ud would accept the library. mean / stdDev are null without a usable pair.")]
    public static IdbaInsertDistanceDto EstimateIdbaInsertDistance(
        [Description("Paired reads, mates adjacent; an odd last read is ignored.")] string[] pairedReads,
        [Description("Contigs the library is aligned to.")] string[] contigs,
        [Description("IDBA --min_contig: shorter contigs are not indexed (default 200).")] int minContigLength = global::Seqeron.Genomics.Alignment.SequenceAssembler.IdbaDefaultMinContigLength)
    {
        ArgumentNullException.ThrowIfNull(pairedReads);
        ArgumentNullException.ThrowIfNull(contigs);
        var e = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateIdbaInsertDistance(pairedReads, contigs, minContigLength);
        return new IdbaInsertDistanceDto(double.IsNaN(e.Mean) ? null : e.Mean, double.IsNaN(e.StdDev) ? null : e.StdDev, e.Pairs, e.IsValid);
    }

    public sealed record IdbaInsertDistanceDto(double? Mean, double? StdDev, int Pairs, bool IsValid);

    [McpServerTool(Name = "velveth_no_hash", Title = "Assembly — velveth -noHash (prepare Sequences)", ReadOnly = true)]
    [Description("velveth -noHash (Velvet 1.2.10): reads the read files and writes the Sequences file (or, with createBinary, CnyUnifiedSeq and CnyUnifiedSeq.names) without hashing the reads, so no Roadmaps file and no k is involved.")]
    public static VelvethNoHashResultDto VelvethNoHash(
        [Description("Read files in command-line order: {contentBase64, format (fasta | fastq | raw | raw.gz | auto), category (0 -short, 1 -shortPaired, 2 -short2, 3 -shortPaired2, 4 -long, 5 -longPaired, 6 -reference), mateBase64 (right file of -separate)}.")] VelvetReadFileDto[] readFiles,
        [Description("velveth -create_binary (default false).")] bool createBinary = false,
        [Description("velveth -strand_specific (stored in the CnyUnifiedSeq header; default false).")] bool strandSpecific = false)
    {
        var files = (readFiles ?? []).Select(ToVelvetReadFile).ToList();
        var set = global::Seqeron.Genomics.Alignment.VelvetReadFiles.Read(files);
        if (!createBinary)
            return new VelvethNoHashResultDto(set.Sequences.Count, set.SequencesFileText(), null);
        var written = global::Seqeron.Genomics.Alignment.VelvetBinarySequences.Write(set, strandSpecific: strandSpecific);
        return new VelvethNoHashResultDto(set.Sequences.Count, null, new VelvetBinaryFilesDto(Convert.ToBase64String(written.Data), written.Names));
    }

    public sealed record VelvethNoHashResultDto(int ReadCount, string? Sequences, VelvetBinaryFilesDto? Binary);

    private static global::Seqeron.Genomics.Alignment.VelvetReadFile ToVelvetReadFile(VelvetReadFileDto f)
    {
        var format = (f.Format ?? "fasta").ToLowerInvariant() switch
        {
            "fasta" or "fasta.gz" => global::Seqeron.Genomics.Alignment.VelvetReadFormat.Fasta,
            "fastq" or "fastq.gz" => global::Seqeron.Genomics.Alignment.VelvetReadFormat.Fastq,
            "raw" => global::Seqeron.Genomics.Alignment.VelvetReadFormat.Raw,
            "raw.gz" => global::Seqeron.Genomics.Alignment.VelvetReadFormat.RawGz,
            "auto" => global::Seqeron.Genomics.Alignment.VelvetReadFormat.Auto,
            _ => throw new ArgumentException($"Unknown read file format '{f.Format}' (fasta, fastq, raw, raw.gz, auto)", nameof(f)),
        };
        if (f.Category is < 0 or > 6)
            throw new ArgumentException("Read file category must be 0 (-short), 1 (-shortPaired), 2, 3 (-short2, -shortPaired2), 4 (-long), 5 (-longPaired) or 6 (-reference)", nameof(f));
        return new(Convert.FromBase64String(f.ContentBase64), format, f.Category, f.MateBase64 is null ? null : Convert.FromBase64String(f.MateBase64));
    }

    [McpServerTool(Name = "sga_preprocess", Title = "Assembly — SGA read preprocessing", ReadOnly = true)]
    [Description("sga preprocess -p 0 (SGA 0.10.15): upper-cases reads, drops reads with an ambiguous base, then optionally hard clips, quality trims (-q, needs qualities), quality filters and dust filters them, runs the primer check (on by default) and drops reads shorter than minLength. Returns the surviving reads with their identifiers, in input order.")]
    public static SgaPreprocessResultDto SgaPreprocess(
        [Description("Input sequence reads.")] string[] reads,
        [Description("Phred+33 quality strings, one per read (needed by qualityTrim / qualityFilter); default none.")] string[]? qualities = null,
        [Description("Read identifiers, one per read; default r0, r1, ...")] string[]? readIds = null,
        [Description("-m/--min-length (default 40).")] int minLength = 40,
        [Description("Primer check (default true); false = --no-primer-check.")] bool primerCheck = true,
        [Description("--dust (default off).")] bool dustFilter = false,
        [Description("--dust-threshold (default 4.0): a dust score at or above it drops the read.")] double dustThreshold = 4.0,
        [Description("-q/--quality-trim (default 0 = off).")] int qualityTrim = 0,
        [Description("-f/--quality-filter: drop a read with more bases of Phred <= 3 than this (default -1 = off).")] int qualityFilter = -1,
        [Description("-h/--hard-clip (default 0 = off).")] int hardClip = 0)
    {
        reads ??= Array.Empty<string>();
        if (qualities is not null && qualities.Length != reads.Length)
            throw new ArgumentException("qualities needs one string per read.", nameof(qualities));
        if (readIds is not null && readIds.Length != reads.Length)
            throw new ArgumentException("readIds needs one id per read.", nameof(readIds));
        var input = reads.Select((r, i) => new global::Seqeron.Genomics.Alignment.SgaRead(readIds?[i] ?? "r" + i.ToString(System.Globalization.CultureInfo.InvariantCulture), r)
        {
            Quality = qualities?[i],
        }).ToList();
        var kept = global::Seqeron.Genomics.Alignment.SequenceAssembler.SgaPreprocess(input, new global::Seqeron.Genomics.Alignment.SgaPreprocessOptions
        {
            MinLength = minLength, PrimerCheck = primerCheck, DustFilter = dustFilter, DustThreshold = dustThreshold,
            QualityTrim = qualityTrim, QualityFilter = qualityFilter, HardClip = hardClip,
        });
        return new SgaPreprocessResultDto(
            kept.Select(r => r.Id).ToArray(), kept.Select(r => r.Sequence).ToArray(),
            qualities is null ? null : kept.Select(r => r.Quality ?? string.Empty).ToArray(), reads.Length - kept.Count);
    }

    public sealed record SgaPreprocessResultDto(string[] ReadIds, string[] Reads, string[]? Qualities, int Discarded);

    [McpServerTool(Name = "assemble_string_graph", Title = "Assembly — String Graph (Myers)", ReadOnly = true)]
    [Description("Default layout 'sga' (double-stranded, ungapped): the real SGA pipeline from reads to contigs, byte for byte the output of sga preprocess -p 0, sga index, sga overlap -m (minOverlap) -e (1 - minIdentity) and sga assemble 0.10.15 (-x tipRounds, -l minTipLength, -b bubbleRounds, -d/-g/--max-indel, -r, --max-edges; reads shorter than 40 bases, with an ambiguous base or starting like a Sanger PCR-free primer (primerCheck) are dropped as sga preprocess does; dustFilter = --dust): contigs in -contigs.fa order on the SGA strand with contig-N ids and the -variants.fa text; where the real sga overlap exits on a substring read (\"run sga rmdup\") the duplicate / substring reads are removed first (sga filter duplicate check) and the overlap step runs again; a bubble whose branches tie in coverage (or with three or more branches) depends on heap-address order in the real program (std::set of search-node pointers) and follows the creation order here. Layout 'compact-unitig' (single-strand graphs, allowIndels, or on request) is the earlier route: Assembles reads with a string graph (Myers 2005; SGA, Simpson & Durbin 2012): removes contained reads, builds the overlap graph of dovetail edges with overhang lengths from the same overlap detection as assemble_olc (ungapped, or affine-gap with allowIndels), removes transitive edges with Myers' Algorithm 1 (fuzz, SGA default 10), removes short dead-end unitigs (tips shorter than minTipLength, SGA default 300; 0 = off) and bubbles (SGA SGSmoothingVisitor with the SGSearch breadth-first walk search: any set of walks from a node that converge on one node, at most maxBubbleWalks of them, each within maxBubbleDistance bases; the best-covered branch is kept when the others are within the divergence / gap-divergence / indel limits; the indel limit is SGA's cumulative gap length unless cumulativeIndelLength = false), optionally resolves small repeats (SGSmallRepeatResolveVisitor, smallRepeatResolveLength > 0, SGA --resolve-small), caps the edges per read (SGA --max-edges 128: reads above the cap become super repeats and lose all edges), and lays out the unbranched paths (unitigs) with the majority-vote consensus. Double-stranded by default (both orientations of every read are nodes; an edge and its twin are removed together; each contig/reverse-complement pair is reported once). Branch nodes (repeats longer than the reads) end unitigs, so no read is placed by guessing. Optionally detects overlaps with SGA's own FM-index search (overlapMethod = fm-index; same edges as the suffix array with identity 1.0 or fmIrreducibleOnly = false, so a performance choice) and removes duplicate edges as SGA's loader does (SGDuplicateVisitor). Reports the contigs, N50 / longest / total length, the sizes of the stages and SGA's graph-statistics lines (input and final graph).")]
    public static StringGraphResultDto AssembleStringGraph(
        [Description("Input sequence reads.")] string[] reads,
        [Description("Minimum overlap length to accept (bp). Default null = 45, SGA overlap -m (DEFAULT_MIN_OVERLAP).")] int? minOverlap = null,
        [Description("Minimum identity ratio for an overlap (and for containment) (0.0-1.0). Default null = 1.0 (exact), SGA overlap -e 0; lower it (e.g. 0.95 = -e 0.05) for approximate overlaps.")] double? minIdentity = null,
        [Description("Minimum contig length to keep (bp). Default null = 0: sga assemble exports every unitig.")] int? minContigLength = null,
        [Description("Treat reads as double-stranded DNA (default true): both orientations of every read are nodes. False = single-strand graph.")] bool includeReverseComplement = true,
        [Description("Allow insertions/deletions in overlaps (affine-gap overlap alignment, gapped layout consensus). Default false = ungapped Hamming overlaps.")] bool allowIndels = false,
        [Description("allowIndels only: score of a compatible column (default 5, ABySS).")] double? matchScore = null,
        [Description("allowIndels only: score of an incompatible column (default -4, ABySS).")] double? mismatchScore = null,
        [Description("allowIndels only: score of the first column of a gap, <= 0 (default -12, ABySS).")] double? gapOpen = null,
        [Description("allowIndels only: score of each further gap column, <= 0 (default -4, ABySS).")] double? gapExtend = null,
        [Description("Fuzz of Myers' transitive reduction (SGA FUZZ = 10), >= 0.")] int fuzz = 10,
        [Description("Remove dead-end unitigs shorter than this many bases (SGA assemble -l; SGA default 300); 0 = no tip removal.")] int minTipLength = 300,
        [Description("Maximum tip-removal rounds (SGA -x, default 10).")] int tipRounds = 10,
        [Description("Bubble-removal rounds (SGA -b, default 3); 0 = keep every bubble.")] int bubbleRounds = 3,
        [Description("Remove a bubble only if every other branch differs from the kept one by at most this fraction of alignment columns (SGA -d, default 0.05).")] double maxBubbleDivergence = 0.05,
        [Description("... and by at most this fraction of gap columns (SGA -g, default 0.01).")] double maxBubbleGapDivergence = 0.01,
        [Description("... and with no indel longer than this (SGA --max-indel, default 20); see cumulativeIndelLength.")] int maxBubbleIndelLength = 20,
        [Description("true (default, SGA behaviour): the compared indel length is the total number of gap columns of the alignment (SGSmoothingVisitor accumulates gapLength over the CIGAR operations); false = longest single indel run.")] bool cumulativeIndelLength = true,
        [Description("Most branches of a bubble (SGA MAX_WALKS, default 10).")] int maxBubbleWalks = 10,
        [Description("Longest bubble walk in bases (SGA MAX_DISTANCE, default 5000).")] int maxBubbleDistance = 5000,
        [Description("Small-repeat resolution (SGA assemble -r/--resolve-small=LEN): remove the shortest edge of a vertex when both ends differ from their longest overlap by more than LEN. 0 (default) = off, as SGA.")] int smallRepeatResolveLength = 0,
        [Description("Edge cap per read (SGA assemble --max-edges, default 128): a read with more edges than this and the reads it overlaps become super repeats and lose all edges.")] int maxEdges = 128,
        [Description("Overlap detection: 'suffix-array' (default; generalized suffix array) or 'fm-index' (SGA's own bidirectional FM-index search over A/C/G/T reads; with identity 1.0 the same edges, a performance choice; not with allowIndels).")] string overlapMethod = "suffix-array",
        [Description("overlapMethod = fm-index only: keep only irreducible overlaps like sga overlap (default false: all overlaps, then Myers reduction).")] bool fmIrreducibleOnly = false,
        [Description("overlapMethod = fm-index and minIdentity < 1: SGA overlap -l seed length (0 = computed so that every overlap within the error rate is found).")] int fmSeedLength = 0,
        [Description("overlapMethod = fm-index: SGA overlap -s seed stride (0 = the seed length).")] int fmSeedStride = 0,
        [Description("overlapMethod = fm-index and minIdentity < 1: abort the search of a read with more live seeds than this (-1 = never).")] int fmMaxSeeds = -1,
        [Description("SGA SGDuplicateVisitor (default true, as sga assemble's loader): of several edges of a vertex in one direction to the same neighbour vertex keep only the shortest, with twins. compact-unitig layout only.")] bool removeDuplicateEdges = true,
        [Description("Contig layout: 'sga' (the real program: sga preprocess -p 0, sga overlap, sga assemble with its vertex hash order, step order, contig-N naming and strand; double-stranded and ungapped only) or 'compact-unitig' (the earlier compact-graph unitig route; single-strand and gapped graphs). Default null = sga, except compact-unitig when includeReverseComplement is false or allowIndels is true. With sga, fuzz, cumulativeIndelLength, maxBubbleWalks, maxBubbleDistance and removeDuplicateEdges have no sga assemble switch and must keep their defaults, and overlapMethod / fmIrreducibleOnly are fixed (sga overlap, irreducible overlaps).")] string? layout = null,
        [Description("layout = sga only: read identifiers (the vertex hash keys, hence the contig order); default r0, r1, ... by input index. One unique id per read.")] string[]? readIds = null,
        [Description("layout = sga only: the sga preprocess primer check (default true, as the program): drop a read whose first 14 bases occur in one of the two Sanger PCR-free primers; false = --no-primer-check.")] bool primerCheck = true,
        [Description("layout = sga only: sga preprocess --dust (default off): drop low-complexity reads.")] bool dustFilter = false,
        [Description("dustFilter only: sga preprocess --dust-threshold (default 4.0).")] double dustThreshold = 4.0)
    {
        var scoring = BuildOverlapScoring(matchScore, mismatchScore, gapOpen, gapExtend);
        if (scoring is not null && !allowIndels)
            throw new ArgumentException("The overlap scoring options apply only with allowIndels = true.", nameof(allowIndels));
        var p = new global::Seqeron.Genomics.Alignment.SequenceAssembler.AssemblyParameters(
            minOverlap, minIdentity, null, minContigLength);
        var options = new global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphOptions
        {
            Fuzz = fuzz,
            MinTipLength = minTipLength,
            TipRounds = tipRounds,
            BubbleRounds = bubbleRounds,
            MaxBubbleDivergence = maxBubbleDivergence,
            MaxBubbleGapDivergence = maxBubbleGapDivergence,
            MaxBubbleIndelLength = maxBubbleIndelLength,
            CumulativeIndelLength = cumulativeIndelLength,
            MaxBubbleWalks = maxBubbleWalks,
            MaxBubbleDistance = maxBubbleDistance,
            SmallRepeatResolveLength = smallRepeatResolveLength,
            MaxEdges = maxEdges,
            OverlapMethod = ParseOverlapMethod(overlapMethod),
            FmIrreducibleOnly = fmIrreducibleOnly,
            FmSeedLength = fmSeedLength,
            FmSeedStride = fmSeedStride,
            FmMaxSeeds = fmMaxSeeds,
            RemoveDuplicateEdges = removeDuplicateEdges,
            Layout = ParseStringGraphLayout(layout),
            ReadIds = readIds,
            Preprocess = new global::Seqeron.Genomics.Alignment.SgaPreprocessOptions
            {
                PrimerCheck = primerCheck, DustFilter = dustFilter, DustThreshold = dustThreshold,
            },
        };
        var resolved = options.Layout ?? (includeReverseComplement && !allowIndels
            ? global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout.Sga
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout.CompactUnitig);
        if (resolved == global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout.Sga)
        {
            if (!includeReverseComplement)
                throw new ArgumentException("layout 'sga' is double-stranded (sga has no single-strand mode); use layout 'compact-unitig'.", nameof(includeReverseComplement));
            if (allowIndels)
                throw new ArgumentException("layout 'sga' has no gapped overlaps (sga overlap is ungapped); use layout 'compact-unitig'.", nameof(allowIndels));
            var sga = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleSgaStringGraph(reads ?? Array.Empty<string>(), p, options);
            var sdto = ToAssemblyDto(sga.Result);
            var ss = sga.Summary;
            return new StringGraphResultDto(sdto.Contigs, sdto.TotalReads, sdto.AssembledReads, sdto.N50, sdto.LongestContig, sdto.TotalLength,
                ss.ContainedReads, ss.OverlapEdges, ss.EdgesAfterReduction, ss.TipReads, ss.Bubbles, ss.BubbleReads, ss.Unitigs,
                ss.ComplexBubbles, ss.SmallRepeatEdges, ss.SuperRepeatReads, ss.DuplicateEdges, null, null,
                "sga", sga.Sga.Contigs.Where(c => c.Sequence.Length >= (minContigLength ?? 0)).Select(c => c.Id).ToArray(), sga.Sga.VariantsFasta);
        }

        var (r, s) = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleStringGraphWithSummary(
            reads ?? Array.Empty<string>(), p, includeReverseComplement, allowIndels, scoring, options);
        var dto = ToAssemblyDto(r);
        return new StringGraphResultDto(dto.Contigs, dto.TotalReads, dto.AssembledReads, dto.N50, dto.LongestContig, dto.TotalLength,
            s.ContainedReads, s.OverlapEdges, s.EdgesAfterReduction, s.TipReads, s.Bubbles, s.BubbleReads, s.Unitigs,
            s.ComplexBubbles, s.SmallRepeatEdges, s.SuperRepeatReads, s.DuplicateEdges, s.InputStats?.ToString(), s.FinalStats?.ToString(),
            "compact-unitig");
    }

    private static global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout? ParseStringGraphLayout(string? value)
        => value is null ? null : value.Trim().ToLowerInvariant() switch
        {
            "" or "auto" => null,
            "sga" => global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout.Sga,
            "compact-unitig" or "compactunitig" or "compact" => global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphLayout.CompactUnitig,
            _ => throw new ArgumentException("layout must be 'sga' or 'compact-unitig'.", nameof(value)),
        };

    private static global::Seqeron.Genomics.Alignment.SequenceAssembler.OverlapMethod ParseOverlapMethod(string? value)
        => (value ?? "suffix-array").Trim().ToLowerInvariant() switch
        {
            "suffix-array" or "suffixarray" or "sa" => global::Seqeron.Genomics.Alignment.SequenceAssembler.OverlapMethod.SuffixArray,
            "fm-index" or "fmindex" or "fm" => global::Seqeron.Genomics.Alignment.SequenceAssembler.OverlapMethod.FmIndex,
            _ => throw new ArgumentException("overlapMethod must be 'suffix-array' or 'fm-index'.", nameof(value)),
        };

    [McpServerTool(Name = "find_overlaps_fm_index", Title = "Assembly — SGA FM-index Overlaps", ReadOnly = true)]
    [Description("SGA sga overlap on a read set (Simpson & Durbin 2010): builds the FM-index (BWT of the $-terminated reads and of the reversed reads) and searches every read against it with the four SGA queries (suffix/prefix x forward/reverse complement); overlaps are collected as suffix-array interval blocks, sub-maximal blocks are removed (longest overlap per target read), and with irreducibleOnly the transitive blocks are dropped (processIrreducibleBlocks). errorRate 0 = exact search (findOverlapBlocksExact); > 0 = seeded mismatch search (findOverlapBlocksInexact; seedLength 0 guarantees every overlap with at most errorRate x length mismatches). Reads over A/C/G/T. Node ids = read*2 + orientation (1 = reverse complement) unless bothStrands = false. Also reports SGA's isSubstring flags, identical read pairs and the contained reads. Identical edges to the suffix-array path (find_all_overlaps on both strands) when not irreducible.")]
    public static FmOverlapResultDto FindOverlapsFmIndex(
        [Description("Input reads over A, C, G, T (case-insensitive).")] string[] reads,
        [Description("Minimum overlap (SGA -m, default 45).")] int minOverlap = 45,
        [Description("Error rate (SGA -e): mismatches per overlap length, [0, 1); 0 = exact.")] double errorRate = 0.0,
        [Description("Keep only irreducible overlaps (SGA default); false (default here) = all overlaps.")] bool irreducibleOnly = false,
        [Description("Both strands (default): node id = read*2 + orientation; false = single-strand edges read -> read.")] bool bothStrands = true,
        [Description("SGA -l seed length of the inexact search (0 = computed).")] int seedLength = 0,
        [Description("SGA -s seed stride (0 = the seed length).")] int seedStride = 0,
        [Description("Abort a read's inexact search above this many live seeds (-1 = never).")] int maxSeeds = -1)
    {
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindOverlapsFmIndex(
            reads ?? Array.Empty<string>(), minOverlap, errorRate,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.FmOverlapOptions
            {
                IrreducibleOnly = irreducibleOnly, BothStrands = bothStrands, SeedLength = seedLength, SeedStride = seedStride, MaxSeeds = maxSeeds,
            });
        return new FmOverlapResultDto(
            r.Overlaps.Select(o => new OverlapDto(o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2)).ToArray(),
            r.IsSubstring.ToArray(), r.Identical.Select(p => new ReadPairIndexDto(p.Read, p.Other)).ToArray(),
            r.ContainedReads.ToArray(), r.SearchAborted.ToArray());
    }

    [McpServerTool(Name = "string_graph_stats", Title = "Assembly — String Graph Statistics (SGA)", ReadOnly = true)]
    [Description("SGA SGGraphStatsVisitor on an explicit string graph: vertices (reads), edges (sense + antisense edge entries, a twin pair counts twice), islands (no edge), tips (edges on one side only), monobranch / dibranch vertices (more than one edge on one / both sides), simple vertices (exactly one edge on a side) and the sum of the edge lengths; summary is SGA's printf line. Node 2r / 2r+1 = read r forward / reverse complement when doubleStranded (sense edges leave the forward node, antisense edges the reverse node).")]
    public static StringGraphStatsDto StringGraphStats(
        [Description("Number of oriented nodes (2 per read when doubleStranded).")] int nodeCount,
        [Description("Dovetail edges {from, to, overhang, overlap}.")] StringGraphEdgeDto[] edges,
        [Description("Two oriented nodes per read (default true).")] bool doubleStranded = true)
    {
        if (edges is null)
            throw new ArgumentException("Edges cannot be null", nameof(edges));
        var s = global::Seqeron.Genomics.Alignment.SequenceAssembler.GetStringGraphStats(
            nodeCount,
            edges.Select(e => new global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphEdge(e.From, e.To, e.Overhang, e.Overlap)).ToList(),
            doubleStranded);
        return new StringGraphStatsDto(s.Vertices, s.Edges, s.Islands, s.Tips, s.Monobranch, s.Dibranch, s.Simple, s.SumEdgeLength, s.ToString());
    }

    [McpServerTool(Name = "assemble_de_bruijn", Title = "Assembly — de Bruijn Graph", ReadOnly = true)]
    [Description("Assembles input reads using a de Bruijn graph: shreds reads into their distinct k-mers (case-insensitive; coverage adds no edges; Velvet read rule: every non-ACGT symbol is read as A), builds the (k-1)-mer node graph, and outputs every maximal non-branching path (unitig) and isolated cycle as a contig (Compeau & Pevzner; Velvet), then reports assembly statistics. Double-stranded by default (Velvet records each k-mer together with its reverse complement, so reads from both strands join; each contig/reverse-complement pair is reported once); set includeReverseComplement = false for the single-strand textbook model (Rosalind BA3K/BA3M). Velvet graph cleaning (Zerbino & Birney 2008; velvetg): tip clipping is ON by default (clipTips; dead-end unitigs shorter than minTipLength k-mers, default 2k, that are a multiplicity minority or - second stage - of any multiplicity, which also drops isolated unitigs shorter than 2k k-mers); the coverage cut-off (-cov_cutoff) removes unitigs whose integer quotient total k-mer coverage / length is below coverageCutoff, and autoCoverageCutoff uses Velvet's estimate (length-weighted median unitig coverage / 2). Bubble removal (Velvet Tour Bus, correctGraph; removeBubbles, ON by default) runs between the two tip stages: where two paths of at most maxBubbleLength bp (default 100, Velvet -max_branch_length) join, are explored in order of arc time (node length / arc multiplicity) and their sequences agree (longest-common-subsequence score >= longer length - maxBubbleGaps [3] and 1 - score/length <= maxBubbleDivergence [0.2]), the slower (lower-multiplicity) branch is merged into the faster and its coverage added. Set clipTips = false and removeBubbles = false for the uncleaned textbook contigs. Arcs are Velvet's read-consecutive arcs by default (arcsFromReadAdjacencyOnly = true: a (k-1)-overlap that no read spans is not an arc); arcsFromReadAdjacencyOnly = false gives the textbook k-mer-composition graph with all (k-1)-overlaps (Rosalind BA3K/BA3M; reads of exactly k bases).")]
    public static AssemblyResultDto AssembleDeBruijn(
        [Description("Input sequence reads.")] string[] reads,
        [Description("K-mer size used to build the de Bruijn graph (>= 2; odd recommended with includeReverseComplement). Default 31: a Seqeron convenience, velveth has no default.")] int kmerSize = SourceDbgKmerSize,
        [Description("Minimum contig length to keep (bp). Default null = 2k - 1, Velvet velvetg -min_contig_lgth default (run2.c:580-583: nodes of at least k k-mers; the help text says 2k).")] int? minContigLength = null,
        [Description("Treat reads as double-stranded DNA: add each k-mer's reverse complement (Velvet; default true). False = forward strand only (Rosalind BA3M single-strand model).")] bool includeReverseComplement = true,
        [Description("Velvet tip clipping (clipTips_pg + clipTipsHard; default true). False keeps every unitig (textbook contigs).")] bool clipTips = true,
        [Description("Tip length cut-off in k-mers; 0 = Velvet's 2 * kmerSize. A dead-end chain shorter than this is a tip.")] int minTipLength = 0,
        [Description("Velvet -cov_cutoff: remove unitigs whose integer quotient (total k-mer coverage / length in k-mers) is below this value; 0 = off.")] double coverageCutoff = 0,
        [Description("Velvet -cov_cutoff auto: cut-off = length-weighted median unitig coverage / 2 (used only when coverageCutoff is 0).")] bool autoCoverageCutoff = false,
        [Description("Velvet Tour Bus bubble removal (correctGraph; default true - velvetg always runs it). False keeps every bubble branch.")] bool removeBubbles = true,
        [Description("Velvet -max_branch_length: longest bubble branch (sum of the node lengths after the divergence node, in k-mers = bp), default 100; the Dijkstra walk gives up after 2x this many nodes.")] int maxBubbleLength = 100,
        [Description("Velvet -max_divergence: maximum divergence 1 - LCS/length between the two branches of a bubble, in [0, 1], default 0.2.")] double maxBubbleDivergence = 0.2,
        [Description("Velvet -max_gap_count: the two branches must share at least (longer length - this) characters in their longest common subsequence, default 3.")] int maxBubbleGaps = 3,
        [Description("Velvet read-consecutive arcs (preGraphConstruction.c connectPreNodes): two k-mers are joined only when consecutive in a read (a (k+1)-mer of a read); a (k-1)-overlap that no read spans is no arc, so reads overlapping by only k-1 bases (or reads of exactly k bases) are not joined. Tip clipping, bubble removal and the coverage cut-off run on that arc set. Default true (as Velvet); false = every (k-1)-overlap of the k-mer set is an arc (textbook k-mer-composition de Bruijn graph, Rosalind BA3M).")] bool arcsFromReadAdjacencyOnly = true,
        [Description("Velvet's explicit node / arc Tour Bus (correctedGraph.c run on an explicit node / arc / passage-marker graph, graph.c + passageMarker.c + concatenatedGraph.c): arc moves of remapBackOfNodeArcsOntoNeighbour, the Dijkstra identity swap of remapBackOfNodeTimesOntoNeighbour, remapEmptyPathOntoMiddlePath, concatenateTodoLists ticket merging, the foldSymmetricalNode arc re-pointing and hairpin arc, and Velvet's extractSequence (the join node is not compared). Default true (as Velvet); false = the earlier unitig-graph model of the bubble removal (which also compared the join node and did not move arcs). Needs includeReverseComplement (twin nodes): the single-strand model always uses the unitig-graph model. Only used when removeBubbles is true.")] bool explicitTourBus = true,
        [Description("Velvet node numbering by read order (velveth roadmaps, preGraphConstruction.c, concatenatedPreGraph.c, graphReConstruction.c): the explicit Tour Bus runs on Velvet's own graph of the reads, so node ids and arc-list order (the heap tie order and the starting strand) are the read-order ones; stretches of k-mers seen once at the end of a read have no pre-node there and stay as they are. False = the unitig graph (node pair j = j-th spelling in ordinal order). Used with explicitTourBus, double-stranded read arcs.")] bool readOrderNodeNumbering = true,
        [Description("Velvet keeps the assembly on its node graph after the Tour Bus (run2.c: concatenateGraph, clipTipsHard, -cov_cutoff = removeLowCoverageNodesAndDenounceDubiousReads, clipTipsHard) and reports the NODES as contigs (exportLongNodeSequences, expandNode), so arcs between nodes whose overlaps differ (arcs the Tour Bus re-pointed) are not lost. Default true (as Velvet, which has only this path since run2.c). False = the earlier route that re-enters through the k-mer set: those arcs are lost and node sequences are re-derived from k-mers, but the stretches of k-mers seen once at the end of a read (for which Velvet makes no node, so they are absent from true) are kept. Used for every read-order explicit Tour Bus assembly with odd k (F880; before it was used only when the Tour Bus merged at least one bubble, and every other assembly kept the stretches seen once at the end of a read that Velvet drops: real velvetg 1.2.10 equals this route on 90/90 generated assemblies, the earlier behaviour on 54/90).")] bool velvetNodeContigs = true,
        [Description("Use the hash length velveth really uses (run.c): a kmerSize above 31 is reduced to 31 and an even one is decremented (\"Velvet can't work with even length k-mers ... We'll use k-1\"), the default minimum contig length 2k-1 follows the used k. Default true since R21a (as velveth always does); false = kmerSize exactly as given (an even k then uses the k-mer route, k above 31 stays).")] bool velvethHashLength = true,
        [Description("Assembler: \"velvet\" (default; the Velvet-model options above apply) or \"abyss\" = the ABySS 2.3.7 `ABYSS` k-mer assembler (distinct k-mers, adjacency of every (k-1)-overlap, erosion of blunt ends, tip trimming, low-coverage contig removal, bubble popping, branch-point splitting); only kmerSize and the abyss* options are used then, contigs are reported once per strand pair in sorted order. Verified against the real binary (apt abyss 2.3.7).")] string engine = "velvet",
        [Description("engine=abyss, ABYSS -e: erode ends of blunt contigs below this k-mer coverage; omitted = round(minCov) from the coverage histogram, 0 = off.")] int? abyssErode = null,
        [Description("engine=abyss, ABYSS -E: erode k-mers below this coverage on either strand; omitted = 0 when minCov <= 2, else 1.")] int? abyssErodeStrand = null,
        [Description("engine=abyss, ABYSS -t: longest tip trimmed; omitted = k, 0 = off.")] int? abyssTrimLength = null,
        [Description("engine=abyss, ABYSS -c: remove contigs with mean k-mer coverage below this; omitted = minCov from the histogram, 0 = off.")] double? abyssCoverage = null,
        [Description("engine=abyss, ABYSS --kc: remove k-mers seen fewer than this many times (default 0).")] int abyssKmerCoverage = 0,
        [Description("engine=abyss, ABYSS -b: pop bubbles shorter than this many bases (must exceed k); omitted = 3k, 0 = off.")] int? abyssBubbleLength = null,
        [Description("engine=abyss, ABYSS --SS: strand-specific assembly (no reverse-complement merging).")] bool abyssStrandSpecific = false,
        [Description("Velvet engine: the packaged velvetg 1.2.10 binary's cleanUpRedundancy read (F1190; differs only for reads with an A^k stretch). Default true (the real binary); false = the published guarded text.")] bool emulatePackagedVelvetgUnguardedRead = true)
    {
        if (string.Equals(engine, "abyss", StringComparison.OrdinalIgnoreCase))
        {
            var a = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleAbyss(
                reads ?? Array.Empty<string>(), kmerSize,
                new global::Seqeron.Genomics.Alignment.AbyssAssemblyOptions(
                    abyssErode, abyssErodeStrand, abyssTrimLength, abyssCoverage, abyssKmerCoverage, abyssBubbleLength, abyssStrandSpecific));
            return ToAssemblyDto(a.Stats);
        }
        if (!string.Equals(engine, "velvet", StringComparison.OrdinalIgnoreCase))
            throw new ArgumentException("engine must be \"velvet\" or \"abyss\".", nameof(engine));
        // minOverlap / minIdentity are overlap-graph parameters (OLC / string graph); the de Bruijn graph has no such knob.
        var p = new global::Seqeron.Genomics.Alignment.SequenceAssembler.AssemblyParameters(
            KmerSize: kmerSize, MinContigLength: minContigLength);
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijn(
            reads ?? Array.Empty<string>(), p, includeReverseComplement, clipTips, minTipLength, coverageCutoff, autoCoverageCutoff,
            removeBubbles, maxBubbleLength, maxBubbleDivergence, maxBubbleGaps, arcsFromReadAdjacencyOnly, explicitTourBus, readOrderNodeNumbering, velvetNodeContigs, velvethHashLength, emulatePackagedVelvetgUnguardedRead);
        return ToAssemblyDto(r);
    }

    [McpServerTool(Name = "find_all_overlaps", Title = "Assembly — All Pairwise Overlaps", ReadOnly = true)]
    [Description("Computes all suffix-of-i / prefix-of-j overlaps between read pairs above minOverlap length and minIdentity ratio.")]
    public static OverlapListResult FindAllOverlaps(
        [Description("Input sequence reads.")] string[] reads,
        [Description("Minimum overlap length (bp).")] int minOverlap = 20,
        [Description("Minimum identity ratio (0.0-1.0).")] double minIdentity = 0.9)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));

        var src = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindAllOverlaps(
            reads, minOverlap, minIdentity);
        var arr = new OverlapDto[src.Count];
        for (int i = 0; i < src.Count; i++)
        {
            var o = src[i];
            arr[i] = new OverlapDto(o.ReadIndex1, o.ReadIndex2, o.OverlapLength, o.Position1, o.Position2);
        }
        return new OverlapListResult(arr);
    }

    [McpServerTool(Name = "find_overlap", Title = "Assembly — Pairwise Suffix–Prefix Overlap", ReadOnly = true)]
    [Description("Detects the longest suffix-of-sequence1 / prefix-of-sequence2 overlap satisfying minOverlap and minIdentity thresholds. Returns null if no qualifying overlap exists.")]
    public static FindOverlapResult FindOverlap(
        [Description("First sequence (suffix candidate).")] string sequence1,
        [Description("Second sequence (prefix candidate).")] string sequence2,
        [Description("Minimum overlap length (bp).")] int minOverlap = 20,
        [Description("Minimum identity ratio (0.0-1.0).")] double minIdentity = 0.9)
    {
        if (sequence1 is null)
            throw new ArgumentException("Sequence1 cannot be null", nameof(sequence1));
        if (sequence2 is null)
            throw new ArgumentException("Sequence2 cannot be null", nameof(sequence2));

        var t = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindOverlap(
            sequence1, sequence2, minOverlap, minIdentity);
        if (t is null)
            return new FindOverlapResult(null);
        var v = t.Value;
        return new FindOverlapResult(new FindOverlapInfo(v.length, v.pos1, v.pos2));
    }

    [McpServerTool(Name = "find_overlap_gapped", Title = "Assembly — Gapped Suffix–Prefix Overlap", ReadOnly = true)]
    [Description("Finds the best-scoring gapped suffix-of-sequence1 / prefix-of-sequence2 overlap with an affine-gap overlap alignment (ABySS alignOverlap: match 5, mismatch -4, gap open -12, gap extend -4; IUPAC-compatible bases and N match) and accepts it when matches >= minOverlap and matches/columns >= minIdentity (ABySS MergeContigs defaults 20 and 0.9). Unlike find_overlap (Hamming only) it tolerates insertions and deletions; the optimal-score overlap is reported, not the longest. Returns null if none qualifies.")]
    public static FindOverlapGappedResult FindOverlapGapped(
        [Description("First sequence (suffix candidate).")] string sequence1,
        [Description("Second sequence (prefix candidate).")] string sequence2,
        [Description("Minimum number of matching columns.")] int minOverlap = 20,
        [Description("Minimum identity = matches / alignment columns (0.0-1.0).")] double minIdentity = 0.9,
        [Description("Score of a compatible column (default 5, ABySS).")] double? matchScore = null,
        [Description("Score of an incompatible column (default -4, ABySS).")] double? mismatchScore = null,
        [Description("Score of the first column of a gap, <= 0 (default -12, ABySS).")] double? gapOpen = null,
        [Description("Score of each further gap column, <= 0 (default -4, ABySS).")] double? gapExtend = null)
    {
        if (sequence1 is null)
            throw new ArgumentException("Sequence1 cannot be null", nameof(sequence1));
        if (sequence2 is null)
            throw new ArgumentException("Sequence2 cannot be null", nameof(sequence2));

        var o = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindOverlapGapped(
            sequence1, sequence2, minOverlap, minIdentity, BuildOverlapScoring(matchScore, mismatchScore, gapOpen, gapExtend));
        return new FindOverlapGappedResult(o.HasValue ? ToGappedDto(o.Value) : null);
    }

    [McpServerTool(Name = "find_all_overlaps_gapped", Title = "Assembly — All Pairwise Gapped Overlaps", ReadOnly = true)]
    [Description("Gapped counterpart of find_all_overlaps: for every ordered read pair (i, j), i != j, the best-scoring affine-gap suffix/prefix overlap i -> j that passes minOverlap (matches) and minIdentity (matches/columns), read i ascending then read j ascending. All pairs are aligned (O(N^2 L^2)).")]
    public static GappedOverlapListResult FindAllOverlapsGapped(
        [Description("Input sequence reads.")] string[] reads,
        [Description("Minimum number of matching columns.")] int minOverlap = 20,
        [Description("Minimum identity = matches / alignment columns (0.0-1.0).")] double minIdentity = 0.9,
        [Description("Score of a compatible column (default 5, ABySS).")] double? matchScore = null,
        [Description("Score of an incompatible column (default -4, ABySS).")] double? mismatchScore = null,
        [Description("Score of the first column of a gap, <= 0 (default -12, ABySS).")] double? gapOpen = null,
        [Description("Score of each further gap column, <= 0 (default -4, ABySS).")] double? gapExtend = null)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));

        var src = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindAllOverlapsGapped(
            reads, minOverlap, minIdentity, BuildOverlapScoring(matchScore, mismatchScore, gapOpen, gapExtend));
        return new GappedOverlapListResult(src.Select(ToGappedDto).ToArray());
    }

    /// <summary>
    /// Overlap-alignment scoring from the optional wrapper options (null when none is given = ABySS defaults):
    /// a column scores matchScore when the bases are compatible (equal, N, or IUPAC-containing), else mismatchScore.
    /// </summary>
    private static global::Seqeron.Genomics.Alignment.OverlapAlignment.Scoring? BuildOverlapScoring(
        double? matchScore, double? mismatchScore, double? gapOpen, double? gapExtend)
    {
        if (matchScore is null && mismatchScore is null && gapOpen is null && gapExtend is null)
            return null;
        double match = matchScore ?? 5, mismatch = mismatchScore ?? -4, open = gapOpen ?? -12, extend = gapExtend ?? -4;
        if (!double.IsFinite(match))
            throw new ArgumentException("matchScore must be finite.", nameof(matchScore));
        if (!double.IsFinite(mismatch))
            throw new ArgumentException("mismatchScore must be finite.", nameof(mismatchScore));
        if (!double.IsFinite(open) || open > 0)
            throw new ArgumentException("gapOpen must be a finite score <= 0.", nameof(gapOpen));
        if (!double.IsFinite(extend) || extend > 0)
            throw new ArgumentException("gapExtend must be a finite score <= 0.", nameof(gapExtend));
        return new global::Seqeron.Genomics.Alignment.OverlapAlignment.Scoring(
            (a, b) => global::Seqeron.Genomics.Alignment.OverlapAlignment.AreCompatible(a, b) ? match : mismatch, open, extend);
    }

    private static GappedOverlapDto ToGappedDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.GappedOverlap o)
        => new(o.ReadIndex1, o.ReadIndex2, o.Position1, o.Length1, o.Length2, o.Columns, o.Matches, o.Score, o.Identity,
            o.AlignedRead1, o.AlignedRead2);

    [McpServerTool(Name = "sequence_identity", Title = "Sequence — Percent Identity (Equal Length)", ReadOnly = true)]
    [Description("Computes percent-identity (fraction in [0,1]) between two equal-length sequences via case-insensitive position-by-position comparison. Returns 0 for unequal-length inputs.")]
    public static IdentityResult SequenceIdentity(
        [Description("First sequence.")] string sequence1,
        [Description("Second sequence (must equal sequence1.Length).")] string sequence2)
    {
        if (sequence1 is null)
            throw new ArgumentException("Sequence1 cannot be null", nameof(sequence1));
        if (sequence2 is null)
            throw new ArgumentException("Sequence2 cannot be null", nameof(sequence2));

        var v = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateIdentity(sequence1, sequence2);
        return new IdentityResult(v);
    }

    [McpServerTool(Name = "assembly_stats", Title = "Assembly — N50 / Length Stats", ReadOnly = true)]
    [Description("Computes assembly statistics for a precomputed list of contigs: N50 (QUAST N50: shortest contig of the fewest longest contigs covering at least 50% of the total length), longest contig, total length, and the read accounting (TotalReads; AssembledReads = reads that lie in the contigs, defaulting to totalReads when not supplied).")]
    public static AssemblyResultDto AssemblyStats(
        [Description("Assembled contig sequences.")] string[] contigs,
        [Description("Total number of input reads (used to fill TotalReads).")] int totalReads,
        [Description("Optional number of reads that lie in the contigs, in [0, totalReads] (default: totalReads).")] int? assembledReads = null)
    {
        if (contigs is null)
            throw new ArgumentException("Contigs cannot be null", nameof(contigs));

        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateStats(
            contigs, totalReads, assembledReads ?? totalReads);
        return ToAssemblyDto(r);
    }

    [McpServerTool(Name = "merge_contigs", Title = "Assembly — Merge Contigs by Overlap", ReadOnly = true)]
    [Description("Merges two contigs over a known suffix/prefix overlap: contig1 + contig2 without its first overlapLength bases (overlapLength 0 = concatenation; must be in [0, shorter contig length]). By default contig1's bases are kept in the overlap; resolveOverlapConflicts = true resolves overlap mismatches/Ns with the EMBOSS merger rule (N yields to the other base, else the base from the locally higher-quality contig).")]
    public static MergedContigResult MergeContigs(
        [Description("First contig (suffix donor).")] string contig1,
        [Description("Second contig (prefix donor).")] string contig2,
        [Description("Length of the suffix/prefix overlap to collapse, in [0, min(|contig1|, |contig2|)].")] int overlapLength,
        [Description("Resolve mismatches / N in the overlap by the EMBOSS merger rule instead of keeping contig1's bases (default false).")] bool resolveOverlapConflicts = false)
    {
        var s = global::Seqeron.Genomics.Alignment.SequenceAssembler.MergeContigs(
            contig1 ?? string.Empty, contig2 ?? string.Empty, overlapLength, resolveOverlapConflicts);
        return new MergedContigResult(s);
    }

    [McpServerTool(Name = "merge_sequences", Title = "Assembly — Merge Overlapping Sequences (EMBOSS merger)", ReadOnly = true)]
    [Description("Merges two overlapping sequences like EMBOSS merger: the overlap is found by an end-gaps-free global alignment (substitution matrix EDNAFULL by default - or EDNAMAT / EDNASIMPLE, the EMBOSS -datafile choices - gap open penalty 50, gap extend penalty 5, a gap of n columns costs open + (n-1)*extend; overlaps may be suffix/prefix, prefix/suffix or containment and may contain indels), then the merged sequence is walked column by column: agreeing bases are kept, an N takes the other base, a mismatch or gap column takes the base of the sequence with the higher local base-quality window (windows 5, 10, 20; ties keep sequence1), and the longer unaligned flank is copied. Unlike merge_contigs the overlap length is not supplied.")]
    public static MergedContigResult MergeSequences(
        [Description("First sequence (wins quality ties).")] string sequence1,
        [Description("Second sequence.")] string sequence2,
        [Description("Gap-opening penalty (positive, EMBOSS -gapopen).")] double gapOpen = 50,
        [Description("Gap-extension penalty (positive, EMBOSS -gapextend).")] double gapExtend = 5,
        [Description("Substitution matrix of the alignment (EMBOSS merger -datafile): EDNAFULL (default, IUPAC-aware NUC.4.4), EDNAMAT (+5 identical / -4) or EDNASIMPLE (+1 / -1); T = U in all.")] string matrix = "EDNAFULL")
    {
        var s = global::Seqeron.Genomics.Alignment.SequenceAssembler.MergeSequences(
            sequence1 ?? string.Empty, sequence2 ?? string.Empty, gapOpen, gapExtend, matrix: matrix);
        return new MergedContigResult(s);
    }

    [McpServerTool(Name = "scaffold_contigs", Title = "Assembly — Scaffold by Paired Links", ReadOnly = true)]
    [Description("Orders and orients contigs into scaffolds from paired-end links with the greedy path-merging rule (Huson, Reinert & Myers 2002): links in descending weight; a link is used only if both contig ends it joins are still free and it does not close a cycle. Each link says contig2 follows contig1 (each optionally reverse-complemented) after gapSize characters: a positive gap emits that many gapCharacter; a negative gap collapses the overlap when the -gapSize bases agree (N matches anything); otherwise (alignOverlaps, default true) the two -gapSize-base windows are aligned with a gapped overlap alignment as ABySS MergeContigs does (match 5, mismatch -4, gap open -12, gap extend -4) and, if matches >= minAlignedOverlap and matches/columns >= minAlignedIdentity, merged with the column consensus (mismatch = IUPAC union, gap column lower case); failing that — and for a zero gap — a gap of unknown size is emitted: unknownGapLength characters (default 100 = AGP v2.1; 1 = the single n of ABySS/SSPACE). A link with a positive stdDev (σ of the distance, Huson et al. 2002 §2.2) may also hit the interior of a selected path: Algorithm 5.2 interleaves (zippers) the two paths by the link's distance (it fails when contigs of the two paths would overlap without agreeing sequence) and the merge is kept only if the weight of newly happy links (|distance error| <= 3σ, correct orientation) is at least the weight of newly unhappy ones; without stdDev such a link is a conflict. transitiveReduction = true first removes every link implied by a path of up to 5 links within C = 3 σ (§2.3) and adds its weight to the path's links. Unlinked contigs are singleton scaffolds; scaffolds are listed by their lowest contig index. combinatorialConstraints = true adds Huson §6: the placement of the active path inside the guide's 3σ window follows mate-edges to the target path or through a third path (Fig. 4).")]
    public static ScaffoldsResult ScaffoldContigs(
        [Description("Contig sequences.")] string[] contigs,
        [Description("Links {contig1, contig2, gapSize, contig1Reversed?, contig2Reversed?, weight?, stdDev?} (indices into contigs, each in [0, contigs.Length) and contig1 ≠ contig2; weight ≥ 1, default 1; stdDev ≥ 0 = σ of the distance estimate, default 0 = unknown).")] ContigLinkInput[] links,
        [Description("Single-character gap filler (e.g. \"N\").")] string gapCharacter = "N",
        [Description("Number of gap characters for a gap of unknown size (zero estimate, or a negative estimate whose overlap is not found); >= 1, default 100 (NCBI AGP v2.1); 1 = ABySS/SSPACE single n.")] int unknownGapLength = 100,
        [Description("Apply Huson et al. 2002 §2.3 transitive reduction to the links (using their stdDev) before path merging (default false).")] bool transitiveReduction = false,
        [Description("For a negative gap whose overlap does not agree exactly, try the ABySS gapped overlap alignment before emitting the unknown-size gap (default true).")] bool alignOverlaps = true,
        [Description("Minimum matching columns of the gapped overlap alignment (ABySS minOverlap, default 20).")] int minAlignedOverlap = 20,
        [Description("Minimum identity matches/columns of the gapped overlap alignment (ABySS minIdentity, default 0.9).")] double minAlignedIdentity = 0.9,
        [Description("Huson et al. 2002 §6 combinatorial constraints (default false): when a link with stdDev > 0 guides the merge of two paths, the placement of the active path is chosen within the 3σ window of the guide's distance so that unselected mate-edges to the target path (active contig before/after contig X, Fig. 4 a-b) and mate-edge pairs through a third path (Fig. 4 c-d; orientation parity checked) are satisfied; the guide's exact distance wins ties and when there is no constraint.")] bool combinatorialConstraints = false,
        [Description("ABySS MergeContigs: when the exact collapse of a negative gap fails and the placed tail ends in a lower-case n, remove that character and retry (default true).")] bool chompTrailingN = true,
        [Description("k-mer size of an ABySS assembly (>= 2). When given, every join is spelled exactly as ABySS 2.3.7 MergeContigs spells the path 'A mN B' with m = gap + k - 1: the next contig is merged over a k-1 window (createConsensus, chomp-n retry, alignOverlap fallback, else one n); the bases of the next contig that overlap the lower-case ambiguous node come out lower case; a gap below -(k-1) uses unknownGapLength; paths are read in the direction of their links. Default null = the generic -d window collapse.")] int? abyssKmer = null,
        [Description("SSPACE -n minimum overlap (>= 1; the tool's default is 15). When given, every join is spelled as SSPACE-Basic's mergeContigs: a positive estimate is that many N; for an estimate <= 0 the number is ignored and the last 50 bases of the previous contig are searched in the first 50 bases of the next one (shortened from the left down to this many bases, then up to ten times from the right); a hit within the first ten bases merges the contigs on it (overlap in lower case), otherwise one n joins them. Cannot be combined with abyssKmer. Default null = the generic -d window collapse.")] int? sspaceMinOverlap = null)
    {
        if (unknownGapLength < 1)
            throw new ArgumentOutOfRangeException(nameof(unknownGapLength), unknownGapLength, "unknownGapLength must be >= 1.");
        if (string.IsNullOrEmpty(gapCharacter) || gapCharacter.Length != 1)
            throw new ArgumentException("gapCharacter must be exactly one character.", nameof(gapCharacter));

        if (contigs is null)
            throw new ArgumentException("Contigs cannot be null", nameof(contigs));

        var srcLinks = new List<global::Seqeron.Genomics.Alignment.SequenceAssembler.ScaffoldLink>(links?.Length ?? 0);
        if (links != null)
        {
            foreach (var l in links)
                srcLinks.Add(new(l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight, l.StdDev));
        }

        var scaffolds = global::Seqeron.Genomics.Alignment.SequenceAssembler.Scaffold(
            contigs, srcLinks, gapCharacter[0], unknownGapLength, transitiveReduction,
            alignOverlaps, minAlignedOverlap, minAlignedIdentity, combinatorialConstraints, chompTrailingN, abyssKmer, sspaceMinOverlap);

        var arr = new string[scaffolds.Count];
        for (int i = 0; i < scaffolds.Count; i++)
            arr[i] = scaffolds[i];
        return new ScaffoldsResult(arr);
    }

    [McpServerTool(Name = "estimate_gap_size", Title = "Assembly — Estimate Scaffold Gap Size (GapEst ML)", ReadOnly = true)]
    [Description("Maximum-likelihood gap size between two contigs from the mate pairs that span it (GapEst, Sahlin, Street, Lundeberg & Arvestad 2012): corrects the naive estimate mean insert - mean(o) for the truncation of the observed distances by the contig ends. Each observation o = distance from the outer end of read 1 to the end of contig 1 facing the gap + the same for read 2 (reads included). Root of mean insert - mean(o) = d + sigma^2 G'(d)/G(d) found by bisection in GapEst's bracket; negative = overlap. When a contig is not longer than 2 sigma (as BESST) the naive gap is returned (usedMaximumLikelihood false). The estimate depends on the observations only through their mean; stdDevGivenGap is BESST's stddev_given_d at the estimate (the standard deviation of the observed distances expected under the model, closed-form truncated-normal moments; absent when the naive gap is returned). Log-normal libraries (estimate_insert_size reports logNormal = true): give logNormalMu and logNormalSigma to use BESST's log-normal gap estimator (mathstats log_normal_param_est.GapEstimator: crossing of n*g'(d)/g(d) and the log-normal observation term, Newton-Raphson with linear-search fallback or method 'linear'); insertMean/insertStdDev are then ignored (pass any positive numbers), naiveGap = exp(mu + sigma^2/2) - mean(o) and stdDevGivenGap is absent (BESST defines none for the log-normal case); the source's numerics are kept, including its raises (division by zero, log of a non-positive number) which are errors here.")]
    public static GapEstimateResult EstimateGapSize(
        [Description("Library mean outer insert size (> 0).")] double insertMean,
        [Description("Library insert size standard deviation (> 0).")] double insertStdDev,
        [Description("Read length (>= 1).")] int readLength,
        [Description("Length of the first contig (>= readLength).")] int contig1Length,
        [Description("Length of the second contig (>= readLength).")] int contig2Length,
        [Description("Observed distances o = o1 + o2 of the spanning pairs (at least one).")] double[] observedDistances,
        [Description("Log-normal library mu = ln(median) (estimate_insert_size.logNormalMu); with logNormalSigma selects the BESST log-normal estimator.")] double? logNormalMu = null,
        [Description("Log-normal library sigma > 0 (estimate_insert_size.logNormalSigma).")] double? logNormalSigma = null,
        [Description("Log-normal root finder: 'NR' (default, Newton-Raphson with linear fallback) or 'linear'.")] string logNormalMethod = "NR",
        [Description("Log-normal linear-search step in bp; 0 = BESST default min(sd/10, 300).")] double logNormalStepSize = 0)
    {
        if (observedDistances is null)
            throw new ArgumentException("Observed distances cannot be null", nameof(observedDistances));

        if (logNormalMu.HasValue != logNormalSigma.HasValue)
            throw new ArgumentException("logNormalMu and logNormalSigma must be given together", nameof(logNormalMu));
        if (logNormalMu.HasValue)
        {
            var method = logNormalMethod?.Trim().ToLowerInvariant() switch
            {
                "nr" or "newtonraphson" or "newton-raphson" => global::Seqeron.Genomics.Alignment.SequenceAssembler.LogNormalGapMethod.NewtonRaphson,
                "linear" => global::Seqeron.Genomics.Alignment.SequenceAssembler.LogNormalGapMethod.Linear,
                _ => throw new ArgumentException("logNormalMethod must be 'NR' or 'linear'", nameof(logNormalMethod)),
            };
            var ln = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateGapSizeLogNormal(
                logNormalMu!.Value, logNormalSigma!.Value, readLength, contig1Length, contig2Length, observedDistances, method, logNormalStepSize);
            return new GapEstimateResult(ln.Gap, ln.NaiveGap, ln.Observations, ln.UsedMaximumLikelihood, null);
        }

        var e = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateGapSize(
            insertMean, insertStdDev, readLength, contig1Length, contig2Length, observedDistances);
        return new GapEstimateResult(e.Gap, e.NaiveGap, e.Observations, e.UsedMaximumLikelihood,
            double.IsNaN(e.StdDevGivenGap) ? null : e.StdDevGivenGap);
    }

    [McpServerTool(Name = "abyss_distance_est", Title = "Assembly — ABySS DistanceEst (Paired-End Distance Estimates)", ReadOnly = true)]
    [Description("ABySS 2.3.7 DistanceEst: estimates the distance (gap) between contigs from fixmate'd paired-end alignments and the library fragment-size histogram (abyss-fixmate -h). The histogram is cleaned as DistanceEst does (negated for reverse-forward libraries, negative sizes / noise / outliers / outer 0.01% removed) and turned into a probability mass function; per seed contig (length >= seedLength) and neighbour the provisional fragments are de-duplicated and the distance is the maximum-likelihood theta (empirical PMF, triangle-with-flat-top window of the contig lengths, Hann-smoothed log-likelihood; method 'mle', default) or the population-minus-sample mean / median. Pairs = samples that fit the distribution; standard deviation = sigma/sqrt(pairs). Output reproduces the .dist lines byte for byte. Verified against the real binary (R16-WP7). Not GapEst/BESST: see estimate_gap_size for that model.")]
    public static AbyssDistanceEstResult AbyssDistanceEst(
        [Description("Contig lengths in the order of the contig indices of the alignments.")] int[] contigLengths,
        [Description("Fragment-size histogram bins {size, count} (abyss-fixmate -h output).")] AbyssHistogramBin[] histogram,
        [Description("Fixmate'd alignments {contig, position (0-based), flag, mapQ, cigar, mateContig, insertSize (TLEN)}.")] AbyssAlignmentInput[] alignments,
        [Description("k-mer size (-k); default minimum distance is -(k-1).")] int kmer,
        [Description("Minimum seed contig length (-s).")] int seedLength,
        [Description("Minimum number of pairs (-n).")] int minPairs,
        [Description("Ignore alignments below this mapping quality (-q, default 10).")] int minMapQuality = 10,
        [Description("Minimal alignment size (-l, default 1).")] int minAlign = 1,
        [Description("Estimator: 'mle' (default), 'median' or 'mean'.")] string method = "mle",
        [Description("Orientation: 'auto' (default, from the histogram sign), 'fr' or 'rf'.")] string orientation = "auto",
        [Description("Minimum distance between contigs (--mind); default -(k-1).")] int? minDistance = null,
        [Description("Maximum distance between contigs (--maxd); default the largest cleaned fragment size.")] int? maxDistance = null,
        [Description("Contig names for the text output (default: indices).")] string[]? contigNames = null)
    {
        if (contigLengths is null) throw new ArgumentException("Contig lengths cannot be null", nameof(contigLengths));
        if (histogram is null) throw new ArgumentException("Histogram cannot be null", nameof(histogram));
        if (alignments is null) throw new ArgumentException("Alignments cannot be null", nameof(alignments));
        var m = method?.Trim().ToLowerInvariant() switch
        {
            "mle" or null or "" => global::Seqeron.Genomics.Alignment.AbyssDistanceMethod.MaximumLikelihood,
            "median" => global::Seqeron.Genomics.Alignment.AbyssDistanceMethod.Median,
            "mean" => global::Seqeron.Genomics.Alignment.AbyssDistanceMethod.Mean,
            _ => throw new ArgumentException("method must be 'mle', 'median' or 'mean'", nameof(method)),
        };
        bool? rf = orientation?.Trim().ToLowerInvariant() switch
        {
            "auto" or null or "" => null,
            "fr" => false,
            "rf" => true,
            _ => throw new ArgumentException("orientation must be 'auto', 'fr' or 'rf'", nameof(orientation)),
        };
        var options = new global::Seqeron.Genomics.Alignment.AbyssDistanceOptions
        {
            Kmer = kmer, SeedLength = seedLength, MinPairs = minPairs, MinMapQuality = minMapQuality, MinAlign = minAlign,
            MinDistance = minDistance, MaxDistance = maxDistance, ReverseForward = rf, Method = m,
        };
        var records = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateAbyssDistances(
            contigLengths,
            histogram.Select(b => new KeyValuePair<int, int>(b.Size, b.Count)),
            alignments.Select(a => new global::Seqeron.Genomics.Alignment.AbyssAlignedRead(a.Contig, a.Position, a.Flag, a.MapQ, a.Cigar ?? "*", a.MateContig, a.InsertSize)),
            options);
        var names = contigNames ?? Enumerable.Range(0, contigLengths.Length).Select(i => i.ToString(System.Globalization.CultureInfo.InvariantCulture)).ToArray();
        if (names.Length < contigLengths.Length) throw new ArgumentException("contigNames must name every contig", nameof(contigNames));
        static AbyssDistanceEdgeDto Edge(global::Seqeron.Genomics.Alignment.AbyssDistanceEdge e) => new(e.Contig, e.Reverse, e.Distance, e.Pairs, e.StdDev);
        return new AbyssDistanceEstResult(
            records.Select(r => new AbyssDistanceRecordDto(r.Contig, r.ForwardStrand.Select(Edge).ToArray(), r.ReverseStrand.Select(Edge).ToArray())).ToArray(),
            global::Seqeron.Genomics.Alignment.SequenceAssembler.FormatAbyssDistances(records, names));
    }

    [McpServerTool(Name = "abyss_path_overlap", Title = "Assembly — ABySS PathOverlap (Overlapping Contig Paths)", ReadOnly = true)]
    [Description("ABySS 2.3.7 PathOverlap: finds paths of a contig adjacency graph (ADJ format, the output of AdjList --adj) that overlap by whole contigs. mode = overlap (--overlap, default): the overlapping paths are added to the graph as vertices with overlap edges and only the graph is written (graph; no paths); assemble (--assemble): unambiguously overlapping paths are merged into new paths named one past the numeric id of the last input path (an edge is assembled when its source has a single out edge, its target a single in edge, it is not a palindrome and the two path vertices overlap; strandSpecific = --SS keeps only edges between forward vertices) and the merged input paths are dropped; trim (--trim): the largest overlap is removed from the ends of every path repeatedly until no overlap is left, ambiguous nodes at the ends are removed and paths of a single contig are dropped; repeatContigs lists the removed contigs (the -r file, sorted by contig index). Paths: 'id TAB name+ name- nN ...' (nN = a gap of n bases); a path line without nodes removes that contig from the graph. Every pair of consecutive non-gap nodes of a path must be an edge of the graph (the real binary aborts with 'no edge'; an ArgumentException here). graph = the ADJ graph that -g writes (path vertices with summed length / coverage, overlap edges with distance -(overlap length), edges with the default distance -(k-1) without [d=...]); k = -k (default 25). Compared with the real PathOverlap 2.3.7 on 960 generated graph / path-file pairs (overlap, assemble, assemble --SS, trim: output paths, repeat contigs and the -g graph equal).")]
    public static AbyssPathOverlapResultDto AbyssPathOverlap(
        [Description("Contig adjacency graph in ADJ format (one line per contig: 'name length coverage TAB ; out edges of + TAB ; in edges').")] string adj,
        [Description("Path file text: one 'id TAB node node ...' line per path.")] string paths,
        [Description("'overlap' (default), 'assemble' or 'trim'.")] string mode = "overlap",
        [Description("--SS: strand-specific, only edges between forward vertices are assembled.")] bool strandSpecific = false,
        [Description("-k k-mer size (default 25): the default edge distance is -(k-1); a gap node nN counts n + k - 1 bases.")] int k = 25)
    {
        if (adj is null) throw new ArgumentException("adj cannot be null", nameof(adj));
        if (paths is null) throw new ArgumentException("paths cannot be null", nameof(paths));
        var m = (mode ?? "overlap").Trim().ToLowerInvariant() switch
        {
            "overlap" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapMode.Overlap,
            "assemble" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapMode.Assemble,
            "trim" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapMode.Trim,
            _ => throw new ArgumentException("mode must be 'overlap', 'assemble' or 'trim'.", nameof(mode)),
        };
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlap(adj, paths,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathOverlapOptions(m, strandSpecific, k));
        return new AbyssPathOverlapResultDto(r.Paths.Select(p => new AbyssPathDto(p.Id, p.Path)).ToArray(), r.RepeatContigs.ToArray(), r.OverlapRounds, r.GraphAdj);
    }

    [McpServerTool(Name = "abyss_merge_paths", Title = "Assembly — ABySS MergePaths (Merge Contig Paths)", ReadOnly = true)]
    [Description("ABySS 2.3.7 MergePaths (the x-4.path1 -> x-4.path2 step of abyss-pe: cat x-3.fa.fai x-4.fa.fai | MergePaths -k K -s S -o x-4.path2 - x-4.path1): merges overlapping contig paths. lengths = the LEN file (one 'name length ...' line per contig, e.g. the two .fai files; lengths in bases, a contig measures length - k + 1 k-mers); paths = the PATH file ('seed TAB name+ name- nN ...', a seed shorter than seedLength bp is dropped). greedy = false (--no-greedy, default): path overlap graph (an edge when two paths align at a pivot contig, missing edges added at forks, transitive and small-overlap edges removed), its unambiguous paths are merged by path alignment that fills N gaps with contigs; greedy = true (--greedy): every path is extended by merging the paths of its contigs until no more can be merged; then tandem-repeat paths are removed and subsumed paths dropped. Output: paths (new names = one past the largest numeric contig name, sorted by path), stdout ('Ignored N paths whose seeds are shorter than S bp.' for seedLength > 0), stats (the contiguity line of standard error, with genomeSize the LG50 / NG50 columns), graph (writeGraph = -g, the dot graph; implies --no-greedy). Compared with the real MergePaths 2.3.7 on 1000 generated LEN / PATH sets (500 greedy, 500 no-greedy, 181 with the graph file, 494 with -s, 520 with -G): output file, stdout, statistics and dot graph byte for byte (R23a, F2140-F2142). The real binary aborts on invalid input (unknown id, ambiguous path end, pivot repeated in a path): ArgumentException / InvalidOperationException here.")]
    public static AbyssMergePathsResultDto AbyssMergePaths(
        [Description("LEN file text: 'name length ...' per line (the .fai of the contigs).")] string lengths,
        [Description("PATH file text: one 'seed TAB node node ...' line per path (nodes name+, name-, nN).")] string paths,
        [Description("-k k-mer size.")] int k,
        [Description("-s minimum length of a seed contig in bp (default 0).")] int seedLength = 0,
        [Description("-G expected genome size for the NG50 statistics (default 0).")] long genomeSize = 0,
        [Description("--greedy (default false: --no-greedy).")] bool greedy = false,
        [Description("-g: also return the path overlap graph in dot format (forces --no-greedy).")] bool writeGraph = false)
    {
        if (lengths is null) throw new ArgumentException("lengths cannot be null", nameof(lengths));
        if (paths is null) throw new ArgumentException("paths cannot be null", nameof(paths));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssMergePaths(lengths, paths,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssMergePathsOptions(k, seedLength, genomeSize, greedy, writeGraph));
        return new AbyssMergePathsResultDto(r.Paths.Select(p => new AbyssPathDto(p.Id, p.Path)).ToArray(), r.Stdout, r.Stats, r.GraphDot);
    }

    [McpServerTool(Name = "abyss_path_consensus", Title = "Assembly — ABySS PathConsensus (Fill Path Gaps With Consensus)", ReadOnly = true)]
    [Description("ABySS 2.3.7 PathConsensus: fills the gaps 'A+ nN B+' of contig paths. For every gap a constrained search of the contig adjacency graph (ADJ) finds the paths from A to B whose length is at most n + distanceError; no path = no change, more than branches paths = too many (not resolved), one path = filled, 2 or more = the sequences between the common prefix and suffix are aligned (global Needleman-Wunsch, match +5, mismatch -4, gap open -12, extend -4, IUPAC-aware) and, when the identity is at least identity and the lengths agree, replaced by a new consensus contig (named one past the numeric id of the last path, written to the consensus FASTA with its length, coverage and the aligned paths; with more than two paths the progressive alignment counts 0 matches, so they only resolve with identity 0). Output: outPath (-o: names of contigs seen in a consensus and used nowhere else, then the paths with the resolved gaps), consensusFasta (-s), stderr (warnings and the six counters Ambiguous paths / Merged / No paths / Too many paths / Too complex / Dissimilar), graph (writeGraph = -g: the ADJ graph with the new contigs). Compared with the real PathConsensus 2.3.7 on 700 generated sequence-consistent graphs (flanks, 1-5 alternative middles, indels, mismatching overlaps) and on 80 abyss-pe libraries stage by stage: every output byte for byte (R23a, F2143). Invalid input aborts the real binary (unknown id): ArgumentException here.")]
    public static AbyssPathConsensusResultDto AbyssPathConsensus(
        [Description("Contigs in FASTA format, in the order of the vertex lines of adj.")] string fasta,
        [Description("Contig adjacency graph in ADJ format.")] string adj,
        [Description("Path file text: 'id TAB node node ...' per path; a gap is an nN node between two contigs.")] string paths,
        [Description("-k k-mer size.")] int k,
        [Description("-d acceptable error of a distance estimate (default 6).")] int distanceError = 6,
        [Description("-a maximum number of sequences to align (default 4).")] int branches = 4,
        [Description("-p minimum identity (default 0.9).")] float identity = 0.9f,
        [Description("-g: also return the graph with the consensus contigs added (ADJ).")] bool writeGraph = false)
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        if (adj is null) throw new ArgumentException("adj cannot be null", nameof(adj));
        if (paths is null) throw new ArgumentException("paths cannot be null", nameof(paths));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathConsensus(fasta, adj, paths,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPathConsensusOptions(k, distanceError, branches, identity, writeGraph));
        return new AbyssPathConsensusResultDto(r.OutPath, r.ConsensusFasta, r.Stderr, r.GraphAdj);
    }

    [McpServerTool(Name = "abyss_pop_bubbles", Title = "Assembly — ABySS PopBubbles (Pop Simple Bubbles)", ReadOnly = true)]
    [Description("ABySS 2.3.7 PopBubbles (the x-2.path / x-3.adj step of abyss-pe): finds the simple bubbles of a contig adjacency graph (ADJ; a vertex whose out edges lead through single-contig, single-in / out branches to one tail) and pops them: a bubble with at most maxBranches branches, every branch shorter than bubbleLength bp and a global alignment identity of the trimmed branch sequences of at least identity (0 = pop without aligning) keeps the branch of highest coverage and lists the others as popped. minCoverage removes contigs with a lower mean k-mer coverage first; scaffold adds an edge over each bubble that is not popped (distance = the longest branch) and lists its branches as popped; bubbleGraph writes the bubbles as a dot graph. Output stdout = the popped contig names (sorted by contig index) or the bubble graph; with writeGraph the popped contigs are removed from the graph, the unambiguous paths are assembled (strandSpecific = assemble_stranded; with scaffold the paths carry the gap sizes) and listed after the names, and graph is the updated ADJ graph. Counters as the verbose line prints them. Verified against the real PopBubbles 2.3.7 on 800 generated graphs (stdout, -g graph and the summary line equal) and on 80 abyss-pe libraries (R23a, F2144); the 4 of 36 libraries of the R19e corpus whose unitigs differ from the ABYSS output differ because of abyss-filtergraph shim removal (abyss_filter_graph), not because of PopBubbles (x-2.path is empty in all 80 libraries).")]
    public static AbyssPopBubblesResultDto AbyssPopBubbles(
        [Description("Contigs in FASTA format (only read when identity > 0).")] string fasta,
        [Description("Contig adjacency graph in ADJ format.")] string adj,
        [Description("-k k-mer size.")] int k,
        [Description("-a maximum number of branches of a popped bubble (default 2).")] int maxBranches = 2,
        [Description("-b pop bubbles whose branches are shorter than this many bp (default 10000).")] int bubbleLength = 10000,
        [Description("-p minimum identity (default 0.9; 0 pops without aligning).")] float identity = 0.9f,
        [Description("-c remove contigs with a mean k-mer coverage below this (default 0).")] float minCoverage = 0f,
        [Description("--scaffold: scaffold over the bubbles that are not popped.")] bool scaffold = false,
        [Description("--SS: assemble only forward vertices when writing the graph.")] bool strandSpecific = false,
        [Description("-g: remove the popped contigs, assemble paths and return the updated graph.")] bool writeGraph = false,
        [Description("--bubble-graph: output a dot graph of the bubbles instead of the popped names.")] bool bubbleGraph = false)
    {
        if (fasta is null) throw new ArgumentException("fasta cannot be null", nameof(fasta));
        if (adj is null) throw new ArgumentException("adj cannot be null", nameof(adj));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPopBubbles(fasta, adj,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssPopBubblesOptions(k, maxBranches, bubbleLength, identity, minCoverage, scaffold, strandSpecific, writeGraph, bubbleGraph));
        var b = r.Bubbles;
        return new AbyssPopBubblesResultDto(r.Stdout, r.Popped.ToArray(), b.Bubbles, b.Popped, b.Scaffolds, b.Complex, b.TooLong, b.TooMany, b.Dissimilar, r.GraphAdj);
    }

    [McpServerTool(Name = "abyss_scaffold", Title = "Assembly — ABySS abyss-scaffold (Branching Distance-Estimate Graph)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-scaffold: scaffolds contigs on the distance-estimate graph. inputs = the graph files in command-line order: the first defines the contigs (a .fai 'name length ...', ADJ, dot, GFA, ASQG, FASTA or SAM-header file), the others add edges (DistanceEst .dist files 'id v+,d,n,sd ... ; ...' or dot files '\"a+\" -> \"b+\" [d=.. e=.. n=..]'); missing complementary edges are added and edges whose overlap exceeds a contig are removed (warning). For the given minPairs (-n) and seedLength (-s): contigs shorter than s and edges with fewer than n pairs are removed, two-cycles, repeats (a vertex whose transitive edge neighbours are unrelated), tips, transitive edges (complex = every edge with an alternative path, --complex), bubbles (replaced by an edge of the longest branch length) and weak edges (fewer pairs than both neighbouring edges) are resolved, edges longer than maxGap are dropped, and the unambiguous paths (strandSpecific = --SS) are the scaffolds, written with a gap node max(d, minGap) + k - 1 N between contigs (none for an exact overlap). minPairsEnd / minPairsStep (-n A-B:S) and seedLengthEnd (-s A-B) search the parameters that maximise the scaffold N50 (grid, or lineSearch = --line) and print every evaluated row. Result: paths, stderr (warning, contiguity table, search summary), the n / s used and graph (writeGraph = -g, the dot graph). Compared with the real abyss-scaffold 2.3.7 on 700 generated branching graphs (forks, repeats, bubbles, tips, transitive edges, two-cycles, invalid and missing complementary edges; 245 --complex, 104 --SS, 223 -n ranges, 142 -s ranges, 220 --line, 133 dot inputs) and on 80 abyss-pe libraries: paths, standard error and graph byte for byte (R23a, F2145).")]
    public static AbyssScaffoldResultDto AbyssScaffold(
        [Description("Graph files in command-line order: the contigs (.fai or ADJ), then distance-estimate files (.dist or dot).")] string[] inputs,
        [Description("-k k-mer size.")] int k,
        [Description("-n minimum number of pairs (or the start of -n A-B:S; default 0).")] int minPairs = 0,
        [Description("-n A-B:S: the end B (default: no range).")] int? minPairsEnd = null,
        [Description("-n A-B:S: the step S (default 1).")] int minPairsStep = 1,
        [Description("-s minimum contig length (or the start of -s A-B; default 1000).")] int seedLength = 1000,
        [Description("-s A-B: the end B (default: no range).")] int? seedLengthEnd = null,
        [Description("--line: line search instead of the default grid search.")] bool lineSearch = false,
        [Description("-G expected genome size for NG50 / LG50 (default 0).")] long genomeSize = 0,
        [Description("--min-gap minimum scaffold gap length to output (default 50).")] int minGap = 50,
        [Description("--max-gap maximum scaffold gap length (default -1: none).")] int maxGap = -1,
        [Description("--complex: remove complex transitive edges.")] bool complex = false,
        [Description("--SS: expect contigs to be oriented correctly.")] bool strandSpecific = false,
        [Description("-g: also return the final graph in dot format.")] bool writeGraph = false)
    {
        if (inputs is null) throw new ArgumentException("inputs cannot be null", nameof(inputs));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssScaffold(inputs,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssScaffoldOptions(k, minPairs, minPairsEnd ?? -1, minPairsStep, seedLength, seedLengthEnd ?? -1, lineSearch, genomeSize, minGap, maxGap, complex, strandSpecific, writeGraph));
        return new AbyssScaffoldResultDto(r.Paths.Select(p => new AbyssPathDto(p.Id, p.Path)).ToArray(), r.Stderr, r.BestPairs, r.BestSeedLength, r.GraphDot);
    }

    [McpServerTool(Name = "abyss_filter_graph", Title = "Assembly — ABySS abyss-filtergraph (Remove Shims, Tips, Short Contigs)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-filtergraph (the x-1-rr -> x-2 step of abyss-pe): removes contigs from a contig adjacency graph (ADJ). Order: the contigs listed in removeList; shims (shim = true, default): contigs with in and out edges (smaller degree at most shimMaxDegree, default 1) that add no sequence because the longest in overlap + length + longest out overlap is at most -minOverlap (default 10), each replaced by the edges (u, w) of distance d(u,v) + length + d(v,w) (iterated, lowest degree product / length first); islands shorter than islandLength; tips shorter than tipLength (repeated); contigs shorter than minLength or longer than maxLength; contigs with mean k-mer coverage below minCoverage or at least maxCoverage (the binary also clears already removed or ignored vertices for -C); contigs named in a path of ignorePaths are never removed (except by -C). With fasta, edges whose overlapping sequences disagree are removed. graph = the filtered ADJ graph (written before assembling); with assemble the unambiguous paths (strandSpecific = --SS) are returned in stdout. Compared with the real abyss-filtergraph 2.3.7 on 700 generated graphs (546 change the graph; 311 with FASTA; 281 with --shim-max-degree; 166 with -i; 132 with -r; 274 with paths) and on 80 abyss-pe libraries: graph and standard output byte for byte (R23a, F2146). The 4 of 36 libraries of the R19e corpus whose final unitigs differ from the ABYSS output are explained by this tool.")]
    public static AbyssFilterGraphResultDto AbyssFilterGraph(
        [Description("Contig adjacency graph in ADJ format.")] string adj,
        [Description("-k k-mer size.")] int k,
        [Description("-c remove contigs with a mean k-mer coverage below this (default 0).")] float minCoverage = 0f,
        [Description("-C remove contigs with a mean k-mer coverage of at least this (default 0).")] float maxCoverage = 0f,
        [Description("-l remove contigs shorter than this (default 0).")] int minLength = 0,
        [Description("-L remove contigs longer than this (default 0).")] int maxLength = 0,
        [Description("-m minimum overlap allowed after a shim is removed (default 10).")] int minOverlap = 10,
        [Description("-T remove islands shorter than this (default 0).")] int islandLength = 0,
        [Description("-t remove tips shorter than this (default 0).")] int tipLength = 0,
        [Description("--shim / --no-shim (default true).")] bool shim = true,
        [Description("--shim-max-degree (default 1).")] int shimMaxDegree = 1,
        [Description("--assemble: assemble the unambiguous paths.")] bool assemble = false,
        [Description("--SS: assemble only forward vertices.")] bool strandSpecific = false,
        [Description("-i: path file text; the contigs of its paths are not removed.")] string? ignorePaths = null,
        [Description("-r: names (whitespace separated) of contigs to remove first.")] string? removeList = null,
        [Description("Contigs in FASTA format: remove the edges whose overlap disagrees with the sequences.")] string? fasta = null)
    {
        if (adj is null) throw new ArgumentException("adj cannot be null", nameof(adj));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssFilterGraph(adj,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssFilterGraphOptions(k, minCoverage, maxCoverage, minLength, maxLength, minOverlap, islandLength, tipLength, shim, shimMaxDegree, assemble, strandSpecific),
            string.IsNullOrEmpty(ignorePaths) ? null : ignorePaths, string.IsNullOrEmpty(removeList) ? null : removeList, string.IsNullOrEmpty(fasta) ? null : fasta);
        return new AbyssFilterGraphResultDto(r.GraphAdj, r.Stdout);
    }

    [McpServerTool(Name = "abyss_fixmate", Title = "Assembly — ABySS abyss-fixmate (Fragment-Size Histogram)", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-fixmate: pairs the SAM alignments of a read library by read name (names ending /1 /2 /3 are stripped and set the read-1 / read-2 flags), sets the mate fields (proper-pair, mate-unmapped, mate-reverse flags, mate contig and position, fragment size isize extrapolated through the CIGAR clipping), gives both reads of a pair on different contigs the smaller mapping quality, counts mateless / unaligned / singleton / FR / RF / FF / different-contig pairs and builds the fragment-size histogram (isize of the forward read of every same-contig opposite-strand pair) that abyss_distance_est reads. Output = stdout of the binary (header and different-contig pairs, or every pair plus the mateless alignments with all); same = the -s file (properly paired records); coverage = the -c wiggle file. Verified against the real binary on 240 runs of 60 generated SAM files (R19f). Sequence and quality are written as *. error is set where the binary exits with status 1 (all reads mateless; forward-forward majority).")]
    public static AbyssFixMateResultDto AbyssFixMate(
        [Description("SAM lines (header lines starting with @ are copied; columns 1-9 are read).")] string[] samLines,
        [Description("Minimal alignment size (-l, default 1): a shorter alignment counts as unmapped.")] int minAlign = 1,
        [Description("Keep the read names (--qname); default writes *.")] bool keepQname = false,
        [Description("Print every pair and the mateless alignments (--all); default prints only pairs on different contigs.")] bool printAll = false)
    {
        if (samLines is null) throw new ArgumentException("SAM lines cannot be null", nameof(samLines));
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AbyssFixMate(
            samLines, new global::Seqeron.Genomics.Alignment.AbyssFixMateOptions(minAlign, keepQname, printAll, CollectSame: true, CollectCoverage: true));
        var s = r.Stats;
        return new AbyssFixMateResultDto(
            r.Output.ToArray(), r.Same.ToArray(), r.Histogram.Select(h => new AbyssHistogramBin(h.Key, h.Value)).ToArray(),
            global::Seqeron.Genomics.Alignment.SequenceAssembler.FormatAbyssFixMateHistogram(r.Histogram), r.Coverage.ToArray(),
            new AbyssFixMateStatsDto(s.Mateless, s.Unaligned, s.Singleton, s.FR, s.RF, s.FF, s.Different, s.Total), r.Error);
    }

    [McpServerTool(Name = "abyss_contiguity_stats", Title = "Assembly — ABySS abyss-fac Contiguity Statistics", ReadOnly = true)]
    [Description("ABySS 2.3.7 abyss-fac assembly contiguity statistics: n, n:minLength, L50, min, N75, N50, N25, E-size, max, sum (and LG50 / NG50 with a genome size). Differs from assembly_stats (QUAST): lengths count only ACGT (either case) unless countAmbiguous, sequences shorter than minLength (default 500) are ignored, N50 is the smallest length whose ascending cumulative length reaches ceil(50 % of the sum) in single precision (so {10,5,5} gives N50 5, QUAST 10), L50 counts the sequences with length >= N50, FASTA comments of the form 1:Y:... (Illumina filtered) are dropped. Verified against the real binary (R16-WP7).")]
    public static AbyssContiguityResult AbyssContiguityStats(
        [Description("Sequences (FASTA records without headers).")] string[] sequences,
        [Description("Ignore sequences shorter than this (-s, default 500).")] int minLength = 500,
        [Description("Expected genome size for NG50 / LG50 (-G, 0 = disabled).")] long genomeSize = 0,
        [Description("Count every residue, not only ACGT (--count-ambig).")] bool countAmbiguous = false,
        [Description("Trim lower-case (masked) residues from both ends first (--trim-masked).")] bool trimMasked = false,
        [Description("FASTA header comments parallel to sequences (optional), used by the chastity filter.")] string?[]? comments = null,
        [Description("Discard records whose comment is N:Y:... (--chastity, default true).")] bool chastity = true)
    {
        if (sequences is null) throw new ArgumentException("Sequences cannot be null", nameof(sequences));
        if (comments != null && comments.Length != sequences.Length) throw new ArgumentException("comments must parallel sequences", nameof(comments));
        var recs = sequences.Select((s, i) => new global::Seqeron.Genomics.Alignment.AbyssFacSequence(s, comments?[i]));
        var c = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateAbyssContiguity(recs, minLength, genomeSize, countAmbiguous, trimMasked, chastity);
        return new AbyssContiguityResult(c.Count, c.CountAtLeastMin, c.L50, c.Min, c.N75, c.N50, c.N25, c.ESize, c.Max, c.Sum, c.LG50, c.NG50,
            global::Seqeron.Genomics.Alignment.SequenceAssembler.FormatAbyssContiguity(c, minLength));
    }

    [McpServerTool(Name = "estimate_insert_size", Title = "Assembly — Estimate Library Insert Size (BESST)", ReadOnly = true)]
    [Description("Library insert-size mean/stddev from the template lengths of mapped pairs as BESST 2.2.8 does (libmetrics.get_metrics/getdistr): (1) tail trimming: repeat { drop observations farther than 1.5*MaxObsDistr(n, 0.95) standard deviations from the mean (normal quantile, Abramowitz & Stegun 26.2.23) and recompute } until none is dropped; (2) contig-length bias adjustment: each insert size i is weighted 1/max(S_i - (i-1)*N_i, 10000) with N_i, S_i = number and total length of the (<= maxContigs longest, BESST 1000) contigs not shorter than i (weights constant without contigLengths); mean, population stddev, skewness, median and the windowed mode of the weighted histogram; (3) log-normal decision: skewness > 0.5 and ln(median) > ln(mode) gives logNormalMu = ln(median), logNormalSigma = sqrt(ln(median) - ln(mode)). Insert = |tlen| for FR libraries, |tlen| + 2*read length for RF (the caller's job).")]
    public static InsertSizeResult EstimateInsertSize(
        [Description("Insert sizes (>= 0) of the uniquely, properly mapped pairs.")] int[] observedInserts,
        [Description("Lengths of the assembly's contigs (the maxContigs longest are used) for the bias weights; omit for constant weights.")] int[]? contigLengths = null,
        [Description("Minimum number of observations (>= 3); BESST requires more than 1000 (default 1000).")] int minObservations = 1000,
        [Description("Number of longest contigs used for the bias weights (>= 1; BESST uses 1000, default 1000).")] int maxContigs = 1000)
    {
        if (observedInserts is null)
            throw new ArgumentException("Observed inserts cannot be null", nameof(observedInserts));

        var e = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateInsertSize(observedInserts, contigLengths, minObservations, maxContigs);
        return new InsertSizeResult(e.Mean, e.StdDev, e.Skewness, e.UnadjustedMean, e.UnadjustedStdDev, e.UnadjustedSkewness,
            e.Median, e.Mode, e.LogNormal, e.LogNormalMu, e.LogNormalSigma, e.Observations, e.Retained);
    }

    [McpServerTool(Name = "bundle_mate_edges", Title = "Assembly — Bundle Mate-Edges (Huson et al. 2002)", ReadOnly = true)]
    [Description("Edge bundling of Huson, Reinert & Myers 2002 (section 2.2) for the mate-edges between the same two contig ends: repeatedly take a median-length edge e (lower median for an even count), bundle every remaining edge within 3 sigma(e) of l(e) with it; bundle length = sum(l/sigma^2)/sum(1/sigma^2), sigma = 1/sqrt(sum(1/sigma^2)), weight = sum of weights. Use mateEdgeLength-style per-pair lengths l(e) = m - (l(B) - p1(f)) - p1(g) as input; a bundle's length rounded and its weight are the gapSize and weight of a scaffold_contigs link.")]
    public static MateEdgeBundlesResult BundleMateEdges(
        [Description("Mate-edges {length, stdDev (> 0), weight? (>= 1, default 1)}.")] MateEdgeDto[] edges)
    {
        if (edges is null)
            throw new ArgumentException("Edges cannot be null", nameof(edges));

        var bundles = global::Seqeron.Genomics.Alignment.SequenceAssembler.BundleMateEdges(
            edges.Select(e => new global::Seqeron.Genomics.Alignment.SequenceAssembler.MateEdge(e.Length, e.StdDev, e.Weight)).ToList());
        return new MateEdgeBundlesResult(bundles.Select(b => new MateEdgeDto(b.Length, b.StdDev, b.Weight)).ToArray());
    }

    [McpServerTool(Name = "build_scaffold_links", Title = "Assembly — Build Scaffold Links from Read Pairs (SSPACE)", ReadOnly = true)]
    [Description("Scaffolding links from read pairs aligned to contig ends, with the link counting and filters of SSPACE-Basic v2.0 (Boetzer et al. 2011): a pair on two contigs is placed on the contig ends by its strands and the library orientation (FR, RF, FF, RR), its distance d = insert - ((len(A) - start(A)) + start(B)) must be >= -insertSizeError*insert, and pairs are bundled per contig-end pair (mirror counted too). Repeat/branch filter: an end whose two best partners (>= minLinks links each) are not linked to each other loses all links when the ratio of their link counts or of their links per available space is >= maxLinkRatio (or the two disagree on the best partner); otherwise only the best partner is kept. The chains of the SSPACE layout are returned as links (weight = number of pairs, gapSize = mean distance truncated toward zero, or the GapEst ML estimate with maximumLikelihoodGaps) ready for scaffold_contigs. Pairs on one contig and on contigs shorter than minContigLength are ignored; with Read1/Read2 given, duplicate pairs (also as reverse complement) count once.")]
    public static ScaffoldLinksResult BuildScaffoldLinks(
        [Description("Contig lengths (each >= 1).")] int[] contigLengths,
        [Description("Aligned read pairs {contig1, start1 (0-based leftmost), length1, reverse1, contig2, start2, length2, reverse2, read1?, read2?}; mate 1 = first mate of the library orientation.")] ReadPairPlacementDto[] placements,
        [Description("Library insert size (SSPACE insert_size, > 0).")] double insertMean,
        [Description("Insert size standard deviation (>= 0; > 0 unless insertSizeError is given and the optional outputs are off).")] double insertStdDev,
        [Description("SSPACE -k: minimum number of links (>= 1, default 5).")] int minLinks = 5,
        [Description("SSPACE -a: maximum link ratio in [0, 1] (default 0.7).")] double maxLinkRatio = 0.7,
        [Description("Library orientation FR (default), RF, FF or RR (mate 1 then mate 2).")] string orientation = "FR",
        [Description("SSPACE -z: contigs shorter than this are not scaffolded (default 0).")] int minContigLength = 0,
        [Description("SSPACE insert size error fraction: pairs with distance below -error*insert are rejected (default insertStdDev/insertMean).")] double? insertSizeError = null,
        [Description("Use the GapEst maximum-likelihood gap (estimate_gap_size) instead of the truncated mean distance (default false).")] bool maximumLikelihoodGaps = false,
        [Description("Report stdDev = insertStdDev/sqrt(links) on each link (default false = 0).")] bool reportStdDev = false)
    {
        if (contigLengths is null)
            throw new ArgumentException("Contig lengths cannot be null", nameof(contigLengths));
        if (placements is null)
            throw new ArgumentException("Placements cannot be null", nameof(placements));
        if (!Enum.TryParse<global::Seqeron.Genomics.Alignment.SequenceAssembler.LibraryOrientation>(orientation, ignoreCase: true, out var ori)
            || !Enum.IsDefined(ori) || orientation.Length != 2)
            throw new ArgumentException("orientation must be one of FR, RF, FF, RR.", nameof(orientation));

        var links = global::Seqeron.Genomics.Alignment.SequenceAssembler.BuildScaffoldLinks(
            contigLengths,
            placements.Select(p => new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPairPlacement(
                p.Contig1, p.Start1, p.Length1, p.Reverse1, p.Contig2, p.Start2, p.Length2, p.Reverse2, p.Read1, p.Read2)),
            insertMean, insertStdDev, minLinks, maxLinkRatio, ori, minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev);
        return new ScaffoldLinksResult(links.Select(l =>
            new ContigLinkInput(l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight, l.StdDev)).ToArray());
    }

    [McpServerTool(Name = "build_scaffold_links_from_pairs", Title = "Assembly — Scaffold Links from Unaligned Read Pairs", ReadOnly = true)]
    [Description("End-to-end SSPACE-Basic scaffolding links from unaligned read pairs, as sspace 2.1.1 -x 0 computes them for one library (default placement 'sspace'): contigs shorter than minContigLength (-z) are removed before mapping, pairs with an N are dropped, both mates are mapped as bowtie -v maxMismatches -m 1 (Hamming distance, both strands, only reads with exactly one alignment) onto the first and last insert*(1+error)+200 bases of contigs longer than twice that + 100, and a pair needs both mates mapped. The placements feed build_scaffold_links, so counting, duplicate-pair filter, -k / -a filters, layout and options are those of build_scaffold_links; link indices refer to the input contigs; the result feeds scaffold_contigs. The generic placement models 'bowtie2' (Bowtie 2 end-to-end heuristic, the former default), 'bowtie2-exhaustive' and 'bowtie1-exact' place on the whole contigs and are not what SSPACE does.")]
    public static ScaffoldLinksResult BuildScaffoldLinksFromPairs(
        [Description("Contig sequences (non-empty).")] string[] contigs,
        [Description("Read pairs {read1, read2} in the library's sequenced orientation.")] ReadPairDto[] pairs,
        [Description("Library insert size (SSPACE insert_size, > 0).")] double insertMean,
        [Description("Insert size standard deviation (>= 0; > 0 unless insertSizeError is given and the optional outputs are off).")] double insertStdDev,
        [Description("SSPACE -k: minimum number of links (>= 1, default 5).")] int minLinks = 5,
        [Description("SSPACE -a: maximum link ratio in [0, 1] (default 0.7).")] double maxLinkRatio = 0.7,
        [Description("Library orientation FR (default), RF, FF or RR (mate 1 then mate 2).")] string orientation = "FR",
        [Description("SSPACE -z: contigs shorter than this are not scaffolded (default 0).")] int minContigLength = 0,
        [Description("SSPACE insert size error fraction (default insertStdDev/insertMean).")] double? insertSizeError = null,
        [Description("Use the GapEst maximum-likelihood gap instead of the truncated mean distance (default false).")] bool maximumLikelihoodGaps = false,
        [Description("Report stdDev = insertStdDev/sqrt(links) on each link (default false = 0).")] bool reportStdDev = false,
        [Description("Bowtie -m 1: use only uniquely placed mates (default true); false needs one of the generic placement models.")] bool uniqueOnly = true,
        [Description("Read mapping: 'sspace' (default, the SSPACE-Basic mapping step: bowtie -v maxMismatches -m 1 on contig edges; reproduces the real sspace 2.1.1 links, repeat decisions and read-pair statistics), 'bowtie2' (Bowtie 2 end-to-end heuristic search on whole contigs, reads with mismatches and indels are placed; the former default), 'bowtie2-exhaustive' (exhaustive end-to-end placement) or 'bowtie1-exact' (whole-read exact matches on whole contigs).")] string placement = "sspace",
        [Description("SSPACE -g (0-3): mismatches allowed per read, only with placement 'sspace' (default 0).")] int maxMismatches = 0)
    {
        if (contigs is null)
            throw new ArgumentException("Contigs cannot be null", nameof(contigs));
        if (pairs is null)
            throw new ArgumentException("Pairs cannot be null", nameof(pairs));
        if (!Enum.TryParse<global::Seqeron.Genomics.Alignment.SequenceAssembler.LibraryOrientation>(orientation, ignoreCase: true, out var ori)
            || !Enum.IsDefined(ori) || orientation.Length != 2)
            throw new ArgumentException("orientation must be one of FR, RF, FF, RR.", nameof(orientation));

        string model = placement?.Trim().ToLowerInvariant() ?? "";
        var links = global::Seqeron.Genomics.Alignment.SequenceAssembler.BuildScaffoldLinksFromPairs(
            contigs, pairs.Select(p => (p.Read1, p.Read2)).ToList(), insertMean, insertStdDev, minLinks, maxLinkRatio, ori,
            minContigLength, insertSizeError, maximumLikelihoodGaps, reportStdDev,
            model switch
            {
                "sspace" or "" => null,
                "bowtie2" => global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.EndToEnd,
                "bowtie2-exhaustive" or "bowtie2_exhaustive" => global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.Exhaustive,
                "bowtie1-exact" or "bowtie1_exact" or "bowtie1exact" => global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.Bowtie1Exact,
                _ => throw new ArgumentException("placement must be 'sspace', 'bowtie2', 'bowtie2-exhaustive' or 'bowtie1-exact'", nameof(placement)),
            }, uniqueOnly, maxMismatches);

        return new ScaffoldLinksResult(links.Select(l =>
            new ContigLinkInput(l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight, l.StdDev)).ToArray());
    }

    [McpServerTool(Name = "sspace_scaffold", Title = "Assembly — SSPACE-Basic Pipeline (Extension, Several Libraries)", ReadOnly = true)]
    [Description("SSPACE-Basic 2.1.1 as a whole (SSPACE_Basic_v2.0.pl, bin/ExtendOrFormatContigs.pl, readLibFiles.pl, PairingAndScaffolding.pl; verified against the real sspace + bowtie 1.3.1 on >= 80 runs per feature; TAB libraries, evidence and dot graph on 150 runs). A library may be a TAB library (tabFile = lines 'contig1 start1 end1 contig2 start2 end2', tab separated; start > end = reverse strand): no mapping and no duplicate filter, only reads within insert*(1+error)+200 of a contig end pair, positions are carried onto the scaffolds of the earlier libraries; not combinable with minContigLength. -T (threads) changes no result and has no parameter. Contigs are upper-cased; with extend (-x 1) the reads that bowtie -v maxMismatches (-g) does not align to the contigs (pairs with an N dropped, both strands stored) extend every contig of >= 16 bases and >= extensionMinOverlap (-m) to the right and, on the reverse complement, to the left: for each overlap length from the longest read - 1 down to -m the reads starting with the contig end vote for their overhang bases; the consensus runs while a position has >= extensionMinReads (-o) votes and its best base beats the second and holds >= extensionMinBaseRatio (-r) of the votes; the extension is kept when a read carrying it lies on the new end; when stuck the contig is trimmed one base up to maxTrim (-t) times (the trimmed bases stay trimmed). With minContigLength (-z) > 0 SSPACE scaffolds the filtered ORIGINAL contigs, not the extended ones. Then every library in turn: both mates are mapped with bowtie -v maxMismatches -m 1 onto the first and last insert*(1+error)+200 bases of the contigs (contigs longer than twice that + 100 are cut to those edges), a pair counts when both mates are unique (duplicate pairs once), links / repeat decisions (-k, -a) / layout are build_scaffold_links, the contigs of a link chain are merged as scaffold_contigs sspaceMinOverlap (-n) does, and the scaffolds (seed contig = longest first) are the contigs of the next library. Returns the final scaffolds, the extended-contig records and counters, and per library the mapping counters, the read-pair statistics of the SSPACE summary file (satisfied / unsatisfied pairs, mean and median insert size from the pairs inside one contig) and the links.")]
    public static SspaceResultDto SspaceScaffold(
        [Description("Contig sequences (non-empty).")] string[] contigs,
        [Description("Libraries in library-file order: {name, pairs[{read1, read2}], insertSize, insertSizeError (0-1), orientation FR|RF|FF|RR}.")] SspaceLibraryDto[] libraries,
        [Description("SSPACE -x 1: extend the contigs with the unmapped reads first (default false).")] bool extend = false,
        [Description("SSPACE -m: minimum overlap with the contig end during the consensus (10-50, default 32).")] int extensionMinOverlap = 32,
        [Description("SSPACE -o: minimum number of reads to call a base (>= 1, default 20).")] int extensionMinReads = 20,
        [Description("SSPACE -r: minimum base ratio (0-1, default 0.9).")] double extensionMinBaseRatio = 0.9,
        [Description("SSPACE -t: bases trimmed from a contig end when it cannot be extended (default 0).")] int extensionMaxTrim = 0,
        [Description("SSPACE -g: mismatches allowed in the Bowtie mapping, extension and pairing (0-3, default 0).")] int maxMismatches = 0,
        [Description("SSPACE -z: minimum contig length used for scaffolding (default 0).")] int minContigLength = 0,
        [Description("SSPACE -k: minimum number of links (>= 1, default 5).")] int minLinks = 5,
        [Description("SSPACE -a: maximum link ratio in [0, 1] (default 0.7).")] double maxLinkRatio = 0.7,
        [Description("SSPACE -n: minimum overlap to merge two joined contigs (default 15).")] int minContigOverlap = 15,
        [Description("SSPACE -u: unpaired reads for the extension (optional).")] string[]? unpairedReads = null,
        [Description("Names of the contigs (first word of their FASTA headers) used in TAB files; default contig0, contig1, ...")] string[]? contigNames = null,
        [Description("SSPACE -p 1: also return the .dot graph of the final scaffolds (changes no result).")] bool dotGraph = false)
    {
        if (contigs is null)
            throw new ArgumentException("Contigs cannot be null", nameof(contigs));
        if (libraries is null)
            throw new ArgumentException("Libraries cannot be null", nameof(libraries));
        var libs = new List<global::Seqeron.Genomics.Alignment.SspaceLibrary>();
        foreach (var l in libraries)
        {
            if (l is null || (l.Pairs is null && l.TabFile is null) || string.IsNullOrEmpty(l.Name))
                throw new ArgumentException("Every library needs a name and pairs (or a tabFile).", nameof(libraries));
            if (l.TabFile is not null && l.Pairs is { Length: > 0 })
                throw new ArgumentException("A TAB library has no read pairs.", nameof(libraries));
            if (!Enum.TryParse<global::Seqeron.Genomics.Alignment.SequenceAssembler.LibraryOrientation>(l.Orientation, ignoreCase: true, out var ori)
                || !Enum.IsDefined(ori) || l.Orientation.Length != 2)
                throw new ArgumentException("orientation must be one of FR, RF, FF, RR.", nameof(libraries));
            libs.Add(new global::Seqeron.Genomics.Alignment.SspaceLibrary(l.Name, (l.Pairs ?? []).Select(p => (p.Read1, p.Read2)).ToList(), l.InsertSize, l.InsertSizeError, ori)
            {
                TabRecords = l.TabFile is null ? null : global::Seqeron.Genomics.Alignment.SequenceAssembler.ParseSspaceTabFile(l.TabFile),
            });
        }
        var options = new global::Seqeron.Genomics.Alignment.SspaceOptions(
            extend,
            new global::Seqeron.Genomics.Alignment.SspaceExtensionOptions(extensionMinOverlap, extensionMinReads, extensionMinBaseRatio, extensionMaxTrim, maxMismatches),
            maxMismatches, minContigLength, minLinks, maxLinkRatio, minContigOverlap) { ContigNames = contigNames };
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.RunSspace(contigs, libs, options, unpairedReads);
        return new SspaceResultDto(
            r.Scaffolds.ToArray(),
            r.Extension?.Contigs.Select(c => new SspaceExtendedContigDto(c.Header, c.Sequence, c.Reads, c.Coverage, c.Extended)).ToArray(),
            r.Extension?.UnmappedReads, r.Extension?.ContigsWithN, r.Extension?.ContigsExtended,
            r.Libraries.Select(l => new SspaceLibraryStatsDto(
                l.Library, l.ReadsAligned, l.PairsFound, l.Statistics.PairsUsed, l.Statistics.SatisfiedWithinContigs, l.Statistics.UnsatisfiedDistanceWithinContigs,
                l.Statistics.IllogicalWithinContigs, l.Statistics.SatisfiedAcrossContigs, l.Statistics.UnsatisfiedAcrossContigs, l.Statistics.InsertSizePairs,
                l.Statistics.MeanInsertSize, l.Statistics.MedianInsertSize,
                l.Links.Select(k => new ContigLinkInput(k.Contig1, k.Contig2, k.GapSize, k.Contig1Reversed, k.Contig2Reversed, k.Weight, k.StdDev)).ToArray())).ToArray(),
            r.Evidence, dotGraph ? global::Seqeron.Genomics.Alignment.SequenceAssembler.SspaceDotGraph(r) : null);
    }

    [McpServerTool(Name = "assemble_de_bruijn_multik", Title = "Assembly — Iterative Multi-k de Bruijn (IDBA-UD)", ReadOnly = true)]
    [Description("Iterative multi-k de Bruijn assembly after IDBA-UD (Peng et al. 2012; loneknightpy/idba idba_ud.cpp, assembly_utility.cpp, hash_graph.cpp, hash_aligner.cpp): the first k is the ordinary assemble_de_bruijn assembly (its tip/bubble/coverage cleaning applies to that iteration only; firstIterationHashGraph = IDBA BuildHashGraph: k-mers seen >= minCount times + InsertInternalKmers + read edges); after every iteration but the last the reads are aligned to the contigs (HashAligner: seed k-mers of the contigs of >= minContigLength at every 2nd position, unique placement with (int)(len*similar) matches) and corrected (CorrectReads: contig positions confirmed by the read votes (top > 4x second, >= 4, covered >= readLength/3 from the read ends), reads with <= maxMismatch differences and all bases confirmed are replaced by the contig) unless correctReads = false (--no_correct); for each further k the k-mer set is the k-mers of the previous contigs plus the read k-mers whose contained k'-mers are all k'-mers of the first/last min(k,|contig|) bases of a (re-assembled) previous contig (IDBA IterateHashGraph/InsertIterativeKmers), kept when seen at least minSupport times; the edges are the read/contig adjacencies ((k+1)-mers whose k-mers are vertices, IDBA InsertExistKmers + RefreshEdges; readAdjacencyEdges = false = every (k-1)-overlap) and the contigs are the unitigs, so previous contigs are extended and joined through the reads. Read adjacency edges and correction need the double-stranded model. idbaContigGraph = true switches on the IDBA-UD ContigGraph + LocalAssembler pipeline (graph/contig_graph.cpp, assembly/local_assembler.cpp): BuildHashGraph first iteration with k-mer counts, then per k the unitigs go through RemoveDeadEnd(minContigLength), RemoveBubble + MergeSimilarPath (idbaBubble), RemoveLocalLowCoverage(min_cover, minContigLength, 0.1) and IterateLocalCoverage with ratio max(0.5 or 0.2 at the last k, 2/mean count) (idbaCoverage); the old contigs of the next k are the corrected contigs + local contigs + the pre-coverage graph contigs; the local assembler (idbaLocalAssembly) assembles the mates (read 2i+1 of read 2i, so reads must be given as consecutive mates) of reads aligned within the insert range of a contig end with k = idbaInnerMinK, +idbaInnerStep ... up to the next k (RemoveDeadEnd(2k), RemoveBubble, IterateCoverage(2k, 1, percentile)) unless the insert size estimate is invalid; minContigLength is then IDBA's single --min_contig (dead-end length, aligner index, local-contig filter, output filter); clipTips/removeBubbles/coverageCutoff/firstIterationHashGraph are ignored. Single thread; hash-table iteration order is replaced by sorted order and std::sort is libstdc++'s. idbaPreCorrection adds IDBA --pre_correction. Scaffolding (ScaffoldGraph) and the extra read levels are assemble_idba_ud.")]
    public static AssemblyResultDto AssembleDeBruijnMultiK(
        [Description("Input sequence reads (non-ACGT read as A, as assemble_de_bruijn).")] string[] reads,
        [Description("Strictly increasing k sizes (each >= 2), e.g. [21, 41, 61].")] int[] kSizes,
        [Description("Minimum contig length of the result (bp, default 200 = IDBA-UD --min_contig, idba_ud.cpp:79); intermediate contigs are not filtered.")] int minContigLength = SourceIdbaMinContigLength,
        [Description("IDBA --min_support: minimum number of read occurrences of an iterative k-mer (>= 1, default 1).")] int minSupport = 1,
        [Description("Double-stranded model (default true).")] bool includeReverseComplement = true,
        [Description("Tip clipping of the first iteration (default true).")] bool clipTips = true,
        [Description("Bubble removal of the first iteration (default true).")] bool removeBubbles = true,
        [Description("Coverage cut-off of the first iteration (Velvet -cov_cutoff; 0 = off).")] double coverageCutoff = 0,
        [Description("Hash-graph edges of the later iterations are the read/contig adjacencies (IDBA HashGraph, default true); false = every (k-1)-overlap of the k-mer set.")] bool readAdjacencyEdges = true,
        [Description("Align the reads to the contigs and correct them between the iterations (IDBA default true; false = --no_correct).")] bool correctReads = true,
        [Description("IDBA --similar: a read aligns with at least (int)(length*similar) matches (default 0.95, in (0, 1]).")] double similar = 0.95,
        [Description("IDBA --max_mismatch: a read is corrected only with at most this many differences from the contig (default 3).")] int maxMismatch = 3,
        [Description("IDBA --seed_kmer: seed k-mer size of the read aligner (default 30; reads shorter never align).")] int seedKmerSize = 30,
        [Description("First iteration by IDBA BuildHashGraph (k-mers seen >= minCount times + internal k-mers + read edges) instead of assemble_de_bruijn (default false).")] bool firstIterationHashGraph = false,
        [Description("IDBA --min_count of the first-iteration hash graph (default 2, >= 1).")] int minCount = 2,
        [Description("Run the IDBA-UD ContigGraph stages and LocalAssembler (default false; reads must be consecutive mates for the local assembly; needs includeReverseComplement).")] bool idbaContigGraph = false,
        [Description("Contig graph: bubble removal + MergeSimilarPath (false = IDBA --no_bubble; default true; only with idbaContigGraph).")] bool idbaBubble = true,
        [Description("Contig graph: local low-coverage removal (false = IDBA --no_coverage; default true; only with idbaContigGraph).")] bool idbaCoverage = true,
        [Description("Local assembly of reads whose mates align near contig ends (false = IDBA --no_local; default true; only with idbaContigGraph).")] bool idbaLocalAssembly = true,
        [Description("IDBA --inner_mink: first k of the local assembler (default 10, >= 2).")] int idbaInnerMinK = 10,
        [Description("IDBA --inner_step: k step of the local assembler (default 5, >= 1).")] int idbaInnerStep = 5,
        [Description("IDBA --pre_correction: before the main loop assemble at k = (first + last k) / 2, align the reads to those contigs and correct them; the corrected reads feed every iteration (default false; only with idbaContigGraph and correctReads).")] bool idbaPreCorrection = false)
    {
        if (kSizes is null)
            throw new ArgumentException("kSizes cannot be null", nameof(kSizes));
        var contigGraph = idbaContigGraph
            ? new global::Seqeron.Genomics.Alignment.IdbaContigGraphOptions(idbaBubble, idbaCoverage, idbaLocalAssembly, idbaInnerMinK, idbaInnerStep, idbaPreCorrection)
            : null;
        return ToAssemblyDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnMultiK(
            reads ?? Array.Empty<string>(), kSizes, minContigLength, minSupport, includeReverseComplement, clipTips, removeBubbles, coverageCutoff,
            readAdjacencyEdges, correctReads, new global::Seqeron.Genomics.Alignment.IdbaCorrectionOptions(similar, maxMismatch, seedKmerSize),
            firstIterationHashGraph, minCount, contigGraph));
    }

    [McpServerTool(Name = "assemble_idba_ud", Title = "Assembly — IDBA-UD with Pre-correction and Scaffolding", ReadOnly = true)]
    [Description("The whole idba_ud program (Peng et al. 2012; loneknightpy/idba release/idba_ud.cpp, graph/scaffold_graph.cpp, assembly/assembly_utility.cpp, basic/math.cpp) on in-memory reads: the contig-graph multi-k assembly of assemble_de_bruijn_multik (BuildHashGraph, ContigGraph stages, CorrectReads, LocalAssembler; the reads must be consecutive mates) with --pre_correction (preCorrection: one assembly at k = (first + last k) / 2, alignment and read correction before the main loop), the long reads (--long_read) and the reads of the extra levels (--read_level_2..5, extraLibraries) as uncorrected k-mer sources of every hash graph, then the Scaffold stage on the contigs of the last k (all lengths): per library (the reads are level 0, extraLibraries the levels 2-5) the reads are aligned (unique placements, --similar, --seed_kmer), the insert size is estimated (EstimateDistance, rejected when median < 0 or sd > 2 median), pairs of two different contigs longer than minContigLength become scaffold-graph pairs, BuildEdges + FilterEdges(minPairs, 4 sd) + ParseEdges (edges below 0.3 of the expected pair count, ExpectedEdges with the table normal CDF of math.cpp, or with distance > 0.75 median or < -2 sd - k are dropped) + RemoveTransitiveConnections + Assemble (a vertex is extended while it has exactly one edge and the next vertex exactly one back edge) per level, the paths of a level are the vertices of the next; gaps are runs of N, negative gaps overlap. Single thread; hash-table order replaced by sorted order; a trailing odd read of a library is ignored. Not modelled: ParseEdges(is_uneven), AssembleMulti (never called by idba_ud).")]
    public static IdbaUdResultDto AssembleIdbaUd(
        [Description("Paired reads (mates adjacent: read 2i and 2i + 1), the --read file; level 0 of the scaffolding (original, uncorrected reads).")] string[] reads,
        [Description("Strictly increasing k sizes (each >= 2), e.g. [20, 40, 60, 80, 100].")] int[] kSizes,
        [Description("IDBA --min_contig (default 200): dead-end length, aligner index, local-contig filter, output filter, scaffold pair filter.")] int minContigLength = SourceIdbaMinContigLength,
        [Description("IDBA --min_support (>= 1, default 1).")] int minSupport = 1,
        [Description("IDBA --min_count of the first hash graph (>= 1, default 2).")] int minCount = 2,
        [Description("Align and correct the reads between the iterations (false = --no_correct; also disables pre-correction).")] bool correctReads = true,
        [Description("IDBA --similar (default 0.95).")] double similar = 0.95,
        [Description("IDBA --max_mismatch (default 3).")] int maxMismatch = 3,
        [Description("IDBA --seed_kmer (default 30).")] int seedKmerSize = 30,
        [Description("Bubble removal + MergeSimilarPath (false = --no_bubble).")] bool bubble = true,
        [Description("Local low-coverage removal (false = --no_coverage).")] bool coverage = true,
        [Description("Local assembly (false = --no_local).")] bool localAssembly = true,
        [Description("IDBA --inner_mink (default 10).")] int innerMinK = 10,
        [Description("IDBA --inner_step (default 5).")] int innerStep = 5,
        [Description("IDBA --pre_correction (default false).")] bool preCorrection = false,
        [Description("Run the scaffolding stage (default true; false = contigs only).")] bool scaffold = true,
        [Description("IDBA --min_pairs (default 3).")] int minPairs = 3,
        [Description("Paired-read libraries of --read_level_2..5 (at most 4), each with adjacent mates; they are also assembly input as long reads.")] string[][]? extraLibraries = null,
        [Description("--long_read sequences (assembly input only).")] string[]? longReads = null,
        [Description("false (default) = a NaN/infinite normal-CDF argument of the scaffolder (insert-size sd = 0) evaluates to its limit; true = fail like the reference, whose NormalCDF reads normal_cdf_table[INT_MIN] and crashes (real idba_ud 1.1.3: segmentation fault).")] bool throwOnReferenceUndefinedNormalCdf = false)
    {
        if (kSizes is null)
            throw new ArgumentException("kSizes cannot be null", nameof(kSizes));
        var opts = new global::Seqeron.Genomics.Alignment.IdbaCorrectionOptions(similar, maxMismatch, seedKmerSize);
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleIdbaUd(
            reads ?? Array.Empty<string>(), kSizes, minContigLength, minSupport, minCount, correctReads, opts,
            new global::Seqeron.Genomics.Alignment.IdbaContigGraphOptions(bubble, coverage, localAssembly, innerMinK, innerStep, preCorrection),
            scaffold ? new global::Seqeron.Genomics.Alignment.IdbaScaffoldOptions(minPairs, minContigLength, opts, throwOnReferenceUndefinedNormalCdf) : null,
            extraLibraries?.Select(l => (IReadOnlyList<string>)(l ?? Array.Empty<string>())).ToList(), longReads);
        var levels = r.Scaffolds?.Levels.Select(l => new IdbaScaffoldLevelDto(
            l.Scaffolds.ToArray(), l.Library?.Mean, l.Library?.StdDev, l.Edges)).ToArray() ?? Array.Empty<IdbaScaffoldLevelDto>();
        return new IdbaUdResultDto(ToAssemblyDto(r.Assembly), levels, r.Scaffolds?.Scaffolds.ToArray() ?? Array.Empty<string>());
    }

    [McpServerTool(Name = "process_sga_string_graph", Title = "Assembly — SGA Containment Removal with Remodelling", ReadOnly = true)]
    [Description("By default the whole of sga assemble 0.10.15 on an SGA string graph given as records (exact-mode containment removal, simplify, 10 trim rounds below 300 bp, 3 smoothing rounds, contig-N ids; fullAssemble=false, exactMode=false, simplify=false, smoothingRounds=0 keeps only the containment primitives). Loads the graph from ASQG records (vertices with sequences, overlaps with match intervals) as SGUtil::loadASQG does (twin edge pairs, containment edges, super repeats above maxEdges, SGDuplicateVisitor) and runs SGA's containment visitors (jts/sga master SGVisitors.cpp, SGAlgorithms.cpp, StringGraph/RemovalAlgorithm.cpp): removeIdentical = SGIdenticalRemoveVisitor (a contained vertex with an identical-sequence containment neighbour is deleted without remodelling); removeContained = while (hasContainment) SGContainRemoveVisitor: for each contained vertex, unless the graph has transitive edges (hasTransitive) or is in exact mode, the edges the neighbours need once the vertex is gone are added first (remodelVertexForExcision: computeRequiredOverlaps = findPotentialOverlaps through the deleted vertex's edges with the error rate checked on the sequences + eliminateReachableEdges with isOverlapTransitive/inferTransitiveOverlap, shortest edge first), then the vertex and its edges are deleted. errorRate is rounded to single precision as SGA stores it. Vertices are visited in the bucket order of SGA's sparse_hash_map (hashOrder = true, default; hashOrder = false: ascending id order, the earlier convention). Returns the remaining vertices with their adjacency lists in SGA order. simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as \">variant-N/0 length\" and every removed walk as \">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length\" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.")]
    public static SgaGraphResultDto ProcessSgaStringGraph(
        [Description("Vertices {id, sequence, substringContained} (unique ids).")] SgaVertexInputDto[] vertices,
        [Description("Overlaps {id1, id2, start1, end1, length1, start2, end2, length2, isReverse, numDiffs} in file order (match intervals inclusive, 0-based).")] SgaOverlapInputDto[] overlaps,
        [Description("ASQG header ER: error rate (single-precision rounded).")] double errorRate = 0.0,
        [Description("ASQG header OL: minimum overlap used when remodelling.")] int minOverlap = 0,
        [Description("ASQG header HT: the overlap set still holds transitive edges (no remodelling).")] bool hasTransitive = false,
        [Description("No remodelling of the neighbours of removed contained reads (default true, sga assemble 0.10.15).")] bool exactMode = true,
        [Description("loadASQG -m: overlaps with a smaller match are not loaded.")] int loadMinOverlap = 0,
        [Description("--max-edges (default 128): super-repeat threshold.")] int maxEdges = 128,
        [Description("Run SGIdenticalRemoveVisitor first (default false).")] bool removeIdentical = false,
        [Description("Run the SGContainRemoveVisitor rounds (default true).")] bool removeContained = true,
        [Description("sga assemble Bigraph::simplify: merge unbranched chains into single vertices (default true; always run with fullAssemble).")] bool simplify = true,
        [Description("sga assemble --bubble: SGSmoothingVisitor rounds after the first simplify (implies simplify; default 3 as sga assemble, 0 = off).")] int smoothingRounds = 3,
        [Description("-d maximum fraction of differing alignment columns between a removed and the kept walk (default 0.05f).")] double maxBubbleDivergence = 0.05f,
        [Description("-g maximum fraction of gap columns (default 0.01f).")] double maxBubbleGapDivergence = 0.01f,
        [Description("--max-indel maximum cumulative gap length (default 20).")] int maxBubbleIndelLength = 20,
        [Description("Keep the vertices in the bucket order of SGA's google::sparse_hash_map (default true, the order of the real program: visitor order, which vertex absorbs which in simplify, result order); false = ascending id order (the earlier convention).")] bool hashOrder = true,
        [Description("Run the whole sga assemble step order: containment rounds, simplify, trim rounds, simplify, smoothing, simplify, rename contig-N (default true). false together with exactMode=false, simplify=false, smoothingRounds=0 gives the containment-only graph primitive.")] bool fullAssemble = true,
        [Description("-x trim rounds with fullAssemble (default 10).")] int trimRounds = 10,
        [Description("-l: branches and islands shorter than this are trimmed with fullAssemble (default 300, as the real program).")] int trimLength = 300)
    {
        if (vertices is null)
            throw new ArgumentException("Vertices cannot be null", nameof(vertices));
        if (overlaps is null)
            throw new ArgumentException("Overlaps cannot be null", nameof(overlaps));
        ArgumentOutOfRangeException.ThrowIfNegative(smoothingRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(trimRounds);
        ArgumentOutOfRangeException.ThrowIfNegative(trimLength);
        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.ProcessSgaStringGraph(
            vertices.Select(v => new global::Seqeron.Genomics.Alignment.SgaVertexInput(v.Id, v.Sequence, v.SubstringContained)).ToList(),
            overlaps.Select(o => new global::Seqeron.Genomics.Alignment.SgaOverlapInput(
                o.Id1, o.Id2, o.Start1, o.End1, o.Length1, o.Start2, o.End2, o.Length2, o.IsReverse, o.NumDiffs)).ToList(),
            new global::Seqeron.Genomics.Alignment.SgaGraphOptions(errorRate, minOverlap, hasTransitive, exactMode, loadMinOverlap, maxEdges, Simplify: simplify,
                SmoothingRounds: smoothingRounds, MaxBubbleDivergence: maxBubbleDivergence, MaxBubbleGapDivergence: maxBubbleGapDivergence, MaxBubbleIndelLength: maxBubbleIndelLength, HashOrder: hashOrder,
                FullAssemble: fullAssemble, TrimRounds: trimRounds, TrimLength: trimLength),
            removeIdentical, removeContained);
        return new SgaGraphResultDto(
            r.Vertices.Select(v => new SgaVertexDto(v.Id, v.Contained,
                v.Edges.Select(e => new SgaEdgeDto(e.To, e.Antisense, e.ReverseComplement, e.MatchStart, e.MatchEnd, e.SeqLength)).ToArray(), v.Sequence, v.Coverage)).ToArray(),
            r.HasContainment, r.ContainRounds, r.IdenticalRemoved, r.ContainedRemoved, r.DuplicateEdgesRemoved, r.SimpleBubblesRemoved, r.ComplexBubblesRemoved, r.VariantsFasta);
    }

    [McpServerTool(Name = "sga_filter_reads", Title = "Assembly — SGA Read Filter (duplicates, substrings, rare k-mers)", ReadOnly = true)]
    [Description("sga filter (Simpson & Durbin 2012 \"Read filtering\"; jts/sga master filter.cpp, QCProcess.cpp / QCProcess.h): the reads are indexed (FM-index of the read set, as sga index) and every read, in input order, goes through QCProcess::process. (1) Duplicate check (checkDuplicates): the read and its reverse complement are located in the index; a read with a base to the left or right of any occurrence (a proper substring of another read, either strand) is removed; of the remaining full-length copies (identical or reverse-complement-identical) only the first is kept; substringOnly keeps every full-length copy. (2) K-mer check (checkKmer, only for reads that passed (1)): every k-mer of the read must occur MORE than kmerThreshold times in the read set (the source tests count <= threshold, although the help text says at least N), counting forward and reverse-complement occurrences (sum, or the minimum with kmerBothStrand); a read shorter than k fails. (3) checkHomopolymer (default off): a longest homopolymer run of 6-24 bases is looked up in its 51-mer context (at least 5 bases on both sides) with the run length changed by -2..+2 (counts of both strands); the read is removed when the dominant length differs, the observed length is seen fewer than 10 times and under (double)0.1f of the dominant count. (4) checkLowComplexity (default off): a read with more than 90 % of one base is removed. A discarded read is reported with the first failing check in the order duplicate, k-mer, homopolymer, low complexity; passFasta is the kept reads as \">id\\nSEQ\\n\" (sga's READSFILE.filter.pass.fa), discardFasta the removed ones with \",seqrank=N\" (0-based input position) appended to the id (READSFILE.discard.fa). Reads are A/C/G/T only (sga preprocess has removed or permuted ambiguous bases); the index is built over all input reads, discarded ones included, as sga filter does (it rebuilds the index afterwards).")]
    public static SgaFilterResultDto SgaFilterReads(
        [Description("Reads {id, sequence} in input order (A, C, G, T; either case).")] SgaFilterReadInputDto[] reads,
        [Description("-k k-mer length of the k-mer check (default 27).")] int kmerLength = 27,
        [Description("-x k-mer threshold: every k-mer must occur more than this many times (default 3).")] int kmerThreshold = 3,
        [Description("false = --no-kmer-check (default true).")] bool checkKmer = true,
        [Description("--kmer-both-strand: minimum of the forward and reverse-complement counts instead of their sum (default false).")] bool kmerBothStrand = false,
        [Description("false = --no-duplicate-check (default true).")] bool checkDuplicates = true,
        [Description("--substring-only: remove only substring reads, keep full-length duplicates (default false).")] bool substringOnly = false,
        [Description("--homopolymer-check (default false).")] bool checkHomopolymer = false,
        [Description("--low-complexity-check (default false).")] bool checkLowComplexity = false)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));
        global::Seqeron.Genomics.Alignment.SgaFilterResult r;
        try
        {
            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.SgaFilterReads(
                reads.Select(x => new global::Seqeron.Genomics.Alignment.SgaFilterInput(x?.Id!, x?.Sequence!)).ToList(),
                new global::Seqeron.Genomics.Alignment.SgaFilterOptions(kmerLength, kmerThreshold, checkKmer, kmerBothStrand, checkDuplicates, substringOnly, checkHomopolymer, checkLowComplexity));
        }
        catch (ArgumentOutOfRangeException e)
        {
            throw new ArgumentException(e.Message, e.ParamName == "options" ? nameof(kmerLength) : e.ParamName, e);
        }

        return new SgaFilterResultDto(
            r.Reads.Select(x => new SgaFilterReadDto(x.Id, x.Rank, x.Passed, x.Failure switch
            {
                global::Seqeron.Genomics.Alignment.SgaFilterFailure.Kmer => "kmer",
                global::Seqeron.Genomics.Alignment.SgaFilterFailure.Duplicate => "duplicate",
                global::Seqeron.Genomics.Alignment.SgaFilterFailure.Homopolymer => "homopolymer",
                global::Seqeron.Genomics.Alignment.SgaFilterFailure.LowComplexity => "lowComplexity",
                _ => "none",
            })).ToArray(),
            r.Kept, r.Discarded, r.FailedKmer, r.FailedDuplicate, r.FailedHomopolymer, r.FailedLowComplexity, r.PassFasta, r.DiscardFasta);
    }

    [McpServerTool(Name = "process_sga_asqg", Title = "Assembly — SGA ASQG File: Load, Containment Removal, Write", ReadOnly = true)]
    [Description("Runs sga assemble 0.10.15 on ASQG text with its defaults and returns the graph and the ASQG the program writes (-graph.asqg.gz); fullAssemble=false, exactMode=false, simplify=false, smoothingRounds=0 keeps only the containment primitives. Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): lines HT (header tags OL minimum overlap, ER error rate, CN containment, TE transitive; no TE tag = transitive edges assumed, with SGA's warning), VT id sequence [SS:i:1] and ED followed by the overlap 'id1 id2 start1 end1 length1 start2 end2 length2 isReverse numDiffs' as one tab field; an unknown or too short record, a header after a vertex, a vertex after an edge, an edge before any vertex, an incomplete record or a malformed tag aborts SGA and is an error here. The graph is then processed as process_sga_string_graph does (twin edges, super repeats above maxEdges, SGDuplicateVisitor, optional SGIdenticalRemoveVisitor, SGContainRemoveVisitor rounds, remodelling only with exactMode = false) and written as Bigraph::writeASQG does: header 'HT VN:i:1 ER:f: OL:i: CN:i: TE:i:' (C++ float output, 6 significant digits), VT records in id order, ED records per vertex in adjacency order, canonical direction only (id1 <= id2), a containment once, numDiffs -1. resolveSmallRepeatLength > 0 adds sga assemble's --resolve-small step (SGSmallRepeatResolveVisitor: the shortest edge X->Y of a vertex with 2-10 edges in a direction is deleted with its twin when Y has a longer edge in the twin's direction and both length gaps exceed the value; repeated until nothing changes). simplify = true adds sga assemble's Bigraph::simplify step after the small-repeat resolution (every unbranched chain of vertices is merged into one: Bigraph::merge, Vertex::merge appends or prepends the Edge::getLabel of the end vertex and adds its coverage, Edge::join / extend move the end vertex's other edges onto the merged vertex with Match::inverseTranslate, vertices visited in id order); the vertex sequences and coverages (uint16, 1 per read) of the result are then the contigs, and the containment flag must be clear (removeContained = true). smoothingRounds > 0 adds the SGSmoothingVisitor rounds of sga assemble --bubble (after the first simplify, followed by a second simplify; from every vertex with several edges in a direction the breadth-first SGSearch::findVariantWalks looks for 2-10 walks that rejoin at one vertex within 5000 bases and can be removed cleanly, the walk with the highest internal coverage is kept, the others are removed when their gap-aligned interior stays within maxBubbleDivergence / maxBubbleGapDivergence / maxBubbleIndelLength (cumulative gap length); removed bubbles are counted as simple (2 walks) or complex); the default thresholds are the doubles of SGA's float literals 0.05f / 0.01f, so a gap fraction of exactly 0.01 is rejected. The interiors of the walks are aligned with SGA's aln_stdaln (Thirdparty/stdaln.c: banded global alignment, BLAST DNA parameters, band 50) in SGA's string orientation (an antisense walk is spelled right to left). variantsFasta is the text of the -variants.fa file of sga assemble --bubble: per removed bubble (numbered variant-N over all rounds) the kept walk as \">variant-N/0 length\" and every removed walk as \">variant-N/i IGD:<gap fraction> ITD:<difference fraction> MID: <gap length> InternalCigar:<stdaln CIGAR> length\" with the full walk sequence in 80-column lines (figures printed as C++ ostream doubles, 6 significant digits); empty when smoothingRounds is 0 or no bubble was removed.")]
    public static SgaAsqgRunDto ProcessSgaAsqg(
        [Description("ASQG file text (tab-separated records).")] string asqg,
        [Description("loadASQG -m: overlaps with a smaller match are not loaded (default 0).")] int minOverlap = 0,
        [Description("--max-edges (default 128): super-repeat threshold.")] int maxEdges = 128,
        [Description("No remodelling of the neighbours of removed contained reads (default true, sga assemble 0.10.15).")] bool exactMode = true,
        [Description("Run SGIdenticalRemoveVisitor first (default false).")] bool removeIdentical = false,
        [Description("Run the SGContainRemoveVisitor rounds (default true).")] bool removeContained = true,
        [Description("sga assemble --resolve-small: when positive, SGSmallRepeatResolveVisitor(minDiff = this value) runs repeatedly after the containment rounds on length-sorted adjacency lists (default 0 = off).")] int resolveSmallRepeatLength = 0,
        [Description("sga assemble Bigraph::simplify: merge unbranched chains into single vertices (default true; always run with fullAssemble).")] bool simplify = true,
        [Description("sga assemble --bubble: SGSmoothingVisitor rounds after the first simplify (implies simplify; default 3 as sga assemble, 0 = off).")] int smoothingRounds = 3,
        [Description("-d maximum fraction of differing alignment columns between a removed and the kept walk (default 0.05f).")] double maxBubbleDivergence = 0.05f,
        [Description("-g maximum fraction of gap columns (default 0.01f).")] double maxBubbleGapDivergence = 0.01f,
        [Description("--max-indel maximum cumulative gap length (default 20).")] int maxBubbleIndelLength = 20,
        [Description("Keep the vertices in the bucket order of SGA's google::sparse_hash_map (default true, the order of the real program); false = ascending id order (the earlier convention).")] bool hashOrder = true,
        [Description("Run the whole sga assemble step order: containment rounds, simplify, trim rounds, simplify, smoothing, simplify, rename contig-N (default true). false together with exactMode=false, simplify=false, smoothingRounds=0 gives the containment-only graph primitive.")] bool fullAssemble = true,
        [Description("-x trim rounds with fullAssemble (default 10).")] int trimRounds = 10,
        [Description("-l: branches and islands shorter than this are trimmed with fullAssemble (default 300, as the real program).")] int trimLength = 300)
    {
        if (string.IsNullOrWhiteSpace(asqg))
            throw new ArgumentException("ASQG text cannot be empty", nameof(asqg));
        global::Seqeron.Genomics.Alignment.SgaAsqgRun r;
        try
        {
            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.ProcessSgaAsqg(asqg, minOverlap, maxEdges, exactMode, removeIdentical, removeContained, resolveSmallRepeatLength, simplify, smoothingRounds, maxBubbleDivergence, maxBubbleGapDivergence, maxBubbleIndelLength, hashOrder, fullAssemble, trimRounds, trimLength);
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, nameof(asqg), e);
        }

        var g = r.Graph;
        return new SgaAsqgRunDto(new SgaGraphResultDto(
            g.Vertices.Select(v => new SgaVertexDto(v.Id, v.Contained,
                v.Edges.Select(e => new SgaEdgeDto(e.To, e.Antisense, e.ReverseComplement, e.MatchStart, e.MatchEnd, e.SeqLength)).ToArray(), v.Sequence, v.Coverage)).ToArray(),
            g.HasContainment, g.ContainRounds, g.IdenticalRemoved, g.ContainedRemoved, g.DuplicateEdgesRemoved, g.SimpleBubblesRemoved, g.ComplexBubblesRemoved, g.VariantsFasta), r.Asqg, r.Warnings.ToArray());
    }

    [McpServerTool(Name = "assemble_sga_asqg", Title = "Assembly — SGA assemble 0.10.15 on ASQG (contig order and strand of the real program)", ReadOnly = true)]
    [Description("The whole of sga assemble 0.10.15 (SGA/assemble.cpp assemble()) on ASQG text from sga overlap: loadASQG (-m, --max-edges), the containment rounds (--exact is the 0.10.15 default: no remodelling), Bigraph::simplify, trimRounds (-x, default 10) rounds of SGTrimVisitor(-l trimLength, default 300), the optional --resolve-small step, simplify, smoothingRounds (-b, default 3) rounds of SGSmoothingVisitor and a last simplify, Bigraph::renameVertices(\"contig-\") and SGFastaVisitor (\">id length 0\", then the sequence). sga assemble has no SGContigVisitor: the contigs are the merged vertices; SGWalk is used by the smoothing visitor only. With hashOrder (default true) the vertices are kept in the bucket order of google::sparse_hash_map<string, Vertex*, std::hash<string>> (sparsehashtable.h: 32 initial buckets, quadratic probing, 80 % enlarge threshold, tombstones kept until the next rehash, clear() keeps the bucket count; std::hash<string> = libstdc++ _Hash_bytes with seed 0xc70f6907), so every visitor, simplify (which vertex absorbs which, hence the strand of a contig), sweepVertices, renameVertices and the contig output follow the order of the real program: contigs.fa, variants.fa and graph.asqg are byte-equal to the real sga 0.10.15 on 23 generated assemblies (ASQG from sga overlap; 60/60 contigs and graph files on the wider run). hashOrder = false keeps ascending id order (earlier convention of process_sga_asqg), which gives the same contig set but not necessarily the real order or strand. assemble_string_graph (layout sga, the default) runs this route from reads (sga preprocess + sga overlap first); this tool is the same route on an ASQG graph you supply.")]
    public static SgaAssembleDto AssembleSgaAsqg(
        [Description("ASQG file text (sga overlap output, tab-separated records).")] string asqg,
        [Description("sga assemble -m: overlaps with a smaller match are not loaded (default 0).")] int minOverlap = 0,
        [Description("--max-edges (default 128): super-repeat threshold.")] int maxEdges = 128,
        [Description("--exact (0.10.15 default true): containment removal without remodelling.")] bool exactMode = true,
        [Description("-x number of SGTrimVisitor rounds (default 10).")] int trimRounds = 10,
        [Description("-l minimum branch length of the trim visitor (default 300).")] int trimLength = 300,
        [Description("-b SGSmoothingVisitor rounds (default 3).")] int smoothingRounds = 3,
        [Description("-d maximum fraction of differing alignment columns of a removed bubble branch (default 0.05f).")] double maxBubbleDivergence = 0.05f,
        [Description("-g maximum fraction of gap columns (default 0.01f).")] double maxBubbleGapDivergence = 0.01f,
        [Description("--max-indel maximum cumulative gap length (default 20).")] int maxBubbleIndelLength = 20,
        [Description("-r --resolve-small (default -1 = off; a positive value enables SGSmallRepeatResolveVisitor).")] int resolveSmallRepeatLength = -1,
        [Description("Model the vertex hash order of the real program (default true); false = ascending id order.")] bool hashOrder = true)
    {
        if (string.IsNullOrWhiteSpace(asqg))
            throw new ArgumentException("ASQG text cannot be empty", nameof(asqg));
        global::Seqeron.Genomics.Alignment.SgaAssembleResult r;
        try
        {
            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleSgaAsqg(asqg, minOverlap, maxEdges, exactMode, trimRounds, trimLength, smoothingRounds,
                maxBubbleDivergence, maxBubbleGapDivergence, maxBubbleIndelLength, resolveSmallRepeatLength, hashOrder);
        }
        catch (FormatException e)
        {
            throw new ArgumentException(e.Message, nameof(asqg), e);
        }

        return new SgaAssembleDto(r.Contigs.Select(c => new SgaContigDto(c.Id, c.Sequence, c.Coverage)).ToArray(), r.ContigsFasta, r.VariantsFasta, r.GraphAsqg, r.Warnings.ToArray());
    }

    [McpServerTool(Name = "assemble_de_bruijn_spades", Title = "Assembly — SPAdes k Iteration + Graph Simplification", ReadOnly = true)]
    [Description("By default the result is SPAdes contigs.fasta (spades.py): the simplified graph followed by repeat resolution (PathExtend) - of the paired libraries, and for reads of no library the single-read extension of spades.py -s; disableRepeatResolution = true returns before_rr.fasta. SPAdes-style iterative multi-k assembly (Bankevich et al. 2012; ablab/spades v3.15.5 simplification.cpp, genomic_info_filler.cpp, kmer_coverage_model.cpp, graph_simplification.hpp, tip_clipper.hpp, bulge_remover.hpp, erroneous_connection_remover.hpp, path_processor.hpp, simplification.info, construction.cpp, early_simplification.hpp, spades_iteration_stage.py): for every odd k the compressed double-stranded de Bruijn graph of the (k+1)-mers of the reads and (from the second k) of the previous iteration's contigs (trusted contigs: present in the graph, no coverage) is built and simplified with the SPAdes defaults - the k-mer coverage model (GenomicInfoFiller: EM fit of the (k+1)-mer coverage histogram, Nelder-Mead M step) gives the erroneous-connection bound (cb auto / icb auto) and the mean coverage per k unless coverageBound / meanCoverage override them; 10 iterative-threshold cycles + looped run of the tip clipper { tc_lb 3.5, rctc 2.0 } { tc_lb 10, cb auto } (tip length <= max(round(min(k, readLength/2)*coeff), readLength), relative coverage), the bulge remover (length <= max(3k, k+100), coverage <= 1000, relative coverage 1.1, delta max(3, 0.1*length), most covered simple alternative path found by the bounded-Dijkstra PathProcessor, bulge coverage glued onto the path; br.parallel true = the buffered ParallelBulgeRemover: candidates in coverage windows, independent bulges glued together, interacting ones re-analysed) and the erroneous-connection remover { to_ec_lb 5, icb auto } (coverage <= bound * progress, edge between branching vertices), plus init cleaning when the mean coverage >= 10; PostSimplification (tip clipper + bulge remover loop, optional relative-coverage EC remover, SelfConjugateDisruptor, isolated-edge remover length <= max(readLength, 150), optional trusted-bound coverage cleaning); the contigs are the edges of the simplified graph of the last k. careful = SPAdes --careful config (bulge relative coverage 0.5, init cleaning only in the non-final iterations). Optional EarlyTipClipperProcessor (SPAdes runs it only with gap_closer_enable false). Optional HiddenECRemover (flanking coverage). MismatchCorrection (correct_mismatches true in config.info, default on, switch off with correctMismatches = false): the KmerMapper (literal (k+1)-mers of every glued bulge edge -> (k+1)-mers of the edge it was glued onto, written by the bulge-remover glue events only) is normalised, the potential mismatch positions are the differing positions of the mapped k-mers inside edges, every read and its reverse complement is mapped by the BasicSequenceMapper (k-mer lookup in the edge index, substitution through the k-mer map, threading along the edge) and a position is substituted when the best other nucleotide count > 2 * (count of the edge nucleotide) + 1 (MismatchShallNotPass(gp, 2), one iteration), after the last k iteration (driverIterationSettings, the default, follows spades.py: correct_mismatches is turned off for every non-final k and gap_closer_enable is true only for the last k and for k >= 55; false applies both at every k). Several paired-end libraries (pairedInsertSize + additionalLibraries) run the gap closer once per library in order; BayesHammer (k = 21) is the first stage of spades.py: it runs by default when qualities (FASTQ) are given (bayesHammer = false = --only-assembler); it corrects all libraries jointly (one global k-mer index over every pairedInsertSize / additionalLibraries mate set and the unpaired reads) and forwards the surviving pairs of every library to the assembly. Opt-in (all off by default in simplification.info): topologySimplification (topology_simplif_enabled: tec, trec, thorn remover isec and the multiplicity-counting remover at the head of the post-simplification cycle of the last k, and the topology tip clipper ttc), finalTipClipperCondition (final_tc condition string, e.g. '{ tc_lb 3.5, cb auto }') and deadEndCondition (dead_end condition string), relativeEdgeDisconnector (red: DisconnectionAlgorithm over RelativeCovDisconnectionCondition + HighCoverageComponentFinder), complexTipClipper (ComplexTipFinder + DominatedSetFinder + ComponentRemover), relativeCoverageComponentRemover (rcc: RelativeCoverageComponentRemover over the flanking coverage, after rcec and before red), complexBulgeRemover (cbr: LocalizedComponentFinder + ComponentColoring + SkeletonTreeFinder + ComponentProjector, after the complex tip clipper) and maxFlowEcRemover (mfec: MaxFlowECRemover, the last member of the topology block, needs topologySimplification). With a paired-end library (pairedInsertSize; reads are consecutive mates or pairedReadIndices) the GapClosing stage runs before the initial cleaning and after the simplification of every k (gap_closer block: tip map of the dead-end tips, mates mapped by the BasicSequenceMapper over the tip-area index, pair weights, CloseShortGaps); the early tip clipper stays off while the gap closer is enabled. Not modelled: paired-end pair info / distance estimation / repeat resolution.")]
    public static AssemblyResultDto AssembleDeBruijnSpades(
        [Description("Input sequence reads. As SPAdes, every read is cut to its longest stretch of A/C/G/T (N and every other symbol end a stretch).")] string[] reads,
        [Description("Strictly increasing odd k sizes (each >= 3), e.g. [21, 33, 55] (SPAdes -k). Omitted or null = -k auto, the default of spades.py: [21, 33, 55], [21, 33, 55, 77] for reads of at least 150 bases and [21, 33, 55, 77, 99, 127] for at least 250 bases (the read length is the longest of the first 10,000 reads of each file; mode sc keeps [21, 33, 55]), without the k that are not smaller than the read length.")] int[]? kSizes = null,
        [Description("Detected erroneous-connection coverage bound (SPAdes 'cb auto' / 'icb auto'); omitted = fitted per k by the k-mer coverage model (0 = model did not run/converge).")] double? coverageBound = null,
        [Description("Detected mean coverage; the SPAdes init cleaning runs only when >= 10 (init_clean.activation_cov); omitted = the model's mean when it converged, otherwise 0.")] double? meanCoverage = null,
        [Description("spades.py --careful; default false: the careful configuration (bulge max_relative_coverage 0.5, init cleaning off on the main iteration) and then the mismatch corrector of spades.py (spades-corrector-core on a bwa mem alignment of all reads to the contigs: substitutions, insertions and deletions are repaired by majority and read-linked votes). After BayesHammer the corrector aligns the input reads, not the corrected ones, as spades.py does.")] bool careful = false,
        [Description("Contigs shorter than this are dropped (default 0 = all graph edges, SPAdes simplified_contigs).")] int minContigLength = 0,
        [Description("br.parallel (default true): buffered ParallelBulgeRemover; false = the sequential BulgeRemover.")] bool parallelBulgeRemover = true,
        [Description("br.buff_size (default 10000): candidate edges per buffer.")] int bulgeBufferSize = 10000,
        [Description("br.buff_cov_diff (default 2.0): absolute coverage window of a buffer.")] double bulgeBufferCoverageDifference = 2.0,
        [Description("br.buff_cov_rel_diff (default 0.2): relative coverage window of a buffer.")] double bulgeBufferRelativeCoverageDifference = 0.2,
        [Description("SelfConjugateDisruptor of the post simplification (default true = SPAdes).")] bool disruptSelfConjugateEdges = true,
        [Description("max_repeat_length (default 8000): induced repeat length above which a self-conjugate edge is cut.")] int maxRepeatLength = 8000,
        [Description("kmer_coverage_model.use_coverage_threshold (default false): finally remove the edges of coverage <= trusted_bound.")] bool useCoverageThreshold = false,
        [Description("kmer_coverage_model.coverage_threshold (default 10; 0 = the model's low threshold when it converged).")] double coverageThreshold = 10.0,
        [Description("simp.rcec.enabled (default false): relative-coverage erroneous-connection remover in the post simplification.")] bool relativeCoverageEcRemover = false,
        [Description("simp.rcec.rcec_lb (default 30): maximal edge length of the relative-coverage EC remover.")] int relativeCoverageEcMaxLength = 30,
        [Description("simp.rcec.rcec_cb (default 0.5): coverage ratio of the relative-coverage EC remover.")] double relativeCoverageEcRatio = 0.5,
        [Description("EarlyTipClipperProcessor on the (k+1)-mer extension index before condensing (default true: spades.py builds it for every k with gap_closer_enable false, i.e. all but the last k and k < 55; construction.cpp early_tc.enable && !gap_closer_enable, with or without a paired library).")] bool earlyTipClipper = true,
        [Description("early_tip_clipper.length_bound; omitted = longest read length - k.")] int? earlyTipLengthBound = null,
        [Description("simp.br.min_identity (default 0 = off): a bulge is glued only when 1 - editDistance(bulge, path) / min(length) >= this.")] double bulgeMinIdentity = 0.0,
        [Description("simp.her.enabled (default false): HiddenECRemover (flanking coverage) in the post simplification.")] bool hiddenEcRemover = false,
        [Description("simp.her.uniqueness_length (default 1500).")] int hiddenEcUniquenessLength = 1500,
        [Description("simp.her.unreliability_threshold (default 4): times the coverage bound.")] double hiddenEcUnreliabilityThreshold = 4.0,
        [Description("simp.her.relative_threshold (default 5).")] double hiddenEcRelativeThreshold = 5.0,
        [Description("simp.final_br.enabled (default false): second bulge remover instance in the post simplification.")] bool finalBulgeRemover = false,
        [Description("simp.subspecies_br.enabled (default false): third bulge remover instance in the post simplification.")] bool subspeciesBulgeRemover = false,
        [Description("simp.lcer.lcer_enabled (default false): remove edges of coverage <= lowCoverageEdgeThreshold * (RL - k) / RL in the post simplification loop.")] bool lowCoverageEdgeRemover = false,
        [Description("simp.lcer.lcer_coverage_threshold (default 0).")] double lowCoverageEdgeThreshold = 0.0,
        [Description("correct_mismatches (default true = SPAdes config.info): the MismatchCorrection stage after every k iteration; false = off.")] bool correctMismatches = true,
        [Description("topology_simplif_enabled (default false): tec / trec / thorn / multiplicity-counting removers and the topology tip clipper in the post simplification of the last k.")] bool topologySimplification = false,
        [Description("tec.max_ec_length_coefficient (default 55; max EC length = k + value).")] int tecMaxEcLengthCoefficient = 55,
        [Description("tec.uniqueness_length (default 1500).")] int tecUniquenessLength = 1500,
        [Description("tec.plausibility_length (default 200).")] int tecPlausibilityLength = 200,
        [Description("trec.max_ec_length_coefficient (default 100).")] int trecMaxEcLengthCoefficient = 100,
        [Description("trec.uniqueness_length (default 1500).")] int trecUniquenessLength = 1500,
        [Description("trec.unreliable_coverage (default 2.5).")] double trecUnreliableCoverage = 2.5,
        [Description("isec.max_ec_length_coefficient (default 100).")] int isecMaxEcLengthCoefficient = 100,
        [Description("isec.uniqueness_length (default 1500).")] int isecUniquenessLength = 1500,
        [Description("isec.span_distance (default 15000).")] int isecSpanDistance = 15000,
        [Description("ttc.length_coeff (default 3.5).")] double ttcLengthCoefficient = 3.5,
        [Description("ttc.plausibility_length (default 250).")] int ttcPlausibilityLength = 250,
        [Description("ttc.uniqueness_length (default 1500).")] int ttcUniquenessLength = 1500,
        [Description("final_tc.condition (default empty = none): ConditionParser string, e.g. '{ tc_lb 3.5, cb auto }' (tokens tc_lb rlmk rl to_ec_lb ec_lb lb cb icb rctc disabled, optional 'loop N').")] string finalTipClipperCondition = "",
        [Description("dead_end.condition (default empty = dead_end.enabled false): ConditionParser string of the dead-end clipper inside the simplification cycle.")] string deadEndCondition = "",
        [Description("red.enabled (default false): RelativelyLowCoverageDisconnector in the post simplification (trims the first (k+1)-mer of edges whose start vertex has highly covered edges on both sides).")] bool relativeEdgeDisconnector = false,
        [Description("red.diff_mult (default 20; must be > 1).")] double redDiffMultiplier = 20.0,
        [Description("red.edge_sum (default 10000): minimal total length of the highly covered neighbourhood.")] int redEdgeSum = 10000,
        [Description("red.unconditional_diff_mult (default 0 = off; otherwise > 1).")] double redUnconditionalDiffMultiplier = 0.0,
        [Description("complex_tc.enabled (default false): ComplexTipClipper (components dominated by a source vertex, DominatedSetFinder) in the post simplification.")] bool complexTipClipper = false,
        [Description("complex_tc.max_relative_coverage (default -1 = no relative coverage test).")] double complexTipMaxRelativeCoverage = -1.0,
        [Description("complex_tc.max_edge_len (default 100).")] int complexTipMaxEdgeLength = 100,
        [Description("complex_tc.condition (default '{ tc_lb 3.5 }'): only the largest length bound of the parsed condition (longest tip path) is used.")] string complexTipCondition = "{ tc_lb 3.5 }",
        [Description("mfec.enabled (default false; needs topologySimplification): MaxFlowECRemover in the topology block of the last k.")] bool maxFlowEcRemover = false,
        [Description("Link the k-mer coverage model against NLopt 2.7.1 x-tolerance (Debian/Ubuntu spades 3.15.5 build) instead of the NLopt bundled with the SPAdes sources (default false); on flat likelihoods the fitted coverage bound can differ.")] bool systemNloptStopRule = false,
        [Description("mfec.max_ec_length_coefficient (default 30; max EC length = k + value).")] int mfecMaxEcLengthCoefficient = 30,
        [Description("mfec.uniqueness_length (default 1500; must be >= plausibility length).")] int mfecUniquenessLength = 1500,
        [Description("mfec.plausibility_length (default 200; must exceed k + max_ec_length_coefficient of the last k).")] int mfecPlausibilityLength = 200,
        [Description("rcc.enabled (default false): RelativeCoverageComponentRemover in the post simplification (after rcec, before red).")] bool relativeCoverageComponentRemover = false,
        [Description("rcc.coverage_gap (default 5; must be > 1).")] double rccCoverageGap = 5.0,
        [Description("rcc.max_length_coeff (default 2.0): component length bound = read length * value.")] double rccMaxLengthCoefficient = 2.0,
        [Description("rcc.max_length_with_tips_coeff (default 3.0; not below max_length_coeff).")] double rccMaxLengthWithTipsCoefficient = 3.0,
        [Description("rcc.max_vertex_cnt (default 30).")] int rccMaxVertexCount = 30,
        [Description("rcc.max_ec_length_coefficient (default 30): the longest connecting path must be shorter than k + value.")] int rccMaxEcLengthCoefficient = 30,
        [Description("rcc.max_coverage_coeff (default 2.0; negative = unbounded): no edge may be covered more than the coverage bound times this.")] double rccMaxCoverageCoefficient = 2.0,
        [Description("cbr.enabled (default false): ComplexBulgeRemover in the post simplification (after the complex tip clipper, before the tip clipper).")] bool complexBulgeRemover = false,
        [Description("cbr.max_relative_length (default 5): the component is searched up to k * value.")] double cbrMaxRelativeLength = 5.0,
        [Description("cbr.max_length_difference (default 5): maximal spread of the path lengths to an exit.")] int cbrMaxLengthDifference = 5,
        [Description("Run BayesHammer read error correction (SPAdes spades-hammer, correct_reads_bayes_hammer) before the assembly. Default null = as spades.py: on when qualities are given (FASTQ input; spades.py runs hammer unless --only-assembler and only accepts FASTQ then), off without qualities (FASTA input = the spades-core stage, spades.py --only-assembler). false = --only-assembler. In real spades.py runs (3.15.5, 52 rows, 2-3 libraries) hammer changes the assembly graph in 40 rows. Reads without a solid k-mer or shorter than 21 are dropped.")] bool? bayesHammer = null,
        [Description("Phred quality strings, one per read (bayesHammer only; omitted = constant quality 40).")] string?[]? qualities = null,
        [Description("Phred offset of the quality strings (bayesHammer only; spades.py --phred-offset, any value 0..255 as hammer's input_qvoffset - 33 and 64 are the documented ones, 40 was verified on 100 real rows; omitted = determined from the first reads as hammer does).")] int? qualityOffset = null,
        [Description("Paired-end library over the reads (SPAdes --pe1-1/--pe1-2, library insert size): the reads are consecutive mates (read 2i, read 2i + 1) unless pairedReadIndices is given. Omitted = no paired library: the SPAdes GapClosing stage skips itself. Must be > 0. With bayesHammer the mates are corrected by BayesHammer and the corrected pairs (mates whose partner was dropped become single reads) are assembled; pairedReadIndices must then not use a read twice.")] double? pairedInsertSize = null,
        [Description("Library insert size deviation (>= 0, default 0); not used by the gap closer.")] double pairedInsertSizeDeviation = 0.0,
        [Description("Library orientation: fr (default, second mate reverse-complemented), rf, ff or rr (io::LibraryOrientation).")] string pairedOrientation = "fr",
        [Description("Explicit mate indices into reads, flat [mate1, mate2, mate1, mate2, ...] (even length); omitted = consecutive mates.")] int[]? pairedReadIndices = null,
        [Description("gap_closer_enable (default true): with a paired library the early_gapcloser / late_gapcloser stages run; with the per-k driver settings it is true for the last k and k >= 55 only, and where it is true earlyTipClipper does not run (construction.cpp).")] bool gapCloserEnabled = true,
        [Description("gap_closer.minimal_intersection (default 10; must be below every k).")] int gapCloserMinimalIntersection = 10,
        [Description("gap_closer.weight_threshold (default 2.0): minimal number of read pairs between two tips.")] double gapCloserWeightThreshold = 2.0,
        [Description("gap_closer.max_dist_to_tip (default 5000): depth of the tip neighbourhood.")] int gapCloserMaxDistToTip = 5000,
        [Description("avoid_rc_connections (default true): a tip is not joined to itself or its own conjugate.")] bool avoidRcConnections = true,
        [Description("gap_closer.before_raw_simplify (default true): early_gapcloser before the initial cleaning; exclusive with gapCloserBeforeSimplify.")] bool gapCloserBeforeRawSimplify = true,
        [Description("gap_closer.before_simplify (default false): early_gapcloser between the initial cleaning and the simplification cycle.")] bool gapCloserBeforeSimplify = false,
        [Description("gap_closer.after_simplify (default true): late_gapcloser after the simplification cycle.")] bool gapCloserAfterSimplify = true,
        [Description("Further paired-end libraries {insertSize, insertSizeDeviation?, orientation? (fr|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list)} after the first (--pe2, --pe3, ...; type hq-mate-pairs, mate-pairs, or single for --s1, --s2, ... with readIndices = the reads of that library; a dataset of single libraries only needs no pairedInsertSize): GapClosing::run loops over the libraries in order, clearing the tip paired index per library. With bayesHammer every library is corrected jointly (one global k-mer index, as spades-hammer over all --pe/-s files) and the libraries must not share a read (give readIndices).")] SpadesLibraryInput[]? additionalLibraries = null,
        [Description("driver_iteration_settings (default true = spades.py): gap_closer_enable only for the last k and k >= 55, correct_mismatches only for the last k (spades_iteration_stage.py); false = every k alike.")] bool driverIterationSettings = true,
        [Description("kmer_index_edge_order (default true): number the initial edges like spades-core 3.15.5 (id 2*i, i = position in the list built by iterating the k-mer index: segment XXH3_64bits(words)*segments>>64, then the packed k-mer words; the larger strand first; perfect loops last) so that the (coverage, id) tie order of the tip clipper matches the real binary; false = the earlier port numbering (pairs by sorted sequence).")] bool kmerIndexEdgeOrder = true,
        [Description("kmer_index_segments (default 10 = 10 x threads of spades -t 1; 160 for the default 16 threads): number of k-mer index segments, used with kmerIndexEdgeOrder.")] int kmerIndexSegments = 10,
        [Description("spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value).")] string? mode = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto (the low threshold of the k-mer coverage model) or a positive coverage value; overrides useCoverageThreshold / coverageThreshold.")] string? coverageCutoff = null,
        [Description("spades.py --disable-rr (default false): skip repeat resolution (pair info, distance estimation, PathExtend) and return the simplified graph edges (before_rr.fasta) instead of contigs.fasta.")] bool disableRepeatResolution = false,
        [Description("The reads of no library are a single-read library of their own (spades.py --s1 next to --pe1) instead of the single reads of the first paired-end library (-s, the default).")] bool pairedSeparateSingleReads = false)
    {
        var assemblyMode = ParseSpadesMode(mode);
        var cutoff = ParseCoverageCutoff(coverageCutoff);
        global::Seqeron.Genomics.Alignment.SpadesPairedLibrary? library = pairedInsertSize.HasValue
            ? ToSpadesLibrary(pairedInsertSize.Value, pairedInsertSizeDeviation, pairedOrientation, pairedReadIndices, null, nameof(pairedInsertSize), pairedSeparateSingleReads)
            : null;
        var extraLibraries = additionalLibraries?.Select(l => ToSpadesLibrary(l.InsertSize, l.InsertSizeDeviation, l.Orientation, l.ReadIndices, l.Type, nameof(additionalLibraries), l.SeparateSingleReads)).ToList();
        if (library is null && extraLibraries is not null && extraLibraries.Any(l => l.Type != global::Seqeron.Genomics.Alignment.SpadesLibraryType.SingleReads))
            throw new ArgumentException("additionalLibraries need the first library (pairedInsertSize).", nameof(additionalLibraries));

        var options = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
        {
            GapCloser = new global::Seqeron.Genomics.Alignment.SpadesGapCloserOptions
            {
                Enabled = gapCloserEnabled,
                MinimalIntersection = gapCloserMinimalIntersection,
                WeightThreshold = gapCloserWeightThreshold,
                MaxDistToTip = gapCloserMaxDistToTip,
                AvoidRcConnections = avoidRcConnections,
                BeforeRawSimplify = gapCloserBeforeRawSimplify,
                BeforeSimplify = gapCloserBeforeSimplify,
                AfterSimplify = gapCloserAfterSimplify,
            },
            DriverIterationSettings = driverIterationSettings,
            EdgeIdOrder = kmerIndexEdgeOrder ? global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex : global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.SortedSequence,
            KmerIndexSegments = kmerIndexSegments,
            ParallelBulgeRemover = parallelBulgeRemover,
            BulgeBufferSize = bulgeBufferSize,
            BulgeBufferCoverageDifference = bulgeBufferCoverageDifference,
            BulgeBufferRelativeCoverageDifference = bulgeBufferRelativeCoverageDifference,
            DisruptSelfConjugateEdges = disruptSelfConjugateEdges,
            MaxRepeatLength = maxRepeatLength,
            UseCoverageThreshold = useCoverageThreshold,
            CoverageThreshold = coverageThreshold,
            RelativeCoverageEcRemover = relativeCoverageEcRemover,
            RelativeCoverageEcMaxLength = relativeCoverageEcMaxLength,
            RelativeCoverageEcRatio = relativeCoverageEcRatio,
            EarlyTipClipper = earlyTipClipper,
            EarlyTipLengthBound = earlyTipLengthBound,
            BulgeMinIdentity = bulgeMinIdentity,
            HiddenEcRemover = hiddenEcRemover,
            HiddenEcUniquenessLength = hiddenEcUniquenessLength,
            HiddenEcUnreliabilityThreshold = hiddenEcUnreliabilityThreshold,
            HiddenEcRelativeThreshold = hiddenEcRelativeThreshold,
            FinalBulgeRemover = finalBulgeRemover,
            SubspeciesBulgeRemover = subspeciesBulgeRemover,
            LowCoverageEdgeRemover = lowCoverageEdgeRemover,
            LowCoverageEdgeThreshold = lowCoverageEdgeThreshold,
            CorrectMismatches = correctMismatches,
            Topology = !topologySimplification ? null : new global::Seqeron.Genomics.Alignment.SpadesTopologyOptions
            {
                TecMaxEcLengthCoefficient = tecMaxEcLengthCoefficient,
                TecUniquenessLength = tecUniquenessLength,
                TecPlausibilityLength = tecPlausibilityLength,
                TrecMaxEcLengthCoefficient = trecMaxEcLengthCoefficient,
                TrecUniquenessLength = trecUniquenessLength,
                TrecUnreliableCoverage = trecUnreliableCoverage,
                IsecMaxEcLengthCoefficient = isecMaxEcLengthCoefficient,
                IsecUniquenessLength = isecUniquenessLength,
                IsecSpanDistance = isecSpanDistance,
                TtcLengthCoefficient = ttcLengthCoefficient,
                TtcPlausibilityLength = ttcPlausibilityLength,
                TtcUniquenessLength = ttcUniquenessLength,
                MaxFlowEcRemover = maxFlowEcRemover,
                MfecMaxEcLengthCoefficient = mfecMaxEcLengthCoefficient,
                MfecUniquenessLength = mfecUniquenessLength,
                MfecPlausibilityLength = mfecPlausibilityLength,
            },
            FinalTipClipperCondition = finalTipClipperCondition ?? "",
            DeadEndCondition = deadEndCondition ?? "",
            RelativeEdgeDisconnector = relativeEdgeDisconnector,
            RelativeEdgeDisconnectorDiffMultiplier = redDiffMultiplier,
            RelativeEdgeDisconnectorEdgeSum = redEdgeSum,
            RelativeEdgeDisconnectorUnconditionalMultiplier = redUnconditionalDiffMultiplier,
            ComplexTipClipper = complexTipClipper,
            ComplexTipMaxRelativeCoverage = complexTipMaxRelativeCoverage,
            ComplexTipMaxEdgeLength = complexTipMaxEdgeLength,
            ComplexTipCondition = complexTipCondition ?? "{ tc_lb 3.5 }",
            RelativeCoverageComponentRemover = relativeCoverageComponentRemover,
            RelativeCoverageComponentGap = rccCoverageGap,
            RelativeCoverageComponentLengthCoefficient = rccMaxLengthCoefficient,
            RelativeCoverageComponentLengthWithTipsCoefficient = rccMaxLengthWithTipsCoefficient,
            RelativeCoverageComponentMaxVertexCount = rccMaxVertexCount,
            RelativeCoverageComponentMaxEcLengthCoefficient = rccMaxEcLengthCoefficient,
            RelativeCoverageComponentMaxCoverageCoefficient = rccMaxCoverageCoefficient,
            ComplexBulgeRemover = complexBulgeRemover,
            ComplexBulgeMaxRelativeLength = cbrMaxRelativeLength,
            ComplexBulgeMaxLengthDifference = cbrMaxLengthDifference,
            CoverageModelStopRule = systemNloptStopRule ? global::Seqeron.Genomics.Alignment.SpadesNloptStopRule.System27 : global::Seqeron.Genomics.Alignment.SpadesNloptStopRule.Bundled,
        };
        options = ApplySpadesMode(options, assemblyMode, careful);
        if (bayesHammer ?? qualities is { Length: > 0 })
        {
            var hammerOptions = new global::Seqeron.Genomics.Alignment.BayesHammerOptions { QualityOffset = qualityOffset };
            if (library is null && extraLibraries is not { Count: > 0 })
                return ToAssemblyDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesCorrected(
                    reads ?? Array.Empty<string>(), qualities, kSizes, hammerOptions, coverageBound, meanCoverage, careful, minContigLength, options, assemblyMode, cutoff, disableRepeatResolution));
            // BayesHammer over ALL libraries at once (one global k-mer index, as spades-hammer): every paired library = its left/right mates, the reads of no pair = one single-end library;
            // the corrected pairs of every library are forwarded to the assembly
            var all = reads ?? Array.Empty<string>();
            var used = new HashSet<int>();
            var hammerLibraries = new List<global::Seqeron.Genomics.Alignment.SpadesHammerLibrary>();
            string?[]? Quality(IEnumerable<int> idx) => qualities is null ? null : idx.Select(i => i < qualities.Length ? qualities[i] : null).ToArray();
            var first = library is null ? Enumerable.Empty<global::Seqeron.Genomics.Alignment.SpadesPairedLibrary>() : new[] { library };
            foreach (var lib in first.Concat(extraLibraries ?? new List<global::Seqeron.Genomics.Alignment.SpadesPairedLibrary>()))
            {
                if (lib.Type == global::Seqeron.Genomics.Alignment.SpadesLibraryType.SingleReads)
                {
                    var own = lib.SingleReadIndices!;
                    if (own.Any(i => i < 0 || i >= all.Length || !used.Add(i)))
                        throw new ArgumentException("A single-read library refers to a read that does not exist or is used twice.", nameof(additionalLibraries));
                    hammerLibraries.Add(new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(new global::Seqeron.Genomics.Alignment.BayesHammerLibrary(
                        Array.Empty<string>(), null, Array.Empty<string>(), null, own.Select(i => all[i]).ToArray(), Quality(own)),
                        global::Seqeron.Genomics.Alignment.SpadesPairedLibrary.Unpaired(Array.Empty<int>())));
                    continue;
                }

                var pairList = lib.Pairs ?? Enumerable.Range(0, all.Length / 2).Select(i => (2 * i, 2 * i + 1)).ToList();
                foreach (var (a, b) in pairList)
                {
                    if (a < 0 || b < 0 || a >= all.Length || b >= all.Length)
                        throw new ArgumentException("A library refers to a read that does not exist.", nameof(pairedReadIndices));
                    if (a == b || !used.Add(a) || !used.Add(b))
                        throw new ArgumentException("The libraries must not use a read twice when bayesHammer is true.", nameof(pairedReadIndices));
                }

                var leftIdx = pairList.Select(p => p.Item1).ToList();
                var rightIdx = pairList.Select(p => p.Item2).ToList();
                hammerLibraries.Add(new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(
                    new global::Seqeron.Genomics.Alignment.BayesHammerLibrary(leftIdx.Select(i => all[i]).ToArray(), Quality(leftIdx), rightIdx.Select(i => all[i]).ToArray(), Quality(rightIdx)),
                    lib with { Pairs = null }));
            }

            var singleIdx = Enumerable.Range(0, all.Length).Where(i => !used.Contains(i)).ToList();
            if (singleIdx.Count > 0)
                hammerLibraries.Add(new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(new global::Seqeron.Genomics.Alignment.BayesHammerLibrary(
                    Array.Empty<string>(), null, Array.Empty<string>(), null, singleIdx.Select(i => all[i]).ToArray(), Quality(singleIdx))));
            return ToAssemblyDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesCorrectedLibraries(
                hammerLibraries, kSizes, hammerOptions, coverageBound, meanCoverage, careful, minContigLength, options, assemblyMode, cutoff, disableRepeatResolution));
        }

        return ToAssemblyDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(
            reads ?? Array.Empty<string>(), kSizes, coverageBound, meanCoverage, careful, minContigLength, options, library, extraLibraries, assemblyMode, cutoff, disableRepeatResolution));
    }

    private static global::Seqeron.Genomics.Alignment.SpadesAssemblyMode ParseSpadesMode(string? mode)
    {
        switch (mode?.Trim().ToLowerInvariant())
        {
            case null or "" or "default" or "base": return global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.Default;
            case "sc" or "single-cell" or "singlecell" or "mda": return global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell;
            case "isolate": return global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.Isolate;
            default: throw new ArgumentException($"Unknown mode \"{mode}\" (default, sc or isolate).", nameof(mode));
        }
    }

    private static global::Seqeron.Genomics.Alignment.SpadesCoverageCutoff? ParseCoverageCutoff(string? text)
        => string.IsNullOrWhiteSpace(text) ? null : global::Seqeron.Genomics.Alignment.SpadesCoverageCutoff.Parse(text);

    /// <summary>The preset switches of <c>--sc</c> (<c>mda_mode.info</c>, <c>careful_mda_mode.info</c> with careful) on top of the explicit options: flags are OR-ed, parameters still at their SPAdes default take the preset value.</summary>
    private static global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions ApplySpadesMode(
        global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions user, global::Seqeron.Genomics.Alignment.SpadesAssemblyMode mode, bool careful)
    {
        if (mode != global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell) return user;
        var preset = global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions.ForMode(mode, careful);
        var defaults = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions();
        return user with
        {
            Topology = user.Topology ?? preset.Topology,
            HiddenEcRemover = user.HiddenEcRemover || preset.HiddenEcRemover,
            HiddenEcUnreliabilityThreshold = user.HiddenEcUnreliabilityThreshold == defaults.HiddenEcUnreliabilityThreshold ? preset.HiddenEcUnreliabilityThreshold : user.HiddenEcUnreliabilityThreshold,
            FinalTipClipperCondition = user.FinalTipClipperCondition.Length > 0 ? user.FinalTipClipperCondition : preset.FinalTipClipperCondition,
            FinalBulgeRemover = user.FinalBulgeRemover || preset.FinalBulgeRemover,
            RelativeCoverageComponentRemover = user.RelativeCoverageComponentRemover || preset.RelativeCoverageComponentRemover,
            RelativeCoverageComponentGap = user.RelativeCoverageComponentGap == defaults.RelativeCoverageComponentGap ? preset.RelativeCoverageComponentGap : user.RelativeCoverageComponentGap,
            RelativeCoverageComponentMaxCoverageCoefficient = user.RelativeCoverageComponentMaxCoverageCoefficient == defaults.RelativeCoverageComponentMaxCoverageCoefficient
                ? preset.RelativeCoverageComponentMaxCoverageCoefficient : user.RelativeCoverageComponentMaxCoverageCoefficient,
            ComplexBulgeRemover = user.ComplexBulgeRemover || preset.ComplexBulgeRemover,
        };
    }

    private static global::Seqeron.Genomics.Alignment.SpadesPairedLibrary ToSpadesLibrary(double insertSize, double deviation, string? orientation, int[]? readIndices, string? type, string parameter, bool separateSingleReads = false)
    {
        if (type?.ToLowerInvariant() is "single" or "s")
        {
            if (readIndices is null)
                throw new ArgumentException("A single-read library needs readIndices (its reads).", parameter);
            return global::Seqeron.Genomics.Alignment.SpadesPairedLibrary.Unpaired(readIndices);
        }

        var o = (orientation ?? "fr").ToLowerInvariant() switch
        {
            "fr" => global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ForwardReverse,
            "rf" => global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ReverseForward,
            "ff" => global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ForwardForward,
            "rr" => global::Seqeron.Genomics.Alignment.SpadesLibraryOrientation.ReverseReverse,
            _ => throw new ArgumentException("The library orientation must be fr, rf, ff or rr.", parameter)
        };
        IReadOnlyList<(int, int)>? pairs = null;
        if (readIndices is not null)
        {
            if (readIndices.Length % 2 != 0)
                throw new ArgumentException("The read indices must hold an even number of indices (mate 1, mate 2, ...).", parameter);
            pairs = Enumerable.Range(0, readIndices.Length / 2).Select(i => (readIndices[2 * i], readIndices[2 * i + 1])).ToList();
        }

        var t = (type ?? "paired-end").ToLowerInvariant() switch
        {
            "paired-end" or "pe" => global::Seqeron.Genomics.Alignment.SpadesLibraryType.PairedEnd,
            "hq-mate-pairs" or "hqmp" => global::Seqeron.Genomics.Alignment.SpadesLibraryType.HighQualityMatePairs,
            "mate-pairs" or "mp" => global::Seqeron.Genomics.Alignment.SpadesLibraryType.MatePairs,
            _ => throw new ArgumentException("The library type must be paired-end, hq-mate-pairs, mate-pairs or single.", parameter)
        };
        return new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(insertSize, deviation, o, pairs, t) { SeparateSingleReadLibrary = separateSingleReads };
    }

    private static string SpadesContigLibraryName(global::Seqeron.Genomics.Alignment.SpadesContigLibraryType type) => type switch
    {
        global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Trusted => "trusted-contigs",
        global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Untrusted => "untrusted-contigs",
        global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.PacBio => "pacbio",
        global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Nanopore => "nanopore",
        _ => "sanger",
    };

    private static List<global::Seqeron.Genomics.Alignment.SpadesContigLibrary>? ToContigLibraries(SpadesContigLibraryInput[]? libraries)
    {
        if (libraries is null) return null;
        var result = new List<global::Seqeron.Genomics.Alignment.SpadesContigLibrary>(libraries.Length);
        foreach (var l in libraries)
        {
            if (l?.Contigs is null) throw new ArgumentException("A contig library needs its contigs.", nameof(libraries));
            var t = (l.Type ?? "trusted-contigs").ToLowerInvariant() switch
            {
                "trusted-contigs" or "trusted" => global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Trusted,
                "untrusted-contigs" or "untrusted" => global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Untrusted,
                "pacbio" => global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.PacBio,
                "nanopore" => global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Nanopore,
                "sanger" => global::Seqeron.Genomics.Alignment.SpadesContigLibraryType.Sanger,
                _ => throw new ArgumentException("The contig library type must be trusted-contigs, untrusted-contigs, pacbio, nanopore or sanger.", nameof(libraries))
            };
            result.Add(new global::Seqeron.Genomics.Alignment.SpadesContigLibrary(l.Contigs, t));
        }

        return result;
    }

    [McpServerTool(Name = "estimate_spades_pair_info", Title = "Assembly — SPAdes PairInfoCount (Insert Size + Raw Paired Index)", ReadOnly = true)]
    [Description("The PairInfoCount stage of SPAdes (ablab/spades v3.15.5 projects/spades/pair_info_count.cpp, paired_info/is_counter.hpp, insert_size_refiner.hpp, pair_info_filler.hpp, paired_info_buffer.hpp, basic_graph_stats.hpp, sequence_mapper.hpp; configs/debruijn/config.info, distance_estimation.info) on the final graph of assemble_de_bruijn_spades (the edges of before_rr.fasta, after the mismatch correction): per paired-end library both mates of every pair are mapped on the edges (k-mer index of all edges + the k-mer map of the glued bulges, threading along the edge), the insert size is estimated from the pairs whose mates lie on one edge of length >= max(minEdgeLengthForInsertSize, N50 of the edge lengths) (insert size = start2 - start1 + |read2|, positive only; mean/deviation = two 5-sigma crops, median/MAD = crop at median +- 5 * 1.4826 * MAD, 80 % interval = quantiles) - the values of final.lib_data and the spades.log lines 'Insert size = ..., deviation = ..., left quantile ..., right quantile ...' - and the raw paired index is filled (point = read distance + end2 - start1 + mapped1.start - mapped2.end, weight 1 for edge pairs linked by more than rawFilterThreshold read pairs through the pair or its conjugate; every point is stored with its conjugate point d - length(e1) + length(e2)). A library whose median insert size is below k + 2 or without a counted pair is not usable (SPAdes: 'Unable to estimate insert size', mean_insert_size 0). Real spades 3.15.5 (apt) agrees on the insert size block (mean, deviation, median, MAD, quantiles, histogram) and the aligned-pair counts of 14 generated assemblies (15 libraries, fr/rf/ff). Deviations: the 2-bit counting Bloom filter of the raw filter is an exact counter, 'Edge pairs' is exact (SPAdes logs a HyperLogLog estimate), reads shorter than k (BWA-mem mapper) are rejected. DistanceEstimation, repeat resolution (PathExtend) and the paired-library hammer variants are not part of this tool.")]
    public static SpadesPairInfoResultDto EstimateSpadesPairInfo(
        [Description("Input reads of all libraries; reads of no library are unpaired (-s). As SPAdes, every read is cut to its longest stretch of A/C/G/T.")] string[] reads,
        [Description("Strictly increasing odd k sizes (each >= 3), e.g. [21, 33]; null = -k auto (the spades.py default list of the read length: [21, 33, 55], with 77 from reads of 150 bases, 99 and 127 from 250; --sc keeps [21, 33, 55]).")] int[]? kSizes,
        [Description("Paired-end libraries {insertSize, insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list)}.")] SpadesLibraryInput[] libraries,
        [Description("Detected erroneous-connection coverage bound; omitted = fitted by the k-mer coverage model per k.")] double? coverageBound = null,
        [Description("Detected mean coverage; omitted = the model's mean.")] double? meanCoverage = null,
        [Description("SPAdes --careful configuration (default false).")] bool careful = false,
        [Description("correct_mismatches (default true): MismatchCorrection after the last k.")] bool correctMismatches = true,
        [Description("driver_iteration_settings (default true = spades.py): gap closer only for the last k and k >= 55, mismatch correction only for the last k.")] bool driverIterationSettings = true,
        [Description("kmer_index_edge_order (default true): number the initial edges like spades-core 3.15.5 (id 2*i, i = position in the list built by iterating the k-mer index: segment XXH3_64bits(words)*segments>>64, then the packed k-mer words; the larger strand first; perfect loops last) so that the (coverage, id) tie order of the tip clipper matches the real binary; false = the earlier port numbering (pairs by sorted sequence).")] bool kmerIndexEdgeOrder = true,
        [Description("kmer_index_segments (default 10 = 10 x threads of spades -t 1; 160 for the default 16 threads): number of k-mer index segments, used with kmerIndexEdgeOrder.")] int kmerIndexSegments = 10,
        [Description("gap_closer_enable (default true): the gap closer stages run with the libraries.")] bool gapCloserEnabled = true,
        [Description("min_edge_length_for_is_count (default 0; 900 for --meta): lower bound of the edge length for the insert size estimation; the stage uses max(this, N50 of the edge lengths).")] int minEdgeLengthForInsertSize = 0,
        [Description("de.raw_filter_threshold (default 2): an edge pair needs more than this many read pairs; 0 = no filtering.")] int rawFilterThreshold = 2,
        [Description("de.max_distance_coeff (default 2.0).")] double maxDistanceCoefficient = 2.0,
        [Description("de.rounding_coeff (default 0.5).")] double roundingCoefficient = 0.5,
        [Description("de.rounding_threshold (default 0 = no rounding).")] double roundingThreshold = 0.0,
        [Description("spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value).")] string? mode = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto (the low threshold of the k-mer coverage model) or a positive coverage value; overrides useCoverageThreshold / coverageThreshold.")] string? coverageCutoff = null,
        [Description("Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them.")] SpadesContigLibraryInput[]? contigLibraries = null)
    {
        var assemblyMode = ParseSpadesMode(mode);
        var cutoff = ParseCoverageCutoff(coverageCutoff);
        if (libraries is null)
            throw new ArgumentException("libraries cannot be null", nameof(libraries));
        var libs = libraries.Select(l => ToSpadesLibrary(l.InsertSize, l.InsertSizeDeviation, l.Orientation, l.ReadIndices, l.Type, nameof(libraries), l.SeparateSingleReads)).ToList();
        var options = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
        {
            CorrectMismatches = correctMismatches,
            DriverIterationSettings = driverIterationSettings,
            EdgeIdOrder = kmerIndexEdgeOrder ? global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex : global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.SortedSequence,
            KmerIndexSegments = kmerIndexSegments,
            GapCloser = new global::Seqeron.Genomics.Alignment.SpadesGapCloserOptions { Enabled = gapCloserEnabled },
        };
        var pairOptions = new global::Seqeron.Genomics.Alignment.SpadesPairInfoOptions
        {
            MinEdgeLengthForInsertSize = minEdgeLengthForInsertSize,
            RawFilterThreshold = rawFilterThreshold,
            MaxDistanceCoefficient = maxDistanceCoefficient,
            RoundingCoefficient = roundingCoefficient,
            RoundingThreshold = roundingThreshold,
        };
        global::Seqeron.Genomics.Alignment.SpadesPairInfoResult r;
        try
        {
            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPairInfo(
                reads ?? Array.Empty<string>(), kSizes, libs, coverageBound, meanCoverage, careful, ApplySpadesMode(options, assemblyMode, careful),
                assemblyMode == global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell && rawFilterThreshold == 2 ? pairOptions with { RawFilterThreshold = 0 } : pairOptions,
                assemblyMode, cutoff, ToContigLibraries(contigLibraries));
        }
        catch (NotSupportedException e)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }

        return ToPairInfoDto(r);
    }

    private static SpadesPairInfoResultDto ToPairInfoDto(global::Seqeron.Genomics.Alignment.SpadesPairInfoResult r)
        => new(
            ToAssemblyDto(r.Assembly),
            r.Edges.Select(e => new SpadesGraphEdgeDto(e.Id, e.Conjugate, e.Sequence, e.Length, e.Coverage)).ToArray(),
            r.MinEdgeLengthForEstimation,
            r.Libraries.Select(l => new SpadesLibraryPairInfoDto(
                l.Library, l.Usable,
                l.Estimate is null ? null : new SpadesInsertSizeDto(l.Estimate.Mean, l.Estimate.Deviation, l.Estimate.Median, l.Estimate.MedianAbsoluteDeviation,
                    l.Estimate.LeftQuantile, l.Estimate.RightQuantile, l.Estimate.Distribution.OrderBy(kv => kv.Key).Select(kv => kv.Key).ToArray(),
                    l.Estimate.Distribution.OrderBy(kv => kv.Key).Select(kv => kv.Value).ToArray()),
                l.TotalPairs, l.MappedPairs, l.NegativePairs, l.DistinctEdgePairs,
                l.RawIndex.Select(p => new SpadesRawPairedPointDto(p.First, p.Second, p.Distance, p.Weight)).ToArray())).ToArray())
        {
            ContigLibraries = r.ContigLibraries.Count == 0 ? null : r.ContigLibraries.Select(c => new SpadesContigLibraryPathsDto(
                c.Library, SpadesContigLibraryName(c.Type),
                c.Paths.Select(p => new SpadesContigPathDto(p.Edges.ToArray(), p.Gaps.ToArray(), p.GapSequences.ToArray()) { Weight = p.Weight }).ToArray())).ToArray(),
        };

    [McpServerTool(Name = "estimate_spades_distances", Title = "Assembly — SPAdes DistanceEstimation (Clustered + Scaffolding Paired Index)", ReadOnly = true)]
    [Description("The DistanceEstimation stage of SPAdes (ablab/spades v3.15.5 projects/spades/distance_estimation.cpp, paired_info/{distance_estimation,pair_info_filters,pair_info_improver,split_path_constructor,smoothing_distance_estimation,data_divider,peak_finder,weights,pair_info_bounds,paired_info}, assembly_graph/paths/path_processor.hpp, configs/debruijn/distance_estimation.info) on the result of estimate_spades_pair_info: for every usable paired-end library the raw paired index is clustered on the lengths of the graph paths between the two edges (GraphDistanceFinder over a bounded PathProcessor: insert size + deviation - k - 2 upper bound, 3000-call limit; DistanceEstimator: each raw point goes to the nearest path length within max_distance_coeff * deviation, ties split in halves), clusters lighter than clustered_filter_threshold are removed (PairInfoWeightChecker), intersecting clusters are resolved (RefinePairedInfo) and the PairInfoImprover runs twice (RemoveContradictional on edges >= max_repeat_length, FillMissing from the split paths); the scaffolding index (SmoothingDistanceEstimator: DataDivider, WeightDEWrapper, PeakFinder with FFT low-pass) is filled for edge pairs without a connecting path. Points are 32-bit floats compared with the 4-ULP math::eq of SPAdes; every index starts with (e, e, 0, 0) per edge (GraphPack::InitRRIndices). Verified: spades.log 'library index size' before/after the filters, 'Paired info stats' and the saved clustered / scaffolding indices of real spades 3.15.5, and an independent Python transcription (spades_de_oracle.py). Fidelity: edge ids are the reference ids (k-mer index order; vertices made by the simplification included), FillMissing runs over the sixteen vertex chunks of one thread, amb_de is available as ambiguousPairInfoFilter (off in every shipped configuration); remaining deviation: equal-distance equal-coverage edges of PathProcessor are ordered by edge id (visible only past the 3000-call limit).")]
    public static SpadesDistanceEstimationResultDto EstimateSpadesDistances(
        [Description("Input reads of all libraries; reads of no library are unpaired (-s). As SPAdes, every read is cut to its longest stretch of A/C/G/T.")] string[] reads,
        [Description("Strictly increasing odd k sizes (each >= 3), e.g. [21, 33]; null = -k auto (the spades.py default list of the read length: [21, 33, 55], with 77 from reads of 150 bases, 99 and 127 from 250; --sc keeps [21, 33, 55]).")] int[]? kSizes,
        [Description("Paired-end libraries {insertSize, insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list)}.")] SpadesLibraryInput[] libraries,
        [Description("Detected erroneous-connection coverage bound; omitted = fitted by the k-mer coverage model per k.")] double? coverageBound = null,
        [Description("Detected mean coverage; omitted = the model's mean.")] double? meanCoverage = null,
        [Description("SPAdes --careful configuration (default false).")] bool careful = false,
        [Description("correct_mismatches (default true): MismatchCorrection after the last k.")] bool correctMismatches = true,
        [Description("driver_iteration_settings (default true = spades.py): gap closer only for the last k and k >= 55, mismatch correction only for the last k.")] bool driverIterationSettings = true,
        [Description("kmer_index_edge_order (default true): number the initial edges like spades-core 3.15.5 (id 2*i, i = position in the list built by iterating the k-mer index: segment XXH3_64bits(words)*segments>>64, then the packed k-mer words; the larger strand first; perfect loops last) so that the (coverage, id) tie order of the tip clipper matches the real binary; false = the earlier port numbering (pairs by sorted sequence).")] bool kmerIndexEdgeOrder = true,
        [Description("kmer_index_segments (default 10 = 10 x threads of spades -t 1; 160 for the default 16 threads): number of k-mer index segments, used with kmerIndexEdgeOrder.")] int kmerIndexSegments = 10,
        [Description("gap_closer_enable (default true): the gap closer stages run with the libraries.")] bool gapCloserEnabled = true,
        [Description("min_edge_length_for_is_count (default 0; 900 for --meta).")] int minEdgeLengthForInsertSize = 0,
        [Description("de.raw_filter_threshold (default 2).")] int rawFilterThreshold = 2,
        [Description("de.max_distance_coeff (default 2.0): the distance between a raw point and a path length is bounded by size_t(coeff * deviation).")] double maxDistanceCoefficient = 2.0,
        [Description("de.rounding_coeff (default 0.5).")] double roundingCoefficient = 0.5,
        [Description("de.rounding_threshold (default 0 = no rounding).")] double roundingThreshold = 0.0,
        [Description("de.clustered_filter_threshold (default 2.0): lighter clustered points are removed.")] double clusteredFilterThreshold = 2.0,
        [Description("de.linkage_distance_coeff (default 0.0): estimated distances closer than size_t(coeff * deviation) form one cluster.")] double linkageDistanceCoefficient = 0.0,
        [Description("max_repeat_length (default 8000): edges at least that long take part in RemoveContradictional.")] int maxRepeatLength = 8000,
        [Description("pe_params cluster_info (default true): also fill the scaffolding index.")] bool scaffoldingIndex = true,
        [Description("Run the PairInfoImprover (default true).")] bool improvePairedInfo = true,
        [Description("ade.threshold (default 80): maximal distance between two points of a scaffolding cluster.")] int smoothingThreshold = 80,
        [Description("ade.delta_coeff (default 0.4).")] double smoothingDeltaCoefficient = 0.4,
        [Description("ade.percentage (default 0.01): fraction of the data used for the baseline subtraction.")] double smoothingPercentage = 0.01,
        [Description("ade.cutoff (default 3): lowest Fourier frequencies kept.")] int smoothingCutoff = 3,
        [Description("ade.min_peak_points (default 3): a scaffolding cluster needs more points than this.")] int smoothingMinPeakPoints = 3,
        [Description("spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value).")] string? mode = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto (the low threshold of the k-mer coverage model) or a positive coverage value; overrides useCoverageThreshold / coverageThreshold.")] string? coverageCutoff = null,
        [Description("Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them.")] SpadesContigLibraryInput[]? contigLibraries = null,
        [Description("amb_de.enabled (off in every shipped SPAdes configuration; default false): AmbiguousPairInfoChecker. A clustered or scaffolding point between sides of simple bulges (two haplotypes) is kept when the direct weights exceed the crossed ones, whatever its own weight.")] bool ambiguousPairInfoFilter = false,
        [Description("amb_de.haplom_threshold (default 500): an edge belongs to one haplotype when its coverage is below 1.5 times this; only with ambiguousPairInfoFilter.")] double ambiguousHaplomeThreshold = 500)
    {
        var assemblyMode = ParseSpadesMode(mode);
        var cutoff = ParseCoverageCutoff(coverageCutoff);
        if (libraries is null)
            throw new ArgumentException("libraries cannot be null", nameof(libraries));
        var libs = libraries.Select(l => ToSpadesLibrary(l.InsertSize, l.InsertSizeDeviation, l.Orientation, l.ReadIndices, l.Type, nameof(libraries), l.SeparateSingleReads)).ToList();
        var options = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
        {
            CorrectMismatches = correctMismatches,
            DriverIterationSettings = driverIterationSettings,
            EdgeIdOrder = kmerIndexEdgeOrder ? global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex : global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.SortedSequence,
            KmerIndexSegments = kmerIndexSegments,
            GapCloser = new global::Seqeron.Genomics.Alignment.SpadesGapCloserOptions { Enabled = gapCloserEnabled },
        };
        var pairOptions = new global::Seqeron.Genomics.Alignment.SpadesPairInfoOptions
        {
            MinEdgeLengthForInsertSize = minEdgeLengthForInsertSize,
            RawFilterThreshold = rawFilterThreshold,
            MaxDistanceCoefficient = maxDistanceCoefficient,
            RoundingCoefficient = roundingCoefficient,
            RoundingThreshold = roundingThreshold,
        };
        var deOptions = new global::Seqeron.Genomics.Alignment.SpadesDistanceEstimationOptions
        {
            ClusteredFilterThreshold = clusteredFilterThreshold,
            LinkageDistanceCoefficient = linkageDistanceCoefficient,
            MaxDistanceCoefficient = maxDistanceCoefficient,
            MaxRepeatLength = maxRepeatLength,
            ScaffoldingIndex = scaffoldingIndex,
            ImprovePairedInfo = improvePairedInfo,
            SmoothingThreshold = smoothingThreshold,
            SmoothingDeltaCoefficient = smoothingDeltaCoefficient,
            SmoothingPercentage = smoothingPercentage,
            SmoothingCutoff = smoothingCutoff,
            SmoothingMinPeakPoints = smoothingMinPeakPoints,
            AmbiguousPairInfoFilter = ambiguousPairInfoFilter,
            AmbiguousHaplomeThreshold = ambiguousHaplomeThreshold,
        };
        global::Seqeron.Genomics.Alignment.SpadesDistanceEstimationResult r;
        try
        {
            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesDistances(
                reads ?? Array.Empty<string>(), kSizes, libs, coverageBound, meanCoverage, careful, ApplySpadesMode(options, assemblyMode, careful),
                assemblyMode == global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell && rawFilterThreshold == 2 ? pairOptions with { RawFilterThreshold = 0 } : pairOptions,
                deOptions, assemblyMode, cutoff, ToContigLibraries(contigLibraries));
        }
        catch (NotSupportedException e)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }
        catch (InvalidOperationException e)
        {
            throw new ArgumentException(e.Message, nameof(libraries), e);
        }

        static SpadesClusteredPointDto[] Points(IReadOnlyList<global::Seqeron.Genomics.Alignment.SpadesClusteredPoint> pts)
            => pts.Select(p => new SpadesClusteredPointDto(p.First, p.Second, p.Distance, p.Weight, p.Variance)).ToArray();
        return new SpadesDistanceEstimationResultDto(
            ToPairInfoDto(r.PairInfo),
            r.Libraries.Select(l => new SpadesLibraryDistancesDto(
                l.Library, Points(l.Clustered), Points(l.Scaffolding),
                l.ClusteredIndexSizeBeforeFilter, l.ClusteredIndexSizeAfterFilter, l.ScaffoldingIndexSizeBeforeFilter, l.ScaffoldingIndexSizeAfterFilter,
                l.ImproverStats.Select(x => new SpadesImproverStatsDto(x.Missing, x.Contradictional)).ToArray(), l.ClusteredIndexSize)).ToArray());
    }

    [McpServerTool(Name = "estimate_spades_paths", Title = "Assembly — SPAdes RepeatResolution (PathExtend) Contigs and Scaffolds", ReadOnly = true)]
    [Description("The RepeatResolution stage of SPAdes (ablab/spades v3.15.5 modules/path_extend/pipeline/{launcher,extenders_logic,launch_support}, path_extender.hpp + path_extenders.cpp, extension_chooser.hpp, weight_counter.hpp, ideal_pair_info.hpp, pe_resolver.cpp, overlap_remover.cpp, path_deduplicator.hpp, loop_traverser.cpp, gap_analyzer.cpp, overlap_analysis.hpp + ssw, scaffolder2015/path_polisher.cpp, assembly_graph/paths/bidirectional_path*, projects/spades/contig_output_stage.cpp, configs/debruijn/pe_params.info) for paired-end libraries and for unpaired reads (reads of no library: the single-read extender of spades.py -s - read paths of the final graph, LongReadsExtensionChooser with long_reads.single_reads filtering 1.25, weight_priority 5.0, unique_edge_priority 10000, coverage-based short-loop resolution; with a paired-end library the unpaired reads belong to it, as -1 -2 -s, and add no extender) on the result of estimate_spades_distances (scaffolding_mode old_pe_2015, base mode): seeds = canonical edges (longest first) grown in both directions by SimpleExtender per library (PathCoverWeightCounter on the clustered index, SimpleExtensionChooser: single_threshold 0.1, weight_threshold 0.5, priority_coeff 1.5, trivial / bulge / no-ideal-info / ambiguous exclusion), ScaffoldingPathExtender per library (scaffolding index, gap fixing by SSW local alignment then Hamming overlap), and the loop-resolving SimpleExtender; then Deduplicate, OverlapRemover (MarkOverlaps + PathSplitter), interstrand-bulge filter, uncovered edges, PathPolisher (DijkstraGapCloser), LoopTraverser and the finalisation again. scaffolds = final paths with N-filled gaps (scaffolds.fasta); contigs = scaffolds broken at gaps and deduplicated (contigs.fasta). Verified: final contigs.fasta and scaffolds.fasta of real spades 3.15.5 (--only-assembler) on the generated assemblies of the corpus, and an independent Python transcription (spades_pe_oracle.py, spades_ssw_oracle.py). Fidelity: edge ids are the reference ids, so ties resolved by id follow them; remaining deviations: the outgoing edges of a vertex are visited in edge-id order; the RNA / meta / plasmid / moleculo pipelines and strand-specific selection are not part of the stage. A dataset of mate-pair libraries only (no paired-end, single or contig library) maps the reads of every library with an estimated insert size as single reads too and extends with them (HasOnlyMP). Single-read libraries (libraries[].type = single) extend one by one. High-quality mate-pair libraries (libraries[].type = hq-mate-pairs; PairInfoCount neither filters nor rounds their raw index, DistanceEstimation and the gap closer skip them): the main unique-edge storage (edges >= max(2000, largest mate-pair insert size) with a coverage strictly within median x (1 +- 0.5) of the long edges, or x (1 +- 50) when the coverage of the long edges is not uniform), storages of decreasing length (step 300 down to 500), one mate-pair ScaffoldingPathExtender per library and storage (ExtensionChooser2015 over the raw index: from the last unique edge of the path the next unique edge confirmed by >= 2 pairs, graph-connected edges count twice, unique and best in both directions, gap >= k + 10, no gap joiners) with UsedUniqueStorage (a unique edge is used once), and the MatePairGapCloser in the path polisher; verified against real spades 3.15.5 (hq-mate-pairs) final contigs.fasta and scaffolds.fasta. assemble_de_bruijn_spades returns these contigs by default.")]
    public static SpadesPathExtendResultDto EstimateSpadesPaths(
        [Description("Input reads of all libraries; reads of no library are unpaired (-s). As SPAdes, every read is cut to its longest stretch of A/C/G/T.")] string[] reads,
        [Description("Strictly increasing odd k sizes (each >= 3), e.g. [21, 33]; null = -k auto (the spades.py default list of the read length: [21, 33, 55], with 77 from reads of 150 bases, 99 and 127 from 250; --sc keeps [21, 33, 55]).")] int[]? kSizes,
        [Description("Paired libraries {insertSize, insertSizeDeviation?, orientation? (fr default|rf|ff|rr), readIndices? (flat mate pairs; omitted = consecutive mates of the whole read list), type? (paired-end default|hq-mate-pairs)}.")] SpadesLibraryInput[] libraries,
        [Description("Detected erroneous-connection coverage bound; omitted = fitted by the k-mer coverage model per k.")] double? coverageBound = null,
        [Description("Detected mean coverage; omitted = the model's mean.")] double? meanCoverage = null,
        [Description("SPAdes --careful configuration (default false).")] bool careful = false,
        [Description("correct_mismatches (default true): MismatchCorrection after the last k.")] bool correctMismatches = true,
        [Description("driver_iteration_settings (default true = spades.py).")] bool driverIterationSettings = true,
        [Description("kmer_index_edge_order (default true): number the initial edges like spades-core 3.15.5 (id 2*i, i = position in the list built by iterating the k-mer index: segment XXH3_64bits(words)*segments>>64, then the packed k-mer words; the larger strand first; perfect loops last) so that the (coverage, id) tie order of the tip clipper matches the real binary; false = the earlier port numbering (pairs by sorted sequence).")] bool kmerIndexEdgeOrder = true,
        [Description("kmer_index_segments (default 10 = 10 x threads of spades -t 1; 160 for the default 16 threads): number of k-mer index segments, used with kmerIndexEdgeOrder.")] int kmerIndexSegments = 10,
        [Description("gap_closer_enable (default true).")] bool gapCloserEnabled = true,
        [Description("use_scaffolder + scaffolder.enabled (default true): scaffolding extender and loop traversal (stretches of N can still come from the loop resolver and the polisher).")] bool scaffolding = true,
        [Description("extension_options.single_threshold (default 0.1).")] double singleThreshold = 0.1,
        [Description("extension_options.weight_threshold (default 0.5).")] double weightThreshold = 0.5,
        [Description("extension_options.priority_coeff (default 1.5).")] double priorityCoefficient = 1.5,
        [Description("normalize_weight (default true).")] bool normalizeWeight = true,
        [Description("scaffolder.cl_threshold (default 0).")] double clusterThreshold = 0.0,
        [Description("scaffolder.var_coeff (default 3.0).")] double varianceCoefficient = 3.0,
        [Description("scaffolder.use_la_gap_joiner (default true).")] bool useLocalAlignmentGapJoiner = true,
        [Description("scaffolder.min_gap_score (default 0.7).")] double minGapScore = 0.7,
        [Description("scaffolder.max_can_overlap (default 1.0).")] double maxCanOverlap = 1.0,
        [Description("scaffolder.short_overlap (default 6).")] int shortOverlap = 6,
        [Description("scaffolder.artificial_gap (default 10).")] int artificialGap = 10,
        [Description("overlap_removal.enabled (default true).")] bool overlapRemoval = true,
        [Description("avoid_rc_connections (default true).")] bool avoidReverseComplementConnections = true,
        [Description("loop traversal (default true; needs scaffolding).")] bool loopTraversal = true,
        [Description("Upper bound of the gaps the polisher closes; omitted = the largest right insert size quantile (of the mate-pair libraries as well).")] int? maxPolisherGap = null,
        [Description("scaffolding2015.unique_length_upper_bound (default 2000): minimal length of the main unique-edge storage (mate-pair libraries only; raised to the largest mean insert size of the hq-mate-pair libraries).")] int uniqueLengthUpperBound = 2000,
        [Description("scaffolding2015.unique_length_lower_bound (default 500): the shortest storage of the series of decreasing lengths.")] int uniqueLengthLowerBound = 500,
        [Description("scaffolding2015.unique_length_step (default 300).")] int uniqueLengthStep = 300,
        [Description("uniqueness_analyser.unique_coverage_variation (default 0.5).")] double uniqueCoverageVariation = 0.5,
        [Description("uniqueness_analyser.enabled (default true).")] bool uniquenessAnalyser = true,
        [Description("uniqueness_analyser.nonuniform_coverage_variation (default 50).")] double nonuniformCoverageVariation = 50,
        [Description("uniqueness_analyser.uniformity_fraction_threshold (default 0.8).")] double uniformityFractionThreshold = 0.8,
        [Description("scaffolding2015.relative_weight_cutoff (default 2.0).")] double relativeWeightCutoff = 2.0,
        [Description("scaffolding2015.graph_connectivity_max_edges (default 200000).")] int graphConnectivityMaxEdges = 200000,
        [Description("spades.py assembly mode: default (omitted), sc (--sc, MDA single-cell: mda_mode.info simplification / pe / de parameters, k list stays 21,33,55 under kSizes omitted; with careful: careful_mda_mode.info) or isolate (--isolate: isolate_mode.info = careful_mode.info; rejects careful = true like spades.py; no BayesHammer). The preset switches are added to the explicit parameters (a flag is OR-ed, a parameter still at its SPAdes default takes the preset value).")] string? mode = null,
        [Description("spades.py --cov-cutoff: off (default, omitted), auto (the low threshold of the k-mer coverage model) or a positive coverage value; overrides useCoverageThreshold / coverageThreshold.")] string? coverageCutoff = null,
        [Description("spades.py --disable-rr (rr_enable false): no pair info / distance estimation / path extension; the contigs are before_rr.fasta (the canonical simplified graph edges, one single-edge path each) and there are no scaffolds.")] bool disableRepeatResolution = false,
        [Description("Contig and long-read libraries of spades.py {contigs, type? (trusted-contigs default; untrusted-contigs, pacbio, nanopore, sanger)}: --trusted-contigs / --untrusted-contigs / --pacbio / --nanopore / --sanger (contigs = the sequences, also for long reads). Contigs are split at runs of 10 N (other non-ACGT characters become A). Trusted contigs join the graph of every k and are mapped on the final graph. The other kinds are aligned by the SPAdes GAligner (BWA-mem seeds, chains, graph gap filling) before the paired-read mapping; gaps of the graph are closed with the first contig sequence (untrusted) or a partial-order-alignment consensus of at least two reads (long reads), and their alignment paths drive a long-read extender and a long-read scaffolding extender. With mode sc (scaffolding_mode old) no long-read scaffolding runs. spades.py needs at least one unpaired, paired-end or high-quality mate-pair read library besides them.")] SpadesContigLibraryInput[]? contigLibraries = null,
        [Description("pe_params.info use_coordinated_coverage (default false in every shipped config): appends the coordinated-coverage extender of library 0 (CoverageAwareIdealInfoProvider + IdealBasedExtensionChooser joined with the CoordinatedCoverageExtensionChooser) after all other extenders: a path longer than coordinatedCoverageMinPathLength with coverage above 10 leaves a repeat component of short edges through the single long coverage-compatible edge. Real spades 3.15.5 changes the output on 59 of 220 generated rows (repeat between flanks of different coverage).")] bool useCoordinatedCoverage = false,
        [Description("coordinated_coverage.max_edge_length_repeat (default 300).")] int coordinatedCoverageMaxEdgeLength = 300,
        [Description("coordinated_coverage.delta (default 0.5).")] double coordinatedCoverageDelta = 0.5,
        [Description("coordinated_coverage.min_path_len (default 1000).")] int coordinatedCoverageMinPathLength = 1000,
        [Description("amb_de.enabled (off in every shipped SPAdes configuration; default false): AmbiguousPairInfoChecker. A clustered or scaffolding point between sides of simple bulges (two haplotypes) is kept when the direct weights exceed the crossed ones, whatever its own weight.")] bool ambiguousPairInfoFilter = false,
        [Description("amb_de.haplom_threshold (default 500): an edge belongs to one haplotype when its coverage is below 1.5 times this; only with ambiguousPairInfoFilter.")] double ambiguousHaplomeThreshold = 500,
        [Description("scaffold_graph construct + output (off in every shipped SPAdes configuration; default false): also return scaffold_graph.data and scaffold_graph_single.dot; contigs and scaffolds do not change.")] bool scaffoldGraph = false,
        [Description("Link the k-mer coverage model against NLopt 2.7.1 x-tolerance (Debian/Ubuntu spades 3.15.5 build) instead of the NLopt bundled with the SPAdes sources (default false); on flat likelihoods the fitted coverage bound can differ.")] bool systemNloptStopRule = false)
    {
        var assemblyMode = ParseSpadesMode(mode);
        var cutoff = ParseCoverageCutoff(coverageCutoff);
        if (libraries is null)
            throw new ArgumentException("libraries cannot be null", nameof(libraries));
        var libs = libraries.Select(l => ToSpadesLibrary(l.InsertSize, l.InsertSizeDeviation, l.Orientation, l.ReadIndices, l.Type, nameof(libraries), l.SeparateSingleReads)).ToList();
        var options = new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions
        {
            CorrectMismatches = correctMismatches,
            DriverIterationSettings = driverIterationSettings,
            EdgeIdOrder = kmerIndexEdgeOrder ? global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.KmerIndex : global::Seqeron.Genomics.Alignment.SpadesEdgeIdOrder.SortedSequence,
            KmerIndexSegments = kmerIndexSegments,
            GapCloser = new global::Seqeron.Genomics.Alignment.SpadesGapCloserOptions { Enabled = gapCloserEnabled },
        };
        var peOptions = new global::Seqeron.Genomics.Alignment.SpadesPathExtendOptions
        {
            Scaffolding = scaffolding,
            SingleThreshold = singleThreshold,
            WeightThreshold = weightThreshold,
            PriorityCoefficient = priorityCoefficient,
            NormalizeWeight = normalizeWeight,
            ClusterThreshold = clusterThreshold,
            VarianceCoefficient = varianceCoefficient,
            UseLocalAlignmentGapJoiner = useLocalAlignmentGapJoiner,
            MinGapScore = minGapScore,
            MaxCanOverlap = maxCanOverlap,
            ShortOverlap = shortOverlap,
            ArtificialGap = artificialGap,
            OverlapRemoval = overlapRemoval,
            AvoidReverseComplementConnections = avoidReverseComplementConnections,
            LoopTraversal = loopTraversal,
            MaxPolisherGap = maxPolisherGap,
            UniqueLengthUpperBound = uniqueLengthUpperBound,
            UniqueLengthLowerBound = uniqueLengthLowerBound,
            UniqueLengthStep = uniqueLengthStep,
            UniqueCoverageVariation = uniqueCoverageVariation,
            UniquenessAnalyser = uniquenessAnalyser,
            NonuniformCoverageVariation = nonuniformCoverageVariation,
            UniformityFractionThreshold = uniformityFractionThreshold,
            RelativeWeightCutoff = relativeWeightCutoff,
            GraphConnectivityMaxEdges = graphConnectivityMaxEdges,
            UseCoordinatedCoverage = useCoordinatedCoverage,
            CoordinatedCoverageMaxEdgeLength = coordinatedCoverageMaxEdgeLength,
            CoordinatedCoverageDelta = coordinatedCoverageDelta,
            CoordinatedCoverageMinPathLength = coordinatedCoverageMinPathLength,
            ScaffoldGraph = scaffoldGraph ? new global::Seqeron.Genomics.Alignment.SpadesScaffoldGraphOptions() : null,
        };
        if (systemNloptStopRule) options = options with { CoverageModelStopRule = global::Seqeron.Genomics.Alignment.SpadesNloptStopRule.System27 };
        global::Seqeron.Genomics.Alignment.SpadesPathExtendResult r;
        try
        {
            if (assemblyMode == global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell)
            {
                // mda_mode.info pe.params.extension_options: single_threshold 0.3, weight_threshold 0.6 (parameters still at the SPAdes defaults)
                var preset = global::Seqeron.Genomics.Alignment.SpadesPathExtendOptions.ForMode(assemblyMode);
                peOptions = peOptions with
                {
                    SingleThreshold = singleThreshold == 0.1 ? preset.SingleThreshold : singleThreshold,
                    WeightThreshold = weightThreshold == 0.5 ? preset.WeightThreshold : weightThreshold,
                    OldScaffoldingMode = preset.OldScaffoldingMode,       // mda_mode.info scaffolding_mode old
                    UnevenDepth = preset.UnevenDepth,                     // config.info uneven_depth (mode mda)
                };
            }

            r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesPathExtend(
                reads ?? Array.Empty<string>(), kSizes, libs, coverageBound, meanCoverage, careful, ApplySpadesMode(options, assemblyMode, careful),
                assemblyMode == global::Seqeron.Genomics.Alignment.SpadesAssemblyMode.SingleCell ? global::Seqeron.Genomics.Alignment.SpadesPairInfoOptions.ForMode(assemblyMode) : null,
                new global::Seqeron.Genomics.Alignment.SpadesDistanceEstimationOptions
                {
                    AmbiguousPairInfoFilter = ambiguousPairInfoFilter, AmbiguousHaplomeThreshold = ambiguousHaplomeThreshold,
                },
                peOptions, assemblyMode, cutoff, disableRepeatResolution, ToContigLibraries(contigLibraries));
        }
        catch (NotSupportedException e)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }
        catch (InvalidOperationException e)
        {
            throw new ArgumentException(e.Message, nameof(libraries), e);
        }

        static SpadesPathExtendPathDto[] Paths(IReadOnlyList<global::Seqeron.Genomics.Alignment.SpadesPathExtendPath> ps)
            => ps.Select(p => new SpadesPathExtendPathDto(p.Edges.ToArray(), p.Gaps.ToArray(), p.Sequence, p.Coverage)).ToArray();
        return new SpadesPathExtendResultDto(
            r.Distances.PairInfo.Edges.Select(e => new SpadesGraphEdgeDto(e.Id, e.Conjugate, e.Sequence, e.Length, e.Coverage)).ToArray(),
            Paths(r.Scaffolds), Paths(r.Contigs),
            r.UniqueEdgeStorages.Select(u => new SpadesUniqueEdgeStorageDto(u.MinLength, u.Edges.ToArray())).ToArray(),
            r.ScaffoldGraph?.ToData(), r.ScaffoldGraph?.ToDot());
    }

    [McpServerTool(Name = "correct_reads_bayes_hammer", Title = "Assembly — SPAdes BayesHammer Read Error Correction", ReadOnly = true)]
    [Description("BayesHammer (Nikolenko et al. 2013; ablab/spades v3.15.5 projects/hammer main.cpp, kmer_data.cpp, hamcluster.cpp, kmer_cluster.cpp, expander.cpp, read_corrector.cpp, hammer_tools.cpp, configs/hammer/config.info): k = 21 k-mer statistics from the Phred qualities (reads trimmed of N and Phred <= 4 ends), components of the Hamming-distance-1 graph, Bayesian subclustering (l-means with consensus centres, BIC, centre quality > 0.995 and cluster quality > 0.9, or > 0.98), solid k-mer expansion over fully covered reads (<= 25 rounds), best-first correction of the longest solid stretch to the right and left (substitution penalties 5/1, extension 1/2, size cap 100 log2(len)). Reads without a solid k-mer or shorter than 21 are dropped; of a pair a surviving mate whose partner is dropped becomes a single read. Give reads (+ qualities) for single reads, or leftReads/rightReads (+ singleReads) for a paired library. spades.py runs this stage by default before the assembler. Single thread; k-mers are numbered by the reference perfect-hash index (kmerOrder = spades, default; ascending = the earlier 2-bit order). The ends are trimmed as Read::trimLeftRight does it: after a left trim of L bases a bad right tail of at most 2L bases is kept, so returned reads may keep such a tail. Several libraries (spades.py --pe1-* --pe2-* -s): give `libraries` instead of the read arrays; one k-mer index, Hamming components, subclusters and expansion are built over the reads of every library (a k-mer of one library supports the correction of another), correction and pair bookkeeping run per library; the quality offset is detected from the first library with reads; results are in `libraries` (the top-level read arrays stay empty, the counters are those of the whole run). Verified against real spades.py 3.15.5 runs with 2-3 libraries. tau > 1 not ported (never set by SPAdes).")]
    public static BayesHammerResultDto CorrectReadsBayesHammer(
        [Description("Single reads (library of unpaired reads); may be combined with leftReads/rightReads (then they are the single reads of the library).")] string[]? reads = null,
        [Description("Phred quality strings of reads (one per read, omitted or a null element = constant quality 40).")] string?[]? qualities = null,
        [Description("Left mates of a paired library (same order as rightReads).")] string[]? leftReads = null,
        [Description("Quality strings of leftReads.")] string?[]? leftQualities = null,
        [Description("Right mates of a paired library.")] string[]? rightReads = null,
        [Description("Quality strings of rightReads.")] string?[]? rightQualities = null,
        [Description("input_qvoffset (spades.py --phred-offset: 33 and 64 are the documented values, any 0..255 is accepted; 40 verified on 100 real rows); omitted = determine_offset (quality character < ';' = 33, > 'K' = 64 within the first 10000 reads, otherwise an error).")] int? qualityOffset = null,
        [Description("input_trim_quality (default 4).")] int trimQuality = 4,
        [Description("count_filter_singletons (default false; spades.py sets it for --meta/--large-genome).")] bool filterSingletons = false,
        [Description("bayes_singleton_threshold (default 0.995).")] double singletonThreshold = 0.995,
        [Description("bayes_nonsingleton_threshold (default 0.9).")] double nonSingletonThreshold = 0.9,
        [Description("bayes_use_hamming_dist (default false).")] bool useHammingDistance = false,
        [Description("bayes_hammer_mode (default false): one cluster per Hamming component, every centre solid.")] bool hammerMode = false,
        [Description("bayes_initial_refine (default true).")] bool initialRefine = true,
        [Description("correct_use_threshold (default true).")] bool useCorrectThreshold = true,
        [Description("correct_threshold (default 0.98).")] double correctThreshold = 0.98,
        [Description("expand_max_iterations (default 25).")] int expandMaxIterations = 25,
        [Description("general_max_iterations (default 1, as spades.py).")] int maxIterations = 1,
        [Description("Phred value for reads given without quality (default 40; extension, hammer requires FASTQ).")] int defaultQuality = 40,
        [Description("Several libraries in order: [{leftReads, leftQualities, rightReads, rightQualities, singleReads, singleQualities}] (instead of reads/leftReads/rightReads).")] BayesHammerLibraryInput[]? libraries = null,
        [Description("k-mer numbering: spades (default; the minimal perfect hash index of spades-hammer, so corrected reads equal the real ones) or ascending (the earlier 2-bit order).")] string? kmerOrder = null,
        [Description("corrected FASTQ output (spades.py --only-error-correction: corrected/*.cor.fastq): true adds fastq = N-padded corrected reads and their quality lines in the input offset (per library with libraries).")] bool includeFastq = false)
    {
        static BayesHammerFastqDto Fastq(global::Seqeron.Genomics.Alignment.BayesHammerResult x) => new(
            x.PaddedLeftReads.ToArray(), x.PaddedLeftQualities.ToArray(), x.PaddedRightReads.ToArray(), x.PaddedRightQualities.ToArray(),
            x.PaddedSingleReads.ToArray(), x.PaddedSingleQualities.ToArray());
        var order = kmerOrder?.ToLowerInvariant() switch
        {
            null or "spades" => global::Seqeron.Genomics.Alignment.BayesHammerKmerOrder.SpadesIndex,
            "ascending" => global::Seqeron.Genomics.Alignment.BayesHammerKmerOrder.Ascending,
            _ => throw new ArgumentException($"Unknown kmerOrder '{kmerOrder}': use spades or ascending.", nameof(kmerOrder)),
        };
        if (libraries is not null)
        {
            if (reads is not null || qualities is not null || leftReads is not null || leftQualities is not null || rightReads is not null || rightQualities is not null)
                throw new ArgumentException("Give either libraries or the single-library read arrays, not both.", nameof(libraries));
            if (libraries.Length == 0 || libraries.Any(l => l is null))
                throw new ArgumentException("libraries must hold at least one library and no null entry.", nameof(libraries));
        }

        var options = new global::Seqeron.Genomics.Alignment.BayesHammerOptions
        {
            QualityOffset = qualityOffset,
            TrimQuality = trimQuality,
            FilterSingletons = filterSingletons,
            SingletonThreshold = singletonThreshold,
            NonSingletonThreshold = nonSingletonThreshold,
            UseHammingDistance = useHammingDistance,
            HammerMode = hammerMode,
            InitialRefine = initialRefine,
            UseCorrectThreshold = useCorrectThreshold,
            CorrectThreshold = correctThreshold,
            ExpandMaxIterations = expandMaxIterations,
            MaxIterations = maxIterations,
            DefaultQuality = defaultQuality,
            KmerOrder = order,
        };
        if (libraries is not null)
        {
            var results = global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammerLibraries(
                libraries.Select(l => new global::Seqeron.Genomics.Alignment.BayesHammerLibrary(
                    l.LeftReads ?? Array.Empty<string>(), l.LeftQualities, l.RightReads ?? Array.Empty<string>(), l.RightQualities, l.SingleReads, l.SingleQualities)).ToList(),
                options);
            var all = results[0].Statistics;
            return new BayesHammerResultDto([], [], [], [],
                all.IndexedKmers, all.SolidKmers, all.NonReadCenters, all.ExpansionIterations, all.ChangedReads, all.ChangedNucleotides, all.UncorrectedNucleotides,
                all.TotalNucleotides, all.Iterations,
                results.Select(x => new BayesHammerLibraryResultDto(x.LeftReads.ToArray(), x.RightReads.ToArray(), x.SingleReads.ToArray(), x.PairIndices.ToArray(), includeFastq ? Fastq(x) : null)).ToArray());
        }

        var r = leftReads is null && rightReads is null
            ? global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammer(reads ?? Array.Empty<string>(), qualities, options)
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammer(
                leftReads ?? Array.Empty<string>(), leftQualities, rightReads ?? Array.Empty<string>(), rightQualities, reads, qualities, options);
        var s = r.Statistics;
        return new BayesHammerResultDto(r.LeftReads.ToArray(), r.RightReads.ToArray(), r.SingleReads.ToArray(), r.PairIndices.ToArray(),
            s.IndexedKmers, s.SolidKmers, s.NonReadCenters, s.ExpansionIterations, s.ChangedReads, s.ChangedNucleotides, s.UncorrectedNucleotides,
            s.TotalNucleotides, s.Iterations, Fastq: includeFastq ? Fastq(r) : null);
    }

    [McpServerTool(Name = "fit_spades_coverage_model", Title = "Assembly — SPAdes K-mer Coverage Model", ReadOnly = true)]
    [Description("SPAdes k-mer coverage model (GenomicInfoFiller + KMerCoverageModel::Fit, ablab/spades v3.15.5 kmer_coverage_model.cpp, genomic_info_filler.cpp, math/smooth.hpp): the (k+1)-mer coverage histogram (element c-1 = number of k-mer records of coverage c, two records per canonical (k+1)-mer; from the reads when `histogram` is omitted) is smoothed (Tukey 3RS3R), the valley and the first maximum after it give the start values, and an EM loop with a Nelder-Mead M step (NLopt LN_NELDERMEAD, ftol/xtol 1e-8) fits a mixture of a Pareto-type error component and up to 10 copy-number skew-normal components (zeta weights). Returns the erroneous-connection bound ecBound (cb auto), the fitted mean coverage (estimatedMean, 0 when not converged), the low threshold, the genome size estimate and trustedBound (only with useCoverageThreshold). fitted = false when the histogram has at most 10 coverage values (SPAdes stops with 'Invalid kmer coverage histogram').")]
    public static SpadesCoverageFitDto FitSpadesCoverageModel(
        [Description("(k+1)-mer coverage histogram; omitted = computed from reads and k.")] long[]? histogram = null,
        [Description("Reads for the histogram (used when histogram is omitted).")] string[]? reads = null,
        [Description("Graph k for the histogram of the reads (odd >= 3).")] int k = 21,
        [Description("kmer_coverage_model.probability_threshold (default 0.05).")] double probabilityThreshold = 0.05,
        [Description("kmer_coverage_model.strong_probability_threshold (default 0.999).")] double strongProbabilityThreshold = 0.999,
        [Description("kmer_coverage_model.use_coverage_threshold (default false).")] bool useCoverageThreshold = false,
        [Description("kmer_coverage_model.coverage_threshold (default 10).")] double coverageThreshold = 10.0,
        [Description("Average read length (only with useCoverageThreshold; default: mean length of reads).")] double? averageReadLength = null)
    {
        IReadOnlyList<long> hist;
        double arl = averageReadLength ?? 0;
        int maxLen = 0;
        if (histogram is not null)
        {
            hist = histogram;
        }
        else
        {
            if (reads is null || reads.Length == 0)
                throw new ArgumentException("Either histogram or reads must be given", nameof(histogram));
            if (k < 3 || k % 2 == 0)
                throw new ArgumentOutOfRangeException(nameof(k), k, "SPAdes requires odd k >= 3.");
            hist = global::Seqeron.Genomics.Alignment.SequenceAssembler.SpadesKmerCoverageHistogram(reads, k);
            maxLen = reads.Max(r => r?.Length ?? 0);
            if (averageReadLength is null)
                arl = reads.Average(r => (double)(r?.Length ?? 0));
        }

        var fit = global::Seqeron.Genomics.Alignment.SequenceAssembler.FitSpadesKmerCoverageModel(
            hist, probabilityThreshold, strongProbabilityThreshold, useCoverageThreshold, coverageThreshold, arl, maxLen, k);
        return new SpadesCoverageFitDto(fit.Fitted, fit.Converged, fit.EcBound, fit.TrustedBound, fit.EstimatedMean, fit.LowThreshold,
            fit.GenomeSize, fit.MeanCoverage, fit.SdCoverage, hist.ToArray());
    }

    [McpServerTool(Name = "resolve_repeats_with_read_pairs", Title = "Assembly — Read-Pair Repeat Resolution (Velvet Pebble)", ReadOnly = true)]
    [Description("Velvet Pebble repeat resolution (Zerbino 2009; Velvet 1.2.10 shortReadPairs.c / scaffold.c / readCoherentGraph.c / run2.c, manual 3.2.3, 4.1.2, 4.2.1): nodes = unitigs of the double-stranded k-mer graph of all reads; unique nodes by the isUniqueSolexa test (length > 50 k-mers, coverage vs expectedCoverage = Velvet -exp_cov); both mates are placed on the nodes, read-pair connections (projectFromReadPair: distance/variance from the insert size) and single-read connections (projectFromSingleRead: reads lying on two nodes, direct counts; singleReadConnections, always on in Velvet) are kept when >= minPairCount paired+direct and >= pairedExpFraction of the expected paired count (summed over the libraries); from every unique node the nodes within insert distance are explored and the unique consistent path through repeat nodes is absorbed, joining unique nodes through the repeat; with scaffolding (Velvet -scaffolding, default yes) a node without a clear path is joined to its opposite node by max(estimated gap, 10) N; 1 + number of libraries rounds (run2.c pebbleRounds). Library 1 = pairs/insertLength/insertStdDev, optional library 2 = pairs2/insertLength2/insertStdDev2 (Velvet -ins_length2, CATEGORIES = 2); matePair[2] = Velvet -shortMatePaired[2] (shadow library: projected in its own pass, skipped where a supported opposite-orientation connection exists); sameStrand[2] = circularised library whose first reads are reverse-complemented first (manual 4.1.2). Pairs are FR (read1 forward, read2 on the opposite strand); insertLength = fragment length (-ins_length). cleanGraph/coverageCutoff run Velvet's pre-resolution cleaning (the DBG unit's tip clipping, Tour Bus, clipTipsHard, -cov_cutoff). Read markers follow fillUpGraph (a read entering a node is annotated (0, j), a read meeting a node twice is blurred). Omitted insertLength = Velvet's estimateLibraryInsertLength, omitted expectedCoverage = -exp_cov auto. Every option not given takes velvetg 1.2.10's value (since R24a): cleanGraph true (velvetg always clips tips and runs Tour Bus), -cov_cutoff none for a numeric expectedCoverage and auto for -exp_cov auto, coverage_mask 1 (lower-case letters where no read position covers a contig), the packaged binary's cleanUpRedundancy read. correctGraphLocally (localCorrection, default true) runs before every step. The whole stage runs on Velvet's node graph as shortReadPairs.c / scaffold.c / run2.c do (R9-WP1): read-order graph with per-node read starts, connection splay trees turned into lists once per round and updated in place (recenterNode, recenterLocalScaffold, absorbExtensionInScaffold, adjustShortReads), gap markers (N), renumbered nodes, dubious reads, -cov_cutoff (autoCoverageCutoff = auto), contigs = nodes of at least k k-mers (an even k is decremented by velvethHashLength as velveth does). Velvet's -reference sequences (references), -longPaired reads (longPairs, longInsertLength), -max_coverage and -conserveLong are modelled on the node graph (R13); the pair branch of projectFromLongRead and the long-read library count as one more Pebble round. Velvet 1.2.10 has no max_gap parameter. The multi-k driver velveth DIR m,M,s (kMax, kStep; k = m) assembles every hash length m, m+s, ... < M on its own as velvetg does on DIR_k (F1191). runReport returns velvetg's -exportFiltered contigs and -unused_reads usage (F1192).")]
    public static RepeatResolutionResult ResolveRepeatsWithReadPairs(
        [Description("Read pairs {read1, read2} as sequenced (FR).")] ReadPairDto[] pairs,
        [Description("k-mer size (>= 2, odd recommended).")] int k,
        [Description("Fragment (insert) length > 0 (Velvet -ins_length); omitted = estimated by Velvet's estimateLibraryInsertLength from the pairs whose reads lie on one node (re-estimated at every Pebble round).")] double? insertLength = null,
        [Description("Insert length standard deviation > 0 (Velvet -ins_length_sd); omitted = insert/10 for a given insert length, the estimated deviation for an estimated one.")] double? insertStdDev = null,
        [Description("Expected k-mer coverage of unique regions > 0 (Velvet -exp_cov); omitted = Velvet '-exp_cov auto' (length-weighted median node coverage, estimated_cov).")] double? expectedCoverage = null,
        [Description("Velvet -min_pair_count (default 5).")] int minPairCount = 5,
        [Description("Velvet -paired_exp_fraction (default 0.1).")] double pairedExpFraction = 0.1,
        [Description("Contigs shorter than this are dropped (default 0).")] int minContigLength = 0,
        [Description("Optional additional unpaired reads that contribute to the graph.")] string[]? extraReads = null,
        [Description("Single-read (direct) connections, Velvet projectFromSingleRead (default true = Velvet).")] bool singleReadConnections = true,
        [Description("Velvet -scaffolding (default true): gap jumps with N.")] bool scaffolding = true,
        [Description("Library 1 is a mate-pair (shadow) library, Velvet -shortMatePaired yes (default false).")] bool matePair = false,
        [Description("Library 1 reads are same-strand (circularisation): the first read of each pair is reverse-complemented (Velvet manual 4.1.2; default false = FR).")] bool sameStrand = false,
        [Description("Optional second library (Velvet -shortPaired2): read pairs {read1, read2}.")] ReadPairDto[]? pairs2 = null,
        [Description("Second library fragment length > 0 (Velvet -ins_length2); omitted = estimated.")] double? insertLength2 = null,
        [Description("Second library fragment length standard deviation > 0 (Velvet -ins_length2_sd); omitted = insert/10 or the estimated deviation.")] double? insertStdDev2 = null,
        [Description("Second library is a mate-pair (shadow) library, Velvet -shortMatePaired2 yes (default false).")] bool matePair2 = false,
        [Description("Second library reads are same-strand (circularisation), see sameStrand (default false).")] bool sameStrand2 = false,
        [Description("Velvet's graph cleaning (tip clipping, correctGraph = Tour Bus, clipTipsHard). Default true: velvetg always does this; false = the raw unitig graph.")] bool cleanGraph = true,
        [Description("Velvet -cov_cutoff: nodes with total k-mer coverage / length below it are removed before Pebble. Omitted = option not given (no removal, except that -exp_cov auto implies -cov_cutoff auto); 0 = no removal.")] double? coverageCutoff = null,
        [Description("Velvet runs correctGraphLocally (local tip clipping and Tour Bus that handicap nodes of the marked area) before every Pebble step (default true = Velvet; false = the earlier behaviour).")] bool localCorrection = true,
        [Description("Velvet '-cov_cutoff auto' (cut-off = estimated coverage / 2) when coverageCutoff is omitted. Omitted = as velvetg: on exactly when expectedCoverage is omitted (-exp_cov auto); false = never derive a cut-off.")] bool? autoCoverageCutoff = null,
        [Description("Velvet -coverage_mask (graphStats.c exportLongNodeSequence): on the node graph, regions of a contig covered by fewer than this many read positions (short-read markers of the node and its twin, long-read markers) are returned in lower case. Default 1 as velvetg; 0 = off (all upper case).")] int coverageMask = 1,
        [Description("Use the hash length velveth really uses (run.c): k above 31 is reduced to 31 and an even k is decremented, so the node graph exists for every k. Default true since R21a (velveth always does this); false = k as given (an even k is then an error).")] bool velvethHashLength = true,
        [Description("Reads declared velveth -long (Velvet node graph only, odd k): unpaired long reads tracked as passage markers (no coverage, no read starts); readCoherentGraph (Rock Band) bridges unique nodes with them and Pebble projects their single-read connections. Numbered after the pair reads and extraReads.")] string[]? longReads = null,
        [Description("Velvet -long_mult_cutoff (default 2): number of long reads that must connect two unique nodes.")] int longMultCutoff = 2,
        [Description("Velvet -long_cov_cutoff (negative = off, default): nodes with long-read coverage per k-mer (integer quotient) below it are removed.")] double longCoverageCutoff = -1,
        [Description("Reference sequences (velveth -reference; Velvet node graph only, odd k): the reads that map onto a reference once are annotated against it (splayTable.c), the reference stretches up to the last read-annotated position stay in the graph with passage markers whatever their read coverage, the cut-offs spare nodes that carry a reference marker, Tour Bus does not merge two parallel reference paths, removeLowArcs / removeLowCoverageReferenceNodes (run2.c) act when the cut-off is given. Non-ACGT characters are N runs that hide the k-mers around them from the reads.")] string[]? references = null,
        [Description("Paired long reads {read1, read2} (velveth -longPaired; node graph only), numbered after longReads: Pebble projects the mates of their markers (projectFromLongRead) with the insert length longInsertLength; the library adds one Pebble round.")] ReadPairDto[]? longPairs = null,
        [Description("Velvet -ins_length_long (> 0); omitted = estimated from the long pairs that lie on one node.")] double? longInsertLength = null,
        [Description("Velvet -ins_length_long_sd (> 0); omitted = insert/10 or the estimated deviation.")] double? longInsertStdDev = null,
        [Description("Velvet -max_coverage (>= 0; omitted = off): nodes whose coverage per k-mer (integer quotient) is above it are removed after the low-coverage removals (removeHighCoverageNodes).")] double? maxCoverage = null,
        [Description("Velvet -conserveLong yes (default false): the pre-graph tips are not clipped and clipTipsHard keeps every node that carries a passage marker (long read or reference).")] bool conserveLong = false,
        [Description("Multi-k driver `velveth DIR m,M,s` (run.c): with kMax set, k is the first hash length m and every k = m, m + step, ... below kMax (exclusive, at most 32) is assembled on its own as velvetg does on DIR_k; an even m is decremented, m above 31 is reduced to 31; node graph only. Contigs / counts of the result are those of the last hash length, the HashLengths list holds every one. Omitted = the single k (default).")] int? kMax = null,
        [Description("Step s of the multi-k driver (needs kMax): default 2, a non-positive step is replaced by 2 and an odd one incremented (run.c).")] int? kStep = null,
        [Description("velvetg -exportFiltered yes and -unused_reads yes (F1192; node graph only, not with kMax): the result carries a report with the sequences of the nodes the low- / high-coverage cut-offs removed (lowCoverageContigs.fa, highCoverageContigs.fa; nodes longer than the minimum contig k-mer length, gaps as N, node orientation) and the read usage (usedReadCount of the 'using u/n reads' line, the 1-based ids of UnusedReads.fa). Default false.")] bool runReport = false,
        [Description("Reproduce the packaged velvetg 1.2.10 binary (F1190): its cleanUpRedundancy indexes slowToFastMapping[finish - 1] without the `finish != 0` guard of the published sources and reads the malloc header at index -1 for a slow node that is empty at the front (reads starting with an A^k stretch). Default true (the real binary); false = the published guarded text.")] bool emulatePackagedVelvetgUnguardedRead = true,
        [Description("velveth -strand_specific (F1250; node graph only): no k-mer is canonicalised, the second read of every pair is hashed as its reverse complement (splayTable.c double_strand = false), the reference k-mer table and velvetg's node k-mer table keep the strand as written. Default false.")] bool strandSpecific = false,
        [Description("velveth -sam input (F1251; node graph only, needs references and referenceNames): the lines of a SAM file, read as readSAMFile does (names with /1 /2 from the flags, reverse-complemented 0x10 records, pairing by name, CIGAR-walked M lines). The SAM reads become the first reads and library 1 (its pairs when samPaired; insertLength / insertStdDev apply); pairs must then be empty.")] string[]? samLines = null,
        [Description("velveth -bam input (F1251): the BAM file as base64, read as readBAMFile does; see samLines (not both).")] string? bamBase64 = null,
        [Description("FASTA header lines of the -reference file (with or without the leading '>'): the names (or name:start-finish) the SAM / BAM reference names are matched against; the M lines carry the 1-based position of the header (same order as references).")] string[]? referenceNames = null,
        [Description("The SAM / BAM file is declared -shortPaired (default false = -short): consecutive records with /1 /2 flags and one name form a pair.")] bool samPaired = false,
        [Description("velvetg output files (F1252; node graph only, cleaned graph for Graph2; needs runReport): the report also carries the texts of stats.txt, LastGraph, Graph2, velvet_asm.afg (-amos_file yes) and, with references and referenceNames, contig-alignments.psa (-alignments yes), byte for byte as velvetg writes them. Default false.")] bool exportFiles = false,
        [Description("Reproduce the packaged velveth 1.2.10 (F1251): its addMapping writes snprintf(buffer, ..., \"%sM...\", buffer, ...) onto its own source and glibc keeps only the LAST M line of a read; default false = the published text, which accumulates the M lines of all CIGAR operations / merged records.")] bool emulatePackagedMappingOverlap = false,
        [Description("velveth read files (F1483; node graph only; replaces pairs / extraReads / SAM / BAM): the files of the command line in order, each {contentBase64, format (fasta | fastq | raw | raw.gz | auto = -fmtAuto: plain, gzip or bzip2 FastA / FastQ; fasta / fastq cover .gz as well, gzip content is detected), category (0 = -short, 1 = -shortPaired, 2 = -short2, 3 = -shortPaired2, 4 = -long, 5 = -longPaired, 6 = -reference; F1651), mateBase64 (the right file of -separate; omitted = -interleaved)}. format 'cny' = a CnyUnifiedSeq file of velveth -create_binary as the whole read set (-reuse_binary; give it alone). Read as readFastXFile / readFastXPair / readRawFile / readRawGZFile do (kseq parser, velvetifySequence: upper case, N for anything but ACGT). With categories 0 and 1 only, the reads become the first reads and category 1 forms library 1 (insertLength / insertStdDev apply). With any other category the files are the whole read set in command-line order (F1652; pairs, extraReads, longReads, longPairs, references, pairs2 must be empty): short reads (category 1 = library 1, 3 = library 2), long reads (5 = the -longPaired library, longInsertLength / longInsertStdDev), leading -reference files as references; a -reference file behind another read stops velveth (it hashes only the sequences before it, exit 0): the sequences from there on are not hashed but velvetg still threads them through the graph, as the real programs do (F1990; 110 + 110 real rows equal). A -short2 read or the lone last read of an odd -shortPaired2 run belongs to library 2 without a mate (F1993).")] VelvetReadFileDto[]? readFiles = null,
        [Description("Reproduce the fixed buffers of the packaged velveth 1.2.10 (F1482; SAM / BAM input): readSAMFile's fgets(line, 5000) splits a record line of 4999 or more characters and the real velveth dies with SIGSEGV; readBAMFile's previous_seq[5000] / cigar[5000] make it abort for a read or CIGAR text of 5000 or more. true throws InvalidOperationException there; default false = no limit.")] bool emulatePackagedFixedBuffers = false,
        [Description("Reproduce the bzip2 fork flush of the packaged velveth 1.2.10 (F1650; readFiles with a bzip2 format auto file): velveth opens the bzip2 file through a forked child that flushes its copy of the stdio buffer of the Sequences file once more, so the last (written bytes mod 4096) bytes appear twice; velvetg then reads the longer / duplicated reads, or stops with \"Irregular sequence file\" (InvalidOperationException) when the copy starts inside a header line. Default false = every read once.")] bool emulatePackagedBzip2ForkFlush = false,
        [Description("velveth -create_binary (needs readFiles): the result also carries the binary CnyUnifiedSeq file (base64, time stamp 0) and its .names text that velveth writes instead of Sequences (N is stored as A). Default false.")] bool createBinary = false)
    {
        if (pairs is null)
            throw new ArgumentException("Pairs cannot be null", nameof(pairs));
        if ((samLines is not null || bamBase64 is not null) && pairs.Length > 0)
            throw new ArgumentException("SAM / BAM input is library 1 itself (pairs must be empty) and is modelled on Velvet's node graph only", nameof(samLines));
        if (samLines is not null && bamBase64 is not null)
            throw new ArgumentException("Give either samLines or bamBase64", nameof(bamBase64));
        if (readFiles is not null && (samLines is not null || bamBase64 is not null || pairs.Length > 0))
            throw new ArgumentException("readFiles are the reads and library 1 themselves (pairs, SAM and BAM input must be empty) and are modelled on Velvet's node graph only", nameof(readFiles));
        if (emulatePackagedFixedBuffers && samLines is null && bamBase64 is null)
            throw new ArgumentException("emulatePackagedFixedBuffers applies to SAM / BAM input", nameof(emulatePackagedFixedBuffers));
        if (createBinary && readFiles is null)
            throw new ArgumentException("createBinary needs readFiles", nameof(createBinary));
        if (kStep is not null && kMax is null)
            throw new ArgumentException("kStep needs kMax (the multi-k driver velveth m,M,s)", nameof(kStep));
        if (runReport && kMax is not null)
            throw new ArgumentException("runReport is not combined with the multi-k driver", nameof(runReport));
        var reads = new List<string>();
        var idx = new List<(int, int)>();
        List<IReadOnlyList<(int ReferenceId, long Position)>?>? mappings = null;
        if (samLines is not null || bamBase64 is not null)
        {
            var headers = (referenceNames ?? []).Select(h => h.TrimStart('>')).ToList();
            using var bamStream = bamBase64 is null ? null : new MemoryStream(Convert.FromBase64String(bamBase64));
            var parsed = bamStream is null
                ? global::Seqeron.Genomics.Alignment.VelvetAlignmentReader.ReadSam(samLines!, headers, samPaired, strandSpecific, emulatePackagedMappingOverlap, emulatePackagedFixedBuffers)
                : global::Seqeron.Genomics.Alignment.VelvetAlignmentReader.ReadBam(bamStream, headers, samPaired, strandSpecific, emulatePackagedMappingOverlap, emulatePackagedFixedBuffers);
            reads.AddRange(parsed.Sequences);
            idx.AddRange(parsed.Pairs);
            mappings = parsed.Mappings.Select(m => (IReadOnlyList<(int ReferenceId, long Position)>?)m).ToList();
        }

        List<(int, int)>? fileLibrary2 = null, fileLongPairs = null;
        List<int>? fileUnpaired2 = null;
        IReadOnlyList<global::Seqeron.Genomics.Alignment.VelvetReadKind>? readOrder = null;
        VelvetBinaryFilesDto? binary = null;
        if (readFiles is not null)
        {
            var files = new List<global::Seqeron.Genomics.Alignment.VelvetReadFile>();
            var stored = readFiles.Where(f => string.Equals(f.Format, "cny", StringComparison.OrdinalIgnoreCase)).ToList();
            if (stored.Count > 0 && (readFiles.Length != 1 || createBinary))
                throw new ArgumentException("A 'cny' file (CnyUnifiedSeq, velveth -reuse_binary) is the whole read set: give it alone and without createBinary", nameof(readFiles));
            files.AddRange(readFiles.Except(stored).Select(ToVelvetReadFile));

            var set = global::Seqeron.Genomics.Alignment.VelvetReadFiles.Read(files, emulatePackagedBzip2ForkFlush);
            if (createBinary)
            {
                var written = global::Seqeron.Genomics.Alignment.VelvetBinarySequences.Write(set, strandSpecific: strandSpecific, emulatePackagedBzip2ForkFlush: emulatePackagedBzip2ForkFlush);
                binary = new VelvetBinaryFilesDto(Convert.ToBase64String(written.Data), written.Names);
                // velvetg reads the binary file, which the fork flush does not touch
                set = global::Seqeron.Genomics.Alignment.VelvetReadFiles.Read(files);
            }

            if (stored.Count > 0)
            {
                var reuse = global::Seqeron.Genomics.Alignment.VelvetBinarySequences.Read(Convert.FromBase64String(stored[0].ContentBase64));
                set = new global::Seqeron.Genomics.Alignment.VelvetReadSet(reuse.Sequences.Select((_, i) => "r" + i).ToList(), reuse.Sequences, reuse.Categories, reuse.Pairs);
            }

            if (set.ForkFlushInsertions.Count > 0)
            {
                var (rs, rc, rp) = global::Seqeron.Genomics.Alignment.VelvetReadFiles.ReadSequencesFileText(set.SequencesFileText(), refuseIrregular: true);
                set = new global::Seqeron.Genomics.Alignment.VelvetReadSet(rs.Select((_, i) => "r" + i).ToList(), rs, rc, rp);
            }

            if (set.Categories.All(c => c is 0 or 1))
            {
                reads.AddRange(set.Sequences);
                idx.AddRange(set.Pairs);
            }
            else
            {
                if (pairs.Length > 0 || extraReads is not null || longReads is not null || longPairs is not null || references is not null || pairs2 is not null)
                    throw new ArgumentException("readFiles with the categories 2-6 are the whole read set: pairs, extraReads, longReads, longPairs, references and pairs2 must be empty", nameof(readFiles));
                if (kMax is not null)
                    throw new ArgumentException("readFiles with the categories 2-6 are not combined with the multi-k driver", nameof(readFiles));
                var shortIdx = new List<int>();
                var longIdx = new List<int>();
                var order = new List<global::Seqeron.Genomics.Alignment.VelvetReadKind>();
                var refList = new List<string>();
                bool leading = true;
                for (int i = 0; i < set.Sequences.Count; i++)
                {
                    int cat = set.Categories[i];
                    if (cat == 6 && leading)
                    {
                        refList.Add(set.Sequences[i]);
                        order.Add(global::Seqeron.Genomics.Alignment.VelvetReadKind.Reference);
                        continue;
                    }

                    leading = false;
                    if (cat == 6)
                    {
                        order.Add(global::Seqeron.Genomics.Alignment.VelvetReadKind.LateReference);
                    }
                    else if (cat >= 4)
                    {
                        longIdx.Add(i);
                        order.Add(global::Seqeron.Genomics.Alignment.VelvetReadKind.Long);
                    }
                    else
                    {
                        shortIdx.Add(i);
                        order.Add(global::Seqeron.Genomics.Alignment.VelvetReadKind.Short);
                    }
                }

                var shortPos = shortIdx.Select((g, p) => (g, p)).ToDictionary(x => x.g, x => x.p);
                var longPos = longIdx.Select((g, p) => (g, p)).ToDictionary(x => x.g, x => x.p);
                reads.AddRange(shortIdx.Select(i => set.Sequences[i]));
                idx.AddRange(set.Pairs.Where(p => set.Categories[p.Read1] == 1).Select(p => (shortPos[p.Read1], shortPos[p.Read2])));
                var library2 = set.Pairs.Where(p => set.Categories[p.Read1] == 3).Select(p => (shortPos[p.Read1], shortPos[p.Read2])).ToList();
                // F1993: a -short2 read (category 2) or the lone last read of an odd -shortPaired2 run belongs to library 2 through its category, without a mate
                var pairedReads = set.Pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToHashSet();
                fileUnpaired2 = shortIdx.Where(i => set.Categories[i] is 2 or 3 && !pairedReads.Contains(i)).Select(i => shortPos[i]).ToList();
                if (library2.Count > 0 || fileUnpaired2.Count > 0)
                    pairs2 = [];
                fileLibrary2 = library2;
                longReads = longIdx.Select(i => set.Sequences[i]).ToArray();
                fileLongPairs = set.Pairs.Where(p => set.Categories[p.Read1] == 5).Select(p => (longPos[p.Read1], longPos[p.Read2])).ToList();
                if (refList.Count > 0)
                {
                    references = refList.ToArray();
                    referenceNames ??= refList.Select((_, i) => set.Names.Count > i ? set.Names[i] : "ref" + i).ToArray();
                }

                readOrder = order;
            }
        }

        foreach (var p in pairs)
        {
            reads.Add(p.Read1);
            reads.Add(p.Read2);
            idx.Add((reads.Count - 2, reads.Count - 1));
        }

        var libraries = new List<global::Seqeron.Genomics.Alignment.PebbleLibrary>
        {
            new(idx, insertLength, insertStdDev, matePair, Orientation(sameStrand))
        };
        if (pairs2 is not null)
        {
            var idx2 = new List<(int, int)>(fileLibrary2 ?? []);
            foreach (var p in pairs2)
            {
                reads.Add(p.Read1);
                reads.Add(p.Read2);
                idx2.Add((reads.Count - 2, reads.Count - 1));
            }

            libraries.Add(new(idx2, insertLength2, insertStdDev2, matePair2, Orientation(sameStrand2), fileUnpaired2));
        }

        if (extraReads is not null)
            reads.AddRange(extraReads);
        if (mappings is not null)
            while (mappings.Count < reads.Count)
                mappings.Add(null);
        global::Seqeron.Genomics.Alignment.PebbleLongReadLibrary? longLibrary = null;
        if (longPairs is not null)
        {
            var allLong = new List<string>(longReads ?? []);
            var longIdx = new List<(int, int)>();
            foreach (var p in longPairs)
            {
                allLong.Add(p.Read1);
                allLong.Add(p.Read2);
                longIdx.Add((allLong.Count - 2, allLong.Count - 1));
            }

            longReads = allLong.ToArray();
            longLibrary = new(longIdx, longInsertLength, longInsertStdDev);
        }

        if (fileLongPairs is { Count: > 0 })
            longLibrary = new(fileLongPairs, longInsertLength, longInsertStdDev);
        if (kMax is not null)
        {
            var perK = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLibrariesAtHashLengths(
                reads, libraries, k, kMax, kStep, expectedCoverage, minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding, cleanGraph, coverageCutoff,
                localCorrection, autoCoverageCutoff, coverageMask, longReads, longMultCutoff, longCoverageCutoff, references, longLibrary, maxCoverage, conserveLong, emulatePackagedVelvetgUnguardedRead, strandSpecific, mappings);
            var entries = perK.Select(x =>
            {
                var st = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateStats(x.Contigs, 0);
                return new RepeatResolutionHashLength(x.K, x.Contigs.ToArray(), x.Contigs.Count, st.LongestContig, st.TotalLength);
            }).ToArray();
            var last = entries[^1];
            return new RepeatResolutionResult(last.Contigs, last.ContigCount, last.LongestContig, last.TotalLength, entries) { BinarySequences = binary };
        }

        if (exportFiles && !runReport)
            throw new ArgumentException("exportFiles needs runReport", nameof(exportFiles));
        var runReportObject = runReport ? new global::Seqeron.Genomics.Alignment.VelvetRunReport { ExportFiles = exportFiles, ReferenceHeaders = referenceNames?.ToList() } : null;
        var contigs = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLibraries(
            reads, libraries, k, expectedCoverage, minPairCount, pairedExpFraction, minContigLength, singleReadConnections, scaffolding, cleanGraph, coverageCutoff, localCorrection,
            autoCoverageCutoff, coverageMask, velvethHashLength, longReads, longMultCutoff, longCoverageCutoff, references, longLibrary, maxCoverage, conserveLong, runReportObject, emulatePackagedVelvetgUnguardedRead, strandSpecific, mappings, readOrder);
        var stats = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateStats(contigs, 0);
        var reportDto = runReportObject is null ? null : new VelvetRunReportDto(runReportObject.ReadCount, runReportObject.UsedReadCount, runReportObject.UnusedReadIds.ToArray(),
            runReportObject.LowCoverageContigs.ToArray(), runReportObject.HighCoverageContigs.ToArray(),
            runReportObject.StatsText, runReportObject.LastGraphText, runReportObject.Graph2Text, runReportObject.AmosText, runReportObject.AlignmentsText);
        return new RepeatResolutionResult(contigs.ToArray(), contigs.Count, stats.LongestContig, stats.TotalLength, null, reportDto) { BinarySequences = binary };
    }

    private static global::Seqeron.Genomics.Alignment.ReadPairOrientation Orientation(bool sameStrand) =>
        sameStrand ? global::Seqeron.Genomics.Alignment.ReadPairOrientation.SameStrand : global::Seqeron.Genomics.Alignment.ReadPairOrientation.ForwardReverse;

    [McpServerTool(Name = "resolve_repeats_with_long_reads", Title = "Assembly — Long-Read Repeat Resolution (Velvet Rock Band)", ReadOnly = true)]
    [Description("Velvet Rock Band repeat resolution (Zerbino and Birney 2008; Velvet 1.2.10 readCoherentGraph.c readCoherentGraph / trimLongReadTips / uniqueNodesConnect / bypass / updateMembers / admitGroupies, run2.c): nodes = unitigs of the double-stranded k-mer graph of shortReads + longReads; unique nodes by isUniqueSolexa (length > 50 k-mers, coverage vs expectedCoverage = Velvet -exp_cov); every long read is tracked along the nodes (passage markers with start/finish offsets and reverse-complement twins); the non-unique head/tail of each read path is trimmed; from each unique node (and its twin) the first unique node reached by the reads leaving it is the destination when >= longMultCutoff reads (Velvet -long_mult_cutoff, default 2) support it, it is the only such node and the reverse direction is reciprocal; the path of the first supporting read is absorbed (repeat nodes contribute the read's bases, the destination its sequence), joining the unique nodes through the repeat. longCoverageCutoff = Velvet -long_cov_cutoff (removeLowLongCoverageNodesAndDenounceDubiousReads: nodes whose integer long coverage / length is below it are removed, graph re-concatenated, twice); cleanGraph / coverageCutoff = the pre-Rock-Band cleaning of run2.c (tip clipping, Tour Bus correctGraph, clipTipsHard, -cov_cutoff). This runs on Velvet's node graph with its own node, arc and passage-marker objects (readCoherentGraph.c on the explicit graph, long reads not counted into the coverage, Velvet's roadmap marker order, then the single Pebble round of run2.c); Every option not given takes velvetg 1.2.10's value (since R24a: graph cleaning on, -cov_cutoff auto only for -exp_cov auto, coverage_mask 1 so uncovered positions are lower case, the packaged binary's cleanUpRedundancy read); with these defaults it equals the real velvetg on the default-option -short/-long corpus (tools/review/oracles/B10/velvet_default_real_oracle.py). Not modelled: the consensus of the aligned long reads (a TODO in the source); references, -longPaired, -max_coverage and -conserveLong are on resolve_repeats_with_read_pairs.")]
    public static RepeatResolutionResult ResolveRepeatsWithLongReads(
        [Description("Long reads that are tracked along the graph (Velvet velveth -long).")] string[] longReads,
        [Description("k-mer size (>= 2, odd recommended).")] int k,
        [Description("Expected k-mer coverage of unique regions > 0 (Velvet -exp_cov); omitted = -exp_cov auto (estimated_cov).")] double? expectedCoverage = null,
        [Description("Optional short reads that contribute to the graph and its coverage (velveth -short).")] string[]? shortReads = null,
        [Description("Velvet -long_mult_cutoff (default 2): minimum number of long reads required to merge two nodes.")] int longMultCutoff = 2,
        [Description("Contigs shorter than this are dropped (default 0).")] int minContigLength = 0,
        [Description("Velvet -long_cov_cutoff: nodes with long-read coverage / length below it are removed before Rock Band (negative = off, default).")] double longCoverageCutoff = -1,
        [Description("Velvet -cov_cutoff: omitted = option not given (-exp_cov auto then implies auto); 0 = no removal.")] double? coverageCutoff = null,
        [Description("Velvet's graph cleaning (tip clipping, Tour Bus, clipTipsHard). Default true as velvetg; false = the raw graph.")] bool cleanGraph = true,
        [Description("Velvet -cov_cutoff auto (cut-off = estimated coverage / 2) when coverageCutoff is omitted. Omitted = on exactly when expectedCoverage is omitted (-exp_cov auto); false = never.")] bool? autoCoverageCutoff = null,
        [Description("Velvet -coverage_mask (default 1 as velvetg; 0 = off): regions of a contig covered by fewer read positions are returned in lower case; long-read markers count.")] int coverageMask = 1,
        [Description("Use the hash length velveth really uses (run.c: k above 31 -> 31, even k -> k-1); default true since R21a (velveth always does this); false = k as given (an even k then throws).")] bool velvethHashLength = true,
        [Description("Reproduce the packaged velvetg 1.2.10 binary's cleanUpRedundancy read (F1190). Default true (the real binary); false = the published guarded text.")] bool emulatePackagedVelvetgUnguardedRead = true,
        [Description("Velvet -min_pair_count (default 5): threshold for the single-read connections of the Pebble round that follows Rock Band.")] int minPairCount = 5)
    {
        if (longReads is null)
            throw new ArgumentException("Long reads cannot be null", nameof(longReads));
        var contigs = global::Seqeron.Genomics.Alignment.SequenceAssembler.ResolveRepeatsWithLongReads(
            shortReads ?? Array.Empty<string>(), longReads, k, expectedCoverage, longMultCutoff, minContigLength, longCoverageCutoff, coverageCutoff, cleanGraph,
            autoCoverageCutoff, coverageMask, velvethHashLength, emulatePackagedVelvetgUnguardedRead, minPairCount);
        var stats = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateStats(contigs, 0);
        return new RepeatResolutionResult(contigs.ToArray(), contigs.Count, stats.LongestContig, stats.TotalLength);
    }

    [McpServerTool(Name = "calculate_coverage", Title = "Assembly — Per-Base Coverage Depth", ReadOnly = true)]
    [Description("Aligns each read to the reference and returns per-base coverage depth (samtools depth semantics) as an integer array of length reference.Length (one primary alignment per read, both strands by default as Bowtie 2/BWA; includeReverseComplement=false = forward only). placementMode 'end-to-end' (default) or 'local': Bowtie 2 gapped placement with the Bowtie 2 heuristic search (exact / 1-mismatch hits, -L/-i seeds, -D/-R extension, deterministic RandomSource; equal to real bowtie2 2.5.2 on every compared axis; since R21b the default, 'exhaustive' / 'exhaustive-local' select the exhaustive DP within pigeonhole seed windows that was the default before and aligns reads real bowtie2 leaves unaligned): read gaps = deletions and reference gaps = insertions with affine cost open + n·extend (--rdg 5,3 / --rfg 5,3), quality-aware mismatch (--mp 6,2), --np 1, N ceiling 0.15·L, no gap within gapBarrier (--gbar 4) positions of a read end, valid iff score ≥ scoreMin (--score-min, default L,-0.6,-0.6 end-to-end, G,20,8 local); local mode soft-clips (--ma 2). placementMode 'ungapped' (explicit opt-out): end-to-end without gaps at the minimum-Hamming position (placed when ≥ minOverlap bases match). Only aligned (M) columns count towards depth; deletion columns only with includeDeletions (samtools depth -J). Optional: skip reads whose best score is reached at more than one locus; minMapq = samtools depth -Q on the Bowtie 2 BowtieMapq2 mapping quality (best/second-best scores; constant Q40 when no qualities); qualities + minBaseQuality = samtools depth -q (bases with Phred quality < q are not counted).")]
    public static CoverageResult CalculateCoverage(
        [Description("Reference sequence.")] string reference,
        [Description("Reads to map onto reference.")] string[] reads,
        [Description("Minimum matching bases required to map a read (≥ 1). With a gapped placementMode 1 imposes nothing beyond the score floor.")] int minOverlap = 20,
        [Description("Also align each read's reverse complement (both strands, as Bowtie 2/BWA do by default). Default true; false = forward strand only (Bowtie 2 --norc).")] bool includeReverseComplement = true,
        [Description("Skip multi-mapped reads whose best score is reached at more than one locus (Bowtie 2 MAPQ ≤ 1; samtools depth -Q 2). Default false (counted once: at the leftmost locus in the exhaustive model, at a locus drawn like Bowtie 2 in the default model).")] bool excludeMultiMapped = false,
        [Description("Minimum Bowtie 2 mapping quality (BowtieMapq2, unique.h) of a counted read = samtools depth -Q (MAPQ >= INT). Default 0 = no filter; 2 also drops equal-best multi-mappers (and low-score unique reads with MAPQ 0/1).")] int minMapq = 0,
        [Description("Optional per-read FASTQ quality strings (same count and lengths as reads), decoded by the Core QualitySequence; they set the Bowtie 2 mismatch penalty for minMapq and feed minBaseQuality.")] string[]? qualities = null,
        [Description("Minimum Phred base quality of a counted base = samtools depth -q (bases with quality < q are skipped). Default 0 = no filter; requires qualities.")] int minBaseQuality = 0,
        [Description("ASCII offset of qualities: 33 (Sanger/Illumina 1.8+, default) or 64; any value in [33, 126].")] int phredOffset = 33,
        [Description("Placement model: 'end-to-end' (default; Bowtie 2 --end-to-end with gaps, --rdg 5,3 --rfg 5,3, heuristic search), 'ungapped' (end-to-end without gaps, minimum-Hamming position), 'local' (Bowtie 2 --local, soft clipping), or the explicit exhaustive models 'exhaustive' / 'exhaustive-local' (best alignment inside the pigeonhole windows, the default before R21b).")] string placementMode = "end-to-end",
        [Description("Gapped modes: --rdg constant, read gap (deletion) open penalty (default 5; a gap of n columns costs open + n·extend).")] int readGapOpen = 5,
        [Description("Gapped modes: --rdg linear term per deleted reference base (default 3).")] int readGapExtend = 3,
        [Description("Gapped modes: --rfg constant, reference gap (insertion) open penalty (default 5).")] int refGapOpen = 5,
        [Description("Gapped modes: --rfg linear term per inserted read base (default 3).")] int refGapExtend = 3,
        [Description("Gapped modes: --mp maximum mismatch penalty (Phred ≥ 40, default 6).")] int maxMismatchPenalty = 6,
        [Description("Gapped modes: --mp minimum mismatch penalty (Phred 0, default 2).")] int minMismatchPenalty = 2,
        [Description("Gapped modes: --np penalty of a column with an N in the read or the reference (default 1).")] int nPenalty = 1,
        [Description("Gapped modes: --gbar, no gap within this many read positions of either read end (default 4, ≥ 1).")] int gapBarrier = 4,
        [Description("Gapped modes: --ma match bonus (local only; default 2; end-to-end always 0 as in Bowtie 2). Omit for the mode default.")] int? matchBonus = null,
        [Description("Gapped modes: --score-min function 'T,constant,coefficient' with T = C/L/S/G (constant, linear, sqrt, ln), e.g. 'L,-0.6,-0.6' (end-to-end default) or 'G,20,8' (local default); omit for the mode default.")] string? scoreMin = null,
        [Description("Gapped modes: count the reference columns of deletions (samtools depth -J). Default false.")] bool includeDeletions = false,
        [Description("Gapped modes: --n-ceil fraction, a read is dropped when its N count exceeds this fraction of its length (default 0.15 = Bowtie 2 --n-ceil L,0,0.15; >= 0). Omit for the default.")] double? nCeilFraction = null)
    {
        var placement = BuildPlacement(placementMode, readGapOpen, readGapExtend, refGapOpen, refGapExtend, maxMismatchPenalty,
            minMismatchPenalty, nPenalty, gapBarrier, matchBonus, scoreMin, includeDeletions, nCeilFraction);
        var arr = global::Seqeron.Genomics.Alignment.SequenceAssembler.CalculateCoverage(
            reference ?? string.Empty, reads ?? Array.Empty<string>(), minOverlap,
            includeReverseComplement, excludeMultiMapped, minMapq, qualities, minBaseQuality, phredOffset, placement);
        return new CoverageResult(arr);
    }

    private static global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions? BuildPlacement(
        string? placementMode, int readGapOpen, int readGapExtend, int refGapOpen, int refGapExtend, int maxMismatchPenalty,
        int minMismatchPenalty, int nPenalty, int gapBarrier, int? matchBonus, string? scoreMin, bool includeDeletions,
        double? nCeilFraction = null, string? nCeil = null, bool ignoreQuals = false)
    {
        string mode = (placementMode ?? "end-to-end").Trim().ToLowerInvariant();
        if (mode == "ungapped") return global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.Ungapped;
        bool exhaustive = mode is "exhaustive" or "exhaustive-local";
        if (mode is not ("end-to-end" or "local" or "exhaustive" or "exhaustive-local"))
            throw new ArgumentException("placementMode must be 'ungapped', 'end-to-end', 'local', 'exhaustive' or 'exhaustive-local'.", nameof(placementMode));
        return new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions
        {
            ExhaustiveSearch = exhaustive,
            Mode = mode is "local" or "exhaustive-local"
                ? global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local
                : global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.EndToEnd,
            ReadGapOpen = readGapOpen,
            ReadGapExtend = readGapExtend,
            RefGapOpen = refGapOpen,
            RefGapExtend = refGapExtend,
            MaxMismatchPenalty = maxMismatchPenalty,
            MinMismatchPenalty = minMismatchPenalty,
            NPenalty = nPenalty,
            GapBarrier = gapBarrier,
            MatchBonus = matchBonus,
            ScoreMin = scoreMin is null ? null : global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction.Parse(scoreMin),
            IncludeDeletions = includeDeletions,
            NCeilFraction = nCeilFraction ?? new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions().NCeilFraction,
            NCeil = nCeil is null ? null : global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction.ParseNCeil(nCeil),
            IgnoreQualities = ignoreQuals,
        };
    }

    [McpServerTool(Name = "compute_consensus", Title = "Assembly — Column-Majority Consensus", ReadOnly = true)]
    [Description("Builds a consensus from pre-aligned reads of equal length with Biopython SummaryInfo.dumb_consensus semantics: per column the gaps '-' and '.' are skipped (every other character, N included, is a residue); the most frequent residue is emitted if it is unique and its fraction of the non-gap residues is >= threshold, otherwise the ambiguous symbol (ties, sub-threshold and all-gap columns). Case-insensitive by default (upper-case output).")]
    public static ConsensusResult ComputeConsensus(
        [Description("Pre-aligned reads of identical length.")] string[] alignedReads,
        [Description("Required fraction of the column's non-gap residues (default 0.7 = Biopython dumb_consensus default; 0.5 = simple majority).")] double threshold = 0.7,
        [Description("Single-character symbol for columns without consensus (default 'N'; Biopython default 'X').")] string ambiguous = "N",
        [Description("Biopython require_multiple: a column with a single non-gap residue gives the ambiguous symbol (default false).")] bool requireMultiple = false,
        [Description("Upper-case residues before counting (default true); false compares characters exactly as Biopython does.")] bool ignoreCase = true)
    {
        if (ambiguous is null || ambiguous.Length != 1)
            throw new ArgumentException("Ambiguous must be exactly one character", nameof(ambiguous));
        if (alignedReads != null && alignedReads.Length > 1)
        {
            int len = alignedReads[0]?.Length ?? 0;
            for (int i = 1; i < alignedReads.Length; i++)
            {
                if ((alignedReads[i]?.Length ?? 0) != len)
                    throw new ArgumentException(
                        $"All aligned reads must have the same length; alignedReads[{i}] differs.",
                        nameof(alignedReads));
            }
        }

        var s = global::Seqeron.Genomics.Alignment.SequenceAssembler.ComputeConsensus(
            alignedReads ?? Array.Empty<string>(), threshold, ambiguous[0], requireMultiple, ignoreCase);
        return new ConsensusResult(s);
    }

    [McpServerTool(Name = "quality_trim_reads", Title = "Reads — Quality Trim (BWA/cutadapt running sum)", ReadOnly = true)]
    [Description("Trims low-quality read ends with the BWA/cutadapt running-sum algorithm (cutadapt quality_trim_index): subtract the cutoff from each Phred score and cut each end at the minimum partial sum, so a few good bases among bad ones are tolerated. Defaults are cutadapt's: no quality cutoff (minQuality 0 = off) and no minimum length (minLength 0); set minQuality to trim - then only the 3' end is trimmed with it (a single cutadapt -q C = -q 0,C; BWA aln -q C); the 5' end is trimmed only when cutoffFront is given (cutadapt -q 5',3'; pass cutoffFront = minQuality for -q C,C). Reads shorter than minLength after trimming are dropped (cutadapt -m). bwaMinLength = 35 reproduces BWA's BWA_MIN_RDLEN floor (the first 35 bases are never examined, so a read keeps at least min(35, length) bases at its 3' end); default 0 = cutadapt's unrestricted scan. nextSeqCutoff = cutadapt --nextseq-trim (NextSeq two-colour: G bases count as quality cutoff-1, applied before the quality trim); polyA = cutadapt --poly-a (poly-A tail, applied after); polyTHead = the poly-T head variant (cutadapt applies it to read 2 of a pair). The trimmed qualities are returned alongside the sequences (same cut). phredOffset omitted = auto-detected with the Seqeron IO canonical QualityScoreAnalyzer.DetectEncoding over all reads (Cock et al. 2010: a character below ASCII 64 proves Phred+33; ambiguous data default to Phred+33; cutadapt itself has no detection and requires --quality-base); the offset used is returned.")]
    public static TrimmedReadsResult QualityTrimReads(
        [Description("Reads, each with sequence and a quality string of the same length (Phred+phredOffset ASCII).")] QualityReadInput[] reads,
        [Description("Quality cutoff subtracted from each Phred score at the 3' end (values < 1 disable trimming; default 0 = off, as cutadapt -q); the 5' end uses cutoffFront.")] int minQuality = 0,
        [Description("Minimum length after trimming for a read to be kept (cutadapt -m; default 0 = keep all).")] int minLength = 0,
        [Description("Optional 5' cutoff (cutadapt -q 5',3'); default 0 = 5' end untrimmed (< 1 leaves the 5' end untrimmed).")] int? cutoffFront = null,
        [Description("Optional 3' cutoff overriding minQuality for the 3' end (< 1 leaves the 3' end untrimmed).")] int? cutoffBack = null,
        [Description("ASCII offset of the quality encoding (33 Sanger/Illumina 1.8+, 64 Illumina 1.3-1.7; cutadapt --quality-base). Omitted = auto-detected from the qualities (see the tool description).")] int? phredOffset = null,
        [Description("BWA BWA_MIN_RDLEN floor of the 3' scan: 0 (default) = none (cutadapt), 35 = BWA bwa_trim_read (never trims below min(35, length) bases).")] int bwaMinLength = 0,
        [Description("Optional cutadapt --nextseq-trim cutoff (NextSeq/NovaSeq two-colour 3' trim: G bases count as quality cutoff-1). Default: off.")] int? nextSeqCutoff = null,
        [Description("cutadapt --poly-a: trim a poly-A tail (>= 3 bases, error rate <= 0.2). Default false.")] bool polyA = false,
        [Description("Trim a poly-T head (cutadapt poly_a_trim_index revcomp=True, the read-2 variant of --poly-a). Default false.")] bool polyTHead = false,
        [Description("Trimming method: 'cutadapt' (default, the options above) or 'seqtk_trimfq' = `seqtk trimfq` (Phred error-probability trimming: the maximum-scoring segment of the running sum s += trimfqErrorRate - 10^(-Q/10), Q floored at 3; a segment shorter than trimfqMinLength is replaced by the best window of that length). In seqtk mode only reads, phredOffset and the trimfq* / trimLeft / trimRight / retainLength options apply; reads are never dropped (seqtk writes empty reads).")] string method = "cutadapt",
        [Description("seqtk trimfq -q: error threshold of the running sum (default 0.05).")] double trimfqErrorRate = 0.05,
        [Description("seqtk trimfq -l: maximally trim down to this many bases (default 30).")] int trimfqMinLength = 30,
        [Description("seqtk trimfq -b: bases cut from the left; any non-zero trimLeft / trimRight / retainLength switches the quality rule off (default 0).")] int trimLeft = 0,
        [Description("seqtk trimfq -e: bases cut from the right (default 0).")] int trimRight = 0,
        [Description("seqtk trimfq -L: keep at most this many bases from the 5' end after trimLeft (default 0 = off).")] int retainLength = 0)
    {
        bool seqtk = (method?.Trim().ToLowerInvariant()) switch
        {
            null or "" or "cutadapt" => false,
            "seqtk_trimfq" or "seqtk" => true,
            _ => throw new ArgumentException("method must be 'cutadapt' or 'seqtk_trimfq'.", nameof(method)),
        };
        var input = new List<(string sequence, string quality)>(reads?.Length ?? 0);
        if (reads != null)
        {
            for (int i = 0; i < reads.Length; i++)
            {
                var r = reads[i];
                if (r is null)
                    throw new ArgumentException($"reads[{i}] is null.", nameof(reads));
                var seq = r.Sequence ?? string.Empty;
                var qual = r.Quality ?? string.Empty;
                if (seq.Length != qual.Length)
                    throw new ArgumentException(
                        $"reads[{i}]: sequence and quality must be the same length.", nameof(reads));
                input.Add((seq, qual));
            }
        }

        // Encoding: explicit offset wins; otherwise the IO project's canonical detector (file-level, Cock et al. 2010).
        int offset = phredOffset ?? (global::Seqeron.Genomics.IO.QualityScoreAnalyzer
            .DetectEncoding(input.Select(r => r.quality)).Encoding
            == global::Seqeron.Genomics.IO.QualityEncoding.Phred64 ? 64 : 33);

        if (seqtk)
        {
            var fq = global::Seqeron.Genomics.Alignment.SequenceAssembler.TrimFastqPhred(
                input.Select(r => (r.sequence, (string?)r.quality)).ToList(),
                new global::Seqeron.Genomics.Alignment.SequenceAssembler.SeqtkTrimOptions(trimfqErrorRate, trimfqMinLength, trimLeft, trimRight, retainLength, offset));
            return new TrimmedReadsResult(fq.Select(r => r.Sequence).ToArray(), fq.Select(r => r.Quality).ToArray(), offset);
        }

        // Quality decoding/validation and trimming are the core's (Core QualitySequence + cutadapt port).
        var trimmed = global::Seqeron.Genomics.Alignment.SequenceAssembler.TrimReads(
            input,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadTrimOptions
            {
                CutoffFront = cutoffFront ?? 0,
                CutoffBack = cutoffBack ?? minQuality,
                MinLength = minLength,
                PhredOffset = offset,
                BwaMinLength = bwaMinLength,
                NextSeqCutoff = nextSeqCutoff,
                TrimPolyATail = polyA,
                TrimPolyTHead = polyTHead,
            });

        var arr = new string[trimmed.Count];
        var quals = new string[trimmed.Count];
        for (int i = 0; i < trimmed.Count; i++)
        {
            arr[i] = trimmed[i].Sequence;
            quals[i] = trimmed[i].Quality;
        }
        return new TrimmedReadsResult(arr, quals, offset);
    }

    [McpServerTool(Name = "error_correct_reads", Title = "Reads — k-mer Spectrum Error Correction (Musket)", ReadOnly = true)]
    [Description("Corrects substitution errors with the Musket k-mer spectrum corrector (Liu et al. 2013). k-mers with multiplicity >= minKmerFrequency are trusted; bases covered by a trusted k-mer are never changed by the two-sided stage. Cut-off: omit minKmerFrequency to estimate it from the k-mer histogram valley as Musket's default (estimate >= 3). Default correction (musket=true): the full Musket 1.1 corrector at its command-line defaults (canonical both-strand k-mers, -maxiter 2, -maxerr 4: stage 1 two-sided conservative correction, stage 2 aggressive one-sided correction, stage 3 voting). musket=false runs Musket stage 1 only (two-sided conservative correction: one substitution per iteration at the first untrusted position with exactly one alternative base making both its leftmost and rightmost covering k-mers trusted; ambiguous positions unchanged), iterated to convergence over a canonical (both-strand) spectrum; countReverseComplement=false gives the forward-strand-only spectrum. countReverseComplement / maxIterations / maxErrorsPerKmer override the chosen preset. Non-ACGT symbols (N, IUPAC codes, U) are read as A by the spectrum (Musket 2-bit encoding); a base no correction replaces keeps its upper-cased input symbol. musketExact=true reproduces musket-1.1 code verbatim (singleton k-mers dropped, 255-base read limit, Musket's two code defects). Reads are upper-cased (as Musket's reader). Optional maxTrim > 0 (Musket -maxtrim): a read that is still not error-free after correction is cut to its longest run of trusted k-mers when at most maxTrim bases are removed (read length then changes; default 0 = off, count and lengths preserved). Optional multiKmerSizes (Musket -multik): correct with each k in the listed order until a k finds the read error-free; each k uses its own estimated cut-off (minKmerFrequency ignored, as Musket), trimming uses the first k.")]
    public static CorrectedReadsResult ErrorCorrectReads(
        [Description("Input reads.")] string[] reads,
        [Description("K-mer size used to build the frequency table (>= 1). Default 21 (Musket -k default).")] int kmerSize = 21,
        [Description("Optional trusted cut-off (>= 1; 0 with musketExact): k-mers with multiplicity >= this value are trusted (Musket -minmulti). Omit to estimate it from the k-mer histogram valley as Musket does by default (-minmulti -1; always >= 3).")] int? minKmerFrequency = null,
        [Description("Run the full Musket 1.1 corrector (both strands, -maxiter 2, -maxerr 4; default true, as the Musket command line). False = the two-sided stage 1 only, iterated to convergence.")] bool musket = true,
        [Description("Optional: count each k-mer together with its reverse complement (canonical k-mers, as Musket).")] bool? countReverseComplement = null,
        [Description("Optional: Musket -maxiter, correcting iterations per stage (>= 1).")] int? maxIterations = null,
        [Description("Optional: Musket -maxerr, maximum corrections per k-mer window in the aggressive stage (0 = two-sided stage only).")] int? maxErrorsPerKmer = null,
        [Description("Optional: reproduce the musket-1.1 program exactly (implies the full Musket corrector): singleton k-mers dropped (cut-off effectively >= 2, cut-off 0 trusts everything), reads over 255 bases neither counted nor corrected, and its two code defects (stage-1 left k-mer for reads shorter than 2k-1, stage-2 predecessor skipping a base) instead of the corrected rules.")] bool musketExact = false,
        [Description("Optional: Musket -maxtrim (>= 0, default 0 = off): trim a not-error-free read to its longest run of trusted k-mers when at most this many bases are removed.")] int maxTrim = 0,
        [Description("Optional: Musket -multik k-mer sizes (non-empty, each >= 1), applied in the listed order (Musket CLI: largest first); replaces kmerSize; per-k estimated cut-off.")] int[]? multiKmerSizes = null)
    {
        var preset = global::Seqeron.Genomics.Alignment.SequenceAssembler.ErrorCorrectionOptions.TwoSided;
        if (musketExact)
        {
            preset = global::Seqeron.Genomics.Alignment.SequenceAssembler.ErrorCorrectionOptions.MusketExact;
        }
        else if (musket)
        {
            preset = global::Seqeron.Genomics.Alignment.SequenceAssembler.ErrorCorrectionOptions.Musket;
        }

        var options = preset with
        {
            CountReverseComplement = countReverseComplement ?? preset.CountReverseComplement,
            MaxIterations = maxIterations ?? preset.MaxIterations,
            MaxErrorsPerKmer = maxErrorsPerKmer ?? preset.MaxErrorsPerKmer,
            MaxTrim = maxTrim,
            MultiKmerSizes = multiKmerSizes,
        };

        var corrected = global::Seqeron.Genomics.Alignment.SequenceAssembler.ErrorCorrectReads(
            reads ?? Array.Empty<string>(), kmerSize, minKmerFrequency, options);

        var arr = new string[corrected.Count];
        for (int i = 0; i < corrected.Count; i++)
            arr[i] = corrected[i];
        return new CorrectedReadsResult(arr);
    }

    [McpServerTool(Name = "error_correct_reads_quake", Title = "Reads — Quake q-mer Error Correction (Kelley et al. 2010)", ReadOnly = true)]
    [Description("Quality-aware substitution error correction of Quake (Kelley, Schatz & Salzberg 2010, Genome Biology 11:R116; github.com/davek44/Quake). q-mer counts: every k-mer occurrence adds the product over its k bases of max(0.25, 1 - 10^(-Q/10)) (canonical k-mers; occurrences with N or weight <= 1e-4 skipped). Trusted cut-off: the explicit cutoff (Quake -c) or the Quake coverage model (cov_model_qmer.r: error gamma + zeta-copy-number Normal mixture fitted by R-compatible BFGS; cut-off where the error/true likelihood ratio is closest to ratio, default 200). Each read: BWA 3' trim by trimQuality (-t 3), then untrusted k-mers form overlapping components whose error regions are searched best-first by likelihood with the learned quality-dependent nt-to-nt error model; the most likely substitution set making all affected k-mers trusted is applied unless a second trusted set lies within likelihood ratio 0.1 (ambiguous: read trimmed before the region). Reads shorter than minReadLength after correction/trimming are removed (keepUncorrected = Quake -u emits them unchanged, status Removed). Corrected bases get quality Phred 2. Reads ACGTN; qualities must be below Phred 60 (Quake max_qual). perAtCutoffs = Quake --gc (a separate cut-off for each AT count 1..k-1 of the k-mer, cov_model.py model_q_gc_cutoffs, 15000 counts per bin; atCutoffs = the k+1 explicit values of correct -a); integerCounts = Quake --int (count-kmers integer counts without quality weights and the cov_model.r Pareto-error histogram model; not combinable with the per-AT mode). The cut-off sample is a deterministic subsample and the error model one in-order learning pass.")]
    public static QuakeCorrectionResult ErrorCorrectReadsQuake(
        [Description("Input reads (ACGTN, any case).")] string[] reads,
        [Description("FASTQ quality strings, one per read, same length as the read.")] string[] qualities,
        [Description("k-mer size (>= 3; Quake requires -k explicitly).")] int kmerSize,
        [Description("ASCII offset of the qualities: 33 (Sanger/Illumina 1.8+) or 64 (Illumina 1.3-1.7); any value in [33, 126].")] int phredOffset = 33,
        [Description("Optional explicit trusted cut-off (Quake -c, >= 0): q-mers with weighted count >= this are trusted. Omit to fit the Quake coverage model.")] double? cutoff = null,
        [Description("Likelihood ratio of the model cut-off (quake.py --ratio, default 200).")] int ratio = 200,
        [Description("BWA trim parameter (Quake -t, default 3).")] int trimQuality = 3,
        [Description("Minimum length of a returned read (Quake -l, default 30).")] int minReadLength = 30,
        [Description("Also return removed reads unchanged (Quake -u).")] bool keepUncorrected = false,
        [Description("Learn the quality-dependent error model (default true); false = uniform 1/3 (Quake TESTING mode).")] bool learnErrorModel = true,
        [Description("Quake --gc: fit one cut-off per AT count of the k-mer (default false).")] bool perAtCutoffs = false,
        [Description("Quake --int: integer k-mer counts without quality weights and the cov_model.r model (default false).")] bool integerCounts = false,
        [Description("Explicit per-AT cut-offs, k+1 values indexed by the number of A/T in the k-mer (the correct -a file); implies the per-AT mode.")] double[]? atCutoffs = null,
        [Description("Counts per AT bin given to the per-AT model (quake.py uses 15000).")] int gcModelSampleSize = 15000)
    {
        var result = global::Seqeron.Genomics.Alignment.SequenceAssembler.ErrorCorrectReadsQuake(
            reads ?? Array.Empty<string>(), qualities ?? Array.Empty<string>(), kmerSize,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.QuakeOptions
            {
                PhredOffset = phredOffset,
                Cutoff = cutoff,
                Ratio = ratio,
                TrimQuality = trimQuality,
                MinReadLength = minReadLength,
                KeepUncorrected = keepUncorrected,
                LearnErrorModel = learnErrorModel,
                PerAtCutoffs = perAtCutoffs,
                IntegerCounts = integerCounts,
                AtCutoffs = atCutoffs,
                GcModelSampleSize = gcModelSampleSize,
            });
        return new QuakeCorrectionResult(
            result.Reads.Select(r => new QuakeReadResult(r.Index, r.Sequence, r.Quality, r.Status.ToString())).ToArray(),
            result.Cutoff, result.TrustedKmers, result.AtCutoffs?.ToArray());
    }

    [McpServerTool(Name = "count_qmers", Title = "Reads — Quake q-mer Counts (count-qmers)", ReadOnly = true)]
    [Description("Quality-weighted q-mer counts of Quake (Kelley, Schatz & Salzberg 2010; github.com/davek44/Quake count-qmers.cpp CountMers): every k-mer occurrence adds the product over its k bases of max(0.25, 1 - 10^(-Q/10)) (a perfect-quality occurrence counts 1); occurrences containing a non-ACGT base or with weight <= 1e-4 are skipped; a k-mer and its reverse complement share the lexicographically smaller key; counts are rounded to six decimals (Quake %f output). Returns the canonical k-mers ordered by k-mer. integerCounts = Quake --int (count-kmers.cpp): every occurrence counts 1 and the qualities are ignored.")]
    public static QmerCountsResult CountQmers(
        [Description("Reads (ACGTN, any case).")] string[] reads,
        [Description("FASTQ quality strings, one per read, same length as the read.")] string[] qualities,
        [Description("q-mer length (>= 1).")] int kmerSize,
        [Description("ASCII offset of the qualities: 33 (Sanger/Illumina 1.8+) or 64; any value in [33, 126].")] int phredOffset = 33,
        [Description("Quake --int: integer counts (weight 1 per occurrence, qualities ignored).")] bool integerCounts = false)
    {
        IReadOnlyDictionary<string, double> counts = integerCounts
            ? global::Seqeron.Genomics.Alignment.SequenceAssembler.CountKmersQuake(reads ?? Array.Empty<string>(), kmerSize)
                .ToDictionary(kv => kv.Key, kv => (double)kv.Value, StringComparer.Ordinal)
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.CountQmers(
                reads ?? Array.Empty<string>(), qualities ?? Array.Empty<string>(), kmerSize, phredOffset);
        var items = counts.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => new QmerCountItem(kv.Key, kv.Value)).ToArray();
        return new QmerCountsResult(items, items.Length);
    }

    [McpServerTool(Name = "estimate_quake_cutoff", Title = "Reads — Quake Coverage Model Cut-off (cov_model_qmer.r)", ReadOnly = true)]
    [Description("Quake's trusted / untrusted q-mer count cut-off (cov_model_qmer.r): the counts are modelled as a mixture of an error component, gamma(shape.e, scale.e) discretised on integer bins with weight p.e, and true q-mers with a zeta(zp.copy) copy number c in 1..30 and count ~ Normal(c*u.v, c*var.v); the six parameters are fitted by R optim BFGS (a port of vmmin) and the cut-off is the count in [argmax gamma density, 25] on a 0.01 grid whose error/true likelihood ratio is closest to the goal ratio. Large inputs are subsampled deterministically (evenly spaced) instead of random.sample. Fails (InvalidOperationException) when no reliable true-coverage peak exists. integerCounts = Quake --int (cov_model.r: integer counts, Pareto(1, shape) error component on integer bins, histogram-weighted likelihood, BFGS maxit 5000, cut-off = smallest integer in 1..40 whose error/true ratio is below the goal). kmers (same length as counts) = Quake --gc: a separate cut-off for every AT count 1..k-1 (model_q_gc_cutoffs, 15000 counts per bin; atCutoffs holds the k+1 values of cutoffs.gc.txt, cutoff and the model fields are then 0).")]
    public static QuakeCutoffResult EstimateQuakeCutoff(
        [Description("Q-mer counts (e.g. from count_qmers); at least a few hundred values for a meaningful fit.")] double[] counts,
        [Description("Likelihood ratio goal of the cut-off (quake.py --ratio, default 200).")] int ratio = 200,
        [Description("Maximum number of counts used (cov_model.py samples 30000; 15000 per AT bin with kmers).")] int sampleSize = 30000,
        [Description("Quake --int: counts are integers >= 1 and the cov_model.r histogram model is fitted.")] bool integerCounts = false,
        [Description("Quake --gc: the canonical k-mer of every count (same length as counts, all of the same length k >= 3); fits one cut-off per AT count.")] string[]? kmers = null)
    {
        if (kmers is not null)
        {
            if (integerCounts)
                throw new ArgumentException("integerCounts and kmers (--gc) cannot be combined (Quake --gc reads a cutoffs.gc.txt that --int does not write).", nameof(kmers));
            if (counts is null || kmers.Length != counts.Length)
                throw new ArgumentException("kmers and counts must have the same length.", nameof(kmers));
            if (kmers.Length == 0)
                throw new ArgumentException("No k-mers.", nameof(kmers));
            var table = new Dictionary<string, double>(StringComparer.Ordinal);
            for (int i = 0; i < kmers.Length; i++) table[kmers[i]] = counts[i];
            var at = global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateQuakeCutoffPerAt(table, kmers[0].Length, ratio, sampleSize == 30000 ? 15000 : sampleSize);
            return new QuakeCutoffResult(0, 0, 0, 0, 0, 0, 0, 0, at);
        }

        var m = integerCounts
            ? global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateQuakeCutoffInteger(counts, ratio)
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateQuakeCutoff(counts, ratio, sampleSize);
        return new QuakeCutoffResult(m.Cutoff, m.ZetaP, m.ErrorProbability, m.ErrorShape, m.ErrorScale, m.Mean, m.Variance, m.NegativeLogLikelihood);
    }

    [McpServerTool(Name = "quality_trim_index", Title = "Reads — Quality Trim Interval (cutadapt quality_trim_index)", ReadOnly = true)]
    [Description("The cut interval of the BWA/cutadapt running-sum quality trim (cutadapt qualtrim.quality_trim_index) of one read from its decoded Phred scores: subtract the cutoff from each score and cut each end at the minimum partial sum. Returns the half-open interval [start, stop) of the bases to keep ((0, 0) when nothing survives). A cutoff < 1 leaves that end untrimmed. bwaMinLength = 35 reproduces BWA's BWA_MIN_RDLEN floor of the 3' scan, 0 = cutadapt's unrestricted scan. quality_trim_reads applies this per read (and returns the trimmed sequences).")]
    public static QualityTrimIndexResult QualityTrimIndex(
        [Description("Decoded Phred scores of the read, one per base (each 0-255).")] int[] phredScores,
        [Description("5' cutoff (cutadapt -q 5',...); < 1 leaves the 5' end untrimmed. Default 0.")] int cutoffFront = 0,
        [Description("3' cutoff (cutadapt -q ...,3'; BWA aln -q); < 1 leaves the 3' end untrimmed. Default 20.")] int cutoffBack = 20,
        [Description("BWA BWA_MIN_RDLEN floor of the 3' scan (>= 0; default 0 = cutadapt, 35 = BWA).")] int bwaMinLength = 0)
    {
        var scores = ToPhredBytes(phredScores);
        if (bwaMinLength < 0)
            throw new ArgumentException("bwaMinLength cannot be negative.", nameof(bwaMinLength));

        var (start, stop) = global::Seqeron.Genomics.Alignment.SequenceAssembler.QualityTrimIndex(
            scores, cutoffFront, cutoffBack, bwaMinLength);
        return new QualityTrimIndexResult(start, stop);
    }

    [McpServerTool(Name = "nextseq_trim_index", Title = "Reads — NextSeq Trim Index (cutadapt --nextseq-trim)", ReadOnly = true)]
    [Description("3' stop index of cutadapt --nextseq-trim (qualtrim.nextseq_trim_index) for NextSeq/NovaSeq two-colour chemistry, where a dark cycle is called G with a high quality: the running-sum 3' quality trim in which every upper-case G counts as quality cutoff - 1 (a lower-case g keeps its quality). Bases [0, index) are kept.")]
    public static TrimIndexResult NextSeqTrimIndex(
        [Description("Read bases.")] string sequence,
        [Description("Decoded Phred scores of the read, one per base (each 0-255).")] int[] phredScores,
        [Description("3' cutoff (cutadapt --nextseq-trim).")] int cutoff)
    {
        if (sequence is null)
            throw new ArgumentException("Sequence cannot be null", nameof(sequence));
        var scores = ToPhredBytes(phredScores);
        if (scores.Length != sequence.Length)
            throw new ArgumentException("Sequence and phredScores must have the same length.", nameof(phredScores));

        return new TrimIndexResult(global::Seqeron.Genomics.Alignment.SequenceAssembler.NextSeqTrimIndex(sequence, scores, cutoff));
    }

    [McpServerTool(Name = "poly_a_trim_index", Title = "Reads — Poly-A Trim Index (cutadapt --poly-a)", ReadOnly = true)]
    [Description("Cut index of the cutadapt --poly-a trimmer (poly_a_trim_index): the poly-A tail (>= 3 bases, error rate <= 0.2, mismatch penalty 2) as the best-scoring suffix scanned from the 3' end. revcomp = false returns the tail start (keep [0, index)); revcomp = true the poly-T head end (keep [index, length)), the variant cutadapt applies to read 2. Returns the length (revcomp = false) or 0 (true) when nothing is trimmed.")]
    public static TrimIndexResult PolyATrimIndex(
        [Description("Read bases.")] string sequence,
        [Description("false = poly-A tail (default); true = poly-T head.")] bool revcomp = false)
    {
        if (sequence is null)
            throw new ArgumentException("Sequence cannot be null", nameof(sequence));

        return new TrimIndexResult(global::Seqeron.Genomics.Alignment.SequenceAssembler.PolyATrimIndex(sequence, revcomp));
    }

    [McpServerTool(Name = "find_adapter_match", Title = "Reads — Best Adapter Match in One Read (cutadapt)", ReadOnly = true)]
    [Description("Finds the best-matching adapter in one read without trimming (cutadapt MultipleAdapters.match_to): highest score, then fewest errors, then the first adapter; the match carries the adapter index, read/adapter coordinates, score and errors. Adapter notation, error rate (-e 0.1), minimum overlap (-O 3), indels and wildcards as in trim_adapters; null match = no adapter fits.")]
    public static FindAdapterMatchResult FindAdapterMatch(
        [Description("The read sequence.")] string read,
        [Description("Adapters {sequence, type (back|front|anywhere|noninternal_back|noninternal_front|anchored_back|anchored_front, default back), errorRate?, minOverlap?, rightmost?}.")] AdapterInput[] adapters,
        [Description("Maximum error rate (cutadapt -e, default 0.1).")] double errorRate = 0.1,
        [Description("Minimum overlap between read and adapter (cutadapt -O, default 3, >= 1).")] int minOverlap = 3,
        [Description("Allow insertions and deletions (default true).")] bool indels = true,
        [Description("Interpret IUPAC codes in the adapters (default true).")] bool adapterWildcards = true,
        [Description("Interpret IUPAC codes in the reads (default false).")] bool readWildcards = false,
        [Description("cutadapt option strings '-a SPEC', '-g SPEC' or '-b SPEC' as in trim_adapters; appended after 'adapters'.")] string[]? cutadaptAdapters = null,
        [Description("FASTA texts for the 'file:' notation: {path, content}.")] AdapterFileInput[]? adapterFiles = null,
        [Description("cutadapt's k-mer pre-filter (default true = the real tool: a read in which none of the required adapter k-mers occurs is not aligned; it also skips a few alignable reads, e.g. a read lying completely inside a -b adapter). false = plain aligner.")] bool kmerHeuristic = true,
        [Description("cutadapt's adapter index for two or more anchored 5' (or 3') adapters without wildcards and with at most 3 errors (default true, as the tool; false = --no-index). It changes results: the score is the number of matching bases and an affix that two adapters claim equally well is not matched.")] bool adapterIndex = true,
        [Description("Build the index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false.")] bool cutadapt44Index = false,
        [Description("Match as cutadapt 4.4 does: leading adapter deletions cost an error but no score, and with errorRate >= 1 the k-mer pre-filter lets through reads that 5.x skips. Default false (cutadapt 5.x).")] bool cutadapt44Scoring = false)
    {
        if (read is null)
            throw new ArgumentException("Read cannot be null", nameof(read));
        if (adapters is null)
            throw new ArgumentException("Adapters cannot be null", nameof(adapters));
        var specs = BuildAdapterSpecs(adapters, cutadaptAdapters, adapterFiles);
        var m = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindAdapterMatch(
            read, specs, errorRate, minOverlap, indels, adapterWildcards, readWildcards, kmerHeuristic, adapterIndex, cutadapt44Index, cutadapt44Scoring);
        return new FindAdapterMatchResult(m is { } mm ? ToMatchDto(mm) : null);
    }

    [McpServerTool(Name = "trim_adapters", Title = "Reads — Adapter Trimming (cutadapt -a/-g/-b)", ReadOnly = true)]
    [Description("cutadapt adapter removal (src/cutadapt _align.pyx Aligner.locate, adapters.py, modifiers.py AdapterCutter): every adapter is aligned semi-globally to the read (mismatches + indels, IUPAC N/R/Y... in the adapter, partial occurrences of >= minOverlap adapter bases at the allowed end, error rate = errors / aligned adapter length <= errorRate), the best adapter (highest score, then fewest errors, then first) is removed, up to 'times' rounds. Types: back (-a: adapter + following sequence removed), front (-g: adapter + preceding), anywhere (-b), noninternal_back (-a ADAPTERX), noninternal_front (-g XADAPTER), anchored_back (-a ADAPTER$), anchored_front (-g ^ADAPTER). Defaults -e 0.1, -O 3, --times 1. Also: cutadapt notation strings (cutadaptAdapters, e.g. '-a ^FIRST...SECOND;optional', '-g name=ACGT;e=0.2;noindels', '-a file:adapters.fasta' resolved against adapterFiles) incl. linked adapters, revcomp (--revcomp: search the reverse complement too, higher total score wins), action trim|retain|mask|lowercase|crop|none. Not part of the adapter cutter (separate cutadapt filters): --discard-trimmed/--discard-untrimmed (= keep reads whose Matches is empty/non-empty), -m/-M, --max-n, demultiplexing, paired-end: all in trim_read_pairs.")]
    public static TrimAdaptersResult TrimAdapters(
        [Description("Read sequences.")] string[] reads,
        [Description("Adapters {sequence, type (back|front|anywhere|noninternal_back|noninternal_front|anchored_back|anchored_front, default back), errorRate?, minOverlap?, rightmost?}; only the best match per round is removed.")] AdapterInput[] adapters,
        [Description("Maximum error rate (cutadapt -e, default 0.1); a value >= 1 is a number of errors converted per adapter to a rate.")] double errorRate = 0.1,
        [Description("Minimum overlap between read and adapter (cutadapt -O, default 3, >= 1); ignored for anchored adapters.")] int minOverlap = 3,
        [Description("Maximum adapter removal rounds per read (cutadapt --times, default 1).")] int times = 1,
        [Description("Allow insertions and deletions (default true; false = --no-indels).")] bool indels = true,
        [Description("Interpret IUPAC codes in the adapters (default true; false = cutadapt -N: plain upper-case ASCII comparison).")] bool adapterWildcards = true,
        [Description("Interpret IUPAC codes in the reads (cutadapt --match-read-wildcards, default false).")] bool readWildcards = false,
        [Description("cutadapt --action: 'trim' (default, remove the adapter), 'retain' (trim but keep the adapter), 'mask' (replace the part that would be removed by N), 'lowercase', 'crop' (keep only the adapter-aligned read part) or 'none' (only report matches). retain/crop need times = 1; crop does not work with linked adapters.")] string action = "trim",
        [Description("cutadapt option strings, each '-a SPEC', '-g SPEC' or '-b SPEC' (SPEC = [name=]ADAPTER[;e=..;o=..;indels|noindels;anywhere;rightmost;required|optional], ADAPTER1...ADAPTER2 = linked adapter, X{n} repeats, 'file:NAME', '^file:NAME', 'file$:NAME'); appended after 'adapters'.")] string[]? cutadaptAdapters = null,
        [Description("FASTA texts for the 'file:' notation: {path, content} where path is the NAME used after 'file:' (no file system access).")] AdapterFileInput[]? adapterFiles = null,
        [Description("cutadapt --revcomp: also search the reverse-complemented read; when it matches better (higher total score) it is trimmed and returned (reverseComplemented = true).")] bool revcomp = false,
        [Description("cutadapt's k-mer pre-filter (default true = the real tool: an adapter whose required k-mers do not occur in the read is not aligned; it also skips a few alignable reads, e.g. a read lying completely inside a -b adapter or a 5' insertion shifting the second chunk out of its window). false = plain aligner.")] bool kmerHeuristic = true,
        [Description("cutadapt's adapter index for two or more anchored 5' (or 3') adapters without wildcards and with at most 3 errors (default true, as the tool; false = --no-index). It changes results: the score is the number of matching bases, an affix that two adapters claim equally well is not trimmed, indexed adapters are searched last.")] bool adapterIndex = true,
        [Description("Build the index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false.")] bool cutadapt44Index = false,
        [Description("Match as cutadapt 4.4 does: leading adapter deletions cost an error but no score, and with errorRate >= 1 the k-mer pre-filter lets through reads that 5.x skips. Default false (cutadapt 5.x).")] bool cutadapt44Scoring = false)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));
        if (adapters is null)
            throw new ArgumentException("Adapters cannot be null", nameof(adapters));
        var specs = BuildAdapterSpecs(adapters, cutadaptAdapters, adapterFiles);

        var act = action?.Trim().ToLowerInvariant() switch
        {
            null or "" or "trim" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Trim,
            "none" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.None,
            "retain" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Retain,
            "mask" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Mask,
            "lowercase" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Lowercase,
            "crop" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Crop,
            _ => throw new ArgumentException("action must be 'trim', 'retain', 'mask', 'lowercase', 'crop' or 'none'.", nameof(action)),
        };
        var trimmed = global::Seqeron.Genomics.Alignment.SequenceAssembler.TrimAdapters(
            reads, specs, errorRate, minOverlap, times, indels, adapterWildcards, readWildcards, act, revcomp, kmerHeuristic, adapterIndex, cutadapt44Index, cutadapt44Scoring);
        var dtos = trimmed.Select(t => new AdapterTrimmedReadDto(t.Sequence, t.Matches.Select(ToMatchDto).ToArray(), t.ReverseComplemented)).ToArray();
        return new TrimAdaptersResult(dtos, dtos.Count(d => d.Matches.Length > 0), dtos.Count(d => d.ReverseComplemented));
    }

    [McpServerTool(Name = "trim_read_pairs", Title = "Reads — cutadapt Pipeline, Single/Paired-end (-a/-A -g/-G -b/-B, filters)", ReadOnly = true)]
    [Description("The cutadapt read-processing pipeline (5.2 reference; 4.4 behaviours opt-in) for single-end and paired-end reads in cutadapt's order: -u/-U cuts, --nextseq-trim, -q/-Q quality trimming, adapter removal (read 1: -a/-g/-b, read 2: -A/-G/-B, or --pair-adapters: the i-th adapters of both reads must match together), -l/-L, --trim-n, --length-tag, --strip-suffix, -x/-y, --zero-cap, --rename, then the filters -m, -M (LEN or LEN1:LEN2), --max-n, --max-ee, --max-aer, --discard-casava, --discard-trimmed, --discard-untrimmed with --pair-filter any|both|first (when only one read has adapters, --discard-untrimmed uses 'both'). interleaved = true reads one list of alternating read 1 / read 2 (names must pair up) and writes the surviving pairs interleaved. Returns the surviving reads and cutadapt's read counts (too_short, too_long, too_many_n, ..., read1/read2_with_adapter). Single-end input leaves reads2 null. Also as cutadapt 5.2: --revcomp (single-end: the reverse complement; paired: the swapped pair), --poly-a (after adapter removal; paired: poly-A tails of read 1, poly-T heads of read 2), -x/-y read name prefix/suffix, --rename templates, the check that the read names of a pair match, and the statistics report (report = full | minimal | json, returned as reportText). The adapter index for anchored adapters is on by default (--no-index: adapterIndex = false). Demultiplexing as cutadapt does it: output (and pairedOutput) with {name} (adapter of read 1; untrimmed reads go to 'unknown' or untrimmedOutput) or with {name1} and {name2} (combinatorial); adapter names are the name= / FASTA names, else 1, 2, ... over read 1 then read 2 adapters. The side outputs untrimmedOutput, tooShortOutput, tooLongOutput (with their paired variants) and infoFile / restFile / wildcardFile are returned as 'files' (path = the given name, nothing is written to disk) and texts. Validated against cutadapt 4.4: 201 pipeline runs, 330 demultiplexing / side-output runs and 600 report / rename / poly-a runs, 0 differences. -L, --length-tag, --strip-suffix, --zero-cap, --discard-casava, --max-aer and infoFilePaired follow cutadapt 5.2 (checked against cutadapt 4.4 runs, which lacks --max-aer and --info-file-paired: those against equivalent 4.4 runs). Not options here because they do not change the records: -j (threads), --compression-level, --fasta, --quiet.")]
    public static TrimReadPairsResult TrimReadPairs(
        [Description("Reads of read 1 (or the interleaved list read1, read2, read1, read2, ... when interleaved = true), each {name, sequence, quality?}; quality is required for -q/-Q, --nextseq-trim and --max-ee.")] SequencingReadDto[] reads1,
        [Description("Reads of read 2, same count and order as reads1; omit for single-end (or interleaved) input.")] SequencingReadDto[]? reads2 = null,
        [Description("cutadapt --interleaved: reads1 holds alternating read 1 / read 2 records.")] bool interleaved = false,
        [Description("Read 1 adapters as cutadapt options, each '-a SPEC', '-g SPEC' or '-b SPEC' (SPEC notation as in trim_adapters).")] string[]? adapters1 = null,
        [Description("Read 2 adapters as cutadapt options, each '-A SPEC', '-G SPEC' or '-B SPEC'.")] string[]? adapters2 = null,
        [Description("FASTA texts for the 'file:' notation: {path, content}.")] AdapterFileInput[]? adapterFiles = null,
        [Description("Maximum error rate (cutadapt -e, default 0.1).")] double errorRate = 0.1,
        [Description("Minimum overlap (cutadapt -O, default 3).")] int minOverlap = 3,
        [Description("Adapter removal rounds per read (--times, default 1).")] int times = 1,
        [Description("Allow indels (default true; false = --no-indels).")] bool indels = true,
        [Description("Interpret IUPAC codes in adapters (default true; false = -N).")] bool adapterWildcards = true,
        [Description("Interpret IUPAC codes in reads (--match-read-wildcards).")] bool readWildcards = false,
        [Description("cutadapt --action: 'trim' (default), 'retain', 'mask', 'lowercase', 'crop' (not with pairAdapters) or 'none'.")] string? action = null,
        [Description("cutadapt's k-mer pre-filter (default true).")] bool kmerHeuristic = true,
        [Description("cutadapt --pair-adapters (paired input, equal numbers of read 1 and read 2 adapters, times = 1).")] bool pairAdapters = false,
        [Description("cutadapt -u values for read 1 (at most two, not both on the same end): positive = from the start, negative = from the end.")] int[]? cut1 = null,
        [Description("cutadapt -U values for read 2.")] int[]? cut2 = null,
        [Description("cutadapt --nextseq-trim cutoff (both reads).")] int? nextSeqTrim = null,
        [Description("cutadapt -q for read 1: 'BACK' or 'FRONT,BACK'.")] string? qualityCutoff1 = null,
        [Description("cutadapt -Q for read 2 (default: the same as -q).")] string? qualityCutoff2 = null,
        [Description("cutadapt --quality-base (default 33).")] int qualityBase = 33,
        [Description("cutadapt -l: keep the first N bases of every read (negative: the last |N|).")] int? length = null,
        [Description("cutadapt --trim-n: remove flanking N.")] bool trimN = false,
        [Description("cutadapt -m: minimum length, 'LEN' (both reads) or 'LEN1:LEN2' (either part may be empty).")] string? minLength = null,
        [Description("cutadapt -M: maximum length, same notation as minLength.")] string? maxLength = null,
        [Description("cutadapt --max-n: a value < 1 is a fraction of the read length, otherwise a count.")] double? maxN = null,
        [Description("cutadapt --max-ee: maximum expected errors.")] double? maxExpectedErrors = null,
        [Description("cutadapt --discard-trimmed.")] bool discardTrimmed = false,
        [Description("cutadapt --discard-untrimmed.")] bool discardUntrimmed = false,
        [Description("cutadapt --pair-filter: 'any' (default), 'both' or 'first'.")] string? pairFilter = null,
        [Description("cutadapt's adapter index for two or more anchored adapters of a kind (false = --no-index). Omitted: on, as the tool.")] bool? adapterIndex = null,
        [Description("cutadapt -o: output name or demultiplexing template ({name}, or {name1} and {name2}).")] string? output = null,
        [Description("cutadapt -p: output name or template of read 2.")] string? pairedOutput = null,
        [Description("cutadapt --untrimmed-output.")] string? untrimmedOutput = null,
        [Description("cutadapt --untrimmed-paired-output.")] string? untrimmedPairedOutput = null,
        [Description("cutadapt --too-short-output (needs minLength).")] string? tooShortOutput = null,
        [Description("cutadapt --too-short-paired-output.")] string? tooShortPairedOutput = null,
        [Description("cutadapt --too-long-output (needs maxLength).")] string? tooLongOutput = null,
        [Description("cutadapt --too-long-paired-output.")] string? tooLongPairedOutput = null,
        [Description("cutadapt --info-file: return its text (read 1 of pairs).")] bool infoFile = false,
        [Description("cutadapt --rest-file: return its text.")] bool restFile = false,
        [Description("cutadapt --wildcard-file: return its text.")] bool wildcardFile = false,
        [Description("Match as cutadapt 4.4 does (leading adapter deletions cost an error but no score; with errorRate >= 1 its k-mer pre-filter lets through reads that 5.x skips); 5.x otherwise. Decides which adapter wins for anchored / non-internal 5' adapters with indels. Default false.")] bool cutadapt44Scoring = false,
        [Description("Build the adapter index as cutadapt 4.4 does (only above five anchored adapters, at most 2 errors, an ambiguous affix goes to the first adapter). Default false.")] bool cutadapt44Index = false,
        [Description("cutadapt --revcomp (not with pairAdapters): keep the orientation with the higher total adapter score; renamed reads get ' rc' unless rename is used.")] bool revcomp = false,
        [Description("cutadapt --poly-a.")] bool polyA = false,
        [Description("--poly-a as cutadapt 4.4: no minimum tail length of 3 and read 2 trimmed like read 1. Default false.")] bool cutadapt44PolyA = false,
        [Description("cutadapt -x: read name prefix; {name} = adapter name or no_adapter.")] string? prefix = null,
        [Description("cutadapt -y: read name suffix; {name} as for prefix.")] string? suffix = null,
        [Description("cutadapt --rename template (not with prefix/suffix): {header} {id} {comment} {cut_prefix} {cut_suffix} {adapter_name} {match_sequence} {rc}; paired input: {rn} and {r1.X}/{r2.X}, no {rc}. \\t = tab.")] string? rename = null,
        [Description("Return cutadapt's statistics report as reportText: 'full', 'minimal' or 'json' (read_counts, basepair_counts, adapter and poly-A histograms). Omitted: no report.")] string? report = null,
        [Description("cutadapt --gc-content in percent, for the expected counts of the report (default 50).")] double gcContent = 50,
        [Description("cutadapt -L: like length, for read 2 only (paired input). Default: the same as length.")] int? length2 = null,
        [Description("cutadapt --length-tag TAG, e.g. 'length=': in read names containing TAG, the number after it is replaced by the trimmed length. TAG is used in the regular expression \\bTAG[0-9]*\\b.")] string? lengthTag = null,
        [Description("cutadapt --strip-suffix values, removed in order from the end of read names that end with them (an empty value empties the name, as cutadapt).")] string[]? stripSuffix = null,
        [Description("cutadapt -z/--zero-cap: quality characters below qualityBase become quality 0 (needs qualities).")] bool zeroCap = false,
        [Description("cutadapt --max-average-error-rate / --max-aer, between 0 and 1: discard reads whose expected errors divided by length exceed it (ignored without qualities).")] double? maxAverageErrorRate = null,
        [Description("cutadapt --discard-casava: discard reads whose header has ':Y:' after the first space (failed CASAVA filtering).")] bool discardCasava = false,
        [Description("cutadapt --info-file-paired: with infoFile, also return the info file of read 2 (pairedInfoText); paired input only.")] bool infoFilePaired = false)
    {
        if (reads1 is null)
            throw new ArgumentException("reads1 cannot be null", nameof(reads1));
        if (interleaved && reads2 is not null)
            throw new ArgumentException("interleaved input is given in reads1 alone; omit reads2.", nameof(reads2));
        global::Seqeron.Genomics.Alignment.SequenceAssembler.SequencingRead ToRead(SequencingReadDto r)
            => r is null || r.Name is null || r.Sequence is null
                ? throw new ArgumentException("every read needs a name and a sequence.")
                : new(r.Name, r.Sequence, r.Quality);
        var first = reads1.Select(ToRead).ToList();
        IReadOnlyList<global::Seqeron.Genomics.Alignment.SequenceAssembler.SequencingRead> in1 = first, in2 = null!;
        bool paired = interleaved || reads2 is not null;
        if (interleaved)
            (in1, in2) = global::Seqeron.Genomics.Alignment.SequenceAssembler.DeinterleaveReads(first);
        else if (reads2 is not null)
            in2 = reads2.Select(ToRead).ToList();

        List<global::Seqeron.Genomics.Alignment.SequenceAssembler.IAdapterSpec> Specs(string[]? options, string allowed)
        {
            var mapped = new List<string>();
            foreach (var opt in options ?? Array.Empty<string>())
            {
                string t = opt?.TrimStart() ?? throw new ArgumentException("adapter option cannot be null");
                if (t.Length < 3 || t[0] != '-' || allowed.IndexOf(t[1]) < 0 || !char.IsWhiteSpace(t[2]))
                    throw new ArgumentException($"adapter option '{opt}' must start with one of {string.Join(", ", allowed.Select(c => "-" + c))} followed by a space.");
                mapped.Add("-" + char.ToLowerInvariant(t[1]) + t[2..]);
            }

            return BuildAdapterSpecs(Array.Empty<AdapterInput>(), mapped.ToArray(), adapterFiles);
        }

        var act = action?.Trim().ToLowerInvariant() switch
        {
            null or "" or "trim" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Trim,
            "none" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.None,
            "retain" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Retain,
            "mask" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Mask,
            "lowercase" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Lowercase,
            "crop" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterAction.Crop,
            _ => throw new ArgumentException("action must be 'trim', 'retain', 'mask', 'lowercase', 'crop' or 'none'.", nameof(action)),
        };
        (int, int)? Cutoffs(string? v)
        {
            if (string.IsNullOrWhiteSpace(v)) return null;
            var p = v.Split(',');
            if (p.Length > 2) throw new ArgumentException($"Quality cutoff '{v}' must be 'BACK' or 'FRONT,BACK'.");
            int I(string x) => int.Parse(x.Trim(), System.Globalization.CultureInfo.InvariantCulture);
            return p.Length == 1 ? (0, I(p[0])) : (I(p[0]), I(p[1]));
        }

        (int? First, int? Second) Lengths(string? v, string name)
        {
            if (string.IsNullOrWhiteSpace(v)) return (null, null);
            var p = v.Split(':');
            if (p.Length > 2) throw new ArgumentException($"{name} '{v}' must be 'LEN' or 'LEN1:LEN2'.");
            int? I(string x) => x.Trim().Length == 0 ? null : int.Parse(x.Trim(), System.Globalization.CultureInfo.InvariantCulture);
            if (p.Length == 1) return (I(p[0]), paired ? I(p[0]) : null);
            if (!paired) throw new ArgumentException("Two minimum or maximum lengths given for single-end data");
            return (I(p[0]), I(p[1]));
        }

        var (min1, min2) = Lengths(minLength, nameof(minLength));
        var (max1, max2) = Lengths(maxLength, nameof(maxLength));
        var options = new global::Seqeron.Genomics.Alignment.SequenceAssembler.CutadaptPipelineOptions
        {
            Adapters1 = Specs(adapters1, "agb"),
            Adapters2 = Specs(adapters2, "AGB"),
            ErrorRate = errorRate, MinOverlap = minOverlap, Times = times, Indels = indels, AdapterWildcards = adapterWildcards, ReadWildcards = readWildcards,
            Action = act, KmerHeuristic = kmerHeuristic, PairAdapters = pairAdapters, AdapterIndex = adapterIndex,
            Output = output, PairedOutput = pairedOutput, UntrimmedOutput = untrimmedOutput, UntrimmedPairedOutput = untrimmedPairedOutput,
            TooShortOutput = tooShortOutput, TooShortPairedOutput = tooShortPairedOutput, TooLongOutput = tooLongOutput, TooLongPairedOutput = tooLongPairedOutput,
            WriteInfo = infoFile, WriteRest = restFile, WriteWildcards = wildcardFile, Cutadapt44Scoring = cutadapt44Scoring,
            Cutadapt44Index = cutadapt44Index, ReverseComplement = revcomp, PolyA = polyA, Cutadapt44PolyA = cutadapt44PolyA, Prefix = prefix, Suffix = suffix, Rename = rename,
            GcContent = gcContent / 100.0,
            Length2 = length2, LengthTag = lengthTag, StripSuffixes = stripSuffix ?? Array.Empty<string>(), ZeroCap = zeroCap,
            MaxAverageErrorRate = maxAverageErrorRate, DiscardCasava = discardCasava, WriteInfoPaired = infoFilePaired,
            Cut1 = cut1 ?? Array.Empty<int>(), Cut2 = cut2 ?? Array.Empty<int>(), NextSeqTrim = nextSeqTrim,
            QualityCutoff1 = Cutoffs(qualityCutoff1),
            QualityCutoff2 = Cutoffs(qualityCutoff2),
            QualityBase = qualityBase, Length = length, TrimN = trimN,
            MinLength1 = min1, MinLength2 = min2, MaxLength1 = max1, MaxLength2 = max2, MaxN = maxN, MaxExpectedErrors = maxExpectedErrors,
            DiscardTrimmed = discardTrimmed, DiscardUntrimmed = discardUntrimmed,
            PairFilter = pairFilter?.Trim().ToLowerInvariant() switch
            {
                null or "" or "any" => global::Seqeron.Genomics.Alignment.SequenceAssembler.CutadaptPairFilter.Any,
                "both" => global::Seqeron.Genomics.Alignment.SequenceAssembler.CutadaptPairFilter.Both,
                "first" => global::Seqeron.Genomics.Alignment.SequenceAssembler.CutadaptPairFilter.First,
                _ => throw new ArgumentException("pairFilter must be 'any', 'both' or 'first'.", nameof(pairFilter)),
            },
        };
        string? reportKind = report?.Trim().ToLowerInvariant();
        if (reportKind is not (null or "" or "full" or "minimal" or "json"))
            throw new ArgumentException("report must be 'full', 'minimal' or 'json'.", nameof(report));
        var res = global::Seqeron.Genomics.Alignment.SequenceAssembler.RunCutadaptPipeline(in1, paired ? in2 : null, options);
        string? reportText = reportKind switch
        {
            "full" => res.Statistics.FullReport(),
            "minimal" => res.Statistics.MinimalReport(),
            "json" => res.Statistics.ToJson(),
            _ => null,
        };
        SequencingReadDto Dto(global::Seqeron.Genomics.Alignment.SequenceAssembler.SequencingRead r) => new(r.Name, r.Sequence, r.Quality);
        var c = res.Counts;
        var counts = new TrimReadPairsCounts(c.Input, c.Output, c.WithAdapter1, c.WithAdapter2, c.TooShort, c.TooLong, c.TooManyN, c.TooManyExpectedErrors, c.DiscardedTrimmed, c.DiscardedUntrimmed, c.TooHighAverageErrorRate, c.CasavaFiltered);
        var files = res.Files.Count == 0 ? null : res.Files.Select(f => new CutadaptFileDto(f.Key, f.Value.Select(Dto).ToArray())).ToArray();
        TrimReadPairsResult Result(SequencingReadDto[] out1, SequencingReadDto[]? out2) => new(out1, out2, counts, files, res.InfoText, res.RestText, res.WildcardText, reportText, res.PairedInfoText);
        if (interleaved)
        {
            var merged = global::Seqeron.Genomics.Alignment.SequenceAssembler.InterleaveReads(res.Reads.Select(x => x.Read1).ToList(), res.Reads.Select(x => x.Read2!.Value).ToList());
            return Result(merged.Select(Dto).ToArray(), null);
        }

        return Result(res.Reads.Select(x => Dto(x.Read1)).ToArray(), paired ? res.Reads.Select(x => Dto(x.Read2!.Value)).ToArray() : null);
    }

    private static List<global::Seqeron.Genomics.Alignment.SequenceAssembler.IAdapterSpec> BuildAdapterSpecs(
        AdapterInput[] adapters, string[]? cutadaptAdapters, AdapterFileInput[]? adapterFiles)
    {
        var specs = new List<global::Seqeron.Genomics.Alignment.SequenceAssembler.IAdapterSpec>(adapters.Length);
        foreach (var a in adapters)
        {
            if (a is null || a.Sequence is null)
                throw new ArgumentException("Adapter sequence cannot be null", nameof(adapters));
            var type = a.Type?.Trim().ToLowerInvariant() switch
            {
                null or "" or "back" or "3prime" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.Back,
                "front" or "5prime" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.Front,
                "anywhere" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.Anywhere,
                "noninternal_back" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.NonInternalBack,
                "noninternal_front" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.NonInternalFront,
                "anchored_back" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.AnchoredBack,
                "anchored_front" => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterType.AnchoredFront,
                _ => throw new ArgumentException($"Unknown adapter type '{a.Type}'.", nameof(adapters)),
            };
            specs.Add(new global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterSpec(a.Sequence, type, a.ErrorRate, a.MinOverlap, a.Rightmost,
                a.Name, a.Indels, a.Anywhere));
        }

        if (cutadaptAdapters is not null)
        {
            var files = (adapterFiles ?? Array.Empty<AdapterFileInput>()).ToDictionary(f => f.Path, f => f.Content, StringComparer.Ordinal);
            foreach (var option in cutadaptAdapters)
            {
                if (option is null)
                    throw new ArgumentException("cutadaptAdapters entry cannot be null", nameof(cutadaptAdapters));
                string trimmedOption = option.TrimStart();
                var kind = trimmedOption.Length > 2 && trimmedOption[0] == '-' && char.IsWhiteSpace(trimmedOption[2])
                    ? trimmedOption[1] switch
                    {
                        'a' => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterOption.Back,
                        'g' => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterOption.Front,
                        'b' => global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterOption.Anywhere,
                        _ => throw new ArgumentException($"cutadaptAdapters entry '{option}' must start with -a, -g or -b.", nameof(cutadaptAdapters)),
                    }
                    : throw new ArgumentException($"cutadaptAdapters entry '{option}' must start with -a, -g or -b followed by a space.", nameof(cutadaptAdapters));
                specs.AddRange(global::Seqeron.Genomics.Alignment.SequenceAssembler.ParseAdapters(trimmedOption[3..].Trim(), kind,
                    path => files.TryGetValue(path, out var text) ? text : throw new ArgumentException($"adapter file '{path}' not given in adapterFiles.")));
            }
        }
        return specs;
    }

    private static AdapterMatchDto ToMatchDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AdapterMatch m)
        => new(m.AdapterIndex, m.Type.ToString(), m.Removed5Prime, m.ReadStart, m.ReadStop, m.AdapterStart, m.AdapterStop, m.Score, m.Errors,
            m.Parts?.Select(ToMatchDto).ToArray());

    private static byte[] ToPhredBytes(int[] phredScores)
    {
        if (phredScores is null)
            throw new ArgumentException("Phred scores cannot be null", nameof(phredScores));
        var bytes = new byte[phredScores.Length];
        for (int i = 0; i < bytes.Length; i++)
        {
            if (phredScores[i] is < 0 or > 255)
                throw new ArgumentException($"phredScores[{i}] must be in [0, 255].", nameof(phredScores));
            bytes[i] = (byte)phredScores[i];
        }
        return bytes;
    }

    [McpServerTool(Name = "build_de_bruijn_graph", Title = "Assembly — Build de Bruijn Graph (k-mer overlap graph)", ReadOnly = true)]
    [Description("The textbook de Bruijn graph of the reads (Compeau & Pevzner; Langmead): one edge per k-mer of every read from its (k-1)-mer prefix to its (k-1)-mer suffix, multiedges kept (a repeated k-mer adds a repeated successor), single strand. Returns the out-adjacency list; feed it to find_maximal_non_branching_paths. (assemble_de_bruijn builds its own graph with the Velvet double-strand rules and cleaning.)")]
    public static DeBruijnGraphResult BuildDeBruijnGraph(
        [Description("Input sequence reads.")] string[] reads,
        [Description("k-mer length k (>= 2); nodes are (k-1)-mers.")] int k)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));

        var graph = global::Seqeron.Genomics.Alignment.SequenceAssembler.BuildDeBruijnGraph(reads, k);
        return new DeBruijnGraphResult(graph.Select(kv => new DeBruijnNodeDto(kv.Key, kv.Value.ToArray())).ToArray());
    }

    [McpServerTool(Name = "find_maximal_non_branching_paths", Title = "Assembly — Maximal Non-Branching Paths (unitigs)", ReadOnly = true)]
    [Description("Maximal non-branching paths of a directed graph (Compeau & Pevzner MaximalNonBranchingPaths, Rosalind BA3M): every path whose inner nodes have in-degree 1 and out-degree 1 and that starts and ends at a node that does not (a 1-in-1-out node can only be inner), plus every isolated cycle of 1-in-1-out nodes (reported starting and ending at its ordinally smallest node). Parallel edges are separate paths; every edge lies on exactly one path. Start nodes are taken in ordinal order, their edges in the stored order, followed by the isolated cycles. Each path is a node list of at least two nodes.")]
    public static NonBranchingPathsResult FindMaximalNonBranchingPaths(
        [Description("Out-adjacency list {node, successors[]} (e.g. from build_de_bruijn_graph); nodes that appear only as successors are included automatically; a node may be listed once.")] DeBruijnNodeDto[] graph)
    {
        if (graph is null)
            throw new ArgumentException("Graph cannot be null", nameof(graph));

        var adjacency = new Dictionary<string, List<string>>(graph.Length, StringComparer.Ordinal);
        for (int i = 0; i < graph.Length; i++)
        {
            var node = graph[i];
            if (node is null || node.Node is null)
                throw new ArgumentException($"graph[{i}] must have a node name.", nameof(graph));
            if (!adjacency.TryAdd(node.Node, new List<string>(node.Successors ?? Array.Empty<string>())))
                throw new ArgumentException($"Node '{node.Node}' is listed more than once.", nameof(graph));
        }

        var paths = global::Seqeron.Genomics.Alignment.SequenceAssembler.FindMaximalNonBranchingPaths(adjacency);
        return new NonBranchingPathsResult(paths.Select(p => p.ToArray()).ToArray());
    }

    [McpServerTool(Name = "kmer_multiplicity_histogram", Title = "Reads — k-mer Multiplicity Histogram (Musket)", ReadOnly = true)]
    [Description("Musket's k-mer multiplicity histogram (main.cpp stage 4, excludeunique): element m (2 <= m < length) = number of distinct (canonical) k-mers occurring exactly m times (m >= 511 pooled into the last bin of a 512-bin table); singletons are not tabulated (elements 0 and 1 are 0) and the top multiplicity bin is dropped as in Musket; the length is min(maximum multiplicity, 512), 1 when no k-mer repeats. Non-ACGT symbols are read as A. The input of estimate_kmer_cutoff and the basis of the default cut-off of error_correct_reads.")]
    public static KmerHistogramResult KmerMultiplicityHistogram(
        [Description("Input reads.")] string[] reads,
        [Description("k-mer length k (>= 1; default 21, Musket).")] int kmerSize = 21,
        [Description("Count each k-mer with its reverse complement (Musket; default true); false = forward strand only.")] bool canonical = true)
    {
        if (reads is null)
            throw new ArgumentException("Reads cannot be null", nameof(reads));

        return new KmerHistogramResult(global::Seqeron.Genomics.Alignment.SequenceAssembler
            .BuildKmerMultiplicityHistogram(reads, kmerSize, canonical).ToArray());
    }

    [McpServerTool(Name = "estimate_kmer_cutoff", Title = "Reads — Trusted k-mer Cut-off (Musket valley)", ReadOnly = true)]
    [Description("Musket's default trusted k-mer cut-off (-minmulti -1): the multiplicity at the valley of the k-mer multiplicity histogram, always >= 3 (a histogram shorter than 3 yields 3). Give either the reads (histogram built as kmer_multiplicity_histogram with kmerSize / canonical) or a precomputed kmerHistogram, not both. This is the value error_correct_reads uses when minKmerFrequency is omitted.")]
    public static KmerCutoffResult EstimateKmerCutoff(
        [Description("Input reads (exclusive with kmerHistogram).")] string[]? reads = null,
        [Description("k-mer length k with reads (>= 1; default 21).")] int kmerSize = 21,
        [Description("Count each k-mer with its reverse complement with reads (default true).")] bool canonical = true,
        [Description("Precomputed multiplicity histogram (element m = number of k-mers occurring m times; exclusive with reads).")] long[]? kmerHistogram = null)
    {
        if ((reads is null) == (kmerHistogram is null))
            throw new ArgumentException("Give exactly one of reads and kmerHistogram.", nameof(reads));

        int cutoff = reads is not null
            ? global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateKmerCutoff(reads, kmerSize, canonical)
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.EstimateKmerCutoff(kmerHistogram!);
        return new KmerCutoffResult(cutoff);
    }

    [McpServerTool(Name = "protein_local_align", Title = "Protein — Local Alignment with Affine Gaps (BLOSUM62 Smith-Waterman-Gotoh)", ReadOnly = true)]
    [Description("Exhaustive local protein alignment (Smith-Waterman-Gotoh) with the NCBI BLOSUM62 matrix and BLAST's affine gap model (a gap of k residues costs gapOpen + k*gapExtend; BLAST existence 11 / extension 1 = 12 for one residue). Returns the best local alignment: raw score, 0-based inclusive coordinates in query and subject, identities, positives and alignment columns.")]
    public static ProteinLocalAlignResult ProteinLocalAlign(
        [Description("Query protein (amino-acid letters).")] string query,
        [Description("Subject protein.")] string subject,
        [Description("Gap existence cost (default 11, BLAST+ BLOSUM62).")] int gapOpen = global::Seqeron.Genomics.Alignment.ProteinAligner.DefaultGapOpen,
        [Description("Gap extension cost per gap residue (default 1).")] int gapExtend = global::Seqeron.Genomics.Alignment.ProteinAligner.DefaultGapExtend)
    {
        if (query is null)
            throw new ArgumentException("Query cannot be null", nameof(query));
        if (subject is null)
            throw new ArgumentException("Subject cannot be null", nameof(subject));
        var a = global::Seqeron.Genomics.Alignment.ProteinAligner.LocalAlignAffine(query, subject, gapOpen, gapExtend);
        return new ProteinLocalAlignResult(a.Score, a.QueryStart, a.QueryEnd, a.SubjectStart, a.SubjectEnd, a.Identities, a.Positives, a.Columns, a.Identity);
    }

    [McpServerTool(Name = "blast_evalue", Title = "BLAST — Protein Bit Score and E-value (BLOSUM62 Karlin-Altschul / Spouge)", ReadOnly = true)]
    [Description("NCBI BLAST statistics of a gapped BLOSUM62 protein alignment score (blast_stat.c): the tabulated Karlin-Altschul parameters lambda, K, H, alpha, beta for the gap costs (BLAST+ default 11/1: 0.267, 0.041, 0.14, 1.9, -30), the bit score (lambda*S - ln K)/ln 2, the BLAST length adjustment and the E-value K*m'*n'*exp(-lambda*S) with effective lengths m' = m - l, n' = max(n - N*l, 1). With subjectLength also the BLAST+ 2.x Spouge finite-size-corrected E-value (BLAST_SpougeStoE) scaled to the database by databaseLength/subjectLength (translated subjects: databaseLength = nucleotides / 3, subjectLength = translated frame length). Gap costs outside the NCBI table are rejected.")]
    public static BlastEvalueResult BlastEvalue(
        [Description("Raw alignment score S.")] double rawScore,
        [Description("Query length m in residues (>= 1).")] long queryLength,
        [Description("Total database length n in residues (>= 1).")] long databaseLength,
        [Description("Number of database sequences N (>= 1, default 1).")] long databaseSequences = 1,
        [Description("Length of the subject (translated frame) for the Spouge E-value; omitted = no Spouge E-value.")] long? subjectLength = null,
        [Description("Gap existence cost (default 11).")] int gapOpen = 11,
        [Description("Gap extension cost (default 1).")] int gapExtend = 1)
    {
        var p = global::Seqeron.Genomics.Alignment.BlastStatistics.GetBlosum62GappedParameters(gapOpen, gapExtend);
        double e = global::Seqeron.Genomics.Alignment.BlastStatistics.EValue(rawScore, p, queryLength, databaseLength, databaseSequences);
        int ell = global::Seqeron.Genomics.Alignment.BlastStatistics.ComputeLengthAdjustment(p, queryLength, databaseLength, databaseSequences);
        double? spouge = null;
        if (subjectLength is { } n)
        {
            if (n < 1)
                throw new ArgumentOutOfRangeException(nameof(subjectLength), "Subject length must be at least 1.");
            spouge = global::Seqeron.Genomics.Alignment.BlastStatistics.SpougeEValue(
                rawScore, global::Seqeron.Genomics.Alignment.BlastStatistics.GetBlosum62SpougeParameters(gapOpen, gapExtend), queryLength, n, databaseLength);
        }
        return new BlastEvalueResult(p.Lambda, p.K, p.H, p.Alpha, p.Beta,
            global::Seqeron.Genomics.Alignment.BlastStatistics.BitScore(rawScore, p), ell, e, spouge);
    }

    [McpServerTool(Name = "blast_karlin_p_to_e", Title = "BLAST — P-value to E-value (BLAST_KarlinPtoE)", ReadOnly = true)]
    [Description("BLAST_KarlinPtoE (ncbi_math / blast_stat.c): E = -ln(1 - p), computed with the BLAST_Log1p series so tiny p keep their precision (p = 1 gives INT4_MAX = 2147483647; p outside [0, 1] gives INT4_MIN = -2147483648, as BLAST). The sum-statistics conversion of blast_sum_statistics.")]
    public static KarlinPToEResult BlastKarlinPToE(
        [Description("P-value in [0, 1].")] double p)
        => new(global::Seqeron.Genomics.Alignment.BlastSumStatistics.KarlinPtoE(p));

    [McpServerTool(Name = "mate_edge_length", Title = "Assembly — Mate-Edge Length (Huson et al. 2002)", ReadOnly = true)]
    [Description("Length of the mate-edge of one mate pair (Huson, Reinert & Myers 2002, section 2.2): l(e) = m - (l(B) - p1(f)) - p1(g), where m is the library mean insert, l(B) the length of the contig holding the first mate f, p1(f) its position in that contig and p1(g) the position of the second mate g in the next contig (positions 1-based, 1..length). The per-pair input of bundle_mate_edges.")]
    public static MateEdgeLengthResult MateEdgeLength(
        [Description("Library mean mate-pair distance m.")] double insertMean,
        [Description("Length l(B) of the contig that contains the first mate (>= 1).")] int contigLength,
        [Description("Position p1(f) of the first mate in its contig (1..contigLength).")] int p1F,
        [Description("Position p1(g) of the second mate in the second contig (>= 1).")] int p1G)
    {
        return new MateEdgeLengthResult(global::Seqeron.Genomics.Alignment.SequenceAssembler.MateEdgeLength(
            insertMean, contigLength, p1F, p1G));
    }

    [McpServerTool(Name = "transitive_reduce_links", Title = "Assembly — Transitive Reduction of Scaffold Links (Huson et al. 2002)", ReadOnly = true)]
    [Description("Transitive reduction of bundled scaffold links (Huson, Reinert & Myers 2002, section 2.3): edges are tried longest first (ties: input order); an edge is removed when a path of at most maxMateEdges mate-edges through other contigs implies it within c standard deviations (the link's stdDev = sigma(e)), and its weight is added to the links of that path. Surviving links keep their input order. scaffold_contigs applies this itself with transitiveReduction = true.")]
    public static ScaffoldLinksResult TransitiveReduceLinks(
        [Description("Contig lengths (the contig-edge lengths).")] int[] contigLengths,
        [Description("Bundled links {contig1, contig2, gapSize, contig1Reversed?, contig2Reversed?, weight?, stdDev?}.")] ContigLinkInput[] links,
        [Description("The constant C of section 2.3, finite and >= 0 (default 3).")] double c = 3.0,
        [Description("Maximum number of mate-edges in a reduction path (>= 2, default 5).")] int maxMateEdges = 5)
    {
        if (contigLengths is null)
            throw new ArgumentException("Contig lengths cannot be null", nameof(contigLengths));
        if (links is null)
            throw new ArgumentException("Links cannot be null", nameof(links));
        if (!(c >= 0) || double.IsInfinity(c))
            throw new ArgumentException("c must be finite and >= 0.", nameof(c));
        if (maxMateEdges < 2)
            throw new ArgumentException("maxMateEdges must be >= 2.", nameof(maxMateEdges));

        var reduced = global::Seqeron.Genomics.Alignment.SequenceAssembler.TransitiveReduceLinks(
            contigLengths,
            links.Select(l => new global::Seqeron.Genomics.Alignment.SequenceAssembler.ScaffoldLink(
                l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight, l.StdDev)).ToList(),
            c, maxMateEdges);
        return new ScaffoldLinksResult(reduced.Select(l =>
            new ContigLinkInput(l.Contig1, l.Contig2, l.GapSize, l.Contig1Reversed, l.Contig2Reversed, l.Weight, l.StdDev)).ToArray());
    }

    [McpServerTool(Name = "bowtie_mapq2", Title = "Reads — Bowtie 2 Mapping Quality (BowtieMapq2)", ReadOnly = true)]
    [Description("Bowtie 2 mapping quality of an unpaired end-to-end alignment (BowtieMapq2, unique.h, the default --mapq-v 2) from its best score and the best score of any other alignment of the read, with the default minimum valid score L,-0.6,-0.6 (BowtieMinScore = (long)(-0.6 + -0.6 L), e.g. -30 for L = 50). Without a second-best alignment MAPQ is 42/40/24/23/8/3/0 by how close the best score is to perfect (0); with one, the gap between the two scores selects the row (an equal-best tie gives 1 or 0). This is the MAPQ calculate_coverage's minMapq filter uses.")]
    public static BowtieMapqResult BowtieMapq2(
        [Description("Score of the reported (best) alignment (<= 0 in end-to-end mode).")] int bestScore,
        [Description("Score of the best other alignment of the read; omit when none was found.")] int? secondBestScore,
        [Description("Read length (>= 0).")] int readLength)
    {
        if (readLength < 0)
            throw new ArgumentException("Read length cannot be negative", nameof(readLength));

        return new BowtieMapqResult(
            global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieMapq2(bestScore, secondBestScore, readLength),
            global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieMinScore(readLength));
    }

    [McpServerTool(Name = "bowtie_min_score", Title = "Reads — Bowtie 2 Minimum Valid Score", ReadOnly = true)]
    [Description("Bowtie 2 minimum valid alignment score of a read of the given length: the --score-min function evaluated at the read length and truncated toward zero as Bowtie 2's setupMinScores/scoreMin.f<TAlScore> does. Default end-to-end L,-0.6,-0.6 gives (long)(-0.6 + -0.6 * L), e.g. -30 for L = 50; scoreMin 'T,constant,coefficient' with T = C (constant), L (linear), S (sqrt) or G (natural log) selects another function, e.g. 'G,20,8' (the local default).")]
    public static BowtieMinScoreResult BowtieMinScore(
        [Description("Read length (>= 0).")] int readLength,
        [Description("--score-min function 'T,constant,coefficient' (T = C/L/S/G); omit for the end-to-end default L,-0.6,-0.6.")] string? scoreMin = null)
    {
        if (readLength < 0)
            throw new ArgumentException("Read length cannot be negative", nameof(readLength));
        if (scoreMin is null)
            return new BowtieMinScoreResult(global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieMinScore(readLength));
        var f = global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction.Parse(scoreMin);
        return new BowtieMinScoreResult((int)f.Truncate(readLength));
    }

    [McpServerTool(Name = "align_read", Title = "Reads — Align One Read (Bowtie 2 model)", ReadOnly = true)]
    [Description("Places one read on a reference with the gapped Bowtie 2 model of calculate_coverage (the Bowtie 2 heuristic search by default since R21b; heuristic = false or placementMode 'exhaustive' selects the exhaustive DP within pigeonhole seed windows): the primary alignment with its 0-based reference position and exclusive end, strand, SAM CIGAR (S local mode, M, I = reference gap, D = read gap; reference orientation), Bowtie 2 alignment score, the score of the best alignment sharing no cell with it (secondBestScore, absent when none), the BowtieMapq2 mapping quality and the number of matching columns. aligned = false when no alignment reaches the minimum score. placementMode 'end-to-end' (default) or 'local' (soft clipping, --ma 2); the quality string sets the quality-aware mismatch penalty (--mp 6,2).")]
    public static AlignReadResult AlignRead(
        [Description("Reference sequence.")] string reference,
        [Description("Read sequence.")] string read,
        [Description("Also align the read's reverse complement (default true; false = Bowtie 2 --norc).")] bool includeReverseComplement = true,
        [Description("Optional FASTQ quality string of the read (same length) setting the mismatch penalty.")] string? quality = null,
        [Description("ASCII offset of quality: 33 (default) or 64; any value in [33, 126].")] int phredOffset = 33,
        [Description("Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local); 'exhaustive' / 'exhaustive-local' = the exhaustive model.")] string placementMode = "end-to-end",
        [Description("--rdg constant, read gap (deletion) open penalty (default 5; a gap of n columns costs open + n*extend).")] int readGapOpen = 5,
        [Description("--rdg linear term per deleted reference base (default 3).")] int readGapExtend = 3,
        [Description("--rfg constant, reference gap (insertion) open penalty (default 5).")] int refGapOpen = 5,
        [Description("--rfg linear term per inserted read base (default 3).")] int refGapExtend = 3,
        [Description("--mp maximum mismatch penalty (default 6).")] int maxMismatchPenalty = 6,
        [Description("--mp minimum mismatch penalty (default 2).")] int minMismatchPenalty = 2,
        [Description("--np penalty of a column with an N (default 1).")] int nPenalty = 1,
        [Description("--gbar, no gap within this many read positions of either read end (default 4, >= 1).")] int gapBarrier = 4,
        [Description("--ma match bonus (local only; default 2). Omit for the mode default.")] int? matchBonus = null,
        [Description("--score-min function 'T,constant,coefficient', e.g. 'L,-0.6,-0.6' (end-to-end default) or 'G,20,8' (local default); omit for the mode default.")] string? scoreMin = null,
        [Description("--n-ceil fraction of the read length (default 0.15). Omit for the default.")] double? nCeilFraction = null,
        [Description("Use the Bowtie 2 heuristic search (exact/1-mismatch end-to-end hits, -L/-i seeds, -D/-R extension, deterministic RandomSource, AlnSetSumm second best) (default true since R21b); false = the exhaustive placement (pigeonhole-window DP, no heuristic parameters apply). Works for placementMode 'end-to-end' and 'local' (local: SSE local DP candidates with domination, soft trimming, -L 20 -i S,1,0.75, perfect = ma*length).")] bool heuristic = true,
        [Description("Read name for the per-read random seed (genRandSeed, the part before '/'); heuristic only (default empty).")] string? readName = null,
        [Description("-L seed length 1..32 (heuristic; omit for the mode preset: 22 end-to-end, 20 local).")] int? seedLength = null,
        [Description("-D consecutive failed extensions before giving up (heuristic; omit for the preset value, 15 for the default sensitive preset).")] int? failStreak = null,
        [Description("-R re-seed rounds (heuristic; omit for the preset value, 2 for the default sensitive preset).")] int? reseeds = null,
        [Description("--seed global random seed (heuristic; default 0).")] long globalSeed = 0,
        [Description("-i S,1,C coefficient of the seed interval (heuristic; omit for the mode preset: 1.15 end-to-end, 0.75 local).")] double? seedIntervalCoefficient = null,
        [Description("--n-ceil function as bt2_search.cpp reads it: three tokens 'T,constant,coefficient' with T = C/L/S/G; with one or two tokens 'L,' is always prepended ('3' = L,3,0.15; '0,0.15' = L,0,0.15; 'C,5' = L,C,5 = constant 0 because the token C is not a number, coefficient 5); unspecified parts default to constant 0, coefficient 0.15; the N ceiling of a read of length x is min(trunc(max(0, c + k*g(x))), x). Overrides nCeilFraction; omit for L,0,nCeilFraction.")] string? nCeil = null,
        [Description("--ignore-quals: every mismatch costs the maximum mismatch penalty whatever the base quality (default false).")] bool ignoreQuals = false,
        [Description("--cp-min (cminlen, heuristic; default 2000): reads of at least this many bases use the checkpointed fill and the mini-fill backtrace (aligner_bt.cpp) instead of the full-matrix backtrace; int.MaxValue disables it.")] int checkpointMinLength = 2000,
        [Description("--cp-ival (cpow2, heuristic; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16.")] int checkpointPow2 = 4,
        [Description("--tri (doTri, heuristic; default false): triangular instead of square mini-fills in the checkpointed backtrace.")] bool checkpointTriangles = false,
        [Description("Bowtie 2 preset (heuristic): 'very-fast', 'fast', 'sensitive' (default), 'very-sensitive', each also with the '-local' suffix (--very-fast-local ...); a preset without the suffix is mapped to its -local form when placementMode is 'local' (as --very-fast --local). Sets -D, -R, -L and -i; explicit seedLength / failStreak / reseeds / seedInterval override it.")] string? preset = null,
        [Description("-i as a Bowtie 2 function 'T,constant,coefficient' (T = C/L/S/G; missing parts keep the preset's values), e.g. 'C,6', 'L,3,0.1', 'S,1,0.5' (heuristic). Overrides seedIntervalCoefficient.")] string? seedInterval = null,
        [Description("--nofw (heuristic): do not align the forward strand of the read (includeReverseComplement = false is --norc).")] bool noForward = false,
        [Description("-N seed mismatches 0 (default) or 1 (heuristic): half-and-half one-mismatch seeds (Seed::oneMmSeeds).")] int seedMismatches = 0,
        [Description("--dpad maximum gaps either side of the seed diagonal in the DP rectangle (heuristic; omit for 15).")] int? dpad = null,
        [Description("-k report up to this many alignments (heuristic; the result is the primary alignment: -k switches the -M score tightening off and returns MAPQ 255 when no second alignment exists; use align_read_multi for all records). Omit for the default -M mode.")] int? reportLimit = null,
        [Description("-a report all alignments (heuristic; the result is the primary alignment; see align_read_multi).")] bool reportAll = false,
        [Description("false = --no-exact-upfront (heuristic): skip the exact end-to-end sweep (default true).")] bool exactUpFront = true,
        [Description("false = --no-1mm-upfront (heuristic): skip the one-mismatch end-to-end search (default true).")] bool oneMismatchUpFront = true)
    {
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (read is null)
            throw new ArgumentException("Read cannot be null", nameof(read));
        var placement = BuildPlacement(placementMode, readGapOpen, readGapExtend, refGapOpen, refGapExtend, maxMismatchPenalty,
            minMismatchPenalty, nPenalty, gapBarrier, matchBonus, scoreMin, false, nCeilFraction, nCeil, ignoreQuals)!;
        if (heuristic && !placement.ExhaustiveSearch)
            placement = placement with
            {
                Heuristic = BuildHeuristic(seedLength, failStreak, reseeds, globalSeed, seedIntervalCoefficient, checkpointMinLength, checkpointPow2, checkpointTriangles,
                    preset, seedInterval, noForward, placement.Mode == global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local,
                    seedMismatches, reportLimit, reportAll, dpad, exactUpFront, oneMismatchUpFront),
            };
        else if (placement.Mode != global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Ungapped)
            placement = placement with { ExhaustiveSearch = true };
        var a = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignRead(
            reference, read, placement, includeReverseComplement, quality, phredOffset, readName);
        return a is { } r
            ? new AlignReadResult(true, r.Position, r.ReferenceEnd, r.Reverse, r.Cigar, r.Score, r.SecondBestScore, r.Mapq, r.Matches)
            : new AlignReadResult(false, 0, 0, false, null, 0, null, 0, 0);
    }

    [McpServerTool(Name = "align_reads", Title = "Reads — Align Many Reads to One Reference (Bowtie 2 model)", ReadOnly = true)]
    [Description("Indexes the reference once (the role of bowtie2-build) and aligns every read with the Bowtie 2 heuristic search: each result equals align_read for the same reference, read, quality and name. Results are in input order (aligned = false for an unaligned read). Use align_read for the gap / penalty switches.")]
    public static AlignReadsResult AlignReads(
        [Description("Reference sequence.")] string reference,
        [Description("Read sequences.")] string[] reads,
        [Description("FASTQ quality strings, one per read (optional).")] string[]? qualities = null,
        [Description("Read names, one per read (optional; part of the per-read random seed).")] string[]? readNames = null,
        [Description("Also align the reverse complements (default true; false = --norc).")] bool includeReverseComplement = true,
        [Description("ASCII offset of the qualities (default 33).")] int phredOffset = 33,
        [Description("'end-to-end' (default) or 'local' (--local).")] string placementMode = "end-to-end",
        [Description("Preset: very-fast, fast, sensitive (default), very-sensitive, optionally with -local.")] string? preset = null,
        [Description("--seed global random seed (default 0).")] long globalSeed = 0,
        [Description("--nofw: do not align the forward strand.")] bool noForward = false)
    {
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (reads is null || reads.Any(r => r is null))
            throw new ArgumentException("Reads cannot be null", nameof(reads));
        var placement = BuildPlacement(placementMode, 5, 3, 5, 3, 6, 2, 1, 4, null, null, false, null, null, false)!;
        if (placement.ExhaustiveSearch || placement.Mode == global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Ungapped)
            throw new ArgumentException("placementMode must be 'end-to-end' or 'local'.", nameof(placementMode));
        placement = placement with
        {
            Heuristic = BuildHeuristic(null, null, null, globalSeed, preset: preset, noForward: noForward,
                local: placement.Mode == global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local),
        };
        var index = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2ReferenceIndex(reference);
        var alignments = index.AlignReads(reads, placement, includeReverseComplement, qualities, readNames, phredOffset);
        return new AlignReadsResult(alignments.Select(a => a is { } r
            ? new AlignReadResult(true, r.Position, r.ReferenceEnd, r.Reverse, r.Cigar, r.Score, r.SecondBestScore, r.Mapq, r.Matches)
            : new AlignReadResult(false, 0, 0, false, null, 0, null, 0, 0)).ToArray(), alignments.Count(a => a is not null));
    }

    public sealed record AlignReadsResult(AlignReadResult[] Alignments, int Aligned);

    private static global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions BuildHeuristic(int? seedLength, int? failStreak, int? reseeds, long globalSeed, double? intervalCoefficient = null,
        int checkpointMinLength = 2000, int checkpointPow2 = 4, bool checkpointTriangles = false, string? preset = null, string? seedInterval = null, bool noForward = false, bool local = false,
        int seedMismatches = 0, int? reportLimit = null, bool reportAll = false, int? dpad = null, bool exactUpFront = true, bool oneMismatchUpFront = true)
    {
        if (globalSeed is < 0 or > uint.MaxValue)
            throw new ArgumentException("globalSeed must be within [0, 4294967295].", nameof(globalSeed));
        // a preset gives -D / -R / -L / -i (presets.cpp); without one the default is the sensitive preset of the mode, whose -L / -i coefficient stay null = the mode preset
        var basis = preset is null ? new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions()
            : global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions.Preset(preset, local);
        return basis with
        {
            SeedLength = seedLength ?? basis.SeedLength,
            IntervalCoefficient = intervalCoefficient ?? basis.IntervalCoefficient,
            IntervalFunction = seedInterval is null ? null : global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions.ParseInterval(seedInterval, local),
            FailStreak = failStreak ?? basis.FailStreak,
            Rounds = reseeds ?? basis.Rounds,
            GlobalSeed = (uint)globalSeed,
            CheckpointMinLength = checkpointMinLength,
            CheckpointPow2 = checkpointPow2,
            CheckpointTriangles = checkpointTriangles,
            NoForward = noForward,
            SeedMismatches = seedMismatches,
            ReportLimit = reportAll ? null : reportLimit,
            ReportAll = reportAll,
            MaxHalf = dpad ?? basis.MaxHalf,
            ExactUpFront = exactUpFront,
            OneMismatchUpFront = oneMismatchUpFront,
        };
    }

    [McpServerTool(Name = "align_read_multi", Title = "Reads — Align One Read, All Reported Alignments (Bowtie 2 -k / -a)", ReadOnly = true)]
    [Description("Aligns one read with the Bowtie 2 heuristic search and returns every SAM record Bowtie 2 2.5.2 reports for it, in SAM order. reportLimit = -k N (up to N alignments, the search stops at the N-th and the -M score tightening is off) or reportAll = -a (all alignments found, effort limits removed); with neither the default -M mode returns the single primary record. The records are ordered by descending score with equal-score streaks shuffled by the read's random stream (selectByScore); the first record is primary (flag 0 / 16), the others carry flag +256 and MAPQ 255. Per record: alignment score (AS:i), the score of the second-ranked alignment of the read (XS:i, the same on every record), MAPQ (BowtieMapq2 for the primary; 255 under -k / -a when the read has a single alignment), XN:i (ambiguous reference characters under the alignment), XM / XO / XG / NM, MD:Z and the per-read random seed (ZS:i of --show-rand-seed). seedMismatches = -N 0 / 1. aligned = false (empty list) when the read has no valid alignment. Single-end only. Compared field by field with the real bowtie2 2.5.2 (-p 1) on the frozen corpus of the R19b oracle (k / a, -N 1, --dpad, --gbar, --no-exact-upfront / --no-1mm-upfront).")]
    public static AlignReadMultiResult AlignReadMulti(
        [Description("Reference sequence (one record).")] string reference,
        [Description("Read sequence.")] string read,
        [Description("Also align the read's reverse complement (default true; false = --norc).")] bool includeReverseComplement = true,
        [Description("Optional FASTQ quality string of the read (same length).")] string? quality = null,
        [Description("ASCII offset of quality: 33 (default) or 64.")] int phredOffset = 33,
        [Description("Read name for the per-read random seed (part before '/').")] string? readName = null,
        [Description("-k: report up to this many alignments (>= 1). Omit for the default -M mode.")] int? reportLimit = null,
        [Description("-a: report all alignments (overrides reportLimit).")] bool reportAll = false,
        [Description("-N seed mismatches, 0 (default) or 1.")] int seedMismatches = 0,
        [Description("--dpad (omit for 15).")] int? dpad = null,
        [Description("Placement model: 'end-to-end' (default) or 'local' (--local).")] string placementMode = "end-to-end",
        [Description("--rdg open penalty (default 5).")] int readGapOpen = 5,
        [Description("--rdg extension (default 3).")] int readGapExtend = 3,
        [Description("--rfg open penalty (default 5).")] int refGapOpen = 5,
        [Description("--rfg extension (default 3).")] int refGapExtend = 3,
        [Description("--mp maximum mismatch penalty (default 6).")] int maxMismatchPenalty = 6,
        [Description("--mp minimum mismatch penalty (default 2).")] int minMismatchPenalty = 2,
        [Description("--np (default 1).")] int nPenalty = 1,
        [Description("--gbar (default 4).")] int gapBarrier = 4,
        [Description("--ma (local only; default 2).")] int? matchBonus = null,
        [Description("--score-min function 'T,constant,coefficient'; omit for the mode default.")] string? scoreMin = null,
        [Description("--n-ceil function (see align_read); omit for L,0,0.15.")] string? nCeil = null,
        [Description("--ignore-quals (default false).")] bool ignoreQuals = false,
        [Description("-L seed length 1..32 (omit for the preset).")] int? seedLength = null,
        [Description("-D (omit for the preset).")] int? failStreak = null,
        [Description("-R (omit for the preset).")] int? reseeds = null,
        [Description("--seed global random seed (default 0).")] long globalSeed = 0,
        [Description("Bowtie 2 preset ('very-fast' .. 'very-sensitive', optionally with the -local suffix).")] string? preset = null,
        [Description("-i as a function 'T,constant,coefficient'.")] string? seedInterval = null,
        [Description("--nofw (default false).")] bool noForward = false,
        [Description("false = --no-exact-upfront (default true).")] bool exactUpFront = true,
        [Description("false = --no-1mm-upfront (default true).")] bool oneMismatchUpFront = true)
    {
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (read is null)
            throw new ArgumentException("Read cannot be null", nameof(read));
        var placement = BuildPlacement(placementMode, readGapOpen, readGapExtend, refGapOpen, refGapExtend, maxMismatchPenalty,
            minMismatchPenalty, nPenalty, gapBarrier, matchBonus, scoreMin, false, null, nCeil, ignoreQuals)!;
        placement = placement with
        {
            Heuristic = BuildHeuristic(seedLength, failStreak, reseeds, globalSeed, null, 2000, 4, false, preset, seedInterval, noForward,
                placement.Mode == global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local, seedMismatches, reportLimit, reportAll, dpad, exactUpFront, oneMismatchUpFront),
        };
        var all = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignReadMulti(reference, read, placement, includeReverseComplement, quality, phredOffset, readName);
        return new AlignReadMultiResult(all.Count > 0, all.Select(a => new ReportedAlignmentDto(a.Position, a.ReferenceEnd, a.Reverse, a.Cigar, a.Score, a.SecondBestScore, a.Mapq,
            a.Matches, a.IsPrimary, a.SamFlag, a.Mismatches, a.GapOpens, a.GapExtensions, a.EditDistance, a.MdZ, a.ReadSeed, a.ReferenceNs)).ToArray());
    }

    [McpServerTool(Name = "align_read_pair", Title = "Reads — Align One Read Pair (Bowtie 2 heuristic, paired-end)", ReadOnly = true)]
    [Description("Aligns a read pair with the Bowtie 2 paired-end heuristic: both mates are searched as anchors (shared RandomSource seeded with the xor of the two read seeds, seed interval +20 %, -D halved, one seed round), each anchor alignment triggers mate rescue in the -I/-X window (PairedEndPolicy::otherMate; --fr/--rf/--ff, --dovetail, --no-contain, --no-overlap), concordant pairs are chosen by summed score (ties shuffled with the random source) and both mates get the pair MAPQ (BowtieMapq2 on the best / second-best concordant pair score, perfect and minimum scores summed). kind = concordant (SAM flag 0x2, TLEN from the extreme coordinates, sign by the upstream mate), discordant (one unique alignment per mate that is not concordant) or unpaired (each mate on its own, --no-mixed suppresses them); null mates are unaligned; aligned = false when nothing aligns. XS = best unchosen alignment of the mate. placementMode 'end-to-end' (default) or 'local' (soft-clipped mates: SSE local DP candidates, concordance on the aligned extents, TLEN over the soft-clipped coordinates, the local pair MAPQ table); the DP tie-breaking inside a rectangle is deterministic (Bowtie 2 uses its random source). When one mate fails the N / score / length filter (more Ns than --n-ceil, a --local mate too short for the minimum score, length 1) the pair is searched with the single-read parameters (no 1.2 interval boost, no -D / -R halving, random source seeded by mate 1 only), the filtered mate is the opposite mate of extendSeedsPaired (no mate rescue, the anchor is reported unpaired) and the result is kind = unpaired with the other mate null; when both mates are filtered aligned = false. R20c: reportLimit (-k) / reportAll (-a) return every SAM record of the pair in records (concordant pairs ordered by summed score with ties shuffled, mate 1 then mate 2 per pair, 0x100 and MAPQ 255 on the non-primary ones; without a concordant pair the discordant pair or all unpaired records of mate 1 followed by those of mate 2); noForward / noReverse = --nofw / --norc applied per mate through its orientation; seedMismatches = -N. Compared field by field (FLAG, POS, MAPQ, CIGAR, PNEXT, TLEN, AS, XS, YS, XN, XM, XO, XG, NM, MD, ZS, YT) with real bowtie2 2.5.2 on the frozen R20c corpus.")]
    public static AlignReadPairResult AlignReadPair(
        [Description("Reference sequence.")] string reference,
        [Description("Mate 1 as sequenced.")] string read1,
        [Description("Mate 2 as sequenced.")] string read2,
        [Description("Name of mate 1 (read seed; part before '/').")] string name1 = "",
        [Description("Name of mate 2.")] string name2 = "",
        [Description("Phred+33 qualities of mate 1 (same length) or omit.")] string? quality1 = null,
        [Description("Phred+33 qualities of mate 2 or omit.")] string? quality2 = null,
        [Description("-I minimum fragment length (default 0).")] int minFragment = 0,
        [Description("-X maximum fragment length (default 500).")] int maxFragment = 500,
        [Description("Mate orientation 'fr' (default), 'rf', 'ff' or 'rr'.")] string orientation = "fr",
        [Description("--dovetail (default false).")] bool dovetail = false,
        [Description("false = --no-contain (default true).")] bool contain = true,
        [Description("false = --no-overlap (default true).")] bool overlap = true,
        [Description("false = --no-mixed: no unpaired mate alignments (default true).")] bool mixed = true,
        [Description("false = --no-discordant (default true).")] bool discordant = true,
        [Description("-L seed length 1..32 (omit for the mode preset: 22 end-to-end, 20 local).")] int? seedLength = null,
        [Description("-D (omit for the preset value, 15 for the default sensitive preset; halved for pairs).")] int? failStreak = null,
        [Description("-R re-seed rounds (omit for the preset value, 2 for the default; halved, rounded up, for pairs).")] int? reseeds = null,
        [Description("--seed global random seed (default 0).")] long globalSeed = 0,
        [Description("Placement model: 'end-to-end' (default) or 'local' (Bowtie 2 --local: soft-clipped mates, --ma 2, --score-min G,20,8, TLEN over the soft-clipped coordinates).")] string placementMode = "end-to-end",
        [Description("-i S,1,C coefficient of the seed interval (omit for the mode preset: 1.15 end-to-end, 0.75 local).")] double? seedIntervalCoefficient = null,
        [Description("--cp-min (cminlen; default 2000): mates of at least this many bases use the checkpointed fill and the mini-fill backtrace; int.MaxValue disables it.")] int checkpointMinLength = 2000,
        [Description("--cp-ival (cpow2; default 4): a checkpoint every 2^n diagonals / rows / columns, 1..16.")] int checkpointPow2 = 4,
        [Description("--tri (doTri; default false): triangular instead of square mini-fills.")] bool checkpointTriangles = false,
        [Description("Bowtie 2 preset: 'very-fast', 'fast', 'sensitive' (default), 'very-sensitive', each also with the '-local' suffix; without the suffix it follows placementMode. Sets -D, -R, -L, -i; explicit seedLength / failStreak / reseeds / seedInterval override it.")] string? preset = null,
        [Description("-i as a Bowtie 2 function 'T,constant,coefficient' (T = C/L/S/G; missing parts keep the preset's values), e.g. 'C,6' or 'S,1,0.5'. Overrides seedIntervalCoefficient.")] string? seedInterval = null,
        [Description("--ignore-quals: every mismatch costs the maximum mismatch penalty whatever the base quality (default false).")] bool ignoreQuals = false,
        [Description("--mp maximum mismatch penalty (default 6).")] int maxMismatchPenalty = 6,
        [Description("--mp minimum mismatch penalty (default 2).")] int minMismatchPenalty = 2,
        [Description("--np penalty of a column with an N (default 1).")] int nPenalty = 1,
        [Description("--n-ceil function (Bowtie 2 forms, see align_read); omit for L,0,0.15.")] string? nCeil = null,
        [Description("-k: report up to this many alignments per pair (>= 1): concordant pairs (or, without one, each mate's alignments) as records. Omit for the default -M mode.")] int? reportLimit = null,
        [Description("-a: report all alignments (overrides reportLimit).")] bool reportAll = false,
        [Description("--nofw: do not align the forward version of the reads; for a pair it is applied to each mate through its orientation (mate 1 forward in --fr: --nofw skips mate 1's forward strand and mate 2's reverse strand).")] bool noForward = false,
        [Description("--norc: do not align the reverse-complement version of the reads (applied to each mate through its orientation).")] bool noReverse = false,
        [Description("-N seed mismatches, 0 (default) or 1.")] int seedMismatches = 0)
    {
        if (reference is null)
            throw new ArgumentException("Reference cannot be null", nameof(reference));
        if (read1 is null)
            throw new ArgumentException("Read1 cannot be null", nameof(read1));
        if (read2 is null)
            throw new ArgumentException("Read2 cannot be null", nameof(read2));
        var orient = (orientation ?? "fr").Trim().ToLowerInvariant() switch
        {
            "fr" => global::Seqeron.Genomics.Alignment.SequenceAssembler.PairOrientation.ForwardReverse,
            "rf" => global::Seqeron.Genomics.Alignment.SequenceAssembler.PairOrientation.ReverseForward,
            "ff" => global::Seqeron.Genomics.Alignment.SequenceAssembler.PairOrientation.ForwardForward,
            "rr" => global::Seqeron.Genomics.Alignment.SequenceAssembler.PairOrientation.ReverseReverse,
            _ => throw new ArgumentException("orientation must be 'fr', 'rf', 'ff' or 'rr'.", nameof(orientation)),
        };
        string mode = (placementMode ?? "end-to-end").Trim().ToLowerInvariant();
        if (mode is not ("end-to-end" or "local"))
            throw new ArgumentException("placementMode must be 'end-to-end' or 'local'.", nameof(placementMode));
        var placement = new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions
        {
            Mode = mode == "local"
                ? global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local
                : global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.EndToEnd,
            IgnoreQualities = ignoreQuals,
            MaxMismatchPenalty = maxMismatchPenalty,
            MinMismatchPenalty = minMismatchPenalty,
            NPenalty = nPenalty,
            NCeil = nCeil is null ? null : global::Seqeron.Genomics.Alignment.SequenceAssembler.BowtieFunction.ParseNCeil(nCeil),
            Heuristic = BuildHeuristic(seedLength, failStreak, reseeds, globalSeed, seedIntervalCoefficient, checkpointMinLength, checkpointPow2, checkpointTriangles,
                preset, seedInterval, noForward, mode == "local", seedMismatches, reportLimit, reportAll) with { NoReverse = noReverse },
        };
        var policy = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2PairedEndPolicy
        {
            Orientation = orient,
            MinFragment = minFragment,
            MaxFragment = maxFragment,
            Dovetail = dovetail,
            Contain = contain,
            Overlap = overlap,
            Mixed = mixed,
            Discordant = discordant,
        };
        if (reportAll || reportLimit is not null)
        {
            var recs = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignReadPairMulti(reference, read1, read2, placement, policy, name1, name2, quality1, quality2);
            var dtos = recs.Select(x => new PairReportedAlignmentDto(x.Mate, x.Position, x.ReferenceEnd, x.Reverse, x.Cigar, x.Score, x.SecondBestScore, x.MateScore, x.Mapq, x.TemplateLength, x.SamFlag,
                x.MatePosition, x.Kind.ToString().ToLowerInvariant(), x.IsPrimary, x.Mismatches, x.GapOpens, x.GapExtensions, x.EditDistance, x.MdZ, x.ReferenceNs, x.ReadSeed)).ToArray();
            AlignReadPairMateDto? Primary(int mate) => recs.FirstOrDefault(x => x.Mate == mate && x.IsPrimary) is { } x
                ? new AlignReadPairMateDto(x.Position, x.ReferenceEnd, x.Reverse, x.Cigar, x.Score, x.SecondBestScore, x.Mapq, x.TemplateLength, x.SamFlag) : null;
            return recs.Count == 0
                ? new AlignReadPairResult(false, null, null, null, null, null, dtos)
                : new AlignReadPairResult(true, recs[0].Kind.ToString().ToLowerInvariant(), Primary(1), Primary(2), null, null, dtos);
        }

        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignReadPair(
            reference, read1, read2, placement, policy, name1, name2, quality1, quality2);
        static AlignReadPairMateDto? Mate(global::Seqeron.Genomics.Alignment.SequenceAssembler.MateAlignment? m) =>
            m is { } x ? new AlignReadPairMateDto(x.Position, x.ReferenceEnd, x.Reverse, x.Cigar, x.Score, x.XsScore, x.Mapq, x.TemplateLength, x.SamFlag) : null;
        return r is null
            ? new AlignReadPairResult(false, null, null, null, null, null)
            : new AlignReadPairResult(true, r.Kind.ToString().ToLowerInvariant(), Mate(r.Mate1), Mate(r.Mate2), r.PairScore, r.SecondBestPairScore);
    }

    [McpServerTool(Name = "place_read_pairs", Title = "Assembly — Place Read Pairs on Contigs (SSPACE mapping step)", ReadOnly = true)]
    [Description("Places both mates of every read pair on the contigs with the Bowtie 2 placement model of align_read and returns the pairs whose two mates are placed, as placements (contig index, 0-based leftmost start, aligned reference length, reverse strand, mate bases on the contig's forward strand) ready for build_scaffold_links. As SSPACE-Basic's `bowtie -m 1`, with uniqueOnly (default) a mate is placed only when exactly one contig carries a valid alignment and that alignment has no second-best alignment; uniqueOnly = false takes the best-scoring alignment (ties: lower contig). Unplaced pairs are dropped (the input index is not preserved). Mapper deviation: the Bowtie 2 model (heuristic search by default since R21b), not Bowtie 1 -v.")]
    public static ReadPairPlacementsResult PlaceReadPairs(
        [Description("Contig sequences (non-empty).")] string[] contigs,
        [Description("Read pairs {read1, read2} in the library's sequenced orientation.")] ReadPairDto[] pairs,
        [Description("Bowtie -m 1: use only uniquely placed mates (default true).")] bool uniqueOnly = true,
        [Description("Placement model: 'end-to-end' (default, Bowtie 2 heuristic search) or 'local'; 'exhaustive' / 'exhaustive-local' = the exhaustive model that was the default before R21b.")] string placementMode = "end-to-end",
        [Description("--rdg constant (default 5).")] int readGapOpen = 5,
        [Description("--rdg linear term (default 3).")] int readGapExtend = 3,
        [Description("--rfg constant (default 5).")] int refGapOpen = 5,
        [Description("--rfg linear term (default 3).")] int refGapExtend = 3,
        [Description("--mp maximum mismatch penalty (default 6).")] int maxMismatchPenalty = 6,
        [Description("--mp minimum mismatch penalty (default 2).")] int minMismatchPenalty = 2,
        [Description("--np (default 1).")] int nPenalty = 1,
        [Description("--gbar (default 4, >= 1).")] int gapBarrier = 4,
        [Description("--ma match bonus (local only). Omit for the mode default.")] int? matchBonus = null,
        [Description("--score-min function 'T,constant,coefficient'; omit for the mode default.")] string? scoreMin = null,
        [Description("--n-ceil fraction of the read length (default 0.15).")] double? nCeilFraction = null)
    {
        if (contigs is null)
            throw new ArgumentException("Contigs cannot be null", nameof(contigs));
        if (pairs is null)
            throw new ArgumentException("Pairs cannot be null", nameof(pairs));
        var placement = BuildPlacement(placementMode, readGapOpen, readGapExtend, refGapOpen, refGapExtend, maxMismatchPenalty,
            minMismatchPenalty, nPenalty, gapBarrier, matchBonus, scoreMin, false, nCeilFraction);
        var result = global::Seqeron.Genomics.Alignment.SequenceAssembler.PlaceReadPairs(
            contigs, pairs.Select(p => (p.Read1, p.Read2)).ToList(), placement, uniqueOnly);
        return new ReadPairPlacementsResult(result.Select(p =>
            new ReadPairPlacementDto(p.Contig1, p.Start1, p.Length1, p.Reverse1, p.Contig2, p.Start2, p.Length2, p.Reverse2, p.Read1, p.Read2)).ToArray());
    }

    [McpServerTool(Name = "transitive_reduce_string_graph", Title = "Assembly — String Graph Transitive Reduction (Myers Algorithm 1)", ReadOnly = true)]
    [Description("Myers' (2005) transitive edge reduction of a string graph (Algorithm 1 as implemented by SGA SGTransitiveReductionVisitor): for every node v with out-edges sorted by overhang (ties by target), an edge v -> x is removed when a path v -> w -> x exists with len(v,w) + len(w,x) <= longest(v) + fuzz (stage 1), or when w -> x is the shortest edge of w or shorter than fuzz (stage 2). Decisions use the original graph; with doubleStranded the twin edge (to^1 -> from^1; node id = read*2 + orientation) is removed with it. Returns the remaining edges in input order.")]
    public static StringGraphEdgesResult TransitiveReduceStringGraph(
        [Description("Dovetail edges {from, to, overhang, overlap}: a suffix of node `from` overlaps a prefix of node `to`; overhang = bases of `to` not covered by the overlap.")] StringGraphEdgeDto[] edges,
        [Description("Number of nodes; edge endpoints must lie in [0, nodeCount).")] int nodeCount,
        [Description("Fuzz of the reduction (SGA FUZZ = 10), >= 0.")] int fuzz = 10,
        [Description("Edges come with their twins (node u's twin is u ^ 1); the twin of a removed edge is removed too.")] bool doubleStranded = false)
    {
        if (edges is null)
            throw new ArgumentException("Edges cannot be null", nameof(edges));
        var kept = global::Seqeron.Genomics.Alignment.SequenceAssembler.TransitiveReduceStringGraph(
            edges.Select(e => new global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphEdge(e.From, e.To, e.Overhang, e.Overlap)).ToList(),
            nodeCount, fuzz, doubleStranded);
        return new StringGraphEdgesResult(kept.Select(e => new StringGraphEdgeDto(e.From, e.To, e.Overhang, e.Overlap)).ToArray());
    }

    [McpServerTool(Name = "clean_string_graph", Title = "Assembly — String Graph Clean-up (SGA assemble)", ReadOnly = true)]
    [Description("The graph clean-up of SGA assemble on an already transitively reduced string graph, in SGA order: edge cap (--max-edges, super repeats), tip trimming (SGTrimVisitor, minTipLength / tipRounds), small-repeat resolution (SGSmallRepeatResolveVisitor), and variation smoothing (SGSmoothingVisitor with the SGSearch breadth-first walk search, bubbleRounds). Input: the sequence of every oriented node (node 2r / 2r+1 = read r forward / reverse complement when doubleStranded), the dovetail edges, and per-read coverage. Returns per-read removal flags, the remaining edges and the counts of super-repeat reads, tip reads, small-repeat edges, bubbles (complex = more than two branches) and bubble reads. Defaults are SGA's (see assemble_string_graph).")]
    public static StringGraphCleanupDto CleanStringGraph(
        [Description("Sequence of every oriented node.")] string[] nodeSequences,
        [Description("Dovetail edges {from, to, overhang, overlap} (with their twins when doubleStranded).")] StringGraphEdgeDto[] edges,
        [Description("Coverage of every read (>= 1); one entry per read (nodes / strand count).")] int[] coverage,
        [Description("Two oriented nodes per read (bidirected graph).")] bool doubleStranded = true,
        [Description("Remove dead-end unitigs shorter than this many bases (SGA -l; default 300); 0 = no tip removal.")] int minTipLength = 300,
        [Description("Maximum tip-removal rounds (SGA -x, default 10).")] int tipRounds = 10,
        [Description("Bubble-removal rounds (SGA -b, default 3); 0 = keep every bubble.")] int bubbleRounds = 3,
        [Description("Maximum divergence of a removed bubble branch (SGA -d, default 0.05).")] double maxBubbleDivergence = 0.05,
        [Description("Maximum gap divergence (SGA -g, default 0.01).")] double maxBubbleGapDivergence = 0.01,
        [Description("Maximum indel length (SGA --max-indel, default 20).")] int maxBubbleIndelLength = 20,
        [Description("true (default, SGA): cumulative indel length; false = longest single indel run.")] bool cumulativeIndelLength = true,
        [Description("Most branches of a bubble (SGA MAX_WALKS, default 10).")] int maxBubbleWalks = 10,
        [Description("Longest bubble walk in bases (SGA MAX_DISTANCE, default 5000).")] int maxBubbleDistance = 5000,
        [Description("Small-repeat resolution length (SGA -r); 0 (default) = off.")] int smallRepeatResolveLength = 0,
        [Description("Edge cap per read (SGA --max-edges, default 128).")] int maxEdges = 128,
        [Description("Fuzz carried in the options (SGA FUZZ = 10; the clean-up itself does not reduce edges).")] int fuzz = 10,
        [Description("SGA SGDuplicateVisitor (default true): keep only the shortest of several edges of a vertex in one direction to the same neighbour vertex.")] bool removeDuplicateEdges = true,
        [Description("SGA SGContainRemoveVisitor (exact mode): per read, true = the read is contained in another; it is removed with all its edges before the clean-up. Omit when contained reads are already gone.")] bool[]? containedReads = null)
    {
        if (nodeSequences is null)
            throw new ArgumentException("Node sequences cannot be null", nameof(nodeSequences));
        if (edges is null)
            throw new ArgumentException("Edges cannot be null", nameof(edges));
        if (coverage is null)
            throw new ArgumentException("Coverage cannot be null", nameof(coverage));
        var options = new global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphOptions
        {
            Fuzz = fuzz,
            MinTipLength = minTipLength,
            TipRounds = tipRounds,
            BubbleRounds = bubbleRounds,
            MaxBubbleDivergence = maxBubbleDivergence,
            MaxBubbleGapDivergence = maxBubbleGapDivergence,
            MaxBubbleIndelLength = maxBubbleIndelLength,
            CumulativeIndelLength = cumulativeIndelLength,
            MaxBubbleWalks = maxBubbleWalks,
            MaxBubbleDistance = maxBubbleDistance,
            SmallRepeatResolveLength = smallRepeatResolveLength,
            MaxEdges = maxEdges,
            RemoveDuplicateEdges = removeDuplicateEdges,
        };
        IReadOnlyList<global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphEdge> graphEdges =
            edges.Select(e => new global::Seqeron.Genomics.Alignment.SequenceAssembler.StringGraphEdge(e.From, e.To, e.Overhang, e.Overlap)).ToList();
        if (containedReads is not null)
        {
            if (containedReads.Length != coverage.Length)
                throw new ArgumentException("containedReads needs one entry per read.", nameof(containedReads));
            graphEdges = global::Seqeron.Genomics.Alignment.SequenceAssembler.RemoveContainedStringGraphVertices(graphEdges, containedReads, doubleStranded);
        }

        var r = global::Seqeron.Genomics.Alignment.SequenceAssembler.CleanStringGraph(
            nodeSequences, graphEdges, coverage, doubleStranded, options);
        return new StringGraphCleanupDto(r.RemovedReads.Select((removed, i) => removed || containedReads?[i] == true).ToArray(),
            r.Edges.Select(e => new StringGraphEdgeDto(e.From, e.To, e.Overhang, e.Overlap)).ToArray(),
            r.SuperRepeatReads, r.TipReads, r.SmallRepeatEdges, r.Bubbles, r.ComplexBubbles, r.BubbleReads,
            r.DuplicateEdges, r.InputStats?.ToString(), r.FinalStats?.ToString());
    }

    [McpServerTool(Name = "gap_observation_std_dev", Title = "Assembly — Std Dev of Spanning-Pair Distances Given the Gap (BESST)", ReadOnly = true)]
    [Description("Standard deviation of the observed distance o = o1 + o2 of a spanning mate pair given the gap d between two contigs (BESST stddev_given_d, param_est.py; GapEst model): under the model o has density N(o + d; mean, sd^2) * w(o) / G(d) with the weight w of the contig-end truncation; the result is sqrt(E[X^2] - E[X]^2) of X = o + d with the three linear pieces of w integrated as BESST does (normal mass beyond 5 sd dropped; closed-form centred moments). 0 when the variance is negative or not a number (as BESST).")]
    public static GapObservationStdDevResult GapObservationStdDev(
        [Description("Library mean outer insert size (> 0).")] double insertMean,
        [Description("Library insert size standard deviation (> 0).")] double insertStdDev,
        [Description("Read length (>= 1).")] int readLength,
        [Description("Length of the first contig (>= readLength).")] int contig1Length,
        [Description("Length of the second contig (>= readLength).")] int contig2Length,
        [Description("Gap size d between the contigs (negative = overlap).")] double gap)
    {
        try
        {
            return new GapObservationStdDevResult(global::Seqeron.Genomics.Alignment.SequenceAssembler.GapObservationStdDev(
                insertMean, insertStdDev, readLength, contig1Length, contig2Length, gap));
        }
        catch (ArgumentOutOfRangeException ex)
        {
            throw new ArgumentException(ex.Message, ex.ParamName, ex);
        }
    }

    #endregion

    #region Mappers

    public static AlignmentResultDto ToAlignmentDto(global::Seqeron.Genomics.Infrastructure.AlignmentResult r) =>
        new(
            r.AlignedSequence1,
            r.AlignedSequence2,
            r.Score,
            r.AlignmentType.ToString(),
            r.StartPosition1,
            r.StartPosition2,
            r.EndPosition1,
            r.EndPosition2,
            r.ExactScore);

    public static LocalAlignmentListResult ToAlignmentListDto(IReadOnlyList<global::Seqeron.Genomics.Infrastructure.AlignmentResult> list)
    {
        var items = new AlignmentResultDto[list.Count];
        for (int i = 0; i < items.Length; i++)
            items[i] = ToAlignmentDto(list[i]);
        return new LocalAlignmentListResult(items, items.Length);
    }

    private static AssemblyResultDto ToAssemblyDto(global::Seqeron.Genomics.Alignment.SequenceAssembler.AssemblyResult r)
    {
        var arr = new string[r.Contigs.Count];
        for (int i = 0; i < r.Contigs.Count; i++)
            arr[i] = r.Contigs[i];
        return new AssemblyResultDto(arr, r.TotalReads, r.AssembledReads, r.N50, r.LongestContig, r.TotalLength);
    }

    private static ApproximateMatchDto ToApproximateMatchDto(
        global::Seqeron.Genomics.Alignment.ApproximateMatchResult m)
    {
        var positions = new int[m.MismatchPositions.Count];
        for (int i = 0; i < m.MismatchPositions.Count; i++)
            positions[i] = m.MismatchPositions[i];
        return new ApproximateMatchDto(
            m.Position,
            m.MatchedSequence,
            m.Distance,
            positions,
            m.MismatchType.ToString());
    }

    #endregion


    [McpServerTool(Name = "multiple_align_exact", Title = "MSA — Exact Sum-of-Pairs Optimal Alignment (Carrillo–Lipman)", ReadOnly = true)]
    [Description("EXACT sum-of-pairs optimal multiple alignment: no other alignment of the sequences has a larger totalScore under the chosen gap model. gapModel='linear' (default): totalScore = column sum of pairs (residue pair match/mismatch, residue against gap gapExtend, gap against gap 0; gapOpen ignored). gapModel='affine': natural affine sum of pairs (Altschul 1989: every pair of rows is projected out of the alignment, gap-gap columns skipped, every gap run of the projection pays gapOpen + k*gapExtend) - the objective of the heuristic multiple_align* tools, which are all heuristics for three or more sequences (their totalScore never exceeds this tool's; the star / progressive / iterative aligners reach it on a large share of small related sets). Two sequences = global_align / global_align_affine; three or more = the k-dimensional dynamic program over the 2^k - 1 neighbours of every cell (Altschul & Lipman 1989; for k = 3 the classic 7-neighbour 3-D recurrence) with, for affine gaps, one value per gap-history state of every cell (the exact state-per-pair program, 13 / 75 / 541 states for k = 3 / 4 / 5), pruned by the Carrillo-Lipman (1988) bound: a cell is dropped when the sum over all pairs of the best pairwise alignment through it (forward + backward Gotoh tables) cannot reach the sum-of-pairs score of the best heuristic alignment (star, progressive or iterative); carrilloLipman=false evaluates the whole lattice (identical result, used as the oracle). The problem is NP-complete in the number of sequences: at most 8 sequences (linear) / 6 (affine), and the dynamic program is stopped with a clear error when it would hold more than maxStateCells values (cells x gap states; default 50 000 000, about 200 MB) - similar sequences are cheap (a thin corridor), unrelated ones explode. Verified equal to exhaustive enumeration of every alignment of tiny sets and to two independent Python exact programs on 804 random sets (k = 2..5), both objectives. Returns the alignment rows (input order), majority consensus, the optimal totalScore, lowerBound (score of the best heuristic seed), latticeCells (product of length+1), visitedCells and stateValues (size actually solved). PROTEIN / MATRIX: type='protein' (or matrix = BLOSUM62 | PAM250 | EDNAFULL) runs the same lattice program with the substitution matrix and fractional gap scores (at most 8 / 6 sequences); totalScore is then rounded and exactTotalScore is the real optimum (scoreScale = the integer denominator of lowerBound). Verified on 308 protein / IUPAC sets (k = 2 = Biopython, k = 3, 4 = lattice DP, tiny sets = exhaustive enumeration).")]
    public static ExactMultipleAlignmentResultDto MultipleAlignExact(
        [Description("Sequences to align (at least one): DNA (A, C, G, T) by default, amino acids with type='protein'.")] string[] sequences,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description(GapOpenDescription)] double gapOpen = -2,
        [Description(GapExtendDescription)] double gapExtend = -1,
        [Description("'linear' (default; column sum of pairs, gapOpen ignored) or 'affine' (natural affine sum of pairs, gap of length k = gapOpen + k*gapExtend).")] string gapModel = "linear",
        [Description("true (default): prune the dynamic-programming lattice with the Carrillo-Lipman bound; false: evaluate every cell (same result, exponentially slower).")] bool carrilloLipman = true,
        [Description("Complexity guard: largest number of dynamic-programming values (surviving cells x gap states) the exact program may hold; above it the call fails with a clear error instead of exhausting memory.")] long maxStateCells = 50_000_000,
        [Description(MsaTypeDescription)] string type = "dna",
        [Description(MsaMatrixDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        var (sub, _) = ResolveMsaMatrix(type, matrix);
        var options = new global::Seqeron.Genomics.Infrastructure.MsaOptions { GapModel = ParseExactGapModel(gapModel), ExactCarrilloLipman = carrilloLipman, ExactMaxStateCells = maxStateCells };
        if (sequences == null || sequences.Length == 0)
        {
            var e = global::Seqeron.Genomics.Infrastructure.MultipleAlignmentResult.Empty;
            return new ExactMultipleAlignmentResultDto(e.AlignedSequences, e.Consensus, 0, 0, 1, 0, 0);
        }

        if (sub is not null)
        {
            var m = global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlignExactWithStatistics(
                sequences, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend), options);
            return new ExactMultipleAlignmentResultDto(m.Alignment.AlignedSequences, m.Alignment.Consensus, m.Alignment.TotalScore, m.LowerBound, m.LatticeCells, m.VisitedCells, m.StateValues,
                m.Alignment.ExactTotalScore, m.ScoreScale);
        }

        ArgumentNullException.ThrowIfNull(sequences);
        var dnaList = ParseDna(sequences);
        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlignExactWithStatistics(dnaList, scoring, options);
        return new ExactMultipleAlignmentResultDto(r.Alignment.AlignedSequences, r.Alignment.Consensus, r.Alignment.TotalScore, r.LowerBound, r.LatticeCells, r.VisitedCells, r.StateValues,
            r.Alignment.ExactTotalScore, 1);
    }

    private static global::Seqeron.Genomics.Infrastructure.MsaGapModel ParseExactGapModel(string? gapModel) => (gapModel ?? "linear").Trim().ToLowerInvariant() switch
    {
        "linear" => global::Seqeron.Genomics.Infrastructure.MsaGapModel.Linear,
        "affine" => global::Seqeron.Genomics.Infrastructure.MsaGapModel.Affine,
        _ => throw new ArgumentException("gapModel must be 'linear' or 'affine'.", nameof(gapModel)),
    };

    public static List<global::Seqeron.Genomics.Core.DnaSequence> ParseDna(string[] sequences)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        var dnaList = new List<global::Seqeron.Genomics.Core.DnaSequence>(sequences.Length);
        for (int i = 0; i < sequences.Length; i++)
        {
            if (!global::Seqeron.Genomics.Core.DnaSequence.TryCreate(sequences[i], out var d))
                throw new ArgumentException($"Invalid DNA at sequences[{i}].", nameof(sequences));
            dnaList.Add(d!);
        }

        return dnaList;
    }

    /// <summary>
    /// Scoring of the multiple-alignment tools: <c>null</c> = the scalar match/mismatch model on <c>DnaSequence</c>; otherwise the
    /// substitution matrix (type='protein' defaults to BLOSUM62; type='dna' accepts only EDNAFULL).
    /// </summary>
    public static (global::Seqeron.Genomics.Infrastructure.SubstitutionMatrix? Matrix, bool Protein) ResolveMsaMatrix(string? type, string? matrix)
    {
        var kind = (type ?? "dna").Trim().ToLowerInvariant();
        if (kind is not ("dna" or "protein"))
            throw new ArgumentException("type must be 'dna' or 'protein'.", nameof(type));

        var sub = ResolveMatrix(matrix);
        bool edna = sub is not null && sub.IsNucleotide;
        if (kind == "protein")
        {
            if (edna)
                throw new ArgumentException("matrix " + sub!.Name + " is a nucleotide matrix; use type='dna' with it, or a protein matrix (BLOSUM62, PAM250, ...) for type='protein'.", nameof(matrix));
            return (sub ?? global::Seqeron.Genomics.Infrastructure.SubstitutionMatrix.Blosum62, true);
        }

        if (sub is not null && !edna)
            throw new ArgumentException("type='dna' accepts only a nucleotide matrix (EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4); use type='protein' for a protein matrix (BLOSUM62, PAM250, ...).", nameof(matrix));
        return (sub, false);
    }

    [McpServerTool(Name = "multiple_align", Title = "MSA — Center-Star Alignment (Gusfield)", ReadOnly = true)]
    [Description("Center-star multiple sequence alignment (Gusfield 1993) with exact pairwise alignments: the center is the sequence with the highest total optimal pairwise global score to the others, every other sequence is aligned to it with the canonical global aligner (Needleman–Wunsch, or Gotoh affine with gapModel='affine') and the pairwise alignments are merged column-wise (once a gap, always a gap). Default linear gap model (every gap position costs gapExtend; gapOpen is ignored); gapModel='affine' charges gapOpen + k·gapExtend per gap run and reports the natural affine sum-of-pairs score. For two sequences the result is an optimal pairwise global alignment under either model. Returns the aligned rows, majority consensus and sum-of-pairs score (gap-gap columns score 0). PROTEIN / MATRIX: type='protein' (or matrix = BLOSUM62 | PAM250 | EDNAFULL) scores residue pairs with the published substitution table and real-valued (fractional) gap scores through the same code (string / ProteinSequence overloads of SequenceAligner.MultipleAlign); the result carries exactTotalScore. Equal row for row to an independent Python implementation on 238 protein / IUPAC sets (linear and affine) and, for two sequences, to the Biopython 1.88 optimum.")]
    public static MultipleAlignmentResultDto MultipleAlign(
        [Description("Sequences to align (at least one): DNA (A, C, G, T) by default, amino acids with type='protein'.")] string[] sequences,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description(GapOpenDescription)] double gapOpen = -2,
        [Description(GapExtendDescription)] double gapExtend = -1,
        [Description(GapModelDescription)] string gapModel = "linear",
        [Description(MsaTypeDescription)] string type = "dna",
        [Description(MsaMatrixDescription)] string? matrix = null,
        [Description(FormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default)
    {
        return FormatMultiple(MultipleAlignCore(sequences, match, mismatch, gapOpen, gapExtend, gapModel, type, matrix, cancellationToken), format, names);
    }

    [McpServerTool(Name = "multiple_align_anchored", Title = "MSA — Anchored Center-Star (approximate, suffix-tree seeds)", ReadOnly = true)]
    [Description("Approximate, faster center-star MSA: picks the center by 4-mer count cosine similarity, builds a suffix tree on it and aligns every other sequence with exact-match anchors (MUMmer-style seed, weighted colinear chain, Needleman–Wunsch — or Gotoh affine with gapModel='affine' — on the gaps between anchors). The pairwise alignments are NOT guaranteed optimal, so the sum-of-pairs score can be lower than multiple_align's. Default linear gap model (gapOpen ignored); gapModel='affine' charges gapOpen + k·gapExtend per gap run and reports the natural affine sum-of-pairs score. PROTEIN / MATRIX: type='protein' (or matrix) scores anchors as the sum of matrix(c, c) and fills the gaps between anchors with the matrix aligner (any alphabet); rows equal an independent Python implementation (anchors = suffix-tree matching statistics, colinear chain, Needleman-Wunsch / Gotoh between anchors).")]
    public static MultipleAlignmentResultDto MultipleAlignAnchored(
        [Description("Sequences to align (at least one): DNA (A, C, G, T) by default, amino acids with type='protein'.")] string[] sequences,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description(GapOpenDescription)] double gapOpen = -2,
        [Description(GapExtendDescription)] double gapExtend = -1,
        [Description(GapModelDescription)] string gapModel = "linear",
        [Description(MsaTypeDescription)] string type = "dna",
        [Description(MsaMatrixDescription)] string? matrix = null,
        [Description(FormatParamDescription)] string? format = null,
        [Description(NamesParamDescription)] string[]? names = null,
        CancellationToken cancellationToken = default)
    {
        return FormatMultiple(MultipleAlignAnchoredCore(sequences, match, mismatch, gapOpen, gapExtend, gapModel, type, matrix, cancellationToken), format, names);
    }

    public static MultipleAlignmentResultDto FormatMultiple(MultipleAlignmentResultDto d, string? format, string[]? names)
    {
        if (string.IsNullOrWhiteSpace(format))
            return d;
        double score = d.ExactTotalScore != 0 ? d.ExactTotalScore : d.TotalScore;
        return d with { Formatted = FormatRowsForOutput(format, d.AlignedSequences, names, score) };
    }

    public static MultipleAlignmentResultDto MultipleAlignCore(
        [Description("Sequences to align (at least one): DNA (A, C, G, T) by default, amino acids with type='protein'.")] string[] sequences,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description(GapOpenDescription)] double gapOpen = -2,
        [Description(GapExtendDescription)] double gapExtend = -1,
        [Description(GapModelDescription)] string gapModel = "linear",
        [Description(MsaTypeDescription)] string type = "dna",
        [Description(MsaMatrixDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        return RunMsa(sequences, match, mismatch, gapOpen, gapExtend, type, matrix,
            (seqs, scoring) => global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlign(seqs, scoring, ParseMsaOptions(null, gapModel)),
            (seqs, scoring) => global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlign(seqs, scoring, ParseMsaOptions(null, gapModel)));
    }

    public static MultipleAlignmentResultDto MultipleAlignAnchoredCore(
        [Description("Sequences to align (at least one): DNA (A, C, G, T) by default, amino acids with type='protein'.")] string[] sequences,
        [Description("Score for matching base.")] int match = 1,
        [Description("Score for mismatching base.")] int mismatch = -1,
        [Description(GapOpenDescription)] double gapOpen = -2,
        [Description(GapExtendDescription)] double gapExtend = -1,
        [Description(GapModelDescription)] string gapModel = "linear",
        [Description(MsaTypeDescription)] string type = "dna",
        [Description(MsaMatrixDescription)] string? matrix = null,
        CancellationToken cancellationToken = default)
    {
        using var cancelScope = global::Seqeron.Genomics.Alignment.SequenceAligner.BeginCancellationScope(cancellationToken);
        return RunMsa(sequences, match, mismatch, gapOpen, gapExtend, type, matrix,
            (seqs, scoring) => global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlignAnchored(seqs, scoring, ParseMsaOptions(null, gapModel)),
            (seqs, scoring) => global::Seqeron.Genomics.Alignment.SequenceAligner.MultipleAlignAnchored(seqs, scoring, ParseMsaOptions(null, gapModel)));
    }

    public static MultipleAlignmentResultDto RunMsa(
        string[] sequences, int match, int mismatch, int gapOpen, int gapExtend,
        Func<IEnumerable<global::Seqeron.Genomics.Core.DnaSequence>, global::Seqeron.Genomics.Infrastructure.ScoringMatrix?, global::Seqeron.Genomics.Infrastructure.MultipleAlignmentResult> align) =>
        RunMsa(sequences, match, mismatch, gapOpen, gapExtend, "dna", null, align, null, programPort: true);

    public static MultipleAlignmentResultDto RunMsa(
        string[] sequences, int match, int mismatch, double gapOpen, double gapExtend, string? type, string? matrix,
        Func<IEnumerable<global::Seqeron.Genomics.Core.DnaSequence>, global::Seqeron.Genomics.Infrastructure.ScoringMatrix?, global::Seqeron.Genomics.Infrastructure.MultipleAlignmentResult> align,
        Func<IEnumerable<string>, global::Seqeron.Genomics.Infrastructure.MatrixScoring, global::Seqeron.Genomics.Infrastructure.MultipleAlignmentResult>? alignMatrix,
        bool programPort = false)
    {
        var (sub, _) = ResolveMsaMatrix(type, matrix);
        // an empty list: the Seqeron aligners return an empty result, the program ports refuse it as their programs do (audit A3-4: the port throws)
        if (!programPort && (sequences == null || sequences.Length == 0))
        {
            var e = global::Seqeron.Genomics.Infrastructure.MultipleAlignmentResult.Empty;
            return new MultipleAlignmentResultDto(e.AlignedSequences, e.Consensus, e.TotalScore, e.ExactTotalScore);
        }

        if (sub is not null)
        {
            var m = alignMatrix!(sequences, new global::Seqeron.Genomics.Infrastructure.MatrixScoring(sub, gapOpen, gapExtend));
            return new MultipleAlignmentResultDto(m.AlignedSequences, m.Consensus, m.TotalScore, m.ExactTotalScore);
        }

        var dnaList = ParseDna(sequences);
        var scoring = new global::Seqeron.Genomics.Infrastructure.ScoringMatrix(match, mismatch, RequireInteger(gapOpen, nameof(gapOpen)), RequireInteger(gapExtend, nameof(gapExtend)));
        var r = align(dnaList, scoring);
        return new MultipleAlignmentResultDto(r.AlignedSequences, r.Consensus, r.TotalScore, r.ExactTotalScore);
    }

    public static global::Seqeron.Genomics.Infrastructure.MsaOptions ParseMsaOptions(string? distance, string? gapModel) => new() { GapModel = ParseExactGapModel(gapModel) };
}