using System.ComponentModel;
using System.Text;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

// B09 R15-15 (F555 ...): the functions of parasail's library by name (traceback, banded, saturating widths), its SSW-library emulation and the programs parasail_aligner and parasail_stats.
public partial class AlignmentTools
{
    private const long ParasailMaxCells = 25_000_000;

    private static ParasailMatrix ResolveParasailMatrix(string? matrix, IEnumerable<string> sequences, int match, int mismatch, bool caseSensitive)
    {
        if (string.IsNullOrWhiteSpace(matrix))
            return ParasailMatrix.Create(sequences, match, mismatch);
        // a text with a line break is a matrix file (parasail_matrix_from_file)
        if (matrix.Contains('\n') || matrix.Contains('\r'))
        {
            try
            {
                return ParasailMatrix.Parse(matrix, caseSensitive: caseSensitive);
            }
            catch (FormatException e)
            {
                throw new ArgumentException(e.Message, nameof(matrix), e);
            }
        }

        return ParasailMatrix.Builtin(matrix);
    }

    [McpServerTool(Name = "parasail_align", Title = "Pairwise - parasail functions by name (traceback, CIGAR, banded, saturation)", ReadOnly = true)]
    [Description("One function of parasail's library, chosen by its name, for one query against one or many references: {nw|sw|sg|sg_qb|sg_qe|sg_db|sg_de|sg_qx|sg_dx|sg_qb_db|sg_qb_de|sg_qe_db|sg_qe_de|sg_flags}[_stats][_table|_rowcol|_trace][_scan|_striped|_diag][_profile][_sse2_128|_sse41_128|_avx2_256|_altivec_128|_neon_128][_8|_16|_32|_64|_sat], nw_banded[_table|_rowcol] and sw_blocked[_table|_rowcol]_sse41_128_{16|32}. The result is the one of that function: score, end coordinates, the saturated flag of the 8 / 16 / 32 / 64-bit vector functions (and the 8 -> 16 -> 32 retry of _sat), statistics, tables, last row and column, and for the _trace functions the CIGAR (parasail_result_get_cigar: =, X, I, D with the begin coordinates), the aligned rows with parasail's comparison line (parasail_result_get_traceback) and, on request, the text of parasail_traceback_generic and the traceback flags. Gap penalties: a gap of length k costs open + (k - 1) * extend. Matrix: a built-in name of parasail (blosum30 ... blosum100, blosum62, pam10 ... pam500, dnafull, nuc44), the text of a matrix file as parasail_matrix_from_file reads it (a square matrix, or a position-specific one with one row per query residue), or match / mismatch over the letters of the sequences. The vector kernels are emulated lane by lane, so the results that depend on the vector width (saturation, the tie breaks of the striped, scan and anti-diagonal tracebacks) are those of the chosen instruction set on any processor. VERIFICATION: equal to the library of the parasail 1.3.4 Python package (SSE2, SSE4.1, AVX2) and to aarch64 / ppc64le builds of parasail 2.6.2 under qemu (NEON, AltiVec) on recorded cases of every family and width.")]
    public static ParasailAlignResult ParasailAlign(
        [Description("The query (parasail s1).")] string query,
        [Description("The references (parasail s2), at least one; every one is aligned with the query.")] string[] references,
        [Description("The parasail function, with or without the parasail_ prefix (default sw_trace), for example nw_trace_striped_16, sw_stats_striped_sat, sg_dx_trace_diag_avx2_256_32, nw_banded.")] string function = "sw_trace",
        [Description("Penalty of the first gap position (>= 0; default 11).")] int open = 11,
        [Description("Penalty of each further gap position (>= 0; default 1).")] int extend = 1,
        [Description("A built-in parasail matrix name, or the text of a matrix file (several lines); omitted: match / mismatch.")] string? matrix = null,
        [Description("Score of an identical pair when no matrix is given (default 2).")] int match = 2,
        [Description("Score of a different pair when no matrix is given (default -3).")] int mismatch = -3,
        [Description("The free end gaps of a sg_flags function (and only of a semi-global one), as a semi-global variant: sg, sg_qb, sg_qe, sg_db, sg_de, sg_qx, sg_dx, sg_qb_db, sg_qb_de, sg_qe_db or sg_qe_de.")] string? endGaps = null,
        [Description("Vector width of a function whose name does not give one: avx2 (default, 256 bits), sse41, sse2, altivec or neon (128 bits).")] string instructionSet = "avx2",
        [Description("The band of nw_banded (> 0, and only for it).")] int bandWidth = 0,
        [Description("true: CIGAR, rows and text compare letters as they are (parasail ignores case by default); also the case sensitivity of a matrix text.")] bool caseSensitive = false,
        [Description("Pairs of letters that count as identical in CIGAR, rows and text (parasail alphabet_aliases), for example \"TU\".")] string? aliases = null,
        [Description("true (a _trace function): also the text of parasail_traceback_generic (blocks of 50 columns with names, positions and statistics).")] bool text = false,
        [Description("The query name in that text (default query).")] string queryName = "query",
        [Description("The reference name in that text (default reference).")] string referenceName = "reference",
        [Description("true (a _trace function): also the traceback flags of every cell (parasail trace table: 1 INS, 2 DEL, 4 DIAG, 8 DIAG_E, 16 INS_E, 32 DIAG_F, 64 DEL_F); at most 4 000 000 cells per reference.")] bool traceTable = false,
        CancellationToken cancellationToken = default)
    {
        RequireSequence(query, nameof(query));
        if (references is null || references.Length == 0)
            throw new ArgumentException("At least one reference is required.", nameof(references));
        foreach (string r in references)
            RequireSequence(r, nameof(references));
        var f = ParasailFunction.Parse((function ?? "sw_trace").Trim());
        var set = ResolveInstructionSet(instructionSet);
        ParasailEndGaps? ends = null;
        if (!string.IsNullOrWhiteSpace(endGaps))
        {
            ends = ParasailEndGaps.TryParse(endGaps.Trim().ToLowerInvariant(), out var parsed)
                ? parsed
                : throw new ArgumentException($"Unknown end gaps '{endGaps}': a semi-global variant such as sg or sg_qb_de.", nameof(endGaps));
        }

        var pm = ResolveParasailMatrix(matrix, references.Prepend(query), match, mismatch, caseSensitive);
        long limit = f.Table || traceTable ? ParasailMaxTableCells : ParasailMaxCells;
        if (references.Any(r => (long)Math.Max(query.Length, pm.IsPssm ? pm.Length : 0) * r.Length > limit))
            throw new ArgumentException($"Query length x reference length must be <= {limit} cells for this request.", nameof(references));

        var items = new ParasailAlignItem[references.Length];
        for (int k = 0; k < references.Length; k++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var r = f.Run(query, references[k], open, extend, pm, ends, set, bandWidth);
            var score = new ParasailScoreItem(
                r.Score, r.EndQuery, r.EndReference, r.Matches, r.Similar, r.Length,
                r.Tables is { } t ? ToJagged(t.Score) : null, r.Tables?.Matches is { } tm ? ToJagged(tm) : null, r.Tables?.Similar is { } ts ? ToJagged(ts) : null, r.Tables?.Length is { } tl ? ToJagged(tl) : null,
                r.RowCol?.ScoreRow, r.RowCol?.ScoreColumn, r.RowCol?.MatchesRow, r.RowCol?.MatchesColumn, r.RowCol?.SimilarRow, r.RowCol?.SimilarColumn, r.RowCol?.LengthRow, r.RowCol?.LengthColumn);
            var cigar = r.Trace?.GetCigar(caseSensitive, aliases);
            var rows = r.Trace?.GetTraceback(caseSensitive: caseSensitive, aliases: aliases);
            items[k] = new ParasailAlignItem(
                score, r.Saturated, cigar?.ToString(), cigar?.BeginQuery, cigar?.BeginReference, rows?.Query, rows?.Comparison, rows?.Reference,
                text ? r.Trace?.Format(queryName ?? "query", referenceName ?? "reference", r.Score, caseSensitive: caseSensitive, aliases: aliases) : null,
                traceTable && r.Trace is { } trace ? TraceFlags(trace) : null);
        }

        return new ParasailAlignResult(f.Name, items.Length, items);
    }

    private static ParasailInstructionSet ResolveInstructionSet(string? instructionSet) => (instructionSet ?? "avx2").Trim().ToLowerInvariant() switch
    {
        "avx2" => ParasailInstructionSet.Avx2,
        "sse41" => ParasailInstructionSet.Sse41,
        "sse2" => ParasailInstructionSet.Sse2,
        "altivec" => ParasailInstructionSet.AltiVec,
        "neon" => ParasailInstructionSet.Neon,
        _ => throw new ArgumentException($"Unknown instruction set '{instructionSet}': avx2, sse41, sse2, altivec or neon.", nameof(instructionSet)),
    };

    private static Dictionary<string, byte[]> CommandFiles(Dictionary<string, string>? files, Dictionary<string, string>? binaryFiles)
    {
        var bytes = new Dictionary<string, byte[]>(StringComparer.Ordinal);
        foreach (var kv in files ?? [])
            bytes[kv.Key] = Encoding.UTF8.GetBytes(kv.Value);
        foreach (var kv in binaryFiles ?? [])
            bytes[kv.Key] = Convert.FromBase64String(kv.Value);
        return bytes;
    }

    private static int[][] TraceFlags(ParasailTrace trace)
    {
        var rows = new int[trace.QueryLength][];
        for (int i = 0; i < rows.Length; i++)
        {
            rows[i] = new int[trace.ReferenceLength];
            for (int j = 0; j < rows[i].Length; j++)
                rows[i][j] = trace[i, j];
        }

        return rows;
    }

    [McpServerTool(Name = "parasail_aligner_command", Title = "parasail_aligner 2.6.2 - command line (FASTA / FASTQ files)", ReadOnly = true)]
    [Description("The program parasail_aligner of parasail 2.6.2 as a function of its command line and the files it names (ParasailAlignerProgram.Run): parasail_aligner [-a funcname] [-c cutoff] [-x] [-e gap_extend] [-o gap_open] [-m matrix] [-d] [-M match] [-X mismatch] [-k band] [-f file] [-q query_file] [-g output_file] [-O EMBOSS|SSW|SAM|SAMH] [-A aliases] [-t threads] [-b batch_size] [-r memory_budget] [-l AOL] [-s SIM] [-i OS] [-E] [-G] [-p] [-C] [-v] [-V] [-h]: all-against-all or query-against-database alignment of FASTA / FASTQ records (optionally gzip-compressed) with the suffix-array exact-match prefilter (-x turns it off), the CSV output (statistics, plain, edge list, graph), the EMBOSS, SSW, SAM and SAMH formats, the table files of the _table functions, the matrix files, the verbose report (-v; times are printed as 0.0000) and the program's messages, including those of the calls parasail refuses and its crashes (exit 1, unflushed output lost). Where parasail reads memory outside its buffers the run is refused with a message of its own. Returns the exit status, standard output, standard error and the written files (-g, default parasail.csv). VERIFICATION: exit status, standard output, standard error and the files equal the Ubuntu parasail_aligner 2.6.2 on recorded command lines.")]
    public static ParasailAlignerCommandResultDto ParasailAlignerCommand(
        [Description("The command-line arguments of parasail_aligner, one per element (for example [\"-f\", \"db.fa\", \"-x\", \"-a\", \"sw_trace_striped_16\", \"-O\", \"SAMH\"]).")] string[] arguments,
        [Description("The text of the input files the arguments name: file name -> text (FASTA / FASTQ / matrix).")] Dictionary<string, string>? files = null,
        [Description("Binary input files (for example gzip-compressed FASTA): file name -> base64.")] Dictionary<string, string>? binaryFiles = null,
        [Description("Text piped to the program: it reads it as the -f file, or as the -q file when -f is given.")] string? standardInput = null,
        [Description("Vector width of the dispatching function names: avx2 (default) or sse41 / sse2.")] string instructionSet = "avx2",
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        var set = (instructionSet ?? "avx2").Trim().ToLowerInvariant() switch
        {
            "avx2" => ParasailInstructionSet.Avx2,
            "sse41" => ParasailInstructionSet.Sse41,
            "sse2" => ParasailInstructionSet.Sse2,
            _ => throw new ArgumentException($"Unknown instruction set '{instructionSet}': avx2, sse41 or sse2.", nameof(instructionSet)),
        };
        var bytes = CommandFiles(files, binaryFiles);
        var result = ParasailAlignerProgram.Run(arguments, bytes, standardInput is null ? null : Encoding.UTF8.GetBytes(standardInput), new ParasailAlignerHost(InstructionSet: set), cancellationToken);
        return new ParasailAlignerCommandResultDto(result.ExitCode, result.StdOut, result.StdErr, new Dictionary<string, string>(result.Files));
    }

    [McpServerTool(Name = "parasail_ssw", Title = "Pairwise - parasail SSW-library emulation (parasail_ssw)", ReadOnly = true)]
    [Description("parasail_ssw, parasail_ssw_init and parasail_ssw_profile of parasail, its emulation of the SSW (Striped Smith-Waterman) library: the local alignment of one query (read) with one or many references as score1, ref_begin1, ref_end1, read_begin1, read_end1 and the CIGAR (= X I D, SSW's length << 4 | code values too). Found as parasail finds it: a forward run of the striped Smith-Waterman for the score and the end, a run over the reversed prefixes for the begin, a traceback run over the aligned part; each tries 8 bits and then 16 (score size 2), and where 16 bits saturate there is no result (parasail returns NULL; found = false). Gap penalties: a gap of length k costs open + (k - 1) * extend. Matrix: as in parasail_align (built-in name, matrix file text, position-specific matrix whose rows are the query letters, or match / mismatch). Where parasail would read outside its traceback table or the query (possible with position-specific matrices) the call is refused. No secondary score (parasail computes none). VERIFICATION: equal to parasail_ssw* of the parasail 1.3.4 Python package (AVX2; SSE4.1 and SSE2 under qemu), the Ubuntu parasail 2.6.2 library and aarch64 / ppc64le builds of parasail 2.6.2 under qemu (NEON, AltiVec) on recorded cases.")]
    public static ParasailSswToolResult ParasailSswAlign(
        [Description("The query, parasail's read (s1).")] string query,
        [Description("The references (parasail s2), at least one; every one is aligned with the query.")] string[] references,
        [Description("Penalty of the first gap position (>= 0; default 3).")] int open = 3,
        [Description("Penalty of each further gap position (>= 0; default 1).")] int extend = 1,
        [Description("A built-in parasail matrix name, or the text of a matrix file (several lines); omitted: match / mismatch.")] string? matrix = null,
        [Description("Score of an identical pair when no matrix is given (default 2).")] int match = 2,
        [Description("Score of a different pair when no matrix is given (default -2).")] int mismatch = -2,
        [Description("parasail_ssw_init's score_size: 0 = 8 bits only, 1 = 16 bits only, 2 (default, parasail_ssw) = 8 then 16 bits.")] int scoreSize = 2,
        [Description("Vector width: avx2 (default, 256 bits), sse41, sse2, altivec or neon (128 bits).")] string instructionSet = "avx2",
        CancellationToken cancellationToken = default)
    {
        RequireSequence(query, nameof(query));
        if (references is null || references.Length == 0)
            throw new ArgumentException("At least one reference is required.", nameof(references));
        foreach (string r in references)
            RequireSequence(r, nameof(references));
        if (scoreSize is < 0 or > 2)
            throw new ArgumentException("score_size is 0, 1 or 2.", nameof(scoreSize));
        var set = ResolveInstructionSet(instructionSet);
        var pm = ResolveParasailMatrix(matrix, references.Prepend(query), match, mismatch, caseSensitive: false);
        if (references.Any(r => (long)Math.Max(query.Length, pm.IsPssm ? pm.Length : 0) * r.Length > ParasailMaxCells))
            throw new ArgumentException($"Query length x reference length must be <= {ParasailMaxCells} cells.", nameof(references));

        var profile = new ParasailSswProfile(query, pm, (ParasailSswScoreSize)scoreSize, set);
        var items = new ParasailSswItem[references.Length];
        for (int k = 0; k < references.Length; k++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            var r = profile.Align(references[k], open, extend);
            items[k] = r is null
                ? new ParasailSswItem(false, null, null, null, null, null, null, null)
                : new ParasailSswItem(true, r.Score, r.ReferenceBegin, r.ReferenceEnd, r.ReadBegin, r.ReadEnd, r.CigarText, [.. r.Cigar.Select(c => (long)c)]);
        }

        return new ParasailSswToolResult(items.Length, items);
    }

    [McpServerTool(Name = "parasail_stats_command", Title = "parasail_stats 2.6.2 - sequence file statistics", ReadOnly = true)]
    [Description("The program parasail_stats of parasail 2.6.2 (parasail_stats file) as a function of its command line and the files it names (ParasailStatsProgram.Run): for a FASTA / FASTQ file, plain or gzip-compressed, the sequence count, character count, shortest, longest, mean length and standard deviation of the lengths (parasail's sample values, Welford). The records are those kseq reads; a gzip file is read as zlib's gzread reads it in calls of 16384 bytes, so a truncated or damaged one gives what the program still reads. A file name starting with stdin reads the standard input. Returns the exit status, standard output and standard error with the program's messages. VERIFICATION: exit status, standard output and standard error equal the Ubuntu parasail_stats 2.6.2 on recorded command lines, damaged gzip files among them.")]
    public static ParasailStatsCommandResultDto ParasailStatsCommand(
        [Description("The command-line arguments of parasail_stats, one per element: the file name.")] string[] arguments,
        [Description("The text of the input files the arguments name: file name -> FASTA / FASTQ text.")] Dictionary<string, string>? files = null,
        [Description("Binary input files (for example gzip-compressed FASTA): file name -> base64.")] Dictionary<string, string>? binaryFiles = null,
        [Description("Text piped to the program (read when the file name starts with stdin).")] string? standardInput = null,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(arguments);
        if (arguments.Any(a => a is null))
            throw new ArgumentException("An argument is null.", nameof(arguments));
        var result = ParasailStatsProgram.Run(arguments, CommandFiles(files, binaryFiles), standardInput is null ? null : Encoding.UTF8.GetBytes(standardInput), cancellationToken);
        return new ParasailStatsCommandResultDto(result.ExitCode, result.StdOut, result.StdErr);
    }
}
