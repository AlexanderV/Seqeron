using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>A chromosome of a ChromHMM chromosome-length table.</summary>
public record ChromatinChromosomeLengthDto(string Chromosome, int Length);

/// <summary>A named text file (read file, control file, model file or ChromHMM output file).</summary>
public record ChromatinTextFileDto(string Name, string Text, string? Base64 = null);

/// <summary>A sub-directory of the MergeBinary input.</summary>
public record ChromatinFileSetDto(string Name, IReadOnlyList<ChromatinTextFileDto> Files);

/// <summary>One cell type x chromosome of binarize_chromatin_reads.</summary>
public record ChromatinBinarizedChromosomeDto(
    string Cell, string Chromosome, IReadOnlyList<string> Marks, int[][]? Binary, int[][]? Signal, int[][]? ControlSignal,
    IReadOnlyList<ChromatinTextFileDto> BinaryFiles);

/// <summary>Result of binarize_chromatin_reads.</summary>
public record BinarizeChromatinReadsResult(IReadOnlyList<ChromatinBinarizedChromosomeDto> Chromosomes);

/// <summary>Result of merge_chromatin_binary / convert_gene_table: the output files.</summary>
public record ChromatinFilesResult(IReadOnlyList<ChromatinTextFileDto> Files);

/// <summary>One step of prune_chromatin_states (1-based state numbers).</summary>
public record ChromatinPruningStepDto(
    int StateCount, int EliminatedState, double TotalAgreement, IReadOnlyList<int> RetainedStates, string FileName, string Model);

/// <summary>Result of prune_chromatin_states.</summary>
public record PruneChromatinStatesResult(IReadOnlyList<ChromatinPruningStepDto> Steps);

/// <summary>A sequence of eval_chromatin_subset: binarized marks (model mark order) and the full-data assignment.</summary>
public record ChromatinSubsetSequenceDto(
    int[][] Bins, int[]? States = null, double[][]? Posterior = null, IReadOnlyList<ChromatinSegmentDto>? Segments = null);

/// <summary>Result of eval_chromatin_subset.</summary>
public record EvalChromatinSubsetResult(
    string IncludeMarks, IReadOnlyList<string> Marks, double[][] Confusion, double?[][] Normalized, string Text);

/// <summary>
/// MCP tools for the ChromHMM pre-processing and model-selection commands (BinarizeBed/BinarizeBam, MergeBinary,
/// ConvertGeneTable, StatePruning, EvalSubset); each delegates to <see cref="EpigeneticsAnalyzer"/> (EPIGEN-CHROM-001, audit R2-A4).
/// </summary>
public partial class AnnotationTools
{
    /// <summary>ChromHMM BinarizeBed / BinarizeBam.</summary>
    [McpServerTool(Name = "binarize_chromatin_reads", Title = "Epigenetics — Binarize Aligned Reads for ChromHMM", ReadOnly = true)]
    [Description("ChromHMM BinarizeBed / BinarizeBam (v1.28): bins aligned reads (BED text, SAM text with format 'sam', or binary BAM files with format 'bam': each file gives its bytes as base64 and is processed as the SAM text samtools view -h prints for it) and calls a mark present when the bin read count reaches the Poisson threshold (tail probability p, lambda = mean count, or the control-scaled local mean), reproducing ChromHMM.jar byte for byte. Input: the chromosome-length table, the cell-mark-file table text (cell TAB mark TAB file [TAB controlfile]) and the files (name, text). Returns, per cell type and chromosome, the 0/1/2 matrix (2 = mark without data), the read counts and the control counts.")]
    public static BinarizeChromatinReadsResult BinarizeChromatinReads(
        [Description("Chromosome-length table")] IReadOnlyList<ChromatinChromosomeLengthDto> chromosomeLengths,
        [Description("Cell-mark-file table text: cell, mark, read file, optional control file (tab separated)")] string cellMarkTable,
        [Description("The read and control files named in the table (text; with format 'bam' the BAM bytes as base64)")] IReadOnlyList<ChromatinTextFileDto> files,
        [Description("'bed' (default), 'sam' (SAM text) or 'bam' (binary BAM files given as base64)")] string format = "bed",
        [Description("Bin size (-b)")] int binSize = 200,
        [Description("Shift of the 5' end (-n); default 100")] int? shift = null,
        [Description("Use the read/interval centre (-center)")] bool center = false,
        [Description("Subtracted from the start (-s)")] int offsetStart = 0,
        [Description("Subtracted from the end (-e)")] int offsetEnd = 1,
        [Description("Poisson tail probability (-p)")] double poissonThreshold = 0.0001,
        [Description("Also require count >= fold * lambda (-f; 0 = off)")] double foldThreshold = 0,
        [Description("Also require count >= this (-g; 0 = off)")] double signalThreshold = 0,
        [Description("Strict threshold (-strictthresh)")] bool strictThreshold = false,
        [Description("Control pseudocount (-u)")] int controlPseudocount = 1,
        [Description("Control smoothing half-width in bins (-w)")] int controlFlankWidth = 5,
        [Description("Every overlapped bin is present (-peaks)")] bool peaks = false,
        [Description("Prefix chromosome names with chr (-addchr)")] bool addChr = false,
        [Description("One cell 'genome' with marks cell_mark (-stacked)")] bool stacked = false,
        [Description("BED only: 0-based columns chrom,start,end[,strand] (-colfields)")] string? columnFields = null,
        [Description("SAM only: paired-end reads (-paired)")] bool paired = false,
        [Description("SAM only: single-end and paired-end reads (-mixed)")] bool mixed = false,
        [Description("Rows [k*size,(k+1)*size) of the table only (-splitcols -k)")] int? splitColumnsIndex = null,
        [Description("Table rows per column split (-m)")] int splitColumnsSize = 10,
        [Description("Peaks only: produce only this row split (-peaks -i)")] int? peaksRowSplitIndex = null,
        [Description("Bins per row split (-j) of the peak split and of the returned binary files; 0 = one file per chromosome")] int splitRowsBins = 0,
        [Description("gzip the returned binary files (-gzip): names end in .gz and carry the gzip bytes as base64")] bool gzip = false)
    {
        ArgumentNullException.ThrowIfNull(chromosomeLengths);
        ArgumentNullException.ThrowIfNull(files);
        bool bam = string.Equals(format, "bam", StringComparison.OrdinalIgnoreCase);
        var readFormat = bam ? EpigeneticsAnalyzer.ChromHmmReadFormat.Sam : ParseDmrChoice(format, nameof(format),
            ("bed", EpigeneticsAnalyzer.ChromHmmReadFormat.Bed), ("sam", EpigeneticsAnalyzer.ChromHmmReadFormat.Sam));
        var options = new EpigeneticsAnalyzer.ChromHmmBinarizeReadsOptions
        {
            BinSize = binSize, Shift = shift, Center = center, OffsetStart = offsetStart, OffsetEnd = offsetEnd,
            PoissonThreshold = poissonThreshold, FoldThreshold = foldThreshold, SignalThreshold = signalThreshold,
            StrictThreshold = strictThreshold, ControlPseudocount = controlPseudocount, ControlFlankWidth = controlFlankWidth,
            Peaks = peaks, AddChr = addChr, Stacked = stacked, ColumnFields = columnFields, Paired = paired, Mixed = mixed,
            SplitColumnsIndex = splitColumnsIndex, SplitColumnsSize = splitColumnsSize, PeaksRowSplitIndex = peaksRowSplitIndex,
            SplitRowsBins = splitRowsBins > 0 ? splitRowsBins : new EpigeneticsAnalyzer.ChromHmmBinarizeReadsOptions().SplitRowsBins
        };
        var lengths = chromosomeLengths.Select(c => new EpigeneticsAnalyzer.ChromHmmChromosomeLength(c.Chromosome, c.Length)).ToList();
        var result = bam
            ? EpigeneticsAnalyzer.BinarizeBam(lengths, cellMarkTable, ToBamFileMap(files, nameof(files)), options)
            : EpigeneticsAnalyzer.BinarizeReads(readFormat, lengths, cellMarkTable, ToFileMap(files, nameof(files)), options);
        return new BinarizeChromatinReadsResult(result.Select(r => new ChromatinBinarizedChromosomeDto(
            r.Cell, r.Chromosome, r.Marks, r.Binary, r.Signal, r.ControlSignal,
            ToFileDtos(r.ToBinaryFiles(splitRowsBins), gzip))).ToList());
    }

    /// <summary>ChromHMM MergeBinary.</summary>
    [McpServerTool(Name = "merge_chromatin_binary", Title = "Epigenetics — Merge Binarized ChromHMM Files", ReadOnly = true)]
    [Description("ChromHMM MergeBinary (v1.28): column-wise merge of binarized (or signal) files of different mark subsets held in several sub-directories; files with the same cell/chromosome header are merged, a sub-directory without the file contributes 0. Marks must be unique across the sets; sets are merged in ordinal name order. Optional row splitting (-splitrows -j; all rows are written, unlike the plain-text mode of ChromHMM v1.28 that keeps only the first row of each split).")]
    public static ChromatinFilesResult MergeChromatinBinary(
        [Description("Sub-directories (name, files)")] IReadOnlyList<ChromatinFileSetDto> sets,
        [Description("File type: only files whose name contains _type are used (-t)")] string fileType = "binary",
        [Description("Rows per output file (-splitrows -j); 0 = one file per cell and chromosome")] int rowsPerFile = 0,
        [Description("gzip the returned files (-gzip): names end in .gz and carry the gzip bytes as base64")] bool gzip = false)
    {
        ArgumentNullException.ThrowIfNull(sets);
        var merged = EpigeneticsAnalyzer.MergeBinary(
            sets.Select(s => new EpigeneticsAnalyzer.ChromHmmFileSet(s.Name, ToFileMap(s.Files, nameof(sets)))).ToList(),
            fileType, rowsPerFile);
        return new ChromatinFilesResult(ToFileDtos(merged, gzip));
    }

    /// <summary>ChromHMM ConvertGeneTable.</summary>
    [McpServerTool(Name = "convert_gene_table", Title = "Epigenetics — Convert Gene Table to ChromHMM Annotations", ReadOnly = true)]
    [Description("ChromHMM ConvertGeneTable (v1.28): converts a UCSC RefSeq-style gene table (or bigGenePred) into TSS, TES, Gene, Exon and promoter-window BED files and TSS/TES anchor files for chromatin_overlap_enrichment / chromatin_neighborhood_enrichment. Returns the files under ChromHMM's names (prefix + TSS/TES/Gene/Exon/TSS2kb + . + assembly).")]
    public static ChromatinFilesResult ConvertGeneTable(
        [Description("Gene table text")] string geneTable,
        [Description("Chromosome-length table")] IReadOnlyList<ChromatinChromosomeLengthDto> chromosomeLengths,
        [Description("Output file prefix")] string prefix = "",
        [Description("Assembly name (e.g. hg19)")] string assembly = "hg19",
        [Description("Promoter half-window in bp (-w)")] int promoterWindow = 2000,
        [Description("The table has no leading bin column (-nobin)")] bool noBin = false,
        [Description("The table has no header line (-noheader)")] bool noHeader = false,
        [Description("The table is bigGenePred (-biggenepred)")] bool bigGenePred = false)
    {
        ArgumentNullException.ThrowIfNull(chromosomeLengths);
        var annotations = EpigeneticsAnalyzer.ConvertGeneTable(
            geneTable, chromosomeLengths.Select(c => new EpigeneticsAnalyzer.ChromHmmChromosomeLength(c.Chromosome, c.Length)).ToList(),
            new EpigeneticsAnalyzer.ChromHmmGeneTableOptions
            {
                PromoterWindow = promoterWindow, NoBin = noBin, NoHeader = noHeader, BigGenePred = bigGenePred
            });
        return new ChromatinFilesResult(ToFileDtos(annotations.ToFiles(prefix, assembly, promoterWindow)));
    }

    /// <summary>ChromHMM StatePruning.</summary>
    [McpServerTool(Name = "prune_chromatin_states", Title = "Epigenetics — Prune Chromatin States", ReadOnly = true)]
    [Description("ChromHMM StatePruning (v1.28): greedily prunes states from the highest-likelihood model, removing at each step the state whose removal keeps the largest total agreement (minus Euclidean distance, or correlation) of the states of all other models with their closest remaining state; returns the nested initialization model files elim_N_<model> (for learn_chromatin_model with initialization 'load'). Model file names must start with model_; the order of the list decides ties.")]
    public static PruneChromatinStatesResult PruneChromatinStates(
        [Description("Model files (name, ChromHMM model text); names start with model_")] IReadOnlyList<ChromatinTextFileDto> models,
        [Description("Euclidean distance (default); false = -correlation")] bool euclidean = true)
    {
        ArgumentNullException.ThrowIfNull(models);
        var steps = EpigeneticsAnalyzer.StatePruning(
            models.Select(m => new EpigeneticsAnalyzer.ChromHmmModelFile(m.Name, m.Text)).ToList(), euclidean);
        return new PruneChromatinStatesResult(steps.Select(s => new ChromatinPruningStepDto(
            s.StateCount, s.EliminatedState, s.TotalAgreement, s.RetainedStates, s.FileName, s.Text)).ToList());
    }

    /// <summary>ChromHMM EvalSubset.</summary>
    [McpServerTool(Name = "eval_chromatin_subset", Title = "Epigenetics — Evaluate a Mark Subset", ReadOnly = true)]
    [Description("ChromHMM EvalSubset (v1.28): applies the model to the data with the excluded marks treated as missing and cross-tabulates each bin's state against its state with all marks (hard: states or segments; soft: posterior). includeMarks is a 0/1 string in the model's mark order; data columns must be in the model's mark order. Returns the confusion counts, the row-normalized matrix and ChromHMM's confusion file text. many / scaleBeta / lowMemory are the jar's -many (emission products rescaled mark by mark; for hundreds of marks), -scalebeta (backward variables normalised, alpha/beta floored at 1e-300) and -lowmem (one sequence's emission table at a time; same numbers) switches.")]
    public static EvalChromatinSubsetResult EvalChromatinSubset(
        [Description("ChromHMM model file text")] string model,
        [Description("Sequences: bins (0/1/2 per model mark) and the all-marks assignment: states (1-based per bin), segments (1-based state; with binSize) or posterior")] IReadOnlyList<ChromatinSubsetSequenceDto> sequences,
        [Description("0/1 per model mark: marks to keep")] string includeMarks,
        [Description("Bin size of the segments (-b)")] int binSize = 200,
        [Description("State label letter of the model header (E for emission order)")] string stateLabel = "E",
        [Description("-many: numerically stable emission procedure (needed with several hundred marks)")] bool many = false,
        [Description("-scalebeta: rescale the backward variables by their sum and floor alpha/beta at 1e-300")] bool scaleBeta = false,
        [Description("-lowmem: hold the emission table of one sequence at a time (identical result)")] bool lowMemory = false)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (stateLabel is not { Length: 1 })
            throw new ArgumentException("The state label must be one character.", nameof(stateLabel));
        var parsed = ParseChromHmm(model);
        var converted = sequences.Select(s =>
        {
            IReadOnlyList<int>? states = s.States?.Select(v => v - 1).ToArray();
            if (states == null && s.Segments != null)
                states = EpigeneticsAnalyzer.ChromHmmSubsetSequence.StatesFromSegments(
                    s.Segments.Select(g => new EpigeneticsAnalyzer.ChromatinSegment(g.Start, g.End, g.State - 1, string.Empty)), binSize, s.Bins.Length);
            return new EpigeneticsAnalyzer.ChromHmmSubsetSequence
            {
                Bins = s.Bins.Select(r => (IReadOnlyList<int>)r).ToArray(),
                States = states,
                Posterior = s.Posterior?.Select(r => (IReadOnlyList<double>)r).ToArray()
            };
        }).ToList();
        var result = EpigeneticsAnalyzer.EvalSubset(parsed, converted, includeMarks,
            new EpigeneticsAnalyzer.ChromHmmEvalSubsetOptions { Many = many, ScaleBeta = scaleBeta, LowMemory = lowMemory });
        return new EvalChromatinSubsetResult(result.IncludeMarks, result.MarkNames, result.Confusion,
            result.Normalized.Select(r => r.Select(v => double.IsNaN(v) ? (double?)null : v).ToArray()).ToArray(),
            result.ToText(stateLabel[0]));
    }

    private static Dictionary<string, string> ToFileMap(IReadOnlyList<ChromatinTextFileDto> files, string parameter)
    {
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (var f in files)
        {
            // a gzip file (name ending in .gz) arrives as base64 bytes and is decompressed as the jar reads it; without Base64 the text is taken as it is
            string text = f.Base64 is null ? f.Text : EpigeneticsAnalyzer.ReadChromHmmText(f.Name, Convert.FromBase64String(f.Base64));
            if (!map.TryAdd(f.Name, text))
                throw new ArgumentException($"The file name '{f.Name}' occurs twice.", parameter);
        }

        return map;
    }

    private static Dictionary<string, byte[]> ToBamFileMap(IReadOnlyList<ChromatinTextFileDto> files, string parameter)
    {
        var map = new Dictionary<string, byte[]>(StringComparer.Ordinal);
        foreach (var f in files)
        {
            if (f.Base64 is null)
                throw new ArgumentException($"The BAM file '{f.Name}' needs its bytes as base64 (the Base64 field).", parameter);
            if (!map.TryAdd(f.Name, Convert.FromBase64String(f.Base64)))
                throw new ArgumentException($"The file name '{f.Name}' occurs twice.", parameter);
        }

        return map;
    }

    private static List<ChromatinTextFileDto> ToFileDtos(IEnumerable<EpigeneticsAnalyzer.ChromHmmTextFile> files, bool gzip = false)
        => files.Select(f => gzip ? new ChromatinTextFileDto(f.GzipName, f.Text, Convert.ToBase64String(f.ToBytes(true))) : new ChromatinTextFileDto(f.Name, f.Text)).ToList();
}
