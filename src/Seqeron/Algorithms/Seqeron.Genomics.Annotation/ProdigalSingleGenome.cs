// Prodigal command-line options needed to reproduce a whole `prodigal` run on a set of contigs (B17 WP21 for B11's
// port): -n (force the non-Shine-Dalgarno start trainer), -m (mask runs of N) and per-record prediction with the
// partial flags, as in Prodigal 2.6.3 main.c / sequence.c / node.c (hyattpd/Prodigal).
namespace Seqeron.Genomics.Annotation;

public static partial class GenomeAnnotator
{
    /// <summary>
    /// <see cref="TrainRbsModel(IEnumerable{string}, int)"/> with Prodigal's <c>-n</c> and <c>-m</c> options. As
    /// <c>prodigal</c>, only the first about 32 Mb of the input are trained on (see the overload with
    /// <c>fastaLineWidth</c>, here 60).
    /// </summary>
    /// <param name="records">Non-empty records; the concatenation must be ≥ 20 000 nt.</param>
    /// <param name="forceNonShineDalgarno">Prodigal <c>-n</c>: bypass the Shine-Dalgarno decision and run the motif trainer.</param>
    /// <param name="maskNRuns">Prodigal <c>-m</c>: no training gene may run across a masked run of N.</param>
    /// <param name="translationTable">Prodigal translation table (default 11).</param>
    /// <exception cref="ArgumentException">The concatenation is shorter than 20 000 nt, a record is empty, or the table is unsupported.</exception>
    public static RbsModel TrainRbsModel(IEnumerable<string> records, bool forceNonShineDalgarno, bool maskNRuns, int translationTable = 11)
        => TrainRbsModel(records, forceNonShineDalgarno, maskNRuns, translationTable, DefaultFastaLineWidth);

    /// <summary>The sequence line width assumed for a FASTA input of <c>prodigal</c> when none is given.</summary>
    public const int DefaultFastaLineWidth = 60;

    /// <summary>
    /// Prodigal training with <c>-n</c> and <c>-m</c> on a multi-record FASTA input. <c>read_seq_training</c> stops after the
    /// first input line at which the training sequence (records and 12-nt spacers) reaches 31,990,000 nt
    /// (<c>MAX_SEQ - MAX_LINE</c>), so the cut depends on the line width of the file; lines longer than 9999 characters
    /// are read in pieces.
    /// </summary>
    /// <param name="records">Non-empty records; the training sequence must be ≥ 20 000 nt.</param>
    /// <param name="forceNonShineDalgarno">Prodigal <c>-n</c>: bypass the Shine-Dalgarno decision and run the motif trainer.</param>
    /// <param name="maskNRuns">Prodigal <c>-m</c>: no training gene may run across a masked run of N.</param>
    /// <param name="translationTable">Prodigal translation table.</param>
    /// <param name="fastaLineWidth">Bases per sequence line of the FASTA file; <see cref="int.MaxValue"/> for one line per record.</param>
    /// <exception cref="ArgumentException">The training sequence is shorter than 20 000 nt, a record is empty, or the table is unsupported.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="fastaLineWidth"/> is below 1.</exception>
    public static RbsModel TrainRbsModel(IEnumerable<string> records, bool forceNonShineDalgarno, bool maskNRuns, int translationTable,
        int fastaLineWidth)
    {
        var list = RequireRecords(records);
        ArgumentOutOfRangeException.ThrowIfLessThan(fastaLineWidth, 1);
        ProdigalEngine.CodonRules.For(translationTable);
        var (joined, read) = ProdigalEngine.TrainingInput(list, fastaLineWidth);
        if (joined.Length < 20000)
            throw new ArgumentException("Prodigal training needs at least 20000 nt.", nameof(records));
        return ProdigalEngine.Train(joined, translationTable, forceNonShineDalgarno, maskNRuns ? ProdigalEngine.NRunMasks(read) : null);
    }

    /// <summary>
    /// Genes of one record under a trained single-genome model, as the prediction pass of <c>prodigal</c> reports them
    /// (complete dynamic-programming gene model; genes running off the record are partial, <c>Attributes["partial"]</c>).
    /// </summary>
    /// <param name="dnaSequence">Record sequence.</param>
    /// <param name="model">A model with a coding model (<see cref="TrainRbsModel(IEnumerable{string}, bool, bool, int)"/>).</param>
    /// <param name="maskNRuns">Prodigal <c>-m</c>.</param>
    /// <param name="prefix">Gene id prefix.</param>
    /// <exception cref="ArgumentException">The sequence is empty or the model has no coding model.</exception>
    public static IReadOnlyList<GeneAnnotation> PredictGenesProdigal(string dnaSequence, RbsModel model, bool maskNRuns, string prefix = "gene")
    {
        ArgumentException.ThrowIfNullOrEmpty(dnaSequence);
        ArgumentNullException.ThrowIfNull(model);
        if (model.GeneDc is null)
            throw new ArgumentException("A model with a coding model is required (gene-set models cannot be used).", nameof(model));
        var genes = ProdigalEngine.RunDp(dnaSequence, model, model.TranslationTable, maskNRuns ? ProdigalEngine.NRunMasks([dnaSequence]) : null);
        return EmitDpGenes(genes, dnaSequence, prefix, model.TranslationTable, partialAndModel: model.Name ?? "single").ToList();
    }
}

internal static partial class ProdigalEngine
{
    private const int MaskSize = 50;

    // sequence.h MAX_SEQ and MAX_LINE
    private const int MaxSequence = 32_000_000, MaxLine = 10_000;

    /// <summary>
    /// Prodigal <c>read_seq_training</c> on a FASTA file with <paramref name="lineWidth"/> bases per line: the training
    /// sequence and the (possibly cut) records read into it. Reading stops after the first header or sequence line (piece of
    /// at most <c>MAX_LINE - 1</c> characters) with <c>length + MAX_LINE &gt;= MAX_SEQ</c>; the closing spacer is added
    /// whenever a second header was read.
    /// </summary>
    internal static (string Sequence, IReadOnlyList<string> Records) TrainingInput(IReadOnlyList<string> records, int lineWidth)
    {
        const long limit = MaxSequence - MaxLine;
        var read = new List<string>(records.Count);
        long length = 0;
        bool emptyLast = false; // stopped on a header line: its record contributes nothing but the closing spacer
        for (int i = 0; i < records.Count; i++)
        {
            if (i > 0)
            {
                length += RecordSpacer.Length;
                if (length >= limit)
                {
                    emptyLast = true;
                    break;
                }
            }

            string record = records[i];
            if (length + record.Length < limit)
            {
                read.Add(record);
                length += record.Length;
                continue;
            }

            long needed = limit - length, lineStart = (needed - 1) / lineWidth * lineWidth;
            long pieces = (needed - lineStart + MaxLine - 2) / (MaxLine - 1);
            long end = lineStart + Math.Min(pieces * (MaxLine - 1), lineWidth);
            read.Add(end >= record.Length ? record : record[..(int)end]);
            length += read[^1].Length;
            if (length >= limit)
            {
                string cut = ConcatenateRecords(read);
                return (cut, read);
            }
        }

        if (emptyLast)
            return (string.Concat(read.Select(r => r + RecordSpacer)) + RecordSpacer, read);
        return (ConcatenateRecords(read), read);
    }

    /// <summary>
    /// Prodigal <c>read_seq_training</c> / <c>next_seq_multi</c> with <c>-m</c>: runs of at least 50 N, recorded when a
    /// non-N base follows (a run that reaches the end of the input is not masked). Over several records the coordinates are
    /// those of <see cref="ConcatenateRecords"/>; the spacer neither starts nor ends a run, so a run continues across it.
    /// </summary>
    internal static List<(int Begin, int End)> NRunMasks(IReadOnlyList<string> records)
    {
        var masks = new List<(int, int)>();
        int length = 0, begin = -1;
        foreach (var record in records)
        {
            foreach (char c in record)
            {
                bool n = c is 'N' or 'n';
                if (!n && begin >= 0)
                {
                    if (length - begin >= MaskSize) masks.Add((begin, length - 1));
                    begin = -1;
                }

                if (n && begin < 0) begin = length;
                length++;
            }

            if (records.Count > 1) length += RecordSpacer.Length;
        }

        return masks;
    }
}
