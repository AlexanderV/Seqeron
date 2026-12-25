// Prodigal command-line options needed to reproduce a whole `prodigal` run on a set of contigs (B17 WP21 for B11's
// port): -n (force the non-Shine-Dalgarno start trainer), -m (mask runs of N) and per-record prediction with the
// partial flags, as in Prodigal 2.6.3 main.c / sequence.c / node.c (hyattpd/Prodigal).
namespace Seqeron.Genomics.Annotation;

public static partial class GenomeAnnotator
{
    /// <summary>
    /// <see cref="TrainRbsModel(IEnumerable{string}, int)"/> with Prodigal's <c>-n</c> and <c>-m</c> options.
    /// </summary>
    /// <param name="records">Non-empty records; the concatenation must be ≥ 20 000 nt.</param>
    /// <param name="forceNonShineDalgarno">Prodigal <c>-n</c>: bypass the Shine-Dalgarno decision and run the motif trainer.</param>
    /// <param name="maskNRuns">Prodigal <c>-m</c>: no training gene may run across a masked run of N.</param>
    /// <param name="translationTable">Prodigal translation table (default 11).</param>
    /// <exception cref="ArgumentException">The concatenation is shorter than 20 000 nt, a record is empty, or the table is unsupported.</exception>
    public static RbsModel TrainRbsModel(IEnumerable<string> records, bool forceNonShineDalgarno, bool maskNRuns, int translationTable = 11)
    {
        var list = RequireRecords(records);
        ProdigalEngine.CodonRules.For(translationTable);
        string joined = ProdigalEngine.ConcatenateRecords(list);
        if (joined.Length < 20000)
            throw new ArgumentException("Prodigal training needs at least 20000 nt.", nameof(records));
        return ProdigalEngine.Train(joined, translationTable, forceNonShineDalgarno, maskNRuns ? ProdigalEngine.NRunMasks(list) : null);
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
