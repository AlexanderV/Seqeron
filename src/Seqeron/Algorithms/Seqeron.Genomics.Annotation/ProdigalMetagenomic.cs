using System.Globalization;
using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// ANNOT-GENE-001 (B11 F67): Prodigal metagenomic procedure (-p meta) with clean-room models. The procedure (GC window, the model
// with the best dynamic-programming path score wins, short-fragment scoring penalties) is the specification of Prodigal 2.6.3
// (Hyatt et al. 2010, 2012; main.c / node.c read as spec only); the models are trained by this library (TrainRbsModel, the
// Prodigal training procedure of F44/F54/F55) on RefSeq genomes, never Prodigal's GPLv3 tables (metagenomic.c).

public sealed partial class RbsModel
{
    /// <summary>Short identifier of a built-in or parsed model (genome accession); null for a model trained in memory.</summary>
    public string? Name { get; internal init; }

    /// <summary>Free-text description (organism, GC, translation table); null for a model trained in memory.</summary>
    public string? Description { get; internal init; }

    /// <summary>GC fraction (0..1) of the genome the model was trained on; Prodigal's metagenomic GC window compares the sequence to it.</summary>
    public double TrainingGcContent => GcContent;

    /// <summary>
    /// Writes the complete model (every Prodigal training field: GC, translation table, SD usage, start-type, RBS-bin, upstream-composition
    /// and dicodon weights, motif weights) as tab-separated text that <see cref="ParseModels"/> reads back exactly (shortest round-trip
    /// doubles). One <c>@model</c> block per model; <c>#</c> lines are comments.
    /// </summary>
    /// <param name="name">Identifier written to the header (default <see cref="Name"/>).</param>
    /// <param name="description">Description written to the header (default <see cref="Description"/>).</param>
    /// <exception cref="InvalidOperationException">The model has no coding (dicodon) model, i.e. it was trained from a gene set.</exception>
    public IReadOnlyList<string> ToModelText(string? name = null, string? description = null)
    {
        if (GeneDc is null) throw new InvalidOperationException("A model without a coding (dicodon) model cannot be written (gene-set model).");
        static string F(double v) => v.ToString("R", CultureInfo.InvariantCulture);
        static string Row(string key, IEnumerable<double> v) => key + "\t" + string.Join('\t', v.Select(F));
        var upsilon = new List<double>(128);
        for (int i = 0; i < 32; i++) for (int j = 0; j < 4; j++) upsilon.Add(UpsComp[i, j]);
        double mode = MotWt.GroupBy(v => v).OrderByDescending(g => g.Count()).ThenBy(g => g.Key).First().Key;
        var sparse = new List<string>();
        for (int i = 0; i < MotWt.Length; i++) if (MotWt[i] != mode) sparse.Add($"{i}:{F(MotWt[i])}");
        return new[]
        {
            $"@model\t{name ?? Name ?? "model"}\t{description ?? Description ?? ""}",
            $"table\t{TranslationTable}",
            $"gc\t{F(GcContent)}",
            $"uses_sd\t{(UsesShineDalgarno ? 1 : 0)}",
            $"no_mot\t{F(NoMotifWeight)}",
            Row("bias", Bias), Row("type_wt", TypeWt), Row("rbs_wt", RbsWt), Row("ups_comp", upsilon), Row("gene_dc", GeneDc),
            Row("rbs_in_genes", BinFrequencyInGenes), Row("rbs_background", BinFrequencyBackground), Row("type_in_genes", TypeFrequencyInGenes),
            $"mot_wt\t{F(mode)}\t{sparse.Count}" + (sparse.Count == 0 ? "" : "\t" + string.Join('\t', sparse)),
        };
    }

    /// <summary>Parses the <see cref="ToModelText"/> format (one or more <c>@model</c> blocks; <c>#</c> and blank lines skipped).</summary>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="FormatException">A block is incomplete, repeated or malformed.</exception>
    public static IReadOnlyList<RbsModel> ParseModels(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var models = new List<RbsModel>();
        string? name = null, description = null;
        Dictionary<string, string[]>? fields = null;
        void Flush()
        {
            if (fields is not null) models.Add(Build(name!, description!, fields));
            fields = null;
        }

        foreach (string raw in lines)
        {
            string line = raw.TrimEnd('\r', '\n');
            if (line.Length == 0 || line[0] == '#') continue;
            string[] p = line.Split('\t');
            if (p[0] == "@model")
            {
                Flush();
                if (p.Length < 2) throw new FormatException("@model needs a name.");
                name = p[1]; description = p.Length > 2 ? p[2] : "";
                fields = new Dictionary<string, string[]>(StringComparer.Ordinal);
            }
            else if (fields is null) throw new FormatException("Model row before the first @model.");
            else if (!fields.TryAdd(p[0], p[1..])) throw new FormatException($"Model '{name}': repeated field '{p[0]}'.");
        }

        Flush();
        if (models.Count == 0) throw new FormatException("No @model block found.");
        return models;
    }

    private static RbsModel Build(string name, string description, Dictionary<string, string[]> f)
    {
        string[] Need(string key, int count)
        {
            if (!f.TryGetValue(key, out var v)) throw new FormatException($"Model '{name}': missing '{key}'.");
            if (count >= 0 && v.Length != count) throw new FormatException($"Model '{name}': '{key}' needs {count} values, found {v.Length}.");
            return v;
        }

        static double D(string s) => double.Parse(s, NumberStyles.Float, CultureInfo.InvariantCulture);
        double[] Doubles(string key, int count) => Need(key, count).Select(D).ToArray();

        int table = int.Parse(Need("table", 1)[0], CultureInfo.InvariantCulture);
        ProdigalEngine.CodonRules.For(table);
        var ups = Doubles("ups_comp", 128);
        var upsComp = new double[32, 4];
        for (int i = 0; i < 128; i++) upsComp[i / 4, i % 4] = ups[i];
        var mot = Need("mot_wt", -1);
        if (mot.Length < 2) throw new FormatException($"Model '{name}': mot_wt needs a default and a count.");
        var motWt = new double[16 * 4096];
        Array.Fill(motWt, D(mot[0]));
        int n = int.Parse(mot[1], CultureInfo.InvariantCulture);
        if (mot.Length != 2 + n) throw new FormatException($"Model '{name}': mot_wt lists {mot.Length - 2} entries, expected {n}.");
        for (int i = 0; i < n; i++)
        {
            int c = mot[2 + i].IndexOf(':');
            int idx = int.Parse(mot[2 + i].AsSpan(0, c), CultureInfo.InvariantCulture);
            if (c < 0 || idx < 0 || idx >= motWt.Length) throw new FormatException($"Model '{name}': bad mot_wt entry '{mot[2 + i]}'.");
            motWt[idx] = D(mot[2 + i][(c + 1)..]);
        }

        double[] Free(string key) => Need(key, -1).Select(D).ToArray();
        return new RbsModel(D(Need("gc", 1)[0]), Doubles("bias", 3), Doubles("type_wt", 3), Doubles("rbs_wt", 28), upsComp, Doubles("gene_dc", 4096),
            Need("uses_sd", 1)[0] == "1", Free("rbs_in_genes"), Free("rbs_background"), Free("type_in_genes"), motWt, D(Need("no_mot", 1)[0]), table)
        { Name = name, Description = description };
    }
}

internal static partial class ProdigalEngine
{
    /// <summary>Prodigal's metagenomic GC window (<c>main.c</c>): models whose training GC lies outside [low, high] are not run.</summary>
    internal static (double Low, double High) MetaGcWindow(double gc)
    {
        double low = 0.88495 * gc - 0.0102337;
        if (low > 0.65) low = 0.65;
        double high = 0.86596 * gc + 0.1131991;
        if (high < 0.35) high = 0.35;
        return (low, high);
    }

    internal readonly record struct MetaResult(List<DpGene> Genes, int ModelIndex, double PathScore, double SequenceGc);

    /// <summary>
    /// Prodigal metagenomic gene finding of one sequence: every model inside the GC window scores all start/stop nodes
    /// (<c>score_nodes</c> with the short-fragment rules) and runs the gene-model dynamic programming; the model with the highest
    /// path score (strictly greater than the previous best, initial −100, as <c>main.c</c>) provides the genes.
    /// </summary>
    /// <returns>null when no model is inside the window or none yields a path.</returns>
    internal static MetaResult? RunMeta(string sequence, IReadOnlyList<RbsModel> models, IReadOnlyList<(int Begin, int End)>? masks = null)
    {
        int gcCount = 0;
        foreach (char c in sequence) if (c is 'G' or 'g' or 'C' or 'c') gcCount++;
        double gc = sequence.Length == 0 ? 0.0 : (double)gcCount / sequence.Length;
        var (low, high) = MetaGcWindow(gc);

        double maxScore = -100.0;
        int phase = -1;
        List<DpGene>? best = null;
        Seq? q = null;
        List<Node>? nodes = null;
        for (int i = 0; i < models.Count; i++)
        {
            var m = models[i];
            if (m.GeneDc is null) throw new ArgumentException($"Metagenomic model {i} has no coding model (gene-set models cannot be used).", nameof(models));
            // Prodigal recomputes the node list whenever the translation table differs from the previous model's (even if that model is skipped).
            if (i == 0 || m.TranslationTable != models[i - 1].TranslationTable)
            {
                q = Encode(sequence, m.TranslationTable);
                q.Masks = masks ?? [];
                nodes = AddNodes(q, closed: false);
            }

            if (m.GcContent < low || m.GcContent > high) continue;
            ResetNodeScores(nodes!);
            var t = FromModel(m);
            ScoreNodes(q!, nodes!, t, meta: true);
            RecordOverlappingStarts(nodes!, t, flag: true);
            int ipath = DProg(nodes!, t, flag: true);
            if (ipath == -1 || !(nodes![ipath].Score > maxScore)) continue;
            maxScore = nodes[ipath].Score;
            phase = i;
            EliminateBadGenes(nodes, ipath, t);
            var genes = AddGenes(nodes, ipath);
            TweakFinalStarts(genes, nodes, t);
            best = ToDpGenes(genes, nodes, t);
        }

        return best is null ? null : new MetaResult(best, phase, maxScore, gc);
    }
}

/// <summary>Genes of one sequence predicted by the metagenomic procedure, with the model that won.</summary>
/// <param name="Genes">Gene annotations (0-based <c>Start</c>, exclusive <c>End</c>); <c>Attributes["partial"]</c> is Prodigal's two-digit flag (left/right end incomplete) and <c>Attributes["model"]</c> the model name.</param>
/// <param name="Model">The winning model (null when no model was inside the GC window or none produced a gene path).</param>
/// <param name="ModelIndex">Index of the winning model in the model list (-1 when none).</param>
/// <param name="PathScore">Dynamic-programming path score of the winning model.</param>
/// <param name="GcContent">GC fraction of the input sequence (G/C over all characters, as Prodigal).</param>
public sealed record MetagenomicPrediction(IReadOnlyList<GenomeAnnotator.GeneAnnotation> Genes, RbsModel? Model, int ModelIndex, double PathScore, double GcContent);

public static partial class GenomeAnnotator
{
    private const string MetaModelResource = "Seqeron.Genomics.Annotation.Data.prodigal_meta_models.txt.gz";
    private static readonly Lazy<IReadOnlyList<RbsModel>> MetaModels = new(LoadBuiltInMetagenomicModels);

    /// <summary>
    /// The built-in metagenomic models (Prodigal <c>-p meta</c> analogue): one model per training genome, each trained with
    /// <see cref="TrainRbsModel(IEnumerable{string}, int)"/> (Prodigal's self-supervised procedure) on a RefSeq complete genome, ordered
    /// by translation table (11 first) then by increasing GC. Provenance, accessions, sha256 and held-out accuracy versus Prodigal 2.6.3:
    /// <c>Data/prodigal_meta_models.LICENSE.md</c>.
    /// </summary>
    public static IReadOnlyList<RbsModel> BuiltInMetagenomicModels => MetaModels.Value;

    private static IReadOnlyList<RbsModel> LoadBuiltInMetagenomicModels()
    {
        using Stream raw = typeof(GenomeAnnotator).Assembly.GetManifestResourceStream(MetaModelResource)
            ?? throw new InvalidOperationException($"Embedded metagenomic models '{MetaModelResource}' were not found.");
        using var gz = new GZipStream(raw, CompressionMode.Decompress);
        using var reader = new StreamReader(gz, Encoding.UTF8);
        var lines = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null) lines.Add(line);
        return RbsModel.ParseModels(lines);
    }

    /// <summary>
    /// Predicts the genes of one (possibly short) contig with Prodigal's metagenomic procedure: no training on the input; the model of
    /// <paramref name="models"/> (default <see cref="BuiltInMetagenomicModels"/>) with the best gene-model path score inside Prodigal's GC
    /// window (<c>low = 0.88495 gc - 0.0102337</c> capped at 0.65, <c>high = 0.86596 gc + 0.1131991</c> floored at 0.35) provides the
    /// genes. Contigs shorter than 3000 nt use Prodigal's short-fragment scoring (internal genes need coding score 5 and 120 nt).
    /// Genes running off a contig end are reported as partial (<c>partial</c> attribute).
    /// </summary>
    /// <param name="dnaSequence">Contig sequence.</param>
    /// <param name="prefix">Gene id prefix.</param>
    /// <param name="models">Candidate models (must carry a coding model, i.e. be trained from a genome); sorted so that models with the same translation table are adjacent.</param>
    /// <exception cref="ArgumentException">The sequence is empty or a model has no coding model.</exception>
    public static MetagenomicPrediction PredictGenesMetagenomic(string dnaSequence, string prefix = "gene", IReadOnlyList<RbsModel>? models = null) =>
        PredictGenesMetagenomic(dnaSequence, maskNRuns: false, prefix, models);

    /// <summary>
    /// <see cref="PredictGenesMetagenomic(string, string, IReadOnlyList{RbsModel}?)"/> with Prodigal's <c>-m</c> option.
    /// </summary>
    /// <param name="dnaSequence">Contig sequence.</param>
    /// <param name="maskNRuns">Prodigal <c>-m</c>: no gene may run across a masked run of N (at least 50 nt, followed by another base).</param>
    /// <param name="prefix">Gene id prefix.</param>
    /// <param name="models">Candidate models (default <see cref="BuiltInMetagenomicModels"/>).</param>
    /// <exception cref="ArgumentException">The sequence is empty or a model has no coding model.</exception>
    public static MetagenomicPrediction PredictGenesMetagenomic(string dnaSequence, bool maskNRuns, string prefix = "gene", IReadOnlyList<RbsModel>? models = null)
    {
        ArgumentNullException.ThrowIfNull(dnaSequence);
        if (dnaSequence.Length == 0) throw new ArgumentException("Sequence cannot be empty.", nameof(dnaSequence));
        models ??= BuiltInMetagenomicModels;
        if (models.Count == 0) throw new ArgumentException("At least one model is required.", nameof(models));
        var result = ProdigalEngine.RunMeta(dnaSequence, models, maskNRuns ? ProdigalEngine.NRunMasks([dnaSequence]) : null);
        if (result is not { } r) return new MetagenomicPrediction(Array.Empty<GeneAnnotation>(), null, -1, double.NaN, double.NaN);
        var model = models[r.ModelIndex];
        var genes = EmitDpGenes(r.Genes, dnaSequence, prefix, model.TranslationTable, partialAndModel: model.Name ?? $"model_{r.ModelIndex}").ToList();
        return new MetagenomicPrediction(genes, model, r.ModelIndex, r.PathScore, r.SequenceGc);
    }

    /// <summary>
    /// Metagenomic gene finding of several contigs: each record is modelled independently (Prodigal <c>-p meta</c> picks a model per sequence).
    /// </summary>
    /// <returns>One prediction per record, in input order.</returns>
    public static IReadOnlyList<MetagenomicPrediction> PredictGenesMetagenomic(IEnumerable<string> records, string prefix = "gene", IReadOnlyList<RbsModel>? models = null) =>
        RequireRecords(records).Select(r => PredictGenesMetagenomic(r, prefix, models)).ToList();
}
