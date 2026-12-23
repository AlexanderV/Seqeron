namespace Seqeron.Genomics.Oncology;

/// <summary>An MHCflurry class-I prediction: the ensemble IC50 and its percent rank.</summary>
/// <param name="Ic50Nm">The ensemble (geometric-mean) IC50 in nM.</param>
/// <param name="Percentile">The binding-affinity percent rank (0-100, lower = stronger binder).</param>
public sealed record MhcflurryPrediction(double Ic50Nm, double Percentile);

/// <summary>
/// A loaded MHCflurry 2020 pan-allele model directory (<c>models_class1_pan.selected.20200610</c>) that predicts
/// peptide-HLA binding affinity and percent rank: the entry point to the existing
/// <see cref="MhcflurryAffinityPredictor"/> forward pass with the reference's input handling around it.
/// <para>
/// For each call the peptide is validated as MHCflurry does (<see cref="MhcflurryWeightPack.TryNormalizePeptide"/>), the
/// allele name is normalised (<see cref="MhcflurryWeightPack.NormalizeAlleleName"/>), the 37-residue pseudosequence is
/// taken from the directory's own <c>allele_sequences.csv</c>, the ensemble IC50 is the geometric mean of the network IC50s
/// (<see cref="MhcflurryAffinityPredictor.PredictIc50WithPseudosequence"/>) and the percentile comes from
/// <see cref="PercentRankTable"/> with the equal-pseudosequence fallback. The weights are the caller's data: nothing is
/// bundled.
/// </para>
/// Research-grade, alpha, not for clinical or diagnostic use. Source: MHCflurry 2.0 (O'Donnell et al., Cell Syst 2020,
/// https://doi.org/10.1016/j.cels.2020.06.010), <c>class1_affinity_predictor.py</c>.
/// </summary>
public sealed class MhcflurryModelSet
{
    private readonly IReadOnlyList<MhcflurryAffinityPredictor.Network> _networks;
    private readonly IReadOnlyDictionary<string, string> _sequences;
    private readonly PercentRankTable _percentRanks;

    private MhcflurryModelSet(
        IReadOnlyList<MhcflurryAffinityPredictor.Network> networks,
        IReadOnlyList<string> modelNames,
        IReadOnlyDictionary<string, string> sequences,
        PercentRankTable percentRanks,
        IReadOnlyDictionary<string, string> provenance)
    {
        _networks = networks;
        ModelNames = modelNames;
        _sequences = sequences;
        _percentRanks = percentRanks;
        Provenance = provenance;
    }

    /// <summary>The model names in manifest (ensemble) order.</summary>
    public IReadOnlyList<string> ModelNames { get; }

    /// <summary>The <c>info.txt</c> key/value pairs of the directory (empty when absent).</summary>
    public IReadOnlyDictionary<string, string> Provenance { get; }

    /// <summary>Number of networks in the ensemble.</summary>
    public int NetworkCount => _networks.Count;

    /// <summary>
    /// Loads a model directory: <c>manifest.csv</c> + <c>weights_*.npz</c> (validated like
    /// <see cref="MhcflurryWeightPack.ReadModelDirectory"/>), <c>allele_sequences.csv</c>, <c>percent_ranks.csv</c> and
    /// <c>info.txt</c>.
    /// </summary>
    /// <param name="modelDirectory">The <c>models.combined</c> directory of the 2020 pan release.</param>
    /// <returns>The loaded model set.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="modelDirectory"/> is null.</exception>
    /// <exception cref="DirectoryNotFoundException">The directory does not exist.</exception>
    /// <exception cref="FileNotFoundException">A required file is missing.</exception>
    /// <exception cref="InvalidDataException">A file is corrupt or inconsistent.</exception>
    /// <exception cref="NotSupportedException">An unsupported architecture or the 2.3.0 release (pack v2).</exception>
    public static MhcflurryModelSet Load(string modelDirectory)
    {
        ArgumentException.ThrowIfNullOrEmpty(modelDirectory);
        if (!Directory.Exists(modelDirectory))
        {
            throw new DirectoryNotFoundException($"Model directory '{modelDirectory}' does not exist.");
        }
        string sequencesPath = RequiredFile(modelDirectory, "allele_sequences.csv");
        string percentPath = RequiredFile(modelDirectory, "percent_ranks.csv");

        var plan = MhcflurryWeightPack.OpenDirectory(modelDirectory);
        var networks = new List<MhcflurryAffinityPredictor.Network>(plan.Count);
        foreach (MhcflurryWeightPack.PackNetwork network in plan.EnumerateNetworks())
        {
            networks.Add(MhcflurryWeightPack.ToNetwork(network));
        }

        IReadOnlyDictionary<string, string> sequences;
        using (var reader = new StreamReader(sequencesPath))
        {
            sequences = MhcflurryWeightPack.ReadAlleleSequences(reader);
        }
        PercentRankTable percentRanks;
        using (var reader = new StreamReader(percentPath))
        {
            percentRanks = PercentRankTable.Read(reader, sequences);
        }
        return new MhcflurryModelSet(networks, plan.ModelNames, sequences, percentRanks, plan.Provenance);
    }

    private static string RequiredFile(string directory, string name)
    {
        string path = Path.Combine(directory, name);
        return File.Exists(path)
            ? path
            : throw new FileNotFoundException($"{name} is missing from the model directory.", path);
    }

    /// <summary>
    /// Predicts the ensemble IC50 and percent rank of a peptide for an HLA allele, with the reference's
    /// <c>throw=True</c> semantics.
    /// </summary>
    /// <param name="peptide">The peptide (5-15 standard residues; upper-cased first).</param>
    /// <param name="allele">The allele name in any spelling accepted by <see cref="MhcflurryWeightPack.NormalizeAlleleName"/>.</param>
    /// <returns>The IC50 (nM) and percent rank.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The peptide is outside the supported length or alphabet.</exception>
    /// <exception cref="KeyNotFoundException">The allele has no pseudosequence, or no percent-rank transform (own or donor).</exception>
    public MhcflurryPrediction Predict(string peptide, string allele)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        ArgumentNullException.ThrowIfNull(allele);
        if (!MhcflurryWeightPack.TryNormalizePeptide(peptide, out string normalized))
        {
            throw new ArgumentException(
                $"Peptide '{peptide}' must have {MhcflurryAffinityPredictor.PeptideMinLength}-{MhcflurryAffinityPredictor.PeptideMaxLength} residues from ACDEFGHIKLMNPQRSTVWY.",
                nameof(peptide));
        }
        string key = ResolveAllele(allele)
            ?? throw new KeyNotFoundException($"No sequences for allele '{allele}'.");
        double ic50 = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(_networks, normalized, _sequences[key]);
        return new MhcflurryPrediction(ic50, _percentRanks.Transform(key, ic50));
    }

    /// <summary>The <c>throw=False</c> variant of <see cref="Predict"/>: returns <see langword="false"/> instead of throwing for an invalid peptide or an unresolvable allele.</summary>
    /// <param name="peptide">The peptide.</param>
    /// <param name="allele">The allele name.</param>
    /// <param name="prediction">The prediction, or <see langword="null"/> when <see langword="false"/>.</param>
    /// <returns><see langword="true"/> when a prediction was produced.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public bool TryPredict(string peptide, string allele, out MhcflurryPrediction? prediction)
    {
        ArgumentNullException.ThrowIfNull(peptide);
        ArgumentNullException.ThrowIfNull(allele);
        prediction = null;
        string? key = ResolveAllele(allele);
        if (key is null || !MhcflurryWeightPack.TryNormalizePeptide(peptide, out string normalized))
        {
            return false;
        }
        double ic50 = MhcflurryAffinityPredictor.PredictIc50WithPseudosequence(_networks, normalized, _sequences[key]);
        if (!_percentRanks.TryTransform(key, ic50, out double percentile))
        {
            return false;
        }
        prediction = new MhcflurryPrediction(ic50, percentile);
        return true;
    }

    /// <summary>The allele's key in <c>allele_sequences.csv</c>: its normalised HLA name, else the trimmed name as written.</summary>
    private string? ResolveAllele(string allele)
    {
        string? normalized = MhcflurryWeightPack.NormalizeAlleleName(allele);
        if (normalized is not null && _sequences.ContainsKey(normalized))
        {
            return normalized;
        }
        string trimmed = allele.Trim();
        return _sequences.ContainsKey(trimmed) ? trimmed : null;
    }
}
