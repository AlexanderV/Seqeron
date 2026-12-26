using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Decomposition of de-novo signatures and penalised refit (ONCO-SIG-002)

    // Port of SigProfilerAssignment 1.1.6 (BSD-2-Clause, see Resources/PORTS_NOTICE.txt): signature_decomposition and
    // process_sample of decompose_subroutines.py, add_signatures, remove_all_single_signatures, add_remove_signatures,
    // roundConserveSum and add_connected_sigs of single_sample.py, called as in spa_analyze of decomposition.py.

    /// <summary>Penalty for adding a signature with which SigProfilerExtractor decomposes, whatever penalties its refit uses.</summary>
    private const double DecompositionAddPenalty = 0.05;

    /// <summary>The same for removing a signature.</summary>
    private const double DecompositionRemovePenalty = 0.01;

    /// <summary>Number of mutations to which a de-novo signature is scaled before its decomposition.</summary>
    private const double DecompositionMutations = 5000.0;

    /// <summary>Size of the composition whose cosine similarity has to pass the threshold for novel signatures as well.</summary>
    private const int NoveltyCompositionSize = 4;

    /// <summary>A signature with its name, e.g. a reference signature <c>SBS1</c> or a de-novo signature <c>SBS96A</c>.</summary>
    /// <param name="Name">The name. The label rules of <see cref="SignatureAssignmentOptions"/> compare it exactly.</param>
    /// <param name="Weights">One weight per channel; all signatures and the counts must have the same channel order.</param>
    public readonly record struct NamedSignature(string Name, IReadOnlyList<double> Weights);

    /// <summary>
    /// Penalties and label rules of <see cref="DecomposeSignatures"/> and <see cref="AssignSignatures"/>, with the defaults of
    /// SigProfilerExtractor 1.6.1 for SBS signatures. An empty list turns a label rule off.
    /// </summary>
    public sealed record SignatureAssignmentOptions
    {
        internal static SignatureAssignmentOptions Default { get; } = new();

        /// <summary><c>nnls_add_penalty</c>: a signature is added when it lowers the relative L2 error by more than this.</summary>
        public double AddPenalty { get; init; } = 0.05;

        /// <summary><c>nnls_remove_penalty</c>: a signature is removed when that raises the relative L2 error by at most this.</summary>
        public double RemovePenalty { get; init; } = 0.01;

        /// <summary>
        /// <c>initial_remove_penalty</c>: the same for the first pass over a sample, which starts with all signatures. Not used
        /// by <see cref="DecomposeSignatures"/>.
        /// </summary>
        public double InitialRemovePenalty { get; init; } = 0.05;

        /// <summary>
        /// <c>new_signature_thresh_hold</c>: a de-novo signature is novel unless the cosine similarity of its decomposition is
        /// above this. Used by <see cref="DecomposeSignatures"/> only.
        /// </summary>
        public double NovelSignatureThreshold { get; init; } = 0.8;

        /// <summary>
        /// Signatures that take part in every composition and are not removed (<c>add_background_signatures</c>). Names that do
        /// not occur are ignored.
        /// </summary>
        public IReadOnlyList<string> BackgroundSignatures { get; init; } = ["SBS1", "SBS5"];

        /// <summary>
        /// Groups of signatures that come together (<c>connected_sigs</c>): as soon as a composition has one of a group, the
        /// others are tried with it. They can be removed again.
        /// </summary>
        public IReadOnlyList<IReadOnlyList<string>> ConnectedSignatures { get; init; } =
        [
            ["SBS2", "SBS13"],
            ["SBS7a", "SBS7b", "SBS7c", "SBS7d"],
            ["SBS10a", "SBS10b"],
            ["SBS17a", "SBS17b"],
        ];

        /// <summary>
        /// Reference signatures that <see cref="DecomposeSignatures"/> leaves out (<c>exclude_signature_subgroups</c>; the
        /// members of the subgroups are for the caller to list).
        /// </summary>
        public IReadOnlyList<string> ExcludedSignatures { get; init; } = [];

        /// <summary>
        /// Signatures whose addition has to lower the error more: the error with such a signature is multiplied by
        /// <see cref="HinderedSignaturePenalty"/>. SigProfilerAssignment does this for the mouse genomes with the signatures at
        /// the positions 1 and 16 of the list, whatever they are (SBS2 and SBS11 in COSMIC v3.4 and v3.6).
        /// </summary>
        public IReadOnlyList<string> HinderedSignatures { get; init; } = [];

        /// <summary><c>check_rule_penalty</c>: factor for <see cref="HinderedSignatures"/>.</summary>
        public double HinderedSignaturePenalty { get; init; } = 1.5;

        internal void Validate()
        {
            RequireInRange(AddPenalty, double.MaxValue, nameof(AddPenalty));
            RequireInRange(RemovePenalty, double.MaxValue, nameof(RemovePenalty));
            RequireInRange(InitialRemovePenalty, double.MaxValue, nameof(InitialRemovePenalty));
            RequireInRange(HinderedSignaturePenalty, double.MaxValue, nameof(HinderedSignaturePenalty));
            RequireInRange(NovelSignatureThreshold, 1.0, nameof(NovelSignatureThreshold));

            ArgumentNullException.ThrowIfNull(BackgroundSignatures);
            ArgumentNullException.ThrowIfNull(ConnectedSignatures);
            ArgumentNullException.ThrowIfNull(ExcludedSignatures);
            ArgumentNullException.ThrowIfNull(HinderedSignatures);
            if (ConnectedSignatures.Any(group => group is null))
            {
                throw new ArgumentException("A group of connected signatures is null.");
            }
        }

        private static void RequireInRange(double value, double largest, string name)
        {
            if (!(value >= 0.0 && value <= largest))
            {
                throw new ArgumentOutOfRangeException(name, value, $"The value must be in [0, {largest}].");
            }
        }
    }

    /// <summary>Share of one reference signature in a de-novo signature.</summary>
    /// <param name="Name">Name of the reference signature.</param>
    /// <param name="Percentage">Its share in percent, rounded to 2 decimals.</param>
    public readonly record struct SignatureContribution(string Name, double Percentage);

    /// <summary>
    /// One de-novo signature as a mixture of reference signatures (a row of SigProfilerExtractor's
    /// <c>De_Novo_map_to_COSMIC_*.csv</c>). For a novel signature that file has only the signature itself, with errors of 0;
    /// here the composition and the values are those that did not suffice.
    /// </summary>
    /// <param name="Name">Name of the de-novo signature.</param>
    /// <param name="Contributions">The reference signatures in the order of the reference list; empty when none overlaps.</param>
    /// <param name="IsNovel">
    /// The mixture is not similar enough: its cosine similarity, or the one it had with four signatures, is not above
    /// <see cref="SignatureAssignmentOptions.NovelSignatureThreshold"/>.
    /// </param>
    /// <param name="RelativeL1Error">Sum of the absolute differences in percent of the sum of the signature.</param>
    /// <param name="RelativeL2Error">
    /// Euclidean norm of the differences in percent of the norm of the signature, from the fit before its rounding to whole
    /// mutations; includes the factor for a hindered signature when one was added last.
    /// </param>
    /// <param name="KullbackLeiblerDivergence">Relative entropy of signature and mixture (3 decimals); can be infinite.</param>
    /// <param name="CosineSimilarity">Cosine similarity of signature and mixture, not rounded.</param>
    /// <param name="Correlation">Pearson correlation of signature and mixture (2 decimals).</param>
    public sealed record SignatureDecomposition(
        string Name,
        IReadOnlyList<SignatureContribution> Contributions,
        bool IsNovel,
        double RelativeL1Error,
        double RelativeL2Error,
        double KullbackLeiblerDivergence,
        double CosineSimilarity,
        double Correlation);

    /// <summary>The result of <see cref="DecomposeSignatures"/>.</summary>
    /// <param name="Decompositions">One entry per de-novo signature, in input order.</param>
    /// <param name="Signatures">
    /// The signatures that explain the data: the reference signatures found in a signature that is not novel and the background
    /// signatures, in the order of the reference list, then the novel signatures.
    /// </param>
    public sealed record SignatureDecompositionResult(
        IReadOnlyList<SignatureDecomposition> Decompositions,
        IReadOnlyList<NamedSignature> Signatures);

    /// <summary>The mutations of every sample assigned to signatures (<see cref="AssignSignatures"/>).</summary>
    /// <param name="Signatures">The signatures, as given.</param>
    /// <param name="Exposures">Mutations per signature (outer list) and sample, whole numbers (<c>*_Activities.txt</c>).</param>
    /// <param name="SampleFits">How well they reconstruct each sample (<c>*_Samples_Stats.txt</c>).</param>
    public sealed record SignatureAssignment(
        IReadOnlyList<NamedSignature> Signatures,
        IReadOnlyList<IReadOnlyList<double>> Exposures,
        IReadOnlyList<SampleFit> SampleFits);

    /// <summary>The result of <see cref="DecomposeAndAssignSignatures"/>.</summary>
    /// <param name="DeNovo">The samples refitted to the de-novo signatures (<c>De_Novo_Solution</c>).</param>
    /// <param name="Decomposition">The de-novo signatures as mixtures of the references.</param>
    /// <param name="Decomposed">
    /// The samples refitted to the signatures of <paramref name="Decomposition"/> (<c>Decomposed_Solution</c>).
    /// </param>
    public sealed record SignatureAttribution(
        SignatureAssignment DeNovo,
        SignatureDecompositionResult Decomposition,
        SignatureAssignment Decomposed);

    /// <summary>
    /// The last step of SigProfilerExtractor (<c>spa_analyze</c> of SigProfilerAssignment with <c>denovo_refit_option</c> and
    /// <c>decompose_fit_option</c>): refits the samples to the de-novo signatures, decomposes these into reference signatures, and
    /// refits the samples to the signatures found. The first refit has an initial penalty of 0, and the decomposition always
    /// uses the penalties 0.05 and 0.01; <paramref name="options"/> applies to everything else. In the last refit only a reference
    /// can be a background signature, not a novel signature that has the name of one.
    /// </summary>
    /// <param name="countMatrix">Mutation counts, one row per channel, as for <see cref="SelectRank"/>.</param>
    /// <param name="deNovo">
    /// The extracted signatures, e.g. <see cref="RankSolution.Signatures"/> of
    /// <see cref="RankSelectionResult.GetSelectedSolution"/> with the names of <see cref="NameDeNovoSignatures"/>.
    /// </param>
    /// <param name="references">The reference signatures (e.g. COSMIC SBS), which this library does not contain.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>Both refits and the decomposition.</returns>
    /// <inheritdoc cref="DecomposeSignatures" path="/exception"/>
    public static SignatureAttribution DecomposeAndAssignSignatures(
        IReadOnlyList<IReadOnlyList<double>> countMatrix,
        IReadOnlyList<NamedSignature> deNovo,
        IReadOnlyList<NamedSignature> references,
        SignatureAssignmentOptions? options = null)
    {
        options ??= SignatureAssignmentOptions.Default;
        SignatureDecompositionResult decomposition = DecomposeSignatures(
            deNovo, references,
            options with { AddPenalty = DecompositionAddPenalty, RemovePenalty = DecompositionRemovePenalty });
        string[] background = options.BackgroundSignatures.Intersect(references.Select(s => s.Name)).ToArray();
        return new SignatureAttribution(
            AssignSignatures(countMatrix, deNovo, options with { InitialRemovePenalty = 0.0 }),
            decomposition,
            AssignSignatures(countMatrix, decomposition.Signatures, options with { BackgroundSignatures = background }));
    }

    /// <summary>
    /// Decomposes de-novo signatures into reference signatures (SigProfilerAssignment <c>signature_decomposition</c>). The
    /// composition of a signature starts with the background signatures. In each round every other reference is added on trial if
    /// it lowers the relative L2 error of the non-negative least-squares fit by more than the add penalty, then signatures are
    /// removed one by one while that raises the error by at most the remove penalty; the trial with the smallest error is kept, and
    /// the rounds end when the error does not fall any more.
    /// </summary>
    /// <param name="deNovo">The de-novo signatures; not negative, with a sum of 1 (another sum is not corrected).</param>
    /// <param name="references">The reference signatures; no name may occur twice or be the name of a de-novo signature.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>The mixtures, and the list of signatures they need.</returns>
    /// <remarks>
    /// Where SigProfilerAssignment stops with an error there is a result here: a reference without a channel in common with the
    /// signature is passed over, and when all references are background signatures their fit is the composition. Of two
    /// references that give the same error the first one is taken; there the order of a Python set decides.
    /// </remarks>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, one without name or weights, different numbers of channels, a value that is not finite, a de-novo signature
    /// that is negative or has a sum below 1/5000, a name that occurs twice, or no reference left after the exclusion.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static SignatureDecompositionResult DecomposeSignatures(
        IReadOnlyList<NamedSignature> deNovo,
        IReadOnlyList<NamedSignature> references,
        SignatureAssignmentOptions? options = null)
    {
        options ??= SignatureAssignmentOptions.Default;
        options.Validate();
        double[][] observed = RequireNamedSignatures(deNovo, nameof(deNovo));
        RequireNamedSignatures(references, nameof(references));
        string? shared = deNovo.Select(s => s.Name).Intersect(references.Select(s => s.Name)).FirstOrDefault();
        if (shared is not null)
        {
            throw new ArgumentException($"'{shared}' is the name of a de-novo and of a reference signature.", nameof(deNovo));
        }

        if (Array.Exists(observed, s => s.Min() < 0.0 || s.Sum() * DecompositionMutations < 1.0))
        {
            throw new ArgumentException("The weights of a de-novo signature must not be negative and should add up to 1.", nameof(deNovo));
        }

        NamedSignature[] used = references.Where(s => !options.ExcludedSignatures.Contains(s.Name)).ToArray();
        if (used.Length == 0)
        {
            throw new ArgumentException("No reference signature is left after the exclusion.", nameof(references));
        }

        double[][] profiles = RequireNamedSignatures(used, nameof(references));
        if (profiles[0].Length != observed[0].Length)
        {
            throw new ArgumentException(
                $"The references have {profiles[0].Length} channels, the de-novo signatures {observed[0].Length}.", nameof(references));
        }

        var rules = new LabelRules(used, options);
        var found = new SortedSet<int>(rules.Background);
        var decompositions = new List<SignatureDecomposition>(observed.Length);
        var novel = new List<NamedSignature>();
        for (int i = 0; i < observed.Length; i++)
        {
            var fitter = new PenalizedFitter(profiles, observed[i].Select(x => x * DecompositionMutations).ToArray(), rules, options);
            Composition? composition = fitter.AddAndRemove(rules.Background);
            SignatureDecomposition row = Describe(deNovo[i].Name, used, fitter, composition, options.NovelSignatureThreshold);
            decompositions.Add(row);
            if (row.IsNovel)
            {
                novel.Add(deNovo[i]);
            }
            else
            {
                found.UnionWith(NonZero(composition!.Exposures));
            }
        }

        return new SignatureDecompositionResult(decompositions, [.. found.Select(j => used[j]), .. novel]);
    }

    /// <summary>
    /// Assigns the mutations of every sample to signatures with penalties for small contributions (SigProfilerAssignment
    /// <c>process_sample</c>). A sample starts with the fit of all signatures, from which signatures are removed under the initial
    /// penalty; the rounds of <see cref="DecomposeSignatures"/> follow. <see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/>
    /// is the fit without penalties.
    /// </summary>
    /// <param name="countMatrix">Mutation counts, one row per channel, as for <see cref="SelectRank"/>.</param>
    /// <param name="signatures">The signatures; no name may occur twice.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>Whole numbers of mutations per signature and sample, and the fit of the samples.</returns>
    /// <remarks>
    /// Kept from the reference: when no signature is left to add after the initial pass, the result of that pass is the answer,
    /// even if a background signature was removed in it, and its values are cut to whole numbers, so that they can add up to a few
    /// mutations less than the sample has. A background signature can be taken for another one with the same exposure when signatures
    /// are removed. The largest exposure of a sample with fewer mutations than signatures can become negative.
    /// <para>A sample without mutations, or without a channel in common with the signatures, has only exposures of 0; the
    /// reference stops there.</para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">
    /// Invalid counts, no signatures, one without name or weights, another number of channels than the counts, a weight that is not
    /// finite, or a name that occurs twice.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static SignatureAssignment AssignSignatures(
        IReadOnlyList<IReadOnlyList<double>> countMatrix,
        IReadOnlyList<NamedSignature> signatures,
        SignatureAssignmentOptions? options = null)
    {
        options ??= SignatureAssignmentOptions.Default;
        options.Validate();
        double[][] v = ValidateCountMatrix(countMatrix, out int channels, out int samples);
        double[][] profiles = RequireNamedSignatures(signatures, nameof(signatures));
        if (profiles[0].Length != channels)
        {
            throw new ArgumentException(
                $"The signatures have {profiles[0].Length} channels, the counts {channels}.", nameof(signatures));
        }

        var rules = new LabelRules(signatures, options);
        double[][] exposures = profiles.Select(_ => new double[samples]).ToArray();
        for (int s = 0; s < samples; s++)
        {
            double[] sample = v.Select(row => row[s]).ToArray();
            double[] assigned = new PenalizedFitter(profiles, sample, rules, options).Assign();
            for (int j = 0; j < assigned.Length; j++)
            {
                exposures[j][s] = assigned[j];
            }
        }

        return new SignatureAssignment([.. signatures], exposures, MeasureSolution(profiles, exposures, v).Samples);
    }

    /// <summary>
    /// Names signatures as SigProfilerExtractor does (<c>make_letter_ids</c>): prefix and A to Z, then AA to ZZ.
    /// </summary>
    /// <param name="signatures">The signatures in the order of the result of <see cref="SelectRank"/>; at most 702.</param>
    /// <param name="prefix">The mutation context, <c>SBS96</c> by default.</param>
    /// <returns>The named signatures.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">More than 702 signatures.</exception>
    public static IReadOnlyList<NamedSignature> NameDeNovoSignatures(
        IReadOnlyList<IReadOnlyList<double>> signatures, string prefix = "SBS96")
    {
        ArgumentNullException.ThrowIfNull(signatures);
        ArgumentNullException.ThrowIfNull(prefix);
        const int Letters = 26;
        if (signatures.Count > Letters * (Letters + 1))
        {
            throw new ArgumentException("There are names for 702 signatures only.", nameof(signatures));
        }

        static char Letter(int index) => (char)('A' + index);
        return [.. signatures.Select((weights, i) => new NamedSignature(
            prefix + (i < Letters ? $"{Letter(i)}" : $"{Letter((i / Letters) - 1)}{Letter(i % Letters)}"), weights))];
    }

    private static double[][] RequireNamedSignatures(IReadOnlyList<NamedSignature> signatures, string paramName)
    {
        ArgumentNullException.ThrowIfNull(signatures);
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (NamedSignature signature in signatures)
        {
            if (signature.Name is null || signature.Weights is null)
            {
                throw new ArgumentException("A signature has no name or no weights.", paramName);
            }

            if (!names.Add(signature.Name))
            {
                throw new ArgumentException($"The signature name '{signature.Name}' occurs twice.", paramName);
            }
        }

        double[][] profiles = signatures.Select(s => s.Weights.ToArray()).ToArray();
        RequireFiniteSignatures(profiles, ValidateSignatures(profiles), paramName);
        return profiles;
    }

    private static SignatureDecomposition Describe(
        string name, NamedSignature[] references, PenalizedFitter fitter, Composition? composition, double threshold)
    {
        if (composition is null)
        {
            return new SignatureDecomposition(name, [], true, 100.0, 100.0, double.PositiveInfinity, 0.0, double.NaN);
        }

        double[] exposures = composition.Exposures;
        double total = exposures.Sum();
        double[] sample = fitter.Sample;
        double[] mixture = fitter.Reconstruct(exposures), unrounded = fitter.Reconstruct(composition.Unrounded);
        double cosine = CosineSimilarity(sample, unrounded);
        return new SignatureDecomposition(
            name,
            NonZero(exposures).Select(j => new SignatureContribution(references[j].Name, Math.Round(exposures[j] / total * 100.0, 2))).ToArray(),
            !(cosine > threshold && composition.CosineWithFour > threshold),
            sample.Zip(mixture, (x, y) => Math.Abs(x - y)).Sum() / sample.Sum(Math.Abs) * 100.0,
            composition.Distance * 100.0,
            Math.Round(RelativeEntropy(sample, unrounded), 3),
            cosine,
            Math.Round(StatisticsHelper.PearsonCorrelation(sample, unrounded), 2));
    }

    private static int[] NonZero(double[] values)
        => Enumerable.Range(0, values.Length).Where(i => values[i] != 0.0).ToArray();

    /// <summary>
    /// Rounds to whole numbers that add up to the rounded sum (<c>roundConserveSum</c>): everything is rounded up, then those that
    /// gained most give 1 back. Equal gains keep the order of the signatures; <c>np.argsort</c> leaves that order open.
    /// </summary>
    internal static double[] RoundConservingSum(double[] values)
    {
        double[] rounded = values.Select(Math.Ceiling).ToArray();
        int surplus = (int)(NumPyReductions.Sum(rounded) - Math.Round(NumPyReductions.Sum(values)) + 1e-10);
        foreach (int i in Enumerable.Range(0, values.Length).OrderBy(i => values[i] - rounded[i]).Take(surplus))
        {
            rounded[i] -= 1.0;
        }

        return rounded;
    }

    /// <summary>The label rules of the options as positions in a list of signatures.</summary>
    private sealed class LabelRules
    {
        private readonly int[][] _groups;
        private readonly HashSet<int> _hindered;

        internal LabelRules(IReadOnlyList<NamedSignature> signatures, SignatureAssignmentOptions options)
        {
            var positions = signatures.Select((s, i) => (s.Name, Index: i)).ToDictionary(x => x.Name, x => x.Index, StringComparer.Ordinal);
            int[] Positions(IEnumerable<string> names) => names.Where(positions.ContainsKey).Select(n => positions[n]).Distinct().ToArray();
            Background = Positions(options.BackgroundSignatures);
            _groups = options.ConnectedSignatures.Select(Positions).ToArray();
            _hindered = [.. Positions(options.HinderedSignatures)];
        }

        internal int[] Background { get; }

        internal bool IsHindered(int signature) => _hindered.Contains(signature);

        /// <summary>The composition with the background signatures and all members of the groups it touches, in ascending order.</summary>
        internal int[] Complete(IEnumerable<int> composition)
        {
            HashSet<int> all = [.. composition, .. Background];
            return all.Concat(_groups.Where(group => group.Any(all.Contains)).SelectMany(group => group)).Distinct().Order().ToArray();
        }
    }

    /// <summary>A composition: whole and unrounded exposures, relative L2 error, cosine similarity it had with four signatures.</summary>
    private sealed record Composition(double[] Exposures, double[] Unrounded, double Distance, double CosineWithFour);

    /// <summary>The searches of <c>single_sample.py</c> for one sample (or one signature scaled to 5000 mutations).</summary>
    private sealed class PenalizedFitter
    {
        private readonly double[][] _signatures;
        private readonly LabelRules _rules;
        private readonly SignatureAssignmentOptions _options;
        private readonly double _norm;
        private readonly double _mutations;

        internal PenalizedFitter(double[][] signatures, double[] sample, LabelRules rules, SignatureAssignmentOptions options)
        {
            _signatures = signatures;
            Sample = sample;
            _rules = rules;
            _options = options;
            _norm = Math.Sqrt(sample.Sum(x => x * x));
            _mutations = Math.Round(NumPyReductions.Sum(sample));
        }

        /// <summary>Exposures, and the relative L2 error of the fit they come from.</summary>
        private readonly record struct Fit(double[] Exposures, double Distance);

        internal double[] Sample { get; }

        internal double[] Reconstruct(double[] exposures)
        {
            var result = new double[Sample.Length];
            foreach (int j in NonZero(exposures))
            {
                for (int c = 0; c < result.Length; c++)
                {
                    result[c] += _signatures[j][c] * exposures[j];
                }
            }

            return result;
        }

        /// <summary>process_sample: the exposures of a sample as whole numbers.</summary>
        internal double[] Assign()
        {
            int[] all = Enumerable.Range(0, _signatures.Length).ToArray();
            if (_mutations == 0.0 || LeastSquares(all) is not { } full)
            {
                return new double[all.Length];
            }

            Fit initial = Remove(RoundConservingSum(ScaleToTotal(full.Exposures, Sample)), [], _options.InitialRemovePenalty)!.Value;
            int[] start = NonZero(initial.Exposures).Union(_rules.Background).ToArray();

            // When nothing is left to add, add_remove_signatures fails on an unset variable, and process_sample goes on with what it has.
            Composition? composition = start.Length == all.Length ? null : AddAndRemove(start);
            return composition?.Exposures ?? initial.Exposures.Select(Math.Truncate).ToArray();
        }

        /// <summary>
        /// add_remove_signatures. Null when nothing fits, or when the reference fails because a signature is removed from exposures
        /// one of which is negative.
        /// </summary>
        internal Composition? AddAndRemove(int[] start)
        {
            Fit? best = null;
            double cosineWithFour = 1.0; // for compositions that never had four signatures
            int[] composition = start;
            do
            {
                int[] candidates = Enumerable.Range(0, _signatures.Length).Except(composition).ToArray();
                int[] present = _rules.Complete(composition);
                Fit? unchanged = present.Length == 0 ? null : WholeNumbers(present);
                var trials = new List<Fit>();
                bool unchangedTried = false;
                foreach (int candidate in candidates.DefaultIfEmpty(-1))
                {
                    Fit? added = candidate < 0 ? unchanged : Add(present, unchanged, candidate);
                    if (added is null || (added.Equals(unchanged) && unchangedTried))
                    {
                        continue; // no overlap with the sample; or the same trial again
                    }

                    unchangedTried |= added.Equals(unchanged);
                    if (Remove(added.Value.Exposures, _rules.Background, _options.RemovePenalty) is not { } removed)
                    {
                        return null;
                    }

                    trials.Add(NonZero(removed.Exposures).Length == NonZero(added.Value.Exposures).Length ? added.Value : removed);
                }

                if (trials.Count == 0 || !(trials.Min(t => t.Distance) < (best?.Distance ?? double.PositiveInfinity)))
                {
                    break;
                }

                best = trials.MinBy(t => t.Distance);
                composition = NonZero(best.Value.Exposures);
                if (composition.Length == NoveltyCompositionSize)
                {
                    cosineWithFour = CosineSimilarity(Sample, Reconstruct(best.Value.Exposures));
                }
            }
            while (composition.Length < _signatures.Length);

            return best is null ? null : new Composition(
                RoundConservingSum(best.Value.Exposures), best.Value.Exposures, best.Value.Distance, cosineWithFour);
        }

        /// <summary>add_signatures for one candidate: the fit with it when it pays, otherwise the fit without it.</summary>
        private Fit? Add(int[] present, Fit? unchanged, int candidate)
        {
            if (present.Contains(candidate))
            {
                return unchanged;
            }

            if (WholeNumbers([.. present.Append(candidate).Order()]) is not { } fit)
            {
                return unchanged;
            }

            double distance = _rules.IsHindered(candidate) ? fit.Distance * _options.HinderedSignaturePenalty : fit.Distance;
            return unchanged is { } without && !(without.Distance - distance > _options.AddPenalty) ? unchanged : fit with { Distance = distance };
        }

        /// <summary>
        /// remove_all_single_signatures: removes the signature whose loss raises the error least, as long as that is at most the
        /// penalty. Takes whole numbers and returns them if none is removed. Null when the reference fails, see
        /// <see cref="AddAndRemove"/>.
        /// </summary>
        private Fit? Remove(double[] exposures, int[] background, double penalty)
        {
            double distance = LeastSquares(NonZero(exposures))!.Value.Distance;
            double[] current = exposures;
            int[] kept = background;
            while (NonZero(current).Length > 1)
            {
                int[] selectable = Enumerable.Range(0, current.Length).Where(j => current[j] > 0.0).ToArray();
                kept = PositionsAmongNonZero(exposures, kept);
                double least = double.PositiveInfinity;
                Fit next = default;
                for (int i = 0; i < selectable.Length; i++)
                {
                    if (kept.Contains(i) || LeastSquares(selectable.Where((_, k) => k != i).ToArray()) is not { } fit)
                    {
                        continue;
                    }

                    double increase = fit.Distance - distance;
                    increase = increase < 0.0 ? penalty + 1e-100 : increase; // the reference's value for a fit that got better
                    if (increase < least)
                    {
                        (least, next) = (increase, fit);
                    }
                }

                if (least > penalty)
                {
                    break;
                }

                if (exposures.Any(x => x < 0.0))
                {
                    return null;
                }

                current = ScaleToTotal(next.Exposures, Sample);
                distance = next.Distance;
                kept = PositionsAmongNonZero(current, kept);
            }

            return new Fit(current, distance);
        }

        /// <summary>
        /// get_changed_background_sig_idx: where the signatures at the given positions are when those without exposure are left
        /// out. As in the reference, a signature is recognised by its exposure, and the positions that this returns are passed in again.
        /// </summary>
        private static int[] PositionsAmongNonZero(double[] exposures, int[] positions)
        {
            double[] present = exposures.Where(x => x != 0.0).ToArray();
            return positions.Where(p => p < exposures.Length)
                .Select(p => Array.IndexOf(present, exposures[p])).Where(p => p >= 0).ToArray();
        }

        /// <summary>The fit to some signatures with whole numbers of mutations, or null when none has a channel in common.</summary>
        private Fit? WholeNumbers(int[] signatures)
            => LeastSquares(signatures) is { } fit ? fit with { Exposures = ScaleToWholeNumbers(fit.Exposures, Sample) } : null;

        /// <summary>
        /// The non-negative least-squares weights of some signatures (0 for the others) and their relative L2 error; null when all
        /// weights are 0.
        /// </summary>
        private Fit? LeastSquares(int[] signatures)
        {
            var matrix = new double[Sample.Length, signatures.Length];
            for (int k = 0; k < signatures.Length; k++)
            {
                for (int c = 0; c < Sample.Length; c++)
                {
                    matrix[c, k] = _signatures[signatures[k]][c];
                }
            }

            double[] weights = SolveNonNegativeLeastSquares(matrix, Sample);
            var exposures = new double[_signatures.Length];
            for (int k = 0; k < signatures.Length; k++)
            {
                exposures[signatures[k]] = weights[k];
            }

            return weights.Sum() > 0.0
                ? new Fit(exposures, Math.Sqrt(Sample.Zip(Reconstruct(exposures), (x, y) => (x - y) * (x - y)).Sum()) / _norm)
                : null;
        }
    }

    #endregion
}
