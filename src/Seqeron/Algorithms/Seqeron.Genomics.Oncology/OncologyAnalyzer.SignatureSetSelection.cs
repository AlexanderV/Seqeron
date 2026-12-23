using System.Globalization;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Signature-set selection by contribution thresholds (MSA run_NNLS.py)

    /// <summary>
    /// Default of MSA's weak and strong thresholds (<c>run_NNLS.py -W</c>, <c>-S</c>): a change of 0.01 in the L2
    /// similarity 1 − ‖d − S·x‖₂/‖d‖₂.
    /// </summary>
    public const double DefaultSignatureContributionThreshold = 0.01;

    /// <summary>Default number of non-zero thresholds of <see cref="AutomaticWeakThresholds"/> (<c>--auto_thresholds</c>).</summary>
    public const int DefaultAutomaticThresholdCount = 12;

    /// <summary>Rounds after which the add-remove strategy stops (MSA <c>loops_limit</c>).</summary>
    private const int AddRemoveMaxRounds = 100;

    /// <summary>MSA <c>--optimisation_strategy</c>.</summary>
    public enum SignatureSelectionStrategy
    {
        /// <summary>Start from all signatures and drop the weakest while it contributes less than the weak threshold.</summary>
        Removal = 0,

        /// <summary>Start from the start signatures and add the strongest while it contributes more than the strong threshold.</summary>
        Addition = 1,

        /// <summary>Alternate addition and removal until the similarity no longer changes.</summary>
        AddRemove = 2,
    }

    /// <summary>Options of <see cref="OptimiseSignatureSet"/>, with the defaults of MSA <c>run_NNLS.py</c>.</summary>
    /// <param name="Strategy">Search strategy.</param>
    /// <param name="WeakThreshold">A signature whose removal lowers the similarity by less than this is dropped.</param>
    /// <param name="StrongThreshold">A signature whose addition raises the similarity by more than this is added.</param>
    /// <param name="StartSignatures">
    /// Indices the addition strategies start from. MSA takes SBS1 and SBS5 if the table has them and the first signature
    /// otherwise; signatures have no names here, so null means the first one.
    /// </param>
    public sealed record SignatureSelection(
        SignatureSelectionStrategy Strategy = SignatureSelectionStrategy.Removal,
        double WeakThreshold = DefaultSignatureContributionThreshold,
        double StrongThreshold = DefaultSignatureContributionThreshold,
        IReadOnlyList<int>? StartSignatures = null);

    /// <summary>Result of <see cref="OptimiseSignatureSet"/>.</summary>
    /// <param name="ActiveSignatures">Indices of the signatures kept, ascending; empty for an all-zero catalog.</param>
    /// <param name="Exposures">NNLS exposure of every input signature; 0 for those not kept.</param>
    /// <param name="Similarity">1 − ‖d − S·x‖₂/‖d‖₂ of the final fit; NaN for an all-zero catalog.</param>
    public readonly record struct SelectedSignatureFit(
        IReadOnlyList<int> ActiveSignatures,
        IReadOnlyList<double> Exposures,
        double Similarity);

    /// <summary>One step of <see cref="SignatureRemovalTrajectory"/>.</summary>
    /// <param name="Signature">Index of the signature removed.</param>
    /// <param name="Contribution">Similarity lost by removing it.</param>
    public readonly record struct SignatureRemoval(int Signature, double Contribution);

    /// <summary>
    /// Finds the signatures a catalog needs and refits it to them (MSA <c>optimise_signatures</c>, Senkin 2021,
    /// <i>BMC Bioinformatics</i> 22:540): greedy steps that each solve one NNLS fit per candidate signature and compare
    /// the change in L2 similarity with a threshold.
    /// </summary>
    /// <param name="catalog">The observed non-negative catalog d.</param>
    /// <param name="signatures">Candidate signatures as equal-length channel vectors.</param>
    /// <param name="selection">Strategy and thresholds; null uses MSA's defaults (removal at 0.01).</param>
    /// <exception cref="ArgumentNullException">An argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// The input <see cref="FitSignatures"/> rejects, a NaN threshold, or start signatures that are empty, repeated or
    /// out of range.
    /// </exception>
    public static SelectedSignatureFit OptimiseSignatureSet(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        SignatureSelection? selection = null)
    {
        selection ??= new SignatureSelection();
        if (!Enum.IsDefined(selection.Strategy) || double.IsNaN(selection.WeakThreshold)
            || double.IsNaN(selection.StrongThreshold))
        {
            throw new ArgumentException("Unrecognised strategy or NaN threshold.", nameof(selection));
        }

        FitSignatures(catalog, signatures); // validates the input
        IReadOnlyList<int> start = selection.StartSignatures ?? [0];
        if (start.Count == 0 || start.Distinct().Count() != start.Count || start.Any(j => j < 0 || j >= signatures.Count))
        {
            throw new ArgumentException("Start signatures must be distinct indices of the signatures.", nameof(selection));
        }

        if (catalog.All(count => count == 0.0))
        {
            return new SelectedSignatureFit([], new double[signatures.Count], double.NaN);
        }

        List<int> active;
        if (selection.Strategy == SignatureSelectionStrategy.Removal)
        {
            active = Enumerable.Range(0, signatures.Count).ToList();
            RemoveWeakSignatures(catalog, signatures, active, selection.WeakThreshold);
        }
        else
        {
            active = start.Order().ToList();
            double similarity = L2Similarity(catalog, signatures, active);
            for (int round = 0; round < AddRemoveMaxRounds; round++)
            {
                AddStrongSignatures(catalog, signatures, active, selection.StrongThreshold);
                if (selection.Strategy == SignatureSelectionStrategy.Addition)
                {
                    break;
                }

                RemoveWeakSignatures(catalog, signatures, active, selection.WeakThreshold);
                double updated = L2Similarity(catalog, signatures, active);
                if (updated == similarity)
                {
                    break;
                }

                similarity = updated;
            }
        }

        IReadOnlyList<double> fitted = FitSubset(catalog, signatures, active);
        var exposures = new double[signatures.Count];
        for (int i = 0; i < active.Count; i++)
        {
            exposures[active[i]] = fitted[i];
        }

        return new SelectedSignatureFit(active, exposures, L2Similarity(catalog, signatures, active));
    }

    /// <summary>
    /// The removal strategy run without a threshold down to one signature (MSA
    /// <c>remove_weak_signatures_trajectory</c>). Which signature goes next does not depend on the threshold, so
    /// <see cref="SelectFromTrajectory"/> recovers the result for any weak threshold from one trajectory.
    /// </summary>
    /// <returns>Removals in order; empty for an all-zero catalog, which MSA leaves out.</returns>
    /// <exception cref="ArgumentNullException">An argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">The input <see cref="FitSignatures"/> rejects.</exception>
    public static IReadOnlyList<SignatureRemoval> SignatureRemovalTrajectory(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures)
    {
        FitSignatures(catalog, signatures); // validates the input
        if (catalog.All(count => count == 0.0))
        {
            return [];
        }

        return RemoveWeakSignatures(
            catalog, signatures, Enumerable.Range(0, signatures.Count).ToList(), double.PositiveInfinity);
    }

    /// <summary>
    /// The signatures the removal strategy keeps at <paramref name="weakThreshold"/>, ascending (MSA
    /// <c>select_from_trajectory</c>): recorded removals are replayed up to the first contribution that reaches the
    /// threshold.
    /// </summary>
    /// <param name="signatureCount">Number of signatures the trajectory started from.</param>
    /// <param name="trajectory">Result of <see cref="SignatureRemovalTrajectory"/>.</param>
    /// <param name="weakThreshold">Weak threshold.</param>
    /// <exception cref="ArgumentNullException"><paramref name="trajectory"/> is null.</exception>
    public static IReadOnlyList<int> SelectFromTrajectory(
        int signatureCount, IReadOnlyList<SignatureRemoval> trajectory, double weakThreshold)
    {
        ArgumentNullException.ThrowIfNull(trajectory);
        HashSet<int> removed = trajectory
            .TakeWhile(step => step.Contribution < weakThreshold)
            .Select(step => step.Signature)
            .ToHashSet();
        return Enumerable.Range(0, signatureCount).Where(j => !removed.Contains(j)).ToArray();
    }

    /// <summary>
    /// Weak thresholds worth scanning (MSA <c>auto_weak_thresholds</c>, <c>-W auto</c>): 0 (plain NNLS) and
    /// <paramref name="count"/> values spaced evenly on a log scale between the 5th and 95th percentile of the
    /// contributions at which any sample's signature set changes, rounded to two significant digits.
    /// </summary>
    /// <param name="trajectories">One <see cref="SignatureRemovalTrajectory"/> per sample.</param>
    /// <param name="count">Number of non-zero thresholds before duplicates are removed.</param>
    /// <returns>Ascending thresholds, starting with 0.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="trajectories"/> is null.</exception>
    public static IReadOnlyList<double> AutomaticWeakThresholds(
        IEnumerable<IReadOnlyList<SignatureRemoval>> trajectories, int count = DefaultAutomaticThresholdCount)
    {
        const double NumericalNoise = 1e-6; // smaller contributions come from signatures with zero weight
        ArgumentNullException.ThrowIfNull(trajectories);

        // The set changes only where the threshold passes a running maximum of the contributions.
        var breakpoints = new List<double>();
        foreach (IReadOnlyList<SignatureRemoval> trajectory in trajectories)
        {
            double maximum = double.NegativeInfinity;
            foreach (SignatureRemoval step in trajectory)
            {
                maximum = Math.Max(maximum, step.Contribution);
                if (maximum >= NumericalNoise)
                {
                    breakpoints.Add(maximum);
                }
            }
        }

        if (breakpoints.Count == 0 || count < 1)
        {
            return [0.0];
        }

        double low = StatisticsHelper.SampleQuantileType7(breakpoints, 0.05);
        double high = StatisticsHelper.SampleQuantileType7(breakpoints, 0.95);
        int points = high <= low ? 1 : count;
        double logStep = points == 1 ? 0.0 : (Math.Log10(high) - Math.Log10(low)) / (points - 1);
        IEnumerable<double> inner = Enumerable.Range(1, Math.Max(0, points - 2))
            .Select(i => Math.Pow(10.0, Math.Log10(low) + (i * logStep)));
        double[] ends = points == 1 ? [low] : [low, high];
        return inner.Concat(ends)
            .Select(RoundToTwoSignificantDigits)
            .Append(0.0)
            .Distinct()
            .Order()
            .ToArray();
    }

    // Python float(f"{v:.2g}"): rounds the exact binary value, ties to even; .NET formatting rounds ties away from zero.
    private static double RoundToTwoSignificantDigits(double value)
    {
        string digits = value.ToString("E30", CultureInfo.InvariantCulture); // d.ddd…E±xxx
        int exponentStart = digits.IndexOf('E');
        bool tie = digits[3] == '5' && digits[4..exponentStart].All(c => c == '0');
        bool evenSecondDigit = (digits[2] - '0') % 2 == 0;
        string rounded = tie && evenSecondDigit
            ? digits[..3] + digits[exponentStart..]
            : value.ToString("E1", CultureInfo.InvariantCulture);
        return double.Parse(rounded, CultureInfo.InvariantCulture);
    }

    /// <summary>
    /// MSA <c>remove_weak_signatures</c>: drops the signature whose removal costs the least similarity while the cost is
    /// below the threshold and more than one signature is left. <paramref name="active"/> is updated in place.
    /// </summary>
    private static List<SignatureRemoval> RemoveWeakSignatures(
        IReadOnlyList<double> catalog, IReadOnlyList<IReadOnlyList<double>> signatures, List<int> active, double threshold)
    {
        var removals = new List<SignatureRemoval>();
        double similarity = L2Similarity(catalog, signatures, active);
        while (active.Count > 1)
        {
            int weakest = 0;
            double smallest = double.PositiveInfinity;
            for (int i = 0; i < active.Count; i++)
            {
                List<int> others = active.Where((_, position) => position != i).ToList();
                double contribution = similarity - L2Similarity(catalog, signatures, others);
                if (contribution < smallest)
                {
                    smallest = contribution;
                    weakest = i;
                }
            }

            if (!(smallest < threshold))
            {
                break;
            }

            removals.Add(new SignatureRemoval(active[weakest], smallest));
            active.RemoveAt(weakest);
            similarity = L2Similarity(catalog, signatures, active);
        }

        return removals;
    }

    /// <summary>
    /// MSA <c>add_strong_signatures</c>: adds the signature that gains the most similarity while the gain is above the
    /// threshold. <paramref name="active"/> is updated in place and ends sorted.
    /// </summary>
    private static void AddStrongSignatures(
        IReadOnlyList<double> catalog, IReadOnlyList<IReadOnlyList<double>> signatures, List<int> active, double threshold)
    {
        List<int> remaining = Enumerable.Range(0, signatures.Count).Except(active).ToList();
        double similarity = L2Similarity(catalog, signatures, active);
        while (remaining.Count > 0)
        {
            int strongest = remaining[0];
            double largest = double.NegativeInfinity;
            foreach (int candidate in remaining)
            {
                double contribution = L2Similarity(catalog, signatures, [.. active, candidate]) - similarity;
                if (contribution > largest)
                {
                    largest = contribution;
                    strongest = candidate;
                }
            }

            if (!(largest > threshold))
            {
                break;
            }

            remaining.Remove(strongest);
            active.Add(strongest);
            similarity = L2Similarity(catalog, signatures, active);
        }

        active.Sort();
    }

    private static double L2Similarity(
        IReadOnlyList<double> catalog, IReadOnlyList<IReadOnlyList<double>> signatures, List<int> active)
    {
        IReadOnlyList<double>[] subset = active.Select(j => signatures[j]).ToArray();
        IReadOnlyList<double> fitted = ReconstructCatalog(subset, SolveNonNegativeLeastSquares(subset, catalog, catalog.Count));
        double residual = 0.0;
        double norm = 0.0;
        for (int k = 0; k < catalog.Count; k++)
        {
            residual += (catalog[k] - fitted[k]) * (catalog[k] - fitted[k]);
            norm += catalog[k] * catalog[k];
        }

        return 1.0 - (Math.Sqrt(residual) / Math.Sqrt(norm));
    }

    private static IReadOnlyList<double> FitSubset(
        IReadOnlyList<double> catalog, IReadOnlyList<IReadOnlyList<double>> signatures, List<int> active)
        => SolveNonNegativeLeastSquares(active.Select(j => signatures[j]).ToArray(), catalog, catalog.Count);

    #endregion
}
