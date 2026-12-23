namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region INVAR per-sample final call (ONCO-MRD-001)

    /// <summary>
    /// INVAR scores of one sample at the tracked loci of one patient: one row of the INVAR2 scores table, without and with
    /// fragment sizes. A sample scored at the loci of its own patient is a patient sample; scored at the loci of another
    /// patient it is a control.
    /// </summary>
    /// <param name="SampleId">Sample identifier (<c>SAMPLE_ID</c>); it links the control scores of a sample to its patient score.</param>
    /// <param name="Imaf">IMAFv2 of the sample at these loci (<see cref="IntegratedMutantAlleleFractionV2"/>), in [0, 1].</param>
    /// <param name="MutantReadsPresent">Whether the sample has a mutant read; without one IMAF and scores count as 0.</param>
    /// <param name="InformativeReads">
    /// Number of informative reads (<c>DP</c>, ≥ 1). INVAR2 counts reads here, two per molecule of a read pair.
    /// </param>
    /// <param name="ScoreWithoutSize">Likelihood-ratio statistic of <see cref="EstimateInvarSignal"/>.</param>
    /// <param name="ScoreWithSize">Likelihood-ratio statistic of <see cref="EstimateInvarSignalWithSize"/>, or <c>null</c> when not computed.</param>
    public readonly record struct InvarSampleScore(
        string SampleId,
        double Imaf,
        bool MutantReadsPresent,
        long InformativeReads,
        double ScoreWithoutSize,
        double? ScoreWithSize = null);

    /// <summary>Verdict for one patient sample from the INVAR score without or with fragment sizes.</summary>
    /// <param name="Score">Score used for the call: 0 for a sample without mutant reads (<c>ADJUSTED_INVAR_SCORE</c>).</param>
    /// <param name="Detected">ctDNA detected: the score reaches the cut-off (<c>DETECTED</c>).</param>
    /// <param name="Specificity">Share of the control scores strictly below the score of the sample (<c>SPECIFICITY</c>).</param>
    public readonly record struct InvarCall(double Score, bool Detected, double Specificity);

    /// <summary>Final INVAR call of one patient sample.</summary>
    /// <param name="SampleId">Sample identifier.</param>
    /// <param name="AdjustedImaf">
    /// IMAFv2, not lower than one mutant read in the informative reads: <c>max(IMAF, 1/DP)</c>, IMAF being 0 without mutant reads
    /// (<c>ADJUSTED_IMAF</c>). For an undetected sample it is therefore an upper bound, not an estimate.
    /// </param>
    /// <param name="InformativeReads">Number of informative reads (<c>DP</c>).</param>
    /// <param name="WithoutSize">Verdict without fragment sizes.</param>
    /// <param name="WithSize">Verdict with fragment sizes, or <c>null</c> when no sized scores were supplied.</param>
    /// <param name="LowSensitivity">
    /// <c>true</c> when the sample is not detected and has fewer informative reads than required, so that the negative result is
    /// inconclusive (<c>LOW_SENSITIVITY</c>).
    /// </param>
    public readonly record struct InvarSampleCall(
        string SampleId,
        double AdjustedImaf,
        long InformativeReads,
        InvarCall WithoutSize,
        InvarCall? WithSize,
        bool LowSensitivity)
    {
        /// <summary>The call INVAR2 reports: with fragment sizes when available, else without.</summary>
        public bool Detected => (WithSize ?? WithoutSize).Detected;
    }

    /// <summary>Final INVAR calls of a cohort.</summary>
    /// <param name="Samples">One call per patient sample, in input order.</param>
    /// <param name="CutoffWithoutSize">Calibrated cut-off of the scores without sizes.</param>
    /// <param name="CutoffWithSize">Calibrated cut-off of the scores with sizes, or <c>null</c> without sized scores.</param>
    /// <param name="ControlCount">Number of control scores the specificities refer to.</param>
    public readonly record struct InvarCohortCalls(
        IReadOnlyList<InvarSampleCall> Samples,
        InvarDetectionCutoff CutoffWithoutSize,
        InvarDetectionCutoff? CutoffWithSize,
        int ControlCount);

    /// <summary>
    /// Final per-sample ctDNA calls of a cohort. Source: INVAR2 <c>getIFPatientData</c>, i.e. <c>adjustInvarScores</c>,
    /// <c>scaleInvarScores</c> and <c>cutPointGLRT</c> (R/5_analysis/analysisCalculations.R):
    /// <list type="number">
    /// <item>samples without mutant reads get IMAF 0 and score 0; an IMAF below <c>1/DP</c> is raised to <c>1/DP</c>;</item>
    /// <item>control scores of samples whose own adjusted IMAF exceeds <paramref name="contaminationAlleleFrequency"/> are left
    /// out, and so are controls with at most <paramref name="minimumInformativeReads"/> reads;</item>
    /// <item>the cut-off is calibrated separately without and with sizes (<see cref="CalibrateInvarDetectionThreshold"/>);
    /// <c>DETECTED = score ≥ cut-off</c>;</item>
    /// <item><c>SPECIFICITY</c> = share of the remaining control scores that are strictly lower than the score of the sample;</item>
    /// <item><c>LOW_SENSITIVITY = DP &lt; minimumInformativeReads and not DETECTED (with sizes)</c>.</item>
    /// </list>
    /// </summary>
    /// <param name="patientScores">One score per patient sample at the loci of its own patient (non-empty, distinct identifiers).</param>
    /// <param name="controlScores">
    /// Scores of samples at the loci of other patients, one per iteration (see <see cref="ScoreInvarControl"/>). A missing sized
    /// score counts as 0, as in INVAR2.
    /// </param>
    /// <param name="minimumInformativeReads">Reads needed for a control and for a conclusive negative (default 20 000).</param>
    /// <param name="contaminationAlleleFrequency">
    /// Highest adjusted IMAF with which a patient sample may serve as control (default 0.01, INVAR2 <c>--max-background-allele-frequency</c>).
    /// </param>
    /// <returns>The calls and the cut-offs behind them.</returns>
    /// <remarks>
    /// INVAR2 always scores with sizes. When no patient score has a sized value (library convention), the calls and
    /// <see cref="InvarSampleCall.LowSensitivity"/> rest on the scores without sizes.
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// No patient score or no usable control; a missing or repeated patient sample identifier; an IMAF outside [0, 1]; fewer than
    /// one informative read; a score that is not finite; or sized scores for only some of the patient samples.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="contaminationAlleleFrequency"/> is outside [0, 1].</exception>
    public static InvarCohortCalls CallInvarSamples(
        IEnumerable<InvarSampleScore> patientScores,
        IEnumerable<InvarSampleScore> controlScores,
        long minimumInformativeReads = InvarDefaultMinimumInformativeReads,
        double contaminationAlleleFrequency = InvarDefaultMaxBackgroundAlleleFrequency)
    {
        ArgumentNullException.ThrowIfNull(patientScores);
        ArgumentNullException.ThrowIfNull(controlScores);
        if (!(contaminationAlleleFrequency >= 0.0 && contaminationAlleleFrequency <= 1.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(contaminationAlleleFrequency), contaminationAlleleFrequency, "Allele frequency must be in [0, 1].");
        }

        List<InvarSampleScore> patients = ValidatedSampleScores(patientScores, nameof(patientScores));
        if (patients.DistinctBy(s => s.SampleId, StringComparer.Ordinal).Count() != patients.Count)
        {
            throw new ArgumentException("Each patient sample needs exactly one score.", nameof(patientScores));
        }

        bool sized = patients.Exists(s => s.ScoreWithSize.HasValue);
        if (sized && !patients.TrueForAll(s => s.ScoreWithSize.HasValue))
        {
            throw new ArgumentException("Sized scores must be given for all patient samples or for none.", nameof(patientScores));
        }

        HashSet<string> contaminated = patients
            .Where(s => AdjustedImaf(s) > contaminationAlleleFrequency)
            .Select(s => s.SampleId)
            .ToHashSet(StringComparer.Ordinal);
        List<InvarSampleScore> controls = ValidatedSampleScores(controlScores, nameof(controlScores))
            .FindAll(s => s.InformativeReads > minimumInformativeReads && !contaminated.Contains(s.SampleId));

        (InvarDetectionCutoff cutoffWithoutSize, InvarCall[] withoutSize) =
            CallInvarScores(patients, controls, s => s.ScoreWithoutSize, minimumInformativeReads);
        (InvarDetectionCutoff Cutoff, InvarCall[] Calls)? withSize = sized
            ? CallInvarScores(patients, controls, s => s.ScoreWithSize ?? 0.0, minimumInformativeReads)
            : null;

        var calls = new InvarSampleCall[patients.Count];
        for (int i = 0; i < calls.Length; i++)
        {
            InvarSampleScore sample = patients[i];
            InvarCall? sizedCall = withSize?.Calls[i];
            bool detected = (sizedCall ?? withoutSize[i]).Detected;
            calls[i] = new InvarSampleCall(
                sample.SampleId,
                AdjustedImaf(sample),
                sample.InformativeReads,
                withoutSize[i],
                sizedCall,
                LowSensitivity: sample.InformativeReads < minimumInformativeReads && !detected);
        }

        return new InvarCohortCalls(calls, cutoffWithoutSize, withSize?.Cutoff, controls.Count);
    }

    /// <summary>INVAR2 <c>ADJUSTED_IMAF</c>: at least one mutant read in the informative reads.</summary>
    private static double AdjustedImaf(InvarSampleScore sample) =>
        Math.Max(sample.MutantReadsPresent ? sample.Imaf : 0.0, 1.0 / sample.InformativeReads);

    private static (InvarDetectionCutoff Cutoff, InvarCall[] Calls) CallInvarScores(
        List<InvarSampleScore> patients,
        List<InvarSampleScore> controls,
        Func<InvarSampleScore, double> scoreOf,
        long minimumInformativeReads)
    {
        InvarScoreObservation Observe(InvarSampleScore s) => new(scoreOf(s), s.MutantReadsPresent, s.InformativeReads);

        InvarScoreObservation[] controlObservations = controls.Select(Observe).ToArray();
        InvarDetectionCutoff cutoff = CalibrateInvarDetectionThreshold(
            patients.Select(Observe), controlObservations, minimumInformativeReads);

        double[] controlValues = Array.ConvertAll(controlObservations, AdjustedInvarScore);
        InvarCall[] calls = patients
            .Select(s =>
            {
                double score = AdjustedInvarScore(Observe(s));
                double specificity = (double)controlValues.Count(c => score > c) / controlValues.Length;
                return new InvarCall(score, score >= cutoff.ScoreThreshold, specificity);
            })
            .ToArray();
        return (cutoff, calls);
    }

    private static List<InvarSampleScore> ValidatedSampleScores(IEnumerable<InvarSampleScore> scores, string paramName)
    {
        List<InvarSampleScore> validated = scores.ToList();
        foreach (InvarSampleScore score in validated)
        {
            if (string.IsNullOrEmpty(score.SampleId))
            {
                throw new ArgumentException("A score has no sample identifier.", paramName);
            }

            if (!(score.Imaf >= 0.0 && score.Imaf <= 1.0))
            {
                throw new ArgumentException($"Sample {score.SampleId}: IMAF {score.Imaf} is outside [0, 1].", paramName);
            }

            if (score.InformativeReads < 1)
            {
                throw new ArgumentException($"Sample {score.SampleId} has no informative read.", paramName);
            }

            if (!double.IsFinite(score.ScoreWithoutSize) || !double.IsFinite(score.ScoreWithSize ?? 0.0))
            {
                throw new ArgumentException($"Sample {score.SampleId}: every score must be finite.", paramName);
            }
        }

        return validated;
    }

    #endregion
}
