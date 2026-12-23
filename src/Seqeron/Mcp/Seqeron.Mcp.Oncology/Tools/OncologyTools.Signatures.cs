using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// Mutational signatures. Bindings over <c>OncologyAnalyzer.Signatures.cs</c> (units ONCO-SIG-001 to
/// ONCO-SIG-004).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region SBS96 catalogue (ONCO-SIG-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ClassifySbsContext(char, char, char, char)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs</c>): folds a
    /// purine-reference substitution onto the pyrimidine strand and names the COSMIC SBS96 channel
    /// (Alexandrov et al. 2020, Nature 578:94-101; SigProfiler).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="fivePrime">The 5' flanking base.</param>
    /// <param name="referenceBase">The substituted reference base.</param>
    /// <param name="alternateBase">The alternate base.</param>
    /// <param name="threePrime">The 3' flanking base.</param>
    /// <returns>The SBS96 channel.</returns>
    [McpServerTool(Name = "classify_sbs_context", Title = "Oncology — Classify SBS96 Context", ReadOnly = true, OpenWorld = false)]
    [Description("Name the COSMIC SBS96 channel of a substitution in its trinucleotide context, e.g. A[C>A]A; a purine-reference substitution is reverse-complemented onto the pyrimidine strand, so T>G>T>A becomes T[C>A]A (Alexandrov et al. 2020, Nature 578:94-101; SigProfiler)." + ResearchGrade)]
    public static ClassifySbsContextResult ClassifySbsContext(
        [Description("The 5' flanking base: A, C, G or T.")] string fivePrime,
        [Description("The substituted reference base: A, C, G or T.")] string referenceBase,
        [Description("The alternate base: A, C, G or T, different from the reference base.")] string alternateBase,
        [Description("The 3' flanking base: A, C, G or T.")] string threePrime)
        => new(OncologyAnalyzer.ClassifySbsContext(
            ParseDnaBase(fivePrime, nameof(fivePrime)),
            ParseDnaBase(referenceBase, nameof(referenceBase)),
            ParseDnaBase(alternateBase, nameof(alternateBase)),
            ParseDnaBase(threePrime, nameof(threePrime))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.EnumerateSbs96Channels()</c>: the 96 channels in the canonical
    /// COSMIC order (Alexandrov et al. 2020; SigProfiler).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <returns>The 96 channel names.</returns>
    [McpServerTool(Name = "list_sbs96_channels", Title = "Oncology — List SBS96 Channels", ReadOnly = true, OpenWorld = false)]
    [Description("List the 96 COSMIC SBS96 channel names in their canonical order: the six pyrimidine substitution types, each in its sixteen trinucleotide contexts (Alexandrov et al. 2020, Nature 578:94-101; SigProfiler)." + ResearchGrade)]
    public static ListSbs96ChannelsResult ListSbs96Channels()
        => new(OncologyAnalyzer.EnumerateSbs96Channels());

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.Build96ContextCatalog(IEnumerable&lt;(char, char, char, char)&gt;)</c>: tallies the
    /// variants into the 96 channels, every channel present (Alexandrov et al. 2020; SigProfiler).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">Substitutions with their trinucleotide context.</param>
    /// <returns>The 96-channel catalogue.</returns>
    [McpServerTool(Name = "build_sbs96_catalog", Title = "Oncology — Build SBS96 Catalog", ReadOnly = true, OpenWorld = false)]
    [Description("Tally substitutions into the 96-channel COSMIC SBS catalogue: purine-reference variants are folded onto the pyrimidine strand and all 96 channels are returned, unpopulated ones with count 0 (Alexandrov et al. 2020, Nature 578:94-101; SigProfiler)." + ResearchGrade)]
    public static BuildSbs96CatalogResult BuildSbs96Catalog(
        [Description("The substitutions, each with its 5' base, reference base, alternate base and 3' base.")] TrinucleotideVariantItem[] variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var library = new (char FivePrime, char Reference, char Alternate, char ThreePrime)[variants.Length];
        for (int i = 0; i < library.Length; i++)
        {
            TrinucleotideVariantItem variant = variants[i];
            RequireNotNull(variant, nameof(variants));
            library[i] = (
                ParseDnaBase(variant.FivePrime, nameof(variants)),
                ParseDnaBase(variant.ReferenceAllele, nameof(variants)),
                ParseDnaBase(variant.AlternateAllele, nameof(variants)),
                ParseDnaBase(variant.ThreePrime, nameof(variants)));
        }

        return new BuildSbs96CatalogResult(OncologyAnalyzer.Build96ContextCatalog(library));
    }

    #endregion

    #region Signature fitting (ONCO-SIG-002)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CosineSimilarity(IReadOnlyList&lt;double&gt;, IReadOnlyList&lt;double&gt;)</c>: the
    /// similarity measure COSMIC uses to compare signatures (Alexandrov et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="a">The first vector.</param>
    /// <param name="b">The second vector, of the same length.</param>
    /// <returns>The cosine similarity.</returns>
    [McpServerTool(Name = "signature_cosine_similarity", Title = "Oncology — Signature Cosine Similarity", ReadOnly = true, OpenWorld = false)]
    [Description("Cosine similarity of two mutational-signature or catalogue vectors, the measure COSMIC uses to compare signatures; a zero vector has no direction, so the similarity is undefined (Alexandrov et al. 2020, Nature 578:94-101)." + ResearchGrade)]
    public static SignatureCosineSimilarityResult SignatureCosineSimilarity(
        [Description("First vector, e.g. a 96-channel signature; finite values, at least one element.")] double[] a,
        [Description("Second vector of the same length as the first; finite values.")] double[] b)
        => new(NullIfNotFinite(OncologyAnalyzer.CosineSimilarity(a, b)));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ReconstructCatalog(IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;, IReadOnlyList&lt;double&gt;)</c>:
    /// the matrix product signatures times exposures (Blokzijl et al. 2018, MutationalPatterns;
    /// Rosenthal et al. 2016, deconstructSigs).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="signatures">The signatures, each one weight per channel.</param>
    /// <param name="exposures">One exposure per signature.</param>
    /// <returns>The reconstructed catalogue.</returns>
    [McpServerTool(Name = "reconstruct_signature_catalog", Title = "Oncology — Reconstruct Signature Catalog", ReadOnly = true, OpenWorld = false)]
    [Description("Reconstruct a mutation catalogue from signatures and their exposures: the per-channel sum of each signature weighted by its exposure (MutationalPatterns; deconstructSigs)." + ResearchGrade)]
    public static ReconstructSignatureCatalogResult ReconstructSignatureCatalog(
        [Description("The signatures, each with one finite non-negative weight per channel; all signatures span the same channels.")] double[][] signatures,
        [Description("One finite exposure per signature, in signature order; normally non-negative.")] double[] exposures)
        => new(OncologyAnalyzer.ReconstructCatalog(
            ToSignatureMatrix(signatures, nameof(signatures)),
            RequireFiniteValues(exposures, nameof(exposures))));

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.FitSignatures(IReadOnlyList&lt;double&gt;, IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;)</c>:
    /// non-negative least squares of the catalogue on the signatures
    /// (Lawson and Hanson 1974, Solving Least Squares Problems; deconstructSigs).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="catalog">The observed mutation catalogue.</param>
    /// <param name="signatures">The signatures to fit.</param>
    /// <returns>The exposures with the reconstruction and its similarity.</returns>
    [McpServerTool(Name = "fit_signatures", Title = "Oncology — Fit Signatures", ReadOnly = true, OpenWorld = false)]
    [Description("Fit known mutational signatures to an observed catalogue by non-negative least squares, returning the exposures, the exposures normalised to sum to 1, the reconstructed catalogue and its cosine similarity to the observation (Lawson and Hanson 1974; deconstructSigs)." + ResearchGrade)]
    public static FitSignaturesResult FitSignatures(
        [Description("The observed catalogue: one finite non-negative count per channel, e.g. 96 channels.")] double[] catalog,
        [Description("The signatures to fit, each with one finite non-negative weight per catalogue channel.")] double[][] signatures)
    {
        var fit = OncologyAnalyzer.FitSignatures(
            RequireFiniteNonNegativeValues(catalog, nameof(catalog)),
            ToSignatureMatrix(signatures, nameof(signatures)));
        return new FitSignaturesResult(
            fit.Exposures,
            fit.NormalizedExposures,
            fit.Reconstruction,
            NullIfNotFinite(fit.ReconstructionCosineSimilarity));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ExtractSignatures(IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;, int, NmfObjective, int, double, int)</c>:
    /// multiplicative-update non-negative matrix factorisation
    /// (Lee and Seung 2001, NIPS 13:556-562; Alexandrov et al. 2013, Cell Reports 3(1):246-259).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="countMatrix">Channels by samples count matrix.</param>
    /// <param name="rank">Number of signatures to extract.</param>
    /// <param name="seed">Seed of the initial factors.</param>
    /// <param name="maxIterations">Maximum multiplicative updates.</param>
    /// <param name="tolerance">Relative objective change at which the run stops.</param>
    /// <param name="objective">The NMF objective.</param>
    /// <returns>The signatures, exposures and convergence diagnostics.</returns>
    [McpServerTool(Name = "extract_signatures", Title = "Oncology — Extract Signatures (NMF)", ReadOnly = true, OpenWorld = false)]
    [Description("Extract mutational signatures de novo from a channels-by-samples count matrix by multiplicative-update non-negative matrix factorisation; the signatures are L1-normalised and the scale is absorbed in the exposures (Lee and Seung 2001, NIPS 13:556-562; Alexandrov et al. 2013, Cell Reports 3(1):246-259)." + ResearchGrade)]
    public static ExtractSignaturesResult ExtractSignatures(
        [Description("The count matrix: one row per mutation channel, one column per sample; rectangular, with finite non-negative counts.")] double[][] countMatrix,
        [Description("Number of signatures to extract (>= 1 and at most the number of channels).")] int rank,
        [Description("Seed of the initial factors; the same arguments always give the same factorisation.")] int seed,
        [Description("Maximum multiplicative updates (>= 1); library default 10000.")] int maxIterations = OncologyAnalyzer.DefaultNmfMaxIterations,
        [Description("Relative objective change at which the run stops (>= 0); library default 1e-10, and 0 uses every iteration.")] double tolerance = OncologyAnalyzer.DefaultNmfTolerance,
        [Description("NMF objective, case-insensitive: Frobenius (default, squared error) or KullbackLeibler (the divergence of the count model).")] string? objective = null)
    {
        var result = OncologyAnalyzer.ExtractSignatures(
            ToSignatureMatrix(countMatrix, nameof(countMatrix)),
            rank,
            ParseEnum(objective, nameof(objective), OncologyAnalyzer.NmfObjective.Frobenius),
            maxIterations,
            tolerance,
            seed);

        return new ExtractSignaturesResult(
            result.Signatures, result.Exposures, result.FinalResidual, result.Iterations, result.ObjectiveHistory);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.SelectRank(...)</c>: the SigProfilerExtractor stability-versus-error
    /// selection block (Islam et al. 2022, Cell Genomics 2(11):100179; Brunet et al. 2004, PNAS
    /// 101(12):4164-4169).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="countMatrix">Channels by samples count matrix.</param>
    /// <param name="minRank">Smallest candidate rank.</param>
    /// <param name="maxRank">Largest candidate rank.</param>
    /// <param name="seed">Seed of the run series.</param>
    /// <param name="runs">Independent factorisations per rank.</param>
    /// <param name="objective">The NMF objective.</param>
    /// <param name="stabilityThreshold">Average stability a rank must reach.</param>
    /// <param name="minStability">Smallest per-signature stability a rank must reach.</param>
    /// <param name="maxIterations">Maximum multiplicative updates per run.</param>
    /// <param name="tolerance">Relative objective change at which a run stops.</param>
    /// <param name="resample">Whether each run resamples the matrix.</param>
    /// <param name="combinedStability">Combined-stability threshold of the selection block.</param>
    /// <returns>The selected rank with the diagnostics of every candidate.</returns>
    [McpServerTool(Name = "select_signature_rank", Title = "Oncology — Select Signature Rank", ReadOnly = true, OpenWorld = false)]
    [Description("Choose the number of mutational signatures a count matrix supports: each candidate rank is factorised several times, the runs are clustered, and the rank is picked from the silhouette stability and the reconstruction error (SigProfilerExtractor stability-versus-error block; Islam et al. 2022, Cell Genomics 2(11):100179; Brunet et al. 2004, PNAS 101(12):4164-4169)." + ResearchGrade)]
    public static SelectSignatureRankResult SelectSignatureRank(
        [Description("The count matrix: one row per mutation channel, one column per sample; rectangular, with finite non-negative counts.")] double[][] countMatrix,
        [Description("Smallest candidate rank (>= 1).")] int minRank,
        [Description("Largest candidate rank (>= minRank and at most the number of channels).")] int maxRank,
        [Description("Seed of the run series; the same arguments always give the same selection.")] int seed,
        [Description("Independent factorisations per rank (>= 1); above rank 1 more than one run is needed, since stability comes from clustering the runs. Library default 20.")] int runs = OncologyAnalyzer.DefaultRankSelectionRuns,
        [Description("NMF objective, case-insensitive: KullbackLeibler (library default) or Frobenius.")] string? objective = null,
        [Description("Average silhouette stability a rank must reach, in [0, 1]; library default 0.80.")] double stabilityThreshold = OncologyAnalyzer.DefaultRankStabilityThreshold,
        [Description("Smallest per-signature stability a rank must reach, in [0, 1]; library default 0.20.")] double minStability = OncologyAnalyzer.DefaultMinSignatureStability,
        [Description("Maximum multiplicative updates per run (>= 1); library default 10000.")] int maxIterations = OncologyAnalyzer.DefaultNmfMaxIterations,
        [Description("Relative objective change at which a run stops (>= 0); library default 1e-10.")] double tolerance = OncologyAnalyzer.DefaultNmfTolerance,
        [Description("true (library default): each run resamples the count matrix, as SigProfilerExtractor does; false: every run sees the observed matrix.")] bool resample = true,
        [Description("Combined-stability threshold of the selection block, a fraction in [0, 1]; library default 1.0.")] double combinedStability = OncologyAnalyzer.DefaultCombinedStabilityThreshold)
    {
        var result = OncologyAnalyzer.SelectRank(
            ToSignatureMatrix(countMatrix, nameof(countMatrix)),
            minRank,
            maxRank,
            ParseEnum(objective, nameof(objective), OncologyAnalyzer.NmfObjective.KullbackLeibler),
            runs,
            stabilityThreshold,
            minStability,
            maxIterations,
            tolerance,
            seed,
            resample,
            combinedStability);

        var perRank = new RankStabilityItem[result.PerRank.Count];
        for (int i = 0; i < perRank.Length; i++)
        {
            var rank = result.PerRank[i];
            perRank[i] = new RankStabilityItem(
                rank.Rank,
                NullIfNotFinite(rank.CopheneticCorrelation),
                NullIfNotFinite(rank.AverageStability),
                NullIfNotFinite(rank.MinimumStability),
                NullIfNotFinite(rank.MeanReconstructionError),
                NullIfNotFinite(rank.MedianSampleRelativeL2Error),
                NullIfNotFinite(rank.RankSumPValue));
        }

        return new SelectSignatureRankResult(result.SelectedRank, perRank);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.MatchToReferenceSignatures(IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;, IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;, bool)</c>:
    /// the best reference per extracted signature by cosine similarity
    /// (Alexandrov et al. 2020; SigProfilerExtractor <c>cos_sim_matrix</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="extractedSignatures">The de novo signatures.</param>
    /// <param name="referenceSignatures">The reference catalogue, e.g. COSMIC SBS.</param>
    /// <param name="oneToOne">Whether a reference may match at most one extracted signature.</param>
    /// <returns>One match per extracted signature.</returns>
    [McpServerTool(Name = "match_to_reference_signatures", Title = "Oncology — Match to Reference Signatures", ReadOnly = true, OpenWorld = false)]
    [Description("Match de novo extracted signatures to a reference catalogue such as COSMIC SBS, reporting for each extracted signature its best reference and their cosine similarity (Alexandrov et al. 2020, Nature 578:94-101; SigProfilerExtractor)." + ResearchGrade)]
    public static MatchToReferenceSignaturesResult MatchToReferenceSignatures(
        [Description("The extracted signatures, each with one finite non-negative weight per channel.")] double[][] extractedSignatures,
        [Description("The reference signatures, spanning the same channels as the extracted ones; at least one.")] double[][] referenceSignatures,
        [Description("false (library default): every extracted signature takes its best reference, so two may share one. true: each reference is assigned at most once, greedily by similarity.")] bool oneToOne = false)
    {
        var matches = OncologyAnalyzer.MatchToReferenceSignatures(
            ToSignatureMatrix(extractedSignatures, nameof(extractedSignatures)),
            ToSignatureMatrix(referenceSignatures, nameof(referenceSignatures)),
            oneToOne);

        var items = new SignatureMatchItem[matches.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var match = matches[i];
            items[i] = new SignatureMatchItem(
                match.ExtractedIndex, match.ReferenceIndex, NullIfNotFinite(match.CosineSimilarity));
        }

        return new MatchToReferenceSignaturesResult(items);
    }

    #endregion

    #region Exposure uncertainty (ONCO-SIG-003)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.BootstrapExposures(IReadOnlyList&lt;int&gt;, IReadOnlyList&lt;IReadOnlyList&lt;double&gt;&gt;, int, double, int, BootstrapResampling)</c>:
    /// percentile confidence intervals from resampled catalogues
    /// (Huang et al. 2018, Bioinformatics 34(2):330-337; sigminer <c>sig_fit_bootstrap</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="catalog">The observed catalogue counts.</param>
    /// <param name="signatures">The signatures to fit.</param>
    /// <param name="replicates">Bootstrap replicates.</param>
    /// <param name="confidence">Two-sided confidence level.</param>
    /// <param name="seed">Seed of the resampling.</param>
    /// <returns>One confidence interval per signature.</returns>
    [McpServerTool(Name = "bootstrap_signature_exposures", Title = "Oncology — Bootstrap Signature Exposures", ReadOnly = true, OpenWorld = false)]
    [Description("Bootstrap confidence intervals of signature exposures: the catalogue is resampled, the signatures are refitted in every replicate, and the percentile bounds are reported beside the point estimate (Huang et al. 2018, Bioinformatics 34(2):330-337; sigminer sig_fit_bootstrap)." + ResearchGrade)]
    public static BootstrapSignatureExposuresResult BootstrapSignatureExposures(
        [Description("The observed catalogue: one non-negative mutation count per channel.")] int[] catalog,
        [Description("The signatures to fit, each with one finite non-negative weight per catalogue channel.")] double[][] signatures,
        [Description("Seed of the resampling; the same arguments always give the same intervals.")] int seed,
        [Description("Bootstrap replicates (>= 1); library default 1000.")] int replicates = OncologyAnalyzer.DefaultBootstrapReplicates,
        [Description("Two-sided confidence level in (0, 1), exclusive; library default 0.95.")] double confidence = OncologyAnalyzer.DefaultBootstrapConfidence)
    {
        ArgumentNullException.ThrowIfNull(catalog);

        var intervals = OncologyAnalyzer.BootstrapExposures(
            catalog, ToSignatureMatrix(signatures, nameof(signatures)), replicates, confidence, seed);

        var items = new ExposureConfidenceIntervalItem[intervals.Count];
        for (int i = 0; i < items.Length; i++)
        {
            var interval = intervals[i];
            items[i] = new ExposureConfidenceIntervalItem(
                interval.PointEstimate, interval.Mean, interval.Lower, interval.Upper, interval.Confidence);
        }

        return new BootstrapSignatureExposuresResult(items);
    }

    #endregion

    #region Mutational processes (ONCO-SIG-004)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.GetMutationalProcess(string)</c>: the curated COSMIC aetiology of a
    /// signature label (COSMIC Mutational Signatures v3.4; Alexandrov et al. 2020).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="signatureLabel">The COSMIC signature label.</param>
    /// <returns>The aetiology name, or Unknown.</returns>
    [McpServerTool(Name = "get_mutational_process", Title = "Oncology — Get Mutational Process", ReadOnly = true, OpenWorld = false)]
    [Description("The curated COSMIC aetiology of a single-base-substitution signature label, e.g. SBS2 is APOBEC activity and SBS4 tobacco smoking; a label with no curated aetiology is Unknown (COSMIC Mutational Signatures v3.4; Alexandrov et al. 2020, Nature 578:94-101)." + ResearchGrade)]
    public static GetMutationalProcessResult GetMutationalProcess(
        [Description("The COSMIC signature label, e.g. SBS1; matched exactly.")] string signatureLabel)
    {
        RequireSymbol(signatureLabel, nameof(signatureLabel));
        return new GetMutationalProcessResult(OncologyAnalyzer.GetMutationalProcess(signatureLabel).ToString());
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ClassifyMutationalProcess(IReadOnlyList&lt;(string, double)&gt;, double)</c>:
    /// normalises the exposures, drops those below the cut-off and aggregates the rest by aetiology
    /// (Rosenthal et al. 2016, Genome Biology 17:31, deconstructSigs; COSMIC).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="exposures">Signature labels with their fitted exposures.</param>
    /// <param name="contributionCutoff">Normalised contribution a signature must exceed to be active.</param>
    /// <returns>The active processes and the dominant one.</returns>
    [McpServerTool(Name = "classify_mutational_process", Title = "Oncology — Classify Mutational Process", ReadOnly = true, OpenWorld = false)]
    [Description("Turn fitted signature exposures into active mutational processes: the exposures are normalised by their sum, signatures below the deconstructSigs cut-off of 0.06 are dropped, and the rest are aggregated by their COSMIC aetiology, naming the dominant process (Rosenthal et al. 2016, Genome Biology 17:31; COSMIC)." + ResearchGrade)]
    public static ClassifyMutationalProcessResult ClassifyMutationalProcess(
        [Description("The fitted exposures, each a COSMIC signature label with a finite non-negative exposure.")] SignatureExposureItem[] exposures,
        [Description("Normalised contribution a signature must exceed to count as active, in [0, 1); library default 0.06 (deconstructSigs signature.cutoff).")] double contributionCutoff = OncologyAnalyzer.DefaultSignatureContributionCutoff)
    {
        ArgumentNullException.ThrowIfNull(exposures);

        var library = new (string Signature, double Exposure)[exposures.Length];
        for (int i = 0; i < library.Length; i++)
        {
            SignatureExposureItem exposure = exposures[i];
            RequireNotNull(exposure, nameof(exposures));
            RequireSymbol(exposure.Signature, nameof(exposures));
            library[i] = (exposure.Signature, exposure.Exposure);
        }

        var classification = OncologyAnalyzer.ClassifyMutationalProcess(library, contributionCutoff);

        var active = new ProcessActivityItem[classification.ActiveProcesses.Count];
        for (int i = 0; i < active.Length; i++)
        {
            var process = classification.ActiveProcesses[i];
            active[i] = new ProcessActivityItem(process.Process.ToString(), process.Contribution);
        }

        return new ClassifyMutationalProcessResult(active, classification.DominantProcess.ToString());
    }

    #endregion

    // Argument shaping shared by the signature tools: a jagged array reaches the library as a list of lists,
    // and a null row would surface as a NullReferenceException instead of a usable message.
    private static IReadOnlyList<IReadOnlyList<double>> ToSignatureMatrix(double[][] rows, string parameterName)
    {
        RequireNotNull(rows, parameterName);

        foreach (double[] row in rows)
        {
            RequireNotNull(row, parameterName);
        }

        return rows;
    }
}
