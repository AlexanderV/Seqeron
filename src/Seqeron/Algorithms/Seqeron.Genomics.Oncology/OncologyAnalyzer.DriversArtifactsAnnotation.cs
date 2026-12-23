using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Driver Mutation Detection (20/20 rule)

    /// <summary>
    /// Fraction-of-mutations threshold of the Vogelstein 20/20 rule: the oncogene (recurrent) or tumor-suppressor
    /// (inactivating) fraction must be <b>more than</b> this value. Source: Vogelstein B et al. (2013), Science
    /// 339(6127):1546–1558 — "we simply require that &gt;20% of the recorded mutations in the gene are at recurrent
    /// positions and are missense" and "&gt;20% of the recorded mutations in the gene are inactivating".
    /// </summary>
    public const double DriverGeneFractionThreshold = 0.20;

    /// <summary>
    /// Largest inactivating fraction a gene that meets the oncogene criterion may have and still be called an
    /// oncogene; above it the gene is a tumor suppressor, "as oncogenes rarely harbour inactivating mutations".
    /// Source: the Vogelstein (2013) table S2A scheme as reproduced by Pereira B et al. (2016), Nat Commun 7:11479
    /// (Methods: ONC score &gt; 0.2 and TSG score &gt; 0.05 → tumor suppressor) and by the KarchinLab 20/20+
    /// <c>vogelstein_classifier.py</c> (<c>del_pct &lt;= .05</c> → oncogene).
    /// </summary>
    public const double OncogeneMaxTruncatingFraction = 0.05;

    /// <summary>
    /// Default minimum number of mutations at the same codon for that codon to count as <i>recurrent</i>.
    /// Source: Pereira et al. (2016) ("affected the same codon") and Miller ML et al. (2017), Oncotarget
    /// 8(20):33321–33333 ("at least two mutations"). Value = 2.
    /// </summary>
    public const int RecurrentPositionMinCount = 2;

    /// <summary>
    /// The functional consequence of a coding mutation, restricted to the categories the 20/20 rule
    /// distinguishes. Inactivating categories are nonsense, stop-loss, translation-start-site, frameshift and
    /// splice-site changes (Schroeder et al. 2014; Pereira et al. 2016; KarchinLab 20/20+ <c>feature_utils.py</c>);
    /// missense substitutions and in-frame indels can be recurrent (Pereira et al. 2016).
    /// </summary>
    public enum MutationConsequence
    {
        /// <summary>Amino-acid-changing substitution (contributes to the oncogene criterion when recurrent).</summary>
        Missense,

        /// <summary>Premature/lost stop codon (nonsense, stop-loss) — inactivating.</summary>
        Nonsense,

        /// <summary>Insertion/deletion shifting the reading frame — inactivating.</summary>
        Frameshift,

        /// <summary>Mutation at a splice donor/acceptor site — inactivating.</summary>
        SpliceSite,

        /// <summary>Synonymous or other change (counts toward the denominator only).</summary>
        Other,

        /// <summary>In-frame insertion/deletion (contributes to the oncogene criterion when recurrent).</summary>
        InframeIndel,

        /// <summary>Loss of the translation start site — inactivating.</summary>
        TranslationStartSite
    }

    /// <summary>The 20/20-rule role assigned to a gene from its mutation spectrum.</summary>
    public enum DriverGeneRole
    {
        /// <summary>&gt;20% recurrent missense / in-frame and at most 5% inactivating mutations.</summary>
        Oncogene,

        /// <summary>&gt;20% inactivating mutations, or &gt;20% recurrent with &gt;5% inactivating.</summary>
        TumorSuppressor,

        /// <summary>No criterion met: not classified as a driver gene.</summary>
        Ambiguous
    }

    /// <summary>
    /// A single coding mutation observed in a gene, reduced to the features the 20/20 rule needs.
    /// </summary>
    /// <param name="Gene">Gene symbol the mutation falls in.</param>
    /// <param name="ProteinPosition">1-based codon / amino-acid position used to detect recurrence.</param>
    /// <param name="Consequence">Functional consequence category.</param>
    public readonly record struct GeneMutation(string Gene, int ProteinPosition, MutationConsequence Consequence);

    /// <summary>
    /// The 20/20-rule classification of one gene, with the two criterion fractions that produced it.
    /// </summary>
    /// <param name="Gene">Gene symbol.</param>
    /// <param name="Role">Assigned <see cref="DriverGeneRole"/>.</param>
    /// <param name="TruncatingFraction">Fraction of mutations that are inactivating (TSG score), in [0, 1].</param>
    /// <param name="RecurrentMissenseFraction">Fraction of mutations that are missense or in-frame indels at a recurrent codon (oncogene score), in [0, 1].</param>
    /// <param name="MutationCount">Total number of mutations considered (the denominator).</param>
    public readonly record struct DriverGeneClassification(
        string Gene,
        DriverGeneRole Role,
        double TruncatingFraction,
        double RecurrentMissenseFraction,
        int MutationCount);

    /// <summary>
    /// Count parameters of the 20/20 rule. The defaults apply the rule as stated in the main text of
    /// Vogelstein et al. (2013): no minimum mutation counts.
    /// </summary>
    public sealed record DriverGeneRuleOptions
    {
        private readonly int _minOncogeneRecurrentMutations;
        private readonly int _minTumorSuppressorInactivatingMutations;
        private readonly int _recurrentPositionMinCount = OncologyAnalyzer.RecurrentPositionMinCount;

        /// <summary>No minimum mutation counts; a codon is recurrent from 2 mutations.</summary>
        public static DriverGeneRuleOptions Default { get; } = new();

        /// <summary>
        /// The count floors used for the COSMIC-wide analysis (404,863 mutations): at least 10 recurrent mutations
        /// for an oncogene and 7 inactivating mutations for a tumor suppressor (Van den Eynden J
        /// et al. 2015, SomInaClust, BMC Bioinformatics 16:125; KarchinLab 20/20+ <c>vogelstein_classifier.py</c>,
        /// <c>onco_min=10</c>, <c>tsg_min=7</c>). They are calibrated to that database size.
        /// </summary>
        public static DriverGeneRuleOptions VogelsteinCountThresholds { get; } = new()
        {
            MinOncogeneRecurrentMutations = 10,
            MinTumorSuppressorInactivatingMutations = 7
        };

        /// <summary>Minimum number of recurrent mutations required for an oncogene call (≥ 0).</summary>
        public int MinOncogeneRecurrentMutations
        {
            get => _minOncogeneRecurrentMutations;
            init
            {
                ArgumentOutOfRangeException.ThrowIfNegative(value);
                _minOncogeneRecurrentMutations = value;
            }
        }

        /// <summary>Minimum number of inactivating mutations required for a tumor-suppressor call (≥ 0).</summary>
        public int MinTumorSuppressorInactivatingMutations
        {
            get => _minTumorSuppressorInactivatingMutations;
            init
            {
                ArgumentOutOfRangeException.ThrowIfNegative(value);
                _minTumorSuppressorInactivatingMutations = value;
            }
        }

        /// <summary>Minimum number of mutations at one codon for it to be recurrent (≥ 2).</summary>
        public int RecurrentPositionMinCount
        {
            get => _recurrentPositionMinCount;
            init
            {
                ArgumentOutOfRangeException.ThrowIfLessThan(value, 2);
                _recurrentPositionMinCount = value;
            }
        }
    }

    /// <summary>
    /// Classifies a single gene by the Vogelstein 20/20 rule from all its observed coding mutations, using
    /// <see cref="DriverGeneRuleOptions.Default"/>. With f_OG the fraction of mutations that are missense or
    /// in-frame indels at a recurrent codon and f_TSG the inactivating fraction:
    /// <list type="bullet">
    /// <item>f_OG &gt; 0.20 and f_TSG ≤ 0.05 → <see cref="DriverGeneRole.Oncogene"/>;</item>
    /// <item>f_OG &gt; 0.20 and f_TSG &gt; 0.05 → <see cref="DriverGeneRole.TumorSuppressor"/>;</item>
    /// <item>otherwise f_TSG &gt; 0.20 → <see cref="DriverGeneRole.TumorSuppressor"/>;</item>
    /// <item>otherwise <see cref="DriverGeneRole.Ambiguous"/>.</item>
    /// </list>
    /// Source: Vogelstein et al. (2013); Pereira et al. (2016); KarchinLab 20/20+ <c>vogelstein_classifier.py</c>.
    /// </summary>
    /// <param name="mutations">All coding mutations observed in one gene.</param>
    /// <returns>The gene's 20/20-rule classification with its criterion fractions.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="mutations"/> is null.</exception>
    /// <exception cref="ArgumentException">The mutations name more than one gene.</exception>
    public static DriverGeneClassification ClassifyGene(IEnumerable<GeneMutation> mutations) =>
        ClassifyGene(mutations, DriverGeneRuleOptions.Default);

    /// <summary>
    /// <see cref="ClassifyGene(IEnumerable{GeneMutation})"/> with explicit count parameters. A criterion whose
    /// count floor is not reached is not met.
    /// </summary>
    /// <param name="mutations">All coding mutations observed in one gene.</param>
    /// <param name="options">Count parameters of the rule.</param>
    /// <returns>The gene's 20/20-rule classification with its criterion fractions.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The mutations name more than one gene.</exception>
    public static DriverGeneClassification ClassifyGene(
        IEnumerable<GeneMutation> mutations,
        DriverGeneRuleOptions options)
    {
        ArgumentNullException.ThrowIfNull(mutations);
        ArgumentNullException.ThrowIfNull(options);

        var list = mutations as IReadOnlyList<GeneMutation> ?? mutations.ToList();
        int total = list.Count;
        if (total == 0)
        {
            return new DriverGeneClassification(string.Empty, DriverGeneRole.Ambiguous, 0.0, 0.0, 0);
        }

        string gene = list[0].Gene;
        if (list.Any(m => !string.Equals(m.Gene, gene, StringComparison.Ordinal)))
        {
            throw new ArgumentException("All mutations must belong to one gene.", nameof(mutations));
        }

        int truncating = list.Count(IsTruncating);
        var recurrentPositions = FindRecurrentPositions(list, options.RecurrentPositionMinCount);
        int recurrent = list.Count(m => IsRecurrent(m, recurrentPositions));

        double truncatingFraction = (double)truncating / total;
        double recurrentFraction = (double)recurrent / total;

        DriverGeneRole role;
        if (MeetsOncogeneCriterion(recurrentFraction, recurrent, options))
        {
            if (truncatingFraction <= OncogeneMaxTruncatingFraction)
            {
                role = DriverGeneRole.Oncogene;
            }
            else
            {
                role = truncating >= options.MinTumorSuppressorInactivatingMutations
                    ? DriverGeneRole.TumorSuppressor
                    : DriverGeneRole.Ambiguous;
            }
        }
        else if (truncatingFraction > DriverGeneFractionThreshold
                 && truncating >= options.MinTumorSuppressorInactivatingMutations)
        {
            role = DriverGeneRole.TumorSuppressor;
        }
        else
        {
            role = DriverGeneRole.Ambiguous;
        }

        return new DriverGeneClassification(gene, role, truncatingFraction, recurrentFraction, total);
    }

    /// <summary>
    /// Computes the 20/20-rule driver-signal score for one gene: the larger of its inactivating fraction and its
    /// recurrent fraction, in [0, 1]. It is NOT an external pathogenicity model (CADD/SIFT/PolyPhen) nor the
    /// 20/20+ random-forest score, which are not implemented. Source: Vogelstein et al. (2013) 20/20 rule.
    /// </summary>
    /// <param name="mutations">All coding mutations observed in one gene.</param>
    /// <returns>max(inactivating fraction, recurrent fraction), in [0, 1].</returns>
    /// <exception cref="ArgumentNullException"><paramref name="mutations"/> is null.</exception>
    /// <exception cref="ArgumentException">The mutations name more than one gene.</exception>
    public static double ScoreDriverPotential(IEnumerable<GeneMutation> mutations)
    {
        var c = ClassifyGene(mutations);
        return Math.Max(c.TruncatingFraction, c.RecurrentMissenseFraction);
    }

    /// <summary>
    /// Tests whether a mutation's (gene, protein position) is present in a caller-supplied set of known
    /// cancer hotspot positions. Curated hotspot catalogs (COSMIC, Cancer Hotspots, OncoKB) are supplied by the
    /// caller rather than hardcoded. The test is by position only; the consequence is not inspected.
    /// </summary>
    /// <param name="mutation">The mutation to test.</param>
    /// <param name="knownHotspots">Set of known hotspots as (gene, protein position) pairs.</param>
    /// <returns><c>true</c> when (gene, position) is in <paramref name="knownHotspots"/>; otherwise <c>false</c>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="knownHotspots"/> is null.</exception>
    public static bool MatchCancerHotspots(
        GeneMutation mutation,
        IReadOnlySet<(string Gene, int ProteinPosition)> knownHotspots)
    {
        ArgumentNullException.ThrowIfNull(knownHotspots);
        return knownHotspots.Contains((mutation.Gene, mutation.ProteinPosition));
    }

    /// <summary>
    /// Identifies driver gene <i>mutations</i>, using <see cref="DriverGeneRuleOptions.Default"/>. A driver gene
    /// also carries passenger mutations (Vogelstein et al. 2013, "Drivers Versus Passenger Mutations"), so only
    /// the mutations that make up the gene's score are returned (Pereira et al. 2016, "functional mutations"):
    /// <list type="bullet">
    /// <item>oncogene — recurrent missense / in-frame mutations;</item>
    /// <item>tumor suppressor — inactivating mutations; also the recurrent ones when the gene passes the
    /// oncogene criterion too, i.e. its recurrent fraction is above 0.20 and the
    /// <see cref="DriverGeneRuleOptions.MinOncogeneRecurrentMutations"/> floor is reached (the TP53 pattern,
    /// Pereira et al. 2016);</item>
    /// <item>any gene — a mutation at a caller-supplied known hotspot, unless its consequence is
    /// <see cref="MutationConsequence.Other"/>.</item>
    /// </list>
    /// The result is a subset of the input, in input order. Genes are grouped by ordinal symbol.
    /// </summary>
    /// <param name="mutations">All somatic coding mutations (one entry per observed mutation).</param>
    /// <param name="knownHotspots">Optional caller-supplied hotspot set; null is treated as empty.</param>
    /// <returns>The driver mutations.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="mutations"/> is null.</exception>
    public static IReadOnlyList<GeneMutation> IdentifyDriverMutations(
        IEnumerable<GeneMutation> mutations,
        IReadOnlySet<(string Gene, int ProteinPosition)>? knownHotspots = null) =>
        IdentifyDriverMutations(mutations, knownHotspots, DriverGeneRuleOptions.Default);

    /// <summary>
    /// <see cref="IdentifyDriverMutations(IEnumerable{GeneMutation}, IReadOnlySet{ValueTuple{string, int}})"/>
    /// with explicit count parameters.
    /// </summary>
    /// <param name="mutations">All somatic coding mutations (one entry per observed mutation).</param>
    /// <param name="knownHotspots">Caller-supplied hotspot set; null is treated as empty.</param>
    /// <param name="options">Count parameters of the rule.</param>
    /// <returns>The driver mutations.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="mutations"/> or <paramref name="options"/> is null.</exception>
    public static IReadOnlyList<GeneMutation> IdentifyDriverMutations(
        IEnumerable<GeneMutation> mutations,
        IReadOnlySet<(string Gene, int ProteinPosition)>? knownHotspots,
        DriverGeneRuleOptions options)
    {
        ArgumentNullException.ThrowIfNull(mutations);
        ArgumentNullException.ThrowIfNull(options);

        var list = mutations as IReadOnlyList<GeneMutation> ?? mutations.ToList();

        // Classify each gene once from its full mutation spectrum.
        var driverGenes = new Dictionary<string, (DriverGeneRole Role, bool RecurrentAreDrivers, HashSet<int> Recurrent)>(
            StringComparer.Ordinal);
        foreach (var byGene in list.GroupBy(m => m.Gene, StringComparer.Ordinal))
        {
            var geneMutations = byGene.ToList();
            var call = ClassifyGene(geneMutations, options);
            if (call.Role != DriverGeneRole.Ambiguous)
            {
                var positions = FindRecurrentPositions(geneMutations, options.RecurrentPositionMinCount);
                bool meetsOncogeneCriterion = MeetsOncogeneCriterion(
                    call.RecurrentMissenseFraction, geneMutations.Count(m => IsRecurrent(m, positions)), options);
                driverGenes[byGene.Key] = (call.Role, meetsOncogeneCriterion, positions);
            }
        }

        var drivers = new List<GeneMutation>();
        foreach (var mutation in list)
        {
            bool isDriver = knownHotspots is not null
                && mutation.Consequence != MutationConsequence.Other
                && MatchCancerHotspots(mutation, knownHotspots);

            if (!isDriver && driverGenes.TryGetValue(mutation.Gene, out var gene))
            {
                isDriver = (gene.Role == DriverGeneRole.TumorSuppressor && IsTruncating(mutation))
                    || (gene.RecurrentAreDrivers && IsRecurrent(mutation, gene.Recurrent));
            }

            if (isDriver)
            {
                drivers.Add(mutation);
            }
        }

        return drivers;
    }

    // The oncogene side of the 20/20 rule: recurrent fraction above 0.20 and the count floor reached.
    private static bool MeetsOncogeneCriterion(double recurrentFraction, int recurrent, DriverGeneRuleOptions options) =>
        recurrentFraction > DriverGeneFractionThreshold && recurrent >= options.MinOncogeneRecurrentMutations;

    private static bool IsTruncating(GeneMutation mutation) =>
        mutation.Consequence is MutationConsequence.Nonsense
            or MutationConsequence.Frameshift
            or MutationConsequence.SpliceSite
            or MutationConsequence.TranslationStartSite;

    private static bool IsNonTruncatingProteinChange(GeneMutation mutation) =>
        mutation.Consequence is MutationConsequence.Missense or MutationConsequence.InframeIndel;

    private static bool IsRecurrent(GeneMutation mutation, HashSet<int> recurrentPositions) =>
        IsNonTruncatingProteinChange(mutation) && recurrentPositions.Contains(mutation.ProteinPosition);

    /// <summary>Codons carrying at least <paramref name="minCount"/> missense / in-frame mutations.</summary>
    private static HashSet<int> FindRecurrentPositions(IReadOnlyList<GeneMutation> mutations, int minCount) =>
        mutations.Where(IsNonTruncatingProteinChange)
            .GroupBy(m => m.ProteinPosition)
            .Where(g => g.Count() >= minCount)
            .Select(g => g.Key)
            .ToHashSet();

    #endregion


    #region Sequencing Artifact Detection

    /// <summary>
    /// GIV (Global Imbalance Value) threshold above which a library is declared damaged for a given
    /// substitution type. Source: Chen L. et al. (2017), Science 355(6326):752–756, as summarized in
    /// Nature Methods (2017) 14:330 ("DNA variants or DNA damage?"): "A GIV score of 1 indicates there
    /// is no DNA damage and a GIV score above 1.5 is defined as damaged DNA." Value = 1.5.
    /// </summary>
    public const double DamagedGivThreshold = 1.5;

    /// <summary>
    /// GIV value of a perfectly balanced (undamaged) library: equal G&gt;T counts in read 1 and read 2.
    /// Source: Chen et al. (2017) / Nature Methods (2017) — GIV = 1 means no DNA damage. Value = 1.0.
    /// </summary>
    public const double UndamagedGivScore = 1.0;

    /// <summary>
    /// Minimum two-sided Fisher exact p-value used before Phred-scaling the strand-bias score, mirroring
    /// GATK's <c>FisherStrand.MIN_PVALUE</c>. Source: Broad Institute GATK, FisherStrand.java
    /// (<c>static final double MIN_PVALUE = 1E-320;</c>). Caps FS so a p-value of 0 does not produce
    /// an infinite Phred score.
    /// </summary>
    private const double MinFisherPValue = 1E-320;

    /// <summary>
    /// FisherStrand above which an SNV fails GATK's generic hard filter. Source: Broad Institute, gatk-docs
    /// "(howto) Apply hard filters to a call set" (SNPs: <c>FS &gt; 60.0</c>).
    /// </summary>
    public const double SnvMaxFisherStrand = 60.0;

    /// <summary>
    /// StrandOddsRatio above which an SNV fails GATK's generic hard filter. Source: Broad Institute, gatk-docs
    /// "(howto) Apply hard filters to a call set" (SNPs: <c>SOR &gt; 3.0</c>).
    /// </summary>
    public const double SnvMaxStrandOddsRatio = 3.0;

    /// <summary>
    /// Artifact-probability threshold of a single call: GATK <c>FilterMutectCalls --initial-threshold</c> default
    /// (<c>M2FiltersArgumentCollection.DEFAULT_INITIAL_POSTERIOR_THRESHOLD</c>).
    /// </summary>
    public const double DefaultArtifactProbabilityThreshold = 0.1;

    // GATK Mutect2FilteringEngine.EPSILON: the threshold is clamped to [ε, 1 − ε].
    private const double ArtifactThresholdEpsilon = 1.0e-10;

    // GATK FisherStrand.TARGET_TABLE_SIZE: tables with more than twice this many reads are scaled down to it.
    private const int FisherTargetTableSize = 200;

    /// <summary>
    /// Substitution class of a variant with respect to the two common chemistry artifacts. The class is a label,
    /// not evidence: true somatic variants fall into the same classes. The two classes are disjoint:
    /// deamination is C&gt;T / G&gt;A, oxidation G&gt;T / C&gt;A (Do &amp; Dobrovic 2015; Chen et al. 2017).
    /// </summary>
    public enum ArtifactType
    {
        /// <summary>Not one of the two substitution classes (it can still be flagged by strand or orientation evidence).</summary>
        None,

        /// <summary>
        /// FFPE cytosine-deamination class: C&gt;T or G&gt;A (collectively C:G&gt;T:A). Deaminated
        /// cytosine becomes uracil, which pairs with adenine. Source: Do &amp; Dobrovic (2015).
        /// </summary>
        FfpeDeamination,

        /// <summary>
        /// OxoG (8-oxoguanine) oxidation class: G&gt;T (read 1) or C&gt;A (read 2, reverse complement).
        /// Source: Chen et al. (2017).
        /// </summary>
        OxoG
    }

    /// <summary>How <see cref="ClassifyArtifact(ArtifactObservation, ArtifactFilterOptions)"/> decides that a call is an artifact.</summary>
    public enum ArtifactDetectionMode
    {
        /// <summary>
        /// Per-variant evidence only (default): GATK strand-bias hard filters (FS, SOR) and, when the orientation
        /// counts and learned priors are supplied, the GATK read-orientation artifact posterior.
        /// </summary>
        EvidenceBased,

        /// <summary>
        /// Opt-in screen that flags every C&gt;T / G&gt;A call by substitution class, and every G&gt;T / C&gt;A call
        /// whose per-variant R1/R2 ratio exceeds <see cref="DamagedGivThreshold"/>. True somatic variants are
        /// removed too; no reference tool filters this way.
        /// </summary>
        SubstitutionClassScreen
    }

    /// <summary>Settings of artifact classification and filtering.</summary>
    public sealed record ArtifactFilterOptions
    {
        /// <summary>Decision rule.</summary>
        public ArtifactDetectionMode Mode { get; init; } = ArtifactDetectionMode.EvidenceBased;

        /// <summary>
        /// Priors of the sample, from <see cref="LearnReadOrientationModel"/>. Null: the orientation model is not
        /// applied (as GATK <c>ReadOrientationFilter</c> without a prior table).
        /// </summary>
        public IReadOnlyDictionary<string, ReadOrientationPrior>? ReadOrientationPriors { get; init; }

        /// <summary>
        /// A call is an orientation artifact when its posterior exceeds this value (clamped to
        /// [1e-10, 1 − 1e-10] as in GATK). Null (default): for a set of variants, the GATK
        /// <c>FilterMutectCalls</c> optimal-F-score threshold of the set
        /// (<see cref="CalculateOptimalFScoreThreshold"/>); for a single call,
        /// <see cref="DefaultArtifactProbabilityThreshold"/>.
        /// </summary>
        public double? ArtifactProbabilityThreshold { get; init; }

        /// <summary>A call with FS above this fails the strand-bias filter.</summary>
        public double MaxFisherStrand { get; init; } = SnvMaxFisherStrand;

        /// <summary>A call with SOR above this fails the strand-bias filter.</summary>
        public double MaxStrandOddsRatio { get; init; } = SnvMaxStrandOddsRatio;
    }

    /// <summary>
    /// One observed candidate SNV with its read evidence. The strand counts feed FisherStrand and
    /// StrandOddsRatio; <see cref="Orientation"/> feeds the read-orientation model. The read-mate counts
    /// (<paramref name="AltReadsR1"/> / <paramref name="AltReadsR2"/>) feed only the reported GIV ratio and the
    /// opt-in substitution-class screen. (The repository has no BAM reader; counts are supplied directly.)
    /// </summary>
    /// <param name="ReferenceAllele">Single reference base (A/C/G/T).</param>
    /// <param name="AlternateAllele">Single alternate base (A/C/G/T).</param>
    /// <param name="RefForward">Reference-supporting reads on the forward strand.</param>
    /// <param name="RefReverse">Reference-supporting reads on the reverse strand.</param>
    /// <param name="AltForward">Alternate-supporting reads on the forward strand.</param>
    /// <param name="AltReverse">Alternate-supporting reads on the reverse strand.</param>
    /// <param name="AltReadsR1">
    /// Alternate-supporting reads that are read 1 of the pair AND show the substitution as sequenced in its G&gt;T-type
    /// orientation — for GIV the forward-mapped reads of a G&gt;T variant, the reverse-mapped reads of a C&gt;A variant
    /// (Damage-estimator counts read-oriented substitutions). The raw read-1 alternate total is NOT usable: an
    /// orientation artifact is carried by F1R2 (G&gt;T) or F2R1 (C&gt;A) fragments, whose read 1 and read 2 cover the
    /// site about equally often.
    /// </param>
    /// <param name="AltReadsR2">The same count for read 2 of the pair.</param>
    public readonly record struct ArtifactObservation(
        char ReferenceAllele,
        char AlternateAllele,
        int RefForward,
        int RefReverse,
        int AltForward,
        int AltReverse,
        int AltReadsR1,
        int AltReadsR2)
    {
        /// <summary>
        /// Reference context and F1R2 / F2R1 counts of the site; its alternate allele and middle context base must
        /// equal <see cref="AlternateAllele"/> and <see cref="ReferenceAllele"/>. Null (or without alternate
        /// reads): no orientation evidence, so the call is never flagged for orientation.
        /// </summary>
        public ReadOrientationSite? Orientation { get; init; }
    }

    /// <summary>Artifact classification of a candidate variant with the supporting evidence.</summary>
    /// <param name="Type">Substitution class (a label, see <see cref="ArtifactType"/>).</param>
    /// <param name="GivScore">The variant's R1/R2 ratio (<see cref="CalculateGivScore"/>); 1.0 means balanced.</param>
    /// <param name="StrandBiasPhred">Phred-scaled two-sided Fisher strand-bias score (FS); 0 means none.</param>
    /// <param name="IsArtifact">True when the variant is flagged as a likely artifact.</param>
    public readonly record struct ArtifactCall(
        ArtifactType Type,
        double GivScore,
        double StrandBiasPhred,
        bool IsArtifact)
    {
        /// <summary>StrandOddsRatio (SOR) of the strand table.</summary>
        public double StrandOddsRatio { get; init; }

        /// <summary>Read-orientation artifact posterior; null when the model could not be applied.</summary>
        public double? ReadOrientationProbability { get; init; }

        /// <summary>True when FS or SOR exceeds its limit (evidence-based mode).</summary>
        public bool FailsStrandBiasFilter { get; init; }

        /// <summary>True when the orientation posterior exceeds the threshold (evidence-based mode).</summary>
        public bool FailsReadOrientationFilter { get; init; }
    }

    /// <summary>
    /// The read-1 / read-2 count ratio r1Count / r2Count of one read-oriented substitution. It equals the GIV
    /// (Global Imbalance Value, Chen et al. 2017) only when the reference base is covered equally in read 1 and
    /// read 2; <see cref="EstimateDamage"/> computes the normalised, library-wide GIV of the authors'
    /// Damage-estimator from mpileups. GIV = 1 is balanced, &gt; 1.5 damaged. When both counts are 0 there is no
    /// imbalance evidence and the ratio is 1; when only the read-2 count is 0 it is +∞.
    /// </summary>
    /// <param name="r1Count">Alternate-supporting reads from read 1 (≥ 0).</param>
    /// <param name="r2Count">Alternate-supporting reads from read 2 (≥ 0).</param>
    /// <returns>The GIV ratio r1Count / r2Count (≥ 0); 1.0 when both are 0; +∞ when only r2Count is 0.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative.</exception>
    public static double CalculateGivScore(int r1Count, int r2Count)
    {
        if (r1Count < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(r1Count), "Read-1 count cannot be negative.");
        }

        if (r2Count < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(r2Count), "Read-2 count cannot be negative.");
        }

        if (r2Count == 0)
        {
            // No read-2 support: balanced when read 1 is also empty (no imbalance evidence), otherwise a
            // maximal one-sided imbalance (Chen et al. 2017 — GIV is an R1/R2 ratio).
            return r1Count == 0 ? UndamagedGivScore : double.PositiveInfinity;
        }

        return (double)r1Count / r2Count;
    }

    /// <summary>
    /// Computes the GATK FisherStrand score FS: the Phred-scaled p-value of a two-sided Fisher exact test on
    /// the 2×2 strand contingency table [refForward, refReverse, altForward, altReverse], testing whether the
    /// reference and alternate alleles are distributed differently across forward/reverse strands (strand
    /// bias). FS = −10·log₁₀(max(p, MIN_PVALUE)); FS = 0 when there is no bias (p = 1) and grows as the
    /// alleles segregate by strand. Source: Broad Institute GATK FisherStrand / StrandBiasTest
    /// (table cell ordering ref-fwd, ref-rev, alt-fwd, alt-rev; FS = phredScaleErrorRate(p)).
    /// As in GATK, a table with more than 400 reads is first scaled down to about 200
    /// (<c>normalizeContingencyTable</c>: every cell divided by total/200 and truncated), and ties in the two-sided
    /// sum follow GATK's <c>FisherExactTest</c> (ln P ≤ ln P_obs·(1 − 10e-7)).
    /// </summary>
    /// <param name="refForward">Reference reads on the forward strand (≥ 0).</param>
    /// <param name="refReverse">Reference reads on the reverse strand (≥ 0).</param>
    /// <param name="altForward">Alternate reads on the forward strand (≥ 0).</param>
    /// <param name="altReverse">Alternate reads on the reverse strand (≥ 0).</param>
    /// <returns>The Phred-scaled FisherStrand score FS (≥ 0).</returns>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative.</exception>
    public static double CalculateStrandBias(int refForward, int refReverse, int altForward, int altReverse)
    {
        RequireNonNegative(refForward, nameof(refForward));
        RequireNonNegative(refReverse, nameof(refReverse));
        RequireNonNegative(altForward, nameof(altForward));
        RequireNonNegative(altReverse, nameof(altReverse));

        long total = (long)refForward + refReverse + altForward + altReverse;
        if (total > 2 * FisherTargetTableSize)
        {
            double factor = total / (double)FisherTargetTableSize;
            refForward = (int)(refForward / factor);
            refReverse = (int)(refReverse / factor);
            altForward = (int)(altForward / factor);
            altReverse = (int)(altReverse / factor);
        }

        double pValue = StatisticsHelper.FisherExactTwoSidedPValue(
            refForward, refReverse, altForward, altReverse, static observed => observed * (1 - 10e-7));
        double floored = Math.Max(pValue, MinFisherPValue);

        // Phred-scaled error rate: FS = -10 * log10(p) (GATK QualityUtils.phredScaleErrorRate).
        return -10.0 * Math.Log10(floored);
    }

    /// <summary>
    /// Computes the GATK StrandOddsRatio score SOR (the companion of FS that is not inflated by high coverage or
    /// by reads at exon ends): with a pseudocount of 1 in every cell of the table
    /// [refForward, refReverse, altForward, altReverse],
    /// SOR = ln(R + 1/R) + ln(refRatio) − ln(altRatio), R = (refFwd·altRev)/(refRev·altFwd), and refRatio / altRatio
    /// the smaller over the larger strand count of the allele. Source: Broad GATK
    /// <c>StrandOddsRatio.calculateSOR</c>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative.</exception>
    public static double CalculateStrandOddsRatio(int refForward, int refReverse, int altForward, int altReverse)
    {
        RequireNonNegative(refForward, nameof(refForward));
        RequireNonNegative(refReverse, nameof(refReverse));
        RequireNonNegative(altForward, nameof(altForward));
        RequireNonNegative(altReverse, nameof(altReverse));

        double refFwd = refForward + 1.0;
        double refRev = refReverse + 1.0;
        double altFwd = altForward + 1.0;
        double altRev = altReverse + 1.0;

        double ratio = (refFwd / refRev) * (altRev / altFwd) + (refRev / refFwd) * (altFwd / altRev);
        double refRatio = Math.Min(refFwd, refRev) / Math.Max(refFwd, refRev);
        double altRatio = Math.Min(altFwd, altRev) / Math.Max(altFwd, altRev);

        return Math.Log(ratio) + Math.Log(refRatio) - Math.Log(altRatio);
    }

    /// <summary>
    /// Classifies one candidate variant with the default (evidence-based) options. Without learned priors only the
    /// strand-bias filters apply; see <see cref="ClassifyArtifact(ArtifactObservation, ArtifactFilterOptions)"/>.
    /// </summary>
    /// <param name="observation">The candidate variant with its read evidence.</param>
    /// <returns>The artifact classification for this variant.</returns>
    public static ArtifactCall ClassifyArtifact(ArtifactObservation observation)
        => ClassifyArtifact(observation, new ArtifactFilterOptions());

    /// <summary>
    /// Classifies one candidate SNV. In <see cref="ArtifactDetectionMode.EvidenceBased"/> mode it is an artifact
    /// when (a) FS &gt; <see cref="ArtifactFilterOptions.MaxFisherStrand"/> or SOR &gt;
    /// <see cref="ArtifactFilterOptions.MaxStrandOddsRatio"/> (GATK hard filters, stated by GATK for germline
    /// SNPs as generic starting values), or (b) the GATK read-orientation posterior, computed when
    /// <see cref="ArtifactObservation.Orientation"/> has alternate reads and the context has a learned prior,
    /// exceeds the threshold. The substitution class alone never flags a call. In
    /// <see cref="ArtifactDetectionMode.SubstitutionClassScreen"/> mode, C&gt;T / G&gt;A are flagged by class and
    /// G&gt;T / C&gt;A when the R1/R2 ratio exceeds <see cref="DamagedGivThreshold"/>.
    /// </summary>
    /// <param name="observation">The candidate variant with its read evidence.</param>
    /// <param name="options">Decision rule, priors and thresholds.</param>
    /// <returns>The artifact classification for this variant.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentException">The orientation site contradicts the observation or is malformed.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A count is negative or an option is out of range.</exception>
    public static ArtifactCall ClassifyArtifact(ArtifactObservation observation, ArtifactFilterOptions options)
    {
        RequireValid(options);
        ArtifactCall call = EvaluateArtifactEvidence(observation, options);
        return DecideArtifact(
            call, options, options.ArtifactProbabilityThreshold ?? DefaultArtifactProbabilityThreshold);
    }

    /// <summary>
    /// The G&gt;T / C&gt;A calls of <paramref name="variants"/> flagged under the default (evidence-based) options;
    /// see <see cref="DetectOxoGArtifacts(IEnumerable{ArtifactObservation}, ArtifactFilterOptions)"/>.
    /// </summary>
    /// <param name="variants">Candidate variant observations.</param>
    /// <returns>The flagged OxoG-class calls, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    public static IReadOnlyList<ArtifactCall> DetectOxoGArtifacts(IEnumerable<ArtifactObservation> variants)
        => DetectOxoGArtifacts(variants, new ArtifactFilterOptions());

    /// <summary>
    /// Returns the calls of the variants whose substitution is the OxoG class (G&gt;T / C&gt;A) and which are
    /// flagged under <paramref name="options"/>. The probability threshold is learned from the whole set.
    /// </summary>
    /// <param name="variants">Candidate variant observations of one sample.</param>
    /// <param name="options">Decision rule, priors and thresholds.</param>
    /// <returns>The flagged OxoG-class calls, in input order.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static IReadOnlyList<ArtifactCall> DetectOxoGArtifacts(
        IEnumerable<ArtifactObservation> variants, ArtifactFilterOptions options)
        => ClassifyArtifactSet(variants, options)
            .Where(c => c.Call.Type == ArtifactType.OxoG && c.Call.IsArtifact)
            .Select(c => c.Call)
            .ToList();

    /// <summary>
    /// The variants not flagged under the default (evidence-based) options; see
    /// <see cref="FilterArtifacts(IEnumerable{ArtifactObservation}, ArtifactFilterOptions)"/>.
    /// </summary>
    /// <param name="variants">Candidate variant observations.</param>
    /// <returns>The subset of <paramref name="variants"/> not classified as artifacts, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    public static IReadOnlyList<ArtifactObservation> FilterArtifacts(IEnumerable<ArtifactObservation> variants)
        => FilterArtifacts(variants, new ArtifactFilterOptions());

    /// <summary>
    /// Returns the variants of one sample that are not flagged as artifacts
    /// (<see cref="ClassifyArtifact(ArtifactObservation, ArtifactFilterOptions)"/>), in input order. When
    /// <see cref="ArtifactFilterOptions.ArtifactProbabilityThreshold"/> is null, the orientation threshold is
    /// learned from the whole set as GATK <c>FilterMutectCalls</c> does (variants without orientation evidence
    /// count with probability 0). As in GATK, a set consisting only of probable artifacts yields threshold 1.
    /// </summary>
    /// <param name="variants">Candidate variant observations of one sample.</param>
    /// <param name="options">Decision rule, priors and thresholds.</param>
    /// <returns>The subset of <paramref name="variants"/> not classified as artifacts.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static IReadOnlyList<ArtifactObservation> FilterArtifacts(
        IEnumerable<ArtifactObservation> variants, ArtifactFilterOptions options)
        => ClassifyArtifactSet(variants, options)
            .Where(c => !c.Call.IsArtifact)
            .Select(c => c.Observation)
            .ToList();

    /// <summary>
    /// The probability threshold maximising the expected F<sub>β</sub> score of a call set, as GATK
    /// <c>ThresholdCalculator.calculateThresholdBasedOnOptimalFScore</c> (the <c>FilterMutectCalls</c> default,
    /// β = 1): with the artifact probabilities sorted ascending, calls up to index n are kept, each counting
    /// 1 − p as a true and p as a false positive.
    /// </summary>
    /// <param name="artifactProbabilities">One artifact probability per call.</param>
    /// <param name="beta">Weight of recall relative to precision (≥ 0).</param>
    /// <returns>0 (filter all), 1 (filter none) or the largest probability to keep.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="artifactProbabilities"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A probability is outside [0, 1] or β is negative.</exception>
    public static double CalculateOptimalFScoreThreshold(IEnumerable<double> artifactProbabilities, double beta = 1.0)
    {
        ArgumentNullException.ThrowIfNull(artifactProbabilities);
        ArgumentOutOfRangeException.ThrowIfNegative(beta);

        double[] p = artifactProbabilities.ToArray();
        if (p.Any(v => !(v >= 0.0 && v <= 1.0)))
        {
            throw new ArgumentOutOfRangeException(nameof(artifactProbabilities), "Probabilities must lie in [0, 1].");
        }

        Array.Sort(p);
        double falseNegatives = 0.0;
        foreach (double v in p)
        {
            falseNegatives += 1 - v;
        }

        double truePositives = 0.0, falsePositives = 0.0, best = 0.0;
        int bestIndex = -1;
        for (int n = 0; n < p.Length; n++)
        {
            truePositives += 1 - p[n];
            falsePositives += p[n];
            falseNegatives -= 1 - p[n];
            double f = (1 + beta * beta) * truePositives
                / ((1 + beta * beta) * truePositives + beta * beta * falseNegatives + falsePositives);
            if (f >= best)
            {
                bestIndex = n;
                best = f;
            }
        }

        if (bestIndex == -1)
        {
            return 0.0;
        }

        return bestIndex == p.Length - 1 ? 1.0 : p[bestIndex];
    }

    private static List<(ArtifactObservation Observation, ArtifactCall Call)> ClassifyArtifactSet(
        IEnumerable<ArtifactObservation> variants, ArtifactFilterOptions options)
    {
        ArgumentNullException.ThrowIfNull(variants);
        RequireValid(options);

        var set = variants.Select(v => (Observation: v, Call: EvaluateArtifactEvidence(v, options))).ToList();
        double threshold = options.ArtifactProbabilityThreshold
            ?? CalculateOptimalFScoreThreshold(set.Select(c => c.Call.ReadOrientationProbability ?? 0.0));

        for (int i = 0; i < set.Count; i++)
        {
            set[i] = (set[i].Observation, DecideArtifact(set[i].Call, options, threshold));
        }

        return set;
    }

    private static void RequireValid(ArtifactFilterOptions options)
    {
        ArgumentNullException.ThrowIfNull(options);
        if (!Enum.IsDefined(options.Mode)
            || options.ArtifactProbabilityThreshold is { } t && !(t >= 0.0 && t <= 1.0)
            || !(options.MaxFisherStrand >= 0.0)
            || !(options.MaxStrandOddsRatio >= 0.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options));
        }
    }

    // All per-variant measurements; IsArtifact and the filter flags are set by DecideArtifact.
    private static ArtifactCall EvaluateArtifactEvidence(ArtifactObservation observation, ArtifactFilterOptions options)
    {
        char reference = char.ToUpperInvariant(observation.ReferenceAllele);
        char alternate = char.ToUpperInvariant(observation.AlternateAllele);

        double giv = CalculateGivScore(observation.AltReadsR1, observation.AltReadsR2);
        double fs = CalculateStrandBias(
            observation.RefForward, observation.RefReverse, observation.AltForward, observation.AltReverse);
        double sor = CalculateStrandOddsRatio(
            observation.RefForward, observation.RefReverse, observation.AltForward, observation.AltReverse);

        double? probability = null;
        if (observation.Orientation is { } site)
        {
            if (site.ReferenceContext is not { Length: 3 }
                || char.ToUpperInvariant(site.ReferenceContext[1]) != reference
                || char.ToUpperInvariant(site.AlternateAllele) != alternate)
            {
                throw new ArgumentException(
                    "The orientation site's context and alternate allele must match the observation.", nameof(observation));
            }

            if (options.ReadOrientationPriors is { } priors
                && site.AltF1R2 + site.AltF2R1 > 0
                && priors.TryGetValue(site.ReferenceContext.ToUpperInvariant(), out ReadOrientationPrior? prior))
            {
                probability = CalculateReadOrientationArtifactProbability(prior, site);
            }
        }

        return new ArtifactCall(ClassifySubstitution(reference, alternate), giv, fs, IsArtifact: false)
        {
            StrandOddsRatio = sor,
            ReadOrientationProbability = probability
        };
    }

    private static ArtifactCall DecideArtifact(ArtifactCall call, ArtifactFilterOptions options, double threshold)
    {
        if (options.Mode == ArtifactDetectionMode.SubstitutionClassScreen)
        {
            bool flagged = call.Type switch
            {
                ArtifactType.FfpeDeamination => true,
                ArtifactType.OxoG => call.GivScore > DamagedGivThreshold,
                _ => false
            };
            return call with { IsArtifact = flagged };
        }

        bool strand = call.StrandBiasPhred > options.MaxFisherStrand
            || call.StrandOddsRatio > options.MaxStrandOddsRatio;
        // GATK Mutect2FilteringEngine: the error probability must exceed the clamped threshold.
        bool orientation = call.ReadOrientationProbability
            > Math.Clamp(threshold, ArtifactThresholdEpsilon, 1 - ArtifactThresholdEpsilon);

        return call with
        {
            IsArtifact = strand || orientation,
            FailsStrandBiasFilter = strand,
            FailsReadOrientationFilter = orientation
        };
    }

    /// <summary>
    /// Maps a single-base substitution to its artifact class. C&gt;T / G&gt;A = FFPE deamination;
    /// G&gt;T / C&gt;A = OxoG oxidation; everything else = none (Do &amp; Dobrovic 2015; Chen et al. 2017).
    /// </summary>
    private static ArtifactType ClassifySubstitution(char reference, char alternate)
    {
        return (reference, alternate) switch
        {
            ('C', 'T') => ArtifactType.FfpeDeamination,
            ('G', 'A') => ArtifactType.FfpeDeamination,
            ('G', 'T') => ArtifactType.OxoG,
            ('C', 'A') => ArtifactType.OxoG,
            _ => ArtifactType.None
        };
    }

    private static void RequireNonNegative(int value, string paramName)
    {
        if (value < 0)
        {
            throw new ArgumentOutOfRangeException(paramName, value, "Read count cannot be negative.");
        }
    }

    // ── Damage-estimator GIV (Chen et al. 2017, Ettwiller/Damage-estimator estimate_damage.pl) ──────────────

    /// <summary>Filters of Damage-estimator's <c>estimate_damage.pl</c>, with its defaults.</summary>
    /// <param name="QualityCutoff">A base counts only if its Phred+33 quality is strictly above this (<c>--qualityscore</c>).</param>
    /// <param name="MinCoverage">Smallest mpileup depth of a used position (<c>--min_coverage_limit</c>).</param>
    /// <param name="MaxCoverage">Largest mpileup depth of a used position (<c>--max_coverage_limit</c>).</param>
    /// <param name="ExcludeSoftMaskedReference">Skip lower-case (soft-masked) reference positions (<c>--soft_masked 1</c>).</param>
    public sealed record DamageEstimationOptions(
        int QualityCutoff = 30,
        int MinCoverage = 1,
        int MaxCoverage = 100,
        bool ExcludeSoftMaskedReference = true);

    /// <summary>One output row of the damage estimation.</summary>
    /// <param name="ReferenceBase">Reference base.</param>
    /// <param name="ReadBase">Base shown by the read (equal to the reference for matches; '+' / '-' for indels).</param>
    /// <param name="Count">Observations: this type in read 1 plus its reverse complement in read 2.</param>
    /// <param name="Frequency"><paramref name="Count"/> over the matching reference-base totals.</param>
    /// <param name="GivScore">Frequency divided by the frequency of the reverse-complement type (GIV).</param>
    public readonly record struct GivEstimate(
        char ReferenceBase, char ReadBase, long Count, double Frequency, double GivScore)
    {
        /// <summary>Damage-estimator type name, e.g. <c>G_T</c>.</summary>
        public string VariantType => $"{ReferenceBase}_{ReadBase}";
    }

    /// <summary>
    /// Library-wide GIV scores from the two samtools mpileups of the read-1 and read-2 alignments (made with
    /// <c>samtools mpileup -O -s</c>), following the authors' <c>estimate_damage.pl</c>. Only forward-strand
    /// observations (upper-case bases and '.') are counted, so substitutions are in sequencing orientation. For a
    /// type X with reverse complement X': frequency(X) = (R1[X] + R2[X']) / (R1[ref(X)] + R2[ref(X')]) and
    /// GIV(X) = frequency(X) / frequency(X'). A type is reported when it is seen in both read files and its reverse
    /// complement is reported too; as in the script, the read-2 reference total enters only when read 2 shows X'.
    /// </summary>
    /// <param name="read1Mpileup">mpileup lines of the first-in-pair reads (chrom, pos, ref, depth, bases, quals, mapq, read positions).</param>
    /// <param name="read2Mpileup">mpileup lines of the second-in-pair reads.</param>
    /// <param name="options">Filters; <see langword="null"/> selects the script defaults.</param>
    /// <returns>The rows ordered by <see cref="GivEstimate.VariantType"/> (ordinal).</returns>
    /// <exception cref="ArgumentNullException">An input is null.</exception>
    public static IReadOnlyList<GivEstimate> EstimateDamage(
        IEnumerable<string> read1Mpileup,
        IEnumerable<string> read2Mpileup,
        DamageEstimationOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(read1Mpileup);
        ArgumentNullException.ThrowIfNull(read2Mpileup);
        options ??= new DamageEstimationOptions();

        var (types1, nucleotides1) = CountPileupBases(read1Mpileup, options);
        var (types2, nucleotides2) = CountPileupBases(read2Mpileup, options);

        var frequencies = new Dictionary<(char Ref, char Read), (long Count, double Frequency)>();
        foreach (var (type, count1) in types1)
        {
            if (!types2.ContainsKey(type))
            {
                continue;
            }

            // The script's %RC table: A/C/G/T complemented, the indel symbols '+' and '-' their own complement.
            var reverse = (Ref: SequenceExtensions.ComplementAcgt(type.Ref), Read: SequenceExtensions.ComplementAcgt(type.Read));
            bool reverseSeen = types2.TryGetValue(reverse, out long reverseCount);
            long count = count1 + reverseCount;
            long total = nucleotides1[type.Ref] + (reverseSeen ? nucleotides2[reverse.Ref] : 0);
            frequencies[type] = (count, (double)count / total);
        }

        var result = new List<GivEstimate>();
        foreach (var (type, value) in frequencies)
        {
            var reverse = (SequenceExtensions.ComplementAcgt(type.Ref), SequenceExtensions.ComplementAcgt(type.Read));
            if (frequencies.TryGetValue(reverse, out var reverseValue))
            {
                result.Add(new GivEstimate(
                    type.Ref, type.Read, value.Count, value.Frequency, value.Frequency / reverseValue.Frequency));
            }
        }

        result.Sort((x, y) => string.CompareOrdinal(x.VariantType, y.VariantType));
        return result;
    }

    // estimate_damage.pl get_relative_count: (reference, read symbol) counts and per-reference-base totals.
    private static (Dictionary<(char Ref, char Read), long> Types, Dictionary<char, long> Nucleotides) CountPileupBases(
        IEnumerable<string> mpileup, DamageEstimationOptions options)
    {
        var types = new Dictionary<(char Ref, char Read), long>();
        var nucleotides = new Dictionary<char, long>();

        foreach (string line in mpileup)
        {
            string[] fields = line.TrimEnd('\r', '\n').Split('\t');
            if (fields.Length < 6 || fields[2].Length != 1
                || !int.TryParse(fields[3], NumberStyles.Integer, CultureInfo.InvariantCulture, out int depth))
            {
                continue;
            }

            char reference = options.ExcludeSoftMaskedReference ? fields[2][0] : char.ToUpperInvariant(fields[2][0]);
            string bases = CleanPileupBases(fields[4]);
            string qualities = fields[5];
            if (depth != bases.Length || depth < options.MinCoverage || depth > options.MaxCoverage
                || reference is not ('A' or 'C' or 'G' or 'T'))
            {
                continue;
            }

            string[] readPositions = fields.Length > 7 ? fields[7].Split(',') : [];
            for (int i = 0; i < bases.Length && i < qualities.Length; i++)
            {
                if (qualities[i] - 33 <= options.QualityCutoff)
                {
                    continue;
                }

                char symbol = bases[i];
                char read;
                if (symbol is 'A' or 'C' or 'G' or 'T')
                {
                    read = symbol;
                }
                else if (symbol == '.')
                {
                    read = reference;
                }
                else if (symbol is '+' or '-'
                         && i < readPositions.Length
                         && int.TryParse(readPositions[i], NumberStyles.Integer, CultureInfo.InvariantCulture, out int rp)
                         && rp > 5)
                {
                    read = symbol; // indels in the first 5 bases of a read are alignment artefacts
                }
                else
                {
                    continue;
                }

                types[(reference, read)] = types.GetValueOrDefault((reference, read)) + 1;
                nucleotides[reference] = nucleotides.GetValueOrDefault(reference) + 1;
            }
        }

        return (types, nucleotides);
    }

    // estimate_damage.pl clean_bases: drop read-start ("^" + MAPQ) and read-end ("$") marks and replace each
    // "<base>+<n><seq>" / "<base>-<n><seq>" indel by a single '+' / '-'.
    private static string CleanPileupBases(string bases)
    {
        string pattern = Regex.Replace(bases, @"\^.", string.Empty).Replace("$", string.Empty);
        foreach (char sign in "+-")
        {
            var size = new Regex($@"\{sign}([0-9]+)");
            for (Match match = size.Match(pattern); match.Success; match = size.Match(pattern))
            {
                if (!int.TryParse(match.Groups[1].Value, NumberStyles.None, CultureInfo.InvariantCulture, out int length))
                {
                    break;
                }

                var indel = new Regex($@".\{sign}[0-9]+.{{{length}}}");
                if (!indel.IsMatch(pattern))
                {
                    break; // truncated indel: the depth check rejects the position
                }

                pattern = indel.Replace(pattern, sign.ToString(), 1);
            }
        }

        return pattern;
    }

    // ── Read-orientation artifact model (GATK LearnReadOrientationModel / ReadOrientationFilter) ────────────

    /// <summary>
    /// The latent states of GATK's read-orientation model: an artifact of one orientation producing one alternate
    /// base, or one of the four non-artifact genotypes.
    /// </summary>
    public enum ReadOrientationState
    {
        /// <summary>F1R2 artifact to A.</summary>
        F1R2A,

        /// <summary>F1R2 artifact to C.</summary>
        F1R2C,

        /// <summary>F1R2 artifact to G.</summary>
        F1R2G,

        /// <summary>F1R2 artifact to T.</summary>
        F1R2T,

        /// <summary>F2R1 artifact to A.</summary>
        F2R1A,

        /// <summary>F2R1 artifact to C.</summary>
        F2R1C,

        /// <summary>F2R1 artifact to G.</summary>
        F2R1G,

        /// <summary>F2R1 artifact to T.</summary>
        F2R1T,

        /// <summary>Homozygous reference.</summary>
        HomRef,

        /// <summary>Germline heterozygote.</summary>
        GermlineHet,

        /// <summary>Somatic heterozygote.</summary>
        SomaticHet,

        /// <summary>Homozygous variant.</summary>
        HomVar
    }

    /// <summary>
    /// Read-orientation evidence at one reference position: the 3-base reference context (the site is the middle
    /// base), the alternate base and the base counts per pair orientation.
    /// </summary>
    /// <param name="ReferenceContext">Three reference bases, forward strand.</param>
    /// <param name="AlternateAllele">The alternate base (most frequent non-reference base); ignored when both alternate counts are 0.</param>
    /// <param name="RefF1R2">Reference-supporting F1R2 reads.</param>
    /// <param name="RefF2R1">Reference-supporting F2R1 reads.</param>
    /// <param name="AltF1R2">Alternate-supporting F1R2 reads.</param>
    /// <param name="AltF2R1">Alternate-supporting F2R1 reads.</param>
    /// <param name="OtherCount">Reads with a third base (part of the depth of reference and single-alternate-read sites).</param>
    public readonly record struct ReadOrientationSite(
        string ReferenceContext,
        char AlternateAllele,
        int RefF1R2,
        int RefF2R1,
        int AltF1R2,
        int AltF2R1,
        int OtherCount = 0);

    /// <summary>Prior probabilities of the <see cref="ReadOrientationState"/>s in one reference context.</summary>
    /// <param name="ReferenceContext">Three-base context.</param>
    /// <param name="Probabilities">Prior per state, indexed by <see cref="ReadOrientationState"/>.</param>
    /// <param name="NumExamples">Sites used to fit the context (0: the flat default prior).</param>
    /// <param name="NumAltExamples">Of which sites with alternate reads.</param>
    public sealed record ReadOrientationPrior(
        string ReferenceContext,
        IReadOnlyList<double> Probabilities,
        int NumExamples,
        int NumAltExamples);

    private const int ReadOrientationStateCount = 12;
    private const string DnaBases = "ACGT";

    /// <summary>
    /// Learns, per 3-base context, the prior probabilities of the read-orientation artifact states by expectation
    /// maximisation, as GATK <c>LearnReadOrientationModel</c> does from <c>CollectF1R2Counts</c> output. Each state
    /// z gives the alternate count a beta-binomial over the depth and the F1R2 alternate count a beta-binomial over
    /// the alternate count (fixed GATK pseudocounts). A context and its reverse complement are pooled (bases
    /// complemented, orientations exchanged). A context pair without a site, or without a site carrying two or more
    /// alternate reads, keeps the flat prior.
    /// </summary>
    /// <param name="sites">Sites of one sample; contexts containing bases other than A/C/G/T are skipped.</param>
    /// <param name="convergenceThreshold">EM stops when the Euclidean change of the prior is at most this (GATK 1e-4).</param>
    /// <param name="maxIterations">Maximum EM iterations (GATK 20).</param>
    /// <param name="maxDepth">Depths of reference and single-alternate-read sites are capped here (GATK 200).</param>
    /// <returns>A prior for each of the 64 contexts.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sites"/> is null.</exception>
    /// <exception cref="ArgumentException">A site is malformed.</exception>
    public static IReadOnlyDictionary<string, ReadOrientationPrior> LearnReadOrientationModel(
        IEnumerable<ReadOrientationSite> sites,
        double convergenceThreshold = 1e-4,
        int maxIterations = 20,
        int maxDepth = 200)
    {
        ArgumentNullException.ThrowIfNull(sites);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxIterations, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxDepth, 1);

        var data = new SortedDictionary<string, ReadOrientationData>(StringComparer.Ordinal);
        foreach (ReadOrientationSite site in sites)
        {
            if (!TryNormalizeReadOrientationSite(site, out ReadOrientationSite s))
            {
                continue;
            }

            int altCount = s.AltF1R2 + s.AltF2R1;
            int depth = s.RefF1R2 + s.RefF2R1 + altCount + s.OtherCount;
            if (depth == 0)
            {
                continue;
            }

            string context = s.ReferenceContext;
            string reverse = SequenceExtensions.ReverseComplementAcgt(context);
            if (string.CompareOrdinal(reverse, context) < 0)
            {
                s = s with
                {
                    AlternateAllele = SequenceExtensions.ComplementAcgt(s.AlternateAllele),
                    RefF1R2 = s.RefF2R1,
                    RefF2R1 = s.RefF1R2,
                    AltF1R2 = s.AltF2R1,
                    AltF2R1 = s.AltF1R2
                };
                context = reverse;
            }

            if (!data.TryGetValue(context, out ReadOrientationData? d))
            {
                data[context] = d = new ReadOrientationData();
            }

            if (altCount == 0)
            {
                AddCount(d.ReferenceDepths, Math.Min(depth, maxDepth));
            }
            else if (altCount == 1)
            {
                AddCount(d.SingleAlt, (s.AlternateAllele, s.AltF1R2, Math.Min(depth, maxDepth)));
            }
            else
            {
                AddCount(d.MultiAlt, (s.AlternateAllele, altCount, s.AltF1R2, s.RefF1R2 + s.RefF2R1 + altCount));
            }
        }

        var priors = new Dictionary<string, ReadOrientationPrior>(64, StringComparer.Ordinal);
        foreach (char x in DnaBases)
        {
            foreach (char y in DnaBases)
            {
                foreach (char z in DnaBases)
                {
                    string context = new([x, y, z]);
                    priors[context] = new ReadOrientationPrior(context, FlatReadOrientationPrior(y), 0, 0);
                }
            }
        }

        foreach (var (context, d) in data)
        {
            if (d.ReferenceDepths.Count == 0 || d.MultiAlt.Count == 0)
            {
                continue;
            }

            double[] prior = FitReadOrientationPrior(context[1], d, convergenceThreshold, maxIterations);
            int altExamples = d.MultiAlt.Values.Sum() + d.SingleAlt.Values.Sum();
            int examples = altExamples + d.ReferenceDepths.Values.Sum();
            priors[context] = new ReadOrientationPrior(context, prior, examples, altExamples);

            var reversed = new double[ReadOrientationStateCount];
            for (int k = 0; k < ReadOrientationStateCount; k++)
            {
                reversed[k] = prior[(int)ReverseComplementState((ReadOrientationState)k)];
            }

            string reverse = SequenceExtensions.ReverseComplementAcgt(context);
            priors[reverse] = new ReadOrientationPrior(reverse, reversed, examples, altExamples);
        }

        return priors;
    }

    /// <summary>
    /// Posterior probability that the alternate allele at a site is a read-orientation artifact (FFPE deamination,
    /// OxoG, …), as GATK <c>ReadOrientationFilter</c>: the larger of the F1R2 and F2R1 artifact-state posteriors
    /// for the alternate base, conditional on the site not being homozygous reference.
    /// </summary>
    /// <param name="prior">The learned prior of the site's reference context.</param>
    /// <param name="site">The candidate variant's read-orientation counts.</param>
    /// <returns>A probability in [0, 1]; 0 for a context containing bases other than A/C/G/T.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="prior"/> is null.</exception>
    /// <exception cref="ArgumentException">The site is malformed, has no alternate allele, or its context differs from the prior's.</exception>
    public static double CalculateReadOrientationArtifactProbability(ReadOrientationPrior prior, ReadOrientationSite site)
    {
        ArgumentNullException.ThrowIfNull(prior);
        if (!TryNormalizeReadOrientationSite(site, out ReadOrientationSite s))
        {
            return 0.0;
        }

        if (!string.Equals(s.ReferenceContext, prior.ReferenceContext, StringComparison.Ordinal))
        {
            throw new ArgumentException("The prior belongs to another reference context.", nameof(prior));
        }

        int alt = DnaBases.IndexOf(s.AlternateAllele, StringComparison.Ordinal);
        if (alt < 0 || s.AlternateAllele == s.ReferenceContext[1])
        {
            throw new ArgumentException("The alternate allele must be an A/C/G/T base other than the reference.", nameof(site));
        }

        int altCount = s.AltF1R2 + s.AltF2R1;
        double[] posterior = ReadOrientationResponsibilities(
            s.ReferenceContext[1], s.AlternateAllele, altCount, s.AltF1R2, s.RefF1R2 + s.RefF2R1 + altCount,
            prior.Probabilities, givenNotHomRef: true);

        return Math.Max(posterior[(int)ReadOrientationState.F1R2A + alt], posterior[(int)ReadOrientationState.F2R1A + alt]);
    }

    private sealed class ReadOrientationData
    {
        public Dictionary<int, int> ReferenceDepths { get; } = new();

        public Dictionary<(char Alt, int AltF1R2, int Depth), int> SingleAlt { get; } = new();

        public Dictionary<(char Alt, int AltCount, int AltF1R2, int Depth), int> MultiAlt { get; } = new();
    }

    private static void AddCount<TKey>(Dictionary<TKey, int> histogram, TKey key)
        where TKey : notnull
        => histogram[key] = histogram.GetValueOrDefault(key) + 1;

    private static bool TryNormalizeReadOrientationSite(ReadOrientationSite site, out ReadOrientationSite normalized)
    {
        if (site.ReferenceContext is not { Length: 3 })
        {
            throw new ArgumentException("The reference context must have three bases.", nameof(site));
        }

        if (site.RefF1R2 < 0 || site.RefF2R1 < 0 || site.AltF1R2 < 0 || site.AltF2R1 < 0 || site.OtherCount < 0)
        {
            throw new ArgumentException("Read counts cannot be negative.", nameof(site));
        }

        normalized = site with
        {
            ReferenceContext = site.ReferenceContext.ToUpperInvariant(),
            AlternateAllele = char.ToUpperInvariant(site.AlternateAllele)
        };

        if (normalized.ReferenceContext.Any(b => !DnaBases.Contains(b, StringComparison.Ordinal)))
        {
            return false;
        }

        if (site.AltF1R2 + site.AltF2R1 > 0
            && (!DnaBases.Contains(normalized.AlternateAllele, StringComparison.Ordinal)
                || normalized.AlternateAllele == normalized.ReferenceContext[1]))
        {
            throw new ArgumentException("The alternate allele must be an A/C/G/T base other than the reference.", nameof(site));
        }

        return true;
    }

    // GATK ArtifactState.getRevCompState: orientation exchanged and alternate base complemented (A↔T, C↔G).
    private static ReadOrientationState ReverseComplementState(ReadOrientationState state)
    {
        int k = (int)state;
        if (k >= (int)ReadOrientationState.HomRef)
        {
            return state;
        }

        int otherOrientation = k < 4 ? 4 : 0;
        return (ReadOrientationState)(otherOrientation + (3 - k % 4));
    }

    // Uniform over the 10 states other than the two "artifact to the reference base" states.
    private static double[] FlatReadOrientationPrior(char referenceBase)
    {
        var prior = new double[ReadOrientationStateCount];
        Array.Fill(prior, 1.0 / (ReadOrientationStateCount - 2));
        int r = DnaBases.IndexOf(referenceBase, StringComparison.Ordinal);
        prior[(int)ReadOrientationState.F1R2A + r] = 0.0;
        prior[(int)ReadOrientationState.F2R1A + r] = 0.0;
        return prior;
    }

    // Beta-binomial pseudocounts (alpha, beta) of GATK LearnReadOrientationModelEngine: allele fraction, then
    // F1R2 fraction of the alternate reads.
    private static (double AfAlpha, double AfBeta, double OrientationAlpha, double OrientationBeta) ReadOrientationShape(
        ReadOrientationState state) => state switch
    {
        <= ReadOrientationState.F1R2T => (1.0, 9.0, 100.0, 1.0),
        <= ReadOrientationState.F2R1T => (1.0, 9.0, 1.0, 100.0),
        ReadOrientationState.HomRef => (3.0, 10000.0, 10.0, 10.0),
        ReadOrientationState.GermlineHet => (5.0, 5.0, 10.0, 10.0),
        ReadOrientationState.SomaticHet => (2.0, 5.0, 10.0, 10.0),
        _ => (10000.0, 3.0, 10.0, 10.0)
    };

    // E step for one data point: posterior over the states (GATK computeResponsibilities).
    private static double[] ReadOrientationResponsibilities(
        char referenceBase, char altBase, int altCount, int altF1R2, int depth,
        IReadOnlyList<double> prior, bool givenNotHomRef)
    {
        var log = new double[ReadOrientationStateCount];
        double max = double.NegativeInfinity;
        for (int k = 0; k < ReadOrientationStateCount; k++)
        {
            var state = (ReadOrientationState)k;
            bool isArtifact = state < ReadOrientationState.HomRef;
            bool excluded = (isArtifact && (DnaBases[k % 4] == referenceBase || DnaBases[k % 4] != altBase))
                || (givenNotHomRef && state == ReadOrientationState.HomRef);
            if (excluded)
            {
                log[k] = double.NegativeInfinity;
                continue;
            }

            var shape = ReadOrientationShape(state);
            log[k] = Math.Log(prior[k])
                     + StatisticsHelper.BetaBinomialLogPmf(altCount, depth, shape.AfAlpha, shape.AfBeta)
                     + StatisticsHelper.BetaBinomialLogPmf(altF1R2, altCount, shape.OrientationAlpha, shape.OrientationBeta);
            max = Math.Max(max, log[k]);
        }

        double sum = 0.0;
        for (int k = 0; k < ReadOrientationStateCount; k++)
        {
            log[k] = Math.Exp(log[k] - max);
            sum += log[k];
        }

        for (int k = 0; k < ReadOrientationStateCount; k++)
        {
            log[k] /= sum;
        }

        return log;
    }

    private static double[] FitReadOrientationPrior(
        char referenceBase, ReadOrientationData data, double convergenceThreshold, int maxIterations)
    {
        double[] pseudocounts = FlatReadOrientationPrior(referenceBase);
        double[] prior = pseudocounts.ToArray();
        double distance;
        int iterations = 0;
        do
        {
            var counts = pseudocounts.ToArray();

            void Accumulate(char altBase, int altCount, int altF1R2, int depth, int sites)
            {
                double[] r = ReadOrientationResponsibilities(
                    referenceBase, altBase, altCount, altF1R2, depth, prior, givenNotHomRef: false);
                for (int k = 0; k < ReadOrientationStateCount; k++)
                {
                    counts[k] += sites * r[k];
                }
            }

            foreach (var (depth, n) in data.ReferenceDepths)
            {
                Accumulate(referenceBase, 0, 0, depth, n);
            }

            foreach (var (key, n) in data.SingleAlt)
            {
                Accumulate(key.Alt, 1, key.AltF1R2, key.Depth, n);
            }

            foreach (var (key, n) in data.MultiAlt)
            {
                Accumulate(key.Alt, key.AltCount, key.AltF1R2, key.Depth, n);
            }

            double total = counts.Sum();
            distance = 0.0;
            for (int k = 0; k < ReadOrientationStateCount; k++)
            {
                double updated = counts[k] / total;
                distance += (updated - prior[k]) * (updated - prior[k]);
                prior[k] = updated;
            }

            distance = Math.Sqrt(distance);
            iterations++;
        }
        while (distance > convergenceThreshold && iterations < maxIterations);

        return prior;
    }

    #endregion


    #region Cancer Variant Annotation (AMP/ASCO/CAP 2017 tiers)

    /// <summary>
    /// Minor-allele-frequency (MAF) cutoff at or above which a variant is treated as a common
    /// polymorphism and classified Tier IV (benign / likely benign). Source: Li MM et al. (2017),
    /// J Mol Diagn 19(1):4–23 — "the work group recommends using 1% (0.01) as a primary cutoff" for
    /// eliminating polymorphic or benign variants (Population Databases section), and Table 7 (Tier IV)
    /// (inclusive "≥") lists "MAF ≥ 1% in the general population" as the population-database criterion. Value = 0.01.
    /// </summary>
    public const double BenignPopulationMafThreshold = 0.01;

    /// <summary>
    /// Strength of clinical/experimental evidence supporting a variant as a biomarker, per the
    /// four evidence levels of Li MM et al. (2017), Table 3 / Figure 2. Levels A and B map to Tier I
    /// (strong clinical significance); Levels C and D map to Tier II (potential clinical significance).
    /// </summary>
    public enum ClinicalEvidenceLevel
    {
        /// <summary>No biomarker evidence level assigned (the variant is not a known biomarker).</summary>
        None,

        /// <summary>
        /// Level A: biomarkers that predict response/resistance to FDA-approved therapies for a specific
        /// tumor type, or are included in professional guidelines (therapeutic/diagnostic/prognostic).
        /// Maps to Tier I. Source: Li et al. (2017), Table 3.
        /// </summary>
        A,

        /// <summary>
        /// Level B: biomarkers based on well-powered studies with expert consensus. Maps to Tier I.
        /// Source: Li et al. (2017), Table 3.
        /// </summary>
        B,

        /// <summary>
        /// Level C: FDA-approved/guideline therapies for a different tumor type (off-label), clinical-trial
        /// inclusion criteria, or diagnostic/prognostic significance from multiple small studies. Maps to
        /// Tier II. Source: Li et al. (2017), Table 3.
        /// </summary>
        C,

        /// <summary>
        /// Level D: plausible therapeutic significance from preclinical studies, or diagnostic/prognostic
        /// support from small studies / case reports without consensus. Maps to Tier II.
        /// Source: Li et al. (2017), Table 3.
        /// </summary>
        D
    }

    /// <summary>
    /// AMP/ASCO/CAP 2017 four-tier clinical-significance classification of a somatic sequence variant.
    /// Source: Li MM et al. (2017), J Mol Diagn 19(1):4–23, Figure 2.
    /// </summary>
    public enum VariantTier
    {
        /// <summary>Tier I: variants of strong clinical significance (Level A or B evidence).</summary>
        TierI_StrongClinicalSignificance,

        /// <summary>Tier II: variants of potential clinical significance (Level C or D evidence).</summary>
        TierII_PotentialClinicalSignificance,

        /// <summary>
        /// Tier III: variants of unknown clinical significance — not observed at a significant allele
        /// frequency and with no convincing published evidence of cancer association, including variants in
        /// cancer genes never reported in any cancer (Figure 2, Table 6).
        /// </summary>
        TierIII_UnknownClinicalSignificance,

        /// <summary>
        /// Tier IV: benign or likely benign variants — observed at a significant allele frequency
        /// (MAF ≥ 1%) in population databases, or with reported evidence supportive of benign / likely
        /// benign and no published evidence of cancer association (Figure 2, Table 7).
        /// </summary>
        TierIV_BenignOrLikelyBenign
    }

    /// <summary>
    /// Caller-supplied evidence for one somatic variant, reduced to the features the AMP/ASCO/CAP 2017
    /// tiering rule consumes (Li et al. 2017, Figure 2 / Tables 4–7). The guideline classifies variants
    /// from external knowledge (professional guidelines, population databases, somatic databases,
    /// literature); this library does not reproduce those curated resources — the relevant facts are
    /// supplied by the caller, who has performed the database lookups.
    /// </summary>
    /// <param name="Gene">Gene symbol the variant falls in.</param>
    /// <param name="ProteinChange">HGVS protein change (e.g. p.V600E); informational.</param>
    /// <param name="EvidenceLevel">Strongest assigned clinical evidence level (A–D, or None).</param>
    /// <param name="PopulationMaf">
    /// Minor allele frequency in a population database (e.g. gnomAD/ExAC/1000 Genomes), in [0, 1].
    /// A value ≥ <see cref="BenignPopulationMafThreshold"/> indicates a common polymorphism. Table 7 also
    /// counts "high MAF in some ethnic populations": pass the highest relevant (sub)population MAF. Use 0
    /// when the variant is absent from the population databases.
    /// </param>
    /// <param name="HasCancerAssociation">
    /// True when there is published evidence associating the variant with cancer. It does not change the
    /// tier by itself (a rare variant without an evidence level is Tier III with or without it); it
    /// prevents <see cref="CancerVariantAnnotationInput.HasBenignEvidence"/> from yielding Tier IV.
    /// </param>
    public readonly record struct CancerVariantAnnotationInput(
        string Gene,
        string ProteinChange,
        ClinicalEvidenceLevel EvidenceLevel,
        double PopulationMaf,
        bool HasCancerAssociation)
    {
        /// <summary>
        /// True when there is reported evidence supportive of benign / likely benign for the variant:
        /// publications (Li et al. 2017, Table 7 "Publications") or a germline-database entry downgraded to
        /// benign / likely benign (Table 7 "Germline database"). Default false (no such evidence).
        /// </summary>
        public bool HasBenignEvidence { get; init; }
    }

    /// <summary>The tier classification of one variant, with the input evidence that produced it.</summary>
    /// <param name="Variant">The variant evidence that was classified.</param>
    /// <param name="Tier">Assigned AMP/ASCO/CAP 2017 tier.</param>
    public readonly record struct CancerVariantAnnotation(
        CancerVariantAnnotationInput Variant,
        VariantTier Tier);

    /// <summary>
    /// Classifies a single somatic variant into the AMP/ASCO/CAP 2017 four-tier system from caller-supplied
    /// evidence, applying the decision criteria of Li MM et al. (2017), Figure 2 and Tables 6–7 in priority order:
    /// <list type="number">
    /// <item><description>Level A or B evidence ⇒ <see cref="VariantTier.TierI_StrongClinicalSignificance"/>.</description></item>
    /// <item><description>Level C or D evidence ⇒ <see cref="VariantTier.TierII_PotentialClinicalSignificance"/>.</description></item>
    /// <item><description>Otherwise, MAF ≥ 1% (common polymorphism, Table 7), or reported benign / likely benign
    /// evidence with no published cancer association ⇒
    /// <see cref="VariantTier.TierIV_BenignOrLikelyBenign"/>.</description></item>
    /// <item><description>Otherwise (not common, no clinical evidence) ⇒
    /// <see cref="VariantTier.TierIII_UnknownClinicalSignificance"/> (Figure 2, Table 6). Absence of any
    /// published cancer association alone does not make a variant benign: Tier III explicitly includes
    /// variants in cancer genes that have not been reported in any cancers.</description></item>
    /// </list>
    /// Clinical evidence (Tier I/II) is evaluated before the benign-frequency rule because Figure 2 assigns
    /// Tiers I and II by evidence level; Tables 4 and 5 describe the population frequency of such variants
    /// as "absent or extremely low MAF" but it is not their assignment criterion.
    /// </summary>
    /// <param name="variant">Caller-supplied evidence for the variant.</param>
    /// <returns>The variant's tier classification.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// PopulationMaf is NaN or outside [0, 1], or EvidenceLevel is not a defined value.
    /// </exception>
    public static VariantTier ClassifyVariantTier(CancerVariantAnnotationInput variant)
    {
        if (double.IsNaN(variant.PopulationMaf) || variant.PopulationMaf < 0.0 || variant.PopulationMaf > 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.PopulationMaf, "Population MAF must be in the range [0, 1].");
        }

        if (!Enum.IsDefined(variant.EvidenceLevel))
        {
            throw new ArgumentOutOfRangeException(
                nameof(variant), variant.EvidenceLevel, "Evidence level must be None or A-D.");
        }

        // Tier I — strong clinical significance: Level A or B evidence (Li et al. 2017, Figure 2).
        if (variant.EvidenceLevel is ClinicalEvidenceLevel.A or ClinicalEvidenceLevel.B)
        {
            return VariantTier.TierI_StrongClinicalSignificance;
        }

        // Tier II — potential clinical significance: Level C or D evidence (Li et al. 2017, Figure 2).
        if (variant.EvidenceLevel is ClinicalEvidenceLevel.C or ClinicalEvidenceLevel.D)
        {
            return VariantTier.TierII_PotentialClinicalSignificance;
        }

        // No clinical evidence level. Tier IV — benign/likely benign: observed at a significant allele
        // frequency (MAF ≥ 1%, Table 7), or reported benign evidence (Table 7) without any published
        // cancer association (Figure 2 Tier IV box).
        if (variant.PopulationMaf >= BenignPopulationMafThreshold
            || (variant.HasBenignEvidence && !variant.HasCancerAssociation))
        {
            return VariantTier.TierIV_BenignOrLikelyBenign;
        }

        // Tier III — unknown clinical significance: not common, no clinical evidence level and nothing
        // establishing benignity (Figure 2 Tier III box, Table 6).
        return VariantTier.TierIII_UnknownClinicalSignificance;
    }

    /// <summary>
    /// Annotates a set of somatic variants with their AMP/ASCO/CAP 2017 clinical-significance tiers by
    /// applying <see cref="ClassifyVariantTier"/> to each variant. The output preserves input order and
    /// has one entry per input variant. Source: Li MM et al. (2017), J Mol Diagn 19(1):4–23.
    /// </summary>
    /// <param name="variants">Caller-supplied variant evidence records.</param>
    /// <returns>One <see cref="CancerVariantAnnotation"/> per input variant, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A variant's PopulationMaf is outside [0, 1].</exception>
    public static IReadOnlyList<CancerVariantAnnotation> AnnotateCancerVariants(
        IEnumerable<CancerVariantAnnotationInput> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var annotations = new List<CancerVariantAnnotation>();
        foreach (var variant in variants)
        {
            annotations.Add(new CancerVariantAnnotation(variant, ClassifyVariantTier(variant)));
        }

        return annotations;
    }

    /// <summary>
    /// Looks up a variant's COSMIC (Catalogue Of Somatic Mutations In Cancer) annotation in a
    /// caller-supplied catalog keyed by (gene, protein change). COSMIC is a large, expert-curated
    /// somatic-mutation database (Tate JG et al. 2019, Nucleic Acids Res 47:D941–D947) that cannot be
    /// reproduced or hardcoded here; the caller passes the relevant records (e.g. a COSMIC export),
    /// and this method performs the exact-match lookup the AMP/ASCO/CAP workflow uses to flag a variant
    /// as present in a somatic database (Li et al. 2017, Tables 4–6, "Somatic database: COSMIC...").
    /// </summary>
    /// <param name="variant">The variant to look up.</param>
    /// <param name="cosmicCatalog">
    /// Caller-supplied COSMIC records keyed by (gene, protein change); e.g. COSMIC identifier strings.
    /// </param>
    /// <returns>
    /// The catalog value (e.g. a COSMIC ID) for the variant's (gene, protein change), or <c>null</c>
    /// when the variant is not present in the supplied catalog.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="cosmicCatalog"/> is null.</exception>
    public static string? GetCOSMICAnnotation(
        CancerVariantAnnotationInput variant,
        IReadOnlyDictionary<(string Gene, string ProteinChange), string> cosmicCatalog)
    {
        ArgumentNullException.ThrowIfNull(cosmicCatalog);
        return cosmicCatalog.TryGetValue((variant.Gene, variant.ProteinChange), out string? id) ? id : null;
    }

    #endregion

}
