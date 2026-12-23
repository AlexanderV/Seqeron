namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Tumour-type specific actionability (OncoKB level-combination rules, ONCO-ACTION-001)

    // Reference for the whole region: the OncoKB server source (github.com/oncokb/oncokb, commit d9ef663):
    // LevelUtils, EvidenceUtils (filterEvidence, getPropagateEvidence, getOnlyHighestLevelEvidences,
    // keepHighestLevelForSameTreatments), IndicatorUtils (getIndicatorQueryTreatments), TumorTypeUtils. That code is
    // AGPL-3.0; nothing of it is copied, the rules are restated here. The knowledge base stays caller-supplied.

    private static readonly OncoKbLevel[] PropagationLevels = { OncoKbLevel.Level3B, OncoKbLevel.Level4, OncoKbLevel.None };

    private const string ColorectalCancer = "Colorectal Cancer";

    private static readonly string[] KitTherapyOrder = { "Imatinib", "Sunitinib", "Regorafenib", "Sorafenib" };

    /// <summary>
    /// OncoKB diagnostic level of evidence, ascending. Definitions from oncokb/oncokb <c>LevelOfEvidence</c>.
    /// </summary>
    public enum OncoKbDiagnosticLevel
    {
        /// <summary>No diagnostic level.</summary>
        None,

        /// <summary>"Biomarker that may assist disease diagnosis in this indication based on clinical evidence."</summary>
        Dx3,

        /// <summary>"FDA and/or professional guideline-recognized biomarker that supports diagnosis in this indication."</summary>
        Dx2,

        /// <summary>"FDA and/or professional guideline-recognized biomarker required for diagnosis in this indication."</summary>
        Dx1
    }

    /// <summary>
    /// OncoKB prognostic level of evidence, ascending. Definitions from oncokb/oncokb <c>LevelOfEvidence</c>.
    /// </summary>
    public enum OncoKbPrognosticLevel
    {
        /// <summary>No prognostic level.</summary>
        None,

        /// <summary>"Biomarker is prognostic in this indication based on clinical evidence in well-powered studies."</summary>
        Px3,

        /// <summary>
        /// "FDA and/or professional guideline-recognized biomarker prognostic in this indication based on a single or
        /// multiple small studies."
        /// </summary>
        Px2,

        /// <summary>
        /// "FDA and/or professional guideline-recognized biomarker prognostic in this indication based on well-powered
        /// studie(s)."
        /// </summary>
        Px1
    }

    /// <summary>FDA level of evidence for tumour-profiling NGS tests, ascending.</summary>
    public enum FdaEvidenceLevel
    {
        /// <summary>No FDA level.</summary>
        None,

        /// <summary>FDA Level 3: cancer mutations with potential clinical significance.</summary>
        Level3,

        /// <summary>FDA Level 2: cancer mutations with evidence of clinical significance.</summary>
        Level2,

        /// <summary>FDA Level 1: companion diagnostics. Never derived from an OncoKB level.</summary>
        Level1
    }

    /// <summary>
    /// One therapy of a curated evidence row: a drug or a combination of drugs.
    /// </summary>
    public sealed class CuratedTherapy
    {
        /// <summary>Creates a therapy from its drugs (more than one = combination).</summary>
        /// <exception cref="ArgumentNullException"><paramref name="drugs"/> is null.</exception>
        /// <exception cref="ArgumentException">No drug, or a blank drug name.</exception>
        public CuratedTherapy(params string[] drugs)
        {
            ArgumentNullException.ThrowIfNull(drugs);
            if (drugs.Length == 0 || drugs.Any(string.IsNullOrWhiteSpace))
            {
                throw new ArgumentException("A therapy needs at least one drug, and no drug name may be blank.", nameof(drugs));
            }

            Drugs = drugs.Select(d => d.Trim()).ToArray();
            Name = string.Join('+', Drugs);
            DrugSetKey = string.Join('+', Drugs.Order(StringComparer.Ordinal));
        }

        /// <summary>The drugs of the therapy.</summary>
        public IReadOnlyList<string> Drugs { get; }

        /// <summary>Curated display priority within a level (lower first); null sorts last.</summary>
        public int? Priority { get; init; }

        /// <summary>Drug names joined with "+", as the oncokb-annotator prints them.</summary>
        public string Name { get; }

        internal string DrugSetKey { get; }
    }

    /// <summary>
    /// One curated therapeutic evidence row (as in the OncoKB actionable-genes table) that applies to the assessed
    /// alteration; the caller selects the rows by gene and alteration.
    /// </summary>
    /// <param name="Level">Curated level. Level 3B is not curated: it arises by propagation to another indication.</param>
    /// <param name="TumorTypes">Tumour types the row is curated for. Empty = not restricted to a tumour type.</param>
    /// <param name="Therapies">Therapies the row covers.</param>
    public sealed record CuratedTherapyEvidence(
        OncoKbLevel Level, IReadOnlyList<OncoTreeTumorType> TumorTypes, params CuratedTherapy[] Therapies)
    {
        /// <summary>Tumour types excluded from the row. The row is not propagated to them either.</summary>
        public IReadOnlyList<OncoTreeTumorType> ExcludedTumorTypes { get; init; } = Array.Empty<OncoTreeTumorType>();

        /// <summary>
        /// Level the row takes in a solid tumour of another type: 3B, 4 or None (not propagated). Null applies OncoKB's
        /// default, <see cref="GetDefaultPropagationLevel"/>.
        /// </summary>
        public OncoKbLevel? SolidPropagationLevel { get; init; }

        /// <summary>As <see cref="SolidPropagationLevel"/>, for a liquid tumour of another type.</summary>
        public OncoKbLevel? LiquidPropagationLevel { get; init; }

        /// <summary>Alterations the row is curated for (e.g. V600E, or Oncogenic Mutations).</summary>
        public IReadOnlyList<string> Alterations { get; init; } = Array.Empty<string>();

        /// <summary>
        /// Broader curated alterations that contain an alteration of this row (e.g. V600 for a V600E row). Used only by
        /// the rule that lets sensitivity evidence for the exact alteration win over broader resistance evidence.
        /// </summary>
        public IReadOnlyList<string> BroaderAlterations { get; init; } = Array.Empty<string>();

        /// <summary>
        /// Position ranges the row is curated for in addition to <see cref="Alterations"/>; used by
        /// <see cref="SelectEvidence"/>.
        /// </summary>
        public IReadOnlyList<AlterationTag> Tags { get; init; } = Array.Empty<AlterationTag>();
    }

    /// <summary>A therapy with its level in the assessed tumour.</summary>
    /// <param name="Therapy">The therapy.</param>
    /// <param name="Level">Level in the assessed tumour (after propagation).</param>
    /// <param name="Evidence">The curated row the level comes from.</param>
    public sealed record ResolvedTherapy(CuratedTherapy Therapy, OncoKbLevel Level, CuratedTherapyEvidence Evidence)
    {
        /// <summary>FDA level of evidence that corresponds to <see cref="Level"/>.</summary>
        public FdaEvidenceLevel FdaLevel => ToFdaEvidenceLevel(Level);
    }

    /// <summary>Tumour-type specific assessment of one variant.</summary>
    /// <param name="Assessment">Highest levels over <paramref name="Therapies"/>.</param>
    /// <param name="Therapies">Therapies, highest level first.</param>
    public sealed record TumorTypeActionability(
        ActionabilityAssessment Assessment, IReadOnlyList<ResolvedTherapy> Therapies);

    /// <summary>A curated diagnostic or prognostic evidence row that applies to the assessed alteration.</summary>
    /// <typeparam name="TLevel"><see cref="OncoKbDiagnosticLevel"/> or <see cref="OncoKbPrognosticLevel"/>.</typeparam>
    /// <param name="Level">Curated level.</param>
    /// <param name="TumorTypes">Tumour types the row is curated for.</param>
    public sealed record CuratedImplication<TLevel>(TLevel Level, IReadOnlyList<OncoTreeTumorType> TumorTypes)
        where TLevel : struct, Enum
    {
        /// <summary>Tumour types excluded from the row.</summary>
        public IReadOnlyList<OncoTreeTumorType> ExcludedTumorTypes { get; init; } = Array.Empty<OncoTreeTumorType>();
    }

    /// <summary>Diagnostic or prognostic assessment of one variant in one tumour type.</summary>
    /// <param name="HighestLevel">Highest level, or None.</param>
    /// <param name="Implications">The rows that apply, most specific tumour type first.</param>
    public sealed record ImplicationAssessment<TLevel>(
        TLevel HighestLevel, IReadOnlyList<CuratedImplication<TLevel>> Implications)
        where TLevel : struct, Enum;

    /// <summary>All levels of one variant of a sample, input of <see cref="AssessSampleActionability"/>.</summary>
    /// <param name="Therapeutic">Therapeutic assessment.</param>
    /// <param name="Diagnostic">Highest diagnostic level.</param>
    /// <param name="Prognostic">Highest prognostic level.</param>
    public readonly record struct AnnotatedSampleVariant(
        ActionabilityAssessment Therapeutic,
        OncoKbDiagnosticLevel Diagnostic = OncoKbDiagnosticLevel.None,
        OncoKbPrognosticLevel Prognostic = OncoKbPrognosticLevel.None)
    {
        /// <summary>Somatic oncogenic effect of the variant.</summary>
        public Oncogenicity Oncogenicity { get; init; }

        /// <summary>Pathogenicity of the variant as a germline variant.</summary>
        public GermlinePathogenicity Pathogenicity { get; init; }

        /// <summary>
        /// Name of the variant in the sample lists; null = gene and protein change separated by a space. For a structural
        /// variant use the reported fusion name or <see cref="GetStructuralVariantName"/>.
        /// </summary>
        public string? VariantName { get; init; }
    }

    /// <summary>
    /// Somatic oncogenic effect of an alteration, the values of OncoKB (oncokb/oncokb <c>Oncogenicity</c>).
    /// </summary>
    public enum Oncogenicity
    {
        /// <summary>Not assessed.</summary>
        Unknown,

        /// <summary>Conflicting or insufficient data.</summary>
        Inconclusive,

        /// <summary>Likely neutral.</summary>
        LikelyNeutral,

        /// <summary>Causes drug resistance.</summary>
        Resistance,

        /// <summary>Predicted oncogenic: the label of earlier OncoKB releases, which the annotator still counts.</summary>
        PredictedOncogenic,

        /// <summary>Likely oncogenic.</summary>
        LikelyOncogenic,

        /// <summary>Oncogenic.</summary>
        Oncogenic
    }

    /// <summary>
    /// Germline pathogenicity of an alteration, the values of OncoKB (oncokb/oncokb <c>Pathogenicity</c>).
    /// </summary>
    public enum GermlinePathogenicity
    {
        /// <summary>Not assessed, or of unknown significance.</summary>
        Unknown,

        /// <summary>Variant of unknown significance with a special interpretation.</summary>
        VusWithSpecialInterpretation,

        /// <summary>Benign.</summary>
        Benign,

        /// <summary>Likely benign.</summary>
        LikelyBenign,

        /// <summary>Likely pathogenic.</summary>
        LikelyPathogenic,

        /// <summary>Pathogenic.</summary>
        Pathogenic
    }

    /// <summary>A leveled drug and the variant it comes from.</summary>
    /// <param name="Drug">Drug name of the association.</param>
    /// <param name="Variant">Name of the variant (<see cref="AnnotatedSampleVariant.VariantName"/>).</param>
    public readonly record struct SampleTherapy(string Drug, string Variant);

    /// <summary>Actionability of a tumour sample over all its variants.</summary>
    /// <param name="HighestLevel">Highest therapeutic level in the combined order.</param>
    /// <param name="HighestSensitiveLevel">Highest sensitivity level.</param>
    /// <param name="HighestResistanceLevel">Highest resistance level.</param>
    /// <param name="HighestDiagnosticLevel">Highest diagnostic level.</param>
    /// <param name="HighestPrognosticLevel">Highest prognostic level.</param>
    /// <param name="TherapiesByLevel">Drugs with their variants for each therapeutic level present.</param>
    /// <param name="SensitiveVariantCount">Distinct variants with a sensitivity level.</param>
    /// <param name="ResistanceVariantCount">Distinct variants with a resistance level.</param>
    /// <param name="DiagnosticVariantCount">Input rows with a diagnostic level.</param>
    /// <param name="PrognosticVariantCount">Input rows with a prognostic level.</param>
    /// <param name="VariantCount">Input rows.</param>
    public sealed record SampleActionability(
        OncoKbLevel HighestLevel,
        OncoKbLevel HighestSensitiveLevel,
        OncoKbLevel HighestResistanceLevel,
        OncoKbDiagnosticLevel HighestDiagnosticLevel,
        OncoKbPrognosticLevel HighestPrognosticLevel,
        IReadOnlyDictionary<OncoKbLevel, IReadOnlyList<SampleTherapy>> TherapiesByLevel,
        int SensitiveVariantCount,
        int ResistanceVariantCount,
        int DiagnosticVariantCount,
        int PrognosticVariantCount,
        int VariantCount)
    {
        /// <summary>Oncogenic, likely and predicted oncogenic variants, one entry per input row.</summary>
        public IReadOnlyList<string> OncogenicVariants { get; init; } = Array.Empty<string>();

        /// <summary>Germline pathogenic and likely pathogenic variants, one entry per input row.</summary>
        public IReadOnlyList<string> GermlinePathogenicVariants { get; init; } = Array.Empty<string>();

        /// <summary>Variants whose oncogenic effect is resistance, one entry per input row.</summary>
        public IReadOnlyList<string> ResistanceVariants { get; init; } = Array.Empty<string>();
    }

    /// <summary>
    /// Name of a structural variant in the sample lists: "A-B fusion", or "A intragenic deletion" when both breakpoints
    /// lie in the same gene. Source: oncokb-annotator <c>process_clinical_data</c>.
    /// </summary>
    /// <param name="geneA">Gene at the first breakpoint (compared case-sensitively, as in the reference).</param>
    /// <param name="geneB">Gene at the second breakpoint.</param>
    /// <exception cref="ArgumentException">A gene is null or blank.</exception>
    public static string GetStructuralVariantName(string geneA, string geneB)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(geneA);
        ArgumentException.ThrowIfNullOrWhiteSpace(geneB);
        return geneA == geneB ? $"{geneA} intragenic deletion" : $"{geneA}-{geneB} fusion";
    }

    /// <summary>
    /// Maps an OncoKB therapeutic level to the FDA level of evidence: 1, 2 and R1 to FDA Level 2; 3A, 3B, 4 and R2 to FDA
    /// Level 3. Source: oncokb/oncokb <c>FdaAlterationUtils.convertToFdaLevel</c>.
    /// </summary>
    public static FdaEvidenceLevel ToFdaEvidenceLevel(OncoKbLevel level)
    {
        if (IsStandardCare(level))
        {
            return FdaEvidenceLevel.Level2;
        }

        return CompareLevels(level, OncoKbLevel.None) > 0 ? FdaEvidenceLevel.Level3 : FdaEvidenceLevel.None;
    }

    /// <summary>
    /// OncoKB's default level of a curated row in a tumour of another type: Levels 1, 2 and 3A become 3B when both the
    /// curated and the assessed tumour are solid; everything else (Level 4, resistance, any liquid tumour, unknown or
    /// mixed forms) is not propagated. Source: oncokb/oncokb <c>LevelUtils.getDefaultPropagationLevelByTumorForm</c>.
    /// </summary>
    /// <param name="level">Curated level.</param>
    /// <param name="evidenceForm">Common form of the tumour types the row is curated for.</param>
    /// <param name="tumorForm">Form of the assessed tumour.</param>
    /// <returns>Level 3B, or None when the row is not propagated.</returns>
    public static OncoKbLevel GetDefaultPropagationLevel(OncoKbLevel level, TumorForm evidenceForm, TumorForm tumorForm) =>
        evidenceForm == TumorForm.Solid && tumorForm == TumorForm.Solid
        && level is OncoKbLevel.Level1 or OncoKbLevel.Level2 or OncoKbLevel.Level3A
            ? OncoKbLevel.Level3B
            : OncoKbLevel.None;

    /// <summary>
    /// Assesses the actionability of a variant in one tumour type from curated evidence rows, by OncoKB's rules:
    /// <list type="number">
    /// <item><description>A row whose tumour types cover the assessed one keeps its curated level. Another sensitivity
    /// row takes its propagation level (typically 3B, "in another indication") unless the tumour type is excluded.
    /// Resistance rows are never propagated.</description></item>
    /// <item><description>For each therapy, rows curated for exactly this tumour type are preferred over all other
    /// sensitivity rows; resistance rows always stay.</description></item>
    /// <item><description>For each therapy only the highest level stays (R1 &gt; 1 &gt; … &gt; 4), and R2 is kept beside
    /// it. Sensitivity evidence for the exact alteration wins over R1 evidence for a broader alteration only.</description></item>
    /// <item><description>Rows at 3B are ranked by their curated level, then by the tumour type most frequent among the
    /// applicable rows.</description></item>
    /// </list>
    /// With a null <paramref name="tumorType"/> all rows keep their curated level and nothing is merged.
    /// Because of rule 2, a therapy with an R2 row and sensitivity rows that are curated only for a broader or another
    /// tumour type is reported at R2 only; this is what the reference code does.
    /// KRAS or NRAS "wildtype" (any alteration name that contains the word) has therapies only in colorectal cancer; in
    /// another or no tumour type the result is empty. Source: oncokb/oncokb <c>IndicatorUtils.processQuerySomatic</c>.
    /// </summary>
    /// <param name="gene">Gene symbol.</param>
    /// <param name="alteration">Assessed alteration (e.g. V600E; a leading "p." is ignored).</param>
    /// <param name="evidence">Curated rows that apply to the alteration.</param>
    /// <param name="tumorType">Assessed tumour type; <see cref="OncoTree.AllTumors"/> when it is not in OncoTree; null
    /// to list the evidence of all tumour types.</param>
    /// <exception cref="ArgumentNullException"><paramref name="evidence"/>, one of its rows or a list of a row is null.</exception>
    /// <exception cref="ArgumentException">A row is curated at 3B, or propagates to a level other than 3B, 4 or None.</exception>
    public static TumorTypeActionability AssessTumorTypeActionability(
        string gene, string alteration, IEnumerable<CuratedTherapyEvidence> evidence, OncoTreeTumorType? tumorType) =>
        AssessTumorType(gene, alteration, alteration, evidence, tumorType);

    private static TumorTypeActionability AssessTumorType(
        string gene, string query, string alteration, IEnumerable<CuratedTherapyEvidence> evidence, OncoTreeTumorType? tumorType)
    {
        ArgumentNullException.ThrowIfNull(evidence);

        var rows = new List<LeveledEvidence>();
        var broaderTypes = tumorType?.BroaderTypes().ToHashSet();
        var tumorForm = tumorType?.QueryForm() ?? TumorForm.Unknown;
        foreach (var row in evidence)
        {
            ValidateEvidence(row);
            var level = tumorType is null ? row.Level : LevelInTumorType(row, tumorType, broaderTypes!, tumorForm);
            if (CompareLevels(level, OncoKbLevel.None) > 0)
            {
                rows.Add(new LeveledEvidence(row, level));
            }
        }

        if (IsRasWildtype(gene, query) && broaderTypes?.Any(t => t.Code is null && t.MainType == ColorectalCancer) != true)
        {
            rows.Clear();
        }

        var kept = tumorType is null ? rows : KeepHighestLevelPerTherapy(rows, tumorType, alteration);
        var therapies = ListTherapies(kept, gene, mergeSameTherapy: tumorType is not null);
        var input = new VariantActionabilityInput(
            gene, alteration, therapies.Select(t => new TherapyAssociation(t.Therapy.Name, t.Level)).ToArray());
        return new TumorTypeActionability(AssessActionability(new[] { input })[0], therapies);
    }

    /// <summary>
    /// Assesses diagnostic implications: the rows whose tumour types cover the assessed one, and their highest level
    /// (Dx1 &gt; Dx2 &gt; Dx3). Diagnostic evidence is never propagated to another tumour type.
    /// </summary>
    /// <param name="implications">Curated rows that apply to the alteration.</param>
    /// <param name="tumorType">Assessed tumour type, or null for all rows.</param>
    public static ImplicationAssessment<OncoKbDiagnosticLevel> AssessDiagnosticImplications(
        IEnumerable<CuratedImplication<OncoKbDiagnosticLevel>> implications, OncoTreeTumorType? tumorType) =>
        AssessImplications(implications, tumorType);

    /// <summary>
    /// Assesses prognostic implications: the rows whose tumour types cover the assessed one, and their highest level
    /// (Px1 &gt; Px2 &gt; Px3). Prognostic evidence is never propagated to another tumour type.
    /// </summary>
    /// <param name="implications">Curated rows that apply to the alteration.</param>
    /// <param name="tumorType">Assessed tumour type, or null for all rows.</param>
    public static ImplicationAssessment<OncoKbPrognosticLevel> AssessPrognosticImplications(
        IEnumerable<CuratedImplication<OncoKbPrognosticLevel>> implications, OncoTreeTumorType? tumorType) =>
        AssessImplications(implications, tumorType);

    /// <summary>
    /// Combines the variants of one sample: highest level on each axis, the drugs at each level with their variants, the
    /// number of variants on each axis, and the oncogenic, germline pathogenic and resistance variants. Source: oncokb-annotator <c>process_clinical_data</c>
    /// (ClinicalDataAnnotator), where a variant repeated in the input counts once for therapy but once per row for the
    /// diagnostic, prognostic and total counts and for the three lists.
    /// </summary>
    /// <param name="variants">Annotated variants of the sample.</param>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> or an association list is null.</exception>
    public static SampleActionability AssessSampleActionability(IEnumerable<AnnotatedSampleVariant> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var associations = new List<TherapyAssociation>();
        var therapies = new Dictionary<OncoKbLevel, List<SampleTherapy>>();
        var sensitive = new HashSet<string>(StringComparer.Ordinal);
        var resistant = new HashSet<string>(StringComparer.Ordinal);
        var diagnostic = OncoKbDiagnosticLevel.None;
        var prognostic = OncoKbPrognosticLevel.None;
        int diagnosticCount = 0;
        int prognosticCount = 0;
        var oncogenic = new List<string>();
        var pathogenic = new List<string>();
        var resistance = new List<string>();
        int count = 0;
        foreach (var variant in variants)
        {
            var input = variant.Therapeutic.Variant;
            ArgumentNullException.ThrowIfNull(input.Associations);
            count++;
            string name = variant.VariantName ?? $"{input.Gene} {input.ProteinChange}";
            if (variant.Oncogenicity is Oncogenicity.Oncogenic or Oncogenicity.LikelyOncogenic or Oncogenicity.PredictedOncogenic)
            {
                oncogenic.Add(name);
            }

            if (variant.Oncogenicity == Oncogenicity.Resistance)
            {
                resistance.Add(name);
            }

            if (variant.Pathogenicity is GermlinePathogenicity.Pathogenic or GermlinePathogenicity.LikelyPathogenic)
            {
                pathogenic.Add(name);
            }

            foreach (var association in input.Associations.Where(a => CompareLevels(a.Level, OncoKbLevel.None) > 0))
            {
                associations.Add(association);
                (ResistanceLevels.Contains(association.Level) ? resistant : sensitive).Add(name);
                if (!therapies.TryGetValue(association.Level, out var list))
                {
                    therapies[association.Level] = list = new List<SampleTherapy>();
                }

                list.Add(new SampleTherapy(association.Drug, name));
            }

            diagnosticCount += variant.Diagnostic > OncoKbDiagnosticLevel.None ? 1 : 0;
            prognosticCount += variant.Prognostic > OncoKbPrognosticLevel.None ? 1 : 0;
            diagnostic = variant.Diagnostic > diagnostic ? variant.Diagnostic : diagnostic;
            prognostic = variant.Prognostic > prognostic ? variant.Prognostic : prognostic;
        }

        return new SampleActionability(
            HighestLevel(associations, allowed: null),
            HighestLevel(associations, SensitivityLevels),
            HighestLevel(associations, ResistanceLevels),
            diagnostic,
            prognostic,
            therapies.ToDictionary(t => t.Key, t => (IReadOnlyList<SampleTherapy>)t.Value),
            sensitive.Count,
            resistant.Count,
            diagnosticCount,
            prognosticCount,
            count)
        {
            OncogenicVariants = oncogenic,
            GermlinePathogenicVariants = pathogenic,
            ResistanceVariants = resistance
        };
    }

    private static bool IsRasWildtype(string? gene, string? alteration) =>
        gene is "KRAS" or "NRAS" && alteration?.Contains("wildtype", StringComparison.OrdinalIgnoreCase) == true;

    /// <summary>An evidence row with its level in the assessed tumour.</summary>
    private sealed record LeveledEvidence(CuratedTherapyEvidence Row, OncoKbLevel Level);

    private static void ValidateEvidence(CuratedTherapyEvidence row)
    {
        ArgumentNullException.ThrowIfNull(row);
        ArgumentNullException.ThrowIfNull(row.TumorTypes);
        ArgumentNullException.ThrowIfNull(row.Therapies);
        ArgumentNullException.ThrowIfNull(row.ExcludedTumorTypes);
        ArgumentNullException.ThrowIfNull(row.Alterations);
        ArgumentNullException.ThrowIfNull(row.BroaderAlterations);
        ArgumentNullException.ThrowIfNull(row.Tags);
        if (row.Level == OncoKbLevel.Level3B)
        {
            throw new ArgumentException("Level 3B is not a curated level; it results from propagation to another indication.", nameof(row));
        }

        foreach (var level in new[] { row.SolidPropagationLevel, row.LiquidPropagationLevel })
        {
            if (level is { } value && !PropagationLevels.Contains(value))
            {
                throw new ArgumentException($"Evidence cannot propagate to {value}; allowed are 3B, 4 and None.", nameof(row));
            }
        }
    }

    /// <summary>Level of a row in the assessed tumour type, or None when it does not apply there.</summary>
    private static OncoKbLevel LevelInTumorType(
        CuratedTherapyEvidence row, OncoTreeTumorType tumorType, HashSet<OncoTreeTumorType> broaderTypes, TumorForm tumorForm)
    {
        if (row.TumorTypes.Count == 0 || AppliesTo(row.TumorTypes, row.ExcludedTumorTypes, tumorType))
        {
            return row.Level;
        }

        if (tumorForm == TumorForm.Unknown || !SensitivityLevels.Contains(row.Level) || row.ExcludedTumorTypes.Any(broaderTypes.Contains))
        {
            return OncoKbLevel.None;
        }

        // As in the reference, a main type with solid and liquid subtypes (Mixed) takes the liquid level.
        var propagated = tumorForm == TumorForm.Solid ? row.SolidPropagationLevel : row.LiquidPropagationLevel;
        return propagated
            ?? GetDefaultPropagationLevel(row.Level, OncoTreeTumorType.SingleForm(row.TumorTypes.Select(t => t.Form)), tumorForm);
    }

    private static bool AppliesTo(
        IReadOnlyList<OncoTreeTumorType> types, IReadOnlyList<OncoTreeTumorType> excluded, OncoTreeTumorType tumorType) =>
        types.Any(t => t.CoveredTypes().Contains(tumorType)) && !excluded.Any(t => t.CoveredTypes().Contains(tumorType));

    private static List<LeveledEvidence> KeepHighestLevelPerTherapy(
        List<LeveledEvidence> rows, OncoTreeTumorType tumorType, string? alteration)
    {
        var frequency = rows.SelectMany(r => r.Row.TumorTypes).GroupBy(t => t).ToDictionary(g => g.Key, g => g.Count());
        var kept = new List<LeveledEvidence>();
        foreach (var therapy in rows.SelectMany(r => r.Row.Therapies.Select(t => (t.Name, Row: r))).GroupBy(p => p.Name, p => p.Row))
        {
            var candidates = therapy.Distinct().ToList();
            var preferred = candidates.Where(r => r.Row.TumorTypes.Contains(tumorType)
                || (r.Row.TumorTypes.Count > 0 && ResistanceLevels.Contains(r.Level))).ToList();
            kept.AddRange(SelectForTherapy(preferred.Count > 0 ? preferred : candidates, alteration, frequency));
        }

        return kept.Distinct().ToList();
    }

    /// <summary>The rows of one therapy that remain: the highest level, plus R2 beside a higher level.</summary>
    private static IEnumerable<LeveledEvidence> SelectForTherapy(
        List<LeveledEvidence> rows, string? alteration, Dictionary<OncoTreeTumorType, int> frequency)
    {
        var highest = HighestOf(rows, allowed: null);
        var highestSensitive = HighestOf(rows, SensitivityLevels);
        if (highest == OncoKbLevel.R1 && highestSensitive != OncoKbLevel.None
            && IsSensitivityMoreSpecific(rows, highestSensitive, highest, alteration))
        {
            highest = highestSensitive;
        }

        var best = rows.Where(r => r.Level == highest).ToList();
        if (highest == OncoKbLevel.Level3B)
        {
            // Every row at 3B came from another indication: rank by the curated level, then by tumour-type frequency.
            best = best
                .OrderByDescending(r => r.Row.Level)
                .ThenByDescending(r => r.Row.TumorTypes.Max(t => frequency[t]))
                .ThenBy(r => MostFrequentTypeName(r.Row, frequency), StringComparer.Ordinal)
                .Take(1)
                .ToList();
        }

        return highest == OncoKbLevel.R2 ? best : best.Concat(rows.Where(r => r.Level == OncoKbLevel.R2));
    }

    private static OncoKbLevel HighestOf(List<LeveledEvidence> rows, HashSet<OncoKbLevel>? allowed) =>
        HighestLevel(rows.Select(r => new TherapyAssociation(string.Empty, r.Level)).ToArray(), allowed);

    private static string MostFrequentTypeName(CuratedTherapyEvidence row, Dictionary<OncoTreeTumorType, int> frequency)
    {
        int highest = row.TumorTypes.Max(t => frequency[t]);
        return row.TumorTypes.Where(t => frequency[t] == highest).Select(t => t.Name).Min(StringComparer.Ordinal)!;
    }

    /// <summary>
    /// True when the sensitivity rows are curated for the assessed alteration itself and the resistance rows neither
    /// share an alteration with them nor fall under one of their alterations.
    /// </summary>
    private static bool IsSensitivityMoreSpecific(
        List<LeveledEvidence> rows, OncoKbLevel sensitiveLevel, OncoKbLevel resistanceLevel, string? alteration)
    {
        if (string.IsNullOrEmpty(alteration))
        {
            return false;
        }

        var sensitive = rows.Where(r => r.Level == sensitiveLevel)
            .SelectMany(r => r.Row.Alterations).Select(WithoutProteinPrefix).ToHashSet(StringComparer.OrdinalIgnoreCase);
        return sensitive.Contains(WithoutProteinPrefix(alteration))
            && !rows.Where(r => r.Level == resistanceLevel)
                .SelectMany(r => r.Row.Alterations.Concat(r.Row.BroaderAlterations))
                .Any(a => sensitive.Contains(WithoutProteinPrefix(a)));
    }

    private static string WithoutProteinPrefix(string alteration) =>
        alteration.StartsWith("p.", StringComparison.Ordinal) ? alteration[2..] : alteration;

    /// <summary>
    /// Lists therapies by level, then priority, name and tumour type. With <paramref name="mergeSameTherapy"/> a therapy
    /// already listed is skipped, except at R2.
    /// </summary>
    private static List<ResolvedTherapy> ListTherapies(List<LeveledEvidence> rows, string? gene, bool mergeSameTherapy)
    {
        var ordered = rows
            .SelectMany(r => r.Row.Therapies.Select(t => new ResolvedTherapy(t, r.Level, r.Row)))
            .OrderByDescending(t => t.Level)
            .ThenBy(t => KitRank(gene, t.Therapy))
            .ThenBy(t => t.Therapy.Priority ?? int.MaxValue)
            .ThenBy(t => t.Therapy.Name, StringComparer.Ordinal)
            .ThenBy(t => string.Join(", ", t.Evidence.TumorTypes.Select(type => type.Name)), StringComparer.Ordinal);
        if (!mergeSameTherapy)
        {
            return ordered.ToList();
        }

        var listed = new HashSet<string>(StringComparer.Ordinal);
        return ordered.Where(t => listed.Add(t.Therapy.DrugSetKey) || t.Level == OncoKbLevel.R2).ToList();
    }

    /// <summary>OncoKB lists the KIT inhibitors in a fixed order within a level.</summary>
    private static int KitRank(string? gene, CuratedTherapy therapy)
    {
        int index = gene == "KIT" ? Array.IndexOf(KitTherapyOrder, therapy.Name) : -1;
        return index < 0 ? KitTherapyOrder.Length : index;
    }

    private static ImplicationAssessment<TLevel> AssessImplications<TLevel>(
        IEnumerable<CuratedImplication<TLevel>> implications, OncoTreeTumorType? tumorType)
        where TLevel : struct, Enum
    {
        ArgumentNullException.ThrowIfNull(implications);

        var leveled = implications.Where(i => Comparer<TLevel>.Default.Compare(i.Level, default) > 0);
        List<CuratedImplication<TLevel>> applicable;
        if (tumorType is null)
        {
            applicable = leveled.ToList();
        }
        else
        {
            var broader = tumorType.BroaderTypes();
            applicable = leveled
                .Where(i => AppliesTo(i.TumorTypes, i.ExcludedTumorTypes, tumorType))
                .OrderBy(i => broader.TakeWhile(t => !i.TumorTypes.Contains(t)).Count())
                .ToList();
        }

        return new ImplicationAssessment<TLevel>(applicable.Select(i => i.Level).DefaultIfEmpty().Max(), applicable);
    }

    #endregion
}
