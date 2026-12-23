// MCP-ONCO-001 - clinical actionability, HLA typing and loss, and complex rearrangements.
// Evidence: docs/Evidence/MCP-ONCO-001-Evidence.md
// Backing units: ONCO-ACTION-001, ONCO-HLA-001, ONCO-SV-001
//
// Research-grade, alpha, not for clinical or diagnostic use.
using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Mcp.Oncology.Tools;

/// <summary>
/// OncoKB therapeutic, diagnostic and prognostic actionability, HLA allele nomenclature and LOHHLA allele
/// loss, and the chromothripsis screen. Bindings over <c>OncologyAnalyzer.Actionability.cs</c>,
/// <c>OncologyAnalyzer.ClinicalMisc.cs</c> and <c>OncoTree.cs</c> (units ONCO-ACTION-001, ONCO-HLA-001,
/// ONCO-SV-001). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public partial class OncologyTools
{
    #region OncoKB levels (ONCO-ACTION-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ToFdaEvidenceLevel(OncoKbLevel)</c>
    /// (<c>src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs</c>): OncoKB's
    /// <c>FdaAlterationUtils.convertToFdaLevel</c> (Chakravarty et al. 2017, JCO Precision Oncology 1:1-16).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="level">The OncoKB level name.</param>
    /// <returns>The FDA evidence level of that OncoKB level.</returns>
    [McpServerTool(Name = "to_fda_evidence_level", Title = "Oncology — To FDA Evidence Level", ReadOnly = true, OpenWorld = false)]
    [Description("Map an OncoKB therapeutic level to the FDA evidence level of its companion-diagnostic tier: the standard-care levels 1, 2 and R1 map to FDA Level 2, the investigational levels 3A, 3B, 4 and R2 to FDA Level 3, and None stays None (OncoKB FdaAlterationUtils.convertToFdaLevel; Chakravarty et al. 2017, JCO Precision Oncology 1:1-16)." + ResearchGrade)]
    public static ToFdaEvidenceLevelResult ToFdaEvidenceLevel(
        [Description("OncoKB level name, case-insensitive: Level1, Level2, Level3A, Level3B, Level4, R1, R2 or None.")] string level)
        => new(OncologyAnalyzer.ToFdaEvidenceLevel(
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(level, nameof(level))).ToString());

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.GetDefaultPropagationLevel(OncoKbLevel, TumorForm, TumorForm)</c>: OncoKB's
    /// <c>LevelUtils.getDefaultPropagationLevelByTumorForm</c> (Chakravarty et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="level">The curated level of the evidence row.</param>
    /// <param name="evidenceForm">Tumour form the evidence was curated in.</param>
    /// <param name="tumorForm">Tumour form of the queried indication.</param>
    /// <returns>The level the evidence propagates to, or None.</returns>
    [McpServerTool(Name = "default_propagation_level", Title = "Oncology — Default Propagation Level", ReadOnly = true, OpenWorld = false)]
    [Description("The level a curated therapeutic evidence row takes in ANOTHER indication of the same tumour form: a solid-tumour row at level 1, 2 or 3A propagates to Level 3B in another solid tumour, level 4 does not propagate, and nothing propagates between forms or from an unknown form (OncoKB LevelUtils.getDefaultPropagationLevelByTumorForm)." + ResearchGrade)]
    public static DefaultPropagationLevelResult DefaultPropagationLevel(
        [Description("OncoKB level name of the curated row, case-insensitive.")] string level,
        [Description("Tumour form the evidence was curated in, case-insensitive: Solid, Liquid, Mixed or Unknown.")] string evidenceForm,
        [Description("Tumour form of the queried indication, case-insensitive: Solid, Liquid, Mixed or Unknown.")] string tumorForm)
        => new(OncologyAnalyzer.GetDefaultPropagationLevel(
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(level, nameof(level)),
            ParseEnum<TumorForm>(evidenceForm, nameof(evidenceForm)),
            ParseEnum<TumorForm>(tumorForm, nameof(tumorForm))).ToString());

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.CompareLevels(OncoKbLevel, OncoKbLevel)</c>: OncoKB's
    /// <c>LevelUtils.compareLevel</c> over the combined order R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2
    /// (oncokb-annotator README <c>HIGHEST_LEVEL</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="level">The first level.</param>
    /// <param name="other">The second level.</param>
    /// <returns>The sign of the comparison in the combined order.</returns>
    [McpServerTool(Name = "compare_oncokb_levels", Title = "Oncology — Compare OncoKB Levels", ReadOnly = true, OpenWorld = false)]
    [Description("Compare two OncoKB levels in the single combined order that interleaves resistance with sensitivity, R1 > 1 > 2 > 3A > 3B > 4 > R2, with None below every level: negative, zero or positive as the first ranks below, equal to or above the second (OncoKB LevelUtils.compareLevel; oncokb-annotator HIGHEST_LEVEL)." + ResearchGrade)]
    public static CompareOncokbLevelsResult CompareOncokbLevels(
        [Description("First OncoKB level name, case-insensitive.")] string level,
        [Description("Second OncoKB level name, case-insensitive.")] string other)
        => new(OncologyAnalyzer.CompareLevels(
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(level, nameof(level)),
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(other, nameof(other))));

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.IsStandardCare(OncoKbLevel)</c>: the OncoKB SOP v3 grouping of the
    /// standard-care levels (Chakravarty et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="level">The OncoKB level name.</param>
    /// <returns>Whether that level is standard care.</returns>
    [McpServerTool(Name = "is_standard_care_level", Title = "Oncology — Is Standard-Care Level", ReadOnly = true, OpenWorld = false)]
    [Description("Whether an OncoKB level is standard care: levels 1 and 2 (FDA-recognised and standard-care biomarkers) and R1 (standard-care resistance) are, while 3A, 3B, 4 and R2 are investigational or hypothetical and None is not a level at all (OncoKB SOP v3; Chakravarty et al. 2017, JCO Precision Oncology 1:1-16)." + ResearchGrade)]
    public static IsStandardCareLevelResult IsStandardCareLevel(
        [Description("OncoKB level name, case-insensitive: Level1, Level2, Level3A, Level3B, Level4, R1, R2 or None.")] string level)
    {
        RequireNotNull(level, nameof(level));

        return new IsStandardCareLevelResult(OncologyAnalyzer.IsStandardCare(
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(level, nameof(level))));
    }

    #endregion

    #region Variant actionability (ONCO-ACTION-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ClassifyActionabilityLevel(VariantActionabilityInput)</c>
    /// (<c>OncologyAnalyzer.ClinicalMisc.cs</c>): the highest level of a variant's therapy associations in the
    /// OncoKB combined order (Chakravarty et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant with its therapy associations.</param>
    /// <returns>The highest level of the variant, or None.</returns>
    [McpServerTool(Name = "classify_actionability_level", Title = "Oncology — Classify Actionability Level", ReadOnly = true, OpenWorld = false)]
    [Description("Collapse a variant's curated therapy associations to its single highest OncoKB level in the combined order R1 > 1 > 2 > 3A > 3B > 4 > R2; a variant with no leveled association has level None (OncoKB LevelUtils; Chakravarty et al. 2017)." + ResearchGrade)]
    public static ClassifyActionabilityLevelResult ClassifyActionabilityLevel(
        [Description("The variant: a gene symbol, an alteration and its therapy associations.")] VariantActionabilityInputItem variant)
        => new(OncologyAnalyzer.ClassifyActionabilityLevel(
            ToVariantActionabilityInput(variant, nameof(variant))).ToString());

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AssessActionability(IEnumerable&lt;VariantActionabilityInput&gt;)</c>: the per-variant
    /// sensitivity, resistance and combined levels (oncokb-annotator <c>AnnotatorCore</c>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The variants with their therapy associations.</param>
    /// <returns>One assessment per variant, in input order.</returns>
    [McpServerTool(Name = "assess_actionability", Title = "Oncology — Assess Actionability", ReadOnly = true, OpenWorld = false)]
    [Description("Assess several variants at once: every variant gets its highest sensitivity level (1 … 4), its highest resistance level (R1, R2) and the highest of both in the combined order, in input order (OncoKB; oncokb-annotator AnnotatorCore)." + ResearchGrade)]
    public static AssessActionabilityResult AssessActionability(
        [Description("The variants, each with a gene symbol, an alteration and its therapy associations.")] VariantActionabilityInputItem[] variants)
    {
        RequireNotNull(variants, nameof(variants));

        var inputs = new OncologyAnalyzer.VariantActionabilityInput[variants.Length];
        for (int i = 0; i < inputs.Length; i++)
        {
            inputs[i] = ToVariantActionabilityInput(variants[i], nameof(variants));
        }

        var assessments = OncologyAnalyzer.AssessActionability(inputs);

        return new AssessActionabilityResult([.. assessments.Select(ToAssessmentItem)]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.GetTherapyRecommendations(VariantActionabilityInput)</c>: the variant's therapy
    /// associations ordered by the OncoKB combined order, ties keeping the caller's order
    /// (oncokb-annotator README).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant with its therapy associations.</param>
    /// <returns>The associations, most actionable first.</returns>
    [McpServerTool(Name = "get_therapy_recommendations", Title = "Oncology — Get Therapy Recommendations", ReadOnly = true, OpenWorld = false)]
    [Description("Order a variant's curated therapy associations most actionable first, by the OncoKB combined order R1 > 1 > 2 > 3A > 3B > 4 > R2; associations of one level keep the order they were given in, and a variant without associations yields an empty list (oncokb-annotator README HIGHEST_LEVEL)." + ResearchGrade)]
    public static GetTherapyRecommendationsResult GetTherapyRecommendations(
        [Description("The variant: a gene symbol, an alteration and its therapy associations.")] VariantActionabilityInputItem variant)
        => new([.. OncologyAnalyzer.GetTherapyRecommendations(
            ToVariantActionabilityInput(variant, nameof(variant)))
            .Select(a => new TherapyAssociationItem(a.Drug, a.Level.ToString()))]);

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AssessTumorTypeActionability(string, string, IEnumerable&lt;CuratedTherapyEvidence&gt;, OncoTreeTumorType?)</c>
    /// (<c>OncologyAnalyzer.Actionability.cs</c>): OncoKB's tumour-type propagation and therapy selection
    /// (Chakravarty et al. 2017; OncoTree, Kundra et al. 2021).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="gene">Hugo gene symbol of the alteration.</param>
    /// <param name="alteration">The alteration name.</param>
    /// <param name="evidence">The curated therapeutic evidence rows.</param>
    /// <param name="tumorType">The queried tumour type, or null for no propagation.</param>
    /// <param name="oncoTreeJson">An OncoTree document the tumour types are resolved in, or null.</param>
    /// <returns>The assessment and the reported therapies.</returns>
    [McpServerTool(Name = "assess_tumor_type_actionability", Title = "Oncology — Assess Tumor-Type Actionability", ReadOnly = true, OpenWorld = false)]
    [Description("OncoKB therapy reporting for one alteration in one tumour type: a row curated for the queried type (or for any type) keeps its level, a sensitivity row curated elsewhere in the same tumour form propagates to Level 3B, one therapy is reported once at its highest level whatever order its drugs are written in, and every reported therapy carries its FDA evidence level. Without a tumour type nothing is propagated (Chakravarty et al. 2017, JCO Precision Oncology 1:1-16; OncoTree, Kundra et al. 2021)." + ResearchGrade)]
    public static AssessTumorTypeActionabilityResult AssessTumorTypeActionability(
        [Description("Hugo gene symbol of the alteration.")] string gene,
        [Description("Alteration name, e.g. V600E.")] string alteration,
        [Description("Curated therapeutic evidence rows; Level3B is not a curated level and is rejected.")] CuratedTherapyEvidenceItem[] evidence,
        [Description("The queried OncoTree tumour type; omit for no tumour-type propagation.")] OncoTreeTumorTypeItem? tumorType = null,
        [Description("An OncoTree document (the JSON of oncotree.mskcc.org/api/tumorTypes/tree) the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type.")] string? oncoTreeJson = null)
    {
        RequireNotNull(evidence, nameof(evidence));
        var resolver = new OncoTreeResolver(oncoTreeJson, nameof(oncoTreeJson));

        var rows = new OncologyAnalyzer.CuratedTherapyEvidence[evidence.Length];
        for (int i = 0; i < rows.Length; i++)
        {
            rows[i] = ToCuratedTherapyEvidence(evidence[i], resolver, nameof(evidence));
        }

        var actionability = OncologyAnalyzer.AssessTumorTypeActionability(
            gene, alteration, rows, resolver.Resolve(tumorType, nameof(tumorType)));

        return new AssessTumorTypeActionabilityResult(
            ToAssessmentItem(actionability.Assessment),
            [.. actionability.Therapies.Select(t => new ResolvedTherapyItem(
                new CuratedTherapyItem(t.Therapy.Drugs), t.Level.ToString(), t.FdaLevel.ToString()))]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AssessDiagnosticImplications(IEnumerable&lt;CuratedImplication&lt;OncoKbDiagnosticLevel&gt;&gt;, OncoTreeTumorType?)</c>:
    /// OncoKB's <c>LevelUtils.getHighestDiagnosticImplicationLevel</c> over Dx3 &lt; Dx2 &lt; Dx1.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="implications">The curated diagnostic implications.</param>
    /// <param name="tumorType">The queried tumour type, or null for every implication.</param>
    /// <param name="oncoTreeJson">An OncoTree document the tumour types are resolved in, or null.</param>
    /// <returns>The highest diagnostic level and the implications that apply.</returns>
    [McpServerTool(Name = "assess_diagnostic_implications", Title = "Oncology — Assess Diagnostic Implications", ReadOnly = true, OpenWorld = false)]
    [Description("The highest OncoKB DIAGNOSTIC level of a variant's curated implications, over the increasing order Dx3 < Dx2 < Dx1, with the implications that apply to the queried tumour type; no curated implication means level None (OncoKB LevelUtils.getHighestDiagnosticImplicationLevel)." + ResearchGrade)]
    public static AssessDiagnosticImplicationsResult AssessDiagnosticImplications(
        [Description("Curated diagnostic implications, each with a Dx level and the tumour types it was curated for.")] CuratedImplicationItem[] implications,
        [Description("The queried OncoTree tumour type; omit to keep every implication.")] OncoTreeTumorTypeItem? tumorType = null,
        [Description("An OncoTree document the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type.")] string? oncoTreeJson = null)
    {
        RequireNotNull(implications, nameof(implications));
        var resolver = new OncoTreeResolver(oncoTreeJson, nameof(oncoTreeJson));

        var rows = new OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbDiagnosticLevel>[implications.Length];
        var byRow = new Dictionary<
            OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbDiagnosticLevel>, CuratedImplicationItem>();
        for (int i = 0; i < rows.Length; i++)
        {
            CuratedImplicationItem item = implications[i];
            RequireNotNull(item, nameof(implications));
            rows[i] = new OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbDiagnosticLevel>(
                ParseEnum<OncologyAnalyzer.OncoKbDiagnosticLevel>(item.Level, nameof(implications)),
                resolver.Resolve(item.TumorTypes, nameof(implications)))
            {
                ExcludedTumorTypes = resolver.Resolve(item.ExcludedTumorTypes, nameof(implications)),
            };
            byRow[rows[i]] = item;
        }

        var assessment = OncologyAnalyzer.AssessDiagnosticImplications(
            rows, resolver.Resolve(tumorType, nameof(tumorType)));

        return new AssessDiagnosticImplicationsResult(
            assessment.HighestLevel.ToString(),
            [.. assessment.Implications.Select(r => byRow[r])]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AssessPrognosticImplications(IEnumerable&lt;CuratedImplication&lt;OncoKbPrognosticLevel&gt;&gt;, OncoTreeTumorType?)</c>:
    /// OncoKB's <c>LevelUtils.getHighestPrognosticImplicationLevel</c> over Px3 &lt; Px2 &lt; Px1.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="implications">The curated prognostic implications.</param>
    /// <param name="tumorType">The queried tumour type, or null for every implication.</param>
    /// <param name="oncoTreeJson">An OncoTree document the tumour types are resolved in, or null.</param>
    /// <returns>The highest prognostic level and the implications that apply.</returns>
    [McpServerTool(Name = "assess_prognostic_implications", Title = "Oncology — Assess Prognostic Implications", ReadOnly = true, OpenWorld = false)]
    [Description("The highest OncoKB PROGNOSTIC level of a variant's curated implications, over the increasing order Px3 < Px2 < Px1, with the implications that apply to the queried tumour type; no curated implication means level None (OncoKB LevelUtils.getHighestPrognosticImplicationLevel)." + ResearchGrade)]
    public static AssessPrognosticImplicationsResult AssessPrognosticImplications(
        [Description("Curated prognostic implications, each with a Px level and the tumour types it was curated for.")] CuratedPrognosticImplicationItem[] implications,
        [Description("The queried OncoTree tumour type; omit to keep every implication.")] OncoTreeTumorTypeItem? tumorType = null,
        [Description("An OncoTree document the tumour types are resolved in by code or name; omit to treat each distinct tumour-type record as its own type.")] string? oncoTreeJson = null)
    {
        RequireNotNull(implications, nameof(implications));
        var resolver = new OncoTreeResolver(oncoTreeJson, nameof(oncoTreeJson));

        var rows = new OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbPrognosticLevel>[implications.Length];
        var byRow = new Dictionary<
            OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbPrognosticLevel>,
            CuratedPrognosticImplicationItem>();
        for (int i = 0; i < rows.Length; i++)
        {
            CuratedPrognosticImplicationItem item = implications[i];
            RequireNotNull(item, nameof(implications));
            rows[i] = new OncologyAnalyzer.CuratedImplication<OncologyAnalyzer.OncoKbPrognosticLevel>(
                ParseEnum<OncologyAnalyzer.OncoKbPrognosticLevel>(item.Level, nameof(implications)),
                resolver.Resolve(item.TumorTypes, nameof(implications)))
            {
                ExcludedTumorTypes = resolver.Resolve(item.ExcludedTumorTypes, nameof(implications)),
            };
            byRow[rows[i]] = item;
        }

        var assessment = OncologyAnalyzer.AssessPrognosticImplications(
            rows, resolver.Resolve(tumorType, nameof(tumorType)));

        return new AssessPrognosticImplicationsResult(
            assessment.HighestLevel.ToString(),
            [.. assessment.Implications.Select(r => byRow[r])]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.AssessSampleActionability(IEnumerable&lt;AnnotatedSampleVariant&gt;)</c>: the
    /// sample-level tallies of oncokb-annotator's <c>AnnotatorCore.process_clinical_data</c>.
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variants">The annotated variants of one sample, one per row.</param>
    /// <returns>The sample's highest levels, tallies and therapies.</returns>
    [McpServerTool(Name = "assess_sample_actionability", Title = "Oncology — Assess Sample Actionability", ReadOnly = true, OpenWorld = false)]
    [Description("Roll a sample's annotated variants up to the oncokb-annotator clinical columns: the highest therapeutic, sensitivity, resistance, diagnostic and prognostic levels, the drugs reported per level, the number of DISTINCT variants with a sensitivity or resistance level, the number of ROWS carrying a diagnostic or prognostic level, and #MUTATIONS, which counts input rows (oncokb-annotator AnnotatorCore.process_clinical_data)." + ResearchGrade)]
    public static AssessSampleActionabilityResult AssessSampleActionability(
        [Description("The annotated variants of one sample, one record per input row.")] AnnotatedSampleVariantItem[] variants)
    {
        RequireNotNull(variants, nameof(variants));

        var rows = new OncologyAnalyzer.AnnotatedSampleVariant[variants.Length];
        for (int i = 0; i < rows.Length; i++)
        {
            AnnotatedSampleVariantItem item = variants[i];
            RequireNotNull(item, nameof(variants));
            var input = ToVariantActionabilityInput(item.Variant, nameof(variants));
            rows[i] = new OncologyAnalyzer.AnnotatedSampleVariant(
                OncologyAnalyzer.AssessActionability([input])[0],
                ParseEnum<OncologyAnalyzer.OncoKbDiagnosticLevel>(item.Diagnostic, nameof(variants)),
                ParseEnum<OncologyAnalyzer.OncoKbPrognosticLevel>(item.Prognostic, nameof(variants)))
            {
                Oncogenicity = ParseEnum(
                    item.Oncogenicity, nameof(variants), OncologyAnalyzer.Oncogenicity.Unknown),
                Pathogenicity = ParseEnum(
                    item.Pathogenicity, nameof(variants), OncologyAnalyzer.GermlinePathogenicity.Unknown),
                VariantName = item.VariantName,
            };
        }

        var sample = OncologyAnalyzer.AssessSampleActionability(rows);
        var therapies = new Dictionary<string, IReadOnlyList<SampleTherapyItem>>(StringComparer.Ordinal);
        foreach ((OncologyAnalyzer.OncoKbLevel level, var drugs) in sample.TherapiesByLevel)
        {
            therapies[level.ToString()] =
                [.. drugs.Select(d => new SampleTherapyItem(d.Drug, d.Variant))];
        }

        return new AssessSampleActionabilityResult(
            sample.HighestLevel.ToString(),
            sample.HighestSensitiveLevel.ToString(),
            sample.HighestResistanceLevel.ToString(),
            sample.HighestDiagnosticLevel.ToString(),
            sample.HighestPrognosticLevel.ToString(),
            therapies,
            sample.SensitiveVariantCount,
            sample.ResistanceVariantCount,
            sample.DiagnosticVariantCount,
            sample.PrognosticVariantCount,
            sample.VariantCount,
            sample.OncogenicVariants,
            sample.GermlinePathogenicVariants,
            sample.ResistanceVariants);
    }

    #endregion

    #region HLA nomenclature and allele loss (ONCO-HLA-001)

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ParseHlaAllele(string)</c>
    /// (<c>OncologyAnalyzer.ClinicalMisc.cs</c>): the WHO HLA nomenclature grammar
    /// <c>HLA-&lt;Gene&gt;*F1:F2[:F3[:F4]][suffix]</c> (hla.alleles.org "Naming Alleles";
    /// Marsh et al. 2010, Tissue Antigens 75(4):291-455).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alleleName">The allele name to parse.</param>
    /// <returns>The gene, the fields and the expression suffix.</returns>
    [McpServerTool(Name = "parse_hla_allele", Title = "Oncology — Parse HLA Allele", ReadOnly = true, OpenWorld = false)]
    [Description("Parse an IPD-IMGT/HLA allele name into its gene, its two to four colon-separated fields and its expression-status suffix (N null, L low, S secreted, C cytoplasm, A aberrant, Q questionable). Every field carries at least two digits and a leading zero only pads 1-9; the HLA- prefix may be left out for the genes of the database, whose release files write A*02:01, and the returned name always carries it (hla.alleles.org 'Naming Alleles'; Marsh et al. 2010, Tissue Antigens 75(4):291-455). Membership of the name in the database is not checked." + ResearchGrade)]
    public static ParseHlaAlleleResult ParseHlaAllele(
        [Description("The allele name, e.g. HLA-A*02:01 or HLA-A*24:02:01:02L.")] string alleleName)
    {
        OncologyAnalyzer.HlaAllele allele = OncologyAnalyzer.ParseHlaAllele(alleleName);

        return new ParseHlaAlleleResult(
            allele.Name, allele.Gene, allele.Fields, allele.Suffix.ToString(),
            allele.AlleleGroup, allele.Protein);
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.ParseHlaAlleleGroup(string)</c>: the WHO P and G group codes
    /// (hla.alleles.org "P Groups", "G Groups"; Marsh et al. 2010). The library's documented
    /// <see cref="FormatException"/> is reported as an argument error, as the tool contract requires
    /// (MCP-ONCO-001 TestSpec INV-4).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="groupName">The group code to parse.</param>
    /// <returns>The gene, the fields and the group kind.</returns>
    [McpServerTool(Name = "parse_hla_allele_group", Title = "Oncology — Parse HLA Allele Group", ReadOnly = true, OpenWorld = false)]
    [Description("Parse a WHO HLA allele-GROUP code: an upper-case P after exactly two fields (alleles with identical antigen-recognition-domain protein sequences) or an upper-case G after exactly three (identical ARD nucleotide sequences). A plain allele name, an expression suffix and a lower-case letter are not group codes (hla.alleles.org 'P Groups', 'G Groups'; Marsh et al. 2010)." + ResearchGrade)]
    public static ParseHlaAlleleGroupResult ParseHlaAlleleGroup(
        [Description("The group code, e.g. HLA-A*01:01P or HLA-A*01:01:01G.")] string groupName)
    {
        OncologyAnalyzer.HlaAlleleGroup group;
        try
        {
            group = OncologyAnalyzer.ParseHlaAlleleGroup(groupName);
        }
        catch (FormatException exception)
        {
            // INV-4: a malformed group code is invalid input, so it is surfaced as an argument error with the
            // library's own message, not as a format error.
            throw new ArgumentException(exception.Message, nameof(groupName), exception);
        }

        return new ParseHlaAlleleGroupResult(
            group.Name, group.Gene, group.Fields, group.Kind.ToString());
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.DetectHlaLoh(HlaAlleleCopyNumber)</c>: LOHHLA's LOH rule, an allele
    /// copy number below 0.5 with a significant allelic imbalance (p &lt; 0.01), both strict
    /// (McGranahan et al. 2017, Cell 171(6):1259-1271).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alleleCopyNumber">The allele pair with its copy numbers and imbalance p value.</param>
    /// <returns>The LOH call, the lost allele and the imbalance significance.</returns>
    [McpServerTool(Name = "detect_hla_loh", Title = "Oncology — Detect HLA LOH", ReadOnly = true, OpenWorld = false)]
    [Description("LOHHLA's HLA loss-of-heterozygosity call: exactly one allele at copy number < 0.5 with an allelic-imbalance p value < 0.01, both thresholds strict, so copy-number noise alone cannot over-call the locus; both alleles below 0.5 is a homozygous deletion rather than allele-specific LOH. A raw LOHHLA copy number may be negative (McGranahan et al. 2017, Cell 171(6):1259-1271)." + ResearchGrade)]
    public static DetectHlaLohResult DetectHlaLoh(
        [Description("The two alleles with their copy numbers and the allelic-imbalance p value in [0, 1].")] HlaAlleleCopyNumberItem alleleCopyNumber)
    {
        RequireNotNull(alleleCopyNumber, nameof(alleleCopyNumber));

        return ToHlaLohResult(OncologyAnalyzer.DetectHlaLoh(new OncologyAnalyzer.HlaAlleleCopyNumber(
            alleleCopyNumber.Allele1,
            alleleCopyNumber.Allele1CopyNumber,
            alleleCopyNumber.Allele2,
            alleleCopyNumber.Allele2CopyNumber,
            alleleCopyNumber.AllelicImbalancePValue)));
    }

    /// <summary>
    /// Delegates to <c>OncologyAnalyzer.FindHlaMismatchSites(AlignmentResult)</c>: LOHHLA step 3,
    /// <c>getMisMatchPositionsPairwiseAlignment</c> (McGranahan et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="alignment">The pairwise alignment of the two allele sequences.</param>
    /// <returns>The differing columns as 1-based positions in both sequences.</returns>
    [McpServerTool(Name = "find_hla_mismatch_sites", Title = "Oncology — Find HLA Mismatch Sites", ReadOnly = true, OpenWorld = false)]
    [Description("The positions at which two aligned HLA allele sequences differ, as 1-based positions in each FULL input sequence, so a local alignment's start offsets are added. Gap columns are not mismatch sites, and two identical alleles yield none, which is the homozygous case LOHHLA cannot assess (LOHHLA step 3, getMisMatchPositionsPairwiseAlignment; McGranahan et al. 2017)." + ResearchGrade)]
    public static FindHlaMismatchSitesResult FindHlaMismatchSites(
        [Description("The pairwise alignment: two equally long aligned rows with the alignment's start and end positions.")] AlignmentResultItem alignment)
    {
        RequireNotNull(alignment, nameof(alignment));
        var library = new AlignmentResult(
            alignment.AlignedSequence1,
            alignment.AlignedSequence2,
            alignment.Score,
            ParseEnum<AlignmentType>(alignment.AlignmentType, nameof(alignment)),
            alignment.StartPosition1,
            alignment.StartPosition2,
            alignment.EndPosition1,
            alignment.EndPosition2);

        return new FindHlaMismatchSitesResult(
            [.. OncologyAnalyzer.FindHlaMismatchSites(library)
                .Select(s => new HlaMismatchSiteItem(s.Position1, s.Position2))]);
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CountHlaUniqueReads(IEnumerable&lt;HlaReadSpan&gt;, IEnumerable&lt;int&gt;)</c>:
    /// LOHHLA step 4, <c>bedtools intersect -loj</c> followed by the first row of every read name
    /// (McGranahan et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="reads">The read spans over the allele.</param>
    /// <param name="mismatchPositions">The 1-based mismatch positions of that allele.</param>
    /// <returns>Reads assigned to each distinct mismatch position.</returns>
    [McpServerTool(Name = "count_hla_unique_reads", Title = "Oncology — Count HLA Unique Reads", ReadOnly = true, OpenWorld = false)]
    [Description("Count the reads supporting each mismatch position of an HLA allele: a read that covers several mismatch positions is counted only at the FIRST of them, so no read is counted twice, and a position covered by no read is reported with a count of 0 rather than left out (LOHHLA step 4, bedtools intersect -loj; McGranahan et al. 2017)." + ResearchGrade)]
    public static CountHlaUniqueReadsResult CountHlaUniqueReads(
        [Description("The read spans: a read name and its 1-based first and last covered position.")] HlaReadSpanItem[] reads,
        [Description("The 1-based mismatch positions of the allele; repetitions are ignored.")] int[] mismatchPositions)
    {
        RequireNotNull(reads, nameof(reads));
        RequireNotNull(mismatchPositions, nameof(mismatchPositions));

        var spans = new OncologyAnalyzer.HlaReadSpan[reads.Length];
        for (int i = 0; i < spans.Length; i++)
        {
            HlaReadSpanItem read = reads[i];
            RequireNotNull(read, nameof(reads));

            // The read name is the key the counting de-duplicates by, so a blank name is invalid input.
            RequireSymbol(read.Name, nameof(reads));
            spans[i] = new OncologyAnalyzer.HlaReadSpan(read.Name, read.Start, read.End);
        }

        return new CountHlaUniqueReadsResult(
            OncologyAnalyzer.CountHlaUniqueReads(spans, mismatchPositions));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.EstimateHlaAlleleLoss(HlaAlleleCoverage, HlaAlleleCoverage, IReadOnlyList&lt;HlaMismatchSite&gt;, HlaAlleleLossOptions?)</c>:
    /// the LOHHLA allele copy numbers, imbalance tests and LOH call (McGranahan et al. 2017).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="allele1">Coverage of the first allele.</param>
    /// <param name="allele2">Coverage of the second allele.</param>
    /// <param name="mismatchSites">The mismatch sites that tell the two alleles apart.</param>
    /// <param name="tumorPurity">Tumour purity; given together with the ploidy.</param>
    /// <param name="tumorPloidy">Tumour ploidy; given together with the purity.</param>
    /// <param name="librarySizeFactor">LOHHLA library-size normalisation factor.</param>
    /// <param name="minimumNormalDepth">Smallest normal depth a position must exceed.</param>
    /// <param name="binSize">Size of the LOHHLA coverage bins.</param>
    /// <param name="binSummary">How a bin summarises its mismatch sites.</param>
    /// <param name="hasMatchedNormal">Whether a matched normal was sequenced.</param>
    /// <returns>The copy numbers, p values and LOH call of the locus.</returns>
    [McpServerTool(Name = "estimate_hla_allele_loss", Title = "Oncology — Estimate HLA Allele Loss", ReadOnly = true, OpenWorld = false)]
    [Description("LOHHLA's allele-specific HLA copy numbers and allelic-imbalance tests from the per-position tumour and normal depths of the two alleles: four copy-number estimates per allele (binned or per site, with or without the BAF) with their 95 % t intervals, the paired and unpaired p values, and the LOH call. Without purity and ploidy only the imbalance is tested. A locus LOHHLA cannot assess is reported with the reason, and constant coverage gives no p value at all, because R's t.test gives none (McGranahan et al. 2017, Cell 171(6):1259-1271)." + ResearchGrade)]
    public static EstimateHlaAlleleLossResult EstimateHlaAlleleLoss(
        [Description("Coverage of the first allele: one tumour and normal depth per covered position.")] HlaAlleleCoverageItem allele1,
        [Description("Coverage of the second allele: one tumour and normal depth per covered position.")] HlaAlleleCoverageItem allele2,
        [Description("The mismatch sites that tell the two alleles apart, as 1-based positions in each allele.")] HlaMismatchSiteItem[] mismatchSites,
        [Description("Tumour purity in (0, 1]; must be given together with the ploidy, omit both to test the imbalance only.")] double? tumorPurity = null,
        [Description("Tumour ploidy (> 0); must be given together with the purity.")] double? tumorPloidy = null,
        [Description("LOHHLA library-size normalisation factor (> 0; default 1).")] double librarySizeFactor = 1.0,
        [Description("Smallest normal depth a position must EXCEED to be used (>= 0; LOHHLA's default is 30).")] int minimumNormalDepth = OncologyAnalyzer.HlaDefaultMinimumNormalDepth,
        [Description("Size of the LOHHLA coverage bins (> 0; default 150).")] int binSize = OncologyAnalyzer.HlaDefaultBinSize,
        [Description("How a bin summarises its mismatch sites, case-insensitive: FirstSite (default) or SiteMedian.")] string? binSummary = null,
        [Description("Whether a matched normal was sequenced; false gives every position the smallest passing depth.")] bool hasMatchedNormal = true)
    {
        RequireNotNull(allele1, nameof(allele1));
        RequireNotNull(allele2, nameof(allele2));
        RequireNotNull(mismatchSites, nameof(mismatchSites));

        var options = new OncologyAnalyzer.HlaAlleleLossOptions
        {
            TumorPurity = tumorPurity,
            TumorPloidy = tumorPloidy,
            LibrarySizeFactor = librarySizeFactor,
            MinimumNormalDepth = minimumNormalDepth,
            BinSize = binSize,
            BinSummary = ParseEnum(
                binSummary, nameof(binSummary), OncologyAnalyzer.HlaBinSummary.FirstSite),
            HasMatchedNormal = hasMatchedNormal,
        };

        OncologyAnalyzer.HlaAlleleLossEstimate estimate = OncologyAnalyzer.EstimateHlaAlleleLoss(
            ToHlaAlleleCoverage(allele1, nameof(allele1)),
            ToHlaAlleleCoverage(allele2, nameof(allele2)),
            [.. mismatchSites.Select(s =>
            {
                RequireNotNull(s, nameof(mismatchSites));
                return new OncologyAnalyzer.HlaMismatchSite(s.Position1, s.Position2);
            })],
            options);

        return new EstimateHlaAlleleLossResult(
            estimate.Assessment.ToString(),
            estimate.Warnings.ToString(),
            estimate.CoveredMismatchSites,
            NullIfNotFinite(estimate.SupportingSitePercent),
            NullIfNotFinite(estimate.Allele1MedianLogR),
            NullIfNotFinite(estimate.Allele2MedianLogR),
            estimate.LowerCoverageAllele.ToString(),
            ToCopyNumberEstimatesItem(estimate.Allele1CopyNumbers),
            ToCopyNumberEstimatesItem(estimate.Allele2CopyNumbers),
            NullIfNotFinite(estimate.AllelicImbalancePValue),
            NullIfNotFinite(estimate.UnpairedPValue),
            NullIfNotFinite(estimate.AllReadsPairedPValue),
            NullIfNotFinite(estimate.AllReadsUnpairedPValue),
            estimate.Loh is { } loh ? ToHlaLohResult(loh) : null);
    }

    #endregion

    #region Complex rearrangements (ONCO-SV-001)

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.CountCopyNumberStateOscillations(IReadOnlyList&lt;int&gt;)</c>
    /// (<c>OncologyAnalyzer.ClinicalMisc.cs</c>): the copy-number state transitions of the chromothripsis
    /// screen (Magrangeas et al. 2011, Blood 118(3):675-678).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="segmentCopyNumbers">Total copy number per segment in genome order.</param>
    /// <returns>The number of transitions between adjacent segments.</returns>
    [McpServerTool(Name = "count_copy_number_state_oscillations", Title = "Oncology — Count Copy-Number State Oscillations", ReadOnly = true, OpenWorld = false)]
    [Description("Count the copy-number state transitions of a segment profile, i.e. how often the total copy number differs between adjacent segments: 11 segments alternating 2/1 give 10, a flat profile 0, and a monotone rise one per step (Magrangeas et al. 2011, Blood 118(3):675-678)." + ResearchGrade)]
    public static CountCopyNumberStateOscillationsResult CountCopyNumberStateOscillations(
        [Description("Total copy number per segment in genome order (>= 0).")] int[] segmentCopyNumbers)
    {
        RequireNotNull(segmentCopyNumbers, nameof(segmentCopyNumbers));
        RequireNonNegativeValues(segmentCopyNumbers, nameof(segmentCopyNumbers));

        return new CountCopyNumberStateOscillationsResult(
            OncologyAnalyzer.CountCopyNumberStateOscillations(segmentCopyNumbers));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.TestBreakpointClustering(IReadOnlyList&lt;long&gt;)</c>: criterion A of the
    /// chromothripsis criteria, the over-dispersion of the breakpoint gaps against the exponential null
    /// (Korbel &amp; Campbell 2013, Cell 152(6):1226-1236).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="breakpointPositions">The breakpoint positions.</param>
    /// <returns>The gap statistics and the clustering call.</returns>
    [McpServerTool(Name = "test_breakpoint_clustering", Title = "Oncology — Test Breakpoint Clustering", ReadOnly = true, OpenWorld = false)]
    [Description("Criterion A of the chromothripsis criteria: the distances between adjacent breakpoints are compared with the exponential null of random spacing, whose coefficient of variation is 1. Over-dispersed gaps - a tight cluster with a distant outlier - give a coefficient above 1 and a clustered call, while regular spacing gives 0 (Korbel & Campbell 2013, Cell 152(6):1226-1236)." + ResearchGrade)]
    public static TestBreakpointClusteringResult TestBreakpointClustering(
        [Description("Breakpoint positions in base pairs (>= 0); at least three, because two gaps are needed for a coefficient of variation.")] long[] breakpointPositions)
    {
        RequireNotNull(breakpointPositions, nameof(breakpointPositions));
        if (breakpointPositions.Length < 3)
        {
            throw new ArgumentException(
                "At least three breakpoints are required: a coefficient of variation needs two gaps.",
                nameof(breakpointPositions));
        }

        foreach (long position in breakpointPositions)
        {
            if (position < 0)
            {
                throw new ArgumentException(
                    $"A genomic position is non-negative (got {position}).", nameof(breakpointPositions));
            }
        }

        OncologyAnalyzer.BreakpointClusteringResult result =
            OncologyAnalyzer.TestBreakpointClustering(breakpointPositions);

        return new TestBreakpointClusteringResult(
            result.BreakpointCount,
            result.MeanGap,
            result.CoefficientOfVariation,
            result.IsClustered,
            NullIfNotFinite(result.PValue));
    }

    /// <summary>
    /// Delegates to
    /// <c>OncologyAnalyzer.ClassifyComplexRearrangement(ComplexRearrangementInput)</c>: the first-pass
    /// chromothripsis screen (Magrangeas et al. 2011, Blood 118(3):675-678; Korbel &amp; Campbell 2013,
    /// Cell 152(6):1226-1236; Cortes-Ciriano et al. 2020, Nature Genetics 52(3):331-341).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="input">The segment copy numbers and the structural-variant burden.</param>
    /// <returns>The rearrangement type, its confidence and the screen's statistics.</returns>
    [McpServerTool(Name = "classify_complex_rearrangement", Title = "Oncology — Classify Complex Rearrangement", ReadOnly = true, OpenWorld = false)]
    [Description("First-pass chromothripsis screen of a segment profile: a region is called chromothripsis when it oscillates between two or three copy-number states at least ten times, the oscillation runs over enough adjacent segments, and the structural-variant burden reaches the focal minimum of six; the confidence follows the length of that run (Magrangeas et al. 2011, Blood 118(3):675-678; Korbel & Campbell 2013, Cell 152(6):1226-1236; Cortes-Ciriano et al. 2020, Nature Genetics 52(3):331-341)." + ResearchGrade)]
    public static ClassifyComplexRearrangementResult ClassifyComplexRearrangement(
        [Description("The segment copy numbers in genome order and the number of structural variants in the region.")] ComplexRearrangementInputItem input)
    {
        RequireNotNull(input, nameof(input));
        RequireNotNull(input.SegmentCopyNumbers, nameof(input));
        RequireNonNegativeValues(input.SegmentCopyNumbers, nameof(input));
        RequireNonNegative(input.StructuralVariantCount, nameof(input));

        OncologyAnalyzer.ComplexRearrangementResult result = OncologyAnalyzer.ClassifyComplexRearrangement(
            new OncologyAnalyzer.ComplexRearrangementInput(
                input.SegmentCopyNumbers, input.StructuralVariantCount));

        return new ClassifyComplexRearrangementResult(
            result.Type.ToString(),
            result.Confidence.ToString(),
            result.OscillationCount,
            result.OscillatingSegmentCount,
            result.DistinctStateCount,
            result.StructuralVariantCount);
    }

    #endregion

    #region Argument shaping

    /// <summary>
    /// Resolves the tumour-type records of one call to <see cref="OncoTreeTumorType"/> instances. OncoTree
    /// tumour types are compared by reference, so every record that denotes the same tumour type must map to
    /// the same instance within a call (OncoTree; MCP-ONCO-001 Evidence OQ-5). With an OncoTree document the
    /// records are looked up in it by code or name; without one each distinct record becomes a detached
    /// tumour type of an empty tree.
    /// </summary>
    private sealed class OncoTreeResolver
    {
        private readonly OncoTree _tree;
        private readonly bool _fromDocument;
        private readonly Dictionary<OncoTreeTumorTypeItem, OncoTreeTumorType> _resolved = [];

        public OncoTreeResolver(string? oncoTreeJson, string parameterName)
        {
            _fromDocument = !string.IsNullOrWhiteSpace(oncoTreeJson);
            try
            {
                _tree = OncoTree.Parse(_fromDocument ? oncoTreeJson! : "[]");
            }
            catch (FormatException exception)
            {
                throw new ArgumentException(exception.Message, parameterName, exception);
            }
        }

        public OncoTreeTumorType? Resolve(OncoTreeTumorTypeItem? item, string parameterName)
        {
            if (item is null)
            {
                return null;
            }

            if (_resolved.TryGetValue(item, out OncoTreeTumorType? type))
            {
                return type;
            }

            RequireSymbol(item.MainType, parameterName);
            if (_fromDocument)
            {
                string name = item.Code ?? item.Subtype ?? item.MainType;
                type = _tree.FindByName(name)
                    ?? throw new ArgumentException(
                        $"Tumour type '{name}' is not in the OncoTree document.", parameterName);
            }
            else
            {
                type = new OncoTreeTumorType(
                    _tree, item.Code, item.Subtype, item.MainType, item.Tissue, level: 2,
                    ParseEnum<TumorForm>(item.Form, parameterName));
            }

            _resolved.Add(item, type);
            return type;
        }

        public IReadOnlyList<OncoTreeTumorType> Resolve(
            IReadOnlyList<OncoTreeTumorTypeItem>? items, string parameterName)
        {
            if (items is null)
            {
                return [];
            }

            var types = new OncoTreeTumorType[items.Count];
            for (int i = 0; i < types.Length; i++)
            {
                RequireNotNull(items[i], parameterName);
                types[i] = Resolve(items[i], parameterName)!;
            }

            return types;
        }
    }

    private static OncologyAnalyzer.VariantActionabilityInput ToVariantActionabilityInput(
        VariantActionabilityInputItem variant, string parameterName)
    {
        RequireNotNull(variant, parameterName);
        RequireSymbol(variant.Gene, parameterName);
        RequireNotNull(variant.Associations, parameterName);

        var associations = new OncologyAnalyzer.TherapyAssociation[variant.Associations.Count];
        for (int i = 0; i < associations.Length; i++)
        {
            TherapyAssociationItem association = variant.Associations[i];
            RequireNotNull(association, parameterName);
            associations[i] = new OncologyAnalyzer.TherapyAssociation(
                association.Drug,
                ParseEnum<OncologyAnalyzer.OncoKbLevel>(association.Level, parameterName));
        }

        return new OncologyAnalyzer.VariantActionabilityInput(
            variant.Gene, variant.ProteinChange, associations);
    }

    private static OncologyAnalyzer.CuratedTherapyEvidence ToCuratedTherapyEvidence(
        CuratedTherapyEvidenceItem row, OncoTreeResolver resolver, string parameterName)
    {
        RequireNotNull(row, parameterName);
        RequireNotNull(row.Therapies, parameterName);

        var therapies = new OncologyAnalyzer.CuratedTherapy[row.Therapies.Count];
        for (int i = 0; i < therapies.Length; i++)
        {
            CuratedTherapyItem therapy = row.Therapies[i];
            RequireNotNull(therapy, parameterName);
            RequireNotNull(therapy.Drugs, parameterName);
            therapies[i] = new OncologyAnalyzer.CuratedTherapy([.. therapy.Drugs]);
        }

        return new OncologyAnalyzer.CuratedTherapyEvidence(
            ParseEnum<OncologyAnalyzer.OncoKbLevel>(row.Level, parameterName),
            resolver.Resolve(row.TumorTypes, parameterName),
            therapies)
        {
            ExcludedTumorTypes = resolver.Resolve(row.ExcludedTumorTypes, parameterName),
            SolidPropagationLevel = row.SolidPropagationLevel is null
                ? null
                : ParseEnum<OncologyAnalyzer.OncoKbLevel>(row.SolidPropagationLevel, parameterName),
            LiquidPropagationLevel = row.LiquidPropagationLevel is null
                ? null
                : ParseEnum<OncologyAnalyzer.OncoKbLevel>(row.LiquidPropagationLevel, parameterName),
            Alterations = row.Alterations ?? [],
            BroaderAlterations = row.BroaderAlterations ?? [],
        };
    }

    private static OncologyAnalyzer.HlaAlleleCoverage ToHlaAlleleCoverage(
        HlaAlleleCoverageItem coverage, string parameterName)
    {
        RequireNotNull(coverage.Depths, parameterName);
        RequireNotNull(coverage.UniqueReadDepths, parameterName);

        return new OncologyAnalyzer.HlaAlleleCoverage(
            coverage.Allele,
            [.. coverage.Depths.Select(d => ToPositionDepth(d, parameterName))],
            [.. coverage.UniqueReadDepths.Select(d => ToPositionDepth(d, parameterName))]);
    }

    private static OncologyAnalyzer.HlaPositionDepth ToPositionDepth(
        HlaPositionDepthItem depth, string parameterName)
    {
        RequireNotNull(depth, parameterName);
        return new OncologyAnalyzer.HlaPositionDepth(depth.Position, depth.TumorDepth, depth.NormalDepth);
    }

    private static void RequireNonNegativeValues(IReadOnlyList<int> values, string parameterName)
    {
        for (int i = 0; i < values.Count; i++)
        {
            RequireNonNegative(values[i], parameterName);
        }
    }

    #endregion

    #region Result shaping

    private static ActionabilityAssessmentItem ToAssessmentItem(
        OncologyAnalyzer.ActionabilityAssessment assessment)
        => new(
            assessment.Variant.Gene,
            assessment.Variant.ProteinChange,
            [.. assessment.Variant.Associations.Select(
                a => new TherapyAssociationItem(a.Drug, a.Level.ToString()))],
            assessment.HighestSensitiveLevel.ToString(),
            assessment.HighestResistanceLevel.ToString(),
            assessment.HighestCombinedLevel.ToString(),
            assessment.IsActionable);

    private static DetectHlaLohResult ToHlaLohResult(in OncologyAnalyzer.HlaLohResult result)
        => new(result.IsLoh, result.LostAllele.ToString(), result.AllelicImbalanceSignificant);

    private static HlaAlleleCopyNumberEstimatesItem ToCopyNumberEstimatesItem(
        in OncologyAnalyzer.HlaAlleleCopyNumberEstimates estimates)
        => new(
            ToCopyNumberEstimateItem(estimates.BinnedWithBaf),
            ToCopyNumberEstimateItem(estimates.BinnedWithoutBaf),
            ToCopyNumberEstimateItem(estimates.PerSiteWithBaf),
            ToCopyNumberEstimateItem(estimates.PerSiteWithoutBaf));

    private static HlaCopyNumberEstimateItem? ToCopyNumberEstimateItem(
        OncologyAnalyzer.HlaCopyNumberEstimate? estimate)
        => estimate is { } value
            ? new HlaCopyNumberEstimateItem(
                value.CopyNumber, NullIfNotFinite(value.Lower), NullIfNotFinite(value.Upper))
            : null;

    #endregion
}
