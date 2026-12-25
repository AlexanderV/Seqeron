using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using System.Text;
using System.Globalization;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Provides variant annotation and effect prediction algorithms.
/// Includes VEP-like annotation, pathogenicity prediction, and functional impact assessment.
/// </summary>
public static partial class VariantAnnotator
{
    #region Enums

    /// <summary>
    /// Types of genetic variants.
    /// </summary>
    public enum VariantType
    {
        SNV,           // Single nucleotide variant
        Insertion,
        Deletion,
        MNV,           // Multi-nucleotide variant
        Complex,
        Indel
    }

    /// <summary>
    /// Variant consequence types (VEP-like).
    /// </summary>
    public enum ConsequenceType
    {
        // High impact
        TranscriptAblation,
        SpliceAcceptorVariant,
        SpliceDonorVariant,
        StopGained,
        FrameshiftVariant,
        StopLost,
        StartLost,
        TranscriptAmplification,

        // Moderate impact
        InframeInsertion,
        InframeDeletion,
        MissenseVariant,
        ProteinAlteringVariant,

        // Low impact
        SpliceRegionVariant,
        IncompleteTerminalCodonVariant,
        StartRetained,
        StopRetained,
        SynonymousVariant,

        // Modifier
        CodingSequenceVariant,
        MatureMirnaVariant,
        FivePrimeUtrVariant,
        ThreePrimeUtrVariant,
        NonCodingTranscriptExonVariant,
        IntronVariant,
        NmdTranscriptVariant,
        NonCodingTranscriptVariant,
        UpstreamGeneVariant,
        DownstreamGeneVariant,
        TfbsAblation,
        TfbsAmplification,
        TfBindingSiteVariant,
        RegulatoryRegionAblation,
        RegulatoryRegionAmplification,
        FeatureElongation,
        RegulatoryRegionVariant,
        FeatureTruncation,
        IntergenicVariant,

        // Appended (numeric values above are unchanged).
        SpliceDonor5thBaseVariant,
        SpliceDonorRegionVariant,
        SplicePolypyrimidineTractVariant,
        CodingTranscriptVariant,
        SequenceVariant
    }

    /// <summary>
    /// Impact severity levels.
    /// </summary>
    public enum ImpactLevel
    {
        High,
        Moderate,
        Low,
        Modifier
    }

    /// <summary>
    /// Pathogenicity classification.
    /// </summary>
    public enum PathogenicityClass
    {
        Pathogenic,
        LikelyPathogenic,
        UncertainSignificance,
        LikelyBenign,
        Benign
    }

    /// <summary>
    /// Result of a well-established in vitro or in vivo functional study, the input of ACMG/AMP 2015 PS3 / BS3
    /// (Richards et al., Genet. Med. 17:405; Brnich et al. 2019, Genome Med. 12:3).
    /// </summary>
    public enum FunctionalStudyOutcome
    {
        /// <summary>Supportive of a damaging effect on the gene or gene product (PS3).</summary>
        Damaging,
        /// <summary>No damaging effect on protein function or splicing (BS3).</summary>
        NoDamagingEffect,
        /// <summary>Indeterminate or conflicting readout: no criterion.</summary>
        Inconclusive
    }

    /// <summary>
    /// Strength at which a criterion is applied (Richards et al. 2015; modified per assay as in Brnich et al.
    /// 2019), with the points of Tavtigian et al. 2020: supporting 1, moderate 2, strong 4, very strong 8.
    /// </summary>
    public enum EvidenceStrength
    {
        Supporting,
        Moderate,
        Strong,
        VeryStrong
    }

    #endregion

    #region Records

    /// <summary>
    /// Functional evidence for one variant, as judged by the curator: whether the assay is well established and
    /// which strength it supports (Brnich et al. 2019) are decided outside this library.
    /// </summary>
    /// <param name="Outcome">What the study showed.</param>
    /// <param name="Strength">Strength of PS3 / BS3; Strong is the Richards et al. 2015 default.</param>
    /// <param name="Source">Assay or citation, copied into the evidence criterion.</param>
    public sealed record FunctionalEvidence(
        FunctionalStudyOutcome Outcome,
        EvidenceStrength Strength = EvidenceStrength.Strong,
        string? Source = null);

    /// <summary>
    /// Represents a genetic variant.
    /// </summary>
    public readonly record struct Variant(
        string Chromosome,
        int Position,
        string Reference,
        string Alternate,
        VariantType Type,
        double? Quality = null,
        string? Id = null);

    /// <summary>
    /// Transcript information for annotation. Coordinates are 1-based, closed, on the forward strand;
    /// <c>CdsStart</c> / <c>CdsEnd</c> are the genomically lowest / highest coding bases (stop codon included)
    /// and must both lie in exons, or both be null for a non-coding transcript.
    /// </summary>
    public readonly record struct Transcript(
        string TranscriptId,
        string GeneId,
        string GeneName,
        string Chromosome,
        int Start,
        int End,
        char Strand,
        IReadOnlyList<(int Start, int End)> Exons,
        IReadOnlyList<(int Start, int End)> CodingExons,
        int? CdsStart,
        int? CdsEnd)
    {
        /// <summary>
        /// GFF3 / GTF phase (column 8) of the first CDS segment in transcript order: the number of bases (0, 1 or 2)
        /// to skip to reach the first complete codon. It is non-zero only for a CDS with an incomplete 5' end
        /// (GENCODE <c>cds_start_NF</c>). As Ensembl and VEP do, the CDS is then padded on the 5' side with
        /// <c>(3 − phase) % 3</c> N, so the first codon translates to X and CDS / protein positions count the padding.
        /// </summary>
        public int CdsPhase { get; init; }

        /// <summary>The start codon of the CDS is not annotated (Ensembl attribute <c>cds_start_NF</c>):
        /// <c>start_lost</c> and <c>start_retained_variant</c> are not called.</summary>
        public bool CdsStartNotFound { get; init; }

        /// <summary>The stop codon of the CDS is not annotated (Ensembl attribute <c>cds_end_NF</c>): the last bases
        /// of the CDS are not treated as a stop codon.</summary>
        public bool CdsEndNotFound { get; init; }

        /// <summary>
        /// Ensembl / GENCODE transcript biotype (GFF3 <c>biotype</c> or <c>transcript_type</c>). Null: a transcript
        /// with a CDS is <c>protein_coding</c>, one without is non-coding.
        /// <c>nonsense_mediated_decay</c> adds <c>NMD_transcript_variant</c>; <c>miRNA</c> enables
        /// <c>mature_miRNA_variant</c>; <c>non_coding_transcript(_exon)_variant</c> are never called for
        /// <c>protein_coding</c>, and <c>coding_transcript_variant</c> only for it (ensembl-variation).
        /// </summary>
        public string? Biotype { get; init; }

        /// <summary>Genomic closed intervals of the mature miRNA(s) of a <c>miRNA</c> transcript.</summary>
        public IReadOnlyList<(int Start, int End)>? MatureMirnaRegions { get; init; }
    }

    /// <summary>
    /// Forward-strand reference of one chromosome: <c>Sequence[0]</c> is genomic position <c>Start</c> (1-based).
    /// </summary>
    public readonly record struct ReferenceWindow(string Sequence, int Start = 1);

    /// <summary>
    /// Variant annotation result.
    /// </summary>
    public readonly record struct VariantAnnotation(
        Variant Variant,
        string TranscriptId,
        string GeneId,
        string GeneName,
        ConsequenceType Consequence,
        ImpactLevel Impact,
        string? CodonChange,
        string? AminoAcidChange,
        int? ProteinPosition,
        int? CdsPosition,
        double? SiftScore,
        double? PolyphenScore,
        double? CaddScore,
        string? ExistingVariation,
        IReadOnlyDictionary<string, double>? PopulationFrequencies)
    {
        private readonly ulong _terms;

        /// <summary>
        /// All consequence terms of this variant–transcript pair, most severe first (VEP's <c>Consequence</c>
        /// column). <see cref="Consequence"/> is the first of them.
        /// </summary>
        public IReadOnlyList<ConsequenceType> Consequences
        {
            get => DecodeTerms(_terms, Consequence);
            init => _terms = EncodeTerms(value);
        }
    }

    /// <summary>
    /// Pathogenicity prediction result.
    /// </summary>
    /// <remarks>
    /// <c>IsActionable</c> is true exactly for Pathogenic and Likely pathogenic: in ACMG/AMP 2015 (Richards et al.,
    /// Genet. Med. 17:405) a variant of uncertain significance should not be used in clinical decision making. It
    /// does not state that a treatment or surveillance guideline exists for the gene.
    /// </remarks>
    public readonly record struct PathogenicityPrediction(
        Variant Variant,
        PathogenicityClass Classification,
        double ConfidenceScore,
        IReadOnlyList<string> EvidenceCriteria,
        double? ClinicalSignificance,
        bool IsActionable);

    /// <summary>
    /// Conservation score result.
    /// </summary>
    public readonly record struct ConservationScore(
        string Chromosome,
        int Position,
        double PhyloP,
        double PhastCons,
        double Gerp,
        int ConservedSpeciesCount);

    /// <summary>
    /// Regulatory annotation.
    /// </summary>
    public readonly record struct RegulatoryAnnotation(
        string Chromosome,
        int Start,
        int End,
        string FeatureType,
        string? CellType,
        double? Score,
        IReadOnlyList<string> TranscriptionFactors)
    {
        /// <summary>Ensembl VEP terms of the variant against this feature, most severe first.</summary>
        public IReadOnlyList<ConsequenceType> Consequences { get; init; } = [];
    }

    #endregion

    #region Variant Classification

    /// <summary>
    /// Classifies variant type from reference and alternate alleles. <c>"-"</c> denotes an empty allele
    /// (as in VEP and <c>VariantCaller</c>): insertion when the reference is empty, deletion when the
    /// alternate is. A null or empty string is not an allele and yields <see cref="VariantType.Complex"/>.
    /// </summary>
    public static VariantType ClassifyVariant(string reference, string alternate)
    {
        if (string.IsNullOrEmpty(reference) || string.IsNullOrEmpty(alternate))
            return VariantType.Complex;

        reference = NormalizeAllele(reference.ToUpperInvariant());
        alternate = NormalizeAllele(alternate.ToUpperInvariant());

        if (reference.Length == 0)
            return alternate.Length == 0 ? VariantType.Complex : VariantType.Insertion;
        if (alternate.Length == 0)
            return VariantType.Deletion;

        if (reference.Length == alternate.Length)
            return reference.Length > 1 ? VariantType.MNV : VariantType.SNV;

        if (reference.Length > alternate.Length)
        {
            // Check if it's a pure deletion
            if (alternate.Length == 1 && reference.StartsWith(alternate, StringComparison.Ordinal))
                return VariantType.Deletion;
            return VariantType.Indel;
        }

        // alternate.Length > reference.Length
        if (reference.Length == 1 && alternate.StartsWith(reference, StringComparison.Ordinal))
            return VariantType.Insertion;

        return VariantType.Indel;
    }

    /// <summary>
    /// Normalizes a variant: parsimonious (shared suffix, then shared prefix, trimmed) and, when
    /// <paramref name="referenceSequence"/> is given, left-aligned (Tan, Abecasis &amp; Kang 2015,
    /// Bioinformatics 31:2202; the representation <c>vt normalize</c> and <c>bcftools norm</c> produce).
    /// </summary>
    /// <param name="chromosome">Chromosome.</param>
    /// <param name="position">1-based position of the first reference base (for an empty <c>"-"</c>
    /// reference: of the base the insertion precedes).</param>
    /// <param name="reference">Reference allele; <c>"-"</c> when empty.</param>
    /// <param name="alternate">Alternate allele; <c>"-"</c> when empty.</param>
    /// <param name="referenceSequence">Forward-strand reference starting at <paramref name="sequenceStart"/>.
    /// Indels are returned VCF-padded (anchor base on the left, on the right only at position 1).</param>
    /// <param name="sequenceStart">Genomic position of the first base of the reference sequence.</param>
    /// <exception cref="ArgumentException">The reference allele disagrees with the reference sequence, or
    /// <paramref name="sequenceStart"/> is above 1 and left alignment reaches the first base of the window: the
    /// bases to its left decide the position, so pass a window that starts further upstream.</exception>
    public static Variant NormalizeVariant(
        string chromosome,
        int position,
        string reference,
        string alternate,
        string? referenceSequence = null,
        int sequenceStart = 1)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(alternate);
        reference = NormalizeAllele(reference.ToUpperInvariant());
        alternate = NormalizeAllele(alternate.ToUpperInvariant());

        if (reference != alternate)
        {
            if (string.IsNullOrEmpty(referenceSequence))
                TrimPadded(ref position, ref reference, ref alternate);
            else
                LeftAlign(ref position, ref reference, ref alternate, referenceSequence, sequenceStart);
        }

        if (reference.Length == 0) reference = "-";
        if (alternate.Length == 0) alternate = "-";
        var type = ClassifyVariant(reference, alternate);
        return new Variant(chromosome, position, reference, alternate, type);
    }

    // Removes shared suffix then shared prefix while both alleles keep at least one base.
    private static void TrimPadded(ref int position, ref string reference, ref string alternate)
    {
        while (reference.Length > 1 && alternate.Length > 1 && reference[^1] == alternate[^1])
        {
            reference = reference[..^1];
            alternate = alternate[..^1];
        }

        while (reference.Length > 1 && alternate.Length > 1 && reference[0] == alternate[0])
        {
            reference = reference[1..];
            alternate = alternate[1..];
            position++;
        }
    }

    // Tan et al. (2015), Algorithm 1.
    private static void LeftAlign(
        ref int position, ref string reference, ref string alternate, string referenceSequence, int sequenceStart)
    {
        string genome = referenceSequence.ToUpperInvariant();
        int offset = position - sequenceStart;
        if (offset < 0 || offset + reference.Length > genome.Length ||
            !genome.AsSpan(offset, reference.Length).SequenceEqual(reference))
        {
            throw new ArgumentException("The reference allele does not match the reference sequence at this position.",
                nameof(reference));
        }

        bool changed = true;
        while (changed)
        {
            changed = false;
            if (reference.Length > 0 && alternate.Length > 0 && reference[^1] == alternate[^1])
            {
                reference = reference[..^1];
                alternate = alternate[..^1];
                changed = true;
            }

            if ((reference.Length == 0 || alternate.Length == 0) && position > sequenceStart)
            {
                position--;
                char anchor = genome[position - sequenceStart];
                reference = $"{anchor}{reference}";
                alternate = $"{anchor}{alternate}";
                changed = true;
            }
        }

        // An empty allele left at the start of a window that is not the start of the chromosome: the alignment
        // may continue into bases that were not supplied (bcftools norm reads the whole contig).
        if ((reference.Length == 0 || alternate.Length == 0) && sequenceStart > 1)
        {
            throw new ArgumentException(
                $"Left alignment reaches the start of the reference window (position {sequenceStart}); " +
                "supply a reference sequence that starts further upstream.", nameof(referenceSequence));
        }

        while (reference.Length > 1 && alternate.Length > 1 && reference[0] == alternate[0])
        {
            reference = reference[1..];
            alternate = alternate[1..];
            position++;
        }

        // At the first base of the sequence there is no left anchor: VCF pads with the following base.
        int next = position - sequenceStart + reference.Length;
        if ((reference.Length == 0 || alternate.Length == 0) && next < genome.Length)
        {
            reference += genome[next];
            alternate += genome[next];
        }
    }

    #endregion

    #region Consequence Prediction

    private static ulong EncodeTerms(IReadOnlyList<ConsequenceType>? terms) =>
        terms is null ? 0UL : terms.Aggregate(0UL, (mask, term) => mask | (1UL << (int)term));

    private static IReadOnlyList<ConsequenceType> DecodeTerms(ulong mask, ConsequenceType fallback) =>
        mask == 0
            ? [fallback]
            : Enum.GetValues<ConsequenceType>()
                .Where(term => (mask & (1UL << (int)term)) != 0)
                .OrderBy(GetConsequenceRank)
                .ToList();

    /// <summary>
    /// Predicts the consequences of a variant on every transcript of its chromosome that it overlaps or lies
    /// within 5 kb of (VEP's upstream/downstream distance); <c>intergenic_variant</c> when there is none.
    /// </summary>
    /// <param name="variant">1-based position; forward-strand alleles (VCF-style padded or <c>"-"</c> for an empty allele).</param>
    /// <param name="transcripts">Transcript models.</param>
    /// <param name="referenceSequence">
    /// Forward-strand reference whose index 0 is genomic position <paramref name="sequenceStart"/>. It should
    /// cover the transcripts' exons. Without it codons are unknown: coding substitutions are reported as
    /// <c>coding_sequence_variant</c> and indels are classified by length only.
    /// </param>
    /// <param name="populationFrequencies">Attached unchanged to every annotation.</param>
    /// <param name="sequenceStart">Genomic position (1-based) of <paramref name="referenceSequence"/>[0].</param>
    /// <param name="geneticCode">Translation table; the NCBI Standard code when null.</param>
    /// <remarks>SIFT, PolyPhen and CADD scores are left null: they come from external predictors.</remarks>
    /// <exception cref="ArgumentException">The reference allele disagrees with
    /// <paramref name="referenceSequence"/> (VEP <c>--check_ref</c>, <c>bcftools norm -c e</c>).</exception>
    public static IEnumerable<VariantAnnotation> AnnotateVariant(
        Variant variant,
        IEnumerable<Transcript> transcripts,
        string? referenceSequence = null,
        IReadOnlyDictionary<string, double>? populationFrequencies = null,
        int sequenceStart = 1,
        GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(transcripts);
        var code = geneticCode ?? StandardCode;
        CheckReferenceAllele(variant, referenceSequence, sequenceStart);
        var models = transcripts
            .Where(t => t.Chromosome == variant.Chromosome)
            .Select(t => (Transcript: t, Model: new TranscriptModel(t, referenceSequence, sequenceStart, code)));
        return AnnotateWithModels(variant, models, populationFrequencies, code);
    }

    private static IEnumerable<VariantAnnotation> AnnotateWithModels(
        Variant variant,
        IEnumerable<(Transcript Transcript, TranscriptModel Model)> models,
        IReadOnlyDictionary<string, double>? populationFrequencies,
        GeneticCode code)
    {
        bool any = false;
        foreach (var (transcript, model) in models)
        {
            if (transcript.Chromosome != variant.Chromosome)
                continue;

            var effect = Evaluate(variant, model, code);
            var consequence = effect.Terms[0];
            if (consequence == ConsequenceType.IntergenicVariant)
                continue;

            any = true;
            var (codonChange, aminoAcidChange) = DescribeHgvs(variant, model, effect.Terms, code);
            yield return new VariantAnnotation(
                variant,
                transcript.TranscriptId,
                transcript.GeneId,
                transcript.GeneName,
                consequence,
                GetImpactLevel(consequence),
                codonChange,
                aminoAcidChange,
                effect.ProteinStart,
                effect.CdsStart,
                null,
                null,
                null,
                null,
                populationFrequencies)
            {
                Consequences = effect.Terms
            };
        }

        if (!any)
        {
            yield return new VariantAnnotation(
                variant, "", "", "",
                ConsequenceType.IntergenicVariant,
                ImpactLevel.Modifier,
                null, null, null, null,
                null, null, null, null, populationFrequencies);
        }
    }

    #endregion

    #region Functional Impact (VEP / Sequence Ontology) — VARIANT-ANNOT-001

    // Standard genetic code (NCBI transl_table 1), the default for codon translation.
    private static readonly GeneticCode StandardCode = GeneticCode.Standard;

    // Severity rank of each consequence (1 = most severe), copied verbatim from
    // Ensembl ensembl-variation Utils/Constants.pm OverlapConsequence 'rank' fields
    // (release/115). Lower rank wins when selecting the most severe consequence.
    // Source: Constants.pm; McLaren et al. (2016) Genome Biology 17:122.
    private static readonly IReadOnlyDictionary<ConsequenceType, int> ConsequenceRank =
        new Dictionary<ConsequenceType, int>
        {
            [ConsequenceType.TranscriptAblation] = 1,
            [ConsequenceType.SpliceAcceptorVariant] = 2,
            [ConsequenceType.SpliceDonorVariant] = 3,
            [ConsequenceType.StopGained] = 4,
            [ConsequenceType.FrameshiftVariant] = 5,
            [ConsequenceType.StopLost] = 6,
            [ConsequenceType.StartLost] = 7,
            [ConsequenceType.TranscriptAmplification] = 8,
            [ConsequenceType.FeatureElongation] = 9,
            [ConsequenceType.FeatureTruncation] = 10,
            [ConsequenceType.InframeInsertion] = 11,
            [ConsequenceType.InframeDeletion] = 12,
            [ConsequenceType.MissenseVariant] = 13,
            [ConsequenceType.ProteinAlteringVariant] = 14,
            [ConsequenceType.SpliceRegionVariant] = 16,
            [ConsequenceType.IncompleteTerminalCodonVariant] = 19,
            [ConsequenceType.StartRetained] = 20,
            [ConsequenceType.StopRetained] = 21,
            [ConsequenceType.SynonymousVariant] = 22,
            [ConsequenceType.CodingSequenceVariant] = 23,
            [ConsequenceType.MatureMirnaVariant] = 24,
            [ConsequenceType.FivePrimeUtrVariant] = 25,
            [ConsequenceType.ThreePrimeUtrVariant] = 26,
            [ConsequenceType.NonCodingTranscriptExonVariant] = 27,
            [ConsequenceType.IntronVariant] = 28,
            [ConsequenceType.NmdTranscriptVariant] = 29,
            [ConsequenceType.NonCodingTranscriptVariant] = 30,
            [ConsequenceType.TfbsAblation] = 34,
            [ConsequenceType.TfbsAmplification] = 35,
            [ConsequenceType.TfBindingSiteVariant] = 36,
            [ConsequenceType.RegulatoryRegionAblation] = 37,
            [ConsequenceType.UpstreamGeneVariant] = 32,
            [ConsequenceType.DownstreamGeneVariant] = 33,
            [ConsequenceType.RegulatoryRegionAmplification] = 38,
            [ConsequenceType.RegulatoryRegionVariant] = 39,
            [ConsequenceType.IntergenicVariant] = 40,
            [ConsequenceType.SpliceDonor5thBaseVariant] = 15,
            [ConsequenceType.SpliceDonorRegionVariant] = 17,
            [ConsequenceType.SplicePolypyrimidineTractVariant] = 18,
            [ConsequenceType.CodingTranscriptVariant] = 31,
            [ConsequenceType.SequenceVariant] = 41,
        };

    /// <summary>
    /// Result of functional-impact prediction for a single variant against a single transcript.
    /// </summary>
    public readonly record struct FunctionalImpact(
        ConsequenceType Consequence,
        ImpactLevel Impact,
        string? CodonChange,
        string? AminoAcidChange)
    {
        private readonly ulong _terms;

        /// <summary>All consequence terms, most severe first (VEP's <c>Consequence</c> column).</summary>
        public IReadOnlyList<ConsequenceType> Consequences
        {
            get => DecodeTerms(_terms, Consequence);
            init => _terms = EncodeTerms(value);
        }

        /// <summary>1-based CDS position of the variant (VEP <c>cds_start</c>: for an insertion, of the base after it);
        /// null when outside the CDS.</summary>
        public int? CdsPosition { get; init; }

        /// <summary>1-based position of the first affected codon; null when outside the CDS.</summary>
        public int? ProteinPosition { get; init; }

        /// <summary>Reference/alternate codons in VEP's notation (e.g. <c>gAa/gTa</c>).</summary>
        public string? Codons { get; init; }

        /// <summary>Reference/alternate amino acids in VEP's notation (e.g. <c>E/V</c>, or <c>L</c>).</summary>
        public string? AminoAcids { get; init; }
    }

    /// <summary>
    /// Returns the Ensembl/Constants.pm severity rank of a consequence term
    /// (1 = most severe). Used to select the most severe consequence.
    /// </summary>
    public static int GetConsequenceRank(ConsequenceType consequence) =>
        ConsequenceRank.TryGetValue(consequence, out int rank) ? rank : int.MaxValue;

    /// <summary>
    /// Predicts the functional impact (Sequence Ontology consequence terms + IMPACT) of a variant on one
    /// transcript, following the Ensembl VEP predicates (<c>VariationEffect.pm</c>): the variant is applied to
    /// the spliced, strand-corrected CDS and the affected codons are translated.
    /// </summary>
    /// <param name="variant">1-based position; forward-strand alleles (VCF-style padded or <c>"-"</c> for an empty allele).</param>
    /// <param name="transcript">Transcript model: exons, coding exons (including the stop codon) and CDS bounds.</param>
    /// <param name="referenceSequence">
    /// Forward-strand reference whose index 0 is genomic position <paramref name="sequenceStart"/>. It should
    /// cover the transcript's exons; uncovered bases are read as N.
    /// </param>
    /// <param name="sequenceStart">Genomic position (1-based) of <paramref name="referenceSequence"/>[0]. Default 1.</param>
    /// <param name="geneticCode">Translation table; the NCBI Standard code when null.</param>
    /// <param name="checkReference">True (default): a reference allele that disagrees with the reference window
    /// is rejected (VEP <c>--check_ref</c>, <c>bcftools norm -c e</c>). False: the stated REF is not validated
    /// (VEP without <c>--check_ref</c>); codons are read from the reference sequence.</param>
    /// <exception cref="ArgumentException">The reference sequence is empty, or
    /// <paramref name="checkReference"/> is true and the reference allele disagrees with it.</exception>
    public static FunctionalImpact PredictFunctionalImpact(
        Variant variant,
        Transcript transcript,
        string referenceSequence,
        int sequenceStart = 1,
        GeneticCode? geneticCode = null,
        bool checkReference = true)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            throw new ArgumentException("Reference sequence must be provided.", nameof(referenceSequence));

        var code = geneticCode ?? StandardCode;
        if (checkReference)
            CheckReferenceAllele(variant, referenceSequence, sequenceStart);
        var model = new TranscriptModel(transcript, referenceSequence, sequenceStart, code);
        var effect = Evaluate(variant, model, code);
        var (codonChange, aminoAcidChange) = DescribeHgvs(variant, model, effect.Terms, code);

        string? codons = effect.RefCodon is null || effect.AltCodon is null
            ? null
            : $"{DisplayCodon(effect.RefCodon, effect.CodonOffset, effect.ReferenceAllele.Length)}/" +
              $"{DisplayCodon(effect.AltCodon, effect.CodonOffset, effect.AlternateAllele.Length)}";
        string? aminoAcids = null;
        if (effect.RefPeptide is not null && effect.AltPeptide is not null)
        {
            aminoAcids = effect.RefPeptide == effect.AltPeptide
                ? effect.RefPeptide
                : $"{effect.RefPeptide}/{effect.AltPeptide}";
        }

        var consequence = effect.Terms[0];
        return new FunctionalImpact(consequence, GetImpactLevel(consequence), codonChange, aminoAcidChange)
        {
            Consequences = effect.Terms,
            CdsPosition = effect.CdsStart,
            ProteinPosition = effect.ProteinStart,
            Codons = codons,
            AminoAcids = aminoAcids
        };
    }

    /// <summary>
    /// Annotates each variant against the supplied transcripts and returns the single
    /// most severe annotation per variant (lowest Ensembl/Constants.pm rank, ties broken by
    /// transcript id), matching VEP's most-severe-consequence behaviour (McLaren et al., 2016).
    /// </summary>
    /// <param name="variants">Variants to annotate.</param>
    /// <param name="annotations">Transcript models to annotate against.</param>
    /// <param name="referenceSequence">Optional forward-strand reference of the one chromosome the transcripts
    /// are on; see <see cref="AnnotateVariant"/>. Use <see cref="AnnotateByChromosome"/> for several.</param>
    /// <param name="sequenceStart">Genomic position (1-based) of <paramref name="referenceSequence"/>[0]. Default 1.</param>
    /// <param name="geneticCode">Translation table; the NCBI Standard code when null.</param>
    /// <param name="checkReference">See <see cref="PredictFunctionalImpact"/>. Default true.</param>
    /// <exception cref="ArgumentException">A reference sequence is given for transcripts of several chromosomes,
    /// or <paramref name="checkReference"/> is true and a reference allele disagrees with it.</exception>
    public static IEnumerable<VariantAnnotation> Annotate(
        IEnumerable<Variant> variants,
        IEnumerable<Transcript> annotations,
        string? referenceSequence = null,
        int sequenceStart = 1,
        GeneticCode? geneticCode = null,
        bool checkReference = true)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(annotations);
        return MostSevere(AnnotateGroups(variants, annotations, null,
            SingleReference(referenceSequence, sequenceStart), geneticCode ?? StandardCode, checkReference));
    }

    /// <summary>
    /// <see cref="Annotate"/> over several chromosomes: each transcript and variant is read against the reference
    /// of its own chromosome.
    /// </summary>
    /// <param name="variants">Variants to annotate.</param>
    /// <param name="annotations">Transcript models to annotate against.</param>
    /// <param name="references">Reference window per chromosome name.</param>
    /// <param name="geneticCode">Translation table; the NCBI Standard code when null.</param>
    /// <exception cref="ArgumentException">A chromosome with transcripts has no reference, or a reference allele
    /// disagrees with it.</exception>
    public static IEnumerable<VariantAnnotation> AnnotateByChromosome(
        IEnumerable<Variant> variants,
        IEnumerable<Transcript> annotations,
        IReadOnlyDictionary<string, ReferenceWindow> references,
        GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(annotations);
        ArgumentNullException.ThrowIfNull(references);
        return MostSevere(AnnotateGroups(variants, annotations, null,
            PerChromosome(references), geneticCode ?? StandardCode));
    }

    private static IEnumerable<VariantAnnotation> MostSevere(
        IEnumerable<IGrouping<Variant, VariantAnnotation>> groups) =>
        groups.Select(group => group
            .OrderBy(a => GetConsequenceRank(a.Consequence))
            .ThenBy(a => a.TranscriptId, StringComparer.Ordinal)
            .First());

    // The reference of a chromosome, given the chromosomes that have transcripts.
    private delegate Func<string, ReferenceWindow?> ReferenceResolver(IReadOnlyCollection<string> chromosomes);

    private static ReferenceResolver SingleReference(string? sequence, int sequenceStart) => chromosomes =>
    {
        if (string.IsNullOrEmpty(sequence))
            return _ => null;
        if (chromosomes.Count > 1)
        {
            throw new ArgumentException(
                "One reference sequence cannot serve transcripts of several chromosomes " +
                $"({string.Join(", ", chromosomes.Order(StringComparer.Ordinal))}); " +
                "pass a reference per chromosome.");
        }

        var window = new ReferenceWindow(sequence, sequenceStart);
        return chromosome => chromosomes.Contains(chromosome) ? window : null;
    };

    private static ReferenceResolver PerChromosome(IReadOnlyDictionary<string, ReferenceWindow> references) =>
        chromosomes =>
        {
            var missing = chromosomes.FirstOrDefault(c => !references.ContainsKey(c));
            if (missing is not null)
                throw new ArgumentException($"No reference sequence for chromosome '{missing}'.");
            return chromosome => references.TryGetValue(chromosome, out var window) ? window : null;
        };

    // VEP --check_ref / bcftools norm -c e: the REF bases inside the supplied window must equal the reference.
    private static void CheckReferenceAllele(Variant variant, string? referenceSequence, int sequenceStart)
    {
        if (string.IsNullOrEmpty(referenceSequence))
            return;

        string allele = NormalizeAllele(variant.Reference);
        for (int i = 0; i < allele.Length; i++)
        {
            long offset = (long)variant.Position + i - sequenceStart;
            if (offset >= 0 && offset < referenceSequence.Length &&
                char.ToUpperInvariant(referenceSequence[(int)offset]) != allele[i])
            {
                throw new ArgumentException(
                    $"Reference allele '{variant.Reference}' at {variant.Chromosome}:{variant.Position} " +
                    "does not match the reference sequence.", nameof(variant));
            }
        }
    }

    #endregion

    #region Impact

    /// <summary>
    /// Gets impact level for a consequence type.
    /// </summary>
    public static ImpactLevel GetImpactLevel(ConsequenceType consequence)
    {
        return consequence switch
        {
            ConsequenceType.TranscriptAblation => ImpactLevel.High,
            ConsequenceType.SpliceAcceptorVariant => ImpactLevel.High,
            ConsequenceType.SpliceDonorVariant => ImpactLevel.High,
            ConsequenceType.StopGained => ImpactLevel.High,
            ConsequenceType.FrameshiftVariant => ImpactLevel.High,
            ConsequenceType.StopLost => ImpactLevel.High,
            ConsequenceType.StartLost => ImpactLevel.High,
            ConsequenceType.TranscriptAmplification => ImpactLevel.High,
            ConsequenceType.FeatureElongation => ImpactLevel.High,
            ConsequenceType.FeatureTruncation => ImpactLevel.High,

            ConsequenceType.InframeInsertion => ImpactLevel.Moderate,
            ConsequenceType.InframeDeletion => ImpactLevel.Moderate,
            ConsequenceType.MissenseVariant => ImpactLevel.Moderate,
            ConsequenceType.ProteinAlteringVariant => ImpactLevel.Moderate,
            ConsequenceType.TfbsAblation => ImpactLevel.Moderate,

            ConsequenceType.SpliceDonor5thBaseVariant => ImpactLevel.Low,
            ConsequenceType.SpliceDonorRegionVariant => ImpactLevel.Low,
            ConsequenceType.SplicePolypyrimidineTractVariant => ImpactLevel.Low,
            ConsequenceType.SpliceRegionVariant => ImpactLevel.Low,
            ConsequenceType.IncompleteTerminalCodonVariant => ImpactLevel.Low,
            ConsequenceType.StartRetained => ImpactLevel.Low,
            ConsequenceType.StopRetained => ImpactLevel.Low,
            ConsequenceType.SynonymousVariant => ImpactLevel.Low,

            _ => ImpactLevel.Modifier
        };
    }

    #endregion

    #region Pathogenicity Prediction

    // ACMG/AMP 2015 (Richards et al., Genet. Med. 17:405) evidence in the point system of Tavtigian et al.
    // (2020, Hum. Mutat. 41:1734): supporting 1, moderate 2, strong 4, very strong 8 points.
    private const int Supporting = 1;
    private const int Moderate = 2;
    private const int Strong = 4;
    private const int VeryStrong = 8;

    // GERP++ RS above which InterVar (Li & Wang 2017) calls a position conserved.
    private const double ConservedGerpScore = 2;

    /// <summary>
    /// ACMG/AMP 2015 germline classification from the criteria that the supplied evidence can decide, combined
    /// with the Tavtigian et al. (2020) point system: Pathogenic ≥ 10, Likely pathogenic 6–9, VUS 0–5, Likely
    /// benign −1 to −6, Benign ≤ −7; BA1 is stand-alone benign.
    /// <list type="bullet">
    /// <item>PVS1: nonsense, frameshift, canonical splice site, initiation codon or transcript ablation, only
    /// when <paramref name="lossOfFunctionIsKnownMechanism"/>, at the strength of
    /// <paramref name="pvs1"/> (ClinGen SVI decision tree, <see cref="AssessPvs1"/>). Without an assessment only
    /// transcript ablation can be decided (very strong); any other null variant is rejected, because the
    /// strength depends on the exon structure. PM4: stop loss.</item>
    /// <item>PS3 / BS3: <paramref name="functionalEvidence"/> with a damaging / no damaging effect, at its
    /// strength (Strong by default); an inconclusive result adds nothing.</item>
    /// <item>PM2 (supporting, ClinGen SVI): absent from controls (frequency 0). BA1: frequency &gt; 5%.
    /// BS1: frequency above <paramref name="maxCredibleAlleleFrequency"/>.</item>
    /// <item>PP3 / BP4: at least two computational lines, all agreeing — SIFT (deleterious &lt; 0.05),
    /// PolyPhen-2 (damaging &gt; 0.446), GERP++ RS (conserved &gt; 2). Not with PVS1.</item>
    /// <item>BP7: synonymous without a splice-region consequence at a position not known to be conserved.</item>
    /// <item>PP5 / BP6 (only with <paramref name="useReputableSourceCriteria"/>): a ClinVar germline
    /// classification of Pathogenic / Likely pathogenic (low-penetrance forms included) or Benign / Likely
    /// benign. Exact ClinVar terms, also in the VCF <c>CLNSIG</c> spelling; every other value (conflicting,
    /// uncertain, risk alleles, drug response, …) adds nothing. ClinGen SVI recommends not using PP5 and BP6
    /// (Biesecker &amp; Harrison 2018, Genet. Med. 20:1687), because the assertion cannot be evaluated and may
    /// count the same evidence twice, so they are off by default; InterVar still applies them.</item>
    /// </list>
    /// </summary>
    /// <param name="annotation">Annotation of the variant on one transcript.</param>
    /// <param name="populationFrequency">Alternate allele frequency in controls (0–1); null if unknown.</param>
    /// <param name="conservationScore">GERP++ rejected-substitution score of the position.</param>
    /// <param name="inClinvar">Whether ClinVar holds the variant.</param>
    /// <param name="clinvarSignificance">ClinVar germline classification.</param>
    /// <param name="functionalEvidence">Curated functional-study result; null when there is none.</param>
    /// <param name="lossOfFunctionIsKnownMechanism">Loss of function is a disease mechanism of the gene.</param>
    /// <param name="maxCredibleAlleleFrequency">Maximum credible allele frequency for the disorder.</param>
    /// <param name="useReputableSourceCriteria">Apply the retired PP5 / BP6 criteria (InterVar behaviour).</param>
    /// <param name="pvs1">PVS1 decision-tree result for this variant and transcript.</param>
    /// <exception cref="ArgumentException">A null variant other than transcript ablation in a
    /// loss-of-function gene without <paramref name="pvs1"/>.</exception>
    /// <returns>
    /// <see cref="PathogenicityPrediction.ClinicalSignificance"/> is the point total (BA1 counted as −8) and
    /// <see cref="PathogenicityPrediction.ConfidenceScore"/> the posterior probability of pathogenicity
    /// (Tavtigian 2018/2020: odds 350^(points/8), prior 0.10).
    /// </returns>
    public static PathogenicityPrediction PredictPathogenicity(
        VariantAnnotation annotation,
        double? populationFrequency = null,
        double? conservationScore = null,
        bool inClinvar = false,
        string? clinvarSignificance = null,
        FunctionalEvidence? functionalEvidence = null,
        bool lossOfFunctionIsKnownMechanism = false,
        double? maxCredibleAlleleFrequency = null,
        bool useReputableSourceCriteria = false,
        Pvs1Assessment? pvs1 = null)
    {
        ValidateFrequency(populationFrequency, nameof(populationFrequency));
        ValidateFrequency(maxCredibleAlleleFrequency, nameof(maxCredibleAlleleFrequency));

        var evidence = new List<string>();
        int points = 0;
        void Add(int weight, string criterion)
        {
            points += weight;
            evidence.Add(criterion);
        }

        var terms = annotation.Consequences;
        bool nullVariant = terms.Any(t => t is ConsequenceType.StopGained or ConsequenceType.FrameshiftVariant
            or ConsequenceType.SpliceDonorVariant or ConsequenceType.SpliceAcceptorVariant
            or ConsequenceType.StartLost or ConsequenceType.TranscriptAblation);
        bool pvs1Applied = false;
        // The assessment reads truncation from the protein, so it can find a null variant the terms do not name.
        if ((nullVariant || pvs1?.Strength is not null) && lossOfFunctionIsKnownMechanism)
            pvs1Applied = AddPvs1(terms, pvs1, Add);

        if (terms.Contains(ConsequenceType.StopLost))
            Add(Moderate, "PM4: Protein length change (stop loss)");

        if (functionalEvidence is not null)
            AddFunctionalEvidence(functionalEvidence, Add);

        bool standAloneBenign = populationFrequency > 0.05;
        if (standAloneBenign)
            Add(-VeryStrong, "BA1: Allele frequency > 5%");
        else if (populationFrequency > maxCredibleAlleleFrequency)
            Add(-Strong, "BS1: Allele frequency above the maximum credible for the disorder");
        else if (populationFrequency == 0)
            Add(Supporting, "PM2_Supporting: Absent from controls");

        AddComputationalEvidence(annotation, conservationScore, pvs1Applied, Add);

        bool synonymous = terms.Contains(ConsequenceType.SynonymousVariant);
        bool splice = terms.Any(t => t is ConsequenceType.SpliceRegionVariant or ConsequenceType.SpliceDonorVariant
            or ConsequenceType.SpliceAcceptorVariant or ConsequenceType.SpliceDonor5thBaseVariant
            or ConsequenceType.SpliceDonorRegionVariant or ConsequenceType.SplicePolypyrimidineTractVariant);
        if (synonymous && !splice && !(conservationScore > ConservedGerpScore))
            Add(-Supporting, "BP7: Synonymous variant without predicted splice impact");

        if (useReputableSourceCriteria && inClinvar)
        {
            switch (ClinVarAssertion(clinvarSignificance))
            {
                case > 0:
                    Add(Supporting, "PP5: ClinVar pathogenic");
                    break;
                case < 0:
                    Add(-Supporting, "BP6: ClinVar benign");
                    break;
            }
        }

        var classification = standAloneBenign ? PathogenicityClass.Benign : ClassifyByPoints(points);

        return new PathogenicityPrediction(
            annotation.Variant,
            classification,
            PosteriorProbability(points),
            evidence,
            points,
            classification is PathogenicityClass.Pathogenic or PathogenicityClass.LikelyPathogenic);
    }

    private static void ValidateFrequency(double? frequency, string name)
    {
        if (frequency is { } value && !(value >= 0 && value <= 1))
            throw new ArgumentOutOfRangeException(name, value, "An allele frequency lies in [0, 1].");
    }

    // PVS1 at the strength of the decision tree; false when the tree says it does not apply.
    private static bool AddPvs1(
        IReadOnlyList<ConsequenceType> terms, Pvs1Assessment? assessment, Action<int, string> add)
    {
        assessment ??= terms.Contains(ConsequenceType.TranscriptAblation)
            ? new Pvs1Assessment(EvidenceStrength.VeryStrong, "Full gene deletion")
            : throw new ArgumentException(
                "PVS1 strength depends on the transcript structure: pass the result of AssessPvs1.", nameof(assessment));
        if (assessment.Strength is not { } strength)
            return false;

        string code = strength == EvidenceStrength.VeryStrong ? "PVS1" : $"PVS1_{strength}";
        add(PointsOf(strength), $"{code}: {assessment.Path}");
        return true;
    }

    private static int PointsOf(EvidenceStrength strength) => strength switch
    {
        EvidenceStrength.Supporting => Supporting,
        EvidenceStrength.Moderate => Moderate,
        EvidenceStrength.Strong => Strong,
        EvidenceStrength.VeryStrong => VeryStrong,
        _ => throw new ArgumentOutOfRangeException(nameof(strength), strength, "Unknown evidence strength.")
    };

    // PS3 (damaging) / BS3 (no damaging effect), Richards et al. 2015, at the strength of Brnich et al. 2019.
    private static void AddFunctionalEvidence(FunctionalEvidence evidence, Action<int, string> add)
    {
        int weight = PointsOf(evidence.Strength);
        (string code, int sign, string text) = evidence.Outcome switch
        {
            FunctionalStudyOutcome.Damaging => ("PS3", 1, "Functional studies support a damaging effect"),
            FunctionalStudyOutcome.NoDamagingEffect => ("BS3", -1, "Functional studies show no damaging effect"),
            FunctionalStudyOutcome.Inconclusive => ("", 0, ""),
            _ => throw new ArgumentOutOfRangeException(nameof(evidence), evidence.Outcome, "Unknown functional outcome.")
        };
        if (sign == 0)
            return;

        // ClinGen notation: the criterion code carries the strength when it is not the default.
        if (evidence.Strength != EvidenceStrength.Strong)
            code += $"_{evidence.Strength}";
        add(sign * weight, $"{code}: {(string.IsNullOrWhiteSpace(evidence.Source) ? text : evidence.Source)}");
    }

    // ClinVar germline classification terms (lower case). Aggregates join them with "/".
    private static readonly HashSet<string> ClinVarPathogenicTerms = new(StringComparer.Ordinal)
    {
        "pathogenic", "likely pathogenic", "pathogenic, low penetrance", "likely pathogenic, low penetrance"
    };

    private static readonly HashSet<string> ClinVarBenignTerms = new(StringComparer.Ordinal)
    {
        "benign", "likely benign"
    };

    private static readonly char[] ClinVarValueSeparators = ['|', ';'];

    // +1 for a pathogenic assertion, -1 for a benign one, 0 otherwise. In CLNSIG spaces are underscores and
    // the germline classification precedes the other values ("|drug_response"; "; " on the web pages).
    private static int ClinVarAssertion(string? significance)
    {
        if (string.IsNullOrWhiteSpace(significance))
            return 0;

        var terms = significance.Split(ClinVarValueSeparators)[0]
            .Replace('_', ' ')
            .ToLowerInvariant()
            .Split('/', StringSplitOptions.TrimEntries);
        if (Array.TrueForAll(terms, ClinVarPathogenicTerms.Contains))
            return 1;
        return Array.TrueForAll(terms, ClinVarBenignTerms.Contains) ? -1 : 0;
    }

    // PP3 / BP4: counted once, only when several computational predictions agree (Richards et al. 2015).
    private static void AddComputationalEvidence(
        VariantAnnotation annotation, double? conservationScore, bool pvs1, Action<int, string> add)
    {
        var deleterious = new List<bool>();
        if (annotation.SiftScore is { } sift)
            deleterious.Add(sift < 0.05);
        if (annotation.PolyphenScore is { } polyphen)
            deleterious.Add(polyphen > 0.446);
        if (conservationScore is { } gerp)
            deleterious.Add(gerp > ConservedGerpScore);

        if (deleterious.Count < 2)
            return;

        if (deleterious.TrueForAll(d => d))
        {
            if (!pvs1)
                add(Supporting, "PP3: Multiple computational predictions support a deleterious effect");
        }
        else if (!deleterious.Exists(d => d))
        {
            add(-Supporting, "BP4: Multiple computational predictions suggest no impact");
        }
    }

    private static PathogenicityClass ClassifyByPoints(int points) => points switch
    {
        >= 10 => PathogenicityClass.Pathogenic,
        >= 6 => PathogenicityClass.LikelyPathogenic,
        >= 0 => PathogenicityClass.UncertainSignificance,
        >= -6 => PathogenicityClass.LikelyBenign,
        _ => PathogenicityClass.Benign
    };

    // Bayesian form of the point system: 8 points = OddsPath 350, prior probability 0.10.
    private static double PosteriorProbability(int points)
    {
        const double prior = 0.10;
        double odds = Math.Pow(350, points / 8.0);
        return odds * prior / ((odds - 1) * prior + 1);
    }

    #endregion

    #region Conservation Analysis

    // CalculateConservation / PredictConservedElements: VariantAnnotator.Conservation.cs.

    /// <summary>
    /// Threshold segmentation of per-position scores: keeps the positions with PhastCons ≥
    /// <paramref name="threshold"/>, joins those at most <paramref name="maxGap"/> positions apart and keeps spans
    /// of at least <paramref name="minLength"/>; the score is the mean PhastCons of the joined positions. This is
    /// a value filter followed by <c>bedtools merge -d (maxGap − 1) -c … -o mean</c>; the defaults join adjacent
    /// positions only and drop nothing. No published cut-off exists for PhastCons, so the caller chooses it.
    /// (phastCons' own element prediction is <see cref="PredictConservedElements"/>.)
    /// </summary>
    public static IEnumerable<(string Chromosome, int Start, int End, double Score)> FindConservedElements(
        IEnumerable<ConservationScore> scores,
        double threshold,
        int minLength = 1,
        int maxGap = 1)
    {
        ArgumentNullException.ThrowIfNull(scores);
        ArgumentOutOfRangeException.ThrowIfLessThan(maxGap, 1);
        return FindConservedElementsCore(scores, threshold, minLength, maxGap);
    }

    private static IEnumerable<(string Chromosome, int Start, int End, double Score)> FindConservedElementsCore(
        IEnumerable<ConservationScore> scores,
        double threshold,
        int minLength,
        int maxGap)
    {
        var byChromosome = scores.GroupBy(s => s.Chromosome);

        foreach (var chromGroup in byChromosome)
        {
            var sortedScores = chromGroup.OrderBy(s => s.Position).ToList();
            int? elementStart = null;
            int lastPosition = -1;
            double scoreSum = 0;
            int count = 0;

            foreach (var score in sortedScores)
            {
                bool isConserved = score.PhastCons >= threshold;

                if (isConserved)
                {
                    if (!elementStart.HasValue || score.Position > lastPosition + maxGap)
                    {
                        // End previous element if exists
                        if (elementStart.HasValue && lastPosition - elementStart.Value + 1 >= minLength)
                        {
                            yield return (chromGroup.Key, elementStart.Value, lastPosition, scoreSum / count);
                        }

                        // Start new element
                        elementStart = score.Position;
                        scoreSum = 0;
                        count = 0;
                    }

                    scoreSum += score.PhastCons;
                    count++;
                    lastPosition = score.Position;
                }
                else if (elementStart.HasValue && score.Position > lastPosition + maxGap)
                {
                    // End element
                    if (lastPosition - elementStart.Value + 1 >= minLength)
                    {
                        yield return (chromGroup.Key, elementStart.Value, lastPosition, scoreSum / count);
                    }
                    elementStart = null;
                }
            }

            // Handle last element
            if (elementStart.HasValue && lastPosition - elementStart.Value + 1 >= minLength)
            {
                yield return (chromGroup.Key, elementStart.Value, lastPosition, scoreSum / count);
            }
        }
    }

    #endregion

    #region Regulatory Annotation

    /// <summary>
    /// Annotates variants with regulatory elements: every region on the variant's chromosome that the variant
    /// overlaps (Ensembl VEP <c>overlap</c>: <c>variantEnd ≥ regionStart and variantStart ≤ regionEnd</c>).
    /// </summary>
    /// <remarks>
    /// The variant interval is that of <see cref="PredictFunctionalImpact"/>: <c>"-"</c> is an empty allele and
    /// padded indel alleles are trimmed (VEP <c>minimise_alleles</c>). An insertion has
    /// <c>start = end + 1</c>, so it overlaps a region only when both bases flanking it lie inside.
    /// <para><see cref="RegulatoryAnnotation.Consequences"/> holds the VEP terms of ensembl-variation: a region
    /// whose type is <c>motif_feature</c>, <c>MotifFeature</c> or <c>TFBS</c> (an Ensembl MotifFeature) gives
    /// <c>TF_binding_site_variant</c>, every other region (RegulatoryFeature) <c>regulatory_region_variant</c>;
    /// a deletion covering the whole feature adds <c>TFBS_ablation</c> / <c>regulatory_region_ablation</c>, a
    /// tandem copy gain covering it <c>…_amplification</c>.</para>
    /// </remarks>
    /// <param name="variant">1-based position; alleles as for <see cref="PredictFunctionalImpact"/>.</param>
    /// <param name="regulatoryRegions">Regions with closed 1-based coordinates.</param>
    /// <exception cref="ArgumentNullException">The variant has a null allele or chromosome, or
    /// <paramref name="regulatoryRegions"/> is null.</exception>
    public static IEnumerable<RegulatoryAnnotation> AnnotateRegulatoryElements(
        Variant variant,
        IEnumerable<(string Chromosome, int Start, int End, string Type, string? CellType, double? Score, IReadOnlyList<string> TFs)> regulatoryRegions)
    {
        ArgumentNullException.ThrowIfNull(variant.Chromosome);
        ArgumentNullException.ThrowIfNull(variant.Reference);
        ArgumentNullException.ThrowIfNull(variant.Alternate);
        ArgumentNullException.ThrowIfNull(regulatoryRegions);

        var (position, reference, alternate) = MinimiseAlleles(variant);
        return OverlappingRegions(
            variant.Chromosome, position, reference, alternate, TandemCopyInterval(variant), regulatoryRegions);
    }

    private static IEnumerable<RegulatoryAnnotation> OverlappingRegions(
        string chromosome,
        int variantStart,
        string reference,
        string alternate,
        (int Start, int End)? copied,
        IEnumerable<(string Chromosome, int Start, int End, string Type, string? CellType, double? Score, IReadOnlyList<string> TFs)> regulatoryRegions)
    {
        int variantEnd = variantStart + reference.Length - 1;
        foreach (var region in regulatoryRegions)
        {
            if (region.Chromosome != chromosome)
                continue;

            if (Overlaps(variantStart, variantEnd, region.Start, region.End) ||
                (copied is var (from, to) && from <= region.Start && to >= region.End))
            {
                yield return new RegulatoryAnnotation(
                    region.Chromosome,
                    region.Start,
                    region.End,
                    region.Type,
                    region.CellType,
                    region.Score,
                    region.TFs)
                {
                    Consequences = RegulatoryTerms(
                        region.Type,
                        deleted: alternate.Length < reference.Length &&
                                 variantStart <= region.Start && variantEnd >= region.End,
                        amplified: copied is var (first, last) && first <= region.Start && last >= region.End)
                };
            }
        }
    }

    // VariationEffect.pm feature_ablation / feature_amplification / within_(regulatory|motif)_feature; all three
    // are tier 2 in Constants.pm, so the …_variant term accompanies ablation and amplification.
    private static List<ConsequenceType> RegulatoryTerms(string? type, bool deleted, bool amplified)
    {
        bool motif = type is not null && (type.Equals("motif_feature", StringComparison.OrdinalIgnoreCase) ||
                                          type.Equals("MotifFeature", StringComparison.OrdinalIgnoreCase) ||
                                          type.Equals("TFBS", StringComparison.OrdinalIgnoreCase));
        var terms = new List<ConsequenceType>();
        if (deleted)
            terms.Add(motif ? ConsequenceType.TfbsAblation : ConsequenceType.RegulatoryRegionAblation);
        if (amplified)
            terms.Add(motif ? ConsequenceType.TfbsAmplification : ConsequenceType.RegulatoryRegionAmplification);
        terms.Add(motif ? ConsequenceType.TfBindingSiteVariant : ConsequenceType.RegulatoryRegionVariant);
        return terms;
    }

    /// <summary>
    /// Compares the best position-weight-matrix site of each transcription factor on the reference and the
    /// alternate allele of a SNV. The score of an allele is the highest log-odds score (bits) over all windows of
    /// either strand that cover the variant, scored by <see cref="MotifFinder.CalculatePwmScores(string, PositionWeightMatrix)"/>
    /// (Biopython <c>pssm.calculate</c>); this is motifbreakR's <c>method="log"</c> (Coetzee et al. 2015,
    /// Bioinformatics 31:3847), whose matrix is
    /// <c>MotifFinder.CreatePwm(sites, pseudocounts: background, background)</c>. A motif is reported when the
    /// two scores differ and the higher one is at least its threshold (the allele creates, destroys or changes a
    /// site). Windows with a non-ACGT base are not scored; a motif with no scorable window is not reported.
    /// </summary>
    /// <param name="variant">SNV; other types yield nothing.</param>
    /// <param name="motifs">Factor name, log-odds PWM (plus-strand orientation) and minimum score of a site.</param>
    /// <param name="referenceContext">Reference sequence around the variant; it should extend at least
    /// motif length − 1 bases on both sides.</param>
    /// <param name="contextOffset">0-based index of the variant in <paramref name="referenceContext"/>.</param>
    /// <returns>Scores in bits and <c>ScoreDifference = RefScore − AltScore</c>.</returns>
    public static IEnumerable<(string TfName, double RefScore, double AltScore, double ScoreDifference)> PredictTfBindingChange(
        Variant variant,
        IEnumerable<(string TfName, PositionWeightMatrix Pwm, double Threshold)> motifs,
        string referenceContext,
        int contextOffset = 20)
    {
        ArgumentNullException.ThrowIfNull(motifs);
        ArgumentNullException.ThrowIfNull(referenceContext);
        // A position outside the context has no window to compare.
        if (variant.Type != VariantType.SNV || contextOffset < 0 || contextOffset >= referenceContext.Length)
            return [];

        string reference = referenceContext.ToUpperInvariant().Replace('U', 'T');
        if (variant.Reference.Length != 1 || variant.Alternate.Length != 1 ||
            char.ToUpperInvariant(variant.Reference[0]) != reference[contextOffset])
        {
            throw new ArgumentException(
                "A SNV needs single-base alleles, the reference one matching the context at contextOffset.",
                nameof(variant));
        }

        var bases = reference.ToCharArray();
        bases[contextOffset] = char.ToUpperInvariant(variant.Alternate[0]);
        return CompareSites(motifs, reference, new string(bases), contextOffset);
    }

    private static IEnumerable<(string TfName, double RefScore, double AltScore, double ScoreDifference)> CompareSites(
        IEnumerable<(string TfName, PositionWeightMatrix Pwm, double Threshold)> motifs,
        string reference,
        string alternate,
        int offset) =>
        motifs.Select(m =>
            {
                if (m.Pwm is null || m.Pwm.Length == 0)
                    throw new ArgumentException("Motifs need a non-empty position weight matrix.");

                return (m.TfName, Ref: BestSiteScore(reference, m.Pwm, offset),
                    Alt: BestSiteScore(alternate, m.Pwm, offset), m.Threshold);
            })
            .Where(m => m.Ref is { } r && m.Alt is { } a && Math.Abs(r - a) > EqualScoreTolerance && Math.Max(r, a) >= m.Threshold)
            .Select(m => (m.TfName, m.Ref!.Value, m.Alt!.Value, m.Ref.Value - m.Alt.Value));

    // Sums of the same log-odds terms in another order differ by rounding only; such alleles score equally.
    private const double EqualScoreTolerance = 1e-9;

    // Best score over the windows of both strands that contain position offset; null when none can be scored.
    private static double? BestSiteScore(string sequence, PositionWeightMatrix pwm, int offset)
    {
        int from = Math.Max(0, offset - pwm.Length + 1);
        int to = Math.Min(sequence.Length, offset + pwm.Length);
        if (to - from < pwm.Length)
            return null;

        string segment = sequence[from..to];
        var scores = MotifFinder.CalculatePwmScores(segment, pwm)
            .Concat(MotifFinder.CalculatePwmScores(ReverseComplement(segment), pwm))
            .Where(score => !double.IsNaN(score))
            .ToList();
        return scores.Count == 0 ? null : scores.Max();
    }

    #endregion

    #region Batch Processing

    /// <summary>
    /// <see cref="AnnotateVariant"/> over many variants: one group per variant with its annotations on every
    /// relevant transcript. Transcript models are built once.
    /// </summary>
    /// <remarks><paramref name="referenceSequence"/> belongs to one chromosome; use
    /// <see cref="AnnotateVariantsByChromosome"/> for several.</remarks>
    /// <exception cref="ArgumentException">A reference sequence is given for transcripts of several chromosomes,
    /// or a reference allele disagrees with it.</exception>
    public static IEnumerable<IGrouping<Variant, VariantAnnotation>> AnnotateVariants(
        IEnumerable<Variant> variants,
        IEnumerable<Transcript> transcripts,
        IReadOnlyDictionary<string, double>? populationFrequencies = null,
        string? referenceSequence = null,
        int sequenceStart = 1,
        GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(transcripts);
        return AnnotateGroups(variants, transcripts, populationFrequencies,
            SingleReference(referenceSequence, sequenceStart), geneticCode ?? StandardCode);
    }

    /// <summary>
    /// <see cref="AnnotateVariants"/> over several chromosomes, each with its own reference.
    /// </summary>
    /// <exception cref="ArgumentException">A chromosome with transcripts has no reference, or a reference allele
    /// disagrees with it.</exception>
    public static IEnumerable<IGrouping<Variant, VariantAnnotation>> AnnotateVariantsByChromosome(
        IEnumerable<Variant> variants,
        IEnumerable<Transcript> transcripts,
        IReadOnlyDictionary<string, ReferenceWindow> references,
        IReadOnlyDictionary<string, double>? populationFrequencies = null,
        GeneticCode? geneticCode = null)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(transcripts);
        ArgumentNullException.ThrowIfNull(references);
        return AnnotateGroups(variants, transcripts, populationFrequencies, PerChromosome(references),
            geneticCode ?? StandardCode);
    }

    private static IEnumerable<IGrouping<Variant, VariantAnnotation>> AnnotateGroups(
        IEnumerable<Variant> variants,
        IEnumerable<Transcript> transcripts,
        IReadOnlyDictionary<string, double>? populationFrequencies,
        ReferenceResolver references,
        GeneticCode code,
        bool checkReference = true)
    {
        var list = transcripts.ToList();
        var referenceOf = references(list.Select(t => t.Chromosome).ToHashSet(StringComparer.Ordinal));
        var index = list
            .Select(t =>
            {
                var window = referenceOf(t.Chromosome);
                return (Transcript: t,
                    Model: new TranscriptModel(t, window?.Sequence, window?.Start ?? 1, code));
            })
            .ToLookup(m => m.Transcript.Chromosome);

        foreach (var variant in variants)
        {
            if (checkReference && referenceOf(variant.Chromosome) is { } checkedWindow)
                CheckReferenceAllele(variant, checkedWindow.Sequence, checkedWindow.Start);

            var annotations = AnnotateWithModels(variant, index[variant.Chromosome], populationFrequencies, code);
            yield return new VariantAnnotationGroup(variant, annotations.ToList());
        }
    }

    /// <summary>
    /// Helper class for grouping annotations.
    /// </summary>
    private sealed class VariantAnnotationGroup : IGrouping<Variant, VariantAnnotation>
    {
        private readonly Variant _variant;
        private readonly List<VariantAnnotation> _annotations;

        public VariantAnnotationGroup(Variant variant, List<VariantAnnotation> annotations)
        {
            _variant = variant;
            _annotations = annotations;
        }

        public Variant Key => _variant;

        public IEnumerator<VariantAnnotation> GetEnumerator() => _annotations.GetEnumerator();
        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();
    }

    #endregion

    #region VCF Integration

    /// <summary>
    /// Builds a variant from the fields of one VCF record. A <c>"."</c> ID is null; a missing, symbolic
    /// (<c>&lt;DEL&gt;</c>), overlapping-deletion (<c>*</c>) or breakend ALT is
    /// <see cref="VariantType.Complex"/>.
    /// </summary>
    /// <exception cref="ArgumentException">ALT lists several alleles (split the record first).</exception>
    public static Variant ParseVcfVariant(
        string chromosome,
        int position,
        string id,
        string reference,
        string alternate,
        double? quality = null)
    {
        if (alternate != null && alternate.Contains(','))
            throw new ArgumentException("Multi-allelic ALT: one variant per alternate allele is required.", nameof(alternate));

        bool sequence = alternate is not null && alternate != "." && alternate != "*" &&
                        alternate.AsSpan().IndexOfAny("<>[]") < 0 && !alternate.StartsWith('.') && !alternate.EndsWith('.');
        var type = sequence ? ClassifyVariant(reference, alternate!) : VariantType.Complex;
        return new Variant(chromosome, position, reference, alternate!, type, quality, id == "." ? null : id);
    }

    // VCF 4.3 §1.2: characters with a meaning in the INFO column are percent-encoded.
    private static string EncodeInfoValue(string value)
    {
        var encoded = new StringBuilder(value.Length);
        foreach (char c in value)
        {
            if (c is '%' or ':' or ';' or '=' or ',' or '\r' or '\n' or '\t')
                encoded.Append('%').Append(((int)c).ToString("X2", CultureInfo.InvariantCulture));
            else
                encoded.Append(c);
        }

        return encoded.ToString();
    }

    /// <summary>
    /// Formats annotation as VCF INFO field; values are percent-encoded as VCF 4.3 requires and empty ones
    /// omitted.
    /// </summary>
    public static string FormatAsVcfInfo(VariantAnnotation annotation)
    {
        var parts = new List<string>
        {
            $"CONSEQUENCE={annotation.Consequence}",
            $"IMPACT={annotation.Impact}"
        };

        if (!string.IsNullOrEmpty(annotation.TranscriptId))
            parts.Insert(0, $"TRANSCRIPT={EncodeInfoValue(annotation.TranscriptId)}");

        if (!string.IsNullOrEmpty(annotation.GeneName))
            parts.Insert(0, $"GENE={EncodeInfoValue(annotation.GeneName)}");

        if (!string.IsNullOrEmpty(annotation.AminoAcidChange))
            parts.Add($"HGVSP={EncodeInfoValue(annotation.AminoAcidChange)}");

        if (!string.IsNullOrEmpty(annotation.CodonChange))
            parts.Add($"HGVSC={EncodeInfoValue(annotation.CodonChange)}");

        // VCF 4.x INFO fields are locale-independent ASCII: numeric values use a
        // '.' decimal separator regardless of the current culture (VCFv4.x spec).
        if (annotation.SiftScore.HasValue)
            parts.Add($"SIFT={annotation.SiftScore.Value.ToString("F3", CultureInfo.InvariantCulture)}");

        if (annotation.PolyphenScore.HasValue)
            parts.Add($"POLYPHEN={annotation.PolyphenScore.Value.ToString("F3", CultureInfo.InvariantCulture)}");

        return string.Join(";", parts);
    }

    #endregion
}
