using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Identifies variants (SNPs, insertions, deletions) between sequences.
/// Compares a query sequence against a reference to detect mutations.
/// </summary>
public static class VariantCaller
{
    // Alignment gap character. A reference-side gap marks an insertion in the query and a
    // query-side gap marks a deletion (Danecek et al. 2011, Bioinformatics 27(15):2156-2158,
    // doi:10.1093/bioinformatics/btr330 — VCF stores SNPs, insertions and deletions).
    private const char GapChar = '-';
    private const string GapAllele = "-";

    /// <summary>
    /// Scoring used to align a query sequence to the reference for variant calling: GATK's
    /// <c>SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS</c> (match 200, mismatch -150, gap open -260,
    /// gap extend -11), the HaplotypeCaller default for haplotype-to-reference alignment (McKenna et al.
    /// 2010, Genome Res. 20:1297). GATK charges a gap of length k as <c>open + (k-1)*extend</c>;
    /// <see cref="ScoringMatrix"/> charges <c>GapOpen + k*GapExtend</c>, hence GapOpen = -260 - (-11) = -249.
    /// </summary>
    public static ScoringMatrix HaplotypeToReferenceScoring { get; } = new(
        Match: 200,
        Mismatch: -150,
        GapOpen: -249,
        GapExtend: -11);

    #region Variant Detection

    /// <summary>
    /// Detects all variants between a query and reference sequence.
    /// </summary>
    /// <remarks>
    /// <para>The sequences are globally aligned with affine gap costs
    /// (<c>SequenceAligner.GlobalAlignAffine</c>, Gotoh 1982) using
    /// <see cref="HaplotypeToReferenceScoring"/>, and the alignment is converted to events by
    /// <see cref="CallVariantsFromAlignment"/>: one SNP per mismatching column and <b>one insertion or
    /// deletion per contiguous gap run</b>, as in GATK HaplotypeCaller's <c>EventMap</c> (one event per
    /// I/D CIGAR element) and in VCF, where a k-base indel is a single allele (VCFv4.3 §1.1:
    /// "a deletion of 2 bases (TC)").</para>
    /// <para><b>Indel placement.</b> The traceback prefers the substitution state, which places a gap
    /// at its leftmost equivalent column, so a single indel is <i>left-aligned</i> in the sense of Tan,
    /// Abecasis &amp; Kang (2015, Bioinformatics 31:2202, doi:10.1093/bioinformatics/btv112); this is
    /// cross-checked against <c>bcftools norm</c> in the unit tests.</para>
    /// </remarks>
    /// <param name="reference">Reference DNA sequence.</param>
    /// <param name="query">Query DNA sequence to compare.</param>
    /// <returns>Collection of detected variants.</returns>
    public static IEnumerable<Variant> CallVariants(DnaSequence reference, DnaSequence query)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);

        return CallVariantsCore(reference, query, HaplotypeToReferenceScoring);
    }

    /// <summary>
    /// <see cref="CallVariants(DnaSequence, DnaSequence)"/> with caller-supplied affine scoring
    /// (a gap of length k scores <c>GapOpen + k*GapExtend</c>).
    /// </summary>
    public static IEnumerable<Variant> CallVariants(DnaSequence reference, DnaSequence query, ScoringMatrix scoring)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(scoring);

        return CallVariantsCore(reference, query, scoring);
    }

    /// <summary>
    /// Detects variants from aligned sequences.
    /// </summary>
    /// <remarks>
    /// Columns are classified literally: reference gap → insertion, query gap → deletion,
    /// differing bases → SNP. A contiguous run of insertion (deletion) columns is <b>one</b> variant whose
    /// <see cref="Variant.AlternateAllele"/> (<see cref="Variant.ReferenceAllele"/>) holds all inserted
    /// (deleted) bases, the other allele being <c>"-"</c>; all-gap columns are ignored. Bases are compared case-insensitively (VCF v4.3 §1.6.1: REF/ALT bases
    /// "must be one of A,C,G,T,N (case insensitive)"), so a soft-masked lowercase base aligned to the
    /// same uppercase base is a match, not a SNP; alleles are reported as they appear in the input.
    /// The alignment supplied by the caller is reported as-is — indels are <i>not</i> re-positioned, so
    /// a gap placed right of its leftmost equivalent column is reported at that column
    /// (use <see cref="CallVariants"/> for left-aligned indels).
    /// </remarks>
    /// <param name="alignedReference">Aligned reference sequence (may contain gaps).</param>
    /// <param name="alignedQuery">Aligned query sequence (may contain gaps).</param>
    /// <returns>Collection of detected variants.</returns>
    public static IEnumerable<Variant> CallVariantsFromAlignment(
        string alignedReference,
        string alignedQuery)
    {
        if (string.IsNullOrEmpty(alignedReference) || string.IsNullOrEmpty(alignedQuery))
            return Enumerable.Empty<Variant>();
        if (alignedReference.Length != alignedQuery.Length)
            throw new ArgumentException("Aligned sequences must have the same length.");
        return CallVariantsFromAlignmentCore(alignedReference, alignedQuery);
    }

    private static IEnumerable<Variant> CallVariantsFromAlignmentCore(
        string alignedReference,
        string alignedQuery)
    {
        int refPos = 0;
        int queryPos = 0;

        // Pending indel: the current run of same-type gap columns.
        var indelBases = new System.Text.StringBuilder();
        var indelType = VariantType.Insertion;
        int indelRefPos = 0;
        int indelQueryPos = 0;

        Variant TakeIndel()
        {
            string bases = indelBases.ToString();
            indelBases.Clear();
            return indelType == VariantType.Insertion
                ? new Variant(indelRefPos, GapAllele, bases, VariantType.Insertion, indelQueryPos)
                : new Variant(indelRefPos, bases, GapAllele, VariantType.Deletion, indelQueryPos);
        }

        for (int i = 0; i < alignedReference.Length; i++)
        {
            char refBase = alignedReference[i];
            char queryBase = alignedQuery[i];
            bool refGap = refBase == GapChar;
            bool queryGap = queryBase == GapChar;

            if (refGap && queryGap)
                continue; // padding column: advances neither coordinate

            if (refGap || queryGap)
            {
                var type = refGap ? VariantType.Insertion : VariantType.Deletion;
                if (indelBases.Length > 0 && indelType != type)
                    yield return TakeIndel();
                if (indelBases.Length == 0)
                {
                    indelType = type;
                    indelRefPos = refPos;
                    indelQueryPos = queryPos;
                }

                if (refGap) { indelBases.Append(queryBase); queryPos++; }
                else { indelBases.Append(refBase); refPos++; }
                continue;
            }

            if (indelBases.Length > 0)
                yield return TakeIndel();

            if (char.ToUpperInvariant(refBase) != char.ToUpperInvariant(queryBase))
            {
                yield return new Variant(
                    Position: refPos,
                    ReferenceAllele: refBase.ToString(),
                    AlternateAllele: queryBase.ToString(),
                    Type: VariantType.SNP,
                    QueryPosition: queryPos);
            }

            refPos++;
            queryPos++;
        }

        if (indelBases.Length > 0)
            yield return TakeIndel();
    }

    private static IEnumerable<Variant> CallVariantsCore(DnaSequence reference, DnaSequence query, ScoringMatrix scoring)
    {
        // Align sequences first
        var alignment = SequenceAligner.GlobalAlignAffine(reference, query, scoring);

        return CallVariantsFromAlignment(alignment.AlignedSequence1, alignment.AlignedSequence2);
    }

    #endregion

    #region SNP Detection

    /// <summary>
    /// Detects only SNPs (Single Nucleotide Polymorphisms): globally aligns the inputs
    /// (<see cref="CallVariants"/>) and keeps the <see cref="VariantType.SNP"/> columns.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="reference"/> or <paramref name="query"/> is null.</exception>
    public static IEnumerable<Variant> FindSnps(DnaSequence reference, DnaSequence query)
    {
        return CallVariants(reference, query).Where(v => v.Type == VariantType.SNP);
    }

    /// <summary>
    /// Detects SNPs from already-aligned (positionally corresponding) sequences, without running an
    /// alignment.
    /// </summary>
    /// <remarks>
    /// <para>Delegates to <see cref="CallVariantsFromAlignment"/> and keeps only
    /// <see cref="VariantType.SNP"/> columns, so the positional comparison has a single implementation.
    /// For gap-free inputs every differing index <c>i</c> yields one SNP with <c>Position == QueryPosition == i</c>
    /// (the Hamming mismatch set). Consequences of the shared contract:</para>
    /// <list type="bullet">
    /// <item>Bases are compared case-insensitively (VCF v4.3 §1.6.1: REF/ALT bases "A,C,G,T,N (case
    /// insensitive)"), so a soft-masked <c>a</c> against <c>A</c> is a match; alleles are reported as given.</item>
    /// <item>Gap columns (<c>'-'</c>) are indels, not substitutions, and are never reported as SNPs; positions
    /// are ungapped reference/query coordinates.</item>
    /// <item>The inputs must have equal length: the Hamming mismatch set is defined only for sequences of the
    /// same length, so unequal lengths throw <see cref="ArgumentException"/> (as SciPy
    /// <c>spatial.distance.hamming</c> and scikit-bio <c>Sequence.mismatches</c> do) instead of silently
    /// ignoring the unmatched tail. Use <see cref="FindSnps"/> for un-aligned inputs.</item>
    /// </list>
    /// </remarks>
    /// <param name="reference">Aligned reference sequence.</param>
    /// <param name="query">Aligned query sequence (same length as <paramref name="reference"/>).</param>
    /// <returns>SNPs only; empty when either input is null or empty.</returns>
    /// <exception cref="ArgumentException">Both inputs are non-empty and their lengths differ.</exception>
    public static IEnumerable<Variant> FindSnpsDirect(string reference, string query)
    {
        return CallVariantsFromAlignment(reference, query).Where(v => v.Type == VariantType.SNP);
    }

    #endregion

    #region Indel Detection

    /// <summary>
    /// Detects only insertions: <see cref="CallVariants(DnaSequence, DnaSequence)"/> events of type
    /// <see cref="VariantType.Insertion"/> (one per inserted block; <c>ReferenceAllele = "-"</c>,
    /// <c>Position</c> = 0-based index of the reference base before which the block is inserted).
    /// </summary>
    public static IEnumerable<Variant> FindInsertions(DnaSequence reference, DnaSequence query)
    {
        return CallVariants(reference, query).Where(v => v.Type == VariantType.Insertion);
    }

    /// <summary>
    /// Detects only deletions: one variant per deleted block (<c>AlternateAllele = "-"</c>,
    /// <c>Position</c> = 0-based index of the first deleted reference base).
    /// </summary>
    public static IEnumerable<Variant> FindDeletions(DnaSequence reference, DnaSequence query)
    {
        return CallVariants(reference, query).Where(v => v.Type == VariantType.Deletion);
    }

    /// <summary>
    /// Detects insertions and deletions (indels).
    /// </summary>
    public static IEnumerable<Variant> FindIndels(DnaSequence reference, DnaSequence query)
    {
        return CallVariants(reference, query)
            .Where(v => v.Type == VariantType.Insertion || v.Type == VariantType.Deletion);
    }

    #endregion

    #region Mutation Classification

    /// <summary>
    /// Classifies a SNP as transition or transversion with the canonical
    /// <see cref="SubstitutionClassifier"/> (case-insensitive, as <c>bcftools stats</c>); non-SNPs, a base
    /// replaced by itself and SNPs involving a base other than A/C/G/T (e.g. N) are <see cref="MutationType.Other"/>.
    /// </summary>
    /// <param name="variant">The SNP variant to classify.</param>
    /// <returns>Mutation type classification.</returns>
    public static MutationType ClassifyMutation(Variant variant)
    {
        if (variant.Type != VariantType.SNP)
            return MutationType.Other;

        return SubstitutionClassifier.Classify(variant.ReferenceAllele[0], variant.AlternateAllele[0]) switch
        {
            SubstitutionClass.Transition => MutationType.Transition,
            SubstitutionClass.Transversion => MutationType.Transversion,
            _ => MutationType.Other
        };
    }

    /// <summary>
    /// Calculates the transition/transversion ratio (Ti/Tv).
    /// </summary>
    /// <returns>
    /// Transitions / transversions over the SNPs; 0 when there is no transversion (also with transitions
    /// present), as <c>bcftools stats</c> prints it (<c>vcfstats.c</c>: <c>tv?(float)ts/tv:0</c>).
    /// </returns>
    public static double CalculateTiTvRatio(IEnumerable<Variant> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        int transitions = 0;
        int transversions = 0;

        foreach (var variant in variants.Where(v => v.Type == VariantType.SNP))
        {
            var mutationType = ClassifyMutation(variant);
            if (mutationType == MutationType.Transition)
                transitions++;
            else if (mutationType == MutationType.Transversion)
                transversions++;
        }

        return transversions > 0 ? (double)transitions / transversions : 0;
    }

    #endregion

    #region Variant Statistics

    /// <summary>
    /// Calculates comprehensive variant statistics.
    /// </summary>
    public static VariantStatistics CalculateStatistics(
        DnaSequence reference,
        DnaSequence query)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);

        var variants = CallVariants(reference, query).ToList();

        int snps = variants.Count(v => v.Type == VariantType.SNP);
        int insertions = variants.Count(v => v.Type == VariantType.Insertion);
        int deletions = variants.Count(v => v.Type == VariantType.Deletion);

        double titvRatio = CalculateTiTvRatio(variants);
        double variantDensity = reference.Length > 0
            ? (double)variants.Count / reference.Length * 1000
            : 0;

        return new VariantStatistics(
            TotalVariants: variants.Count,
            Snps: snps,
            Insertions: insertions,
            Deletions: deletions,
            TiTvRatio: titvRatio,
            VariantDensity: variantDensity,
            ReferenceLength: reference.Length,
            QueryLength: query.Length);
    }

    #endregion

    #region Variant Effect Prediction

    /// <summary>
    /// Predicts the effect of a variant in a coding sequence (standard genetic code), using the Ensembl VEP
    /// consequence rules of <see cref="VariantAnnotator.PredictFunctionalImpact"/> on a single-exon transcript
    /// spanning <paramref name="codingSequence"/>; the most severe protein-level consequence is returned
    /// (<c>protein_altering_variant</c> as <see cref="VariantEffect.Missense"/>,
    /// <c>stop_retained_variant</c> / <c>start_retained_variant</c> as <see cref="VariantEffect.Synonymous"/>).
    /// </summary>
    /// <param name="variant">The variant; <c>"-"</c> alleles or VCF-style padded alleles. Its
    /// <see cref="Variant.Position"/> is not used.</param>
    /// <param name="codingSequence">The complete coding sequence, starting at the initiation codon.</param>
    /// <param name="variantPosition">0-based index in the coding sequence of the first reference-allele base
    /// (for an empty reference allele: of the base the insertion precedes).</param>
    /// <returns>The effect; <see cref="VariantEffect.Unknown"/> outside the sequence or when no protein-level
    /// consequence can be determined (incomplete or ambiguous codon).</returns>
    public static VariantEffect PredictEffect(
        Variant variant,
        DnaSequence codingSequence,
        int variantPosition)
    {
        ArgumentNullException.ThrowIfNull(codingSequence);

        string seq = codingSequence.Sequence;
        if (variantPosition < 0 || variantPosition >= seq.Length)
            return VariantEffect.Unknown;

        var exon = new[] { (1, seq.Length) };
        var transcript = new VariantAnnotator.Transcript("CDS", "CDS", "CDS", "CDS", 1, seq.Length, '+',
            exon, exon, 1, seq.Length);
        var impact = VariantAnnotator.PredictFunctionalImpact(
            new VariantAnnotator.Variant("CDS", variantPosition + 1, variant.ReferenceAllele, variant.AlternateAllele,
                VariantAnnotator.ClassifyVariant(variant.ReferenceAllele, variant.AlternateAllele)),
            transcript,
            seq);

        foreach (var term in impact.Consequences)
        {
            VariantEffect? effect = term switch
            {
                VariantAnnotator.ConsequenceType.StopGained => VariantEffect.Nonsense,
                VariantAnnotator.ConsequenceType.FrameshiftVariant => VariantEffect.Frameshift,
                VariantAnnotator.ConsequenceType.StopLost => VariantEffect.StopLoss,
                VariantAnnotator.ConsequenceType.StartLost => VariantEffect.StartLost,
                VariantAnnotator.ConsequenceType.InframeInsertion => VariantEffect.InframeInsertion,
                VariantAnnotator.ConsequenceType.InframeDeletion => VariantEffect.InframeDeletion,
                VariantAnnotator.ConsequenceType.MissenseVariant
                    or VariantAnnotator.ConsequenceType.ProteinAlteringVariant => VariantEffect.Missense,
                VariantAnnotator.ConsequenceType.SynonymousVariant
                    or VariantAnnotator.ConsequenceType.StopRetained
                    or VariantAnnotator.ConsequenceType.StartRetained => VariantEffect.Synonymous,
                _ => default(VariantEffect?)
            };

            if (effect is not { } mapped)
                continue;

            // SO:0001589: a net length change that is not a multiple of three is never in frame. (VEP reports
            // inframe_insertion with stop_retained_variant for some such insertions into an incomplete
            // coding sequence.)
            bool inframe = mapped is VariantEffect.InframeInsertion or VariantEffect.InframeDeletion;
            int netLength = AlleleBases(variant.AlternateAllele).Length - AlleleBases(variant.ReferenceAllele).Length;
            return inframe && netLength % 3 != 0 ? VariantEffect.Frameshift : mapped;
        }

        return VariantEffect.Unknown;
    }

    /// <summary>
    /// Annotates all variants in a coding sequence.
    /// </summary>
    public static IEnumerable<AnnotatedVariant> AnnotateVariants(
        DnaSequence reference,
        DnaSequence query,
        bool isCodingSequence = false)
    {
        ArgumentNullException.ThrowIfNull(reference);
        ArgumentNullException.ThrowIfNull(query);
        return AnnotateVariantsCore(reference, query, isCodingSequence);
    }

    private static IEnumerable<AnnotatedVariant> AnnotateVariantsCore(DnaSequence reference, DnaSequence query, bool isCodingSequence)
    {
        foreach (var variant in CallVariants(reference, query))
        {
            var effect = isCodingSequence
                ? PredictEffect(variant, reference, variant.Position)
                : VariantEffect.Unknown;

            var mutationType = variant.Type == VariantType.SNP
                ? ClassifyMutation(variant)
                : MutationType.Other;

            yield return new AnnotatedVariant(
                Variant: variant,
                Effect: effect,
                MutationType: mutationType);
        }
    }

    #endregion

    #region VCF Output

    /// <summary>
    /// Formats variants as VCF (Variant Call Format) v4.2 lines.
    /// </summary>
    /// <remarks>
    /// VCF requires a non-empty REF and, for a simple insertion or deletion, "the base before the event"
    /// (VCF spec, REF field). A <see cref="Variant"/> with an empty (<c>"-"</c>) allele does not carry that
    /// base, so such records need <see cref="ToVcfLines(IEnumerable{Variant}, DnaSequence, string, string)"/>.
    /// FILTER is <c>.</c> (no filters applied) and GT is haploid <c>1</c> (the query is a single sequence).
    /// </remarks>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException">A variant has an empty (<c>"-"</c>) allele (raised on enumeration).</exception>
    public static IEnumerable<string> ToVcfLines(
        IEnumerable<Variant> variants,
        string chromosome = "chr1",
        string sampleName = "SAMPLE")
    {
        ArgumentNullException.ThrowIfNull(variants);
        return ToVcfLinesCore(variants.Select(ToUnpaddedRecord), chromosome, sampleName);
    }

    /// <summary>
    /// Formats variants as VCF v4.2 lines, padding insertions and deletions against the reference.
    /// </summary>
    /// <remarks>
    /// An indel is written with the reference base before the event (POS = that base, 1-based), or with
    /// the base after it when the event is at position 1 (VCF spec, REF field) — e.g. reference
    /// <c>ATGCAT</c> with <c>T</c> inserted before index 3 gives <c>POS=3 REF=G ALT=GT</c>. Records whose
    /// REF spans overlap (a SNP on the padding base, or adjacent deletion and insertion) are combined into
    /// one allele as GATK <c>EventMap.makeCompoundEvents</c> does, then trimmed to its parsimonious form (Tan
    /// et al. 2015). Output is ordered by position.
    /// </remarks>
    /// <param name="variants">Variants in 0-based reference coordinates, as produced by <see cref="CallVariants(DnaSequence, DnaSequence)"/>.</param>
    /// <param name="reference">The reference the variants were called against.</param>
    /// <param name="chromosome">CHROM column.</param>
    /// <param name="sampleName">Sample column name.</param>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> or <paramref name="reference"/> is null.</exception>
    /// <exception cref="ArgumentException">A variant does not match the reference, or has no base to pad with.</exception>
    public static IEnumerable<string> ToVcfLines(
        IEnumerable<Variant> variants,
        DnaSequence reference,
        string chromosome = "chr1",
        string sampleName = "SAMPLE")
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(reference);
        var edits = ToPaddedEdits(variants, reference.Sequence);
        return ToVcfLinesCore(ToPaddedRecords(edits, reference.Sequence), chromosome, sampleName);
    }

    // One variant as an edit of reference[Start, Start+Length), with the REF span its VCF record covers.
    private readonly record struct PaddedEdit(int Start, int Length, string Alt, int SpanStart, int SpanEnd);

    private static string AlleleBases(string allele) => allele == GapAllele ? string.Empty : allele;

    private static (int Start, string Ref, string Alt) ToUnpaddedRecord(Variant variant)
    {
        string refAllele = AlleleBases(variant.ReferenceAllele);
        string altAllele = AlleleBases(variant.AlternateAllele);
        if (refAllele.Length == 0 || altAllele.Length == 0)
            throw new ArgumentException(
                $"The {variant.Type} at position {variant.Position} has an empty allele; VCF needs the adjacent " +
                "reference base. Use the ToVcfLines overload that takes the reference sequence.",
                nameof(variant));
        return (variant.Position, refAllele, altAllele);
    }

    private static List<PaddedEdit> ToPaddedEdits(IEnumerable<Variant> variants, string reference)
    {
        // Each variant is an edit of reference[Position, Position+Length) and a span that also covers
        // the padding base when one of its alleles is empty.
        var edits = new List<PaddedEdit>();
        foreach (var variant in variants)
        {
            string refAllele = AlleleBases(variant.ReferenceAllele);
            string altAllele = AlleleBases(variant.AlternateAllele);
            int start = variant.Position;
            int end = start + refAllele.Length;
            if (start < 0 || end > reference.Length ||
                !reference.AsSpan(start, refAllele.Length).Equals(refAllele, StringComparison.OrdinalIgnoreCase))
                throw new ArgumentException(
                    $"REF allele '{variant.ReferenceAllele}' does not match the reference at position {start}.",
                    nameof(variants));

            int spanStart = start, spanEnd = end;
            if (refAllele.Length == 0 || altAllele.Length == 0)
            {
                if (start > 0) spanStart--;
                else if (end < reference.Length) spanEnd++;
                else if (altAllele.Length == 0)
                    throw new ArgumentException(
                        "A deletion of the whole reference has no VCF representation (no base to pad with).",
                        nameof(variants));
            }

            edits.Add(new PaddedEdit(start, refAllele.Length, altAllele, spanStart, spanEnd));
        }

        return edits.OrderBy(e => e.SpanStart).ThenBy(e => e.Start).ThenBy(e => e.Length).ToList();
    }

    private static IEnumerable<(int Start, string Ref, string Alt)> ToPaddedRecords(
        List<PaddedEdit> ordered,
        string reference)
    {
        for (int first = 0; first < ordered.Count;)
        {
            int spanStart = ordered[first].SpanStart;
            int spanEnd = ordered[first].SpanEnd;
            int editedEnd = ordered[first].Start + ordered[first].Length;
            int next = first + 1;
            // Combine records that overlap on the reference but edit different bases.
            while (next < ordered.Count && ordered[next].SpanStart < spanEnd && ordered[next].Start >= editedEnd)
            {
                spanEnd = Math.Max(spanEnd, ordered[next].SpanEnd);
                editedEnd = ordered[next].Start + ordered[next].Length;
                next++;
            }

            var alt = new System.Text.StringBuilder();
            int cursor = spanStart;
            for (int k = first; k < next; k++)
            {
                alt.Append(reference, cursor, ordered[k].Start - cursor).Append(ordered[k].Alt);
                cursor = ordered[k].Start + ordered[k].Length;
            }
            alt.Append(reference, cursor, spanEnd - cursor);

            yield return Parsimonious(spanStart, reference[spanStart..spanEnd], alt.ToString());
            first = next;
        }
    }

    // Tan et al. (2015) parsimony: a combined (deletion + insertion) allele must not keep bases shared by
    // REF and ALT while both have at least two.
    private static (int Start, string Ref, string Alt) Parsimonious(int start, string refAllele, string altAllele)
    {
        while (refAllele.Length > 1 && altAllele.Length > 1 &&
               char.ToUpperInvariant(refAllele[^1]) == char.ToUpperInvariant(altAllele[^1]))
        {
            refAllele = refAllele[..^1];
            altAllele = altAllele[..^1];
        }

        while (refAllele.Length > 1 && altAllele.Length > 1 &&
               char.ToUpperInvariant(refAllele[0]) == char.ToUpperInvariant(altAllele[0]))
        {
            refAllele = refAllele[1..];
            altAllele = altAllele[1..];
            start++;
        }

        return (start, refAllele, altAllele);
    }

    private static IEnumerable<string> ToVcfLinesCore(
        IEnumerable<(int Start, string Ref, string Alt)> records,
        string chromosome,
        string sampleName)
    {
        // VCF header
        yield return "##fileformat=VCFv4.2";
        yield return $"##source=Seqeron.Genomics";
        yield return "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">";
        yield return $"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sampleName}";

        foreach (var (start, refAllele, altAllele) in records)
        {
            yield return $"{chromosome}\t{start + 1}\t.\t{refAllele}\t{altAllele}\t.\t.\t.\tGT\t1";
        }
    }

    #endregion
}

/// <summary>
/// Type of genetic variant.
/// </summary>
public enum VariantType
{
    SNP,
    Insertion,
    Deletion,
    MNP,  // Multi-nucleotide polymorphism
    Complex
}

/// <summary>
/// Type of point mutation.
/// </summary>
public enum MutationType
{
    Transition,    // Purine <-> Purine or Pyrimidine <-> Pyrimidine
    Transversion,  // Purine <-> Pyrimidine
    Other
}

/// <summary>
/// Effect of a variant on protein.
/// </summary>
public enum VariantEffect
{
    Synonymous,    // No amino acid change
    Missense,      // Amino acid change
    Nonsense,      // Creates stop codon
    StopLoss,      // Removes stop codon
    Frameshift,    // Insertion/deletion causes frameshift
    Unknown,
    InframeInsertion, // Insertion of a multiple of three bases (SO:0001821)
    InframeDeletion,  // Deletion of a multiple of three bases (SO:0001822)
    /// <summary>The initiation codon is lost (SO:0002012).</summary>
    StartLost
}

/// <summary>
/// A detected genetic variant. <see cref="Position"/> is 0-based (internal/array convention).
/// </summary>
/// <remarks>
/// The VCF specification uses 1-based POS coordinates (VCFv4.2/4.3 §1.4.1, "the reference
/// position, with the 1st base having position 1"). Use <see cref="VcfPosition"/> for the
/// VCF coordinate of a SNP. Insertions and deletions use the allele <c>"-"</c> here; their VCF record is
/// padded with an adjacent base (so its POS differs) and is produced by
/// <see cref="VariantCaller.ToVcfLines(IEnumerable{Variant}, DnaSequence, string, string)"/>.
/// Source: VCF v4.3 specification, https://samtools.github.io/hts-specs/VCFv4.3.pdf .
/// </remarks>
public readonly record struct Variant(
    int Position,
    string ReferenceAllele,
    string AlternateAllele,
    VariantType Type,
    int QueryPosition)
{
    /// <summary>
    /// The variant position in VCF 1-based POS coordinates (= <see cref="Position"/> + 1).
    /// Opt-in accessor for callers that consume the record directly and want the VCF
    /// convention without re-deriving the +1 offset. VCF v4.3 §1.4.1.
    /// </summary>
    public int VcfPosition => Position + 1;
}

/// <summary>
/// A variant with functional annotation.
/// </summary>
public readonly record struct AnnotatedVariant(
    Variant Variant,
    VariantEffect Effect,
    MutationType MutationType);

/// <summary>
/// Statistics about variants between two sequences.
/// </summary>
/// <param name="TotalVariants">Number of variants (one per substitution column or indel block).</param>
/// <param name="Snps">Single-nucleotide substitutions.</param>
/// <param name="Insertions">Insertion events.</param>
/// <param name="Deletions">Deletion events.</param>
/// <param name="TiTvRatio">Transitions / transversions; 0 when there is no transversion.</param>
/// <param name="VariantDensity">Variants per kilobase of reference: 1000 × <paramref name="TotalVariants"/> /
/// <paramref name="ReferenceLength"/> (0 for an empty reference).</param>
/// <param name="ReferenceLength">Reference length in bases.</param>
/// <param name="QueryLength">Query length in bases.</param>
public readonly record struct VariantStatistics(
    int TotalVariants,
    int Snps,
    int Insertions,
    int Deletions,
    double TiTvRatio,
    double VariantDensity,
    int ReferenceLength,
    int QueryLength);
