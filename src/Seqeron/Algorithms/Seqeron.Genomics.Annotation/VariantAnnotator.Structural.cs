namespace Seqeron.Genomics.Annotation;

// Consequences of a structural variant on one transcript: the predicates ensembl-variation applies to
// TranscriptStructuralVariationAllele (release/115: VariationEffect.pm, Constants.pm,
// BaseVariationFeatureOverlapAllele pre-predicates). Predicates restricted to VariationFeature (splice
// donor / acceptor / region, missense, …) are never applied to structural variants. One deviation: VEP's
// start_retained_variant predicate is true for every structural variant overlapping the start codon (no
// alternate sequence exists to test), next to start_lost; it is not reported.
public static partial class VariantAnnotator
{
    /// <summary>The structural-variant classes that ensembl-variation's predicates distinguish.</summary>
    internal enum StructuralClass
    {
        Deletion,
        Duplication,
        Insertion,
        Breakend,
        Other // inversion, complex rearrangement, copy-number variation of unknown direction
    }

    /// <summary>
    /// Terms for the closed reference interval [<paramref name="start"/>, <paramref name="end"/>] (an insertion
    /// may be given as <c>start = end + 1</c>), most severe first; <c>intergenic_variant</c> when the transcript
    /// is out of reach.
    /// </summary>
    internal static IReadOnlyList<ConsequenceType> EvaluateStructural(
        Transcript transcript, StructuralClass kind, int start, int end)
    {
        var model = new TranscriptModel(transcript, null, 1, StandardCode);
        var terms = new List<ConsequenceType>();

        bool completeOverlap = start <= model.Start && end >= model.End;
        if (!completeOverlap && !Overlaps(start, end, model.Start, model.End))
        {
            terms.Add(FlankingTerm(model, start, end));
            return terms;
        }

        bool deletion = kind == StructuralClass.Deletion;
        bool increase = kind is StructuralClass.Duplication or StructuralClass.Insertion;
        bool completeWithin = start >= model.Start && end <= model.End;

        // Tier 1: these terms exclude every other one.
        if (completeOverlap && deletion)
            return [ConsequenceType.TranscriptAblation];
        if (completeOverlap && kind == StructuralClass.Duplication)
            return [ConsequenceType.TranscriptAmplification];

        // Tier 2, as for sequence variants.
        if (model.OverlapsMatureMirna(start, end))
            return [ConsequenceType.MatureMirnaVariant];
        if (model.NonsenseMediatedDecay)
            terms.Add(ConsequenceType.NmdTranscriptVariant);

        int min = Math.Min(start, end);
        int max = Math.Max(start, end);
        if (completeOverlap)
        {
            // VEP computes no exon / intron / coding pre-predicates for a transcript the variant covers.
            if (!model.Coding)
                AddNonCodingTerm(terms, model, exonic: false);
            else if (model.ProteinCodingBiotype)
                terms.Add(ConsequenceType.CodingTranscriptVariant);
            if (increase && completeWithin)
                terms.Add(ConsequenceType.FeatureElongation);
            return Finish(terms);
        }

        var effects = EvaluateIntronEffects(model, [(start, end)], min, max);
        int stretch = model.Introns.Any(i => i.End - i.Start <= 12) ? 12 : 0;
        bool exon = model.Exons.Any(e => Overlaps(min, max, e.Start - stretch, e.End + stretch));
        bool intron = model.Introns.Any(i => Overlaps(min, max, i.Start - 3, i.End + 3));

        var cdna = model.ToCdna(start, end);
        bool withinCdna = cdna.Any(c => !c.IsGap && c.End > 0 && c.Start <= model.CdnaLength) || effects.FrameshiftIntron;

        if (intron && !exon && (model.Strand > 0 ? effects.Tract : effects.TractReverse))
            terms.Add(ConsequenceType.SplicePolypyrimidineTractVariant);
        if (effects.Intronic)
            terms.Add(ConsequenceType.IntronVariant);

        if (increase && completeWithin && withinCdna)
            terms.Add(ConsequenceType.FeatureElongation);
        // A breakpoint inside the transcript truncates it; a deletion must reach exonic sequence.
        if (kind == StructuralClass.Breakend || (deletion && withinCdna))
            terms.Add(ConsequenceType.FeatureTruncation);

        if (!model.Coding)
        {
            AddNonCodingTerm(terms, model, model.Exons.Any(e => Overlaps(start, end, e.Start, e.End)));
            return Finish(terms);
        }

        bool utr = !Overlaps(min, max, model.CodingStart, model.CodingEnd) ||
                   min < model.CodingStart || max > model.CodingEnd;
        if (utr && exon && withinCdna)
        {
            bool beforeCoding = (start == end + 1 && start == model.CodingStart) ||
                                Overlaps(start, end, model.Start, model.CodingStart - 1);
            bool afterCoding = (start == end + 1 && end == model.CodingEnd) ||
                               Overlaps(start, end, model.CodingEnd + 1, model.End);
            if (model.Strand > 0 ? beforeCoding : afterCoding)
                terms.Add(ConsequenceType.FivePrimeUtrVariant);
            if (model.Strand > 0 ? afterCoding : beforeCoding)
                terms.Add(ConsequenceType.ThreePrimeUtrVariant);
        }

        if (!Overlaps(min, max, model.CodingStart, model.CodingEnd) || !exon)
            return Finish(terms);

        var cds = model.ToCds(cdna);
        bool withinCds = cds.Any(c => !c.IsGap && c.End > 0 && c.Start <= model.CdsLength) || effects.FrameshiftIntron;
        bool insideExon = model.Exons.Any(e => start >= e.Start && end <= e.End);
        long length = (long)end - start + 1;
        bool frameshift = deletion && insideExon && length % 3 != 0;
        bool inframeDeletion = deletion && insideExon && length % 3 == 0 && cds.Count == 1 && !cds[0].IsGap;

        var (first, last) = (model.CodingStart, model.CodingStart + 2);
        var (tailFirst, tailLast) = (model.CodingEnd - 2, model.CodingEnd);
        var startCodon = model.Strand > 0 ? (First: first, Last: last) : (First: tailFirst, Last: tailLast);
        var stopCodon = model.Strand > 0 ? (First: tailFirst, Last: tailLast) : (First: first, Last: last);

        // _overlaps_start_codon: both cDNA ends of the variant must map (not in an intron or outside).
        if (!model.StartNotFound && !cdna[0].IsGap && !cdna[^1].IsGap &&
            Overlaps(cdna[0].Start, cdna[^1].End, model.CdnaCodingStart, model.CdnaCodingStart + 2) &&
            Overlaps(start, end, startCodon.First, startCodon.Last))
        {
            terms.Add(ConsequenceType.StartLost);
        }

        if (deletion && Overlaps(start, end, stopCodon.First, stopCodon.Last))
            terms.Add(ConsequenceType.StopLost);
        if (frameshift)
            terms.Add(ConsequenceType.FrameshiftVariant);
        if (inframeDeletion)
            terms.Add(ConsequenceType.InframeDeletion);
        if (withinCds && !frameshift && !inframeDeletion)
            terms.Add(ConsequenceType.CodingSequenceVariant);

        return Finish(terms);
    }
}
