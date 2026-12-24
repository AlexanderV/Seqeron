using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

public static partial class MutantProteinBuilder
{
    /// <summary>The variant in transcript sense: index of its first base in <c>CdsWithStop</c> and the alleles (transcript-sense strand).</summary>
    private readonly record struct Placement(int TsStart, string TsRef, string TsAlt);

    /// <summary>Everything the effect classification needs about one wild-type transcript and genetic code.</summary>
    private readonly record struct EffectContext(
        WildTypeTranscript WildType, GeneticCode Code, bool StartKnown, string WtProtein, bool HasStop);

    #region ApplyVariant

    /// <summary>
    /// Applies a single-nucleotide or multi-nucleotide variant (REF and ALT of equal length, forward strand, 1-based) to a transcript:
    /// maps it through the exons (codons split across an exon junction included; alleles are complemented on the minus strand), checks
    /// REF against the genome base of the wild-type CDS first (pVACseq stops on a mismatch; reported as
    /// <see cref="MutantProteinStatus.ReferenceMismatch"/>), translates the mutated codons and classifies the effect with the VEP
    /// rules (<c>TranscriptVariationAllele.pm</c> / <c>VariationEffect.pm</c>): start loss of the initiation codon, nonsense, synonymous,
    /// stop retained, stop loss with read-through into the 3'UTR (<c>extTer&lt;k&gt;</c>, <c>k</c> = first stop index - 1 - reference length;
    /// <c>extTer?</c> when the 3'UTR, cut to a multiple of 3 as varcode does, has no in-frame stop), or missense / delins.
    /// The HGVS name follows den Dunnen et al. 2016: nonsense is a substitution to <c>Ter</c>, consecutive changed residues are one
    /// <c>delins</c>, a start-codon change is <c>p.Met1?</c>. Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <remarks>
    /// Not modelled (reported as <see cref="MutantProteinStatus.Unsupported"/>): indels (REF / ALT length differ), selenocysteine and
    /// transcripts whose wild-type protein has an internal stop, a trailing incomplete codon, variants that straddle the CDS boundary.
    /// A variant on another contig or outside the coding sequence (UTR, intron) is <see cref="MutantProteinStatus.NotCoding"/>.
    /// No new initiation site is inferred after start loss.
    /// </remarks>
    /// <param name="variant">The variant (SNV / MNV; <c>Reference</c> / <c>Alternate</c> on the forward strand).</param>
    /// <param name="model">Transcript model.</param>
    /// <param name="wildType">Wild type built from <paramref name="model"/> by <see cref="BuildWildType"/>.</param>
    /// <param name="code">Genetic code; null = table 1, table 2 on <c>MT</c> / <c>chrM</c> / <c>M</c>. The wild-type protein is re-translated with it.</param>
    /// <returns>The effect, mutant protein, protein position and HGVS names.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="model"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="wildType"/> is empty or belongs to another transcript.</exception>
    public static MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, WildTypeTranscript wildType, GeneticCode? code = null)
    {
        ArgumentNullException.ThrowIfNull(model);
        if (wildType.Cds is null || wildType.CdsWithStop is null || wildType.Protein is null)
            throw new ArgumentException("The wild-type transcript is empty.", nameof(wildType));
        if (!string.Equals(wildType.TranscriptId, model.Transcript.TranscriptId, StringComparison.Ordinal))
            throw new ArgumentException($"The wild type belongs to {wildType.TranscriptId}, not to {model.Transcript.TranscriptId}.", nameof(wildType));

        code ??= DefaultCode(model.Transcript.Chromosome);
        if (!string.Equals(variant.Chromosome, model.Transcript.Chromosome, StringComparison.Ordinal))
            return Failure(MutantProteinStatus.NotCoding, wildType, $"The variant is on contig '{variant.Chromosome}', the transcript on '{model.Transcript.Chromosome}'.");
        if (!IsSnvOrMnv(variant))
            return Failure(MutantProteinStatus.Unsupported, wildType, "Only SNV / MNV (REF and ALT of equal length over A, C, G, T) are modelled; indels belong to NEO-FRAMESHIFT-001 / NEO-INFRAME-001.");

        var layout = new CodingLayout(model);
        var (placement, failure) = Locate(variant, layout, wildType);
        if (failure is { } located)
            return located;

        bool startKnown = StartKnown(model, wildType.Cds, code);
        var context = new EffectContext(wildType, code, startKnown, TranslateProtein(wildType.Cds, code, startKnown), wildType.CdsWithStop.Length > wildType.Cds.Length);
        if (CheckSupported(model, context, placement!.Value) is { } unsupported)
            return unsupported;
        return Classify(context, placement.Value);
    }

    /// <summary>
    /// Builds the wild type from the genome (<see cref="BuildWildType"/>) and applies the variant
    /// (<see cref="ApplyVariant(VariantAnnotator.Variant, TranscriptModel, WildTypeTranscript, GeneticCode?)"/>).
    /// Research-grade, alpha, not for clinical or diagnostic use.
    /// </summary>
    /// <param name="variant">The variant.</param>
    /// <param name="model">Transcript model.</param>
    /// <param name="fetch">Genome source, see <see cref="BuildWildType"/>.</param>
    /// <param name="code">Genetic code or null (contig default).</param>
    /// <returns>See the canonical overload; a model without CDS gives <see cref="MutantProteinStatus.NotCoding"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="model"/> or <paramref name="fetch"/> is null.</exception>
    public static MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, Func<string, int, int, string> fetch, GeneticCode? code = null)
    {
        ArgumentNullException.ThrowIfNull(model);
        ArgumentNullException.ThrowIfNull(fetch);
        if (model.CdsParts.Count == 0)
        {
            return new MutantProteinResult(MutantProteinStatus.NotCoding, null, string.Empty, null, null, null, null,
                $"Transcript {model.Transcript.TranscriptId} has no CDS.");
        }

        return ApplyVariant(variant, model, BuildWildType(model, fetch, code), code);
    }

    #endregion

    #region Placement and checks

    private static bool IsSnvOrMnv(VariantAnnotator.Variant variant) =>
        !string.IsNullOrEmpty(variant.Reference) && variant.Reference.Length == variant.Alternate?.Length
        && variant.Reference.All(IsBase) && variant.Alternate.All(IsBase);

    private static bool IsBase(char c) => char.ToUpperInvariant(c) is 'A' or 'C' or 'G' or 'T';

    private static MutantProteinResult Failure(MutantProteinStatus status, WildTypeTranscript wildType, string message) =>
        new(status, null, wildType.Protein ?? string.Empty, null, null, null, null, message);

    // Maps the variant bases to indices of CdsWithStop, checks that they are coding, contiguous, and that REF equals the genome.
    private static (Placement? Placement, MutantProteinResult? Failure) Locate(VariantAnnotator.Variant variant, CodingLayout layout, WildTypeTranscript wt)
    {
        string reference = variant.Reference.ToUpperInvariant();
        string alternate = variant.Alternate.ToUpperInvariant();
        int length = reference.Length;
        var index = Enumerable.Range(0, length).Select(i => layout.IndexOf(variant.Position + i)).ToArray();
        int inside = index.Count(i => i >= 0 && i < wt.CdsWithStop.Length);
        if (inside == 0)
            return (null, Failure(MutantProteinStatus.NotCoding, wt, $"{variant.Chromosome}:{variant.Position} is not inside the coding sequence (UTR, intron or outside the transcript)."));
        int step = layout.Minus ? -1 : 1;
        if (inside < length || Enumerable.Range(1, length - 1).Any(i => index[i] - index[i - 1] != step))
            return (null, Failure(MutantProteinStatus.Unsupported, wt, $"The variant {variant.Chromosome}:{variant.Position} {reference}>{alternate} straddles the boundary of the coding sequence or an exon."));

        var placement = layout.Minus
            ? new Placement(index[length - 1], SequenceExtensions.ReverseComplementAcgt(reference), SequenceExtensions.ReverseComplementAcgt(alternate))
            : new Placement(index[0], reference, alternate);
        string found = wt.CdsWithStop.Substring(placement.TsStart, length);
        if (!string.Equals(found, placement.TsRef, StringComparison.Ordinal))
        {
            string genome = layout.Minus ? SequenceExtensions.ReverseComplementAcgt(found) : found;
            return (null, Failure(MutantProteinStatus.ReferenceMismatch, wt,
                $"Reference allele mismatch at {variant.Chromosome}:{variant.Position}: the genome has '{genome}' (forward strand), the variant REF is '{reference}'."));
        }

        return (placement, null);
    }

    // Declared limits that must not produce a silently wrong protein (A5): selenocysteine, internal stop, incomplete codon.
    private static MutantProteinResult? CheckSupported(TranscriptModel model, EffectContext context, Placement placement)
    {
        var wt = context.WildType;
        if (model.Tags.Contains("seleno"))
            return Failure(MutantProteinStatus.Unsupported, wt, "Selenocysteine transcript (seleno tag / Selenocysteine feature): in-frame UGA codons are not modelled.");
        if (context.WtProtein.Contains('*'))
            return Failure(MutantProteinStatus.Unsupported, wt, "The wild-type protein has an internal stop codon (polymorphic pseudogene or selenoprotein); pVACtools skips such transcripts.");
        if (context.HasStop && wt.Cds.Length % 3 != 0)
            return Failure(MutantProteinStatus.Unsupported, wt, $"The CDS length {wt.Cds.Length} is not a multiple of 3 although a stop codon is annotated.");
        int wholeEnd = wt.Cds.Length - wt.Cds.Length % 3;
        if (!context.HasStop && placement.TsStart + placement.TsRef.Length > wholeEnd)
            return Failure(MutantProteinStatus.Unsupported, wt, "The variant is in the trailing incomplete codon of the CDS (VEP incomplete_terminal_codon_variant).");
        return null;
    }

    #endregion

    #region Effect classification

    private static MutantProteinResult Classify(EffectContext ctx, Placement placement)
    {
        string cdsWithStop = ctx.WildType.CdsWithStop;
        int length = placement.TsRef.Length;
        string alt = string.Concat(cdsWithStop.AsSpan(0, placement.TsStart), placement.TsAlt, cdsWithStop.AsSpan(placement.TsStart + length));
        int c0 = placement.TsStart / 3, c1 = (placement.TsStart + length - 1) / 3;
        int proteinLength = ctx.WtProtein.Length;

        // VEP start_lost: the initiation codon is changed. varcode / HGVS: no protein is inferred, p.Met1?.
        if (ctx.StartKnown && c0 == 0 && Codon(alt, 0) != Codon(cdsWithStop, 0))
            return new MutantProteinResult(MutantProteinStatus.StartLost, null, ctx.WtProtein, 1, "p.Met1?", "p.M1?", null, null);

        int lastCoding = Math.Min(c1, proteinLength - 1);
        string altResidues = string.Concat(Enumerable.Range(c0, Math.Max(0, lastCoding - c0 + 1))
                                                     .Select(c => c == 0 && ctx.StartKnown ? 'M' : ctx.Code.Translate(Codon(alt, c))));
        int stopIndex = altResidues.IndexOf('*');
        if (stopIndex >= 0)
            return Nonsense(ctx, c0, altResidues[..stopIndex]);

        string mutantCoding = string.Concat(ctx.WtProtein.AsSpan(0, c0), altResidues, ctx.WtProtein.AsSpan(Math.Max(c0, lastCoding + 1)));
        if (ctx.HasStop && c1 >= proteinLength)
            return StopCodonChanged(ctx, alt, mutantCoding);
        return Substitution(ctx, mutantCoding, c0);
    }

    private static string Codon(string sequence, int codonIndex) => sequence.Substring(3 * codonIndex, 3);

    // VEP stop_gained; HGVS: a substitution to Ter. The mutant protein is the translation up to the first stop.
    private static MutantProteinResult Nonsense(EffectContext ctx, int firstCodon, string residuesBeforeStop)
    {
        string mutant = string.Concat(ctx.WtProtein.AsSpan(0, firstCodon), residuesBeforeStop);
        int position = mutant.Length + 1;
        var (three, one) = Names(ctx.WtProtein, mutant, position);
        return new MutantProteinResult(MutantProteinStatus.Nonsense, mutant, ctx.WtProtein, position, three, one, null, null);
    }

    // The stop codon (index = protein length) is touched: stop retained (VEP stop_retained_variant) or lost (stop_lost, read-through).
    private static MutantProteinResult StopCodonChanged(EffectContext ctx, string alt, string mutantCoding)
    {
        int proteinLength = ctx.WtProtein.Length;
        if (ctx.Code.IsStopCodon(Codon(alt, proteinLength)))
            return mutantCoding == ctx.WtProtein ? StopRetained(ctx) : Substitution(ctx, mutantCoding, 0);

        // varcode / VEP: the 3'UTR is read in frame (cut to a multiple of 3) up to the first stop, or to its end.
        string utr = ctx.WildType.ThreePrimeUtr;
        string tailBases = string.Concat(alt.AsSpan(3 * proteinLength), utr.AsSpan(0, utr.Length - utr.Length % 3));
        string tail = Translator.Translate(tailBases, ctx.Code).Sequence;
        int stop = tail.IndexOf('*');
        string mutant = mutantCoding + (stop < 0 ? tail : tail[..stop]);
        int? extension = stop < 0 ? null : stop;                 // VEP _stop_loss_extra_AA: first stop index - 1 - reference length
        int position = proteinLength + 1;
        var (three, one) = Names(ctx.WtProtein, stop < 0 ? mutant : mutant + "*", position);
        return new MutantProteinResult(MutantProteinStatus.StopLost, mutant, ctx.WtProtein, position, three, one, extension, null);
    }

    private static MutantProteinResult StopRetained(EffectContext ctx)
    {
        int position = ctx.WtProtein.Length + 1;
        var (three, one) = Names(ctx.WtProtein, ctx.WtProtein, position);
        return new MutantProteinResult(MutantProteinStatus.StopRetained, ctx.WtProtein, ctx.WtProtein, position, three, one, null, null);
    }

    // Equal-length protein: synonymous (name p.Gly12=, position of the first codon) or missense / delins (first changed residue).
    private static MutantProteinResult Substitution(EffectContext ctx, string mutantCoding, int firstCodon)
    {
        string wt = ctx.WtProtein;
        int firstChanged = Enumerable.Range(0, wt.Length).FirstOrDefault(i => mutantCoding[i] != wt[i], -1);
        if (firstChanged < 0)
        {
            var (syn3, syn1) = Names(wt, wt, firstCodon + 1);
            return new MutantProteinResult(MutantProteinStatus.Synonymous, wt, wt, firstCodon + 1, syn3, syn1, null, null);
        }

        var (three, one) = Names(wt, mutantCoding, firstChanged + 1);
        return new MutantProteinResult(MutantProteinStatus.Ok, mutantCoding, wt, firstChanged + 1, three, one, null, null);
    }

    private static (string Three, string One) Names(string wt, string mutant, int position) =>
        (FormatHgvsProtein(wt, mutant, position), FormatHgvsProtein(wt, mutant, position, oneLetter: true));

    #endregion
}
