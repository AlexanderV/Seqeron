using System.Text;

namespace Seqeron.Genomics.Annotation;

// VARIANT-ANNOT-001: consequence determination for one variant against one transcript.
//
// This is a port of the transcript predicates of the Ensembl Variant Effect Predictor (ensembl-variation
// release/115): Utils/VariationEffect.pm, BaseTranscriptVariationAllele::_intron_effects,
// TranscriptVariationAllele::codon/peptide, BaseVariationFeatureOverlapAllele (pre-predicates and tiers),
// ensembl-vep Parser/VCF.pm and Parser::minimise_alleles (allele trimming of indels) and ensembl Mapper::map_insert /
// TranscriptMapper (genomic → cDNA → CDS → protein coordinates). VEP is run without 3' shifting.
public static partial class VariantAnnotator
{
    /// <summary>VEP's UPSTREAM_DISTANCE and DOWNSTREAM_DISTANCE (MAX_DISTANCE_FROM_TRANSCRIPT = 5000).</summary>
    private const int MaxDistanceFromTranscript = 5000;

    private readonly record struct Coord(bool IsGap, int Start, int End);

    // Transcript geometry and (when a reference window is supplied) spliced sequences, all in transcript sense.
    private sealed class TranscriptModel
    {
        public readonly int Strand;
        public readonly int Start;
        public readonly int End;
        public readonly (int Start, int End)[] Exons;   // genomic order
        public readonly (int Start, int End)[] Introns; // genomic order
        public readonly int CdnaLength;
        public readonly bool Coding;
        public readonly int CodingStart;                // genomic
        public readonly int CodingEnd;                  // genomic
        public readonly int CdnaCodingStart;
        public readonly int CdnaCodingEnd;
        public readonly int CdsLength;                  // includes PhasePadding
        public readonly int PhasePadding;               // N added 5' of an incomplete CDS
        public readonly bool StartNotFound;             // cds_start_NF
        public readonly bool EndNotFound;               // cds_end_NF
        public readonly string? Translateable;
        public readonly string? Utr5;
        public readonly string? Utr3;
        public readonly string? Peptide;
        public readonly bool ProteinCodingBiotype;
        public readonly bool NonsenseMediatedDecay;
        private readonly (int Start, int End)[] _matureMirna;

        /// <summary>VEP <c>within_mature_miRNA</c>.</summary>
        public bool OverlapsMatureMirna(int start, int end) =>
            _matureMirna.Any(m => Overlaps(start, end, m.Start, m.End));

        public TranscriptModel(Transcript transcript, string? reference, int sequenceStart, GeneticCode code)
        {
            ProteinCodingBiotype = transcript.Biotype == "protein_coding" ||
                                   (transcript.Biotype is null && transcript.CdsStart is not null);
            NonsenseMediatedDecay = transcript.Biotype == "nonsense_mediated_decay";
            _matureMirna = transcript.Biotype == "miRNA" && transcript.MatureMirnaRegions is { } mature
                ? mature.ToArray()
                : [];
            Strand = transcript.Strand == '-' ? -1 : 1;
            Start = transcript.Start;
            End = transcript.End;

            var exons = transcript.Exons is { Count: > 0 } ? transcript.Exons : transcript.CodingExons;
            Exons = (exons ?? []).OrderBy(e => e.Start).ToArray();
            Introns = Exons.Zip(Exons.Skip(1), (a, b) => (Start: a.End + 1, End: b.Start - 1))
                .Where(i => i.Start <= i.End)
                .ToArray();
            CdnaLength = Exons.Sum(e => e.End - e.Start + 1);

            StartNotFound = transcript.CdsStartNotFound;
            EndNotFound = transcript.CdsEndNotFound;
            if (transcript.CdsPhase is < 0 or > 2)
                throw InvalidTranscript(transcript, "CdsPhase must be 0, 1 or 2 (GFF3 column 8).");

            if (transcript.CdsStart is not int cdsStart || transcript.CdsEnd is not int cdsEnd)
            {
                if (transcript.CdsStart is not null || transcript.CdsEnd is not null)
                    throw InvalidTranscript(transcript, "CdsStart and CdsEnd must both be given, or both be null.");
                return;
            }

            if (cdsStart > cdsEnd || ExonicCdna(cdsStart) is null || ExonicCdna(cdsEnd) is null)
            {
                throw InvalidTranscript(transcript,
                    "CdsStart and CdsEnd must satisfy CdsStart <= CdsEnd and both lie in an exon.");
            }

            var codingExons = transcript.CodingExons is { Count: > 0 }
                ? transcript.CodingExons.ToArray()
                : Exons.Where(e => e.End >= cdsStart && e.Start <= cdsEnd)
                    .Select(e => (Start: Math.Max(e.Start, cdsStart), End: Math.Min(e.End, cdsEnd)))
                    .ToArray();

            CodingStart = cdsStart;
            CodingEnd = cdsEnd;
            int codingBases = codingExons.Sum(e => e.End - e.Start + 1);

            int first = ExonicCdna(Strand > 0 ? cdsStart : cdsEnd)!.Value;
            int last = ExonicCdna(Strand > 0 ? cdsEnd : cdsStart)!.Value;
            if (codingBases != last - first + 1)
            {
                throw InvalidTranscript(transcript,
                    "CodingExons must cover exactly the exonic bases from CdsStart to CdsEnd.");
            }

            // Bio::EnsEMBL::Transcript::translateable_seq: N-padding by the phase of the first coding exon;
            // every CDS coordinate (TranscriptMapper) counts the padding.
            PhasePadding = (3 - transcript.CdsPhase) % 3;
            CdsLength = codingBases + PhasePadding;
            Coding = true;
            CdnaCodingStart = first;
            CdnaCodingEnd = last;

            if (reference is null)
                return;

            var cdna = new StringBuilder(CdnaLength);
            foreach (var exon in Exons)
            {
                for (int position = exon.Start; position <= exon.End; position++)
                {
                    int offset = position - sequenceStart;
                    cdna.Append(offset >= 0 && offset < reference.Length ? char.ToUpperInvariant(reference[offset]) : 'N');
                }
            }

            string sense = Strand > 0 ? cdna.ToString() : ReverseComplement(cdna.ToString());
            Utr5 = sense[..(CdnaCodingStart - 1)];
            Translateable = string.Concat(new string('N', PhasePadding), sense.AsSpan(CdnaCodingStart - 1, codingBases));
            Utr3 = sense[CdnaCodingEnd..];

            // Bio::EnsEMBL::Transcript::translate: drop an incomplete last codon and the terminal stop,
            // and read a start codon in first position as M.
            int whole = CdsLength - CdsLength % 3;
            if (whole >= 3)
            {
                var peptide = new StringBuilder(TranslateCodons(Translateable[..whole], code));
                if (peptide[^1] == '*')
                    peptide.Length--;
                if (peptide.Length > 0 && code.IsStartCodon(Translateable[..3]))
                    peptide[0] = 'M';
                Peptide = peptide.ToString();
            }
        }

        private static ArgumentException InvalidTranscript(Transcript transcript, string reason) =>
            new($"Transcript '{transcript.TranscriptId}': {reason}", nameof(transcript));

        /// <summary>1-based cDNA position of an exonic genomic position; null outside the exons.</summary>
        private int? ExonicCdna(int position)
        {
            int before = 0;
            foreach (var exon in Exons)
            {
                if (position >= exon.Start && position <= exon.End)
                {
                    int forward = before + (position - exon.Start) + 1;
                    return Strand > 0 ? forward : CdnaLength - forward + 1;
                }

                before += exon.End - exon.Start + 1;
            }

            return null;
        }

        private List<Coord> MapRange(int start, int end)
        {
            var result = new List<Coord>(2);
            int position = start;
            int before = 0;
            foreach (var exon in Exons)
            {
                int length = exon.End - exon.Start + 1;
                if (exon.End >= position && exon.Start <= end)
                {
                    if (position < exon.Start)
                        result.Add(new Coord(true, position, exon.Start - 1));
                    int low = Math.Max(position, exon.Start);
                    int high = Math.Min(end, exon.End);
                    int forwardLow = before + (low - exon.Start) + 1;
                    int forwardHigh = before + (high - exon.Start) + 1;
                    result.Add(Strand > 0
                        ? new Coord(false, forwardLow, forwardHigh)
                        : new Coord(false, CdnaLength - forwardHigh + 1, CdnaLength - forwardLow + 1));
                    position = high + 1;
                }

                before += length;
                if (position > end)
                    break;
            }

            if (position <= end)
                result.Add(new Coord(true, position, end));
            if (Strand < 0)
                result.Reverse();
            return result;
        }

        /// <summary>genomic2cdna; <paramref name="start"/> = <paramref name="end"/> + 1 denotes an insertion (map_insert).</summary>
        public List<Coord> ToCdna(int start, int end)
        {
            if (start <= end)
                return MapRange(start, end);

            int upstreamFlank = end, downstreamFlank = start;
            var flanks = MapRange(upstreamFlank, downstreamFlank);
            if (flanks.Count == 1)
                return [flanks[0] with { Start = flanks[0].End, End = flanks[0].Start }];

            var result = new List<Coord>(2);
            if (!flanks[0].IsGap)
                result.Add(flanks[0] with { Start = flanks[0].Start + 1 });
            if (!flanks[^1].IsGap)
                result.Add(flanks[^1] with { End = flanks[^1].End - 1 });
            if (result.Count == 0)
                result.Add(new Coord(true, start, end));
            return result;
        }

        public List<Coord> ToCds(List<Coord> cdna)
        {
            var result = new List<Coord>(3);
            foreach (var coord in cdna)
            {
                if (!Coding || coord.IsGap || coord.End < CdnaCodingStart || coord.Start > CdnaCodingEnd)
                {
                    result.Add(coord with { IsGap = true });
                    continue;
                }

                int cdsStart = coord.Start - CdnaCodingStart + 1 + PhasePadding;
                int cdsEnd = coord.End - CdnaCodingStart + 1 + PhasePadding;
                if (coord.Start < CdnaCodingStart)
                {
                    result.Add(new Coord(true, coord.Start, CdnaCodingStart - 1));
                    cdsStart = 1 + PhasePadding;
                }

                bool trailing = coord.End > CdnaCodingEnd;
                result.Add(new Coord(false, cdsStart, trailing ? CdsLength : cdsEnd));
                if (trailing)
                    result.Add(new Coord(true, CdnaCodingEnd + 1, coord.End));
            }

            return result;
        }
    }

    private readonly record struct TranscriptEffect(
        IReadOnlyList<ConsequenceType> Terms,
        int? CdsStart,
        int? CdsEnd,
        int? ProteinStart,
        string? RefPeptide,
        string? AltPeptide,
        string? RefCodon,
        string? AltCodon,
        string ReferenceAllele,
        string AlternateAllele,
        int CodonOffset);

    private static bool Overlaps(int start1, int end1, int start2, int end2) => end1 >= start2 && start1 <= end2;

    private static string ReverseComplement(string sequence)
    {
        var result = new char[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
            result[sequence.Length - 1 - i] = SequenceExtensions.GetComplementBase(sequence[i]);
        return new string(result);
    }

    private static string NormalizeAllele(string? allele) =>
        allele is null or "-" ? string.Empty : allele.ToUpperInvariant();

    private static bool IsUnambiguous(string allele) => allele.All(c => c is 'A' or 'C' or 'G' or 'T');

    private static string TranslateCodons(string codons, GeneticCode code)
    {
        var peptide = new char[codons.Length / 3];
        for (int i = 0; i < peptide.Length; i++)
        {
            try
            {
                peptide[i] = code.Translate(codons.Substring(3 * i, 3));
            }
            catch (ArgumentException)
            {
                // Non-IUPAC content (malformed allele or reference): unknown amino acid.
                peptide[i] = 'X';
            }
        }

        return new string(peptide);
    }

    // TranscriptVariationAllele::peptide — whole codons translated, a trailing partial codon reads as X.
    private static string? PeptideOf(string? codon, GeneticCode code)
    {
        if (codon is null)
            return null;
        if (codon == "-")
            return "-";

        int whole = codon.Length - codon.Length % 3;
        string peptide = TranslateCodons(codon[..whole], code);
        if (codon.Length > whole && peptide != "*")
            peptide += "X";
        return peptide.Length == 0 ? "-" : peptide;
    }

    private static string Slice(string sequence, int start, int length)
    {
        if (start >= sequence.Length || length <= 0)
            return string.Empty;
        return sequence.Substring(start, Math.Min(length, sequence.Length - start));
    }

    // Trims the common prefix, then the common suffix (Utils::Sequence::trim_sequences).
    private static (string Ref, string Alt) TrimSharedEnds(string reference, string alternate)
    {
        int prefix = 0;
        while (prefix < reference.Length && prefix < alternate.Length && reference[prefix] == alternate[prefix])
            prefix++;
        reference = reference[prefix..];
        alternate = alternate[prefix..];
        int suffix = 0;
        while (suffix < reference.Length && suffix < alternate.Length && reference[^(suffix + 1)] == alternate[^(suffix + 1)])
            suffix++;
        return (reference[..^suffix], alternate[..^suffix]);
    }

    // Genomic position and alleles as VEP evaluates them ("-" = empty). ensembl-vep (Parser/VCF.pm, then
    // Parser::minimise_alleles): alleles of unequal length lose their shared prefix and then their shared suffix.
    private static (int Position, string Reference, string Alternate) MinimiseAlleles(Variant variant)
    {
        string reference = NormalizeAllele(variant.Reference);
        string alternate = NormalizeAllele(variant.Alternate);
        int position = variant.Position;

        if (reference.Length != alternate.Length && reference.Length > 0 && alternate.Length > 0)
        {
            int prefix = 0;
            while (prefix < reference.Length && prefix < alternate.Length && reference[prefix] == alternate[prefix])
                prefix++;
            position += prefix;
            (reference, alternate) = TrimSharedEnds(reference, alternate);
        }

        return (position, reference, alternate);
    }

    // The copied interval of a tandem copy gain whose alternate allele is two or more copies of the reference
    // allele, or null. As VEP's VCF parser, only the shared anchor base of an indel is removed first (full
    // minimisation would reduce the duplication to a bare insertion).
    private static (int Start, int End)? TandemCopyInterval(Variant variant)
    {
        string reference = NormalizeAllele(variant.Reference);
        string alternate = NormalizeAllele(variant.Alternate);
        int position = variant.Position;
        if (reference.Length != alternate.Length && reference.Length > 0 && alternate.Length > 0 &&
            reference[0] == alternate[0])
        {
            reference = reference[1..];
            alternate = alternate[1..];
            position++;
        }

        return IsTandemGain(reference, alternate) ? (position, position + reference.Length - 1) : null;
    }

    private static TranscriptEffect Evaluate(
        Variant variant,
        TranscriptModel model,
        GeneticCode code)
    {
        var (position, reference, alternate) = MinimiseAlleles(variant);

        int start = position;
        int end = position + reference.Length - 1;
        int min = Math.Min(start, end);
        int max = Math.Max(start, end);
        int refLength = reference.Length;
        int altLength = alternate.Length;
        bool insertion = start == end + 1;
        bool deletion = refLength > altLength;
        bool increase = refLength < altLength;
        bool completeOverlap = start <= model.Start && end >= model.End;

        var terms = new List<ConsequenceType>();
        var none = new TranscriptEffect(terms, null, null, null, null, null, null, null, reference, alternate, 0);

        if (!Overlaps(start, end, model.Start, model.End))
        {
            terms.Add(FlankingTerm(model, start, end));
            return none;
        }

        // Tier 1: these terms exclude every other one.
        if (completeOverlap && deletion)
        {
            terms.Add(ConsequenceType.TranscriptAblation);
            return none;
        }

        if (TandemCopyInterval(variant) is var (copyStart, copyEnd) && copyStart <= model.Start && copyEnd >= model.End)
        {
            terms.Add(ConsequenceType.TranscriptAmplification);
            return none;
        }

        // Tier 2: excludes every transcript term of tier 3.
        if (model.OverlapsMatureMirna(start, end))
        {
            terms.Add(ConsequenceType.MatureMirnaVariant);
            return none;
        }

        if (model.NonsenseMediatedDecay)
            terms.Add(ConsequenceType.NmdTranscriptVariant);

        // ---- intron effects (BaseTranscriptVariationAllele::_intron_effects) ----
        var regions = new List<(int Start, int End)>();
        if (refLength > 1 && altLength > 1)
        {
            // VEP XORs the two allele strings: a position is different when the bytes differ,
            // including the positions beyond the shorter allele.
            for (int i = 0; i < Math.Max(refLength, altLength); i++)
            {
                if (i < refLength && i < altLength && reference[i] == alternate[i])
                    continue;
                if (regions.Count > 0 && regions[^1].End == start + i - 1)
                    regions[^1] = (regions[^1].Start, start + i);
                else
                    regions.Add((start + i, start + i));
            }
        }
        else
        {
            regions.Add((start, end));
        }

        var effects = EvaluateIntronEffects(model, regions, min, max);
        bool intronic = effects.Intronic, spliceStart = effects.SpliceStart, spliceEnd = effects.SpliceEnd;
        bool fifth = effects.Fifth, fifthReverse = effects.FifthReverse;
        bool donorRegion = effects.DonorRegion, donorRegionReverse = effects.DonorRegionReverse;
        bool tract = effects.Tract, tractReverse = effects.TractReverse;
        bool spliceRegion = effects.SpliceRegion, frameshiftIntron = effects.FrameshiftIntron;

        bool donor = model.Strand > 0 ? spliceStart : spliceEnd;
        bool acceptor = model.Strand > 0 ? spliceEnd : spliceStart;
        bool fifthBase = model.Strand > 0 ? fifth : fifthReverse;
        bool donorSide = !fifthBase && (model.Strand > 0 ? donorRegion : donorRegionReverse);
        bool polypyrimidine = model.Strand > 0 ? tract : tractReverse;
        // VEP's "exon" pre-predicate: exons are widened by 12 when the transcript has a frameshift intron.
        int stretch = model.Introns.Any(i => i.End - i.Start <= 12) ? 12 : 0;
        bool overlapsExon = model.Exons.Any(e => Overlaps(min, max, e.Start - stretch, e.End + stretch));

        if (acceptor) terms.Add(ConsequenceType.SpliceAcceptorVariant);
        if (donor) terms.Add(ConsequenceType.SpliceDonorVariant);
        if (fifthBase) terms.Add(ConsequenceType.SpliceDonor5thBaseVariant);
        if (spliceRegion && !donor && !acceptor && !donorSide && !fifthBase) terms.Add(ConsequenceType.SpliceRegionVariant);
        if (donorSide) terms.Add(ConsequenceType.SpliceDonorRegionVariant);
        if (polypyrimidine && !overlapsExon) terms.Add(ConsequenceType.SplicePolypyrimidineTractVariant);
        if (intronic) terms.Add(ConsequenceType.IntronVariant);

        var cdna = model.ToCdna(start, end);
        int? cdnaStart = cdna[0].IsGap ? null : cdna[0].Start;
        int? cdnaEnd = cdna[^1].IsGap ? null : cdna[^1].End;
        bool withinCdna = cdna.Any(c => !c.IsGap && c.End > 0 && c.Start <= model.CdnaLength) || frameshiftIntron;

        if (!model.Coding)
        {
            // non_coding_exon_variant tests the unwidened exons with the raw (start, end) pair.
            AddNonCodingTerm(terms, model,
                !completeOverlap && model.Exons.Any(e => Overlaps(start, end, e.Start, e.End)));
            return none with { Terms = Finish(terms) };
        }

        // ---- UTR ----
        bool utr = !Overlaps(min, max, model.CodingStart, model.CodingEnd) ||
                   min < model.CodingStart || max > model.CodingEnd;
        if (utr && overlapsExon && withinCdna)
        {
            bool beforeCoding = (insertion && start == model.CodingStart) ||
                                Overlaps(start, end, model.Start, model.CodingStart - 1);
            bool afterCoding = (insertion && end == model.CodingEnd) ||
                               Overlaps(start, end, model.CodingEnd + 1, model.End);
            if (model.Strand > 0 ? beforeCoding : afterCoding)
                terms.Add(ConsequenceType.FivePrimeUtrVariant);
            if (model.Strand > 0 ? afterCoding : beforeCoding)
                terms.Add(ConsequenceType.ThreePrimeUtrVariant);
        }

        var cds = model.ToCds(cdna);
        int? cdsStart = cds[0].IsGap ? null : cds[0].Start;
        int? cdsEnd = cds[^1].IsGap ? null : cds[^1].End;
        int? proteinStart = cdsStart is int a1 ? (a1 + 2) / 3 : null;
        int? proteinEnd = cdsEnd is int a2 ? (a2 + 2) / 3 : null;

        // VEP's "coding" pre-predicate: within the coding region and not wholly intronic.
        if (!Overlaps(min, max, model.CodingStart, model.CodingEnd) || !overlapsExon)
        {
            if (completeOverlap && model.ProteinCodingBiotype)
                terms.Add(ConsequenceType.CodingTranscriptVariant);
            return none with { Terms = Finish(terms) };
        }

        bool withinCds = cds.Any(c => !c.IsGap && c.End > 0 && c.Start <= model.CdsLength) || frameshiftIntron;
        bool snpClass = refLength == altLength;
        string refSense = model.Strand > 0 ? reference : ReverseComplement(reference);
        string altSense = model.Strand > 0 ? alternate : ReverseComplement(alternate);
        string? translateable = model.Translateable;
        bool haveSequence = translateable is not null;

        // ---- codons and peptides (TranscriptVariationAllele::codon / peptide) ----
        string? refCodon = null, altCodon = null;
        int codonOffset = 0;
        if (haveSequence && proteinStart is int ps && proteinEnd is int pe && cdsStart is int cs && cdsEnd is int ce)
        {
            int codonStart = ps * 3 - 2;
            int codonLength = pe * 3 - codonStart + 1;
            codonOffset = cs - codonStart;

            refCodon = Slice(translateable!, codonStart - 1, codonLength);
            string edited = Slice(translateable!, 0, cs - 1) + altSense +
                            (ce < translateable!.Length ? translateable[Math.Max(0, ce)..] : string.Empty);
            // VEP's _trim_incomplete_codon empties an edited CDS shorter than one codon.
            string alternateCds = (edited.Length < 3 ? string.Empty : edited) + model.Utr3;
            altCodon = Slice(alternateCds, codonStart - 1, codonLength + altLength - (ce - cs + 1));
            if (refCodon.Length == 0) refCodon = "-";
            if (altCodon.Length == 0) altCodon = "-";
        }

        if (!IsUnambiguous(refSense)) refCodon = null;
        if (!IsUnambiguous(altSense)) altCodon = null;

        string? refPeptide = PeptideOf(refCodon, code);
        string? altPeptide = PeptideOf(altCodon, code);
        bool peptides = refPeptide is not null && altPeptide is not null;
        string refPep = peptides && refPeptide != "-" ? refPeptide! : string.Empty;
        string altPep = peptides && altPeptide != "-" ? altPeptide! : string.Empty;

        // ---- start codon ----
        // VEP's _overlaps_start_codon / _overlaps_stop_codon are false for cds_start_NF / cds_end_NF.
        bool overlapsStart = !model.StartNotFound && cdnaStart is int s0 && cdnaEnd is int e0 &&
                             Overlaps(s0, e0, model.CdnaCodingStart, model.CdnaCodingStart + 2);

        // Sequence with the variant applied to 5' UTR + CDS.
        string? EditedUtrCds()
        {
            if (cdnaStart is not int s || cdnaEnd is not int e || !haveSequence)
                return null;
            string whole = model.Utr5 + translateable;
            return Slice(whole, 0, s - 1) + altSense + (e < whole.Length ? whole[Math.Max(0, e)..] : string.Empty);
        }

        bool InsDelStartAltered()
        {
            if (!IsUnambiguous(altSense) || !overlapsStart || refLength == altLength || EditedUtrCds() is not string edited)
                return false;
            int utrLength = model.Utr5!.Length;
            if (utrLength > 0 && Slice(edited, utrLength, 3) == "ATG" && Slice(edited, 0, utrLength) == model.Utr5)
                return false;
            if (edited.Length < translateable!.Length)
                return true;
            return translateable != edited[^translateable.Length..];
        }

        bool SnpStartAltered()
        {
            if (!IsUnambiguous(altSense) || EditedUtrCds() is not string edited)
                return false;
            string atStart = edited.Length >= translateable!.Length
                ? Slice(edited, edited.Length - translateable.Length, 3)
                : Slice(edited, 0, 3);
            return atStart != "ATG";
        }

        bool startRetained = haveSequence && overlapsStart && !(snpClass ? SnpStartAltered() : InsDelStartAltered());

        // ---- stop codon ----
        bool overlapsStop = !model.EndNotFound && cdnaStart is int s1 && cdnaEnd is int e1 &&
                            Overlaps(s1, e1, model.CdnaCodingEnd - 2, model.CdnaCodingEnd);

        bool InsDelStopAltered()
        {
            if (!haveSequence || !IsUnambiguous(altSense) || !overlapsStop || refLength == altLength ||
                cdnaStart is not int s || cdnaEnd is not int e || cdsStart is not int c)
            {
                return false;
            }

            string whole = translateable + model.Utr3;
            int length = e - s + 1;
            string edited = Slice(whole, 0, c - 1) + altSense +
                            (c - 1 + length < whole.Length ? whole[Math.Max(0, c - 1 + length)..] : string.Empty);
            if (edited.Length < translateable!.Length)
                return true;
            string last = Slice(edited, translateable.Length - 3, 3);
            return last.Length != 3 || TranslateCodons(last, code) != "*";
        }

        bool stopLost = peptides
            ? !altPep.Contains('*') && refPep.Contains('*')
            : InsDelStopAltered();

        bool partialCodon = false;
        if (proteinStart is int tl)
        {
            int lastCodonLength = model.CdsLength - (tl * 3 - 3);
            partialCodon = lastCodonLength is > 0 and < 3;
        }

        bool StopRetainedBySequence()
        {
            if (refPep == "X" && altPep == "X")
                return false;
            if (model.Peptide is not string protein || proteinStart is not int from || proteinEnd is not int to)
                return false;
            if (from > protein.Length && altPep.StartsWith('*'))
                return true;

            string mutated = Slice(protein, 0, from - 1) + altPep +
                             (to < protein.Length ? protein[Math.Max(0, to)..] : string.Empty);
            string head = Slice(mutated, 0, protein.Length);
            bool extended = protein.Length < mutated.Length;
            return (refPep == Slice(altPep, 0, 1) && altPep.Contains('*')) ||
                   (protein == head && extended && mutated.Length - protein.Length < 3) ||
                   (refPep.Contains('*') && refPep.IndexOf('*') == altPep.IndexOf('*'));
        }

        bool stopRetained = !partialCodon && !stopLost &&
                            (altPep.Length > 0
                                ? StopRetainedBySequence()
                                : refLength != altLength && haveSequence && overlapsStop && !InsDelStopAltered());

        bool stopGained = !stopRetained && peptides && altPep.Contains('*') && !refPep.Contains('*');

        bool frameshift = !partialCodon && !stopRetained && cdsStart is int f1 && cdsEnd is int f2 &&
                          Math.Abs(altLength - (f2 - f1 + 1)) % 3 != 0;

        // ---- in-frame insertion / deletion, start_lost, protein altering ----
        bool codonsKnown = !frameshift && refCodon is not null && altCodon is not null;
        string refCodons = codonsKnown && refCodon != "-" ? refCodon! : string.Empty;
        string altCodons = codonsKnown && altCodon != "-" ? altCodon! : string.Empty;

        bool startLost = false;

        bool InframeInsertion()
        {
            if (startLost || !codonsKnown || altCodons.Length <= refCodons.Length || !peptides)
                return false;
            if (startRetained && altPep.EndsWith(refPep, StringComparison.Ordinal))
                return false;
            int stop = altPep.IndexOf('*');
            string truncated = stop >= 0 && stop < altPep.Length - 1 ? altPep[..(stop + 1)] : altPep;
            return truncated.StartsWith(refPep, StringComparison.Ordinal) || truncated.EndsWith(refPep, StringComparison.Ordinal);
        }

        bool InframeDeletion()
        {
            if (partialCodon || !codonsKnown || altCodons.Length >= refCodons.Length)
                return false;
            if (refCodons.StartsWith(altCodons, StringComparison.Ordinal) ||
                refCodons.EndsWith(altCodons, StringComparison.Ordinal))
            {
                return true;
            }

            var (trimmedRef, trimmedAlt) = TrimSharedEnds(refCodons, altCodons);
            return trimmedAlt.Length == 0 && trimmedRef.Length % 3 == 0;
        }

        if (overlapsStart)
        {
            startLost = (InsDelStartAltered() && !(InframeInsertion() || InframeDeletion()));

            // _inv_start_altered: with a 5' UTR, the codon at the annotated start must still read ATG.
            if (!startLost && IsUnambiguous(altSense) && model.Utr5 is { Length: > 0 } utr5 &&
                cdnaEnd <= utr5.Length + translateable!.Length && EditedUtrCds() is string edited)
            {
                startLost = Slice(edited, utr5.Length, 3) != "ATG";
            }

            if (!startLost && refPep.Length > 0 && altPep.Length > 0 && altPep != "X" && proteinStart == 1)
                startLost = !altPep.EndsWith(refPep, StringComparison.Ordinal) && !altPep.StartsWith(refPep, StringComparison.Ordinal);
        }

        bool inframeInsertion = increase && InframeInsertion();
        bool inframeDeletion = deletion && InframeDeletion();

        // Without a reference window codons are unknown; an in-frame length change wholly inside the CDS
        // is still an SO inframe_insertion / inframe_deletion.
        if (!haveSequence && !snpClass && !frameshift && cds.Count == 1 && !cds[0].IsGap && (altLength - refLength) % 3 == 0)
        {
            inframeInsertion = increase;
            inframeDeletion = deletion;
        }

        bool proteinAltering = peptides && altPep.Length != refPep.Length &&
                               !refPep.StartsWith('*') && !altPep.StartsWith('*') &&
                               !altPep.StartsWith(refPep, StringComparison.Ordinal) &&
                               !altPep.EndsWith(refPep, StringComparison.Ordinal) &&
                               !InframeDeletion() && !startLost && !frameshift;

        if (stopGained) terms.Add(ConsequenceType.StopGained);
        if (!snpClass && frameshift) terms.Add(ConsequenceType.FrameshiftVariant);
        if (stopLost) terms.Add(ConsequenceType.StopLost);
        if (startLost) terms.Add(ConsequenceType.StartLost);
        if (inframeInsertion) terms.Add(ConsequenceType.InframeInsertion);
        if (inframeDeletion) terms.Add(ConsequenceType.InframeDeletion);
        if (snpClass && peptides && !startLost && !stopLost && !stopGained && !partialCodon && !stopRetained &&
            refPep != altPep && refPep.Length == altPep.Length)
        {
            terms.Add(ConsequenceType.MissenseVariant);
        }

        if (proteinAltering) terms.Add(ConsequenceType.ProteinAlteringVariant);
        if (partialCodon) terms.Add(ConsequenceType.IncompleteTerminalCodonVariant);
        if (startRetained) terms.Add(ConsequenceType.StartRetained);
        if (stopRetained) terms.Add(ConsequenceType.StopRetained);
        if (refPep.Length > 0 && altPep == refPep && !stopRetained && !startRetained &&
            !altPep.Contains('X') && !refPep.Contains('X'))
        {
            terms.Add(ConsequenceType.SynonymousVariant);
        }

        // coding_unknown
        if (!completeOverlap && withinCds &&
            (!peptides || altPeptide!.Contains('X') || refPep.Contains('X')) &&
            !(frameshift || inframeDeletion || proteinAltering || startRetained || startLost || stopRetained || stopLost ||
              (!haveSequence && inframeInsertion)))
        {
            terms.Add(ConsequenceType.CodingSequenceVariant);
        }

        if (completeOverlap && model.ProteinCodingBiotype)
            terms.Add(ConsequenceType.CodingTranscriptVariant);

        return new TranscriptEffect(Finish(terms), cdsStart, cdsEnd, proteinStart,
            refPeptide, altPeptide, refCodon, altCodon, refSense, altSense, codonOffset);
    }

    private readonly record struct IntronEffects(
        bool Intronic, bool SpliceStart, bool SpliceEnd, bool Fifth, bool FifthReverse, bool DonorRegion,
        bool DonorRegionReverse, bool Tract, bool TractReverse, bool SpliceRegion, bool FrameshiftIntron);

    // BaseTranscriptVariationAllele::_intron_effects over the differing regions of a variant spanning [min, max];
    // used by sequence and structural variants alike.
    private static IntronEffects EvaluateIntronEffects(
        TranscriptModel model, List<(int Start, int End)> regions, int min, int max)
    {
        bool intronic = false, spliceStart = false, spliceEnd = false, fifth = false, fifthReverse = false;
        bool donorRegion = false, donorRegionReverse = false, tract = false, tractReverse = false;
        bool spliceRegion = false, frameshiftIntron = false;

        foreach (var (rs, re) in regions)
        {
            bool isInsertion = rs == re + 1;
            int low = Math.Min(rs, re);
            int high = Math.Max(rs, re);
            // VEP caches both candidate sets on the variant–transcript pair, so they are selected with the
            // whole variant's span, not with the differing region being examined.
            foreach (var (intronStart, intronEnd) in model.Introns)
            {
                // VEP's two candidate sets: introns reached by the region, and intron boundaries.
                bool reached = Overlaps(min, max, intronStart - 3, intronEnd + 3);
                bool boundary = Overlaps(min, max, intronStart - 3, intronStart + 7) ||
                                Overlaps(min, max, intronEnd - 7, intronEnd + 3);
                if (!reached && !boundary)
                    continue;

                if (intronEnd - intronStart <= 12 && Overlaps(rs, re, intronStart, intronEnd))
                {
                    frameshiftIntron = true;
                    continue;
                }

                bool In(int a, int b) => Overlaps(rs, re, a, b);

                if (reached)
                {
                    intronic |= In(intronStart + 2, intronEnd - 2) ||
                                (isInsertion && (rs == intronStart + 2 || re == intronEnd - 2));
                    tract |= Overlaps(low, high, intronEnd - 16, intronEnd - 2);
                    tractReverse |= Overlaps(low, high, intronStart + 2, intronStart + 16);
                }

                if (!boundary)
                    continue;

                spliceStart |= In(intronStart, intronStart + 1);
                spliceEnd |= In(intronEnd - 1, intronEnd);
                fifth |= In(intronStart + 4, intronStart + 4);
                donorRegion |= In(intronStart + 2, intronStart + 5);
                fifthReverse |= In(intronEnd - 4, intronEnd - 4);
                donorRegionReverse |= In(intronEnd - 5, intronEnd - 2);
                tract |= In(intronEnd - 16, intronEnd - 2);
                tractReverse |= In(intronStart + 2, intronStart + 16);

                // Any differing base against any intron boundary (VEP overwrites the flag per boundary, so
                // there a second nearby intron can erase a splice_region hit; SO:0001630 has no such rule).
                if (!spliceStart && !spliceEnd)
                {
                    spliceRegion |= In(intronStart + 2, intronStart + 7) || In(intronEnd - 7, intronEnd - 2) ||
                                    In(intronStart - 3, intronStart - 1) || In(intronEnd + 1, intronEnd + 3) ||
                                    (isInsertion && (rs == intronStart || re == intronEnd ||
                                                     rs == intronStart + 2 || re == intronEnd - 2));
                }
            }
        }

        return new IntronEffects(intronic, spliceStart, spliceEnd, fifth, fifthReverse, donorRegion,
            donorRegionReverse, tract, tractReverse, spliceRegion, frameshiftIntron);
    }

    // VariationEffect.pm tandem_repeat: the alternate allele is two or more copies of the reference allele.
    private static bool IsTandemGain(string reference, string alternate) =>
        reference.Length > 0 && alternate.Length > reference.Length && alternate.Length % reference.Length == 0 &&
        alternate == string.Concat(Enumerable.Repeat(reference, alternate.Length / reference.Length));

    // non_coding_transcript(_exon)_variant: no translation and a biotype other than protein_coding.
    private static void AddNonCodingTerm(List<ConsequenceType> terms, TranscriptModel model, bool exonic)
    {
        if (!model.ProteinCodingBiotype)
            terms.Add(exonic ? ConsequenceType.NonCodingTranscriptExonVariant : ConsequenceType.NonCodingTranscriptVariant);
    }

    // A variant that does not overlap the transcript: upstream / downstream within 5 kb, else intergenic.
    private static ConsequenceType FlankingTerm(TranscriptModel model, int start, int end)
    {
        bool before = end >= model.Start - MaxDistanceFromTranscript && end < model.Start;
        bool after = start <= model.End + MaxDistanceFromTranscript && start > model.End;
        if (before)
            return model.Strand > 0 ? ConsequenceType.UpstreamGeneVariant : ConsequenceType.DownstreamGeneVariant;
        if (after)
            return model.Strand > 0 ? ConsequenceType.DownstreamGeneVariant : ConsequenceType.UpstreamGeneVariant;
        return ConsequenceType.IntergenicVariant;
    }

    // VEP reports sequence_variant when no predicate matches; terms are listed most severe first.
    private static List<ConsequenceType> Finish(List<ConsequenceType> terms)
    {
        if (terms.Count == 0)
            terms.Add(ConsequenceType.SequenceVariant);
        terms.Sort((a, b) => GetConsequenceRank(a).CompareTo(GetConsequenceRank(b)));
        return terms;
    }

    // VEP "Codons" column: codon in lower case with the variant bases in upper case.
    private static string? DisplayCodon(string? codon, int offset, int length)
    {
        if (codon is null)
            return null;
        if (codon == "-")
            return "-";
        var chars = codon.ToLowerInvariant().ToCharArray();
        for (int i = Math.Max(0, offset); i < offset + length && i < chars.Length; i++)
            chars[i] = char.ToUpperInvariant(chars[i]);
        return new string(chars);
    }

    // HGVS-style c./p. descriptions for substitutions (equal-length alleles) wholly inside the CDS.
    private static (string? CodonChange, string? AminoAcidChange) DescribeSubstitution(TranscriptEffect effect)
    {
        if (effect.ReferenceAllele.Length != effect.AlternateAllele.Length || effect.ReferenceAllele.Length == 0 ||
            effect.CdsStart is not int cdsStart || effect.CdsEnd is not int cdsEnd ||
            cdsEnd - cdsStart + 1 != effect.ReferenceAllele.Length)
        {
            return (null, null);
        }

        string reference = effect.ReferenceAllele;
        string alternate = effect.AlternateAllele;
        int first = 0, last = reference.Length - 1;
        while (first < last && reference[first] == alternate[first]) first++;
        while (last > first && reference[last] == alternate[last]) last--;

        string coding = first == last
            ? $"c.{cdsStart + first}{reference[first]}>{alternate[first]}"
            : $"c.{cdsStart + first}_{cdsStart + last}delins{alternate[first..(last + 1)]}";

        string? r = effect.RefPeptide, a = effect.AltPeptide;
        if (r is null || a is null || r.Length != a.Length || r.Contains('X') || a.Contains('X') ||
            effect.ProteinStart is not int protein)
        {
            return (coding, null);
        }

        if (effect.Terms.Contains(ConsequenceType.StartLost))
            return (coding, $"p.{r[0]}1?");

        int from = 0, to = r.Length - 1;
        while (from < r.Length && r[from] == a[from]) from++;
        if (from == r.Length)
            return (coding, $"p.{r[0]}{protein}=");
        while (r[to] == a[to]) to--;

        return (coding, from == to
            ? $"p.{r[from]}{protein + from}{a[from]}"
            : $"p.{r[from]}{protein + from}_{r[to]}{protein + to}delins{a[from..(to + 1)]}");
    }
}
