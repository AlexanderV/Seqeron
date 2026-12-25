namespace Seqeron.Genomics.Annotation;

// HGVS nomenclature (hgvs-nomenclature.org, DNA and protein recommendations) descriptions of one variant on one
// transcript: c. / n. with the 5' UTR (c.-N), 3' UTR (c.*N) and intronic (c.N+M / c.N-M) coordinates, and p.
// with one-letter amino acids. Deletions, duplications and insertions are first shifted to the most 3' position
// in transcript orientation (3' rule), on the genomic reference, as Ensembl VEP --hgvs does.
public static partial class VariantAnnotator
{
    private static (string? Coding, string? Protein) DescribeHgvs(
        Variant variant, TranscriptModel model, IReadOnlyList<ConsequenceType> terms, GeneticCode code)
    {
        var (position, reference, alternate) = MinimiseAlleles(variant);
        if (reference == alternate || !IsUnambiguous(reference) || !IsUnambiguous(alternate))
            return (null, null);

        // Equal-length alleles keep their shared ends through VEP minimisation; HGVS names only the changed bases.
        if (reference.Length == alternate.Length)
        {
            while (reference[0] == alternate[0])
            {
                (reference, alternate) = (reference[1..], alternate[1..]);
                position++;
            }

            while (reference[^1] == alternate[^1])
                (reference, alternate) = (reference[..^1], alternate[..^1]);
        }

        // No description for a variant that lies outside the transcript (VEP).
        if (terms.Contains(ConsequenceType.UpstreamGeneVariant) || terms.Contains(ConsequenceType.DownstreamGeneVariant) ||
            terms.Contains(ConsequenceType.TranscriptAblation))
        {
            return (null, null);
        }

        int start = position;
        int end = position + reference.Length - 1;
        bool duplication = false;
        // p. is predicted only for a variant that touches the coding region as given (VEP's "coding" predicate).
        var (min, max) = (Math.Min(start, end), Math.Max(start, end));
        bool touchesCoding = model.Coding && Overlaps(min, max, model.CodingStart, model.CodingEnd) &&
                             model.Exons.Any(e => Overlaps(min, max, e.Start, e.End));

        // 3' rule (and duplication detection) need the reference around the variant.
        if (reference.Length == 0 || alternate.Length == 0)
        {
            var shifted = ShiftThreePrime(model, start, reference.Length, alternate);
            if (shifted is null)
                return (null, null);
            (start, alternate) = shifted.Value;
            end = start + reference.Length - 1;
            duplication = reference.Length == 0 && CopiesPrecedingBases(model, start, alternate);
        }

        string? coding = DescribeCoding(model, start, end, reference, alternate, duplication);
        string? protein = coding is null || !touchesCoding
            ? null
            : DescribeProtein(model, start, end, reference, alternate, terms, code);
        return (coding, protein);
    }

    // Moves a pure insertion or deletion towards the transcript's 3' end while the description stays equivalent.
    // Null when there is no reference, or the reference window ends before the 3'-most position is established.
    private static (int Start, string Alternate)? ShiftThreePrime(
        TranscriptModel model, int start, int deleted, string inserted)
    {
        bool forward = model.Strand > 0;
        while (true)
        {
            // The base entering the variant and the base leaving it.
            char? next = model.BaseAt(forward ? start + deleted : start - 1);
            char? leaving;
            if (deleted > 0)
                leaving = model.BaseAt(forward ? start : start + deleted - 1);
            else
                leaving = forward ? inserted[0] : inserted[^1];

            if (next is null || leaving is null)
                return null;
            if (next != leaving)
                return (start, inserted);

            if (deleted == 0)
                inserted = forward ? inserted[1..] + inserted[0] : inserted[^1] + inserted[..^1];
            start += forward ? 1 : -1;
        }
    }

    // An insertion before genomic position `start` repeats the bases 5' of it in transcript orientation; those
    // bases must belong to the transcript, the reference sequence of the description.
    private static bool CopiesPrecedingBases(TranscriptModel model, int start, string inserted)
    {
        int first = model.Strand > 0 ? start - inserted.Length : start;
        if (first < model.Start || first + inserted.Length - 1 > model.End)
            return false;
        for (int i = 0; i < inserted.Length; i++)
        {
            if (model.BaseAt(first + i) != inserted[i])
                return false;
        }

        return true;
    }

    private static string? DescribeCoding(
        TranscriptModel model, int start, int end, string reference, string alternate, bool duplication)
    {
        bool forward = model.Strand > 0;
        string referenceSense = forward ? reference : ReverseComplement(reference);
        string alternateSense = forward ? alternate : ReverseComplement(alternate);
        string prefix = model.Coding ? "c." : "n.";

        // Genomic interval described, as (lowest, highest).
        var (low, high) = (start, end);
        if (duplication)
            (low, high) = forward ? (start - alternate.Length, start - 1) : (start, start + alternate.Length - 1);
        else if (reference.Length == 0)
            (low, high) = (start - 1, start);

        string? first = TranscriptPosition(model, forward ? low : high);
        string? last = TranscriptPosition(model, forward ? high : low);
        if (first is null || last is null)
            return null;
        string range = low == high ? first : $"{first}_{last}";

        if (duplication)
            return $"{prefix}{range}dup";
        if (reference.Length == 0)
            return $"{prefix}{range}ins{alternateSense}";
        if (alternate.Length == 0)
            return $"{prefix}{range}del";
        if (reference.Length == 1 && alternate.Length == 1)
            return $"{prefix}{range}{referenceSense}>{alternateSense}";
        if (reference.Length == alternate.Length && alternateSense == ReverseComplement(referenceSense))
            return $"{prefix}{range}inv";
        return $"{prefix}{range}delins{alternateSense}";
    }

    // c. / n. position of a genomic base inside the transcript; intronic bases are counted from the nearer exon,
    // the central base of an odd-length intron from the 5' exon.
    private static string? TranscriptPosition(TranscriptModel model, int genomic)
    {
        if (genomic < model.Start || genomic > model.End)
            return null;
        if (model.ExonicCdna(genomic) is int exonic)
            return FormatPosition(model, exonic);

        foreach (var (intronStart, intronEnd) in model.Introns)
        {
            if (genomic < intronStart || genomic > intronEnd)
                continue;

            int fromLow = genomic - intronStart + 1;
            int fromHigh = intronEnd - genomic + 1;
            int donorDistance = model.Strand > 0 ? fromLow : fromHigh;
            int acceptorDistance = model.Strand > 0 ? fromHigh : fromLow;
            bool nearDonor = donorDistance <= acceptorDistance;
            int boundary = nearDonor == (model.Strand > 0) ? intronStart - 1 : intronEnd + 1;
            if (model.ExonicCdna(boundary) is not int exon)
                return null;
            return nearDonor
                ? $"{FormatPosition(model, exon)}+{donorDistance}"
                : $"{FormatPosition(model, exon)}-{acceptorDistance}";
        }

        return null;
    }

    private static string FormatPosition(TranscriptModel model, int cdna)
    {
        int number;
        if (!model.Coding)
            number = cdna;
        else if (cdna < model.CdnaCodingStart)
            number = cdna - model.CdnaCodingStart;
        else if (cdna > model.CdnaCodingEnd)
            return string.Create(System.Globalization.CultureInfo.InvariantCulture, $"*{cdna - model.CdnaCodingEnd}");
        else
            number = cdna - model.CdnaCodingStart + 1 + model.PhasePadding;

        return number.ToString(System.Globalization.CultureInfo.InvariantCulture);
    }

    // p. for a (shifted) variant whose bases, or flanking bases for an insertion, are all coding exon bases.
    private static string? DescribeProtein(
        TranscriptModel model, int start, int end, string reference, string alternate,
        IReadOnlyList<ConsequenceType> terms, GeneticCode code)
    {
        if (!model.Coding || model.Translateable is not string cds)
            return null;

        if (ReplacedCodingOffset(model, start, end, reference.Length) is not int offset)
            return null;

        string alternateSense = model.Strand > 0 ? alternate : ReverseComplement(alternate);
        string mutated = string.Concat(cds.AsSpan(0, offset), alternateSense, cds.AsSpan(offset + reference.Length));

        string refProtein = ProteinUpToStop(cds, code);
        // The 3' UTR continues the reading frame after a stop loss or a frameshift. An in-frame change in a CDS
        // without a stop codon (incomplete 3' end) must not be compared with a translation running into the UTR.
        int change = alternate.Length - reference.Length;
        string readThrough = change % 3 != 0 || refProtein.EndsWith('*') ? mutated + model.Utr3 : mutated;
        string altProtein = ProteinUpToStop(readThrough, code);
        if (refProtein.Length == 0)
            return null;
        // Downstream of a stop codon inside the CDS (premature stop, or a recoded codon such as selenocysteine)
        // only a substitution has a residue number: the codons it changes are compared one to one.
        if (offset / 3 >= refProtein.Length)
            return change == 0 ? DescribeCodonSubstitution(cds, mutated, offset, reference.Length, code) : null;

        // Translation initiation affected (also when the 3'-shifted change, unlike the given one, hits the start codon).
        bool startChanged = offset < 3 && refProtein[0] == 'M' && mutated.Length >= 3 &&
                            !mutated.AsSpan(0, 3).SequenceEqual(cds.AsSpan(0, 3)) &&
                            TranslateCodons(mutated[..3], code) != "M";
        if (startChanged || terms.Contains(ConsequenceType.StartLost))
            return $"p.{refProtein[0]}1?";

        int length = Math.Min(refProtein.Length, altProtein.Length);
        int i = 0;
        while (i < length && refProtein[i] == altProtein[i])
            i++;

        if (i == refProtein.Length && (i == altProtein.Length || refProtein[^1] == '*'))
        {
            int codon = offset / 3;
            return refProtein[codon] == 'X' ? null : $"p.{refProtein[codon]}{codon + 1}=";
        }

        if (i >= refProtein.Length || refProtein[i] == 'X')
            return null;
        char first = refProtein[i];
        if (i >= altProtein.Length)
        {
            // The alternate sequence ends before a residue can be read.
            if (first == '*')
                return $"p.*{i + 1}?";
            return change % 3 != 0 ? $"p.{first}{i + 1}fs*?" : null;
        }

        char replacement = altProtein[i];
        if (replacement == 'X')
            return null;
        // An in-frame change after which the protein still ends at the (correspondingly moved) reference stop.
        bool keepsStop = change % 3 == 0 && refProtein.EndsWith('*') && altProtein.EndsWith('*') &&
                         altProtein.Length == refProtein.Length + change / 3;
        if (replacement == '*' && !keepsStop)
            return $"p.{first}{i + 1}*";

        int stop = altProtein.IndexOf('*', i);
        if (first == '*' && !keepsStop)
        {
            // Stop loss: extension; the number counts from the first residue of the extension.
            string extension = stop < 0 ? "?" : (stop - i).ToString(System.Globalization.CultureInfo.InvariantCulture);
            return $"p.*{i + 1}{replacement}ext*{extension}";
        }

        if (change % 3 != 0)
        {
            string distance = stop < 0 ? "?" : (stop - i + 1).ToString(System.Globalization.CultureInfo.InvariantCulture);
            return $"p.{first}{i + 1}{replacement}fs*{distance}";
        }

        return DescribeInframe(refProtein, altProtein, i, (offset + Math.Max(reference.Length - 1, 0)) / 3, change / 3);
    }

    // p. of an equal-length change from the codons it covers; null for an incomplete or ambiguous codon.
    private static string? DescribeCodonSubstitution(
        string cds, string mutated, int offset, int length, GeneticCode code)
    {
        int from = offset / 3;
        int bases = ((offset + length - 1) / 3 - from + 1) * 3;
        if (from * 3 + bases > cds.Length)
            return null;
        string r = TranslateCodons(cds.Substring(from * 3, bases), code);
        string a = TranslateCodons(mutated.Substring(from * 3, bases), code);
        if (r.Contains('X') || a.Contains('X'))
            return null;

        int first = 0, last = r.Length - 1;
        while (first < r.Length && r[first] == a[first])
            first++;
        if (first == r.Length)
            return $"p.{r[0]}{from + 1}=";
        while (r[last] == a[last])
            last--;
        string range = ResidueRange(r[first..(last + 1)], from + first);
        return first == last ? $"p.{range}{a[first]}" : $"p.{range}delins{a[first..(last + 1)]}";
    }

    // In-frame changes: the common prefix is removed first, which places the description at the most C-terminal
    // position (3' rule at protein level).
    private static string? DescribeInframe(string refProtein, string altProtein, int i, int lastCodon, int change)
    {
        bool prematureStop = altProtein.EndsWith('*') && altProtein.Length < refProtein.Length + change;
        int suffix = 0;
        int refEnd, altEnd;
        if (prematureStop)
        {
            refEnd = Math.Min(Math.Max(lastCodon, i), refProtein.Length - 1) + 1;
            altEnd = altProtein.Length;
        }
        else
        {
            while (i + suffix < Math.Min(refProtein.Length, altProtein.Length) &&
                   refProtein[^(suffix + 1)] == altProtein[^(suffix + 1)])
            {
                suffix++;
            }

            refEnd = refProtein.Length - suffix;
            altEnd = altProtein.Length - suffix;
        }

        string removed = refProtein[i..refEnd];
        string added = altProtein[i..altEnd];
        if (added.Contains('X') || removed.Contains('X'))
            return null;

        string range = ResidueRange(removed, i);

        if (added.Length == 0)
            return removed.Length == 0 ? null : $"p.{range}del";
        if (removed.Length == 0)
        {
            if (i == 0)
                return null;
            if (i >= added.Length && refProtein.AsSpan(i - added.Length, added.Length).SequenceEqual(added))
            {
                return added.Length == 1
                    ? $"p.{added}{i}dup"
                    : $"p.{added[0]}{i - added.Length + 1}_{added[^1]}{i}dup";
            }

            return $"p.{refProtein[i - 1]}{i}_{refProtein[i]}{i + 1}ins{added}";
        }

        return removed.Length == 1 && added.Length == 1
            ? $"p.{range}{added}"
            : $"p.{range}delins{added}";
    }

    // "K23" or "K23_V25" for the residues at 0-based index <paramref name="index"/>; empty for none.
    private static string ResidueRange(string residues, int index)
    {
        if (residues.Length == 0)
            return string.Empty;
        if (residues.Length == 1)
            return $"{residues}{index + 1}";
        return $"{residues[0]}{index + 1}_{residues[^1]}{index + residues.Length}";
    }

    // 0-based CDS offset of the first replaced base (for an insertion, of the base after it). An insertion at an
    // exon edge, with one flank intronic, takes the position given by the exonic flank.
    private static int? ReplacedCodingOffset(TranscriptModel model, int start, int end, int deleted)
    {
        if (deleted > 0)
        {
            if (CodingIndex(model, start) is not int low || CodingIndex(model, end) is not int high ||
                Math.Abs(high - low) != end - start)
            {
                return null;
            }

            return Math.Min(low, high);
        }

        // Flanking bases in transcript orientation.
        var (before, after) = model.Strand > 0 ? (start - 1, start) : (start, start - 1);
        int? previous = CodingIndex(model, before);
        int? next = CodingIndex(model, after);
        if (previous is int p && next is int n)
            return n == p + 1 ? n : null;
        if (previous is int left && model.ExonicCdna(after) is null && left + 1 < model.CdsLength)
            return left + 1;
        if (next is int right && model.ExonicCdna(before) is null && right > 0)
            return right;
        return null;
    }

    private static int? CodingIndex(TranscriptModel model, int genomic)
    {
        if (model.ExonicCdna(genomic) is not int cdna || cdna < model.CdnaCodingStart || cdna > model.CdnaCodingEnd)
            return null;
        return cdna - model.CdnaCodingStart + model.PhasePadding;
    }

    // Translation through the first stop codon (inclusive); a start codon in first position reads as M.
    private static string ProteinUpToStop(string sequence, GeneticCode code)
    {
        string peptide = TranslateCodons(sequence[..(sequence.Length - sequence.Length % 3)], code);
        int stop = peptide.IndexOf('*');
        if (stop >= 0)
            peptide = peptide[..(stop + 1)];
        if (peptide.Length > 0 && peptide[0] != '*' && code.IsStartCodon(sequence[..3]))
            peptide = "M" + peptide[1..];
        return peptide;
    }
}
