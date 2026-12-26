namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region HLA nomenclature parsing and allele-specific HLA LOH (ONCO-HLA-001)

    /// <summary>
    /// Minimum number of colon-separated numeric fields of a class I / class II (and TAP) allele name: "All alleles
    /// receive at least a four digit name, which corresponds to the first two sets of digits" (hla.alleles.org
    /// "Naming Alleles"; Marsh et al. 2010, Tissue Antigens 75(4):291–455).
    /// </summary>
    private const int HlaMinFieldCount = 2;

    /// <summary>
    /// Maximum number of colon-separated numeric fields (type : protein : synonymous coding : non-coding): "up to
    /// four sets of digits separated by colons" (hla.alleles.org "Naming Alleles"; Marsh et al. 2010).
    /// </summary>
    private const int HlaMaxFieldCount = 4;

    private const string HlaGenePrefix = "HLA-";

    /// <summary>
    /// Genes that the WHO Nomenclature Committee names with the same field grammar but whose official symbols carry
    /// no <c>HLA-</c> prefix (IPD-IMGT/HLA release 3.66.0 <c>Allelelist.txt</c> / WHO gene list).
    /// </summary>
    private static readonly HashSet<string> GenesWithoutHlaPrefix =
        new(StringComparer.Ordinal) { "MICA", "MICB", "TAP1", "TAP2", "HFE" };

    /// <summary>
    /// Every gene of IPD-IMGT/HLA release 3.66.0 whose official symbol starts with <c>HLA-</c>. The release files
    /// (<c>Allelelist.txt</c>, <c>hla_nom_p.txt</c>, <c>hla_nom_g.txt</c>) list their names without that prefix
    /// (<c>A*02:01</c>), so the prefix is restored for these genes. An unprefixed name of any other gene is rejected:
    /// other gene families use star alleles too (<c>CYP2D6*04</c>).
    /// </summary>
    private static readonly HashSet<string> HlaGenes =
        new(StringComparer.Ordinal)
        {
            "A", "B", "C", "E", "F", "G", "H", "J", "K", "L", "N", "P", "R", "S", "T", "U", "V", "W", "Y",
            "DRA", "DRB1", "DRB2", "DRB3", "DRB4", "DRB5", "DRB6", "DRB7", "DRB8", "DRB9",
            "DQA1", "DQA2", "DQB1", "DQB2", "DOA", "DOB", "DMA", "DMB", "DPA1", "DPA2", "DPB1", "DPB2",
        };

    /// <summary>
    /// Genes whose first field is three digits wide and may stand alone (<c>MICA*002:01</c>, <c>MICA*005</c>): all
    /// 1153 MICA, MICB and HFE names of IPD-IMGT/HLA release 3.66.0.
    /// </summary>
    private static readonly HashSet<string> ThreeDigitTypeGenes =
        new(StringComparer.Ordinal) { "MICA", "MICB", "HFE" };

    /// <summary>
    /// Allele copy-number threshold below which an HLA allele is classified as lost. Source (verbatim):
    /// McGranahan et al. (2017), Cell 171(6):1259–1271 (PMC5720478) — "A copy number &lt; 0.5, is classified
    /// as subject to loss, and thereby indicative of LOH." The comparison is strict (CN must be &lt; 0.5).
    /// </summary>
    public const double HlaLohCopyNumberThreshold = 0.5;

    /// <summary>
    /// Allelic-imbalance significance threshold required before HLA LOH may be called. Source (verbatim):
    /// McGranahan et al. (2017), Cell 171(6):1259–1271 — "To avoid over-calling LOH, we also calculate a p
    /// value relating to allelic imbalance for each HLA gene. Allelic imbalance is determined if p &lt; 0.01
    /// using the paired Student's t-Test." The comparison is strict (p must be &lt; 0.01). Corroborated by the
    /// paired <c>t.test(..., paired=TRUE)</c> in mskcc/lohhla <c>LOHHLAscript.R</c>.
    /// </summary>
    public const double HlaLohAllelicImbalancePValueThreshold = 0.01;

    /// <summary>HLA expression-status suffix per WHO HLA Nomenclature ("Naming Alleles", hla.alleles.org).</summary>
    public enum HlaExpressionSuffix
    {
        /// <summary>No suffix — normally expressed allele.</summary>
        None,

        /// <summary><c>N</c> — Null allele (not expressed).</summary>
        Null,

        /// <summary><c>L</c> — Low cell-surface expression.</summary>
        Low,

        /// <summary><c>S</c> — Secreted molecule only (not on the cell surface).</summary>
        Secreted,

        /// <summary><c>C</c> — present in the Cytoplasm but not on the cell surface.</summary>
        Cytoplasm,

        /// <summary><c>A</c> — Aberrant expression (uncertain whether expressed).</summary>
        Aberrant,

        /// <summary><c>Q</c> — Questionable expression.</summary>
        Questionable,
    }

    /// <summary>
    /// Which of the two homologous HLA alleles at a locus was lost (had copy number below the loss threshold).
    /// </summary>
    public enum HlaLostAllele
    {
        /// <summary>No allele was lost (locus retained, no allele-specific LOH).</summary>
        None,

        /// <summary>The first allele (allele 1) is the lost allele.</summary>
        Allele1,

        /// <summary>The second allele (allele 2) is the lost allele.</summary>
        Allele2,

        /// <summary>Both alleles fell below the loss threshold (homozygous loss; not allele-specific LOH).</summary>
        Both,
    }

    /// <summary>
    /// A parsed allele name per the WHO HLA Nomenclature. Format: <c>HLA-&lt;Gene&gt;*F1:F2[:F3[:F4]][suffix]</c>.
    /// Two values are equal when gene, fields and suffix are equal.
    /// Source: hla.alleles.org "Naming Alleles"; Marsh et al. (2010), Tissue Antigens 75(4):291–455.
    /// </summary>
    /// <param name="Gene">Gene name (e.g. "A", "B", "C", "DRB1", "MICA"), upper-cased, without the <c>HLA-</c> prefix.</param>
    /// <param name="Fields">The numeric fields, each as its original digit string (e.g. ["02","01"]): 2–4, or 1–4 for
    /// MICA, MICB and HFE. Field 1 = type/allele group; Field 2 = specific HLA protein; Field 3 = synonymous coding
    /// substitutions; Field 4 = non-coding differences.</param>
    /// <param name="Suffix">Optional expression-status suffix (None when absent).</param>
    public readonly record struct HlaAllele(string Gene, IReadOnlyList<string> Fields, HlaExpressionSuffix Suffix)
    {
        /// <summary>The allele-group (first) field — the serological "type" digits.</summary>
        public string AlleleGroup => Fields[0];

        /// <summary>The specific-HLA-protein (second) field; empty for a one-field MICA, MICB or HFE name.</summary>
        public string Protein => Fields.Count > 1 ? Fields[1] : string.Empty;

        /// <summary>The canonical normalized allele name, e.g. <c>HLA-A*02:01:01:02L</c> or <c>MICA*008:01</c>.</summary>
        public string Name
        {
            get
            {
                string body = FormatHlaName(Gene, Fields);
                return Suffix == HlaExpressionSuffix.None ? body : body + SuffixLetter(Suffix);
            }
        }

        /// <summary>Value equality: same gene, same field strings in the same order, same suffix.</summary>
        public bool Equals(HlaAllele other) =>
            Gene == other.Gene && Suffix == other.Suffix && HlaFieldsEqual(Fields, other.Fields);

        /// <inheritdoc/>
        public override int GetHashCode() => HashCode.Combine(Gene, Suffix, HlaFieldsHash(Fields));
    }

    /// <summary>Kind of a WHO allele-group code (hla.alleles.org "P Groups" / "G Groups").</summary>
    public enum HlaAlleleGroupKind
    {
        /// <summary><c>P</c> — alleles with the same protein sequence of the peptide-binding domains (exons 2 and 3
        /// for class I, exon 2 for class II); the letter follows the first two fields.</summary>
        P,

        /// <summary><c>G</c> — alleles with identical nucleotide sequences of the exons encoding the peptide-binding
        /// domains; the letter follows the first three fields.</summary>
        G,
    }

    /// <summary>
    /// A parsed P or G group code, e.g. <c>HLA-A*02:01P</c>, <c>HLA-A*02:01:01G</c>. A group code designates a set of
    /// alleles, named after its lowest-numbered member; it is not an allele name. Source: hla.alleles.org "P Groups",
    /// "G Groups"; Marsh et al. (2010).
    /// </summary>
    /// <param name="Gene">Gene name, upper-cased, without the <c>HLA-</c> prefix.</param>
    /// <param name="Fields">The two (P) or three (G) numeric fields.</param>
    /// <param name="Kind">P or G.</param>
    public readonly record struct HlaAlleleGroup(string Gene, IReadOnlyList<string> Fields, HlaAlleleGroupKind Kind)
    {
        /// <summary>The canonical code, e.g. <c>HLA-A*02:01:01G</c>.</summary>
        public string Name => FormatHlaName(Gene, Fields) + (Kind == HlaAlleleGroupKind.P ? 'P' : 'G');

        /// <summary>Value equality: same gene, same field strings in the same order, same kind.</summary>
        public bool Equals(HlaAlleleGroup other) =>
            Gene == other.Gene && Kind == other.Kind && HlaFieldsEqual(Fields, other.Fields);

        /// <inheritdoc/>
        public override int GetHashCode() => HashCode.Combine(Gene, Kind, HlaFieldsHash(Fields));
    }

    private static string FormatHlaName(string gene, IReadOnlyList<string> fields) =>
        (GenesWithoutHlaPrefix.Contains(gene) ? string.Empty : HlaGenePrefix) + gene + "*" + string.Join(":", fields);

    private static bool HlaFieldsEqual(IReadOnlyList<string>? x, IReadOnlyList<string>? y) =>
        ReferenceEquals(x, y) || (x is not null && y is not null && x.SequenceEqual(y));

    private static int HlaFieldsHash(IReadOnlyList<string>? fields)
    {
        var hash = new HashCode();
        foreach (string field in fields ?? [])
        {
            hash.Add(field);
        }

        return hash.ToHashCode();
    }

    /// <summary>
    /// Caller-supplied allele-specific copy-number evidence at one HLA gene, as produced by an HLA copy-number
    /// caller (e.g. LOHHLA): the estimated copy number of each of the two homologous alleles plus the
    /// allelic-imbalance p value. Source: McGranahan et al. (2017) — LOHHLA reports per-allele copy number
    /// (<c>HLA_type1copyNum_withBAFBin</c>, <c>HLA_type2copyNum_withBAFBin</c>) and a paired-t-test
    /// allelic-imbalance p value (<c>PVal_unique</c>). <see cref="EstimateHlaAlleleLoss"/> computes them from coverage.
    /// </summary>
    /// <param name="Allele1">Allele 1 name (informational).</param>
    /// <param name="Allele1CopyNumber">Estimated raw copy number of allele 1 (finite; may be slightly negative).</param>
    /// <param name="Allele2">Allele 2 name (informational).</param>
    /// <param name="Allele2CopyNumber">Estimated raw copy number of allele 2 (finite; may be slightly negative).</param>
    /// <param name="AllelicImbalancePValue">Paired Student's t-test p value for allelic imbalance, in [0, 1].</param>
    public readonly record struct HlaAlleleCopyNumber(
        string Allele1,
        double Allele1CopyNumber,
        string Allele2,
        double Allele2CopyNumber,
        double AllelicImbalancePValue);

    /// <summary>Result of an allele-specific HLA LOH determination (LOHHLA classification).</summary>
    /// <param name="IsLoh">True iff allele-specific HLA LOH was called (one allele lost with significant imbalance).</param>
    /// <param name="LostAllele">Which allele was lost (<see cref="HlaLostAllele.None"/> when no LOH;
    /// <see cref="HlaLostAllele.Both"/>, with <paramref name="IsLoh"/> false, when both are below the threshold).</param>
    /// <param name="AllelicImbalanceSignificant">True iff the allelic-imbalance p value is below the threshold.</param>
    public readonly record struct HlaLohResult(bool IsLoh, HlaLostAllele LostAllele, bool AllelicImbalanceSignificant);

    private static char SuffixLetter(HlaExpressionSuffix suffix) => suffix switch
    {
        HlaExpressionSuffix.Null => 'N',
        HlaExpressionSuffix.Low => 'L',
        HlaExpressionSuffix.Secreted => 'S',
        HlaExpressionSuffix.Cytoplasm => 'C',
        HlaExpressionSuffix.Aberrant => 'A',
        HlaExpressionSuffix.Questionable => 'Q',
        _ => '\0',
    };

    private static bool TryMapSuffix(char letter, out HlaExpressionSuffix suffix)
    {
        // WHO HLA Nomenclature expression-status suffixes (hla.alleles.org "Naming Alleles").
        switch (letter)
        {
            case 'N': suffix = HlaExpressionSuffix.Null; return true;
            case 'L': suffix = HlaExpressionSuffix.Low; return true;
            case 'S': suffix = HlaExpressionSuffix.Secreted; return true;
            case 'C': suffix = HlaExpressionSuffix.Cytoplasm; return true;
            case 'A': suffix = HlaExpressionSuffix.Aberrant; return true;
            case 'Q': suffix = HlaExpressionSuffix.Questionable; return true;
            default: suffix = HlaExpressionSuffix.None; return false;
        }
    }

    /// <summary>
    /// Parses and validates an allele name per the WHO HLA Nomenclature
    /// (<c>HLA-&lt;Gene&gt;*F1:F2[:F3[:F4]][suffix]</c>). The input is trimmed and upper-cased. The <c>HLA-</c> prefix may
    /// be left out for the HLA genes of the IPD-IMGT/HLA database, whose release files write <c>A*02:01</c>;
    /// <see cref="HlaAllele.Name"/> always has it. MICA, MICB, TAP1, TAP2 and HFE names do not officially carry the
    /// prefix; it is accepted and dropped. Every field has at least two digits, a leading zero only pads 1–9 ("a
    /// single leading zero must be added to all fields containing the values 1–9, but beyond that no leading zeros are
    /// allowed", Marsh et al. 2010), and the first field of MICA, MICB and HFE is padded to three digits. An optional
    /// expression-status letter (N/L/S/C/A/Q) may follow the last field. Membership of the name in the IPD-IMGT/HLA
    /// database is not checked. Source: hla.alleles.org "Naming Alleles", "Nomenclature update April 2010"; Marsh et
    /// al. (2010), Tissue Antigens 75(4):291–455.
    /// </summary>
    /// <param name="alleleName">The HLA allele name to parse.</param>
    /// <returns>The parsed <see cref="HlaAllele"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alleleName"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="alleleName"/> is empty or whitespace.</exception>
    /// <exception cref="FormatException">The name does not conform to WHO HLA nomenclature (missing
    /// <c>*</c>; malformed gene symbol; no <c>HLA-</c> prefix and not a gene of the database; wrong number of fields; a field that is not a correctly
    /// padded digit group; an invalid trailing letter, including the P and G group codes, for which see
    /// <see cref="ParseHlaAlleleGroup"/>).</exception>
    public static HlaAllele ParseHlaAllele(string alleleName)
    {
        ArgumentNullException.ThrowIfNull(alleleName);
        ThrowIfBlankHlaName(alleleName, nameof(alleleName));
        string? error = ParseHlaAlleleCore(alleleName, out HlaAllele allele);
        return error is null ? allele : throw new FormatException($"{error}: '{alleleName}'.");
    }

    /// <summary>
    /// Non-throwing variant of <see cref="ParseHlaAllele(string)"/>. Returns true and the parsed allele on
    /// success; false and the default value when the name is null/empty or does not conform to WHO HLA
    /// nomenclature.
    /// </summary>
    /// <param name="alleleName">The HLA allele name to parse.</param>
    /// <param name="allele">The parsed allele on success; default otherwise.</param>
    /// <returns>True if parsing succeeded; otherwise false.</returns>
    public static bool TryParseHlaAllele(string? alleleName, out HlaAllele allele)
    {
        allele = default;
        return alleleName is not null && ParseHlaAlleleCore(alleleName, out allele) is null;
    }

    /// <summary>
    /// Parses and validates a WHO allele-group code: <c>HLA-&lt;Gene&gt;*F1:F2P</c> or
    /// <c>HLA-&lt;Gene&gt;*F1:F2:F3G</c>. "[P groups] will be designated by an upper case 'P' which follows the 2 field
    /// allele designation"; the 'G' "follows the first 3 fields" (hla.alleles.org "P Groups", "G Groups"; Marsh et al.
    /// 2010). The letter is case-sensitive. Gene, prefix and field rules are those of <see cref="ParseHlaAllele(string)"/>.
    /// </summary>
    /// <param name="groupName">The group code to parse.</param>
    /// <returns>The parsed <see cref="HlaAlleleGroup"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="groupName"/> is null.</exception>
    /// <exception cref="ArgumentException"><paramref name="groupName"/> is empty or whitespace.</exception>
    /// <exception cref="FormatException">The text is not a P or G group code.</exception>
    public static HlaAlleleGroup ParseHlaAlleleGroup(string groupName)
    {
        ArgumentNullException.ThrowIfNull(groupName);
        ThrowIfBlankHlaName(groupName, nameof(groupName));
        string? error = ParseHlaAlleleGroupCore(groupName, out HlaAlleleGroup group);
        return error is null ? group : throw new FormatException($"{error}: '{groupName}'.");
    }

    /// <summary>Non-throwing variant of <see cref="ParseHlaAlleleGroup(string)"/>.</summary>
    /// <param name="groupName">The group code to parse.</param>
    /// <param name="group">The parsed code on success; default otherwise.</param>
    /// <returns>True if parsing succeeded; otherwise false.</returns>
    public static bool TryParseHlaAlleleGroup(string? groupName, out HlaAlleleGroup group)
    {
        group = default;
        return groupName is not null && ParseHlaAlleleGroupCore(groupName, out group) is null;
    }

    private static void ThrowIfBlankHlaName(string name, string parameterName)
    {
        if (string.IsNullOrWhiteSpace(name))
        {
            throw new ArgumentException("HLA name must not be empty or whitespace.", parameterName);
        }
    }

    // Returns null on success, otherwise the reason of the rejection.
    private static string? ParseHlaAlleleCore(string name, out HlaAllele allele)
    {
        allele = default;
        string? error = SplitHlaName(name, out string gene, out string[] fields, out char? letter);
        if (error is not null)
        {
            return error;
        }

        var suffix = HlaExpressionSuffix.None;
        if (letter is char c && !TryMapSuffix(char.ToUpperInvariant(c), out suffix))
        {
            return $"Invalid HLA expression-status suffix '{c}' (allowed: N, L, S, C, A, Q; P and G are group codes)";
        }

        int minimum = ThreeDigitTypeGenes.Contains(gene) ? 1 : HlaMinFieldCount;
        if (fields.Length < minimum || fields.Length > HlaMaxFieldCount)
        {
            return $"HLA allele name must have between {minimum} and {HlaMaxFieldCount} colon-separated fields, found {fields.Length}";
        }

        allele = new HlaAllele(gene, fields, suffix);
        return null;
    }

    private static string? ParseHlaAlleleGroupCore(string name, out HlaAlleleGroup group)
    {
        const int PGroupFieldCount = 2;
        const int GGroupFieldCount = 3;

        group = default;
        string? error = SplitHlaName(name, out string gene, out string[] fields, out char? letter);
        if (error is not null)
        {
            return error;
        }

        if (letter is not ('P' or 'G'))
        {
            return "HLA group code must end with an upper-case 'P' or 'G'";
        }

        (HlaAlleleGroupKind kind, int required) = letter == 'P'
            ? (HlaAlleleGroupKind.P, PGroupFieldCount)
            : (HlaAlleleGroupKind.G, GGroupFieldCount);
        if (fields.Length != required)
        {
            return $"A {letter} group code has exactly {required} fields, found {fields.Length}";
        }

        group = new HlaAlleleGroup(gene, fields, kind);
        return null;
    }

    // Splits "[HLA-]<gene>*<f1>:<f2>…[letter]" and validates gene and fields; returns null or the rejection reason.
    private static string? SplitHlaName(string name, out string gene, out string[] fields, out char? letter)
    {
        gene = string.Empty;
        fields = [];
        letter = null;

        string text = name.Trim();
        bool hasPrefix = text.StartsWith(HlaGenePrefix, StringComparison.OrdinalIgnoreCase);
        string body = hasPrefix ? text[HlaGenePrefix.Length..] : text;
        int star = body.IndexOf('*');
        if (star <= 0 || star == body.Length - 1)
        {
            return "HLA allele name must have a gene and field block separated by '*'";
        }

        gene = body[..star].ToUpperInvariant();
        if (!char.IsAsciiLetter(gene[0]) || !gene.All(char.IsAsciiLetterOrDigit))
        {
            return "HLA gene symbol must be a letter followed by letters or digits";
        }

        if (gene == "CW")
        {
            return "The HLA-C gene symbol of an allele name is 'C' since the April 2010 nomenclature update, not 'Cw'";
        }

        if (!hasPrefix && !HlaGenes.Contains(gene) && !GenesWithoutHlaPrefix.Contains(gene))
        {
            return $"'{gene}' is not a gene of the IPD-IMGT/HLA database; a name of another HLA gene must start with '{HlaGenePrefix}'";
        }

        string fieldBlock = body[(star + 1)..];
        if (char.IsLetter(fieldBlock[^1]))
        {
            letter = fieldBlock[^1];
            fieldBlock = fieldBlock[..^1];
        }

        fields = fieldBlock.Split(':');
        for (int i = 0; i < fields.Length; i++)
        {
            int paddedWidth = i == 0 && ThreeDigitTypeGenes.Contains(gene) ? 3 : 2;
            if (!IsHlaField(fields[i], paddedWidth))
            {
                return $"HLA allele field '{fields[i]}' must be a positive number zero-padded to {paddedWidth} digits";
            }
        }

        return null;
    }

    private static bool IsHlaField(string field, int paddedWidth) =>
        field.Length >= paddedWidth
        && field.All(char.IsAsciiDigit)
        && field.AsSpan().ContainsAnyExcept('0')
        && (field.Length == paddedWidth || field[0] != '0');

    /// <summary>
    /// Classifies allele-specific HLA loss of heterozygosity from caller-supplied per-allele copy number and
    /// the allelic-imbalance p value, per the LOHHLA decision rule. HLA LOH is called iff <b>exactly one</b>
    /// of the two homologous alleles has copy number strictly below
    /// <see cref="HlaLohCopyNumberThreshold"/> (0.5) <b>and</b> the allelic-imbalance p value is strictly
    /// below <see cref="HlaLohAllelicImbalancePValueThreshold"/> (0.01). If both alleles fall below the loss
    /// threshold the locus is reported as homozygous loss (<see cref="HlaLostAllele.Both"/>), whatever the p value: it is
    /// not an allele-specific LOH call, and two alleles lost alike show no imbalance.
    /// <see cref="HlaLohResult.AllelicImbalanceSignificant"/> tells whether p was below the threshold. Source: McGranahan et al. (2017), Cell 171(6):1259–1271 (PMC5720478) — "A copy
    /// number &lt; 0.5, is classified as subject to loss, and thereby indicative of LOH" and "Allelic
    /// imbalance is determined if p &lt; 0.01 using the paired Student's t-Test".
    /// </summary>
    /// <remarks>
    /// The copy numbers are LOHHLA's raw estimates. They are not clamped: with purity ρ an allele without tumour reads
    /// has (ρ − 1)/ρ ≤ 0 copies, so a lost allele often has a slightly negative value, which is accepted here.
    /// </remarks>
    /// <param name="alleleCopyNumber">Per-allele raw copy number and allelic-imbalance p value.</param>
    /// <returns>The HLA LOH classification.</returns>
    /// <exception cref="ArgumentException">A copy number is not finite, or the p value is outside [0, 1].</exception>
    public static HlaLohResult DetectHlaLoh(HlaAlleleCopyNumber alleleCopyNumber)
    {
        if (!double.IsFinite(alleleCopyNumber.Allele1CopyNumber) || !double.IsFinite(alleleCopyNumber.Allele2CopyNumber))
        {
            throw new ArgumentException("HLA allele copy numbers must be finite.", nameof(alleleCopyNumber));
        }

        // The p value must be finite and in [0, 1]. NaN must be rejected explicitly: both `NaN < 0.0` and
        // `NaN > 1.0` are false, so a NaN p value would otherwise pass this check and silently be treated as
        // not-significant in the `< 0.01` test rather than reported as malformed input.
        if (!double.IsFinite(alleleCopyNumber.AllelicImbalancePValue)
            || alleleCopyNumber.AllelicImbalancePValue is < 0.0 or > 1.0)
        {
            throw new ArgumentException("Allelic-imbalance p value must be in [0, 1].", nameof(alleleCopyNumber));
        }

        // LOHHLA over-calling guard: significant allelic imbalance (paired t-test p < 0.01) is required.
        bool imbalanceSignificant = alleleCopyNumber.AllelicImbalancePValue < HlaLohAllelicImbalancePValueThreshold;

        bool allele1Lost = alleleCopyNumber.Allele1CopyNumber < HlaLohCopyNumberThreshold;
        bool allele2Lost = alleleCopyNumber.Allele2CopyNumber < HlaLohCopyNumberThreshold;

        if (allele1Lost && allele2Lost)
        {
            // Homozygous loss, not allele-specific LOH: the imbalance guard protects LOH calls only (ASM-01).
            return new HlaLohResult(false, HlaLostAllele.Both, imbalanceSignificant);
        }

        if (imbalanceSignificant && allele1Lost)
        {
            return new HlaLohResult(true, HlaLostAllele.Allele1, true);
        }

        if (imbalanceSignificant && allele2Lost)
        {
            return new HlaLohResult(true, HlaLostAllele.Allele2, true);
        }

        return new HlaLohResult(false, HlaLostAllele.None, imbalanceSignificant);
    }

    /// <summary>LOHHLA's minimum matched-normal depth: a position is used when its normal depth is &gt; 30
    /// (<c>--minCoverageFilter</c> default of mskcc/lohhla).</summary>
    public const int HlaDefaultMinimumNormalDepth = 30;

    /// <summary>LOHHLA's coverage bin width in bp: coverage is binned "at 150 base pair intervals" (McGranahan et al.
    /// 2017, STAR Methods, LOHHLA step 4; <c>binSize</c> of mskcc/lohhla).</summary>
    public const int HlaDefaultBinSize = 150;

    // Constant added to the tumour/normal ratio before the log2 of the imbalance t-tests (mskcc/lohhla).
    private const double HlaImbalanceRatioOffset = 0.0001;

    // LOHHLA warns below five mismatch positions, and when one allele has < 5 % of the covered mismatches of the other.
    private const int HlaFewMismatchPositions = 5;
    private const double HlaSuspectTypeCoverageRatio = 0.05;

    private const double HlaConfidenceUpperProbability = 0.975; // two-sided 95 % interval (R t.test default)

    /// <summary>Tumour and matched-normal read depth at one position of an HLA allele reference sequence.</summary>
    /// <param name="Position">1-based position in the allele's reference sequence.</param>
    /// <param name="TumorDepth">Tumour reads covering the position (≥ 0).</param>
    /// <param name="NormalDepth">Matched-normal reads covering the position (≥ 0).</param>
    public readonly record struct HlaPositionDepth(int Position, int TumorDepth, int NormalDepth);

    /// <summary>
    /// Allele-specific coverage of one HLA allele: the depth of the reads aligned to that allele's reference sequence.
    /// </summary>
    /// <param name="Allele">Allele name (informational; equal names mean a homozygous locus).</param>
    /// <param name="Depths">Depth at every covered position (each position once). A position that is absent counts as not
    /// covered in the normal; a position with normal but no tumour reads must be listed with tumour depth 0.</param>
    /// <param name="UniqueReadDepths">For the mismatch positions, the number of reads when each read is counted at one
    /// mismatch position only (<see cref="CountHlaUniqueReads"/>). Positions that are absent count as 0 reads.</param>
    public sealed record HlaAlleleCoverage(
        string Allele,
        IReadOnlyList<HlaPositionDepth> Depths,
        IReadOnlyList<HlaPositionDepth> UniqueReadDepths);

    /// <summary>A position at which the two homologous HLA alleles differ, in the coordinates of each allele.</summary>
    /// <param name="Position1">1-based position in allele 1 (for a gap in allele 1: the next allele-1 base).</param>
    /// <param name="Position2">1-based position in allele 2 (for a gap in allele 2: the next allele-2 base).</param>
    public readonly record struct HlaMismatchSite(int Position1, int Position2);

    /// <summary>An aligned read on an HLA allele reference sequence.</summary>
    /// <param name="Name">Read name including its mate number, so that the two mates are different reads.</param>
    /// <param name="Start">1-based first reference position covered.</param>
    /// <param name="End">1-based last reference position covered (inclusive).</param>
    public readonly record struct HlaReadSpan(string Name, int Start, int End);

    /// <summary>How the mismatch sites of one coverage bin are reduced to the bin's copy number.</summary>
    public enum HlaBinSummary
    {
        /// <summary>The first mismatch site of the bin, as the released LOHHLA code does
        /// (<c>combinedTable[!duplicated(combinedTable$binNum),]</c>); reproduces LOHHLA's output columns.</summary>
        FirstSite,

        /// <summary>The median over the bin's mismatch sites, as the paper describes: "For each bin, the median
        /// Allele 1 and Allele 2 copy number is then determined" (McGranahan et al. 2017, STAR Methods, step 5).</summary>
        SiteMedian,
    }

    /// <summary>Parameters of <see cref="EstimateHlaAlleleLoss"/>.</summary>
    public sealed record HlaAlleleLossOptions
    {
        /// <summary>Tumour purity ρ in (0, 1]; null (together with <see cref="TumorPloidy"/>) to test allelic imbalance only.</summary>
        public double? TumorPurity { get; init; }

        /// <summary>Tumour ploidy ψ &gt; 0; null (together with <see cref="TumorPurity"/>) to test allelic imbalance only.</summary>
        public double? TumorPloidy { get; init; }

        /// <summary>LOHHLA's multiplication factor M: uniquely mapped reads of the normal sample divided by those of the
        /// tumour sample (&gt; 0). Ignored without a matched normal.</summary>
        public double LibrarySizeFactor { get; init; } = 1.0;

        /// <summary>A position is used only when its normal depth is strictly greater than this value (≥ 0).</summary>
        public int MinimumNormalDepth { get; init; } = HlaDefaultMinimumNormalDepth;

        /// <summary>Coverage bin width in bp (&gt; 0).</summary>
        public int BinSize { get; init; } = HlaDefaultBinSize;

        /// <summary>How the sites of a bin are reduced to one copy number.</summary>
        public HlaBinSummary BinSummary { get; init; } = HlaBinSummary.FirstSite;

        /// <summary>False for a tumour without matched normal: as in LOHHLA the normal depth of every listed position is
        /// then taken as <see cref="MinimumNormalDepth"/> + 1 and M as 1. Every position of the allele reference should
        /// then be listed, including those without tumour reads.</summary>
        public bool HasMatchedNormal { get; init; } = true;
    }

    /// <summary>Whether, and if not why not, the locus could be analysed.</summary>
    public enum HlaLossAssessment
    {
        /// <summary>The locus was analysed.</summary>
        Assessed,

        /// <summary>The alleles are identical or have no mismatch position: allele-specific loss is undefined.</summary>
        NoMismatchSites,

        /// <summary>For one of the alleles no position exceeds the minimum normal depth.</summary>
        NoCoveredPosition,

        /// <summary>No mismatch position exceeds the minimum normal depth in both alleles.</summary>
        NoCoveredMismatchSite,
    }

    /// <summary>LOHHLA's quality warnings.</summary>
    [Flags]
    public enum HlaLossWarnings
    {
        /// <summary>No warning.</summary>
        None = 0,

        /// <summary>The alleles differ at fewer than five positions.</summary>
        FewMismatchSites = 1,

        /// <summary>Allele 1 has less than 5 % of the covered mismatch positions of allele 2: check its HLA type.</summary>
        CheckAllele1Type = 2,

        /// <summary>Allele 2 has less than 5 % of the covered mismatch positions of allele 1: check its HLA type.</summary>
        CheckAllele2Type = 4,
    }

    /// <summary>A median copy number with the 95 % t confidence interval of the mean of the same values.</summary>
    /// <param name="CopyNumber">Median raw copy number (not clamped; may be slightly negative).</param>
    /// <param name="Lower">Lower 95 % limit; null for fewer than two values or constant values.</param>
    /// <param name="Upper">Upper 95 % limit; null for fewer than two values or constant values.</param>
    public readonly record struct HlaCopyNumberEstimate(double CopyNumber, double? Lower, double? Upper);

    /// <summary>
    /// LOHHLA's four copy-number estimates of one allele. LOHHLA recommends <paramref name="BinnedWithBaf"/> and calls
    /// the others legacy. A value is null when purity and ploidy were not given or no site yields a number.
    /// </summary>
    /// <param name="BinnedWithBaf">From the bin logR and the site BAF (<c>copyNum_withBAFBin</c>).</param>
    /// <param name="BinnedWithoutBaf">From the allele's own bin logR (<c>copyNum_withoutBAFBin</c>).</param>
    /// <param name="PerSiteWithBaf">From site logR and BAF, without binning (<c>copyNum_withBAF</c>).</param>
    /// <param name="PerSiteWithoutBaf">From the allele's own site logR (<c>copyNum_withoutBAF</c>).</param>
    public readonly record struct HlaAlleleCopyNumberEstimates(
        HlaCopyNumberEstimate? BinnedWithBaf,
        HlaCopyNumberEstimate? BinnedWithoutBaf,
        HlaCopyNumberEstimate? PerSiteWithBaf,
        HlaCopyNumberEstimate? PerSiteWithoutBaf);

    /// <summary>Result of <see cref="EstimateHlaAlleleLoss"/>.</summary>
    /// <param name="Assessment">Whether the locus could be analysed; if not, every estimate below is null.</param>
    /// <param name="Warnings">Quality warnings.</param>
    /// <param name="CoveredMismatchSites">Mismatch sites with sufficient normal depth in both alleles.</param>
    /// <param name="SupportingSitePercent">Percentage of those sites that agree on the direction of the imbalance.</param>
    /// <param name="Allele1MedianLogR">Median log2(tumour/normal · M) of allele 1 over the mismatch sites.</param>
    /// <param name="Allele2MedianLogR">Median log2(tumour/normal · M) of allele 2 over the mismatch sites.</param>
    /// <param name="LowerCoverageAllele">The allele with the lower of these medians (LOHHLA <c>LossAllele</c>: potentially,
    /// not necessarily, lost); None when they are equal.</param>
    /// <param name="Allele1CopyNumbers">Copy-number estimates of allele 1.</param>
    /// <param name="Allele2CopyNumbers">Copy-number estimates of allele 2.</param>
    /// <param name="AllelicImbalancePValue">Paired t-test on logR with each read counted once (<c>PVal_unique</c>); this
    /// is the p value of the LOH rule. Null for fewer than two sites or constant differences.</param>
    /// <param name="UnpairedPValue">Welch t-test on the same values (<c>UnPairedPval_unique</c>).</param>
    /// <param name="AllReadsPairedPValue">Paired t-test on the full depths (<c>PVal</c>, legacy: reads are counted at every
    /// mismatch they cover, so sites are not independent).</param>
    /// <param name="AllReadsUnpairedPValue">Welch t-test on the full depths (<c>UnPairedPval</c>, legacy).</param>
    /// <param name="Loh"><see cref="DetectHlaLoh"/> applied to the <c>BinnedWithBaf</c> copy numbers and
    /// <paramref name="AllelicImbalancePValue"/>; null when one of them is not available.</param>
    public sealed record HlaAlleleLossEstimate(
        HlaLossAssessment Assessment,
        HlaLossWarnings Warnings,
        int CoveredMismatchSites,
        double? SupportingSitePercent,
        double? Allele1MedianLogR,
        double? Allele2MedianLogR,
        HlaLostAllele LowerCoverageAllele,
        HlaAlleleCopyNumberEstimates Allele1CopyNumbers,
        HlaAlleleCopyNumberEstimates Allele2CopyNumbers,
        double? AllelicImbalancePValue,
        double? UnpairedPValue,
        double? AllReadsPairedPValue,
        double? AllReadsUnpairedPValue,
        HlaLohResult? Loh);

    /// <summary>
    /// Lists the positions at which two aligned HLA allele sequences differ (LOHHLA step 3). LOHHLA aligns the two
    /// allele references locally with match +2, mismatch −1 and a gap of length k costing −2 − 4k, which is
    /// <c>SequenceAligner.LocalAlignAffine(allele1, allele2, new ScoringMatrix(2, -1, -2, -4))</c>.
    /// </summary>
    /// <remarks>
    /// Positions are those of the full input sequences: the start offset of the local alignment is added. The released
    /// LOHHLA code numbers from the start of the aligned segment, which is the same unless the alignment is trimmed at
    /// the 5′ end, where its positions no longer match the read coordinates.
    /// </remarks>
    /// <param name="alignment">Pairwise alignment of allele 1 with allele 2.</param>
    /// <returns>The differing columns in alignment order; a gap yields one site per gapped column.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="alignment"/> is null.</exception>
    /// <exception cref="ArgumentException">The aligned strings have different lengths.</exception>
    public static IReadOnlyList<HlaMismatchSite> FindHlaMismatchSites(AlignmentResult alignment)
    {
        ArgumentNullException.ThrowIfNull(alignment);
        string aligned1 = alignment.AlignedSequence1;
        string aligned2 = alignment.AlignedSequence2;
        if (aligned1.Length != aligned2.Length)
        {
            throw new ArgumentException("The aligned sequences must have the same length.", nameof(alignment));
        }

        var sites = new List<HlaMismatchSite>();
        int position1 = alignment.StartPosition1 + 1;
        int position2 = alignment.StartPosition2 + 1;
        for (int i = 0; i < aligned1.Length; i++)
        {
            char base1 = char.ToUpperInvariant(aligned1[i]);
            char base2 = char.ToUpperInvariant(aligned2[i]);
            if (base1 != base2)
            {
                sites.Add(new HlaMismatchSite(position1, position2));
            }

            if (base1 != '-')
            {
                position1++;
            }

            if (base2 != '-')
            {
                position2++;
            }
        }

        return sites;
    }

    /// <summary>
    /// Counts the reads at each mismatch position so that a read covering several of them contributes only once, at the
    /// lowest position it covers (LOHHLA step 3, "unique" coverage; bedtools intersect followed by removal of
    /// repeated read names in mskcc/lohhla).
    /// </summary>
    /// <param name="reads">Reads aligned to one allele.</param>
    /// <param name="mismatchPositions">1-based mismatch positions of that allele (repetitions are ignored).</param>
    /// <returns>For every distinct mismatch position the number of reads assigned to it (0 included).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A read ends before it starts.</exception>
    public static IReadOnlyDictionary<int, int> CountHlaUniqueReads(
        IEnumerable<HlaReadSpan> reads,
        IEnumerable<int> mismatchPositions)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(mismatchPositions);
        int[] positions = mismatchPositions.Distinct().Order().ToArray();
        var firstPositionOfRead = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (HlaReadSpan read in reads)
        {
            if (read.End < read.Start)
            {
                throw new ArgumentException($"Read '{read.Name}' ends before it starts.", nameof(reads));
            }

            int index = Array.BinarySearch(positions, read.Start);
            index = index < 0 ? ~index : index;
            if (index < positions.Length && positions[index] <= read.End
                && (!firstPositionOfRead.TryGetValue(read.Name, out int known) || positions[index] < known))
            {
                firstPositionOfRead[read.Name] = positions[index];
            }
        }

        var counts = positions.ToDictionary(static p => p, static _ => 0);
        foreach (int position in firstPositionOfRead.Values)
        {
            counts[position]++;
        }

        return counts;
    }

    /// <summary>
    /// Estimates the allele-specific copy number of the two homologous alleles of an HLA gene from tumour and normal
    /// coverage, tests allelic imbalance, and calls allele-specific LOH — steps 3 to 5 of LOHHLA (McGranahan et al.
    /// 2017, Cell 171(6):1259–1271, STAR Methods; mskcc/lohhla for the details the paper leaves open).
    /// </summary>
    /// <remarks>
    /// <para>Positions with normal depth &gt; <see cref="HlaAlleleLossOptions.MinimumNormalDepth"/> are used; mismatch
    /// sites must pass in both alleles. With M the library-size factor, per site: logR = log2(T/N · M) for each allele and
    /// for the two together, BAF = T₁/(T₁ + T₂). The combined logR of a bin is
    /// log2((med T₁ + med T₂)/(med N₁ + med N₂) · M) over the positions of the bin. Then, as in ASCAT with γ = 1,
    /// n₁ = (ρ − 1 + BAF·2^logR·(2(1 − ρ) + ρψ))/ρ and n₂ = (ρ − 1 + (1 − BAF)·2^logR·(2(1 − ρ) + ρψ))/ρ, reduced to one
    /// value per bin (<see cref="HlaBinSummary"/>) and to the median over the bins.</para>
    /// <para>The bins start at the first used position of either allele; the last one also takes the remainder (it is
    /// up to 2·150 − 1 bp long) and a bin's depth medians include its end position, as in the released code. A locus
    /// shorter than one bin forms one bin. A position that takes part in several mismatch columns (gaps) is used once,
    /// with the mean (copy number) or median (t-tests) of its partners.</para>
    /// <para>Imbalance: t-tests of log2((T/N + 0.0001)·M) between the alleles over the sites; T and N are the unique
    /// read counts + 1 for the p value of the LOH rule.</para>
    /// <para>Research use only. LOHHLA is subject to patent application PCT/GB2018/052004 and its own licence.</para>
    /// </remarks>
    /// <param name="allele1">Coverage of allele 1.</param>
    /// <param name="allele2">Coverage of allele 2.</param>
    /// <param name="mismatchSites">Positions at which the alleles differ (<see cref="FindHlaMismatchSites"/>).</param>
    /// <param name="options">Purity, ploidy, library-size factor and filters; null for the defaults (imbalance only).</param>
    /// <returns>Copy numbers, p values and the LOH call.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">An option is out of range, only one of purity and ploidy is given, a depth is
    /// negative, or a position is repeated.</exception>
    public static HlaAlleleLossEstimate EstimateHlaAlleleLoss(
        HlaAlleleCoverage allele1,
        HlaAlleleCoverage allele2,
        IReadOnlyList<HlaMismatchSite> mismatchSites,
        HlaAlleleLossOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(allele1);
        ArgumentNullException.ThrowIfNull(allele2);
        ArgumentNullException.ThrowIfNull(mismatchSites);
        options ??= new HlaAlleleLossOptions();
        ValidateHlaLossOptions(options);

        SortedDictionary<int, HlaDepthPair> depth1 = UsableHlaDepths(allele1.Depths, options);
        SortedDictionary<int, HlaDepthPair> depth2 = UsableHlaDepths(allele2.Depths, options);
        Dictionary<int, HlaDepthPair> unique1 = HlaUniqueDepths(allele1.UniqueReadDepths, options);
        Dictionary<int, HlaDepthPair> unique2 = HlaUniqueDepths(allele2.UniqueReadDepths, options);

        if (mismatchSites.Count == 0 || string.Equals(allele1.Allele, allele2.Allele, StringComparison.OrdinalIgnoreCase))
        {
            return HlaLossNotAssessed(HlaLossAssessment.NoMismatchSites, HlaLossWarnings.None);
        }

        HlaLossWarnings warnings = mismatchSites.Count < HlaFewMismatchPositions
            ? HlaLossWarnings.FewMismatchSites
            : HlaLossWarnings.None;
        if (depth1.Count == 0 || depth2.Count == 0)
        {
            return HlaLossNotAssessed(HlaLossAssessment.NoCoveredPosition, warnings);
        }

        int covered1 = mismatchSites.Select(static s => s.Position1).Distinct().Count(depth1.ContainsKey);
        int covered2 = mismatchSites.Select(static s => s.Position2).Distinct().Count(depth2.ContainsKey);
        if (covered1 < HlaSuspectTypeCoverageRatio * covered2)
        {
            warnings |= HlaLossWarnings.CheckAllele1Type;
        }

        if (covered2 < HlaSuspectTypeCoverageRatio * covered1)
        {
            warnings |= HlaLossWarnings.CheckAllele2Type;
        }

        HlaMismatchSite[] sites = mismatchSites
            .Where(s => depth1.ContainsKey(s.Position1) && depth2.ContainsKey(s.Position2))
            .ToArray();
        if (sites.Length == 0)
        {
            return HlaLossNotAssessed(HlaLossAssessment.NoCoveredMismatchSite, warnings);
        }

        double factor = options.HasMatchedNormal ? options.LibrarySizeFactor : 1.0;
        double medianLogR1 = HlaMedianLogR(sites.Select(static s => s.Position1), depth1, factor);
        double medianLogR2 = HlaMedianLogR(sites.Select(static s => s.Position2), depth2, factor);

        var lowerCoverage = medianLogR1.CompareTo(medianLogR2) switch
        {
            < 0 => HlaLostAllele.Allele1,
            > 0 => HlaLostAllele.Allele2,
            _ => HlaLostAllele.None,
        };

        (HlaAlleleCopyNumberEstimates copies1, HlaAlleleCopyNumberEstimates copies2) =
            options.TumorPurity is double purity && options.TumorPloidy is double ploidy
                ? EstimateHlaCopyNumbers(sites, depth1, depth2, factor, purity, ploidy, options)
                : default;

        (double? allPaired, double? allUnpaired) = TestHlaAllelicImbalance(sites, depth1, depth2, factor);
        (double? paired, double? unpaired) = TestHlaAllelicImbalance(sites, unique1, unique2, factor, HlaUniqueDefault(options));

        HlaLohResult? loh =
            copies1.BinnedWithBaf is { } n1 && copies2.BinnedWithBaf is { } n2 && paired is double p
                ? DetectHlaLoh(new HlaAlleleCopyNumber(allele1.Allele, n1.CopyNumber, allele2.Allele, n2.CopyNumber, p))
                : null;

        return new HlaAlleleLossEstimate(
            HlaLossAssessment.Assessed,
            warnings,
            sites.Length,
            HlaSupportingSitePercent(sites, depth1, depth2),
            medianLogR1,
            medianLogR2,
            lowerCoverage,
            copies1,
            copies2,
            paired,
            unpaired,
            allPaired,
            allUnpaired,
            loh);
    }

    // Tumour and normal depth as used in the ratios.
    private readonly record struct HlaDepthPair(double Tumor, double Normal)
    {
        public double Log2Ratio(double factor) => Math.Log2(Tumor / Normal * factor);
    }

    private static void ValidateHlaLossOptions(HlaAlleleLossOptions options)
    {
        if (options.TumorPurity.HasValue != options.TumorPloidy.HasValue)
        {
            throw new ArgumentException("Tumour purity and ploidy must be given together.", nameof(options));
        }

        if (options.TumorPurity is double purity && !(purity > 0.0 && purity <= 1.0))
        {
            throw new ArgumentException("Tumour purity must be in (0, 1].", nameof(options));
        }

        if (options.TumorPloidy is double ploidy && !(ploidy > 0.0 && double.IsFinite(ploidy)))
        {
            throw new ArgumentException("Tumour ploidy must be a finite positive number.", nameof(options));
        }

        if (!(options.LibrarySizeFactor > 0.0 && double.IsFinite(options.LibrarySizeFactor)))
        {
            throw new ArgumentException("The library-size factor must be a finite positive number.", nameof(options));
        }

        if (options.MinimumNormalDepth < 0 || options.BinSize <= 0)
        {
            throw new ArgumentException("The minimum normal depth must be ≥ 0 and the bin size > 0.", nameof(options));
        }

        if (!Enum.IsDefined(options.BinSummary))
        {
            throw new ArgumentException("Unknown bin summary.", nameof(options));
        }
    }

    // LOHHLA without a matched normal gives every position the smallest depth that passes the filter.
    private static double HlaAssumedNormalDepth(HlaAlleleLossOptions options) => options.MinimumNormalDepth + 1.0;

    private static SortedDictionary<int, HlaDepthPair> UsableHlaDepths(
        IReadOnlyList<HlaPositionDepth> depths, HlaAlleleLossOptions options)
    {
        ArgumentNullException.ThrowIfNull(depths);
        var usable = new SortedDictionary<int, HlaDepthPair>();
        var seen = new HashSet<int>();
        foreach (HlaPositionDepth d in depths)
        {
            ValidateHlaDepth(d, seen);
            double normal = options.HasMatchedNormal ? d.NormalDepth : HlaAssumedNormalDepth(options);
            if (normal > options.MinimumNormalDepth)
            {
                usable.Add(d.Position, new HlaDepthPair(d.TumorDepth, normal));
            }
        }

        return usable;
    }

    // Unique read counts carry a pseudocount of one read.
    private static Dictionary<int, HlaDepthPair> HlaUniqueDepths(
        IReadOnlyList<HlaPositionDepth> depths, HlaAlleleLossOptions options)
    {
        ArgumentNullException.ThrowIfNull(depths);
        var unique = new Dictionary<int, HlaDepthPair>();
        var seen = new HashSet<int>();
        HlaDepthPair none = HlaUniqueDefault(options);
        foreach (HlaPositionDepth d in depths)
        {
            ValidateHlaDepth(d, seen);
            unique.Add(d.Position, new HlaDepthPair(
                d.TumorDepth + none.Tumor,
                options.HasMatchedNormal ? d.NormalDepth + none.Normal : none.Normal));
        }

        return unique;
    }

    private static HlaDepthPair HlaUniqueDefault(HlaAlleleLossOptions options) =>
        new(1.0, options.HasMatchedNormal ? 1.0 : HlaAssumedNormalDepth(options));

    private static void ValidateHlaDepth(HlaPositionDepth depth, HashSet<int> seen)
    {
        if (depth.TumorDepth < 0 || depth.NormalDepth < 0)
        {
            throw new ArgumentException($"HLA read depths must not be negative (position {depth.Position}).", nameof(depth));
        }

        if (!seen.Add(depth.Position))
        {
            throw new ArgumentException($"HLA position {depth.Position} is listed more than once.", nameof(depth));
        }
    }

    private static HlaAlleleLossEstimate HlaLossNotAssessed(HlaLossAssessment reason, HlaLossWarnings warnings) =>
        new(reason, warnings, 0, null, null, null, HlaLostAllele.None, default, default, null, null, null, null, null);

    private static double HlaMedianLogR(
        IEnumerable<int> positions, SortedDictionary<int, HlaDepthPair> depth, double factor) =>
        StatisticsHelper.Median(positions.Distinct().Select(p => depth[p].Log2Ratio(factor)).ToArray());

    // Share of sites whose allele-1 ratio is the higher one, or its complement if that is larger (in percent).
    private static double HlaSupportingSitePercent(
        HlaMismatchSite[] sites,
        SortedDictionary<int, HlaDepthPair> depth1,
        SortedDictionary<int, HlaDepthPair> depth2)
    {
        int higher1 = sites.Count(s => depth1[s.Position1].Log2Ratio(1.0) > depth2[s.Position2].Log2Ratio(1.0));
        double share = (double)higher1 / sites.Length;
        return Math.Max(share, 1.0 - share) * 100.0;
    }

    private static (double? Paired, double? Unpaired) TestHlaAllelicImbalance(
        HlaMismatchSite[] sites,
        IReadOnlyDictionary<int, HlaDepthPair> depth1,
        IReadOnlyDictionary<int, HlaDepthPair> depth2,
        double factor,
        HlaDepthPair absent = default)
    {
        double LogRatio(IReadOnlyDictionary<int, HlaDepthPair> depth, int position)
        {
            HlaDepthPair d = depth.TryGetValue(position, out HlaDepthPair found) ? found : absent;
            return Math.Log2((d.Tumor / d.Normal + HlaImbalanceRatioOffset) * factor);
        }

        double[] logR1 = sites.Select(s => LogRatio(depth1, s.Position1)).ToArray();
        double[] logR2 = sites.Select(s => LogRatio(depth2, s.Position2)).ToArray();
        int[] kept = CollapseRepeatedHlaPositions(sites, [logR1], [logR2], StatisticsHelper.Median);
        double[] x = kept.Select(i => logR1[i]).ToArray();
        double[] y = kept.Select(i => logR2[i]).ToArray();

        double paired = StatisticsHelper.OneSampleTTestPValue(kept.Select(i => logR1[i] - logR2[i]).ToArray(), 0.0);
        double unpaired = StatisticsHelper.WelchTTestPValue(x, y);
        return (double.IsNaN(paired) ? null : paired, double.IsNaN(unpaired) ? null : unpaired);
    }

    /// <summary>
    /// A position can take part in several mismatch columns (gaps). Its partners' values are replaced by their summary,
    /// first for repeated allele-1 positions, then for repeated allele-2 positions; the indices of the sites that remain
    /// after dropping repetitions of either position are returned.
    /// </summary>
    private static int[] CollapseRepeatedHlaPositions(
        HlaMismatchSite[] sites,
        double[][] allele1Columns,
        double[][] allele2Columns,
        Func<IReadOnlyList<double>, double> summarize)
    {
        void Summarize(Func<HlaMismatchSite, int> position, double[][] partnerColumns)
        {
            foreach (int[] group in Enumerable.Range(0, sites.Length)
                         .GroupBy(i => position(sites[i])).Select(static g => g.ToArray()).Where(static g => g.Length > 1))
            {
                foreach (double[] column in partnerColumns)
                {
                    double value = summarize(group.Select(i => column[i]).ToArray());
                    foreach (int i in group)
                    {
                        column[i] = value;
                    }
                }
            }
        }

        Summarize(static s => s.Position1, allele2Columns);
        Summarize(static s => s.Position2, allele1Columns);
        return Enumerable.Range(0, sites.Length)
            .DistinctBy(i => sites[i].Position1)
            .DistinctBy(i => sites[i].Position2)
            .ToArray();
    }

    // Combined and per-allele logR of one coverage bin (NaN when an allele has no used position in the bin).
    private readonly record struct HlaBinLogR(double Combined, double Allele1, double Allele2);

    private static (HlaAlleleCopyNumberEstimates Allele1, HlaAlleleCopyNumberEstimates Allele2) EstimateHlaCopyNumbers(
        HlaMismatchSite[] sites,
        SortedDictionary<int, HlaDepthPair> depth1,
        SortedDictionary<int, HlaDepthPair> depth2,
        double factor,
        double purity,
        double ploidy,
        HlaAlleleLossOptions options)
    {
        double[] Column(Func<HlaMismatchSite, double> value) => sites.Select(value).ToArray();

        double[] logR1 = Column(s => depth1[s.Position1].Log2Ratio(factor));
        double[] tumor1 = Column(s => depth1[s.Position1].Tumor);
        double[] normal1 = Column(s => depth1[s.Position1].Normal);
        double[] logR2 = Column(s => depth2[s.Position2].Log2Ratio(factor));
        double[] tumor2 = Column(s => depth2[s.Position2].Tumor);
        double[] normal2 = Column(s => depth2[s.Position2].Normal);
        int[] kept = CollapseRepeatedHlaPositions(
            sites, [logR1, tumor1, normal1], [logR2, tumor2, normal2], StatisticsHelper.RMean);

        // Bins of BinSize from the first used position; the last one is extended to the last used position.
        int first = Math.Min(depth1.Keys.First(), depth2.Keys.First());
        int last = Math.Max(depth1.Keys.Last(), depth2.Keys.Last());
        long binCount = Math.Max(1L, ((long)last - first) / options.BinSize);
        var binLogR = new Dictionary<long, HlaBinLogR>();
        var perSite = new List<HlaCopyNumberPair>();
        var perSiteSeparate = new List<HlaCopyNumberPair>();
        var binned = new List<(long Bin, HlaCopyNumberPair Copies)>();
        var binnedSeparate = new List<(long Bin, HlaCopyNumberPair Copies)>();
        foreach (int i in kept)
        {
            long bin = Math.Min(((long)sites[i].Position1 - first) / options.BinSize, binCount - 1);
            if (!binLogR.TryGetValue(bin, out HlaBinLogR b))
            {
                long from = first + bin * options.BinSize;
                long to = bin == binCount - 1 ? last : from + options.BinSize;
                b = ComputeHlaBinLogR(depth1, depth2, from, to, factor);
                binLogR.Add(bin, b);
            }

            double combined = Math.Log2((tumor1[i] + tumor2[i]) / (normal1[i] + normal2[i]) * factor);
            double baf = tumor1[i] / (tumor1[i] + tumor2[i]);
            perSite.Add(HlaCopiesFromBaf(combined, baf, purity, ploidy));
            binned.Add((bin, HlaCopiesFromBaf(b.Combined, baf, purity, ploidy)));
            perSiteSeparate.Add(HlaCopiesFromOwnLogR(logR1[i], logR2[i], purity, ploidy));
            binnedSeparate.Add((bin, HlaCopiesFromOwnLogR(b.Allele1, b.Allele2, purity, ploidy)));
        }

        List<HlaCopyNumberPair> perBin = SummarizeHlaBins(binned, options.BinSummary);
        List<HlaCopyNumberPair> perBinSeparate = SummarizeHlaBins(binnedSeparate, options.BinSummary);

        HlaAlleleCopyNumberEstimates Estimates(Func<HlaCopyNumberPair, double> allele) => new(
            SummarizeHlaCopyNumbers(perBin.Select(allele)),
            SummarizeHlaCopyNumbers(perBinSeparate.Select(allele)),
            SummarizeHlaCopyNumbers(perSite.Select(allele)),
            SummarizeHlaCopyNumbers(perSiteSeparate.Select(allele)));

        return (Estimates(static c => c.Allele1), Estimates(static c => c.Allele2));
    }

    private static HlaBinLogR ComputeHlaBinLogR(
        SortedDictionary<int, HlaDepthPair> depth1,
        SortedDictionary<int, HlaDepthPair> depth2,
        long from,
        long to,
        double factor)
    {
        HlaDepthPair[] InBin(SortedDictionary<int, HlaDepthPair> depth) =>
            depth.Where(d => d.Key >= from && d.Key <= to).Select(static d => d.Value).ToArray();

        double Median(HlaDepthPair[] bin, Func<HlaDepthPair, double> value) =>
            bin.Length == 0 ? double.NaN : StatisticsHelper.Median(bin.Select(value).ToArray());

        HlaDepthPair[] bin1 = InBin(depth1);
        HlaDepthPair[] bin2 = InBin(depth2);
        double tumor = Median(bin1, static d => d.Tumor) + Median(bin2, static d => d.Tumor);
        double normal = Median(bin1, static d => d.Normal) + Median(bin2, static d => d.Normal);
        return new HlaBinLogR(
            Math.Log2(tumor / normal * factor),
            Median(bin1, d => d.Log2Ratio(factor)),
            Median(bin2, d => d.Log2Ratio(factor)));
    }

    private readonly record struct HlaCopyNumberPair(double Allele1, double Allele2);

    // The copy-number formulas of the Van Loo et al. (2010, PNAS 107:16910) logR / BAF model, which LOHHLA applies to its binned
    // depth. Written here from the model equations, not from the code of any ASCAT implementation: the allele-specific ASCAT
    // implementation is the separately licensed Seqeron.Genomics.AlleleSpecificCopyNumber assembly, which this MIT assembly
    // must not reference (B09 merge note: these helpers duplicate that assembly's private ones until the duplication sweep).
    /// <summary>R <c>.Machine$double.eps</c> = 2⁻⁵² (R's t.test "essentially constant data" guard).</summary>
    private const double RMachineEpsilon = 2.220446049250313e-16;

    /// <summary>
    /// Raw (real-valued) allele-specific copy numbers (nA, nB) of one segment from its logR <paramref name="r"/> and BAF <paramref name="b"/>
    /// at purity ρ, average tumour ploidy ψ and scale γ. With the mixture M = 2^(r/γ)·(2(1 − ρ) + ρψ) = 2(1 − ρ) + ρ(nA + nB) of the model
    /// logR = γ·log2(M / (2(1 − ρ) + ρψ)) and BAF = (1 − ρ + ρ·nB)/M, solving for the two alleles gives
    /// nB = (ρ − 1 + b·M)/ρ and nA = (ρ − 1 − (b − 1)·M)/ρ.
    /// </summary>
    private static (double NA, double NB) AscatRawCopyNumbers(double r, double b, double rho, double psi, double gamma)
    {
        double scaledTotal = Math.Pow(2.0, r / gamma) * MixtureCopiesPerCell(rho, psi);
        double nA = (rho - 1.0 - (b - 1.0) * scaledTotal) / rho;
        double nB = (rho - 1.0 + b * scaledTotal) / rho;
        return (nA, nB);
    }

    /// <summary>
    /// Raw copy number of a haploid segment (the normal cells contribute one copy): M = 2^(r/γ)·(2(1 − ρ) + ρψ) = (1 − ρ) + ρ·n, so
    /// n = (ρ − 1 + M)/ρ.
    /// </summary>
    private static double AscatRawHaploidCopyNumber(double r, double rho, double psi, double gamma) =>
        (rho - 1.0 + Math.Pow(2.0, r / gamma) * MixtureCopiesPerCell(rho, psi)) / rho;

    // The BAF is allele 1's share of the reads, so allele 1 is ASCAT's "B" allele. γ = 1 for sequencing data.
    private static HlaCopyNumberPair HlaCopiesFromBaf(double logR, double baf, double purity, double ploidy)
    {
        (double nA, double nB) = AscatRawCopyNumbers(logR, baf, purity, ploidy, gamma: 1.0);
        return new HlaCopyNumberPair(nB, nA);
    }

    // n = ((1 − ρ + ρψ/2)·2^logR − (1 − ρ))/ρ: the haploid ASCAT form with half the mixture, i.e. logR − 1.
    private static HlaCopyNumberPair HlaCopiesFromOwnLogR(double logR1, double logR2, double purity, double ploidy) =>
        new(AscatRawHaploidCopyNumber(logR1 - 1.0, purity, ploidy, gamma: 1.0),
            AscatRawHaploidCopyNumber(logR2 - 1.0, purity, ploidy, gamma: 1.0));

    private static List<HlaCopyNumberPair> SummarizeHlaBins(
        List<(long Bin, HlaCopyNumberPair Copies)> sites, HlaBinSummary summary)
    {
        static double MedianOfNumbers(IEnumerable<double> values)
        {
            double[] numbers = values.Where(static v => !double.IsNaN(v)).ToArray();
            return numbers.Length == 0 ? double.NaN : StatisticsHelper.Median(numbers);
        }

        return sites.GroupBy(static s => s.Bin, static s => s.Copies)
            .Select(g => summary == HlaBinSummary.FirstSite
                ? g.First()
                : new HlaCopyNumberPair(
                    MedianOfNumbers(g.Select(static c => c.Allele1)),
                    MedianOfNumbers(g.Select(static c => c.Allele2))))
            .ToList();
    }

    // Median with the 95 % interval of R's one-sample t.test; undefined (NaN) values are dropped.
    private static HlaCopyNumberEstimate? SummarizeHlaCopyNumbers(IEnumerable<double> copyNumbers)
    {
        double[] values = copyNumbers.Where(static v => !double.IsNaN(v)).ToArray();
        if (values.Length == 0)
        {
            return null;
        }

        double median = StatisticsHelper.Median(values);
        double mean = StatisticsHelper.RMean(values);
        double standardError = Math.Sqrt(StatisticsHelper.RSampleVariance(values) / values.Length);
        // R's t.test refuses fewer than two values and "essentially constant" data.
        if (!(standardError > 0.0) || standardError < 10.0 * RMachineEpsilon * Math.Abs(mean))
        {
            return new HlaCopyNumberEstimate(median, null, null);
        }

        double halfWidth = StatisticsHelper.StudentTQuantile(HlaConfidenceUpperProbability, values.Length - 1) * standardError;
        return new HlaCopyNumberEstimate(median, mean - halfWidth, mean + halfWidth);
    }

    #endregion


    #region Clinical Actionability (OncoKB Therapeutic Levels of Evidence)

    /// <summary>
    /// OncoKB therapeutic level of evidence assigned to a biomarker–drug association, indicating how
    /// strongly an alteration is predictive of sensitivity (Levels 1, 2, 3A, 3B, 4) or resistance
    /// (Levels R1, R2) to a therapy. Source: Chakravarty D et al. (2017), JCO Precis Oncol 2017:1–16;
    /// definitions verbatim from the OncoKB Therapeutic Levels of Evidence (V2) document.
    /// </summary>
    public enum OncoKbLevel
    {
        /// <summary>No leveled therapeutic association (variant is not actionable on this axis).</summary>
        None,

        /// <summary>
        /// Level R2 — Investigational Resistance: "Compelling clinical evidence supports the biomarker as
        /// being predictive of resistance to a drug." Lowest in the combined order. Source: OncoKB Levels V2.
        /// </summary>
        R2,

        /// <summary>
        /// Level 4 — Hypothetical: "Compelling biological evidence supports the biomarker as being
        /// predictive of response to a drug." Source: OncoKB Levels V2.
        /// </summary>
        Level4,

        /// <summary>
        /// Level 3B — Investigational: "Standard care or investigational biomarker predictive of response
        /// to an FDA-approved or investigational drug in another indication." Source: OncoKB Levels V2.
        /// </summary>
        Level3B,

        /// <summary>
        /// Level 3A — Investigational: "Compelling clinical evidence supports the biomarker as being
        /// predictive of response to a drug in this indication." Source: OncoKB Levels V2.
        /// </summary>
        Level3A,

        /// <summary>
        /// Level 2 — Standard Care: "Standard care biomarker recommended by the NCCN or other professional
        /// guidelines predictive of response to an FDA-approved drug in this indication." Source: OncoKB Levels V2.
        /// </summary>
        Level2,

        /// <summary>
        /// Level 1 — Standard Care: "FDA-recognized biomarker predictive of response to an FDA-approved drug
        /// in this indication." Source: OncoKB Levels V2.
        /// </summary>
        Level1,

        /// <summary>
        /// Level R1 — Standard Care Resistance: "Standard care biomarker predictive of resistance to an
        /// FDA-approved drug in this indication." Highest in the combined order. Source: OncoKB Levels V2.
        /// </summary>
        R1
    }

    /// <summary>Levels that denote sensitivity (response) to a therapy. Source: OncoKB Levels V2 (1/2/3A/3B/4).</summary>
    private static readonly HashSet<OncoKbLevel> SensitivityLevels = new()
    {
        OncoKbLevel.Level1, OncoKbLevel.Level2, OncoKbLevel.Level3A, OncoKbLevel.Level3B, OncoKbLevel.Level4
    };

    /// <summary>Levels that denote resistance to a therapy. Source: OncoKB Levels V2 (R1/R2).</summary>
    private static readonly HashSet<OncoKbLevel> ResistanceLevels = new()
    {
        OncoKbLevel.R1, OncoKbLevel.R2
    };

    /// <summary>
    /// Levels categorized as "standard care" by OncoKB (as opposed to investigational/hypothetical):
    /// Levels 1, 2 (sensitivity) and R1 (resistance). Source: OncoKB Curation SOP v3 — "The highest levels
    /// of evidence, Levels 1 and 2, refer to the standard implications... Level R1 refers to the standard
    /// implications for resistance"; Levels 3A/3B/4/R2 are investigational/hypothetical.
    /// </summary>
    private static readonly HashSet<OncoKbLevel> StandardCareLevels = new()
    {
        OncoKbLevel.Level1, OncoKbLevel.Level2, OncoKbLevel.R1
    };

    /// <summary>
    /// One caller-supplied biomarker–drug therapeutic association from a precision-oncology knowledgebase
    /// (e.g. an OncoKB export). The library does not embed the OncoKB curated content (3,000+ alterations
    /// across 418 genes, Chakravarty 2017); the caller performs the lookup and supplies the relevant rows.
    /// </summary>
    /// <param name="Drug">Therapy name the association refers to.</param>
    /// <param name="Level">OncoKB therapeutic level of evidence for this drug–variant association.</param>
    public readonly record struct TherapyAssociation(string Drug, OncoKbLevel Level);

    /// <summary>
    /// Caller-supplied evidence for one variant's clinical actionability: the gene/protein change (for
    /// reporting) and the set of leveled drug associations curated for it. Mirrors the framework boundary of
    /// <see cref="CancerVariantAnnotationInput"/> — actionability comes from a caller-supplied knowledgebase.
    /// </summary>
    /// <param name="Gene">Gene symbol the variant falls in.</param>
    /// <param name="ProteinChange">HGVS protein change (e.g. p.V600E); informational.</param>
    /// <param name="Associations">Leveled drug associations from the knowledgebase (may be empty, never null).</param>
    public readonly record struct VariantActionabilityInput
    {
        /// <summary>Gene symbol the variant falls in.</summary>
        public string Gene { get; }

        /// <summary>HGVS protein change (e.g. p.V600E); informational.</summary>
        public string ProteinChange { get; }

        /// <summary>Leveled drug associations from the caller-supplied knowledgebase.</summary>
        public IReadOnlyList<TherapyAssociation> Associations { get; }

        /// <summary>Creates an actionability input. <paramref name="associations"/> must not be null.</summary>
        /// <exception cref="ArgumentNullException"><paramref name="associations"/> is null.</exception>
        public VariantActionabilityInput(
            string gene, string proteinChange, IReadOnlyList<TherapyAssociation> associations)
        {
            ArgumentNullException.ThrowIfNull(associations);
            Gene = gene;
            ProteinChange = proteinChange;
            Associations = associations;
        }
    }

    /// <summary>
    /// Per-variant clinical actionability assessment under the OncoKB therapeutic levels system.
    /// </summary>
    /// <param name="Variant">The variant evidence that was assessed.</param>
    /// <param name="HighestSensitiveLevel">Highest sensitivity level (1 &gt; 2 &gt; 3A &gt; 3B &gt; 4), or None.</param>
    /// <param name="HighestResistanceLevel">Highest resistance level (R1 &gt; R2), or None.</param>
    /// <param name="HighestCombinedLevel">Highest level over both axes (R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2), or None.</param>
    public readonly record struct ActionabilityAssessment(
        VariantActionabilityInput Variant,
        OncoKbLevel HighestSensitiveLevel,
        OncoKbLevel HighestResistanceLevel,
        OncoKbLevel HighestCombinedLevel)
    {
        /// <summary>True when the variant has at least one leveled therapeutic association.</summary>
        public bool IsActionable => HighestCombinedLevel != OncoKbLevel.None;
    }

    /// <summary>
    /// Compares two OncoKB levels by the combined actionability order R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2.
    /// Returns a positive number when <paramref name="a"/> is more actionable than <paramref name="b"/>,
    /// negative when less, zero when equal. <see cref="OncoKbLevel.None"/> and values that are not a defined level
    /// rank below every leveled value. Source: oncokb-annotator README HIGHEST_LEVEL order; oncokb/oncokb
    /// <c>LevelUtils.compareLevel</c> (a level outside the list ranks last).
    /// </summary>
    /// <param name="a">First level.</param>
    /// <param name="b">Second level.</param>
    /// <returns>Sign indicates which level is higher in the combined order.</returns>
    public static int CompareLevels(OncoKbLevel a, OncoKbLevel b)
        => LevelRank(a).CompareTo(LevelRank(b));

    // The enum is declared in ascending actionability (None lowest, R1 highest), so the integer value of a
    // defined level is its rank in the combined order.
    private static int LevelRank(OncoKbLevel level) => Enum.IsDefined(level) ? (int)level : (int)OncoKbLevel.None;

    /// <summary>
    /// Returns the highest OncoKB level over a set of levels using the combined order R1 &gt; 1 &gt; 2 &gt;
    /// 3A &gt; 3B &gt; 4 &gt; R2, restricted to the levels in <paramref name="allowed"/> (used to compute the
    /// sensitivity-only and resistance-only maxima). Returns <see cref="OncoKbLevel.None"/> when no allowed
    /// level is present. Source: oncokb-annotator README HIGHEST_*_LEVEL orders.
    /// </summary>
    private static OncoKbLevel HighestLevel(
        IReadOnlyList<TherapyAssociation> associations, HashSet<OncoKbLevel>? allowed)
    {
        OncoKbLevel best = OncoKbLevel.None;
        foreach (var association in associations)
        {
            if (allowed is not null && !allowed.Contains(association.Level))
            {
                continue;
            }

            if (CompareLevels(association.Level, best) > 0)
            {
                best = association.Level;
            }
        }

        return best;
    }

    /// <summary>
    /// Classifies a single variant's clinical actionability to the highest OncoKB therapeutic level over all
    /// its caller-supplied drug associations, under the combined order R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4
    /// &gt; R2. Returns <see cref="OncoKbLevel.None"/> when the variant has no leveled association (not
    /// actionable). Source: Chakravarty D et al. (2017); oncokb-annotator README HIGHEST_LEVEL.
    /// </summary>
    /// <param name="variant">Caller-supplied variant actionability evidence.</param>
    /// <returns>The highest combined OncoKB level, or <see cref="OncoKbLevel.None"/>.</returns>
    public static OncoKbLevel ClassifyActionabilityLevel(VariantActionabilityInput variant)
    {
        ArgumentNullException.ThrowIfNull(variant.Associations);
        return HighestLevel(variant.Associations, allowed: null);
    }

    /// <summary>
    /// Assesses the clinical actionability of each variant under the OncoKB therapeutic levels system,
    /// computing the highest sensitivity level (1 &gt; 2 &gt; 3A &gt; 3B &gt; 4), highest resistance level
    /// (R1 &gt; R2), and highest combined level (R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2) from the
    /// caller-supplied drug associations. Output preserves input order, one entry per variant. Source:
    /// Chakravarty D et al. (2017); oncokb-annotator README HIGHEST_LEVEL / HIGHEST_SENSITIVE_LEVEL /
    /// HIGHEST_RESISTANCE_LEVEL. The associations must already carry the level in the patient's tumour type; use
    /// <see cref="AssessTumorTypeActionability"/> to derive it from curated evidence rows.
    /// </summary>
    /// <param name="variants">Caller-supplied variant actionability evidence records.</param>
    /// <returns>One <see cref="ActionabilityAssessment"/> per input variant, in input order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    public static IReadOnlyList<ActionabilityAssessment> AssessActionability(
        IEnumerable<VariantActionabilityInput> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        var assessments = new List<ActionabilityAssessment>();
        foreach (var variant in variants)
        {
            ArgumentNullException.ThrowIfNull(variant.Associations);

            OncoKbLevel sensitive = HighestLevel(variant.Associations, SensitivityLevels);
            OncoKbLevel resistance = HighestLevel(variant.Associations, ResistanceLevels);
            OncoKbLevel combined = HighestLevel(variant.Associations, allowed: null);

            assessments.Add(new ActionabilityAssessment(variant, sensitive, resistance, combined));
        }

        return assessments;
    }

    /// <summary>
    /// Returns the caller-supplied therapy associations for a variant ordered by descending OncoKB level
    /// (most actionable first) under the combined order R1 &gt; 1 &gt; 2 &gt; 3A &gt; 3B &gt; 4 &gt; R2; rows of
    /// the same level keep the order of the caller, unleveled rows come last. Returns an empty list (never null) when there are no
    /// associations. Source: oncokb-annotator README HIGHEST_LEVEL order.
    /// </summary>
    /// <param name="variant">Caller-supplied variant actionability evidence.</param>
    /// <returns>The associations ordered most-actionable first.</returns>
    public static IReadOnlyList<TherapyAssociation> GetTherapyRecommendations(VariantActionabilityInput variant)
    {
        ArgumentNullException.ThrowIfNull(variant.Associations);

        // LINQ ordering is stable, List<T>.Sort is not.
        return variant.Associations.OrderByDescending(a => LevelRank(a.Level)).ToList();
    }

    /// <summary>
    /// True when the level is one of OncoKB's "standard care" levels (1, 2, R1) as opposed to the
    /// investigational/hypothetical levels (3A, 3B, 4, R2). Source: OncoKB Curation SOP v3.
    /// </summary>
    /// <param name="level">An OncoKB therapeutic level.</param>
    /// <returns>True for standard-care levels (1, 2, R1).</returns>
    public static bool IsStandardCare(OncoKbLevel level) => StandardCareLevels.Contains(level);

    #endregion


    #region Complex Somatic Rearrangement (Chromothripsis) Classification

    /// <summary>
    /// Minimum number of oscillating copy-number changes (per-segment CN state transitions) required by
    /// the first-pass chromothripsis screen. Source: the review of Zhang et al. (2013), Genes Dev. 27:2513–2530
    /// (PMC3861665), which describes operational definitions "that would require, say, 10, 20, or 50 oscillating copy
    /// number changes"; 10 is the lowest of these examples, not a calibrated cutoff.
    /// </summary>
    public const int MinOscillatingCopyNumberChanges = 10;

    /// <summary>
    /// Maximum number of distinct copy-number states permitted for a chromothripsis call. Korbel &amp;
    /// Campbell (2013) define the hallmark profile as oscillation between (canonically) two — and at most
    /// two-or-three — copy-number states, in contrast with progressive amplification (many ascending
    /// states). Source: Korbel &amp; Campbell (2013), Cell 152:1226–1236 (criterion B). Default = 3.
    /// </summary>
    public const int MaxChromothripsisCopyNumberStates = 3;

    /// <summary>
    /// Minimum number of clustered intrachromosomal structural variants for an event to be eligible for a
    /// chromothripsis call. Source: Cortés-Ciriano et al. (2020), Nat. Genet. 52:331–341 — focal events
    /// "comprising fewer than six SVs" are excluded. Default = 6.
    /// </summary>
    public const int MinChromothripsisSvBurden = 6;

    /// <summary>
    /// Number of adjacent oscillating copy-number segments at or above which a chromothripsis call is
    /// high-confidence. Source: Cortés-Ciriano et al. (2020) — high-confidence calls "display oscillations
    /// between two states in at least seven adjacent segments". Default = 7.
    /// </summary>
    public const int HighConfidenceOscillatingSegments = 7;

    /// <summary>
    /// Minimum number of adjacent oscillating copy-number segments for a low-confidence chromothripsis
    /// signal. Source: Cortés-Ciriano et al. (2020) — low-confidence calls "involve between four and six
    /// segments". Default = 4 (the band [4, 6] is low-confidence; ≥ 7 is high-confidence).
    /// </summary>
    public const int LowConfidenceOscillatingSegments = 4;

    /// <summary>Significance level of <see cref="TestBreakpointClustering"/>.</summary>
    private const double BreakpointClusteringSignificance = 0.05;

    /// <summary>
    /// Coefficient of variation of inter-breakpoint distances expected under the random-breakpoint null.
    /// Source: Korbel &amp; Campbell (2013) — "the null hypothesis of random breakpoints predicts that the
    /// distance between breakpoints should be distributed exponentially"; the exponential distribution has
    /// CV = 1, so over-dispersion toward many short gaps with few long gaps (clustering) gives CV &gt; 1.
    /// </summary>
    private const double ExponentialNullCoefficientOfVariation = 1.0;

    /// <summary>
    /// Classification of a chromosome's somatic structural-rearrangement profile.
    /// </summary>
    public enum ComplexRearrangementType
    {
        /// <summary>Does not meet the chromothripsis hallmark criteria.</summary>
        NotComplex,

        /// <summary>
        /// Passes the first-pass chromothripsis screen: ≥ 10 copy-number changes over ≤ 3 (canonically 2)
        /// states, of which ≥ 4 contiguous segments alternate between two states, and ≥ 6 clustered SVs.
        /// </summary>
        Chromothripsis
    }

    /// <summary>
    /// Confidence tier for a chromothripsis signal, from the number of adjacent oscillating segments.
    /// </summary>
    public enum ChromothripsisConfidence
    {
        /// <summary>Fewer than four adjacent oscillating segments — no chromothripsis signal.</summary>
        None,

        /// <summary>Four to six adjacent oscillating segments — low-confidence (Cortés-Ciriano 2020).</summary>
        Low,

        /// <summary>Seven or more adjacent oscillating segments — high-confidence (Cortés-Ciriano 2020).</summary>
        High
    }

    /// <summary>
    /// Input for <see cref="ClassifyComplexRearrangement"/>: the per-segment copy-number states along one
    /// chromosomal region and the number of clustered intrachromosomal structural variants supporting it.
    /// </summary>
    /// <param name="SegmentCopyNumbers">Per-segment integer copy numbers in genomic order along the region.</param>
    /// <param name="StructuralVariantCount">Number of clustered intrachromosomal SVs in the region.</param>
    public readonly record struct ComplexRearrangementInput(
        IReadOnlyList<int> SegmentCopyNumbers,
        int StructuralVariantCount);

    /// <summary>
    /// Result of complex-rearrangement classification.
    /// </summary>
    /// <param name="Type">The classification (chromothripsis or not).</param>
    /// <param name="Confidence">The confidence tier derived from adjacent oscillating-segment count.</param>
    /// <param name="OscillationCount">Number of per-segment copy-number state transitions.</param>
    /// <param name="OscillatingSegmentCount">Longest run of contiguous segments that alternate between two copy-number states.</param>
    /// <param name="DistinctStateCount">Number of distinct copy-number states in the profile.</param>
    /// <param name="StructuralVariantCount">Clustered intrachromosomal SV burden of the region.</param>
    public readonly record struct ComplexRearrangementResult(
        ComplexRearrangementType Type,
        ChromothripsisConfidence Confidence,
        int OscillationCount,
        int OscillatingSegmentCount,
        int DistinctStateCount,
        int StructuralVariantCount);

    /// <summary>
    /// Summary of a breakpoint-clustering test against the random-breakpoint exponential null.
    /// </summary>
    /// <param name="BreakpointCount">Number of breakpoints provided.</param>
    /// <param name="MeanGap">Mean inter-breakpoint distance.</param>
    /// <param name="CoefficientOfVariation">Standard deviation / mean of inter-breakpoint distances.</param>
    /// <param name="IsClustered">True when the distances differ from the exponential null (p &lt; 0.05) and CV &gt; 1.</param>
    /// <param name="PValue">Kolmogorov–Smirnov p-value of the distances against the exponential null; NaN when not assessable.</param>
    public readonly record struct BreakpointClusteringResult(
        int BreakpointCount,
        double MeanGap,
        double CoefficientOfVariation,
        bool IsClustered,
        double PValue = double.NaN);

    /// <summary>
    /// Counts the number of oscillating copy-number changes along a region: the number of adjacent segments
    /// whose copy-number state differs from the immediately preceding segment. This is the "oscillating
    /// copy number changes" quantity used by the first-pass chromothripsis screen.
    /// Source: Zhang et al. (2013), Genes Dev. 27:2513–2530; Korbel &amp; Campbell (2013), Cell 152:1226–1236.
    /// For <c>n</c> segments the count is in [0, n−1]; fewer than two segments yields 0.
    /// </summary>
    /// <param name="segmentCopyNumbers">Per-segment integer copy numbers in genomic order.</param>
    /// <returns>The number of adjacent copy-number state transitions.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="segmentCopyNumbers"/> is null.</exception>
    public static int CountCopyNumberStateOscillations(IReadOnlyList<int> segmentCopyNumbers)
    {
        ArgumentNullException.ThrowIfNull(segmentCopyNumbers);

        int transitions = 0;
        for (int i = 1; i < segmentCopyNumbers.Count; i++)
        {
            if (segmentCopyNumbers[i] != segmentCopyNumbers[i - 1])
            {
                transitions++;
            }
        }

        return transitions;
    }

    /// <summary>
    /// Tests a set of genomic breakpoint positions for clustering against the random-breakpoint null.
    /// Under the null of uniformly random breakpoints the inter-breakpoint distances are exponentially
    /// distributed (Korbel &amp; Campbell 2013, criterion A). The distances are tested with the Kolmogorov–Smirnov
    /// goodness-of-fit test against the exponential distribution with the same mean. A rejected null (p &lt; 0.05) means
    /// clustering when the distances are over-dispersed (coefficient of variation sd/mean &gt; 1, many short and a few
    /// long distances); a rejected null with CV ≤ 1 means regular spacing.
    /// </summary>
    /// <param name="breakpointPositions">Genomic breakpoint coordinates (any order); sorted internally.</param>
    /// <returns>The clustering summary; with fewer than three breakpoints clustering cannot be assessed
    /// (fewer than two gaps), so <see cref="BreakpointClusteringResult.IsClustered"/> is false.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="breakpointPositions"/> is null.</exception>
    public static BreakpointClusteringResult TestBreakpointClustering(IReadOnlyList<long> breakpointPositions)
    {
        ArgumentNullException.ThrowIfNull(breakpointPositions);

        // Need at least two gaps (three breakpoints) to define a CV; otherwise clustering is undefined.
        if (breakpointPositions.Count < 3)
        {
            return new BreakpointClusteringResult(breakpointPositions.Count, 0.0, 0.0, false);
        }

        double[] gaps = Gaps(breakpointPositions.Select(p => (double)p).Order().ToArray());
        double mean = gaps.Average();
        if (mean <= 0.0)
        {
            // All breakpoints coincide: degenerate, treat as not assessable.
            return new BreakpointClusteringResult(breakpointPositions.Count, 0.0, 0.0, false);
        }

        double cv = Math.Sqrt(StatisticsHelper.PopulationVariance(gaps)) / mean;
        double pValue = ExponentialGapPValue(gaps);
        bool clustered = pValue < BreakpointClusteringSignificance && cv > ExponentialNullCoefficientOfVariation;

        return new BreakpointClusteringResult(breakpointPositions.Count, mean, cv, clustered, pValue);
    }

    /// <summary>
    /// First-pass chromothripsis screen for a region of which only the copy-number profile and the number of clustered SVs are
    /// known. The type is <see cref="ComplexRearrangementType.Chromothripsis"/> when the profile has at least
    /// <see cref="MinOscillatingCopyNumberChanges"/> copy-number changes (Zhang et al. 2013) over 2 to
    /// <see cref="MaxChromothripsisCopyNumberStates"/> states (Korbel &amp; Campbell 2013), at least
    /// <see cref="MinChromothripsisSvBurden"/> clustered SVs and a confidence other than
    /// <see cref="ChromothripsisConfidence.None"/> (Cortés-Ciriano et al. 2020). A repeated staircase (1, 2, 3, 1, 2, 3, …)
    /// changes often but does not oscillate, and is therefore not called.
    /// The confidence is the Cortés-Ciriano tier of the longest run of contiguous segments that alternate
    /// between two states (≥ <see cref="HighConfidenceOscillatingSegments"/> → High;
    /// ≥ <see cref="LowConfidenceOscillatingSegments"/> → Low; else None).
    /// </summary>
    /// <remarks>
    /// The published calls also need the statistical tests on the individual SVs, which this input cannot give; when SV calls are
    /// available use <see cref="DetectChromothripsis"/>, whose criteria replace this older, stricter copy-number screen.
    /// </remarks>
    /// <param name="input">Per-segment copy numbers and the clustered SV burden of the region.</param>
    /// <returns>The classification result.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="input"/>.SegmentCopyNumbers is null.</exception>
    public static ComplexRearrangementResult ClassifyComplexRearrangement(ComplexRearrangementInput input)
    {
        ArgumentNullException.ThrowIfNull(input.SegmentCopyNumbers);

        var states = input.SegmentCopyNumbers;
        int oscillations = CountCopyNumberStateOscillations(states);

        int oscillatingSegments = LongestOscillation(MergedCopyNumbers(states), 0).Length;

        int distinctStates = states.Count == 0 ? 0 : states.Distinct().Count();

        ChromothripsisConfidence confidence = OscillationConfidence(oscillatingSegments);

        // First-pass screen: 2-3 states, ≥10 copy-number changes, a two-state run, ≥6 clustered SVs.
        bool isChromothripsis =
            confidence != ChromothripsisConfidence.None &&
            distinctStates >= 2 &&
            distinctStates <= MaxChromothripsisCopyNumberStates &&
            oscillations >= MinOscillatingCopyNumberChanges &&
            input.StructuralVariantCount >= MinChromothripsisSvBurden;

        var type = isChromothripsis
            ? ComplexRearrangementType.Chromothripsis
            : ComplexRearrangementType.NotComplex;

        return new ComplexRearrangementResult(
            type,
            confidence,
            oscillations,
            oscillatingSegments,
            distinctStates,
            input.StructuralVariantCount);
    }

    #endregion

}
