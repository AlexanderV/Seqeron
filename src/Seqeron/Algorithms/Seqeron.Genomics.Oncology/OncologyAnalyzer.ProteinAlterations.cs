using System.Collections.Frozen;
using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Protein alteration names (OncoKB annotation rules, ONCO-ACTION-001)

    // Reference: github.com/oncokb/oncokb commit d9ef663 — ProteinChangeParser, AlterationUtils.annotateAlteration,
    // VariantConsequenceUtils, FusionUtils.normalizeSeparator. That code is AGPL-3.0; nothing of it is copied, the rules
    // are restated here. The published expectations (AnnotateAlterationTest, test_annotate_alterations.tsv,
    // AlterationUtilsTest) are the test oracle.

    /// <summary>Protein start of an alteration without a position (e.g. Amplification).</summary>
    public const int UnpositionedProteinStart = -1;

    /// <summary>Protein end of an alteration without a position.</summary>
    public const int UnpositionedProteinEnd = 100000;

    private const string Missense = "missense_variant";
    private const string InframeInsertion = "inframe_insertion";
    private const string InframeDeletion = "inframe_deletion";
    private const string Frameshift = "frameshift_variant";
    private const string StopGained = "stop_gained";
    private const string StopLost = "stop_lost";
    private const string StartLost = "start_lost";
    private const string Synonymous = "synonymous_variant";
    private const string SpliceRegion = "splice_region_variant";
    private const string FeatureTruncation = "feature_truncation";
    private const string AnyConsequence = "any";
    private const string NoConsequence = "NA";

    private const RegexOptions NameOptions = RegexOptions.IgnoreCase | RegexOptions.CultureInvariant;

    private static readonly FrozenSet<string> SequenceOntologyTerms = new[]
    {
        "transcript_ablation", "splice_donor_variant", "splice_acceptor_variant", StopGained, Frameshift, StopLost, StartLost,
        "transcript_amplification", InframeInsertion, InframeDeletion, Missense, SpliceRegion, "incomplete_terminal_codon_variant",
        "stop_retained_variant", Synonymous, "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant",
        "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant", "NMD_transcript_variant",
        "non_coding_transcript_variant", "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
        "TF_binding_site_variant", "regulatory_region_ablation", "regulatory_region_amplification", "regulatory_region_variant",
        "feature_elongation", FeatureTruncation, "intergenic_variant", "fusion", "non_truncating_variant", AnyConsequence,
        "coding_transcript_variant", "protein_altering_variant", "sequence_variant", "splice_donor_5th_base_variant",
        "splice_donor_region_variant", "splice_polypyrimidine_tract_variant", "start_retained_variant"
    }.ToFrozenSet(StringComparer.Ordinal);

    // variant-consequences.txt, column generally_truncating.
    private static readonly FrozenSet<string> TruncatingConsequences = new[]
    {
        "transcript_ablation", "splice_donor_variant", "splice_acceptor_variant", StopGained, Frameshift, StartLost, SpliceRegion,
        "incomplete_terminal_codon_variant", "TFBS_ablation", FeatureTruncation, "fusion", "splice_donor_5th_base_variant",
        "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"
    }.ToFrozenSet(StringComparer.Ordinal);

    // MAF / TCGA variant classifications and the Sequence Ontology terms OncoKB reads them as.
    private static readonly FrozenDictionary<string, string> MafConsequences = new Dictionary<string, string>
    {
        ["3'flank"] = "downstream_gene_variant",
        ["3'utr"] = "3_prime_UTR_variant",
        ["5'flank"] = "upstream_gene_variant",
        ["5'utr"] = "5_prime_UTR_variant",
        ["damaging"] = FeatureTruncation,
        ["essential_splice_site"] = FeatureTruncation,
        ["exon skipping"] = InframeDeletion,
        ["frame_shift"] = Frameshift,
        ["frame_shift_del"] = Frameshift,
        ["frame_shift_dnp"] = Frameshift,
        ["frame_shift_ins"] = Frameshift,
        ["frameshift"] = Frameshift,
        ["frameshift deletion"] = Frameshift,
        ["frameshift insertion"] = Frameshift,
        ["frameshift_coding"] = Frameshift,
        ["frameshift_deletion"] = Frameshift,
        ["frameshift_insertion"] = Frameshift,
        ["fusion"] = "fusion",
        ["igr"] = "intergenic_variant",
        ["in_frame_del"] = InframeDeletion,
        ["in_frame_ins"] = InframeInsertion,
        ["intron"] = "intron_variant",
        ["missense"] = Missense,
        ["missense_mutation"] = Missense,
        ["nonsense"] = StopGained,
        ["nonsense_mutation"] = StopGained,
        ["nonstop_mutation"] = StopLost,
        ["nonsynonymous_snv"] = AnyConsequence,
        ["silent"] = Synonymous,
        ["splice"] = SpliceRegion,
        ["splice_region"] = SpliceRegion,
        ["splice_site"] = SpliceRegion,
        ["splice_site_del"] = SpliceRegion,
        ["splice_site_snp"] = SpliceRegion,
        ["splicing"] = SpliceRegion,
        ["stopgain_snv"] = StopGained,
        ["translation_start_site"] = StartLost,
        ["upstream"] = "5_prime_UTR_variant"
    }.ToFrozenDictionary(StringComparer.OrdinalIgnoreCase);

    [GeneratedRegex(@"\A(?<ref>[A-Z]?)(?<start>[0-9]+)(?<range>_[A-Z]?(?<end>[0-9]+))?(?<type>delins|ins|del)(?<tail>[A-Z0-9*]*)\z", NameOptions)]
    private static partial Regex IndelName();

    [GeneratedRegex(@"\A(?<site>[A-Z]?(?<start>[0-9]+)(?:_[A-Z]?(?<end>[0-9]+))?_?)splice\z", NameOptions)]
    private static partial Regex SpliceName();

    [GeneratedRegex(@"\A(?<range>[A-Z]?(?<start>[0-9]+)_[A-Z]?(?<end>[0-9]+))(?<type>.+)\z", NameOptions)]
    private static partial Regex RangeName();

    [GeneratedRegex(@"\A(?<ref>[A-Z*]+)?(?<start>[0-9]+)(?<var>[A-Z])?fs(?:\*(?<stop>[0-9]+|\?)?)?\z", NameOptions)]
    private static partial Regex FrameshiftName();

    [GeneratedRegex(@"\A(?<ref>[A-Z]+)?(?<start>[0-9]+)(?<type>ins|del|dup|mut)\z", NameOptions)]
    private static partial Regex ResidueEventName();

    [GeneratedRegex(@"\A(?<ref>M)?1ext(?<length>-[0-9]+)?\z", NameOptions)]
    private static partial Regex StartExtensionName();

    [GeneratedRegex(@"\A(?<site>(?<ref>\*)?(?<start>[0-9]+)[A-Z]?)ext(?<tail>[A-Z]*\*(?:[0-9]+)?\??)\z", NameOptions)]
    private static partial Regex StopExtensionName();

    [GeneratedRegex(@"\A(?<ref>[A-Z*])?(?<start>[0-9]+)=\z", NameOptions)]
    private static partial Regex SilentName();

    [GeneratedRegex(@"\A(?<ref>[A-Z*]+)?(?<start>[0-9]+)(?<var>[A-Z*?]*)\z", NameOptions)]
    private static partial Regex SubstitutionName();

    [GeneratedRegex(@"\A(?<base>.*)(?<clause>[{(]\s*(?:exclude|excluding)(?<list>[^})]*)[})]).*\z", NameOptions)]
    private static partial Regex ExclusionClause();

    [GeneratedRegex(@"\A\s*(?<genes>.*?)\s+(?<keyword>fusions?)\s*\z", NameOptions | RegexOptions.Singleline)]
    private static partial Regex FusionKeyword();

    [GeneratedRegex(@"(?<site>[A-Z][0-9]+)(?<variants>[^0-9/]+/.+)", NameOptions)]
    private static partial Regex SlashList();

    [GeneratedRegex(@"grch3[78]:\s*", NameOptions)]
    private static partial Regex GenomePrefix();

    /// <summary>
    /// A protein alteration read by <see cref="ParseProteinAlteration"/>: a protein change (V600E, E746_A750del, L747Rfs*13,
    /// X1010_splice), a residue (V600), a range (762_823ins, 814_852mis, 2375_2555trunc, 449_514mut) or a named alteration
    /// (Amplification, Fusions, Truncating Mutations, vIII).
    /// </summary>
    public sealed record ProteinAlteration
    {
        /// <summary>Gene symbol.</summary>
        public required string Gene { get; init; }

        /// <summary>Alteration in normalized spelling (residues in upper case, event words in lower case).</summary>
        public required string Alteration { get; init; }

        /// <summary>Display name; the normalized alteration unless a different name was given.</summary>
        public required string Name { get; init; }

        /// <summary>Reference residues, null when the name does not state them for a single position.</summary>
        public string? ReferenceResidues { get; init; }

        /// <summary>Variant residues, null when not stated.</summary>
        public string? VariantResidues { get; init; }

        /// <summary>First residue, or <see cref="UnpositionedProteinStart"/>.</summary>
        public int ProteinStart { get; init; } = UnpositionedProteinStart;

        /// <summary>Last residue, or <see cref="UnpositionedProteinEnd"/>.</summary>
        public int ProteinEnd { get; init; } = UnpositionedProteinEnd;

        /// <summary>
        /// Sequence Ontology consequence. OncoKB adds "any" (every variant of a range), "non_truncating_variant", "fusion" and
        /// "NA" (no consequence, e.g. V600 or Amplification).
        /// </summary>
        public required string Consequence { get; init; }

        /// <summary>True when the consequence generally truncates the protein.</summary>
        public bool IsTruncating => TruncatingConsequences.Contains(Consequence);

        /// <summary>True for a residue without a variant, e.g. V600: it stands for every substitution there.</summary>
        public bool IsResidue =>
            ProteinStart == ProteinEnd && ReferenceResidues?.Length == 1 && VariantResidues is null
            && Consequence is NoConsequence or Missense;
    }

    /// <summary>What a protein-change name states by itself.</summary>
    private readonly record struct ProteinChange(
        string Normalized, string Consequence, int Start, int End, string? Reference = null, string? Variant = null);

    private readonly record struct FrameshiftChange(string Reference, int Position, string Variant, string StopDistance);

    /// <summary>
    /// Reads a protein alteration by OncoKB's rules: residues, positions, Sequence Ontology consequence and normalized
    /// spelling (case is ignored on input). A name that is not a protein change stays as given, with consequence "NA" and
    /// no position; "Gain" becomes Amplification, "Loss" becomes Deletion, "Truncating Mutations" is a feature_truncation.
    /// An exclusion clause such as "V600 {excluding V600E; V600K}" is kept, and the part before it is interpreted.
    /// Source: oncokb/oncokb <c>ProteinChangeParser</c>, <c>AlterationUtils.getAlteration</c>/<c>annotateAlteration</c>.
    /// </summary>
    /// <param name="gene">Gene symbol.</param>
    /// <param name="alteration">Alteration; a leading "p." is ignored. One-letter amino-acid codes.</param>
    /// <param name="name">Display name when it differs from the alteration.</param>
    /// <param name="consequence">Known consequence, a Sequence Ontology term or a MAF variant classification. It wins over the
    /// one read from the name, except "any", "protein_altering_variant", and missense for a residue without a variant.</param>
    /// <param name="proteinStart">Known start; used when the name states no position.</param>
    /// <param name="proteinEnd">Known end; null = <paramref name="proteinStart"/>.</param>
    /// <param name="isKnownGeneSymbol">Recognizes gene symbols, for <see cref="NormalizeFusionName"/>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="gene"/> or <paramref name="alteration"/> is null.</exception>
    public static ProteinAlteration ParseProteinAlteration(
        string gene,
        string alteration,
        string? name = null,
        string? consequence = null,
        int? proteinStart = null,
        int? proteinEnd = null,
        Func<string, bool>? isKnownGeneSymbol = null)
    {
        ArgumentNullException.ThrowIfNull(gene);
        ArgumentNullException.ThrowIfNull(alteration);

        string given = NormalizeFusionName(WithoutProteinPrefix(alteration), isKnownGeneSymbol);
        string givenName = name ?? given;
        int bracket = given.IndexOf('[', StringComparison.Ordinal);
        var (change, clause) = SplitExclusion(bracket < 0 ? given : given[..bracket]);
        change = change.Trim();
        var parsed = ReadProteinChange(change);
        string readConsequence = change.Equals("truncating mutation", StringComparison.OrdinalIgnoreCase) || IsTruncatingMutations(change)
            ? FeatureTruncation
            : parsed?.Consequence ?? NoConsequence;

        int start = parsed?.Start ?? proteinStart ?? UnpositionedProteinStart;
        int end = parsed?.End ?? proteinEnd ?? proteinStart ?? UnpositionedProteinEnd;
        var result = new ProteinAlteration
        {
            Gene = gene,
            Alteration = given,
            Name = givenName,
            ReferenceResidues = NullIfEmpty(parsed?.Reference),
            VariantResidues = NullIfEmpty(parsed?.Variant),
            ProteinStart = start,
            ProteinEnd = end,
            Consequence = string.IsNullOrEmpty(consequence) ? readConsequence : ResolveConsequence(consequence)
        };
        if (!AreConsequencesRelated(result.Consequence, readConsequence)
            && (result.Consequence is AnyConsequence or "protein_altering_variant" || (result.IsResidue && result.Consequence == Missense)))
        {
            result = result with { Consequence = readConsequence };
        }

        string normalized = WithClause(parsed?.Normalized ?? NameWithoutProteinChange(given, result.Consequence), clause);
        return result with
        {
            Alteration = normalized,
            Name = givenName == given ? normalized : givenName
        };
    }

    /// <summary>
    /// Rewrites a fusion name with the legacy hyphen to the HGVS separator that OncoKB curates: "BCR-ABL1 fusion" becomes
    /// "BCR::ABL1 fusion". Only names with the word "fusion(s)" change. A name with several hyphens is rewritten only when
    /// <paramref name="isKnownGeneSymbol"/> accepts both sides of exactly one hyphen (H1-4-BRAF Fusion), and a name that is
    /// itself a gene symbol (COX10-AS1 Fusion) is left alone. Source: oncokb/oncokb <c>FusionUtils.normalizeSeparator</c>.
    /// </summary>
    /// <param name="name">Alteration name.</param>
    /// <param name="isKnownGeneSymbol">Recognizes gene symbols; null = no symbol is known.</param>
    public static string NormalizeFusionName(string name, Func<string, bool>? isKnownGeneSymbol = null)
    {
        ArgumentNullException.ThrowIfNull(name);

        var match = FusionKeyword().Match(name);
        string genes = match.Groups["genes"].Value;
        if (!match.Success || genes.Contains("::", StringComparison.Ordinal) || isKnownGeneSymbol?.Invoke(genes) == true)
        {
            return name;
        }

        var hyphens = Enumerable.Range(0, genes.Length).Where(i => genes[i] == '-').ToList();
        if (hyphens.Count > 1)
        {
            hyphens = hyphens
                .Where(i => isKnownGeneSymbol?.Invoke(genes[..i]) == true && isKnownGeneSymbol(genes[(i + 1)..]))
                .ToList();
        }

        return hyphens.Count == 1
            ? $"{genes[..hyphens[0]]}::{genes[(hyphens[0] + 1)..]} {match.Groups["keyword"].Value}"
            : name;
    }

    /// <summary>
    /// The alterations named in an exclusion clause: "Fusions {excluding AKAP9::BRAF Fusion; FAM131B::BRAF Fusion}" gives two.
    /// "V600E/K" stands for V600E and V600K. Empty without a clause. Source: oncokb/oncokb
    /// <c>AlterationUtils.getExclusionAlterations</c>, <c>parseMutationString</c>.
    /// </summary>
    /// <param name="gene">Gene symbol.</param>
    /// <param name="alteration">Alteration that may carry a clause.</param>
    public static IReadOnlyList<ProteinAlteration> GetExcludedAlterations(string gene, string alteration)
    {
        ArgumentNullException.ThrowIfNull(alteration);

        var match = ExclusionClause().Match(alteration);
        if (!match.Success)
        {
            return Array.Empty<ProteinAlteration>();
        }

        var excluded = new List<ProteinAlteration>();
        foreach (string entry in match.Groups["list"].Value.Split(';'))
        {
            string text = GenomePrefix().Replace(entry, string.Empty, 1).Trim();
            int bracket = text.IndexOf('[', StringComparison.Ordinal);
            text = bracket < 0 ? text : text[..bracket].Trim();
            var list = SlashList().Match(text);
            excluded.AddRange(list.Success
                ? list.Groups["variants"].Value.Split('/').Select(v => ParseProteinAlteration(gene, list.Groups["site"].Value + v))
                : new[] { ParseProteinAlteration(gene, text) });
        }

        return excluded;
    }

    private static (string Base, string Clause) SplitExclusion(string alteration)
    {
        var match = ExclusionClause().Match(alteration);
        return match.Success ? (match.Groups["base"].Value, match.Groups["clause"].Value) : (alteration, string.Empty);
    }

    private static string WithClause(string name, string clause) =>
        clause.Length == 0 || name.Contains(clause, StringComparison.Ordinal) ? name : $"{name} {clause}";

    private static bool IsTruncatingMutations(string alteration) =>
        alteration.Equals("Truncating Mutations", StringComparison.OrdinalIgnoreCase);

    private static string? NullIfEmpty(string? value) => string.IsNullOrEmpty(value) ? null : value;

    /// <summary>Spelling of a name that is not a protein change; an empty name takes that of its consequence.</summary>
    private static string NameWithoutProteinChange(string name, string consequence) => name.ToLowerInvariant() switch
    {
        "gain" => "Amplification",
        "loss" => "Deletion",
        "" when consequence == SpliceRegion => "splice mutation",
        "" when consequence == "upstream_gene_variant" => "Promoter",
        _ => name
    };

    private static string ResolveConsequence(string term) =>
        SequenceOntologyTerms.Contains(term) ? term : MafConsequences.GetValueOrDefault(term, term);

    /// <summary>Equal consequences; the three splice-site terms count as one.</summary>
    private static bool AreConsequencesRelated(string first, string second) =>
        first == second || (IsSpliceSite(first) && IsSpliceSite(second));

    private static bool IsSpliceSite(string consequence) =>
        consequence is SpliceRegion or "splice_acceptor_variant" or "splice_donor_variant";

    private static bool TryPosition(Group group, out int position) =>
        int.TryParse(group.Value, NumberStyles.None, CultureInfo.InvariantCulture, out position);

    /// <summary>Reads a protein-change name; null when it is none, or when a position does not fit an integer.</summary>
    private static ProteinChange? ReadProteinChange(string change)
    {
        // The order matters: 12_14del is an indel, 12_14dup a range, and only what is left is a substitution.
        foreach (var (pattern, read) in ProteinChangeReaders)
        {
            var match = pattern.Match(change);
            if (match.Success)
            {
                return read(match);
            }
        }

        return null;
    }

    private static readonly (Regex Pattern, Func<Match, ProteinChange?> Read)[] ProteinChangeReaders =
    {
        (IndelName(), ReadIndel),
        (SpliceName(), ReadSplice),
        (RangeName(), ReadRange),
        (FrameshiftName(), ReadFrameshift),
        (ResidueEventName(), ReadResidueEvent),
        (StartExtensionName(), m => new ProteinChange(
            $"{Upper(m, "ref")}1ext{m.Groups["length"].Value}", InframeInsertion, 1, 1)),
        (StopExtensionName(), m => AtPosition(m, start => new ProteinChange(
            $"{Upper(m, "site")}ext{Upper(m, "tail")}", StopLost, start, start, Upper(m, "ref")))),
        (SilentName(), m => AtPosition(m, start => new ProteinChange(
            m.Value.ToUpperInvariant(), Upper(m, "ref") == "*" ? "stop_retained_variant" : Synonymous, start, start, Upper(m, "ref"), Upper(m, "ref")))),
        (SubstitutionName(), ReadSubstitution)
    };

    private static string Upper(Match match, string group) => match.Groups[group].Value.ToUpperInvariant();

    private static ProteinChange? AtPosition(Match match, Func<int, ProteinChange?> read) =>
        TryPosition(match.Groups["start"], out int start) ? read(start) : null;

    private static ProteinChange? OnRange(Match match, Func<int, int, ProteinChange?> read) => AtPosition(match, start =>
    {
        int end = start;
        return !match.Groups["end"].Success || TryPosition(match.Groups["end"], out end) ? read(start, end) : null;
    });

    private static ProteinChange? ReadIndel(Match match) => OnRange(match, (start, end) =>
    {
        string type = match.Groups["type"].Value.ToLowerInvariant();
        string tail = Upper(match, "tail");
        string? consequence = type switch
        {
            "ins" => InframeInsertion,
            "del" => InframeDeletion,
            _ => ReplacementConsequence(tail, deleted: end - start + 1)
        };
        if (consequence is null)
        {
            return null;
        }

        // The reference residue is that of a single position only.
        string? reference = match.Groups["range"].Success ? null : Upper(match, "ref");
        string normalized = $"{Upper(match, "ref")}{match.Groups["start"].Value}{Upper(match, "range")}{type}{tail}";
        return new ProteinChange(normalized, consequence, start, end, reference);
    });

    /// <summary>
    /// Consequence of a delins from the inserted residues or their number (delins2). Null when that number does not fit an
    /// integer.
    /// </summary>
    private static string? ReplacementConsequence(string inserted, int deleted)
    {
        string residues = string.Concat(inserted.Where(c => !char.IsAsciiDigit(c)));
        if (residues.Contains('*', StringComparison.Ordinal))
        {
            return StopGained;
        }

        if (residues.Length > 0 && residues.Length != inserted.Length)
        {
            // A mix of residues and numbers gives only a lower bound of the inserted length.
            return residues.Length > deleted ? InframeInsertion : NoConsequence;
        }

        int length = inserted.Length;
        if (residues.Length == 0 && length > 0 && !int.TryParse(inserted, NumberStyles.None, CultureInfo.InvariantCulture, out length))
        {
            return null;
        }

        return length == 0 ? NoConsequence : LengthConsequence(deleted, length);
    }

    private static string LengthConsequence(int reference, int variant) => variant.CompareTo(reference) switch
    {
        > 0 => InframeInsertion,
        0 => Missense,
        _ => InframeDeletion
    };

    private static ProteinChange? ReadSplice(Match match) => OnRange(match, (start, end) =>
        new ProteinChange($"{Upper(match, "site")}splice", SpliceRegion, start, end));

    private static ProteinChange? ReadRange(Match match) => OnRange(match, (start, end) =>
    {
        string type = match.Groups["type"].Value.ToLowerInvariant();
        string consequence = type switch
        {
            "mis" => Missense,
            "fs" => Frameshift,
            "trunc" => FeatureTruncation,
            _ => EventConsequence(type)
        };
        return new ProteinChange(Upper(match, "range") + type, consequence, start, end);
    });

    private static string EventConsequence(string type) => type switch
    {
        "ins" or "dup" => InframeInsertion,
        "del" => InframeDeletion,
        "mut" => AnyConsequence,
        _ => NoConsequence
    };

    private static ProteinChange? ReadFrameshift(Match match) => AtPosition(match, start =>
    {
        int marker = match.Value.IndexOf("fs", StringComparison.OrdinalIgnoreCase);
        return new ProteinChange(
            $"{match.Value[..marker].ToUpperInvariant()}fs{match.Value[(marker + 2)..]}", Frameshift, start, start, Upper(match, "ref"));
    });

    private static ProteinChange? ReadResidueEvent(Match match) => AtPosition(match, start =>
    {
        string type = match.Groups["type"].Value.ToLowerInvariant();
        return new ProteinChange(
            $"{Upper(match, "ref")}{match.Groups["start"].Value}{type}", EventConsequence(type), start, start, Upper(match, "ref"));
    });

    private static ProteinChange? ReadSubstitution(Match match) => AtPosition(match, start =>
    {
        string reference = Upper(match, "ref");
        string variant = Upper(match, "var");
        string? wholeResidue = (reference, variant) switch
        {
            ("*", _) => StopLost,
            (_, "*") => StopGained,
            _ when reference == variant => Synonymous,
            _ when start == 1 => StartLost,
            (_, "?") => AnyConsequence,
            _ => null
        };
        bool oneResidue = reference.Length <= 1 && variant.Length <= 1;
        string consequence = wholeResidue
            ?? (oneResidue && (reference.Length == 0 || variant.Length == 0) ? NoConsequence : LengthConsequence(reference.Length, variant.Length));
        int end = wholeResidue is null ? start + Math.Max(reference.Length, 1) - 1 : start;
        return new ProteinChange(match.Value.ToUpperInvariant(), consequence, start, end, reference, variant);
    });

    private static FrameshiftChange? ReadFrameshiftChange(string alteration)
    {
        var match = FrameshiftName().Match(alteration);
        return match.Success && TryPosition(match.Groups["start"], out int position)
            ? new FrameshiftChange(Upper(match, "ref"), position, Upper(match, "var"), match.Groups["stop"].Value)
            : null;
    }

    /// <summary>
    /// The same frameshift when either name leaves out the reference or variant residue; the distance to the new stop codon
    /// must agree. False when a name is no frameshift.
    /// </summary>
    internal static bool IsSameFrameshift(string first, string second)
    {
        static bool Agree(string a, string b) => a.Length == 0 || b.Length == 0 || a == b;
        return ReadFrameshiftChange(first) is { } a && ReadFrameshiftChange(second) is { } b
            && a.Position == b.Position && Agree(a.Reference, b.Reference) && Agree(a.Variant, b.Variant)
            && a.StopDistance == b.StopDistance;
    }

    #endregion
}
