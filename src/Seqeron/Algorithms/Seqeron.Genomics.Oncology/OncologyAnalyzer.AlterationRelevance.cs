using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Relevant curated alterations and inferred effect (OncoKB matching rules, ONCO-ACTION-001)

    // Reference: see OncologyAnalyzer.AlterationMatching.cs. Where the reference walks an unordered set (residue entries,
    // in-frame deletions, function effects), the curated order or the best overlap decides here.

    private const string OncogenicMutations = "Oncogenic Mutations";
    private const string PathogenicVariants = "Pathogenic Variants";
    private const string FusionsName = "Fusions";
    private const string UnknownSignificanceName = "Variants of Unknown Significance";

    [GeneratedRegex(@"\A\s*(?<first>[A-Z0-9_-]*)::(?<second>[A-Z0-9_-]*)\s*(?<keyword>fusion)?\s*\z", NameOptions)]
    private static partial Regex FusionPartners();

    [GeneratedRegex(@"\AvIV[abc]?\z", RegexOptions.CultureInvariant)]
    private static partial Regex EgfrVariantFour();

    /// <summary>
    /// A curated position range with the effect and mutation types it applies to (oncokb/oncokb <c>Tag</c>), e.g. in-frame
    /// insertions in EGFR residues 762 to 823.
    /// </summary>
    /// <param name="ProteinStart">First residue.</param>
    /// <param name="ProteinEnd">Last residue.</param>
    public sealed record AlterationTag(int ProteinStart, int ProteinEnd)
    {
        /// <summary>Oncogenic effects the tag applies to; empty = all.</summary>
        public IReadOnlyCollection<Oncogenicity> Oncogenicities { get; init; } = Array.Empty<Oncogenicity>();

        /// <summary>
        /// Consequences the tag applies to: missense_variant, inframe_insertion or inframe_deletion; empty = all. Not used
        /// for a residue alteration such as V600.
        /// </summary>
        public IReadOnlyCollection<string> Consequences { get; init; } = Array.Empty<string>();
    }

    /// <summary>What a curated gene says about one alteration.</summary>
    /// <param name="Query">The alteration that was looked up.</param>
    /// <param name="Matched">The curated entry of the alteration itself; null when it is not curated.</param>
    /// <param name="Relevant">Curated entries that hold for the alteration, the most specific first; alternative alleles are
    /// included. This list supports the oncogenic effect.</param>
    /// <param name="AlternativeAlleles">Curated substitutions of the same residue by another one.</param>
    /// <param name="RelevantForTherapy"><paramref name="Relevant"/> without alternative alleles: the entries whose therapeutic,
    /// diagnostic and prognostic evidence applies.</param>
    /// <param name="Oncogenicity">Curated or inferred oncogenic effect.</param>
    /// <param name="Pathogenicity">Curated or inferred germline pathogenicity.</param>
    /// <param name="IsHotspot">True on a recurrent hotspot.</param>
    /// <param name="IsUnknownSignificance">True when the entry is in the list of variants of unknown significance.</param>
    public sealed record AlterationMatch(
        ProteinAlteration Query,
        CuratedAlteration? Matched,
        IReadOnlyList<CuratedAlteration> Relevant,
        IReadOnlyList<CuratedAlteration> AlternativeAlleles,
        IReadOnlyList<CuratedAlteration> RelevantForTherapy,
        Oncogenicity Oncogenicity,
        GermlinePathogenicity Pathogenicity,
        bool IsHotspot,
        bool IsUnknownSignificance)
    {
        /// <summary>
        /// Curated or inferred effect on the protein function; Unknown when nothing is known. A hotspot alone gives no effect.
        /// </summary>
        public ProteinFunctionEffect FunctionEffect { get; init; }

        /// <summary>The matched entry's alteration, else the query.</summary>
        internal ProteinAlteration Effective => Matched?.Alteration ?? Query;

        /// <summary>
        /// Effect that tags are compared with: the one before the hotspot rules; null (no tag applies) when nothing but
        /// variants of unknown significance is relevant.
        /// </summary>
        internal Oncogenicity? TagOncogenicity { get; init; }
    }

    /// <summary>
    /// Finds the curated alterations that apply to an alteration and infers its oncogenic effect, by OncoKB's rules:
    /// <list type="number">
    /// <item><description>The entry of the alteration itself: by name, display name or abbreviation, for in-frame deletions
    /// and frameshifts also in another notation, for fusions also with swapped partners. When it is curated and not
    /// oncogenic, nothing else applies.</description></item>
    /// <item><description>Missense: the substitutions a replacement consists of, alternative alleles, overlapping ranges, the
    /// residue (V600). Other consequences: entries with the same consequence that share a residue.</description></item>
    /// <item><description>Fusions, Truncating Mutations, Deletion, C-terminal domain (EGFR vIV), ranges of any
    /// variant.</description></item>
    /// <item><description>Oncogenic Mutations when the effect is oncogenic (never for Amplification), Pathogenic Variants,
    /// Gain-, Loss- and Switch-of-function Mutations, Variants of Unknown Significance.</description></item>
    /// <item><description>Exclusion clauses: "V600 {excluding V600E}" does not apply to V600E.</description></item>
    /// </list>
    /// The effect is the curated one; else likely oncogenic from an oncogenic alternative allele; else the highest effect of
    /// the other relevant entries; else likely oncogenic on a hotspot. An alteration that is not curated but lies on a hotspot
    /// is never more than likely oncogenic.
    /// The effect on the protein function is the curated one; else the "likely" form of the effect the alternative alleles
    /// agree on (neutral and inconclusive effects are not taken over, and a residue such as V600 takes nothing from its
    /// alleles); else that of the first other relevant entry with a conclusive effect. When there is none, the last of these
    /// entries decides between inconclusive and unknown, as in the reference. A germline alteration has only its own curated
    /// effect.
    /// Source: oncokb/oncokb <c>AlterationBoImpl.findRelevantAlterationsSub</c>, <c>IndicatorUtils</c>.
    /// </summary>
    /// <param name="alteration">Alteration, read by <see cref="ParseProteinAlteration"/>.</param>
    /// <param name="gene">Curated alterations of its gene.</param>
    /// <param name="genome">Assembly of the alteration.</param>
    /// <param name="isGermline">True for a germline variant.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The alteration belongs to another gene.</exception>
    public static AlterationMatch MatchAlteration(
        ProteinAlteration alteration,
        CuratedGene gene,
        ReferenceGenome genome = ReferenceGenome.GRCh37,
        bool isGermline = false)
    {
        ValidateMatchInput(alteration, gene);

        var curated = CuratedFor(gene, genome).Where(c => c.IsGermline == isGermline).ToArray();
        var matched = FindCurated(alteration, curated);
        var effective = matched?.Alteration ?? alteration;
        var alleles = FindAlternativeAlleles(effective, matched, curated);
        bool isHotspot = IsCancerHotspot(effective, gene.Hotspots, genome);

        var relevant = FindRelevant(new RelevanceQuery(effective, matched, alleles, curated, gene.IsOncogeneOnly, isHotspot));

        // The entry of the fusion with swapped partners applies as well when both are curated.
        if (matched is not null && FindReversedFusion(effective, curated) is { } reversed && reversed != matched)
        {
            var reversedAlleles = FindAlternativeAlleles(reversed.Alteration, reversed, curated);
            relevant = relevant
                .Union(FindRelevant(new RelevanceQuery(reversed.Alteration, reversed, reversedAlleles, curated, gene.IsOncogeneOnly, false)))
                .ToArray();
        }

        var inferred = InferOncogenicity(effective, matched, alleles, relevant, isHotspot);
        var assessed = relevant.Where(c => !c.IsUnknownSignificance || c.IsAssessed).ToArray();
        var oncogenicity = inferred;
        if (isHotspot && oncogenicity == Oncogenicity.Unknown)
        {
            oncogenicity = Oncogenicity.LikelyOncogenic;
            relevant = relevant.Union(StartingWith(OncogenicMutations, curated)).ToArray();
        }
        else if (isHotspot && matched is null && oncogenicity == Oncogenicity.Oncogenic)
        {
            oncogenicity = Oncogenicity.LikelyOncogenic;
        }

        return new AlterationMatch(
            alteration, matched, relevant, alleles, WithoutAlternativeAlleles(effective, relevant),
            oncogenicity, InferPathogenicity(effective, matched, relevant), isHotspot, matched?.IsUnknownSignificance == true)
        {
            FunctionEffect = isGermline
                ? matched?.FunctionEffect ?? ProteinFunctionEffect.Unknown
                : InferFunctionEffect(effective, matched, alleles, assessed),
            TagOncogenicity = assessed.Length > 0 ? inferred : null
        };
    }

    /// <summary>
    /// Lists the curated alterations a category stands for: Oncogenic Mutations (curated as oncogenic, likely oncogenic or
    /// resistance), Gain-, Loss- and Switch-of-function Mutations, Truncating Mutations, Fusions. An exclusion clause is
    /// applied; an excluded residue (V600) also excludes the missense variants there. Empty for any other alteration.
    /// Source: oncokb/oncokb <c>AlterationBoImpl.findRelevantAlterationsForCategoricalAlt</c>.
    /// </summary>
    /// <param name="category">The category, optionally with a clause.</param>
    /// <param name="gene">Curated alterations of its gene.</param>
    /// <param name="genome">Assembly.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The category belongs to another gene.</exception>
    public static IReadOnlyList<CuratedAlteration> FindCategoryMembers(
        ProteinAlteration category, CuratedGene gene, ReferenceGenome genome = ReferenceGenome.GRCh37)
    {
        ValidateMatchInput(category, gene);

        var curated = CuratedFor(gene, genome).ToArray();
        Func<CuratedAlteration, bool> isMember = SplitExclusion(category.Alteration).Base.Trim().ToLowerInvariant() switch
        {
            "oncogenic mutations" => c => IsOncogenicEffect(c.Oncogenicity),
            "gain-of-function mutations" => c => FunctionCategory(c.FunctionEffect) == "Gain-of-function Mutations",
            "loss-of-function mutations" => c => FunctionCategory(c.FunctionEffect) == "Loss-of-function Mutations",
            "switch-of-function mutations" => c => FunctionCategory(c.FunctionEffect) == "Switch-of-function Mutations",
            "truncating mutations" => c => c.Alteration.IsTruncating,
            "fusions" => c => c.Alteration.Alteration.Contains("fusion", StringComparison.OrdinalIgnoreCase),
            _ => _ => false
        };

        var excluded = GetExcludedAlterations(category.Gene, category.Alteration);
        var excludedNames = excluded.Select(e => e.Alteration)
            .Concat(excluded.Where(e => e.IsResidue).SelectMany(e => curated
                .Where(c => c.Alteration.Consequence == Missense && c.Alteration.ProteinStart == e.ProteinStart)
                .Select(c => c.Alteration.Alteration)))
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        return curated.Where(c => isMember(c) && !excludedNames.Contains(c.Alteration.Alteration)).ToArray();
    }

    /// <summary>
    /// Selects the evidence rows that apply to a matched alteration: rows curated for an entry of
    /// <see cref="AlterationMatch.RelevantForTherapy"/>, and rows with a tag that covers the alteration.
    /// Source: oncokb/oncokb <c>EvidenceUtils.getRelevantEvidences</c>, <c>TagEvidenceMatcher</c>.
    /// </summary>
    /// <param name="match">Result of <see cref="MatchAlteration"/>.</param>
    /// <param name="geneEvidence">All curated rows of the gene, with <see cref="CuratedTherapyEvidence.Alterations"/>
    /// or <see cref="CuratedTherapyEvidence.Tags"/>.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static IReadOnlyList<CuratedTherapyEvidence> SelectEvidence(
        AlterationMatch match, IEnumerable<CuratedTherapyEvidence> geneEvidence)
    {
        ArgumentNullException.ThrowIfNull(match);
        ArgumentNullException.ThrowIfNull(geneEvidence);

        var names = match.RelevantForTherapy
            .SelectMany(c => new[] { c.Alteration.Alteration, c.Alteration.Name })
            .ToHashSet(StringComparer.OrdinalIgnoreCase);
        return geneEvidence
            .Where(row => row.Alterations.Any(a => names.Contains(a) || names.Contains(ParseProteinAlteration(match.Query.Gene, a).Alteration))
                || row.Tags.Any(tag => TagCovers(tag, match)))
            .ToArray();
    }

    /// <summary>
    /// Assesses the actionability of a matched alteration in one tumour type: selects the rows by
    /// <see cref="SelectEvidence"/> and applies
    /// <see cref="AssessTumorTypeActionability(string, string, IEnumerable{CuratedTherapyEvidence}, OncoTreeTumorType)"/>. The
    /// KRAS/NRAS wildtype rule looks at the name that was asked for, not at that of the curated entry.
    /// </summary>
    /// <param name="match">Result of <see cref="MatchAlteration"/>.</param>
    /// <param name="geneEvidence">All curated rows of the gene.</param>
    /// <param name="tumorType">Assessed tumour type; null to list the evidence of all tumour types.</param>
    /// <exception cref="ArgumentNullException"><paramref name="match"/> or <paramref name="geneEvidence"/> is null.</exception>
    public static TumorTypeActionability AssessTumorTypeActionability(
        AlterationMatch match, IEnumerable<CuratedTherapyEvidence> geneEvidence, OncoTreeTumorType? tumorType)
    {
        ArgumentNullException.ThrowIfNull(match);
        return AssessTumorType(
            match.Query.Gene, match.Query.Alteration, match.Effective.Alteration, SelectEvidence(match, geneEvidence), tumorType);
    }

    /// <summary>Everything the search for relevant entries needs about the alteration.</summary>
    private readonly record struct RelevanceQuery(
        ProteinAlteration Alteration,
        CuratedAlteration? Matched,
        IReadOnlyList<CuratedAlteration> Alleles,
        IReadOnlyList<CuratedAlteration> Curated,
        bool IsOncogeneOnly,
        bool IsHotspot)
    {
        public IEnumerable<CuratedAlteration> Overlapping(string consequence) =>
            FindOverlapping(Curated, consequence, Alteration.ProteinStart, Alteration.ProteinEnd);

        public bool IsOncogenicWith(IReadOnlyList<CuratedAlteration> relevant) =>
            !Alteration.Alteration.Trim().Equals("Amplification", StringComparison.OrdinalIgnoreCase)
            && IsOncogenicEffect(InferOncogenicity(Alteration, Matched, Alleles, relevant, IsHotspot));
    }

    /// <summary>A list without duplicates that keeps the order of insertion.</summary>
    private sealed class RelevantList : List<CuratedAlteration>
    {
        public void Include(IEnumerable<CuratedAlteration?> entries)
        {
            foreach (var entry in entries)
            {
                if (entry is not null && !Contains(entry))
                {
                    Add(entry);
                }
            }
        }

        public void Include(CuratedAlteration? entry) => Include(new[] { entry });
    }

    private static void ValidateMatchInput(ProteinAlteration alteration, CuratedGene gene)
    {
        ArgumentNullException.ThrowIfNull(alteration);
        ArgumentNullException.ThrowIfNull(gene);
        if (alteration.Gene != gene.Symbol)
        {
            throw new ArgumentException($"The alteration is in {alteration.Gene}, the curated gene is {gene.Symbol}.", nameof(gene));
        }
    }

    private static IEnumerable<CuratedAlteration> CuratedFor(CuratedGene gene, ReferenceGenome genome) =>
        gene.Alterations.Where(c => c.ReferenceGenomes.Contains(genome));

    private static bool IsOncogenicEffect(Oncogenicity? effect) =>
        effect is Oncogenicity.Oncogenic or Oncogenicity.LikelyOncogenic or Oncogenicity.Resistance;

    /// <summary>The category of a gain, loss or switch of function; null for the other effects.</summary>
    private static string? FunctionCategory(ProteinFunctionEffect? effect) => effect switch
    {
        ProteinFunctionEffect.GainOfFunction or ProteinFunctionEffect.LikelyGainOfFunction => "Gain-of-function Mutations",
        ProteinFunctionEffect.LossOfFunction or ProteinFunctionEffect.LikelyLossOfFunction => "Loss-of-function Mutations",
        ProteinFunctionEffect.SwitchOfFunction or ProteinFunctionEffect.LikelySwitchOfFunction => "Switch-of-function Mutations",
        _ => null
    };

    private static bool TagCovers(AlterationTag tag, AlterationMatch match)
    {
        var alteration = match.Effective;
        return match.TagOncogenicity is { } effect
            && tag.ProteinStart <= alteration.ProteinStart && tag.ProteinEnd >= alteration.ProteinEnd
            && (tag.Oncogenicities.Count == 0 || tag.Oncogenicities.Contains(effect))
            && (tag.Consequences.Count == 0 || alteration.IsResidue || tag.Consequences.Contains(alteration.Consequence));
    }

    private static CuratedAlteration? FindByName(string name, IReadOnlyList<CuratedAlteration> curated)
    {
        bool Same(string other) => other.Equals(name, StringComparison.OrdinalIgnoreCase);
        return curated.FirstOrDefault(c => Same(c.Alteration.Alteration))
            ?? curated.FirstOrDefault(c => Same(c.Alteration.Name))
            ?? (AlterationAbbreviations.TryGetValue(name, out string? fullName) ? FindByName(fullName, curated) : null);
    }

    /// <summary>The curated entry of the alteration itself, also in another notation.</summary>
    private static CuratedAlteration? FindCurated(ProteinAlteration alteration, IReadOnlyList<CuratedAlteration> curated)
    {
        var named = FindByName(alteration.Alteration, curated);
        if (named is not null)
        {
            // The same name with another consequence is another alteration: W583del called as a splice variant.
            return alteration.Consequence == NoConsequence || named.Alteration.Consequence == NoConsequence
                || AreConsequencesRelated(alteration.Consequence, named.Alteration.Consequence)
                ? named
                : FindReversedFusion(alteration, curated);
        }

        var match = alteration.Consequence switch
        {
            InframeDeletion => FindSameDeletion(alteration, curated),
            Missense => FindSameSubstitution(alteration, curated),
            Frameshift => curated.FirstOrDefault(c => c.Alteration.Consequence == Frameshift
                && IsSameFrameshift(alteration.Alteration, c.Alteration.Alteration)),
            _ => null
        };
        return match ?? FindReversedFusion(alteration, curated);
    }

    /// <summary>
    /// A deletion written with or without the deleted residues (V105_R108delVGNR). As in the reference, it is enough that the
    /// curated range starts within the deleted one; the same range is preferred, then the largest overlap.
    /// </summary>
    private static CuratedAlteration? FindSameDeletion(ProteinAlteration alteration, IReadOnlyList<CuratedAlteration> curated)
    {
        static bool IsReplacement(ProteinAlteration a) => a.Alteration.Contains("delins", StringComparison.Ordinal);
        return IsReplacement(alteration)
            ? null
            : FindOverlapping(curated, InframeDeletion, alteration.ProteinStart, alteration.ProteinEnd)
                .FirstOrDefault(c => c.Alteration.ReferenceResidues is null && !IsReplacement(c.Alteration)
                    && c.Alteration.ProteinStart >= alteration.ProteinStart && c.Alteration.ProteinStart <= alteration.ProteinEnd);
    }

    /// <summary>The same missense change; residues the query does not state are not compared.</summary>
    private static CuratedAlteration? FindSameSubstitution(ProteinAlteration alteration, IReadOnlyList<CuratedAlteration> curated) =>
        curated.FirstOrDefault(c => c.Alteration.Consequence == Missense
            && c.Alteration.ProteinStart == alteration.ProteinStart && c.Alteration.ProteinEnd == alteration.ProteinEnd
            && (alteration.ReferenceResidues is null || alteration.ReferenceResidues == c.Alteration.ReferenceResidues)
            && (alteration.VariantResidues is null || alteration.VariantResidues == c.Alteration.VariantResidues));

    private static CuratedAlteration? FindReversedFusion(ProteinAlteration alteration, IReadOnlyList<CuratedAlteration> curated)
    {
        var match = FusionPartners().Match(alteration.Alteration);
        if (!match.Success)
        {
            return null;
        }

        string keyword = match.Groups["keyword"].Success ? " Fusion" : string.Empty;
        string reversed = $"{match.Groups["second"].Value}::{match.Groups["first"].Value}{keyword}";
        return curated.FirstOrDefault(c => c.Alteration.Alteration.Equals(reversed, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>The entries whose name starts with a category ("Oncogenic Mutations {excluding V600}"), the longest first.</summary>
    private static IEnumerable<CuratedAlteration> StartingWith(string category, IEnumerable<CuratedAlteration> curated) =>
        curated.Where(c => c.Alteration.Alteration.StartsWith(category, StringComparison.OrdinalIgnoreCase))
            .OrderByDescending(c => c.Alteration.Alteration, StringComparer.Ordinal);

    private static IReadOnlyList<CuratedAlteration> FindRelevant(RelevanceQuery query)
    {
        var relevant = new RelevantList();
        if (query.Alteration.Consequence == Synonymous)
        {
            return relevant;
        }

        relevant.Include(query.Matched);
        if (query.Matched?.Oncogenicity is { } curatedEffect && !IsOncogenicEffect(curatedEffect))
        {
            return relevant;
        }

        IncludePositional(query, relevant);
        IncludeTruncating(query, relevant);
        IncludeCategories(query, relevant);
        RemoveExcluded(query, relevant);
        return relevant;
    }

    /// <summary>Entries that share residues with the alteration.</summary>
    private static void IncludePositional(RelevanceQuery query, RelevantList relevant)
    {
        var alteration = query.Alteration;
        if (alteration.Gene == "EGFR" && EgfrVariantFour().IsMatch(alteration.Alteration))
        {
            relevant.Include(FindByName("CTD", query.Curated));
        }

        if (IsFusion(alteration))
        {
            relevant.Include(StartingWith(FusionsName, query.Curated));
        }

        if (alteration.Consequence == Missense && !alteration.IsResidue)
        {
            IncludeMissense(query, relevant);
        }
        else
        {
            relevant.Include(query.Overlapping(alteration.Consequence));
        }

        if (!alteration.IsTruncating)
        {
            relevant.Include(query.Overlapping("non_truncating_variant"));
        }

        relevant.Include(query.Overlapping(AnyConsequence));
        if (query.IsOncogeneOnly && alteration.IsTruncating)
        {
            relevant.RemoveAll(c => !c.Alteration.IsTruncating && c.Alteration.ProteinStart != c.Alteration.ProteinEnd
                && c.Alteration.ProteinStart != UnpositionedProteinStart);
        }
    }

    private static bool IsFusion(ProteinAlteration alteration) =>
        alteration.Consequence == "fusion" || alteration.Alteration.Contains("fusion", StringComparison.OrdinalIgnoreCase);

    private static void IncludeMissense(RelevanceQuery query, RelevantList relevant)
    {
        var alteration = query.Alteration;
        var components = SplitIntoSubstitutions(alteration)
            .Select(s => FindSameSubstitution(s, query.Curated)).OfType<CuratedAlteration>().ToArray();
        relevant.Include(components);
        relevant.Include(query.Alleles);
        foreach (var component in components)
        {
            relevant.Include(FindAlternativeAlleles(component.Alteration, component, query.Curated));
        }

        relevant.Include(query.Overlapping(Missense)
            .Where(c => c.Alteration.ProteinStart != c.Alteration.ProteinEnd && HasSameReference(c.Alteration, alteration)));
        if (!IsGatekeeperWithoutAlleles(alteration))
        {
            relevant.Include(query.Curated.Where(c => c.Alteration.Consequence == NoConsequence
                && c.Alteration.ProteinStart == c.Alteration.ProteinEnd
                && c.Alteration.ProteinStart >= alteration.ProteinStart && c.Alteration.ProteinStart <= alteration.ProteinEnd
                && (c.Alteration.ReferenceResidues is null || alteration.ReferenceResidues is null
                    || c.Alteration.ReferenceResidues == alteration.ReferenceResidues)));
        }
    }

    /// <summary>A range that states its reference residues (VK600EI) must have that of the alteration at the distance of the starts.</summary>
    private static bool HasSameReference(ProteinAlteration range, ProteinAlteration alteration)
    {
        if (range.ReferenceResidues is null || alteration.ReferenceResidues is null)
        {
            return true;
        }

        int distance = Math.Abs(range.ProteinStart - alteration.ProteinStart);
        return distance < range.ReferenceResidues.Length && range.ReferenceResidues[distance] == alteration.ReferenceResidues[0];
    }

    /// <summary>
    /// Deletion and Truncating Mutations. A gene deletion counts as truncating unless Deletion itself is curated; so does a
    /// fusion when Fusions is not curated. A frameshift of the stop codon extends the protein and does not count.
    /// </summary>
    private static void IncludeTruncating(RelevanceQuery query, RelevantList relevant)
    {
        var alteration = query.Alteration;
        bool isTruncating = alteration.IsTruncating
            || (IsFusion(alteration) && !StartingWith(FusionsName, query.Curated).Any());
        if (alteration.Alteration.Equals("Deletion", StringComparison.OrdinalIgnoreCase))
        {
            var deletion = FindByName("Deletion", query.Curated);
            relevant.Include(deletion);
            isTruncating = deletion is null;
        }

        if (isTruncating && !(alteration.Consequence == Frameshift && alteration.ReferenceResidues == "*"))
        {
            relevant.Include(query.Overlapping(FeatureTruncation));
        }
    }

    /// <summary>Entries for a kind of effect.</summary>
    private static void IncludeCategories(RelevanceQuery query, RelevantList relevant)
    {
        if (query.IsOncogenicWith(relevant))
        {
            relevant.Include(StartingWith(OncogenicMutations, query.Curated));
        }

        if (InferPathogenicity(query.Alteration, query.Matched, relevant)
            is GermlinePathogenicity.Pathogenic or GermlinePathogenicity.LikelyPathogenic)
        {
            relevant.Include(StartingWith(PathogenicVariants, query.Curated));
        }

        var functions = relevant.Select(c => FunctionCategory(c.FunctionEffect)).OfType<string>().Distinct().ToArray();
        relevant.Include(functions.Select(f => FindByName(f, query.Curated)));

        if (!query.IsOncogenicWith(relevant) && query.Matched?.IsUnknownSignificance != false)
        {
            relevant.Include(FindByName(UnknownSignificanceName, query.Curated));
        }
    }

    private static void RemoveExcluded(RelevanceQuery query, RelevantList relevant)
    {
        var alteration = query.Alteration;
        var excluded = ExcludedNames(alteration);
        relevant.RemoveAll(c => excluded.Contains(c.Alteration.Alteration) || excluded.Contains(c.Alteration.Name));

        // An entry that excludes the alteration, or a relevant entry other than its alternative alleles, does not apply. For
        // in-frame indels only the alteration itself is compared: a neighbouring indel does not exclude it.
        var names = new HashSet<string>(StringComparer.Ordinal);
        if (alteration.Consequence is InframeDeletion or InframeInsertion)
        {
            names.Add(alteration.Alteration);
        }
        else
        {
            names.UnionWith(relevant.Except(query.Alleles).Select(c => c.Alteration.Alteration));
            if (query.Matched is null)
            {
                names.Add(alteration.Alteration);
            }
        }

        relevant.RemoveAll(c => names.Overlaps(ExcludedNames(c.Alteration)));
    }

    private static HashSet<string> ExcludedNames(ProteinAlteration alteration) =>
        GetExcludedAlterations(alteration.Gene, alteration.Alteration).Select(e => e.Alteration).ToHashSet(StringComparer.Ordinal);

    private static Oncogenicity InferOncogenicity(
        ProteinAlteration alteration,
        CuratedAlteration? matched,
        IReadOnlyList<CuratedAlteration> alleles,
        IReadOnlyList<CuratedAlteration> relevant,
        bool isHotspot)
    {
        if (alteration.Alteration.Trim().StartsWith(OncogenicMutations, StringComparison.OrdinalIgnoreCase))
        {
            return Oncogenicity.Oncogenic;
        }

        if (matched?.Oncogenicity is { } own && own != Oncogenicity.Unknown)
        {
            return own;
        }

        if (HighestEffect(alleles) is Oncogenicity.Oncogenic or Oncogenicity.LikelyOncogenic)
        {
            return Oncogenicity.LikelyOncogenic;
        }

        return HighestEffect(relevant.Where(c => c != matched && !alleles.Contains(c)))
            ?? matched?.Oncogenicity
            ?? (isHotspot ? Oncogenicity.LikelyOncogenic : Oncogenicity.Unknown);
    }

    // The enumeration is declared in the order of priority.
    private static Oncogenicity? HighestEffect(IEnumerable<CuratedAlteration> entries) => entries.Max(c => c.Oncogenicity);

    /// <summary>
    /// Effect on the protein function (oncokb/oncokb <c>IndicatorUtils.getMutationEffect</c>). When every alternative allele
    /// is curated as unknown the reference fails on a null set; here such alleles say nothing.
    /// </summary>
    private static ProteinFunctionEffect InferFunctionEffect(
        ProteinAlteration alteration,
        CuratedAlteration? matched,
        IReadOnlyList<CuratedAlteration> alleles,
        IReadOnlyList<CuratedAlteration> assessed)
    {
        if (assessed.Count == 0)
        {
            return ProteinFunctionEffect.Unknown;
        }

        if (matched?.FunctionEffect is { } own && own != ProteinFunctionEffect.Unknown)
        {
            return own;
        }

        if (!alteration.IsResidue && EffectOfAlleles(alleles) is { } likely)
        {
            return likely;
        }

        var others = assessed.Where(c => c != matched && !alleles.Contains(c)).Select(c => c.FunctionEffect).ToArray();
        return Array.Find(others, e => e is not (null or ProteinFunctionEffect.Unknown or ProteinFunctionEffect.Inconclusive))
            ?? others.LastOrDefault()
            ?? ProteinFunctionEffect.Unknown;
    }

    /// <summary>The likely gain, loss or switch of function the alleles agree on; null when they disagree or have none.</summary>
    private static ProteinFunctionEffect? EffectOfAlleles(IReadOnlyList<CuratedAlteration> alleles)
    {
        var effects = alleles
            .Select(c => c.FunctionEffect).OfType<ProteinFunctionEffect>()
            .Where(e => e != ProteinFunctionEffect.Unknown)
            .Select(LikelyForm).Distinct().ToArray();
        return effects.Length == 1 && effects[0] is not (ProteinFunctionEffect.LikelyNeutral or ProteinFunctionEffect.Inconclusive)
            ? effects[0]
            : null;
    }

    private static ProteinFunctionEffect LikelyForm(ProteinFunctionEffect effect) => effect switch
    {
        ProteinFunctionEffect.GainOfFunction => ProteinFunctionEffect.LikelyGainOfFunction,
        ProteinFunctionEffect.LossOfFunction => ProteinFunctionEffect.LikelyLossOfFunction,
        ProteinFunctionEffect.SwitchOfFunction => ProteinFunctionEffect.LikelySwitchOfFunction,
        ProteinFunctionEffect.Neutral => ProteinFunctionEffect.LikelyNeutral,
        _ => effect
    };

    private static GermlinePathogenicity InferPathogenicity(
        ProteinAlteration alteration, CuratedAlteration? matched, IReadOnlyList<CuratedAlteration> relevant)
    {
        if (alteration.Alteration.Trim().StartsWith(PathogenicVariants, StringComparison.OrdinalIgnoreCase))
        {
            return GermlinePathogenicity.Pathogenic;
        }

        if (matched?.Pathogenicity is { } own && PathogenicityPriority(own) >= 0 && own != GermlinePathogenicity.Unknown)
        {
            return own;
        }

        return relevant.Select(c => c.Pathogenicity).OfType<GermlinePathogenicity>()
            .Where(p => PathogenicityPriority(p) >= 0)
            .OrderByDescending(PathogenicityPriority)
            .FirstOrDefault(GermlinePathogenicity.Unknown);
    }

    /// <summary>Benign &lt; likely benign &lt; unknown &lt; likely pathogenic &lt; pathogenic; −1 for a value without a rank.</summary>
    private static int PathogenicityPriority(GermlinePathogenicity value) => value switch
    {
        GermlinePathogenicity.Benign => 0,
        GermlinePathogenicity.LikelyBenign => 1,
        GermlinePathogenicity.Unknown => 2,
        GermlinePathogenicity.LikelyPathogenic => 3,
        GermlinePathogenicity.Pathogenic => 4,
        _ => -1
    };

    #endregion
}
