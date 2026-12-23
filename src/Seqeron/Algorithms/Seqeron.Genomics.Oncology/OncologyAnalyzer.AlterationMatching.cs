using System.Collections.Frozen;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Positions: overlap, hotspots, alternative alleles (OncoKB matching rules, ONCO-ACTION-001)

    // Reference: github.com/oncokb/oncokb commit d9ef663 — AlterationBoImpl (findRelevantAlterationsSub,
    // findRelevantAlterationsForCategoricalAlt), AlterationUtils, IndicatorUtils (getOncogenicity, getPathogenicity),
    // HotspotUtils, NamingUtils, FusionUtils. That code is AGPL-3.0; nothing of it is copied, the rules are restated here.
    // The curated alterations stay caller-supplied.

    // Genes whose hotspots are not mapped to GRCh38 (HotspotUtils).
    private static readonly FrozenSet<string> Grch37OnlyHotspotGenes =
        new[] { "MYD88", "TET3", "RYBP", "WT1" }.ToFrozenSet(StringComparer.Ordinal);

    // abbreviation-ontology.tsv
    private static readonly FrozenDictionary<string, string> AlterationAbbreviations = new Dictionary<string, string>
    {
        ["CTD"] = "C-terminal domain",
        ["KDD"] = "kinase domain duplication",
        ["ITD"] = "internal tandem duplication",
        ["PTD"] = "partial tandem duplication",
        ["TMB"] = "tumor mutational burden",
        ["TMB-H"] = "tumor mutational burden-high",
        ["MSI"] = "microsatellite instability",
        ["MSI-H"] = "microsatellite instability-high",
        ["VUS"] = "variants of unknown significance"
    }.ToFrozenDictionary(StringComparer.OrdinalIgnoreCase);

    [GeneratedRegex(@"\A[0-9]+_[0-9]+(?:ins|del)", RegexOptions.CultureInvariant)]
    private static partial Regex NumericRangeIndel();

    [GeneratedRegex(@"\A(?<start>[0-9]+)(?:\D+(?<end>[0-9]+))*\D*\z", RegexOptions.CultureInvariant)]
    private static partial Regex HotspotPositions();

    [GeneratedRegex(@".*delins(?<residues>[A-Za-z0-9_]+)", RegexOptions.CultureInvariant)]
    private static partial Regex InsertedResidues();

    [GeneratedRegex(@"\A[A-Z](?<start>[0-9]+)_[A-Z](?<end>[0-9]+)delins(?<var>[A-Z]+)\z", RegexOptions.CultureInvariant)]
    private static partial Regex ReplacedRange();

    [GeneratedRegex(@"\A(?<ref>[A-Z]+)(?<start>[0-9]+)(?<var>[A-Z]+)\z", RegexOptions.CultureInvariant)]
    private static partial Regex ReplacedResidues();

    /// <summary>Kind of a recurrent mutational hotspot.</summary>
    public enum CancerHotspotType
    {
        /// <summary>One residue hit by substitutions, e.g. V600.</summary>
        SingleResidue,

        /// <summary>A region hit by in-frame insertions and deletions, e.g. 745-759.</summary>
        InFrameIndel,

        /// <summary>A splice site, e.g. X1010.</summary>
        SpliceSite
    }

    /// <summary>
    /// A hotspot of a gene as in the cancerhotspots.org tables (residue such as V600, 745-759 or X1010, and type).
    /// </summary>
    public sealed record CancerHotspot
    {
        /// <summary>Creates a hotspot; its positions are the first and the last number of <paramref name="residue"/>.</summary>
        /// <exception cref="ArgumentException"><paramref name="residue"/> contains no position.</exception>
        public CancerHotspot(string residue, CancerHotspotType type)
        {
            ArgumentNullException.ThrowIfNull(residue);
            var match = HotspotPositions().Match(residue.TrimStart(ResidueLetters));
            if (!match.Success || !TryPosition(match.Groups["start"], out int start))
            {
                throw new ArgumentException($"Hotspot '{residue}' has no protein position.", nameof(residue));
            }

            Residue = residue;
            Type = type;
            ProteinStart = start;
            ProteinEnd = match.Groups["end"].Success && TryPosition(match.Groups["end"], out int end) ? end : start;
        }

        /// <summary>Residue or range, as in the table.</summary>
        public string Residue { get; }

        /// <summary>Kind of hotspot.</summary>
        public CancerHotspotType Type { get; }

        /// <summary>First residue.</summary>
        public int ProteinStart { get; }

        /// <summary>Last residue.</summary>
        public int ProteinEnd { get; }
    }

    private static readonly char[] ResidueLetters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz*".ToCharArray();

    /// <summary>Effect of an alteration on the protein function (oncokb/oncokb <c>MutationEffect</c>).</summary>
    public enum ProteinFunctionEffect
    {
        /// <summary>Unknown.</summary>
        Unknown,

        /// <summary>Inconclusive.</summary>
        Inconclusive,

        /// <summary>Neutral.</summary>
        Neutral,

        /// <summary>Likely neutral.</summary>
        LikelyNeutral,

        /// <summary>Gain of function.</summary>
        GainOfFunction,

        /// <summary>Likely gain of function.</summary>
        LikelyGainOfFunction,

        /// <summary>Loss of function.</summary>
        LossOfFunction,

        /// <summary>Likely loss of function.</summary>
        LikelyLossOfFunction,

        /// <summary>Switch of function.</summary>
        SwitchOfFunction,

        /// <summary>Likely switch of function.</summary>
        LikelySwitchOfFunction
    }

    /// <summary>
    /// One alteration of a curated knowledge base with what is curated for it. A null property means "not curated", which is
    /// different from a curated value Unknown. Two objects are different entries even when their names are equal.
    /// </summary>
    public sealed class CuratedAlteration
    {
        /// <summary>Creates an entry.</summary>
        public CuratedAlteration(ProteinAlteration alteration)
        {
            ArgumentNullException.ThrowIfNull(alteration);
            Alteration = alteration;
        }

        /// <summary>The alteration, also a group such as Oncogenic Mutations, Truncating Mutations or V600 {excluding V600E}.</summary>
        public ProteinAlteration Alteration { get; }

        /// <summary>Curated oncogenic effect.</summary>
        public Oncogenicity? Oncogenicity { get; init; }

        /// <summary>Curated germline pathogenicity.</summary>
        public GermlinePathogenicity? Pathogenicity { get; init; }

        /// <summary>Curated effect on the protein function.</summary>
        public ProteinFunctionEffect? FunctionEffect { get; init; }

        /// <summary>True for an entry of the list of variants of unknown significance.</summary>
        public bool IsUnknownSignificance { get; init; }

        /// <summary>True for a germline entry; germline and somatic entries are never matched with each other.</summary>
        public bool IsGermline { get; init; }

        /// <summary>Assemblies the entry is valid for (its protein numbering can differ between them). Default: both.</summary>
        public IReadOnlyCollection<ReferenceGenome> ReferenceGenomes { get; init; } =
            new[] { ReferenceGenome.GRCh37, ReferenceGenome.GRCh38 };

        /// <summary>True when an effect is curated.</summary>
        internal bool IsAssessed => Oncogenicity is not null || Pathogenicity is not null || FunctionEffect is not null;

        /// <summary>The normalized alteration.</summary>
        public override string ToString() => $"{Alteration.Gene} {Alteration.Alteration}";
    }

    /// <summary>The curated alterations of one gene.</summary>
    /// <param name="Symbol">Gene symbol.</param>
    /// <param name="Alterations">Curated alterations; their order breaks ties.</param>
    public sealed record CuratedGene(string Symbol, IReadOnlyList<CuratedAlteration> Alterations)
    {
        /// <summary>
        /// True for an oncogene that is not also a tumour suppressor: a truncating variant is then not matched to curated
        /// ranges of other consequences.
        /// </summary>
        public bool IsOncogeneOnly { get; init; }

        /// <summary>Recurrent hotspots; an uncurated alteration on one is likely oncogenic.</summary>
        public IReadOnlyList<CancerHotspot> Hotspots { get; init; } = Array.Empty<CancerHotspot>();
    }

    /// <summary>
    /// Tests whether an alteration lies on a hotspot of its kind: a missense variant or a residue (V600) on a single-residue
    /// hotspot with the same reference residue, an in-frame insertion or deletion on an indel hotspot it overlaps (a range
    /// written with numbers only, 746_759del, must lie inside), a splice-region variant on a splice site. Curated missense
    /// ranges (814_852mis) are no hotspots. Source: oncokb/oncokb <c>HotspotUtils</c>.
    /// </summary>
    /// <param name="alteration">Alteration.</param>
    /// <param name="hotspots">Hotspots of the gene.</param>
    /// <param name="genome">Assembly; on GRCh38 the hotspots of MYD88, TET3, RYBP and WT1 are not mapped and not used.</param>
    public static bool IsCancerHotspot(
        ProteinAlteration alteration, IEnumerable<CancerHotspot> hotspots, ReferenceGenome genome = ReferenceGenome.GRCh37)
    {
        ArgumentNullException.ThrowIfNull(alteration);
        ArgumentNullException.ThrowIfNull(hotspots);

        if (alteration.ProteinStart == UnpositionedProteinStart || alteration.ProteinEnd == UnpositionedProteinEnd
            || (genome != ReferenceGenome.GRCh37 && Grch37OnlyHotspotGenes.Contains(alteration.Gene)))
        {
            return false;
        }

        if (alteration.IsResidue || (alteration.Consequence == Missense && !IsMissenseRange(alteration)))
        {
            string residue = $"{alteration.ReferenceResidues}{alteration.ProteinStart}";
            return hotspots.Any(h => h.Type == CancerHotspotType.SingleResidue && Overlaps(h)
                && h.Residue.Equals(residue, StringComparison.OrdinalIgnoreCase));
        }

        return alteration.Consequence switch
        {
            InframeInsertion or InframeDeletion => hotspots.Any(h => h.Type == CancerHotspotType.InFrameIndel
                && (NumericRangeIndel().IsMatch(alteration.Alteration)
                    ? alteration.ProteinStart >= h.ProteinStart && alteration.ProteinEnd <= h.ProteinEnd
                    : Overlaps(h))),
            SpliceRegion => hotspots.Any(h => h.Type == CancerHotspotType.SpliceSite && Overlaps(h)),
            _ => false
        };

        bool Overlaps(CancerHotspot h) => alteration.ProteinStart <= h.ProteinEnd && alteration.ProteinEnd >= h.ProteinStart;
    }

    private static bool IsMissenseRange(ProteinAlteration alteration) =>
        alteration.Alteration.EndsWith("mis", StringComparison.Ordinal);

    /// <summary>
    /// The substitutions of a replacement that keeps the length: S768_V769delinsIL gives 768I and 769L, SV768IL gives S768I
    /// and V769L, V600E gives itself. Empty for any other alteration.
    /// </summary>
    internal static IReadOnlyList<ProteinAlteration> SplitIntoSubstitutions(ProteinAlteration alteration)
    {
        var match = ReplacedRange().Match(alteration.Alteration);
        bool isRange = match.Success;
        match = isRange ? match : ReplacedResidues().Match(alteration.Alteration);
        if (!match.Success || !TryPosition(match.Groups["start"], out int start))
        {
            return Array.Empty<ProteinAlteration>();
        }

        string variants = match.Groups["var"].Value;
        string references = match.Groups["ref"].Value;
        int length = isRange && TryPosition(match.Groups["end"], out int end) ? end - start + 1 : references.Length;
        if (length != variants.Length)
        {
            return Array.Empty<ProteinAlteration>();
        }

        return Enumerable.Range(0, length).Select(i =>
        {
            string? reference = isRange ? null : references[i].ToString();
            string name = $"{reference}{start + i}{variants[i]}";
            return new ProteinAlteration
            {
                Gene = alteration.Gene,
                Alteration = name,
                Name = name,
                ReferenceResidues = reference,
                VariantResidues = variants[i].ToString(),
                ProteinStart = start + i,
                ProteinEnd = start + i,
                Consequence = Missense
            };
        }).ToArray();
    }

    /// <summary>
    /// The curated alterations with a related consequence that share a residue with start..end, the largest overlap and
    /// then the shortest first. A search without a position finds only entries without a position.
    /// </summary>
    internal static IReadOnlyList<CuratedAlteration> FindOverlapping(
        IEnumerable<CuratedAlteration> curated, string consequence, int start, int end)
    {
        if (consequence == NoConsequence)
        {
            return Array.Empty<CuratedAlteration>();
        }

        bool unpositioned = start <= UnpositionedProteinStart || end >= UnpositionedProteinEnd;
        return curated
            .Where(c => AreConsequencesRelated(consequence, c.Alteration.Consequence)
                && (unpositioned
                    ? start >= c.Alteration.ProteinStart && end <= c.Alteration.ProteinEnd
                    : end >= c.Alteration.ProteinStart && start <= c.Alteration.ProteinEnd))
            .OrderByDescending(c => Math.Min(c.Alteration.ProteinEnd, end) - Math.Max(c.Alteration.ProteinStart, start))
            .ThenBy(c => c.Alteration.ProteinEnd - c.Alteration.ProteinStart)
            .ThenBy(c => c.Alteration.Alteration, StringComparer.Ordinal)
            .ToArray();
    }

    /// <summary>
    /// The other curated substitutions of the residues an alteration changes, sorted by name (V600K, V600R … for V600E).
    /// Empty when the alteration is neither missense nor a residue. ABL1 T315I has none, and PDGFRA D842V is never one:
    /// OncoKB keeps these two apart from their alternative alleles because their drug response differs.
    /// </summary>
    internal static IReadOnlyList<CuratedAlteration> FindAlternativeAlleles(
        ProteinAlteration alteration, CuratedAlteration? self, IReadOnlyList<CuratedAlteration> curated)
    {
        if (!(alteration.IsResidue || alteration.Consequence == Missense) || IsGatekeeperWithoutAlleles(alteration))
        {
            return Array.Empty<CuratedAlteration>();
        }

        var own = SplitIntoSubstitutions(alteration);
        return FindOverlapping(curated, Missense, alteration.ProteinStart, alteration.ProteinEnd)
            .Where(c => c != self && c.Alteration.ProteinStart == c.Alteration.ProteinEnd
                && (alteration.ReferenceResidues is null || c.Alteration.ReferenceResidues is null
                    || c.Alteration.ReferenceResidues == alteration.ReferenceResidues)
                && !own.Any(s => s.ProteinStart == c.Alteration.ProteinStart && s.VariantResidues == c.Alteration.VariantResidues
                    && (s.ReferenceResidues is null || s.ReferenceResidues == c.Alteration.ReferenceResidues))
                && !(c.Alteration is { Gene: "PDGFRA", Alteration: "D842V" } && alteration.Alteration != "D842V"))
            .OrderBy(c => c.Alteration.Alteration, StringComparer.Ordinal)
            .ToArray();
    }

    private static bool IsGatekeeperWithoutAlleles(ProteinAlteration alteration) =>
        alteration is { Gene: "ABL1", Alteration: "T315I" };

    /// <summary>
    /// Drops the entries of other variant residues from relevant alterations: evidence on treatments holds for the same
    /// variant, not for an alternative allele. Entries of the same change in another notation stay (S768I for
    /// S768_V769delinsIL), as do ranges (814_852mis) and residues (V600).
    /// </summary>
    internal static IReadOnlyList<CuratedAlteration> WithoutAlternativeAlleles(
        ProteinAlteration alteration, IReadOnlyList<CuratedAlteration> relevant)
    {
        if (alteration.Consequence != Missense)
        {
            return relevant;
        }

        var dropped = FindOverlapping(relevant, Missense, alteration.ProteinStart, alteration.ProteinEnd)
            .Where(c => !IsMissenseRange(c.Alteration) && IsOtherAllele(alteration, c.Alteration))
            .ToHashSet();
        return relevant.Where(c => !dropped.Contains(c)).ToArray();
    }

    private static bool IsOtherAllele(ProteinAlteration alteration, ProteinAlteration other)
    {
        bool isSingle = alteration.ProteinStart == alteration.ProteinEnd;
        if (isSingle && alteration.VariantResidues is null && other.VariantResidues is not null)
        {
            return true;
        }

        if (isSingle && alteration.VariantResidues is not null)
        {
            string? otherVariant = VariantResidueAt(other, alteration.ProteinStart);
            return other.ProteinStart == other.ProteinEnd
                ? !SameResidues(alteration.VariantResidues, other.VariantResidues)
                : otherVariant is not null && !SameResidues(alteration.VariantResidues, otherVariant);
        }

        // As in the reference, one agreeing position is enough, and a single substitution is compared with every position.
        return !Enumerable.Range(alteration.ProteinStart, alteration.ProteinEnd - alteration.ProteinStart + 1).Any(position =>
        {
            string? own = VariantResidueAt(alteration, position);
            string? otherVariant = other.ProteinStart == other.ProteinEnd ? other.VariantResidues : VariantResidueAt(other, position);
            return own is not null
                && (SameResidues(own, otherVariant) || (otherVariant is null && other.ProteinStart != other.ProteinEnd));
        });
    }

    private static bool SameResidues(string first, string? second) => first.Equals(second, StringComparison.OrdinalIgnoreCase);

    /// <summary>
    /// The residue a replacement puts at a position. For the notation VK600EI the reference always takes the first variant
    /// residue, whatever the position.
    /// </summary>
    private static string? VariantResidueAt(ProteinAlteration alteration, int position)
    {
        var match = InsertedResidues().Match(alteration.Alteration);
        if (!match.Success)
        {
            return alteration.VariantResidues?[..1];
        }

        string residues = match.Groups["residues"].Value;
        int index = position - alteration.ProteinStart;
        return index >= 0 && index < residues.Length ? residues[index].ToString() : null;
    }

    #endregion
}
