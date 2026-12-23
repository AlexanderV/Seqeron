using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// CheckM's processing of marker-gene hits (Parks et al. 2015; Ecogenomics/CheckM <c>resultsParser.py</c>,
/// <c>util/pfam.py</c>, <c>aminoAcidIdentity.py</c>, <c>hmmerAligner.py</c>): hit vetting, one hit per marker and gene,
/// the Pfam clan filter, merging of hits on adjacent genes and strain heterogeneity.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    // CheckM runs hmmsearch with -E 0.1 --domE 0.1 (markerGeneFinder.py) and vets the reported domain lines.
    private const double MarkerReportingEValue = 0.1;

    /// <summary>CheckM's default <c>--aai_strain</c>: two copies above this amino-acid identity are one strain.</summary>
    private const double DefaultAaiStrainThreshold = 0.9;

    /// <summary>One marker-gene copy found in a bin, after CheckM's hit processing.</summary>
    /// <param name="MarkerId">Marker identifier.</param>
    /// <param name="GeneIds">The gene carrying the hit; several (ascending gene number) when hits on adjacent genes were merged.</param>
    /// <param name="SequenceEValue">Full-sequence E-value of the best hit, at the precision of the hmmsearch table (2 digits).</param>
    /// <param name="SequenceScore">Full-sequence bit score, at the precision of the hmmsearch table (0.1 bit).</param>
    /// <param name="IndependentEValue">Independent E-value of the best domain.</param>
    /// <param name="DomainScore">Bit score of the best domain.</param>
    /// <param name="HmmFrom">First model position of the alignment (1-based; union over merged genes).</param>
    /// <param name="HmmTo">Last model position of the alignment.</param>
    /// <param name="AlignmentStart">First aligned residue (1-based; union over merged genes).</param>
    /// <param name="AlignmentEnd">Last aligned residue.</param>
    public sealed record MarkerGeneHit(
        string MarkerId, IReadOnlyList<string> GeneIds, double SequenceEValue, double SequenceScore,
        double IndependentEValue, double DomainScore, int HmmFrom, int HmmTo, int AlignmentStart, int AlignmentEnd);

    /// <summary>Pfam clan membership and nesting, as read from <c>Pfam-A.hmm.dat</c> (accessions without version).</summary>
    /// <param name="Clans">Accession to clan accession.</param>
    /// <param name="Nested">Accession to the accessions nested in it or containing it (<c>#=GF NE</c>).</param>
    public sealed record PfamClanInfo(
        IReadOnlyDictionary<string, string> Clans,
        IReadOnlyDictionary<string, IReadOnlySet<string>> Nested);

    /// <summary>Options of the gene-based marker search.</summary>
    /// <param name="PfamClans">Clan data enabling CheckM's "best hit per Pfam clan" filter; null = the filter is not applied.</param>
    /// <param name="MergeAdjacentGenes">Merge hits to one marker on consecutive genes of a scaffold (CheckM's default).</param>
    public sealed record MarkerDetectionOptions(PfamClanInfo? PfamClans = null, bool MergeAdjacentGenes = true);

    private static readonly MarkerDetectionOptions UnnamedOptions = new(MergeAdjacentGenes: false);

    /// <summary>
    /// Finds the marker-gene copies of a bin as CheckM does. Each profile is searched with
    /// <see cref="Plan7ProfileHmm.HmmSearch"/> (reporting E-value 0.1); a reported domain is a hit when its aligned
    /// part spans at least 30 % of the model (pseudogene correction) and it passes the profile's cutoff
    /// (sequence score ≥ <see cref="MarkerHmm.BitScoreThreshold"/> and domain score ≥ the domain value of that
    /// GA / TC / NC line; a caller-overridden threshold gates the sequence score only) or, without cutoffs,
    /// E-value ≤ 1e-10 and ≥ 70 % of the model. Scores and E-values are compared at the precision of the HMMER
    /// table CheckM reads. Then: one hit per (marker, gene); with <see cref="MarkerDetectionOptions.PfamClans"/>,
    /// overlapping hits on one gene to non-nested profiles of one clan keep only the best (supply the other clan
    /// members in <paramref name="markerHmms"/> to let them compete, as CheckM does); and hits to one marker on
    /// consecutive genes — names <c>scaffold_number</c>, as Prodigal writes them — are merged into one copy.
    /// </summary>
    /// <param name="genes">Gene (ORF) name and protein sequence; names must be unique. A trailing <c>*</c> is ignored when sequences are concatenated.</param>
    /// <param name="markerHmms">The marker profiles (calibrated).</param>
    /// <param name="options">Clan filter and merging; null = merging on, no clan data.</param>
    /// <returns>Marker id to its copies (an empty list for a marker without hits).</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    /// <exception cref="ArgumentException">A gene name is null or repeated.</exception>
    /// <exception cref="InvalidOperationException">A profile is not calibrated.</exception>
    public static IReadOnlyDictionary<string, IReadOnlyList<MarkerGeneHit>> FindMarkerGeneHits(
        IEnumerable<(string Name, string Sequence)> genes,
        IEnumerable<MarkerHmm> markerHmms,
        MarkerDetectionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(markerHmms);

        return SearchMarkers(NamedGenes(genes), markerHmms.ToList(), options ?? new MarkerDetectionOptions());
    }

    /// <summary>The copy number of every marker: the number of <see cref="FindMarkerGeneHits"/> entries.</summary>
    /// <param name="genes">Gene name and protein sequence.</param>
    /// <param name="markerHmms">The marker profiles.</param>
    /// <param name="options">Clan filter and merging.</param>
    /// <returns>Marker id to copy number.</returns>
    public static IReadOnlyDictionary<string, int> DetectMarkersInGenes(
        IEnumerable<(string Name, string Sequence)> genes,
        IEnumerable<MarkerHmm> markerHmms,
        MarkerDetectionOptions? options = null)
        => CountHits(FindMarkerGeneHits(genes, markerHmms, options));

    /// <summary>
    /// CheckM completeness, contamination and strain heterogeneity of a bin of named genes
    /// (<see cref="FindMarkerGeneHits"/> followed by the <c>genomeCheck</c> formula).
    /// </summary>
    /// <param name="genes">Gene name and protein sequence.</param>
    /// <param name="markerSets">The collocated marker sets.</param>
    /// <param name="markerHmms">The marker profiles.</param>
    /// <param name="options">Clan filter and merging.</param>
    /// <param name="aaiStrainThreshold">Amino-acid identity above which two copies count as strain variation (CheckM 0.9).</param>
    /// <returns>The bin's quality.</returns>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinMarkerQuality EstimateBinQualityFromGenes(
        IEnumerable<(string Name, string Sequence)> genes,
        IEnumerable<MarkerSet> markerSets,
        IEnumerable<MarkerHmm> markerHmms,
        MarkerDetectionOptions? options = null,
        double aaiStrainThreshold = DefaultAaiStrainThreshold)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(markerSets);
        ArgumentNullException.ThrowIfNull(markerHmms);

        return EstimateFromSearch(NamedGenes(genes), markerSets.ToList(), markerHmms.ToList(),
            options ?? new MarkerDetectionOptions(), aaiStrainThreshold).Quality;
    }

    /// <summary>A bin's marker quality together with the marker copies it was computed from.</summary>
    /// <param name="Quality">As <see cref="EstimateBinQualityFromGenes"/>.</param>
    /// <param name="Hits">As <see cref="FindMarkerGeneHits"/>: marker id to its copies.</param>
    public sealed record BinGeneAssessment(
        BinMarkerQuality Quality,
        IReadOnlyDictionary<string, IReadOnlyList<MarkerGeneHit>> Hits);

    /// <summary>
    /// <see cref="EstimateBinQualityFromGenes"/> that also returns the marker copies of the same (single) search.
    /// </summary>
    /// <exception cref="ArgumentNullException">If an argument is null.</exception>
    public static BinGeneAssessment AssessBinFromGenes(
        IEnumerable<(string Name, string Sequence)> genes,
        IEnumerable<MarkerSet> markerSets,
        IEnumerable<MarkerHmm> markerHmms,
        MarkerDetectionOptions? options = null,
        double aaiStrainThreshold = DefaultAaiStrainThreshold)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(markerSets);
        ArgumentNullException.ThrowIfNull(markerHmms);

        var (quality, hits) = EstimateFromSearch(NamedGenes(genes), markerSets.ToList(), markerHmms.ToList(),
            options ?? new MarkerDetectionOptions(), aaiStrainThreshold);
        return new BinGeneAssessment(quality, hits);
    }

    /// <summary>
    /// Reads Pfam clan membership (<c>#=GF CL</c>) and nesting (<c>#=GF NE</c>) from <c>Pfam-A.hmm.dat</c>
    /// (CheckM <c>util/pfam.py</c>).
    /// </summary>
    /// <param name="pfamAHmmDat">Reader over the Stockholm-style annotation file.</param>
    /// <returns>The clan data.</returns>
    /// <exception cref="ArgumentNullException">If the reader is null.</exception>
    /// <exception cref="FormatException">A nesting line names an entry the file does not define.</exception>
    public static PfamClanInfo ParsePfamClans(TextReader pfamAHmmDat)
    {
        ArgumentNullException.ThrowIfNull(pfamAHmmDat);

        var idToAccession = new Dictionary<string, string>(StringComparer.Ordinal);
        var clans = new Dictionary<string, string>(StringComparer.Ordinal);
        var nestedIds = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        string id = "", accession = "";

        void Link(string from, string to)
        {
            if (!nestedIds.TryGetValue(from, out var list))
                nestedIds[from] = list = new List<string>();
            list.Add(to);
        }

        for (var line = pfamAHmmDat.ReadLine(); line is not null; line = pfamAHmmDat.ReadLine())
        {
            var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (fields.Length < 3 || fields[0] != "#=GF")
                continue;

            switch (fields[1])
            {
                case "ID": id = fields[2]; break;
                case "AC": accession = StripVersion(fields[2]); idToAccession[id] = accession; break;
                case "CL": clans[accession] = fields[2]; break;
                case "NE": Link(fields[2], id); Link(id, fields[2]); break;
            }
        }

        string Resolve(string name) => idToAccession.TryGetValue(name, out var a)
            ? a
            : throw new FormatException($"Nested Pfam entry '{name}' is not defined in the clan file.");

        var nested = new Dictionary<string, IReadOnlySet<string>>(StringComparer.Ordinal);
        foreach (var (key, names) in nestedIds)
            nested[Resolve(key)] = names.Select(Resolve).ToHashSet(StringComparer.Ordinal);

        return new PfamClanInfo(clans, nested);
    }

    /// <summary>
    /// CheckM's amino-acid identity of two equally long aligned marker sequences: leading and trailing columns with a gap
    /// in either sequence are ignored, columns gapped in both are skipped, and identity = 1 − mismatches / columns
    /// (0 when no column remains).
    /// </summary>
    /// <param name="alignedA">First aligned sequence ('-' = gap).</param>
    /// <param name="alignedB">Second aligned sequence.</param>
    /// <returns>Identity in [0, 1].</returns>
    /// <exception cref="ArgumentException">The sequences differ in length.</exception>
    public static double AminoAcidIdentity(string alignedA, string alignedB)
    {
        ArgumentNullException.ThrowIfNull(alignedA);
        ArgumentNullException.ThrowIfNull(alignedB);
        if (alignedA.Length != alignedB.Length)
            throw new ArgumentException("Aligned sequences must have the same length.", nameof(alignedB));

        bool Gap(int i) => alignedA[i] == '-' || alignedB[i] == '-';

        int start = 0;
        while (start < alignedA.Length && Gap(start))
            start++;

        int end = alignedA.Length;
        for (int i = alignedA.Length - 1; i > 0 && Gap(i); i--)
            end = i;

        int mismatches = 0, columns = 0;
        for (int i = start; i < end; i++)
        {
            if (alignedA[i] != alignedB[i])
            {
                mismatches++;
                columns++;
            }
            else if (alignedA[i] != '-')
            {
                columns++;
            }
        }

        return columns == 0 ? 0.0 : 1.0 - (double)mismatches / columns;
    }

    /// <summary>
    /// CheckM strain heterogeneity: over all pairs of copies of every multi-copy marker, the percentage whose
    /// <see cref="AminoAcidIdentity"/> exceeds <paramref name="aaiStrainThreshold"/>; 0 without any pair.
    /// </summary>
    /// <param name="alignedCopies">For each marker, the aligned sequences (model columns) of its copies.</param>
    /// <param name="aaiStrainThreshold">CheckM's <c>--aai_strain</c> (0.9).</param>
    /// <returns>Strain heterogeneity in %.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="alignedCopies"/> is null.</exception>
    public static double CalculateStrainHeterogeneity(
        IEnumerable<IReadOnlyList<string>> alignedCopies,
        double aaiStrainThreshold = DefaultAaiStrainThreshold)
    {
        ArgumentNullException.ThrowIfNull(alignedCopies);

        long pairs = 0, strainPairs = 0;
        foreach (var copies in alignedCopies)
        {
            for (int i = 0; i < copies.Count; i++)
            {
                for (int j = i + 1; j < copies.Count; j++)
                {
                    pairs++;
                    if (AminoAcidIdentity(copies[i], copies[j]) > aaiStrainThreshold)
                        strainPairs++;
                }
            }
        }

        return pairs == 0 ? 0.0 : 100.0 * strainPairs / pairs;
    }

    private static List<(string Name, string Sequence)> UnnamedGenes(IEnumerable<string> proteins)
        => proteins.Where(p => !string.IsNullOrEmpty(p))
            .Select((p, i) => (Name: i.ToString(CultureInfo.InvariantCulture), Sequence: p))
            .ToList();

    private static List<(string Name, string Sequence)> NamedGenes(IEnumerable<(string Name, string Sequence)> genes)
    {
        var result = new List<(string Name, string Sequence)>();
        var names = new HashSet<string>(StringComparer.Ordinal);
        foreach (var (name, sequence) in genes)
        {
            if (name is null || !names.Add(name))
                throw new ArgumentException("Gene names must be non-null and unique.", nameof(genes));
            if (!string.IsNullOrEmpty(sequence))
                result.Add((name, sequence));
        }

        return result;
    }

    private static IReadOnlyDictionary<string, int> CountHits(
        IReadOnlyDictionary<string, IReadOnlyList<MarkerGeneHit>> hits)
        => hits.ToDictionary(h => h.Key, h => h.Value.Count, StringComparer.Ordinal);

    // The value HMMER prints in its tables ("%6.1f" scores, "%9.2g" E-values), which is what CheckM compares.
    private static double TableScore(double score)
        => double.Parse(score.ToString("F1", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    private static double TableEValue(double eValue)
        => double.Parse(eValue.ToString("E1", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    private static IReadOnlyDictionary<string, IReadOnlyList<MarkerGeneHit>> SearchMarkers(
        IReadOnlyList<(string Name, string Sequence)> genes,
        IReadOnlyList<MarkerHmm> markers,
        MarkerDetectionOptions options)
    {
        // addHit: per marker, one hit (the best domain) per gene.
        var found = new Dictionary<string, List<MarkerGeneHit>>(StringComparer.Ordinal);
        var order = new List<string>();
        foreach (var marker in markers)
        {
            if (!found.TryGetValue(marker.MarkerId, out var list))
            {
                found[marker.MarkerId] = list = new List<MarkerGeneHit>();
                order.Add(marker.MarkerId);
            }

            if (genes.Count == 0)
                continue;

            var search = marker.Hmm.HmmSearch(genes,
                new Plan7ProfileHmm.HmmSearchOptions(E: MarkerReportingEValue, DomE: MarkerReportingEValue));
            foreach (var hit in search.Hits)
            {
                foreach (var domain in hit.Domains.Where(d => d.Reported))
                {
                    var candidate = new MarkerGeneHit(
                        marker.MarkerId, [hit.Name], TableEValue(hit.EValue), TableScore(hit.Hit.BitScore),
                        TableEValue(domain.IndependentEValue), TableScore(domain.Hit.Envelope.BitScore),
                        domain.Hit.HmmFrom, domain.Hit.HmmTo, domain.Hit.AlignmentStart, domain.Hit.AlignmentEnd);
                    if (!PassesMarkerTest(marker, candidate))
                        continue;

                    int previous = list.FindIndex(h => h.GeneIds[0] == hit.Name);
                    if (previous < 0)
                    {
                        list.Add(candidate);
                    }
                    else if (list[previous].DomainScore < candidate.DomainScore)
                    {
                        list.RemoveAt(previous);
                        list.Add(candidate);
                    }
                }
            }
        }

        if (options.PfamClans is { } clans)
            found = FilterHitsFromSameClan(order, found, clans);

        return order.ToDictionary(
            id => id,
            id => options.MergeAdjacentGenes
                ? MergeAdjacentGeneHits(found[id])
                : (IReadOnlyList<MarkerGeneHit>)found[id],
            StringComparer.Ordinal);
    }

    // resultsParser.py vetHit.
    private static bool PassesMarkerTest(MarkerHmm marker, MarkerGeneHit hit)
    {
        // CheckM measures the aligned length as ali_to − ali_from.
        double coverage = (double)(hit.AlignmentEnd - hit.AlignmentStart) / marker.Hmm.Length;
        if (coverage < MarkerMinPseudogeneCoverage)
            return false;

        double threshold = marker.BitScoreThreshold;
        if (double.IsNaN(threshold))
            return hit.SequenceEValue <= MarkerMaxEValue && coverage >= MarkerMinCoverage;

        return threshold <= hit.SequenceScore && DomainCutoff(marker.Hmm, threshold) <= hit.DomainScore;
    }

    // util/pfam.py filterHitsFromSameClan.
    private static Dictionary<string, List<MarkerGeneHit>> FilterHitsFromSameClan(
        IReadOnlyList<string> order, Dictionary<string, List<MarkerGeneHit>> found, PfamClanInfo pfam)
    {
        var filtered = order.ToDictionary(id => id, _ => new List<MarkerGeneHit>(), StringComparer.Ordinal);
        var perGene = new Dictionary<string, List<MarkerGeneHit>>(StringComparer.Ordinal);
        foreach (var id in order)
        {
            if (!id.StartsWith("PF", StringComparison.Ordinal))
            {
                filtered[id].AddRange(found[id]);
                continue;
            }

            foreach (var hit in found[id])
            {
                if (!perGene.TryGetValue(hit.GeneIds[0], out var list))
                    perGene[hit.GeneIds[0]] = list = new List<MarkerGeneHit>();
                list.Add(hit);
            }
        }

        foreach (var geneHits in perGene.Values)
        {
            var hits = geneHits.OrderBy(h => h.SequenceEValue).ThenBy(h => h.IndependentEValue).ToList();
            var removed = new bool[hits.Count];
            for (int i = 0; i < hits.Count; i++)
            {
                if (removed[i])
                    continue;

                string accessionI = StripVersion(hits[i].MarkerId);
                if (!pfam.Clans.TryGetValue(accessionI, out var clan))
                    continue;

                for (int j = i + 1; j < hits.Count; j++)
                {
                    if (removed[j])
                        continue;

                    string accessionJ = StripVersion(hits[j].MarkerId);
                    if (!pfam.Clans.TryGetValue(accessionJ, out var other) || other != clan)
                        continue;

                    int startI = hits[i].AlignmentStart, endI = hits[i].AlignmentEnd;
                    int startJ = hits[j].AlignmentStart, endJ = hits[j].AlignmentEnd;
                    bool overlap = (startI <= startJ && endI > startJ) || (startJ <= startI && endJ > startI);
                    if (overlap && !(pfam.Nested.TryGetValue(accessionI, out var nested) && nested.Contains(accessionJ)))
                        removed[j] = true;
                }
            }

            for (int i = 0; i < hits.Count; i++)
            {
                if (!removed[i])
                    filtered[hits[i].MarkerId].Add(hits[i]);
            }
        }

        return filtered;
    }

    private static string StripVersion(string accession)
    {
        int dot = accession.LastIndexOf('.');
        return dot < 0 ? accession : accession[..dot];
    }

    // resultsParser.py identifyAdjacentMarkerGenes / _combineHits.
    private static IReadOnlyList<MarkerGeneHit> MergeAdjacentGeneHits(List<MarkerGeneHit> hits)
    {
        var scaffolds = new SortedDictionary<string, List<(int Number, MarkerGeneHit Hit)>>(StringComparer.Ordinal);
        var unparsed = new List<MarkerGeneHit>();
        foreach (var hit in hits)
        {
            string gene = hit.GeneIds[0];
            int separator = gene.LastIndexOf('_');
            if (separator < 0 || !int.TryParse(gene.AsSpan(separator + 1), NumberStyles.AllowLeadingSign,
                    CultureInfo.InvariantCulture, out int number))
            {
                unparsed.Add(hit); // not Prodigal-style: the correction is not possible
                continue;
            }

            string scaffold = gene[..separator];
            if (!scaffolds.TryGetValue(scaffold, out var list))
                scaffolds[scaffold] = list = new List<(int, MarkerGeneHit)>();
            list.Add((number, hit));
        }

        var merged = new List<MarkerGeneHit>();
        foreach (var scaffoldHits in scaffolds.Values)
        {
            var sorted = scaffoldHits.OrderBy(h => h.Number).ToList();
            var run = new List<MarkerGeneHit> { sorted[0].Hit };
            for (int i = 1; i < sorted.Count; i++)
            {
                if (sorted[i].Number != sorted[i - 1].Number + 1L)
                {
                    merged.Add(CombineHits(run));
                    run = new List<MarkerGeneHit>();
                }

                run.Add(sorted[i].Hit);
            }

            merged.Add(CombineHits(run));
        }

        merged.AddRange(unparsed);
        return merged;
    }

    private static MarkerGeneHit CombineHits(IReadOnlyList<MarkerGeneHit> run)
    {
        if (run.Count == 1)
            return run[0];

        var best = run.OrderBy(h => h.SequenceEValue).ThenByDescending(h => h.SequenceScore).First();
        return best with
        {
            GeneIds = run.SelectMany(h => h.GeneIds).ToList(),
            HmmFrom = run.Min(h => h.HmmFrom),
            HmmTo = run.Max(h => h.HmmTo),
            AlignmentStart = run.Min(h => h.AlignmentStart),
            AlignmentEnd = run.Max(h => h.AlignmentEnd),
        };
    }

    private static (BinMarkerQuality Quality, IReadOnlyDictionary<string, IReadOnlyList<MarkerGeneHit>> Hits) EstimateFromSearch(
        IReadOnlyList<(string Name, string Sequence)> genes,
        IReadOnlyList<MarkerSet> markerSets,
        IReadOnlyList<MarkerHmm> markers,
        MarkerDetectionOptions options,
        double aaiStrainThreshold)
    {
        var hits = SearchMarkers(genes, markers, options);
        var quality = EstimateBinQualityFromMarkerCounts(markerSets, CountHits(hits));

        // hmmerAligner.py: every copy of a multi-copy marker of the marker set is aligned to the profile (merged genes
        // concatenated) and masked to the model columns.
        var inSets = markerSets.SelectMany(s => s.MarkerIds ?? []).ToHashSet(StringComparer.Ordinal);
        var sequences = genes.ToDictionary(g => g.Name, g => g.Sequence, StringComparer.Ordinal);
        var aligned = new List<IReadOnlyList<string>>();
        foreach (var (id, copies) in hits)
        {
            if (copies.Count < 2 || !inSets.Contains(id))
                continue;

            var hmm = markers.First(m => m.MarkerId == id).Hmm;
            aligned.Add(copies
                .Select(copy => AlignToModel(hmm, copy.GeneIds.Count == 1
                    ? sequences[copy.GeneIds[0]]
                    : string.Concat(copy.GeneIds.Select(g => sequences[g].TrimEnd('*')))))
                .ToList());
        }

        return (quality with { StrainHeterogeneity = CalculateStrainHeterogeneity(aligned, aaiStrainThreshold) }, hits);
    }

    // The model (match) columns of a sequence's alignment: the optimal-accuracy alignment of its best-scoring domain.
    private static string AlignToModel(Plan7ProfileHmm hmm, string sequence)
    {
        var columns = new char[hmm.Length];
        Array.Fill(columns, '-');
        var domain = hmm.SearchSequence(sequence)?.Domains.MaxBy(d => d.Envelope.BitScore);
        if (domain is null)
            return new string(columns);

        int column = domain.HmmFrom - 1, residue = 0;
        foreach (char state in domain.StatePath)
        {
            char symbol = domain.AlignedTarget[residue++];
            if (state == 'M')
                columns[column++] = symbol;
            else if (state == 'D')
                column++;
        }

        return new string(columns);
    }
}
