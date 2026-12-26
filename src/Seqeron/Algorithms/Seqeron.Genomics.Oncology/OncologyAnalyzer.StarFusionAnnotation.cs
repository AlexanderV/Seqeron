using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// The annotations of a fusion (<c>annots</c> column of STAR-Fusion): port of <c>FusionAnnotator</c> (commit 99f0118, the submodule of STAR-Fusion b200123) with the lookup tables that <c>build_fusion_annot_db_index.pl</c> and
/// <c>index_blast_pairs.pl</c> of the ctat-genome-lib-builder (c1efb86) make. Both are distributed under the BSD 3-clause licence (Broad Institute).
/// </content>
public static partial class OncologyAnalyzer
{
    #region STAR-Fusion: annotation of fusions (ONCO-FUSION-001)

    /// <summary><c>--max_neighbor_dist</c> of FusionAnnotator: genes at most this many bases apart are neighbours.</summary>
    public const int DefaultFusionNeighborDistance = 100_000;

    /// <summary><c>min_pct_overlap</c> of <c>index_blast_pairs.pl</c>: a pair of genes counts as similar when the alignment covers at least this percentage of one of them.</summary>
    public const double DefaultBlastPairMinPctOverlap = 25;

    /// <summary>What FusionAnnotator knows about genes and fusions, made by <see cref="BuildFusionAnnotationLibrary"/>: gene positions, library annotations, similar genes.</summary>
    public sealed class FusionAnnotationLibrary
    {
        private readonly Dictionary<string, StarGeneSpan> _spans = new(StringComparer.Ordinal);
        private readonly Dictionary<string, string> _simple = new(StringComparer.Ordinal), _complex = new(StringComparer.Ordinal), _blastPairs = new(StringComparer.Ordinal);

        internal FusionAnnotationLibrary(FusionGeneAnnotation? annotation, IEnumerable<string> keyPairLines, IEnumerable<string> blastPairLines, double minPctOverlap)
        {
            foreach (StarGeneSpan gene in annotation is null ? [] : GetStarGeneSpans(annotation))
            {
                _spans[gene.Symbol] = gene;
            }

            foreach (string raw in keyPairLines)
            {
                string[] x = CheckLine(raw, nameof(keyPairLines)).Split('\t');
                Store(_simple, x[0], x.ElementAtOrDefault(1));
                Store(_complex, x[0], x.ElementAtOrDefault(2));
            }

            ReadBlastPairs(blastPairLines, minPctOverlap);

            // "." does not replace what an earlier line stored, an empty column does
            static void Store(Dictionary<string, string> table, string key, string? value)
            {
                if (value != ".")
                {
                    table[key] = value ?? string.Empty;
                }
            }
        }

        /// <summary>The simple annotation of a gene (<c>BCR</c>) or fusion (<c>BCR--ABL1</c>), as in the second column of the library; <see langword="null"/> when there is none.</summary>
        public string? GetSimpleAnnotation(string key) => Find(_simple, key);

        /// <summary>The JSON text in the third column of the library; <see langword="null"/> when there is none. FusionAnnotator prints it only with <c>--full</c>, which STAR-Fusion does not use.</summary>
        public string? GetComplexAnnotation(string key) => Find(_complex, key);

        /// <summary>The text that <c>blast_pairs.idx</c> holds for two genes, <c>{A|B|pID:98.20|E:0.0}</c>, in either order; <see langword="null"/> when they are not similar.</summary>
        public string? GetBlastPair(string geneA, string geneB) => Find(_blastPairs, geneA + "--" + geneB);

        /// <summary>Whether two genes are listed as similar; for <see cref="FusionFilterOptions.ArePartnersParalogs"/> and <see cref="StarFusionPredictOptions.AreGenesSimilar"/>.</summary>
        public bool AreGenesSimilar(string geneA, string geneB) => GetBlastPair(geneA, geneB) is not null;

        internal StarGeneSpan? FindSpan(string gene) => _spans.GetValueOrDefault(gene);

        // The scripts test every value for truth: "" and "0" are none.
        private static string? Find(Dictionary<string, string> table, string key) => table.GetValueOrDefault(key) is { } value && value is not ("" or "0") ? value : null;

        private static string CheckLine(string? line, string parameter) => (line ?? throw new ArgumentException("A line is null.", parameter)).TrimEnd('\r');

        private void ReadBlastPairs(IEnumerable<string> blastPairLines, double minPctOverlap)
        {
            int[]? columns = null;
            foreach (string raw in blastPairLines)
            {
                string[] x = CheckLine(raw, nameof(blastPairLines)).Split('\t');
                if (columns is null)
                {
                    columns = Array.ConvertAll(["#query_gene_acc", "target_gene_acc", "avg_per_id", "min_Evalue", "pct_query_len", "pct_target_len"], name => Array.IndexOf(x, name));
                    if (columns.Contains(-1))
                    {
                        throw new FormatException("The header of the BLAST pairs has no columns #query_gene_acc, target_gene_acc, avg_per_id, min_Evalue, pct_query_len and pct_target_len.");
                    }

                    continue;
                }

                if (x.Length <= columns.Max())
                {
                    throw new FormatException($"A line of the BLAST pairs has {x.Length} columns only: '{raw}'.");
                }

                string[] row = Array.ConvertAll(columns, c => x[c]);
                if (Math.Max(Percentage(row[4]), Percentage(row[5])) >= minPctOverlap)
                {
                    _blastPairs[row[0] + "--" + row[1]] = _blastPairs[row[1] + "--" + row[0]] = $"{{{row[0]}|{row[1]}|pID:{row[2]}|E:{row[3]}}}";
                }
            }

            static double Percentage(string text) => double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out double value) ? value : throw new FormatException($"'{text}' in the BLAST pairs is not a number.");
        }
    }

    /// <summary>A gene of <c>ref_annot.gtf.gene_spans</c>.</summary>
    internal sealed record StarGeneSpan(string Symbol, string GeneId, GeneSpan Span, bool Forward);

    /// <summary><c>gtf_to_gene_spans.pl</c>: one identifier on several contigs or strands is one gene with all coordinates and the contig and strand of the last exon record.</summary>
    private static IEnumerable<StarGeneSpan> GetStarGeneSpans(FusionGeneAnnotation annotation) => annotation.Genes.GroupBy(StarGeneKey, StringComparer.Ordinal).Select(gene =>
    {
        FusionGene last = gene.MaxBy(g => g.LastExonRecord)!;
        return new StarGeneSpan(StarGeneSymbol(gene.First()), gene.First().GeneId, new GeneSpan(last.Chromosome, gene.Min(g => g.Start), gene.Max(g => g.End)), last.OnForwardStrand);
    });

    /// <summary>Collects what <see cref="AnnotateFusion"/> looks up: <c>fusion_annot_lib.idx</c> and <c>blast_pairs.idx</c> of the CTAT genome library. Every part is optional.</summary>
    /// <param name="annotation">Gene models, for the distances (<see cref="BuildFusionGeneAnnotation"/>). A symbol used by several genes has the position of the last one in the annotation (in the original of a random one).</param>
    /// <param name="keyPairLines">
    /// Lines of <c>fusion_annot_lib.gz</c> (e.g. CTAT_HumanFusionLib, which the caller supplies): gene or <c>GeneA--GeneB</c>, tab, simple annotation, tab, annotation as JSON; <c>.</c> stands for "none", the third column may be missing. The last line with a key counts.
    /// </param>
    /// <param name="blastPairLines">Lines of <c>blast_pairs.dat.gz</c> with their header.</param>
    /// <param name="minPctOverlap">Pairs whose alignment covers less than this percentage of both genes are left out.</param>
    /// <exception cref="ArgumentException">A line is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minPctOverlap"/> is negative or NaN.</exception>
    /// <exception cref="FormatException">The BLAST pairs lack a column, or a percentage is no number.</exception>
    public static FusionAnnotationLibrary BuildFusionAnnotationLibrary(
        FusionGeneAnnotation? annotation, IEnumerable<string>? keyPairLines = null, IEnumerable<string>? blastPairLines = null, double minPctOverlap = DefaultBlastPairMinPctOverlap) => minPctOverlap >= 0
            ? new(annotation, keyPairLines ?? [], blastPairLines ?? [], minPctOverlap)
            : throw new ArgumentOutOfRangeException(nameof(minPctOverlap), minPctOverlap, "The percentage must be a number of at least 0.");

    /// <summary>
    /// The <c>annots</c> column of a fusion as FusionAnnotator writes it: the library annotations of both genes, <c>SELFIE</c> (a gene with itself), the library annotation of the pair, its position and its sequence similarity, joined by semicolons.
    /// For <see cref="FusionFilterOptions.FusionAnnotator"/>.
    /// </summary>
    /// <remarks>
    /// <list type="bullet">
    /// <item><description><c>INTERCHROMOSOMAL[chr9--chr22]</c>, or <c>INTRACHROMOSOMAL[chr17:4.73Mb]</c> with the distance between the facing ends of the genes (for overlapping genes the length of the overlap).</description></item>
    /// <item><description>For a distance of 1 to <paramref name="maxNeighborDistance"/> bases also one of <c>NEIGHBORS_OVERLAP:+:-:[120]</c> (the genes overlap), <c>LOCAL_INVERSION:+:-:[5000]</c> (they lie on different strands),
    /// <c>LOCAL_REARRANGEMENT:+:[5000]</c> (gene A lies downstream of gene B, so the fusion is no read-through), <c>NEIGHBORS[5000]</c>. Genes that share exactly one base have the distance 0 and none of these, as in the original.</description></item>
    /// <item><description><c>BLASTPAIR:{A|B|pID:98.20|E:0.0}</c>.</description></item>
    /// <item><description>A partner may be a list, <c>GENE1,GENE2--GENE3</c>: every combination is annotated. Text before a <c>|</c> is ignored, and <c>::</c> separates the partners, too.</description></item>
    /// </list>
    /// A contig name with a colon is not cut off at the colon as in the original.
    /// </remarks>
    /// <param name="fusionName"><c>GeneA--GeneB</c>.</param>
    /// <param name="library">Lookup tables.</param>
    /// <param name="maxNeighborDistance"><c>--max_neighbor_dist</c>.</param>
    /// <param name="includeReciprocal"><c>--include_reciprocal</c>: annotate <c>GeneB--GeneA</c>, too; each part then begins with its name.</param>
    /// <returns>The annotations, <c>.</c> when there are none, <see langword="null"/> when the name has no two partners (the original leaves such a line without the column).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="fusionName"/> or <paramref name="library"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="maxNeighborDistance"/> is negative.</exception>
    public static string? AnnotateFusion(string fusionName, FusionAnnotationLibrary library, int maxNeighborDistance = DefaultFusionNeighborDistance, bool includeReciprocal = false)
    {
        ArgumentNullException.ThrowIfNull(fusionName);
        ArgumentNullException.ThrowIfNull(library);
        ArgumentOutOfRangeException.ThrowIfNegative(maxNeighborDistance);
        string[] genes = FusionNameSeparatorRegex().Split(fusionName[(fusionName.LastIndexOf('|') + 1)..]);
        if (genes.Length < 2 || genes[0] is "" or "0" || genes[1] is "" or "0")
        {
            return null;
        }

        string text = Annotate(genes[0], genes[1]);
        if (includeReciprocal)
        {
            string reciprocal = Annotate(genes[1], genes[0]);
            text = string.Join(";;", new[] { text.Length > 0 ? $"{genes[0]}--{genes[1]}:{text}" : "", reciprocal.Length > 0 ? $"(recip){genes[1]}--{genes[0]}:{reciprocal}" : "" }.Where(part => part.Length > 0));
        }

        return text.Length > 0 ? text : ".";

        string Annotate(string geneA, string geneB)
        {
            string[] listA = GeneList(geneA), listB = GeneList(geneB);
            var annotations = new List<string?>(listA.Concat(listB).Select(library.GetSimpleAnnotation));
            foreach ((string a, string b) in listA.SelectMany(a => listB.Select(b => (a, b))))
            {
                annotations.Add(a == b ? "SELFIE" : null);
                annotations.Add(library.GetSimpleAnnotation(a + "--" + b));
                annotations.AddRange(DescribeFusionDistance(library.FindSpan(a), library.FindSpan(b), maxNeighborDistance));
                annotations.Add(library.GetBlastPair(a, b) is { } pair ? "BLASTPAIR:" + pair : null);
            }

            return string.Join(';', annotations.Where(x => x is not null));
        }

        // split /,/ drops empty fields at the end only
        static string[] GeneList(string text) => text.TrimEnd(',') is { Length: > 0 } list ? list.Split(',') : [];
    }

    [GeneratedRegex("--|::", RegexOptions.CultureInvariant)]
    private static partial Regex FusionNameSeparatorRegex();

    /// <summary><c>get_distance_annotation</c>.</summary>
    private static IEnumerable<string> DescribeFusionDistance(StarGeneSpan? a, StarGeneSpan? b, int maxNeighborDistance)
    {
        if (a is null || b is null)
        {
            yield break;
        }

        (GeneSpan spanA, GeneSpan spanB) = (a.Span, b.Span);
        if (spanA.Chromosome != spanB.Chromosome)
        {
            yield return $"INTERCHROMOSOMAL[{spanA.Chromosome}--{spanB.Chromosome}]";
            yield break;
        }

        long[] ends = [spanA.Start, spanA.End, spanB.Start, spanB.End];
        Array.Sort(ends);
        long distance = ends[2] - ends[1];
        yield return $"INTRACHROMOSOMAL[{spanA.Chromosome}:{(distance / 1e6).ToString("F2", CultureInfo.InvariantCulture)}Mb]";
        if (distance <= 0 || distance > maxNeighborDistance)
        {
            yield break;
        }

        (char strandA, char strandB) = (a.Forward ? '+' : '-', b.Forward ? '+' : '-');
        bool isBehind = a.Forward ? spanB.Start < spanA.End : spanB.End > spanA.Start;
        if (spanA.Start < spanB.End && spanA.End > spanB.Start)
        {
            yield return $"NEIGHBORS_OVERLAP:{strandA}:{strandB}:[{distance}]";
        }
        else if (strandA != strandB)
        {
            yield return $"LOCAL_INVERSION:{strandA}:{strandB}:[{distance}]";
        }
        else
        {
            yield return isBehind ? $"LOCAL_REARRANGEMENT:{strandA}:[{distance}]" : $"NEIGHBORS[{distance}]";
        }
    }

    #endregion
}
