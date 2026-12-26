using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Antibiotic-resistance detection from sequencing reads (META-RESIST-001): ResFinder 4.7.3 with read input
/// (<c>run_resfinder.py -ifq</c>): each database is mapped with KMA (<see cref="KmaMapReads"/>), and the alignments of
/// KMA's consensus are read as <c>cgecore</c> 2.0.1 <c>CGEFinder.kma</c> does.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>An acquired resistance gene detected in sequencing reads.</summary>
    /// <param name="ResistanceGene">Name of the matched reference gene.</param>
    /// <param name="AntibioticClass">Antibiotic class (KMA database) of the gene.</param>
    /// <param name="PercentIdentity">KMA template identity (0–1), from the two printed decimals.</param>
    /// <param name="Coverage">KMA template coverage (0–1; above 1 when the consensus has insertions).</param>
    public sealed record ReadResistanceHit(
        string ResistanceGene, string AntibioticClass, double PercentIdentity, double Coverage)
    {
        /// <summary>Identifier of the reference database entry.</summary>
        public string ReferenceId { get; init; } = string.Empty;

        /// <summary>Mean read depth over the gene.</summary>
        public double Depth { get; init; }

        /// <summary>Gene length.</summary>
        public int ReferenceLength { get; init; }

        /// <summary>1-based start of the alignment on the gene.</summary>
        public int ReferenceStart { get; init; }

        /// <summary>ResFinder's <c>ref_end_pos</c> for read input: one past the last aligned column.</summary>
        public int ReferenceEnd { get; init; }

        /// <summary>Alignment columns.</summary>
        public int AlignmentLength { get; init; }

        /// <summary>Gap columns.</summary>
        public int Gaps { get; init; }

        /// <summary>The line of KMA's result for the gene, with the whole alignment.</summary>
        public KmaHit? Mapping { get; init; }
    }

    // ResFinder --nanopore passes "-ont -md 5".
    private static KmaOptions ResFinderKma(KmaOptions options)
        => options.Nanopore && options.MinimumDepth is null ? options with { MinimumDepth = 5 } : options;

    // CGEFinder.kma: the .res values (two decimals) and the alignment without the query's end gaps.
    private sealed record KmaFinderHit(
        string Key, KmaHit Mapping, double Identity, double Coverage, double Depth, int Start, int End, string Subject,
        string Query, bool Excluded);

    private static List<KmaFinderHit> KmaFinder(IReadOnlyList<KmaHit> hits, double identity, double coverage)
    {
        var names = new Dictionary<string, int>(StringComparer.Ordinal);
        var results = new List<KmaFinderHit>();
        foreach (var hit in hits)
        {
            string name = hit.Template.Trim();
            int count = names.GetValueOrDefault(name) + 1;
            names[name] = count;
            string key = count == 1 ? name : $"{name}_{count.ToString(CultureInfo.InvariantCulture)}";

            int start = 0;
            while (start < hit.AlignedQuery.Length && hit.AlignedQuery[start] == '-')
                start++;
            int end = hit.AlignedQuery.TrimEnd('-').Length;
            double percentIdentity = Printed(hit.TemplateIdentity), percentCoverage = Printed(hit.TemplateCoverage);
            results.Add(new KmaFinderHit(key, hit, percentIdentity, percentCoverage, Printed(hit.Depth), start, end,
                hit.AlignedTemplate[start..end], hit.AlignedQuery[start..end],
                percentCoverage < coverage * 100 || percentIdentity < identity * 100));
        }

        return results;

        static double Printed(double value)
            => double.Parse(value.ToString("F2", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
    }

    /// <summary>
    /// Detects acquired antibiotic-resistance genes in sequencing reads with the ResFinder method: every antibiotic
    /// class of <paramref name="referenceGenes"/> is one KMA database (ResFinder's <c>&lt;class&gt;.fsa</c> files);
    /// genes whose template coverage and identity reach the thresholds are reported.
    /// </summary>
    /// <param name="reads">Single-end reads, or the first reads of the pairs.</param>
    /// <param name="mates">The second reads of the pairs; null for single-end input.</param>
    /// <param name="referenceGenes">Resistance genes (id = FASTA header, sequence, gene name, class), database by
    /// database and in file order.</param>
    /// <param name="identityThreshold">Minimum template identity (0–1; ResFinder <c>-t</c>).</param>
    /// <param name="coverageThreshold">Minimum template coverage (0–1; ResFinder <c>-l</c>).</param>
    /// <param name="options">KMA settings.</param>
    /// <returns>Hits in database order, within a database in template order. A header found in several databases is
    /// reported once, and one excluded in any database is not reported (ResFinder keys both by the header).</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="reads"/> or <paramref name="referenceGenes"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1].</exception>
    public static IReadOnlyList<ReadResistanceHit> FindAntibioticResistanceGenesInReads(
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates,
        IEnumerable<(string GeneId, string Sequence, string Name, string AntibioticClass)> referenceGenes,
        double identityThreshold = DefaultResistanceIdentityThreshold,
        double coverageThreshold = DefaultResistanceCoverageThreshold,
        KmaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(referenceGenes);
        if (!(identityThreshold >= 0.0 && identityThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(identityThreshold), identityThreshold, "Identity threshold must be in [0, 1].");
        if (!(coverageThreshold >= 0.0 && coverageThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(coverageThreshold), coverageThreshold, "Coverage threshold must be in [0, 1].");

        var first = reads.ToList();
        var second = mates?.ToList();
        options = ResFinderKma(options ?? new KmaOptions());
        var found = new List<(ReadResistanceHit Hit, string Key)>();
        var excluded = new HashSet<string>(StringComparer.Ordinal);
        foreach (var database in referenceGenes.Where(r => !string.IsNullOrEmpty(r.Sequence)).GroupBy(r => r.AntibioticClass))
        {
            var genes = database.ToList();
            var mapped = KmaMapReads(genes.Select(g => (g.GeneId, g.Sequence)), first, second, options);
            foreach (var hit in KmaFinder(mapped, identityThreshold, coverageThreshold))
            {
                if (hit.Excluded)
                {
                    excluded.Add(hit.Key);
                    continue;
                }

                var gene = genes.First(g => g.GeneId.TrimEnd() == hit.Mapping.Template);
                found.Add((new ReadResistanceHit(gene.Name, gene.AntibioticClass, hit.Identity / 100, hit.Coverage / 100)
                {
                    ReferenceId = gene.GeneId,
                    Depth = hit.Depth,
                    ReferenceLength = hit.Mapping.TemplateLength,
                    ReferenceStart = hit.Start + 1,
                    ReferenceEnd = hit.End + 1,
                    AlignmentLength = hit.End - hit.Start,
                    Gaps = hit.Subject.Count(c => c == '-') + hit.Query.Count(c => c == '-'),
                    Mapping = hit.Mapping,
                }, hit.Key));
            }
        }

        return found.Where(f => !excluded.Contains(f.Key)).DistinctBy(f => f.Hit.ReferenceId).Select(f => f.Hit).ToList();
    }

    /// <summary>
    /// Detects chromosomal point mutations conferring antibiotic resistance in sequencing reads with ResFinder's
    /// PointFinder method (<c>run_resfinder.py --point -ifq</c>): the species database is mapped with KMA and the
    /// mutations are read from the alignment of each gene's consensus.
    /// </summary>
    /// <remarks>
    /// <para>As ResFinder 4.7.3 does for reads: a hit is excluded below 1 % template coverage or below the identity
    /// threshold (the coverage threshold is not applied); the text files still list an excluded hit's mutations; and a
    /// gene whose database name is not part of a template name (the <c>…-promoter-size-Nbp</c> genes) gets a second
    /// entry "No hit found"; RNA genes get the protein table layout in the text files (the gene is looked up by its whole
    /// template name). <see cref="PointFinderOptions.CorrectReferenceDefects"/> applies the coverage threshold,
    /// reports excluded hits with the reason instead, drops the false "No hit found" entry and also corrects the
    /// KMA defects (<see cref="KmaOptions.CorrectReferenceDefects"/>). With <see cref="PointFinderOptions.Genes"/>
    /// ResFinder stops (<c>KeyError</c>); here the listed genes' results are returned.</para>
    /// <para><see cref="PointFinderRegion.ContigId"/> is "NA" and the query positions are 0, as there is no contig.</para>
    /// </remarks>
    /// <param name="reads">Single-end reads, or the first reads of the pairs.</param>
    /// <param name="mates">The second reads of the pairs; null for single-end input.</param>
    /// <param name="database">Species database (<see cref="PointFinderDatabase.Parse"/>).</param>
    /// <param name="options">Thresholds and switches; null for ResFinder's defaults.</param>
    /// <param name="kmaTemplates">The records of the species' KMA index in index order. Null: the database's genes in
    /// file-name order. To reproduce an index built by the database's <c>INSTALL.py</c> (all <c>*.fsa</c> of the species
    /// directory, the combined <c>&lt;species&gt;.fsa</c> included), pass those records in file-name order.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="reads"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1].</exception>
    /// <exception cref="ArgumentException">If <see cref="PointFinderOptions.Genes"/> names a gene the database lacks.</exception>
    /// <exception cref="InvalidOperationException">If an alignment's indels cannot be named (ResFinder stops too).</exception>
    public static PointFinderResult FindPointMutationsInReads(
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates,
        PointFinderDatabase database,
        PointFinderOptions? options = null,
        IEnumerable<(string Name, string Sequence)>? kmaTemplates = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(database);
        options ??= new PointFinderOptions();
        if (!(options.IdentityThreshold >= 0.0 && options.IdentityThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), options.IdentityThreshold, "Identity threshold must be in [0, 1].");
        if (!(options.CoverageThreshold >= 0.0 && options.CoverageThreshold <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(options), options.CoverageThreshold, "Coverage threshold must be in [0, 1].");

        var requested = options.Genes?.Distinct(StringComparer.Ordinal).ToList() ?? database.Genes.ToList();
        var unknownGene = requested.FirstOrDefault(g => !database.References.ContainsKey(g));
        if (unknownGene is not null)
            throw new ArgumentException($"Gene '{unknownGene}' is not in the database.", nameof(options));

        var templates = kmaTemplates
            ?? database.Genes.Distinct(StringComparer.Ordinal)
                .OrderBy(g => g + ".fsa", StringComparer.Ordinal)
                .SelectMany(g => database.References[g]);
        var mapped = KmaMapReads(templates, reads, mates,
            ResFinderKma(new KmaOptions { CorrectReferenceDefects = options.CorrectReferenceDefects, Nanopore = options.Nanopore }));
        // ResFinder asks for 1 % coverage here and sorts on coverage no further.
        var hits = KmaFinder(mapped, options.IdentityThreshold, 0.01);
        // rename_promoter_results (KMA): a template named exactly "x-promoter-size-Nbp" is re-keyed and moves last.
        hits = [.. hits.Where(h => PointFinderPhenotypeTable.RenamePromoterGene(h.Key) == h.Key),
            .. hits.Where(h => PointFinderPhenotypeTable.RenamePromoterGene(h.Key) != h.Key)];
        var selected = options.Genes is null
            ? hits
            : hits.Where(h => requested.Contains(h.Key.Split('_')[0]) || requested.Any(g => PointFinderPhenotypeTable.RenamePromoterGene(g) == h.Key.Split('_')[0])).ToList();

        var caller = new PointMismatchCaller(database, options.IgnoreIndels, options.IgnoreStopCodons);
        var report = new PointFinderReport(database, options, requested, "kma")
        {
            RnaByWholeName = !options.CorrectReferenceDefects,
        };
        var collector = new PointFinderCollector(database, options);
        var noContig = new List<(string ContigId, string Sequence)> { ("NA", string.Empty) };

        foreach (var hit in selected)
        {
            string key = PointFinderPhenotypeTable.RenamePromoterGene(hit.Key);
            string name = PointFinderPhenotypeTable.RenamePromoterGene(key.Split('_')[0]);
            var pointHit = new PointFinderHit(
                new ResistanceHsp
                {
                    SubjectStart = hit.Start + 1,
                    SubjectEnd = hit.End + 1,
                    Length = hit.End - hit.Start,
                    AlignedSubject = hit.Subject,
                    AlignedQuery = hit.Query,
                },
                hit.Mapping.Template.Trim(), hit.Mapping.TemplateLength)
            {
                PercentIdentity = hit.Identity,
                PercentCoverage = hit.Coverage,
                Depth = hit.Depth,
            };
            pointHit.Mismatches = caller.Find(key, pointHit.Hsp.SubjectStart, hit.Subject, hit.Query);

            bool covered = !options.CorrectReferenceDefects || hit.Coverage >= options.CoverageThreshold * 100;
            if (options.CorrectReferenceDefects && (hit.Excluded || !covered))
            {
                report.Excluded(name, $"Gene found with identity, {PyFloat(hit.Identity / 100)}, and coverage, " +
                                      $"{PyFloat(hit.Coverage / 100)}, below the minimum thresholds: " +
                                      $"{PyFloat(options.IdentityThreshold)}, {PyFloat(options.CoverageThreshold)}");
                continue;
            }

            report.Gene(key, [pointHit], new PointFinderCombined(hit.Coverage / 100, 1.0, hit.Mapping.TemplateLength));
            if (!hit.Excluded)
                collector.Gene(name, [pointHit], noContig);
        }

        // The "excluded" entry of the result dictionary, then the genes without a template name.
        bool heading = options.Genes is null || options.CorrectReferenceDefects;
        if (heading && hits.Count > 0)
            report.Heading("excluded");
        string keys = "dict_keys([" + string.Join(", ", hits.Select(h => $"'{PointFinderPhenotypeTable.RenamePromoterGene(h.Key)}'")
            .Concat(hits.Count > 0 ? ["'excluded'"] : [])) + "])";
        foreach (var gene in requested.Distinct(StringComparer.Ordinal))
        {
            bool present = options.CorrectReferenceDefects
                ? hits.Any(h => PointFinderPhenotypeTable.RenamePromoterGene(h.Key.Split('_')[0]) == PointFinderPhenotypeTable.RenamePromoterGene(gene))
                : keys.Contains(gene, StringComparison.Ordinal);
            if (!present)
                report.Excluded(PointFinderPhenotypeTable.RenamePromoterGene(gene), "No hit found");
        }

        if (heading && hits.Count == 0)
            report.Heading("excluded");

        return new PointFinderResult(collector.Regions, collector.Variants, collector.Phenotypes(), report.Results, report.Table)
        {
            Features = collector.Features(),
        };
    }
}
