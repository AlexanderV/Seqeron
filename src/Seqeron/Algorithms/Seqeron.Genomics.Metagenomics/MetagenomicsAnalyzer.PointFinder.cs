using System.Globalization;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// Chromosomal point mutations conferring resistance (META-RESIST-001): PointFinder as run by ResFinder 4.7.3 with
/// BLAST on an assembly (<c>run_resfinder.py --point -ifa</c>); the read-input path is in
/// <see cref="FindPointMutationsInReads"/>.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>ResFinder 4 command-line default minimum identity (<c>-t</c>), which PointFinder inherits.</summary>
    public const double DefaultPointFinderIdentityThreshold = 0.80;

    /// <summary>ResFinder 4 command-line default minimum coverage (<c>-l</c>), which PointFinder inherits.</summary>
    public const double DefaultPointFinderCoverageThreshold = 0.60;

    /// <summary>Settings of <see cref="FindPointMutations"/>.</summary>
    public sealed record PointFinderOptions
    {
        /// <summary>Minimum identity (0–1) of a hit (<c>-t_p</c>).</summary>
        public double IdentityThreshold { get; init; } = DefaultPointFinderIdentityThreshold;

        /// <summary>Minimum coverage (0–1) of a reference by its combined hits (<c>-l_p</c>).</summary>
        public double CoverageThreshold { get; init; } = DefaultPointFinderCoverageThreshold;

        /// <summary><c>-u</c>: also report mutations that the database does not list.</summary>
        public bool IncludeUnknownMutations { get; init; }

        /// <summary><c>--ignore_indels</c>.</summary>
        public bool IgnoreIndels { get; init; }

        /// <summary><c>--ignore_stop_codons</c>: keep comparing after a premature stop codon.</summary>
        public bool IgnoreStopCodons { get; init; }

        /// <summary><c>-g</c>: search only these genes of the database. ResFinder 4.7.3 writes its two text files and
        /// then stops with <c>KeyError: 'excluded'</c> (no JSON, no phenotypes); here the full result is returned, and
        /// the text omits the "excluded" heading as ResFinder's does (its text also drops promoter genes, which are
        /// kept here).</summary>
        public IReadOnlyList<string>? Genes { get; init; }

        /// <summary>Species directory name printed in <see cref="PointFinderResult.Table"/>.</summary>
        public string Species { get; init; } = string.Empty;

        /// <summary>
        /// ResFinder 4.7.3 has three defects that change what it reports. Default false: the output is identical to
        /// ResFinder's. When true: (1) the drugs of a "stop codon" section of the table, and every drug and PMID of a
        /// legacy table, are listed by name (ResFinder joins the characters of the string: <c>R, i, f, a, m, p, i, c, i, n</c>,
        /// and for a mutation that is also known it appends the characters of ",&lt;drug&gt;" to the stored drug list for
        /// good); (2) a required
        /// mutation counts wherever the dependent one lies (ResFinder sees only the mutations of genes searched
        /// before it, in report order); (3) <see cref="Genes"/> keeps the "excluded" section.
        /// </summary>
        public bool CorrectReferenceDefects { get; init; }

        /// <summary><c>--nanopore</c>, read input only (<see cref="FindPointMutationsInReads"/>):
        /// see <see cref="KmaOptions.Nanopore"/>.</summary>
        public bool Nanopore { get; init; }
    }

    /// <summary>One alignment of a reference gene on a contig (ResFinder <c>seq_regions</c>).</summary>
    /// <param name="Gene">Gene of <c>genes.txt</c>.</param>
    /// <param name="ReferenceId">Header of the reference sequence.</param>
    /// <param name="ContigId">Contig carrying the hit.</param>
    /// <param name="PercentIdentity">BLAST identity, 0–100.</param>
    /// <param name="Coverage">(alignment columns − gap columns) / reference length, 0–100.</param>
    /// <param name="AlignmentLength">Alignment columns.</param>
    /// <param name="ReferenceLength">Reference length.</param>
    /// <param name="ReferenceStart">1-based start on the reference.</param>
    /// <param name="ReferenceEnd">1-based end on the reference.</param>
    /// <param name="QueryStart">1-based start on the contig.</param>
    /// <param name="QueryEnd">1-based end on the contig.</param>
    public sealed record PointFinderRegion(
        string Gene, string ReferenceId, string ContigId, double PercentIdentity, double Coverage, int AlignmentLength,
        int ReferenceLength, int ReferenceStart, int ReferenceEnd, int QueryStart, int QueryEnd)
    {
        /// <summary>Mean read depth (read input only; see <see cref="FindPointMutationsInReads"/>).</summary>
        public double? Depth { get; init; }
    }

    /// <summary>One sequence variation (ResFinder <c>seq_variations</c>).</summary>
    /// <param name="Gene">Gene of <c>genes.txt</c>.</param>
    /// <param name="ReferenceId">Reference and variation: <c>ref_position_residue</c> (ResFinder <c>ref_id</c>).</param>
    /// <param name="Name">HGVS-like name (<c>p.S83L</c>, <c>r.2058A&gt;G</c>, <c>n.-42C&gt;T</c>).</param>
    /// <param name="Type"><c>sub</c>, <c>ins</c> or <c>del</c>.</param>
    /// <param name="ReferenceStart">Codon (coding region) or nucleotide position (RNA gene, promoter: negative).</param>
    /// <param name="ReferenceEnd">ResFinder <c>ref_end_pos</c> (for a coding indel the nucleotide position).</param>
    /// <param name="ReferenceCodon">Reference codon or bases, lower case.</param>
    /// <param name="VariantCodon">Contig codon or bases, lower case.</param>
    /// <param name="NucleotideChange">Residue or bases changed (ResFinder <c>nuc_change</c>).</param>
    /// <param name="ReferenceAa">Reference amino acid(s), lower case; null for nucleotide variations.</param>
    /// <param name="VariantAa">Variant amino acid(s), lower case; null for nucleotide variations.</param>
    /// <param name="IsKnown">The variation is listed in the database's phenotype table.</param>
    public sealed record PointFinderVariant(
        string Gene, string ReferenceId, string Name, string Type, int ReferenceStart, int ReferenceEnd,
        string ReferenceCodon, string VariantCodon, string NucleotideChange, string? ReferenceAa, string? VariantAa,
        bool IsKnown);

    /// <summary>Predicted phenotype for one antibiotic of the database.</summary>
    /// <param name="Antibiotic">Antibiotic, lower case.</param>
    /// <param name="Classes">Its classes, lower case.</param>
    /// <param name="Resistant">A listed mutation (with its required mutations) was found.</param>
    /// <param name="Variants">Names of the supporting variations (<see cref="PointFinderVariant.ReferenceId"/>).</param>
    /// <param name="Pmids">PubMed ids of the supporting table rows.</param>
    public sealed record PointFinderPhenotype(
        string Antibiotic, IReadOnlyList<string> Classes, bool Resistant, IReadOnlyList<string> Variants,
        IReadOnlyList<string> Pmids);

    /// <summary>Result of <see cref="FindPointMutations"/>.</summary>
    /// <param name="Regions">Hits of the genes whose combined coverage reaches the threshold.</param>
    /// <param name="Variants">Variations of those hits (listed ones only unless unknown ones were asked for).</param>
    /// <param name="Phenotypes">One entry per antibiotic of the database.</param>
    /// <param name="Results">ResFinder's <c>PointFinder_results.txt</c> (mutation, change, resistance, PMID).</param>
    /// <param name="Table">ResFinder's <c>PointFinder_table.txt</c> (per gene: known mutations; with
    /// <see cref="PointFinderOptions.IncludeUnknownMutations"/> the unknown-mutation report).</param>
    public sealed record PointFinderResult(
        IReadOnlyList<PointFinderRegion> Regions,
        IReadOnlyList<PointFinderVariant> Variants,
        IReadOnlyList<PointFinderPhenotype> Phenotypes,
        string Results,
        string Table);

    /// <summary>
    /// Detects chromosomal point mutations conferring antibiotic resistance with the PointFinder method.
    /// </summary>
    /// <remarks>
    /// <para>Every gene of the database is searched in the contigs with <see cref="BlastNucleotideSearch"/>
    /// (<c>blastn</c> megablast) and the <c>cgecore</c> <c>Blaster</c> hit selection (no 20 % pre-filter, any
    /// overlap). The hits of a reference are concatenated (<c>find_best_seqs</c>) and the gene is reported when
    /// their coverage reaches the threshold. Each hit is then compared with the reference: codon by codon
    /// (standard code; substitutions, insertions, deletions, frameshifts, premature stops) for coding genes,
    /// nucleotide by nucleotide for the genes of <c>RNA_genes.txt</c> and for the promoter part of
    /// <c>…-promoter-size-Nbp</c> genes.</para>
    /// <para>The output is ResFinder 4.7.3's, defects included (see <see cref="PointFinderOptions.CorrectReferenceDefects"/>
    /// to correct them). For sequencing reads use <see cref="FindPointMutationsInReads"/>. The HTML/JSON file layout is not
    /// provided.</para>
    /// </remarks>
    /// <param name="contigs">Assembled contigs (id, nucleotide sequence).</param>
    /// <param name="database">Species database (<see cref="PointFinderDatabase.Parse"/>).</param>
    /// <param name="options">Thresholds and switches; null for ResFinder's defaults.</param>
    /// <exception cref="ArgumentNullException">If <paramref name="contigs"/> or <paramref name="database"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a threshold is outside [0, 1].</exception>
    /// <exception cref="ArgumentException">If <see cref="PointFinderOptions.Genes"/> names a gene the database lacks.</exception>
    /// <exception cref="InvalidOperationException">If an alignment's indels cannot be named (ResFinder stops too).</exception>
    public static PointFinderResult FindPointMutations(
        IEnumerable<(string ContigId, string Sequence)> contigs,
        PointFinderDatabase database,
        PointFinderOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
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

        // rename_promoter_results: "x-promoter-size-Nbp" results are re-keyed "x-promoter" and move behind the others.
        var genes = requested.Where(g => !g.Contains("promoter-size", StringComparison.Ordinal))
            .Concat(requested.Where(g => g.Contains("promoter-size", StringComparison.Ordinal))).ToList();

        var queries = contigs.Where(c => !string.IsNullOrEmpty(c.Sequence)).ToList();
        var caller = new PointMismatchCaller(database, options.IgnoreIndels, options.IgnoreStopCodons);
        var report = new PointFinderReport(database, options, requested);
        var collector = new PointFinderCollector(database, options);

        foreach (var source in genes)
        {
            string gene = PointFinderPhenotypeTable.RenamePromoterGene(source);
            var hits = SearchPointFinderGene(queries, database.References[source], options.IdentityThreshold);
            if (hits.Count == 0)
            {
                report.Excluded(gene, "No hit found");
                continue;
            }

            foreach (var hit in hits)
                hit.Mismatches = caller.Find(gene, hit.Hsp.SubjectStart, hit.Hsp.AlignedSubject, hit.Hsp.AlignedQuery);

            var combined = CombinePointFinderHits(hits);
            if (!(combined.Coverage >= options.CoverageThreshold))
            {
                report.Excluded(gene, $"Gene found with coverage, {combined.Coverage.ToString("F6", CultureInfo.InvariantCulture)}, " +
                                      $"below minimum coverage threshold: {PyFloat(options.CoverageThreshold)}");
                continue;
            }

            report.Gene(gene, hits, combined);
            collector.Gene(gene, hits, queries);
        }

        return new PointFinderResult(collector.Regions, collector.Variants, collector.Phenotypes(), report.Results, report.Table);
    }

    private sealed class PointFinderHit(ResistanceHsp hsp, string header, int referenceLength)
    {
        public ResistanceHsp Hsp { get; } = hsp;

        public string Header { get; } = header;

        public int ReferenceLength { get; } = referenceLength;

        public List<PointMismatch> Mismatches { get; set; } = [];

        // Read input: the values KMA prints (the BLAST ones are derived from the HSP).
        public double? PercentIdentity { get; init; }

        public double? PercentCoverage { get; init; }

        public double? Depth { get; init; }
    }

    // Blaster with cut_off = False, min_cov = 1 % and allowed_overlap = 0, one database per gene.
    private static List<PointFinderHit> SearchPointFinderGene(
        List<(string ContigId, string Sequence)> contigs, List<(string Header, string Sequence)> references, double identity)
    {
        var database = new BlastNucleotideSearch.Database(references.Select(r => r.Sequence).ToList(), DefaultResistanceWordSize);
        var options = new BlastNucleotideSearch.Options { PercentIdentity = 100.0 * identity };
        var selection = new ResFinderSelection(allowedOverlap: 0);
        for (int contig = 0; contig < contigs.Count; contig++)
        {
            foreach (var h in BlasterHsps(database, options, contigs[contig].Sequence, contig, r => references[r].Sequence.Length))
                selection.Add(h);
        }

        return selection.Finish(1.0, r => references[r].Sequence.Length)
            .Select(x => new PointFinderHit(x.Hsp, references[x.Hsp.Reference].Header, references[x.Hsp.Reference].Sequence.Length))
            .ToList();
    }

    private readonly record struct PointFinderCombined(double Coverage, double Identity, int ReferenceLength);

    // find_best_seqs: the hits of one gene concatenated along the reference.
    private static PointFinderCombined CombinePointFinderHits(List<PointFinderHit> hits)
    {
        var sorted = hits.OrderBy(h => h.Hsp.SubjectStart).ToList();
        var first = sorted[0].Hsp;
        int start = first.SubjectStart, end = first.SubjectEnd;
        var subject = new StringBuilder(first.AlignedSubject);
        var query = new StringBuilder(first.AlignedQuery);
        int? overlapStart = null;

        for (int i = 0; i + 1 < sorted.Count; i++)
        {
            var previous = sorted[i].Hsp;
            var next = sorted[i + 1].Hsp;
            if (next.SubjectStart <= end)
            {
                int position = previous.SubjectStart;
                for (int column = 0; column < previous.AlignedSubject.Length; column++)
                {
                    if (position == next.SubjectStart)
                    {
                        overlapStart = column;
                        break;
                    }

                    if (previous.AlignedSubject[column] != '-')
                        position++;
                }

                int from = overlapStart
                    ?? throw new InvalidOperationException("PointFinder cannot join the partial hits of this gene (ResFinder stops here).");
                int overlap = previous.AlignedSubject.Length - from;
                if (overlap <= next.AlignedSubject.Length)
                {
                    end = next.SubjectEnd;
                    subject.Append(PySlice(next.AlignedSubject, overlap));
                    query.Append(PySlice(next.AlignedQuery, overlap));
                }
            }
            else
            {
                int gap = next.SubjectStart - end - 1;
                query.Append('N', Math.Max(gap, 0));
                subject.Append('N', Math.Max(gap, 0));
                end = next.SubjectEnd;
                subject.Append(next.AlignedSubject);
                query.Append(next.AlignedQuery);
            }
        }

        int notCalled = 0, equal = 0, different = 0;
        for (int i = 0; i < query.Length; i++)
        {
            char c = char.ToUpperInvariant(query[i]);
            if (c == 'N')
                notCalled++;
            else if (c == char.ToUpperInvariant(subject[i]))
                equal++;
            else
                different++;
        }

        int length = sorted[0].ReferenceLength;
        return new PointFinderCombined((end - start + 1 - notCalled) / (double)length, equal / (double)(equal + different), length);
    }

    private static string PyFloat(double value)
    {
        string text = value.ToString("R", CultureInfo.InvariantCulture);
        return text.Contains('.') || text.Contains('E') ? text : text + ".0";
    }

    // str.title()
    private static string PyTitle(string text)
        => string.Create(text.Length, text, static (span, value) =>
        {
            bool inWord = false;
            for (int i = 0; i < span.Length; i++)
            {
                span[i] = inWord ? char.ToLowerInvariant(value[i]) : char.ToUpperInvariant(value[i]);
                inWord = char.IsLetter(value[i]);
            }
        });

    /// <summary><c>results_to_str</c> / <c>mut2str</c>: the two text files of PointFinder.</summary>
    private sealed class PointFinderReport
    {
        private readonly PointFinderDatabase _database;
        private readonly PointFinderOptions _options;
        private readonly StringBuilder _results = new("Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID");
        private readonly StringBuilder _table;
        private readonly StringBuilder _unknown = new();

        public PointFinderReport(PointFinderDatabase database, PointFinderOptions options, List<string> genes,
            string method = "blast")
        {
            _database = database;
            _options = options;
            _table = new StringBuilder("Chromosomal point mutations - Results\nSpecies: ").Append(options.Species)
                .Append("\nGenes: ").AppendJoin(", ", genes)
                .Append("\nMapping methode: ").Append(method).Append("\n\n\nKnown Mutations\n");
            // With reads the "excluded" heading stands where the entry does in ResFinder's result dictionary.
            if (method == "blast" && (options.Genes is null || options.CorrectReferenceDefects))
                _table.Append("\nexcluded\n");
        }

        public string Results => _results.ToString();

        public string Table => _options.IncludeUnknownMutations
            ? _table + "\n\nUnknown Mutations \n" + _unknown
            : _table.ToString();

        // With reads ResFinder looks the whole template name up in the RNA gene list, which never matches a
        // "gene_copy_accession" name: RNA genes get the protein table layout.
        public bool RnaByWholeName { get; init; }

        public void Heading(string name) => _table.Append('\n').Append(name).Append('\n');

        public void Excluded(string gene, string reason)
            => _table.Append('\n').Append(gene.Split('_')[0]).Append('\n').Append(reason).Append('\n');

        public void Gene(string gene, List<PointFinderHit> hits, PointFinderCombined combined)
        {
            string name = gene.Split('_')[0];
            _table.Append('\n').Append(name).Append('\n');
            if (combined.Identity < _options.IdentityThreshold)
            {
                _table.Append($"Gene found with identity, {PyFloat(combined.Identity)}, below minimum identity threshold: " +
                              $"{PyFloat(_options.IdentityThreshold)}\n");
                return;
            }

            var mismatches = hits.SelectMany(h => h.Mismatches).ToList();
            if (mismatches.Count == 0)
            {
                _table.Append("No mutations found in ").Append(name).Append('\n');
                return;
            }

            Mutations(gene, name, mismatches, combined.ReferenceLength);
        }

        private void Mutations(string gene, string name, List<PointMismatch> mismatches, int referenceLength)
        {
            bool rna = _database.RnaGeneSet.Contains(RnaByWholeName ? gene : gene.Split('_')[0]);
            var known = new List<string>();
            var unknown = new List<string>();
            var all = new List<string>();
            var resistances = new List<string>();
            string? previous = null;

            foreach (var mismatch in mismatches)
            {
                var found = LookUp(gene, mismatch);
                string resistance = found is null ? "Unknown" : JoinDrugs(found.Value.Drugs);
                // A listed mutation whose only drug is "unknown" is reported, and counted, as unknown (mut2str tests
                // the title-cased text).
                bool listed = resistance != "Unknown";
                string pmid = found is null ? "-" : JoinItems(found.Value.Pmids);
                string aaChange = AminoAcidChange(rna, mismatch);
                string[] row = [$"{found?.Gene ?? name} {mismatch.Name}", $"{mismatch.Ref} -> {mismatch.Alt}", aaChange, resistance, pmid];
                resistances.AddRange(resistance.Split(',').Select(r => r.TrimStart()));

                if (listed)
                {
                    known.Add(rna ? $"{row[0]}\t{row[1]}\t{row[3]}\t{row[4]}" : string.Join('\t', row));
                    all.Add(string.Join('\t', row));
                }
                else
                {
                    unknown.Add(rna ? $"{row[0]}\t{row[1]}" : $"{row[0]}\t{row[1]}\t{row[2]}");
                    if (_options.IncludeUnknownMutations)
                        all.Add(string.Join('\t', row));
                }

                // Two indels of one codon give the same line twice.
                string line = string.Join('\t', row);
                if (line == previous)
                {
                    if (listed)
                    {
                        RemoveLast(known);
                        RemoveLast(all);
                    }
                    else
                    {
                        RemoveLast(unknown);
                        if (_options.IncludeUnknownMutations)
                            RemoveLast(all);
                    }
                }

                previous = line;
            }

            if (all.Count > 0)
                _results.Append('\n').AppendJoin('\n', all);

            int unknownCount = resistances.Count(r => r == "Unknown");
            _table.Append(unknownCount < resistances.Count
                ? KnownHeader(rna) + string.Join('\n', known)
                : "No known mutations found in " + name).Append('\n');

            _unknown.Append('\n').Append(name).Append('\n').Append(unknownCount > 0
                ? UnknownHeader(rna) + string.Join('\n', unknown)
                : "No unknown mutations found in " + name).Append('\n');

            static void RemoveLast(List<string> list)
            {
                if (list.Count > 0)
                    list.RemoveAt(list.Count - 1);
            }
        }

        private static string AminoAcidChange(bool rna, PointMismatch mismatch)
        {
            if (rna)
                return "RNA mutations";
            return mismatch.Position < 0 ? "Promoter mutations" : $"{mismatch.LastReference} -> {mismatch.LastAlternative}";
        }

        private static string KnownHeader(bool rna)
            => rna ? "Mutation\tNucleotide change\tResistance\tPMID\n" : "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\n";

        private static string UnknownHeader(bool rna)
            => rna ? "Mutation\tNucleotide change\n" : "Mutation\tNucleotide change\tAmino acid change\n";

        // look_up_known_muts: (gene name, drug items, PMID items) of a listed mutation.
        private (string Gene, List<string> Drugs, List<string> Pmids)? LookUp(string gene, PointMismatch mismatch)
        {
            string id = gene.Split('_')[0];
            string foundAa = mismatch.LastAlternative.ToUpperInvariant();
            string foundNucleotides = mismatch.Alt.ToUpperInvariant();
            PointFinderKnownMutation? match = null;

            if (mismatch.Type == "del")
            {
                foundAa = mismatch.Change.ToUpperInvariant();
                for (int i = 0; i < foundAa.Length; i++)
                {
                    var candidates = _database.Known.Find(id, "del", mismatch.EndPosition + i);
                    if (candidates is null)
                        continue;
                    foreach (var (deletion, mutation) in candidates)
                    {
                        if (PySlice(foundAa, i, deletion.Length + i) == deletion && foundAa.Length % 3 == deletion.Length % 3)
                        {
                            match = mutation;
                            break;
                        }
                    }
                }
            }
            else if (mismatch.Type == "sub")
            {
                _database.Known.Find(id, "sub", mismatch.Position)?.TryGetValue(foundAa, out match);
            }
            else
            {
                _database.Known.Find(id, "ins", mismatch.Position)?.TryGetValue(foundAa, out match);
                if (_database.Known.Find(id, "ins", mismatch.EndPosition)?.TryGetValue(foundNucleotides, out var byNucleotide) == true)
                    match = byNucleotide;
            }

            (string Gene, List<string> Drugs, List<string> Pmids)? result = match is null ? null : (match.Gene, match.Drugs, match.Pmids);
            bool strings = _database.Known.StringValued;

            // Stop codons that refer resistance.
            if (foundAa.Contains('*') && _database.Known.StopCodonDrugs.TryGetValue(id, out var stopDrugs))
            {
                // ResFinder treats the drug string as a list: its characters are joined (and ",drug" is appended to the
                // stored list of a listed mutation, in place).
                if (strings)
                {
                    // Legacy table: the drugs are strings, "+=" makes a new one (the stored mutation is not changed).
                    result = result is null ? (id, [stopDrugs], ["-"]) : (result.Value.Gene, [result.Value.Drugs[0] + "," + stopDrugs], result.Value.Pmids);
                }
                else
                {
                    result = AddStopCodonDrugs(result, id, stopDrugs);
                }
            }

            if (strings && result is not null && _options.CorrectReferenceDefects)
            {
                // The corrected report lists the names (and ids) the strings hold.
                result = (result.Value.Gene,
                    result.Value.Drugs.SelectMany(d => d.Split(',')).Select(d => d.Trim()).ToList(),
                    result.Value.Pmids.SelectMany(p => p.Replace(';', ',').Split(',')).Select(p => p.Trim()).ToList());
            }

            return result;
        }

        private (string Gene, List<string> Drugs, List<string> Pmids) AddStopCodonDrugs(
            (string Gene, List<string> Drugs, List<string> Pmids)? result, string id, string stopDrugs)
        {
            if (_options.CorrectReferenceDefects)
            {
                var names = stopDrugs.Split(',').Select(d => d.Trim()).ToList();
                return result is null ? (id, names, ["-"]) : (result.Value.Gene, result.Value.Drugs.Concat(names).ToList(), result.Value.Pmids);
            }

            var characters = (result is null ? stopDrugs : "," + stopDrugs).Select(c => c.ToString()).ToList();
            if (result is null)
                return (id, characters, ["-"]);
            result.Value.Drugs.AddRange(characters);
            return result.Value;
        }

        // resistence != "Unknown" → ", ".join(resistence).title(); a legacy drug string "Unknown" stays as it is.
        private string JoinDrugs(List<string> drugs)
            => _database.Known.StringValued && !_options.CorrectReferenceDefects && drugs is ["Unknown"]
                ? "Unknown"
                : PyTitle(JoinItems(drugs));

        // ", ".join(x): over the characters of the string a legacy table stores.
        private string JoinItems(List<string> items)
            => _database.Known.StringValued && !_options.CorrectReferenceDefects
                ? string.Join(", ", items.SelectMany(i => i.Select(c => c.ToString())))
                : string.Join(", ", items);
    }

    /// <summary><c>standardize_results</c>, <c>discard_unknown_muts</c> and the phenotype profile
    /// (<c>Isolate</c> / <c>ResProfile</c>).</summary>
    private sealed class PointFinderCollector(PointFinderDatabase database, PointFinderOptions options)
    {
        private readonly HashSet<string> _regionKeys = new(StringComparer.Ordinal);
        private readonly Dictionary<string, (int Contig, int Start, int End)> _regionPositions = new(StringComparer.Ordinal);

        // Variation key → (PhenoDB id, the ResMutation fields a required mutation is compared with).
        private readonly OrderedDictionary<string, Feature> _features = new(StringComparer.Ordinal);

        private sealed record Feature(string Id, string Variant, string Region, string? RefAa, int Position, string? VarAa);

        public List<PointFinderRegion> Regions { get; } = new();

        public List<PointFinderVariant> Variants { get; } = new();

        public void Gene(string gene, List<PointFinderHit> hits, List<(string ContigId, string Sequence)> contigs)
        {
            var geneRegions = new List<(string Key, string Header)>();
            foreach (var hit in hits)
            {
                var h = hit.Hsp;
                string header = PointFinderPhenotypeTable.RenamePromoter(hit.Header);
                var parts = header.Split('_');
                string key = parts.Length > 1 ? $"{parts[0]};;{parts[1]};;{string.Join('_', parts.Skip(2))}" : parts[0];

                // GeneResult: the same place twice is one region; another place under the same name gets its own key.
                if (_regionPositions.TryGetValue(key, out var seen))
                {
                    if (seen == (h.Contig, h.QueryStart, h.QueryEnd))
                        continue;
                    int copy = 2;
                    while (_regionKeys.Contains(key + ";;" + copy.ToString(CultureInfo.InvariantCulture)))
                        copy++;
                    key += ";;" + copy.ToString(CultureInfo.InvariantCulture);
                }
                else
                {
                    _regionPositions[key] = (h.Contig, h.QueryStart, h.QueryEnd);
                }

                _regionKeys.Add(key);
                geneRegions.Add((key, header));
                Regions.Add(new PointFinderRegion(gene, header, contigs[h.Contig].ContigId,
                    hit.PercentIdentity ?? 100.0 * h.Identities / h.Length, hit.PercentCoverage ?? 100.0 * h.Coverage,
                    h.Length, hit.ReferenceLength, h.SubjectStart, h.SubjectEnd, h.QueryStart, h.QueryEnd)
                {
                    Depth = hit.Depth,
                });

                string regionName = PointFinderPhenotypeTable.RenamePromoter(geneRegions[0].Header.Replace("_", ";;"));
                string regionIds = string.Join(";;", geneRegions.Select(r => r.Key));

                foreach (var mismatch in hit.Mismatches)
                {
                    bool known = IsListed(hit.Header, mismatch);
                    if (!options.IncludeUnknownMutations && !known)
                        continue;
                    Add(gene, regionName, geneRegions[0].Key, regionIds, mismatch, known);
                }
            }
        }

        // discard_unknown_muts / _get_known_mis_matches.
        private bool IsListed(string header, PointMismatch mismatch)
        {
            var table = database.Phenotypes;
            string id = header.Replace("_", ";;");
            string? aminoAcid = null, nucleotide = null;
            if (mismatch.Type != "sub")
            {
                nucleotide = $"{id}_{mismatch.EndPosition}_{mismatch.Change.ToLowerInvariant()}";
                aminoAcid = $"{id}_{mismatch.Position}_{mismatch.LastAlternative.ToLowerInvariant()}";
            }
            else if (mismatch.Name.StartsWith("r.", StringComparison.Ordinal)
                     || mismatch.Name.StartsWith("n.", StringComparison.Ordinal))
            {
                nucleotide = $"{id}_{mismatch.EndPosition}_{mismatch.Change.ToLowerInvariant()}";
            }
            else
            {
                aminoAcid = $"{id}_{mismatch.EndPosition}_{mismatch.LastAlternative.ToLowerInvariant()}";
            }

            return (nucleotide is not null && table.Find(table.MutationTypeDefined ? nucleotide + "_NUC" : nucleotide) is not null)
                || (aminoAcid is not null && table.Find(table.MutationTypeDefined ? aminoAcid + "_AA" : aminoAcid) is not null);
        }

        // SeqVariationResult + Isolate.get_phenodb_id / get_phenotypes.
        private void Add(string gene, string regionName, string region, string regionIds, PointMismatch mismatch, bool known)
        {
            var table = database.Phenotypes;
            string referenceCodon = mismatch.Ref.ToLowerInvariant();
            string variantCodon = mismatch.Alt.ToLowerInvariant();
            string change = mismatch.Change.ToLowerInvariant();
            string? refAa = mismatch.RefAa?.ToLowerInvariant();
            string? varAa = mismatch.AltAa?.ToLowerInvariant();
            string variant = mismatch.AltAa is not null && mismatch.Type == "sub"
                ? $"{regionName}_{mismatch.Position}_{varAa}"
                : $"{regionName}_{mismatch.EndPosition}_{change}";

            Variants.Add(new PointFinderVariant(gene, variant, mismatch.Name, mismatch.Type, mismatch.Position,
                mismatch.EndPosition, referenceCodon, variantCodon, change, refAa, varAa, known));

            string nucleotideId = string.Empty, aminoAcidId = string.Empty;
            if (variantCodon.Length == 1 && referenceCodon.Length != 3)
            {
                nucleotideId = $"{region}_{mismatch.Position}_{variantCodon}";
            }
            else if (mismatch.Type != "sub")
            {
                nucleotideId = $"{region}_{mismatch.EndPosition}_{change}";
                aminoAcidId = $"{region}_{mismatch.Position}_{varAa ?? "None"}";
            }
            else
            {
                aminoAcidId = $"{region}_{mismatch.Position}_{varAa ?? "None"}";
            }

            string key = nucleotideId.Length > 0 ? nucleotideId : aminoAcidId;
            if (table.MutationTypeDefined)
            {
                nucleotideId += "_NUC";
                aminoAcidId += "_AA";
            }

            string id = table.Find(nucleotideId) is not null ? nucleotideId : aminoAcidId;
            _features[key] = new Feature(id, variant, regionIds, refAa, mismatch.Position, varAa);
        }

        // ResProfile.add_phenotype.
        public IReadOnlyList<PointFinderPhenotype> Phenotypes()
        {
            var table = database.Phenotypes;
            var seen = new List<Feature>();
            if (options.CorrectReferenceDefects)
                seen.AddRange(_features.Values.Where(f => table.Find(f.Id) is not null));

            var support = new Dictionary<string, (List<string> Variants, List<string> Pmids)>(StringComparer.Ordinal);
            foreach (var feature in _features.Values)
            {
                var rows = table.Find(feature.Id);
                if (rows is null)
                    continue;
                if (!options.CorrectReferenceDefects)
                    seen.Add(feature);

                foreach (var row in rows)
                {
                    var features = new List<Feature> { feature };
                    if (row.Required is not null && !TryRequired(row, seen, features))
                        continue;

                    foreach (var antibiotic in row.Antibiotics)
                    {
                        if (!support.TryGetValue(antibiotic, out var s))
                            support[antibiotic] = s = (new(), new());
                        foreach (var f in features)
                        {
                            if (!s.Variants.Contains(f.Variant))
                                s.Variants.Add(f.Variant);
                        }

                        foreach (var pmid in row.Pmids)
                        {
                            if (!s.Pmids.Contains(pmid))
                                s.Pmids.Add(pmid);
                        }
                    }
                }
            }

            return table.Antibiotics
                .Select(a => support.TryGetValue(a.Key, out var s)
                    ? new PointFinderPhenotype(a.Key, a.Value, true, s.Variants, s.Pmids)
                    : new PointFinderPhenotype(a.Key, a.Value, false, [], []))
                .ToList();
        }

        // The first group of required mutations that is complete.
        private static bool TryRequired(PointFinderPhenotypeRow row, List<Feature> seen, List<Feature> features)
        {
            foreach (var group in row.Required!)
            {
                var found = new List<Feature>();
                foreach (var required in group)
                {
                    var match = seen.FirstOrDefault(f => f.Region == required.Region && f.RefAa == required.RefAa
                        && f.Position == required.Position && f.VarAa is not null && required.Alternatives.Contains(f.VarAa));
                    if (match is null)
                        break;
                    found.Add(match);
                }

                if (found.Count == group.Count)
                {
                    features.AddRange(found);
                    return true;
                }
            }

            return false;
        }
    }
}
