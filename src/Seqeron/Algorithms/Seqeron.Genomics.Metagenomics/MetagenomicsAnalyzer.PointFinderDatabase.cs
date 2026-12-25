using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// PointFinder database (chromosomal point mutations conferring resistance): the files of one species directory of
/// <c>pointfinder_db</c>, parsed as ResFinder 4.7.3 reads them (<c>cge/pointfinder.py</c>,
/// <c>cge/phenotype2genotype/res_profile.py</c>).
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>Layout of the PointFinder mutation table.</summary>
    public enum PointFinderTableFormat
    {
        /// <summary><c>phenotypes.txt</c> (current databases; ResFinder uses it when present).</summary>
        Phenotypes,

        /// <summary><c>resistens-overview.txt</c> (legacy databases).</summary>
        ResistensOverview,
    }

    /// <summary>A parsed PointFinder species database. Databases are caller-supplied.</summary>
    public sealed class PointFinderDatabase
    {
        private PointFinderDatabase() { }

        /// <summary>Genes of <c>genes.txt</c>, in file order.</summary>
        public IReadOnlyList<string> Genes { get; private init; } = [];

        /// <summary>Genes of <c>RNA_genes.txt</c> (compared nucleotide by nucleotide).</summary>
        public IReadOnlyCollection<string> RnaGenes => RnaGeneSet;

        internal HashSet<string> RnaGeneSet { get; private init; } = new(StringComparer.Ordinal);

        /// <summary>Reference sequences per gene (the records of <c>&lt;gene&gt;.fsa</c>).</summary>
        internal Dictionary<string, List<(string Header, string Sequence)>> References { get; private init; } = new(StringComparer.Ordinal);

        /// <summary>Promoter genes: name without the size suffix (<c>x-promoter</c>) → promoter length (the
        /// <c>…-promoter-size-Nbp</c> entries of <c>genes.txt</c>).</summary>
        internal Dictionary<string, int> Promoters { get; private init; } = new(StringComparer.Ordinal);

        internal PointFinderKnownMutations Known { get; private init; } = null!;

        internal PointFinderPhenotypeTable Phenotypes { get; private init; } = null!;

        /// <summary>
        /// Parses one species directory of a PointFinder database.
        /// </summary>
        /// <param name="genesTxt">Content of <c>genes.txt</c>.</param>
        /// <param name="mutationTable">Content of <c>phenotypes.txt</c> (or of <c>resistens-overview.txt</c>).</param>
        /// <param name="geneFasta">Gene name (as in <c>genes.txt</c>) to the content of its <c>.fsa</c> file.</param>
        /// <param name="rnaGenesTxt">Content of <c>RNA_genes.txt</c>; null or empty when the species has none.</param>
        /// <param name="antibioticClassesTxt">Content of ResFinder's <c>antibiotic_classes.txt</c> (class, then
        /// antibiotics, tab separated). ResFinder predicts phenotypes only for antibiotics listed there; without it
        /// every antibiotic of the table is kept, with the class of its <c>Class</c> column.</param>
        /// <param name="format">Layout of <paramref name="mutationTable"/>.</param>
        /// <exception cref="ArgumentNullException">If a required argument is null.</exception>
        /// <exception cref="ArgumentException">If a gene of <c>genes.txt</c> has no sequence.</exception>
        /// <exception cref="FormatException">If the mutation table has a row ResFinder cannot read.</exception>
        public static PointFinderDatabase Parse(
            string genesTxt,
            string mutationTable,
            IReadOnlyDictionary<string, string> geneFasta,
            string? rnaGenesTxt = null,
            string? antibioticClassesTxt = null,
            PointFinderTableFormat format = PointFinderTableFormat.Phenotypes)
        {
            ArgumentNullException.ThrowIfNull(genesTxt);
            ArgumentNullException.ThrowIfNull(mutationTable);
            ArgumentNullException.ThrowIfNull(geneFasta);

            var genes = ContentLines(genesTxt).Distinct(StringComparer.Ordinal).ToList();
            var references = new Dictionary<string, List<(string, string)>>(StringComparer.Ordinal);
            foreach (var gene in genes)
            {
                if (!geneFasta.TryGetValue(gene, out var fasta))
                    throw new ArgumentException($"No reference sequence for gene '{gene}' of genes.txt.", nameof(geneFasta));
                references[gene] = ParsePointFinderFasta(fasta);
                if (references[gene].Count == 0)
                    throw new ArgumentException($"The reference file of gene '{gene}' holds no FASTA record.", nameof(geneFasta));
            }

            return new PointFinderDatabase
            {
                Genes = genes,
                RnaGeneSet = rnaGenesTxt is null ? new(StringComparer.Ordinal) : new(ContentLines(rnaGenesTxt), StringComparer.Ordinal),
                References = references,
                Promoters = genes
                    .Select(g => System.Text.RegularExpressions.Regex.Match(g, @"(.+promoter)-size-([0-9]+)(?:bp)"))
                    .Where(m => m.Success)
                    .GroupBy(m => m.Groups[1].Value)
                    .ToDictionary(g => g.Key, g => int.Parse(g.Last().Groups[2].Value, CultureInfo.InvariantCulture)),
                Known = PointFinderKnownMutations.Parse(mutationTable, genes, format),
                Phenotypes = PointFinderPhenotypeTable.Parse(mutationTable, antibioticClassesTxt, format),
            };
        }

        private static IEnumerable<string> ContentLines(string text)
            => text.Split('\n').Select(l => l.Trim()).Where(l => l.Length > 0);

        // Header = first blank-separated word of the definition line (blaster.py: alignment.title.split(" ")[1]).
        private static List<(string, string)> ParsePointFinderFasta(string text)
        {
            var records = new List<(string, string)>();
            string? header = null;
            var sequence = new System.Text.StringBuilder();
            void Flush()
            {
                if (header is not null && sequence.Length > 0)
                    records.Add((header, sequence.ToString()));
                sequence.Clear();
            }

            foreach (var raw in text.Split('\n'))
            {
                string line = raw.Trim();
                if (line.StartsWith('>'))
                {
                    Flush();
                    header = line[1..].Split(' ')[0];
                }
                else
                {
                    sequence.Append(line);
                }
            }

            Flush();
            return records;
        }
    }

    /// <summary>One known mutation of a gene at a position (<c>pointfinder.py</c> <c>mut_info</c>). The lists are
    /// shared between the alternatives of a table row, as in the reference.</summary>
    internal sealed record PointFinderKnownMutation(string Gene, List<string> Drugs, List<string> Pmids);

    /// <summary>The lookup of <c>get_db_mutations</c> / <c>get_db_old_mutations</c> used by the text report.</summary>
    internal sealed class PointFinderKnownMutations
    {
        // gene → type ("sub" / "ins" / "del") → position → amino acid / nucleotides → mutation.
        private readonly Dictionary<string, Dictionary<string, Dictionary<int, OrderedDictionary<string, PointFinderKnownMutation>>>> _genes
            = new(StringComparer.Ordinal);

        /// <summary>Gene → drug string of its first "stop codon" section row (<c>known_stop_codon[gene]["drug"]</c>).</summary>
        public Dictionary<string, string> StopCodonDrugs { get; } = new(StringComparer.Ordinal);

        /// <summary>True for the legacy table (<c>get_db_old_mutations</c>): drug and PMID of a mutation are strings, each
        /// stored as the single item of <c>Drugs</c> / <c>Pmids</c>, which ResFinder then joins character by character.</summary>
        public bool StringValued { get; private set; }

        public OrderedDictionary<string, PointFinderKnownMutation>? Find(string gene, string type, int position)
        {
            // known_mutations[gene] is a KeyError in ResFinder for a gene without table rows.
            if (!_genes.TryGetValue(gene, out var types))
                throw new InvalidOperationException($"The mutation table has no entry for gene '{gene}' (ResFinder stops with a KeyError).");
            return types[type].TryGetValue(position, out var found) ? found : null;
        }

        private Dictionary<string, Dictionary<int, OrderedDictionary<string, PointFinderKnownMutation>>> Add(string gene)
        {
            if (!_genes.TryGetValue(gene, out var types))
            {
                _genes[gene] = types = new(StringComparer.Ordinal)
                {
                    ["sub"] = new(), ["ins"] = new(), ["del"] = new(),
                };
            }

            return types;
        }

        public static PointFinderKnownMutations Parse(string table, IReadOnlyList<string> genes, PointFinderTableFormat format)
        {
            var result = new PointFinderKnownMutations { StringValued = format == PointFinderTableFormat.ResistensOverview };
            var wanted = new HashSet<string>(genes, StringComparer.Ordinal);
            foreach (var gene in genes)
                result.Add(gene);
            bool current = format == PointFinderTableFormat.Phenotypes;
            int positionColumn = current ? 3 : 2;
            int drugColumn = current ? 8 : 6;
            bool indels = false, stopCodons = false;
            int lineNumber = 0;

            foreach (var raw in table.Split('\n'))
            {
                lineNumber++;
                string line = raw.Trim();
                if (line.StartsWith('#'))
                {
                    if (line.Contains("indel", StringComparison.OrdinalIgnoreCase))
                        indels = true;
                    else if (line.Contains("stop codon", StringComparison.OrdinalIgnoreCase))
                        stopCodons = true;
                    else
                        stopCodons = false;
                    continue;
                }

                var row = line.Split('\t').Select(f => f.Trim()).ToArray();
                string gene = current ? row[0].Split('_')[0] : row[0];
                if (!wanted.Contains(gene))
                    continue;
                if (current)
                    gene = PointFinderPhenotypeTable.RenamePromoterGene(gene);

                if (row.Length <= drugColumn + 1
                    || !int.TryParse(row[positionColumn], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int position))
                    throw new FormatException($"Invalid PointFinder mutation row at line {lineNumber}.");

                string refAa = row[positionColumn + 2];
                var alternatives = row[positionColumn + 3].Split(',');
                var pmids = row[drugColumn + 1].Split(',');
                var drugs = current ? row[drugColumn].Split(',').Select(d => d.Trim().ToLowerInvariant()).ToList() : [row[drugColumn]];
                string geneName = current ? gene : row[1];

                // The reference keeps the drug string of the first stop-codon row of the gene.
                if (stopCodons && !result.StopCodonDrugs.ContainsKey(gene))
                    result.StopCodonDrugs[gene] = row[drugColumn];

                var info = new Dictionary<string, PointFinderKnownMutation>(StringComparer.Ordinal);
                for (int i = 0; i < alternatives.Length; i++)
                {
                    info[alternatives[i]] = new PointFinderKnownMutation(geneName, current ? drugs : [row[drugColumn]],
                        i < pmids.Length ? [pmids[i]] : ["-"]);
                }

                var types = result.Add(gene);

                string type = indels ? refAa : "sub";
                if (!types.TryGetValue(type, out var positions))
                    throw new FormatException($"Indel row at line {lineNumber} is neither 'ins' nor 'del'.");
                if (!positions.TryGetValue(position, out var mutations))
                    positions[position] = mutations = new(StringComparer.Ordinal);

                foreach (var alternative in alternatives)
                {
                    if (!mutations.TryGetValue(alternative, out var stored))
                    {
                        mutations[alternative] = info[alternative];
                        continue;
                    }

                    if (!current)
                    {
                        // get_db_old_mutations: the strings are concatenated when they differ.
                        if (stored.Drugs[0] != info[alternative].Drugs[0])
                            stored.Drugs[0] += "," + info[alternative].Drugs[0];
                        if (stored.Pmids[0] != info[alternative].Pmids[0])
                            stored.Pmids[0] += ";" + info[alternative].Pmids[0];
                        continue;
                    }

                    // merge_mut_info (in place, so alternatives sharing the drug list change together).
                    foreach (var drug in info[alternative].Drugs.ToArray())
                    {
                        if (!stored.Drugs.Contains(drug))
                            stored.Drugs.Add(drug);
                    }

                    foreach (var pmid in info[alternative].Pmids)
                    {
                        if (!stored.Pmids.Contains(pmid))
                            stored.Pmids.Add(pmid);
                    }
                }
            }

            return result;
        }
    }

    /// <summary>A required mutation of a phenotype row (<c>MutationGenotype</c>), e.g. <c>gyrA_1_X_S83L.W</c>.</summary>
    internal sealed record PointFinderRequiredMutation(string Region, string RefAa, int Position, string[] Alternatives);

    /// <summary>One phenotype row (<c>Phenotype</c> of <c>res_profile.py</c>).</summary>
    internal sealed record PointFinderPhenotypeRow(
        IReadOnlyList<string> Antibiotics, IReadOnlyList<string> Pmids, string Notes,
        IReadOnlyList<IReadOnlyList<PointFinderRequiredMutation>>? Required);

    /// <summary>The <c>PhenoDB</c> of the point-mutation table (<c>load_point_db</c> / <c>load_point_old_db</c>).</summary>
    internal sealed class PointFinderPhenotypeTable
    {
        private readonly Dictionary<string, List<PointFinderPhenotypeRow>> _rows = new(StringComparer.Ordinal);

        /// <summary>True when the table marks rows as AA / NUC; keys then carry that suffix.</summary>
        public bool MutationTypeDefined { get; private set; }

        /// <summary>Antibiotic (lower case) → classes, in table order.</summary>
        public OrderedDictionary<string, List<string>> Antibiotics { get; } = new(StringComparer.Ordinal);

        public List<PointFinderPhenotypeRow>? Find(string key) => _rows.GetValueOrDefault(key);

        // res_profile.py if_promoter_gene_rename: "x-promoter-size-53bp" → "x-promoter".
        public static string RenamePromoterGene(string id)
        {
            var match = System.Text.RegularExpressions.Regex.Match(id, @"^(.+-promoter)-size-[0-9]+bp$");
            return match.Success ? match.Groups[1].Value : id;
        }

        // res_profile.py if_promoter_rename: "x-promoter-size-53bp_1_acc" → "x-promoter_1_acc".
        public static string RenamePromoter(string id)
        {
            var match = System.Text.RegularExpressions.Regex.Match(id, @"^(.+-promoter)-size-[0-9]+bp([_;]{1,2}[0-9]+[_;]{1,2}.+)$");
            return match.Success ? match.Groups[1].Value + match.Groups[2].Value : id;
        }

        public static PointFinderPhenotypeTable Parse(string table, string? antibioticClassesTxt, PointFinderTableFormat format)
        {
            var result = new PointFinderPhenotypeTable();
            var classes = antibioticClassesTxt is null ? null : ParseAntibioticClasses(antibioticClassesTxt);
            bool current = format == PointFinderTableFormat.Phenotypes;
            int positionColumn = current ? 3 : 2;
            int alternativeColumn = current ? 6 : 5;
            int phenotypeColumn = current ? 8 : 6;
            int notesColumn = current ? 11 : 9;
            int requiredColumn = current ? 12 : 10;

            var lines = table.Split('\n');
            for (int l = 1; l < lines.Length; l++)
            {
                if (lines[l].StartsWith('#'))
                    continue;
                var row = lines[l].Split('\t').Select(f => f.TrimEnd()).ToArray();
                if (row.Length <= phenotypeColumn + 1)
                    continue;   // the reference reports the line and skips it

                string mutationType = current ? row[1] : string.Empty;
                if (mutationType is "AA" or "NUC")
                    result.MutationTypeDefined = true;

                string id = RenamePromoter(row[0]);
                if (current)
                    id = id.Replace("_", ";;");
                string prefix = id + "_" + row[positionColumn] + "_";
                string suffix = result.MutationTypeDefined ? "_" + mutationType : string.Empty;
                string alternatives = row[alternativeColumn].ToLowerInvariant();
                string key = prefix + alternatives + suffix;

                var published = SplitList(row[phenotypeColumn].ToLowerInvariant(), ',');
                if (published.Contains("unknown") || published.Contains("none"))
                    published = [];

                var antibiotics = new List<string>();
                foreach (var name in published)
                {
                    if (name == "see notes")
                        continue;
                    List<string>? abClasses;
                    if (classes is null)
                        abClasses = current && row[7].Length > 0 ? [row[7].Trim().ToLowerInvariant()] : [];
                    else if (!classes.TryGetValue(name, out abClasses))
                        continue;   // "antibiotic not found in ab class def file"

                    antibiotics.Add(name);
                    if (!result.Antibiotics.TryGetValue(name, out var known))
                        result.Antibiotics[name] = known = new();
                    foreach (var c in abClasses)
                    {
                        if (!known.Contains(c))
                            known.Add(c);
                    }
                }

                var phenotype = new PointFinderPhenotypeRow(
                    antibiotics,
                    SplitList(row[phenotypeColumn + 1].ToLowerInvariant(), ','),
                    row.Length > notesColumn ? row[notesColumn] : string.Empty,
                    row.Length > requiredColumn && row[requiredColumn].Length > 0 ? ParseRequired(row[requiredColumn]) : null);

                if (!result._rows.TryGetValue(key, out var list))
                    result._rows[key] = list = new();
                list.Add(phenotype);

                // Alternative ids with a single residue alias the same list.
                var single = SplitList(alternatives, ',');
                if (single.Count > 1)
                {
                    foreach (var alternative in single)
                        result._rows[prefix + alternative + suffix] = list;
                }
            }

            return result;
        }

        private static List<string> SplitList(string text, char separator)
            => text.Split(separator).Where(v => v.Length > 0).Select(v => v.Trim()).ToList();

        private static IReadOnlyList<IReadOnlyList<PointFinderRequiredMutation>>? ParseRequired(string text)
        {
            var groups = new List<IReadOnlyList<PointFinderRequiredMutation>>();
            foreach (var group in SplitList(text, ';'))
            {
                var mutations = new List<PointFinderRequiredMutation>();
                foreach (var mutation in SplitList(group, ','))
                {
                    var match = System.Text.RegularExpressions.Regex.Match(mutation, @"^(.+)_([^0-9]+)([0-9]+)(.+)$");
                    if (!match.Success)
                        throw new FormatException($"Invalid required mutation '{mutation}'.");
                    mutations.Add(new PointFinderRequiredMutation(
                        match.Groups[1].Value.Replace("_", ";;"),
                        match.Groups[2].Value.ToLowerInvariant(),
                        int.Parse(match.Groups[3].Value, CultureInfo.InvariantCulture),
                        match.Groups[4].Value.ToLowerInvariant().Split('.')));
                }

                groups.Add(mutations);
            }

            return groups.Count > 0 ? groups : null;
        }

        // abclassdef.py: antibiotic (lower case) → classes.
        private static Dictionary<string, List<string>> ParseAntibioticClasses(string text)
        {
            var classes = new Dictionary<string, List<string>>(StringComparer.Ordinal);
            foreach (var raw in text.Split('\n'))
            {
                if (raw.StartsWith('#'))
                    continue;
                var entries = raw.TrimEnd().ToLowerInvariant().Split('\t');
                for (int i = 1; i < entries.Length; i++)
                {
                    if (!classes.TryGetValue(entries[i], out var list))
                        classes[entries[i]] = list = new();
                    list.Add(entries[0]);
                }
            }

            return classes;
        }
    }
}
