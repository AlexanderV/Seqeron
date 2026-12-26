// The organism-specific tables and logic of NCBI AMRFinderPlus 4.2.22 (amrfinder.cpp --organism, amr_report.cpp Batch constructor;
// public domain, National Center for Biotechnology Information): taxonomy groups, point-mutation, susceptibility and suppression
// tables, GPipe organism names.
using System.Globalization;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    /// <summary>A row of <c>AMRProt-mutation.tsv</c>.</summary>
    public sealed record AmrMutationRow(string Organism, string Accession, int Position, string StandardSymbol, string ReportedSymbol,
        string Class, string Subclass, string Name);

    /// <summary>A row of <c>AMRProt-susceptible.tsv</c> (<paramref name="CutoffPercent"/> 0: a broken gene confers resistance).</summary>
    public sealed record AmrSusceptibleRow(string Organism, string GeneSymbol, string Accession, double CutoffPercent, string Class,
        string Subclass, string Name);

    /// <summary>A row of <c>taxgroup.tsv</c>: the GPipe taxonomy groups are a comma-separated list.</summary>
    public sealed record AmrTaxGroup(string TaxGroup, IReadOnlyList<string> GpipeTaxGroups);

    /// <summary>The nucleotide references of one organism: <c>AMR_DNA-&lt;organism&gt;.fa</c> and <c>AMR_DNA-&lt;organism&gt;.tsv</c>.</summary>
    public sealed record AmrNucleotideReferences(IReadOnlyList<(string Id, string Sequence)> Sequences, IReadOnlyList<AmrDnaMutationRow> Mutations);

    /// <summary>A row of <c>AMR_DNA-&lt;organism&gt;.tsv</c>: <c>accession@gene_name@gene_symbol:start-stop</c>, position, symbols, class, name.</summary>
    public sealed record AmrDnaMutationRow(string Locus, int Position, string StandardSymbol, string ReportedSymbol, string Class,
        string Subclass, string Name);

    /// <summary>
    /// The organism-specific files of an AMRFinderPlus database: <c>taxgroup.tsv</c>, <c>AMRProt-mutation.tsv</c>,
    /// <c>AMRProt-susceptible.tsv</c>/<c>.fa</c>, <c>AMRProt-suppress.tsv</c> and <c>AMR_DNA-&lt;organism&gt;.fa/.tsv</c>.
    /// </summary>
    public sealed class AmrOrganismData
    {
        private AmrOrganismData(IReadOnlyList<AmrTaxGroup> taxGroups, IReadOnlyList<AmrMutationRow> mutations,
            IReadOnlyList<AmrSusceptibleRow> susceptible, IReadOnlyList<(string Organism, string Accession)> suppress,
            IReadOnlyList<(string Id, string Sequence)> susceptibleProteins, IReadOnlyDictionary<string, AmrNucleotideReferences> nucleotides,
            IReadOnlyList<(string Id, string Sequence)> stxProteins)
        {
            TaxGroups = taxGroups;
            Mutations = mutations;
            Susceptible = susceptible;
            Suppress = suppress;
            SusceptibleProteins = susceptibleProteins;
            Nucleotides = nucleotides;
            StxProteins = stxProteins;
        }

        /// <summary>Rows of <c>taxgroup.tsv</c>.</summary>
        public IReadOnlyList<AmrTaxGroup> TaxGroups { get; }

        /// <summary>Rows of <c>AMRProt-mutation.tsv</c>.</summary>
        public IReadOnlyList<AmrMutationRow> Mutations { get; }

        /// <summary>Rows of <c>AMRProt-susceptible.tsv</c>.</summary>
        public IReadOnlyList<AmrSusceptibleRow> Susceptible { get; }

        /// <summary>Rows of <c>AMRProt-suppress.tsv</c>: organism and protein accession.</summary>
        public IReadOnlyList<(string Organism, string Accession)> Suppress { get; }

        /// <summary>Sequences of <c>AMRProt-susceptible.fa</c>.</summary>
        public IReadOnlyList<(string Id, string Sequence)> SusceptibleProteins { get; }

        /// <summary>Nucleotide references by organism (<c>AMR_DNA-&lt;organism&gt;</c>).</summary>
        public IReadOnlyDictionary<string, AmrNucleotideReferences> Nucleotides { get; }

        /// <summary>The reference proteins of StxTyper (<c>stx.prot</c> of the AMRFinderPlus software directory: ids
        /// <c>accession|stx{A|B}&lt;type&gt;|subclass</c>, sequences ending with the stop codon <c>*</c>); empty when not given.
        /// <c>--organism Escherichia --plus</c> with nucleotide input needs them.</summary>
        public IReadOnlyList<(string Id, string Sequence)> StxProteins { get; }

        /// <summary>Amrfinder.cpp <c>db2organisms</c>: the organisms of the taxgroup, mutation and susceptible tables, sorted.</summary>
        public IReadOnlyList<string> Organisms
            => [.. TaxGroups.Select(t => t.TaxGroup).Concat(Mutations.Select(m => m.Organism)).Concat(Susceptible.Select(s => s.Organism))
                .Where(o => o.Length > 0).Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal)];

        /// <summary>The line <c>amrfinder --list_organisms</c> prints: <c>Available --organism options: </c> and
        /// <see cref="Organisms"/> separated by <c>", "</c>.</summary>
        public string ToOrganismList() => "Available --organism options: " + string.Join(", ", Organisms);

        /// <summary>Parses the tables given as text; null texts stand for absent files.</summary>
        /// <param name="taxGroupTable">Content of <c>taxgroup.tsv</c>.</param>
        /// <param name="mutationTable">Content of <c>AMRProt-mutation.tsv</c>.</param>
        /// <param name="susceptibleTable">Content of <c>AMRProt-susceptible.tsv</c>.</param>
        /// <param name="suppressTable">Content of <c>AMRProt-suppress.tsv</c>.</param>
        /// <param name="susceptibleProteinFasta">Content of <c>AMRProt-susceptible.fa</c>.</param>
        /// <param name="nucleotideReferences">Per organism the content of <c>AMR_DNA-&lt;organism&gt;.fa</c> and <c>.tsv</c>.</param>
        /// <param name="stxProteinFasta">Content of StxTyper's <c>stx.prot</c>.</param>
        /// <exception cref="FormatException">If a table is malformed.</exception>
        public static AmrOrganismData Parse(string? taxGroupTable, string? mutationTable, string? susceptibleTable, string? suppressTable,
            string? susceptibleProteinFasta, IReadOnlyDictionary<string, (string Fasta, string Table)>? nucleotideReferences = null,
            string? stxProteinFasta = null)
        {
            var taxGroups = new List<AmrTaxGroup>();
            foreach (var f in Fields(taxGroupTable, '\t'))
            {
                if (f.Length == 0 || f[0].Length == 0)
                    throw new FormatException("taxgroup.tsv: an empty taxonomy group.");
                var gpipe = f.Length > 1 ? f[1].Split(',', StringSplitOptions.RemoveEmptyEntries) : [];
                taxGroups.Add(new AmrTaxGroup(f[0], gpipe));
            }

            var mutations = new List<AmrMutationRow>();
            foreach (var f in Fields(mutationTable, null))
            {
                if (f.Length < 8 || !int.TryParse(f[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int position) || position <= 0)
                    throw new FormatException($"AMRProt-mutation.tsv: bad row '{string.Join('\t', f)}'.");
                mutations.Add(new AmrMutationRow(f[0], f[1], position, f[3], f[4], f[5], f[6], f[7]));
            }

            var susceptible = new List<AmrSusceptibleRow>();
            foreach (var f in Fields(susceptibleTable, null))
            {
                if (f.Length < 7 || !double.TryParse(f[3], NumberStyles.Float, CultureInfo.InvariantCulture, out double cutoff)
                    || !(cutoff >= 0 && cutoff < 100))
                    throw new FormatException($"AMRProt-susceptible.tsv: bad row '{string.Join('\t', f)}'.");
                susceptible.Add(new AmrSusceptibleRow(f[0], f[1], f[2], cutoff, f[4], f[5], f[6]));
            }

            var suppress = new List<(string, string)>();
            foreach (var f in Fields(suppressTable, null))
            {
                if (f.Length < 2)
                    throw new FormatException($"AMRProt-suppress.tsv: bad row '{string.Join('\t', f)}'.");
                suppress.Add((f[0], f[1]));
            }

            var susceptibleProteins = susceptibleProteinFasta is null ? [] : ReadAmrFasta(susceptibleProteinFasta).ToList();
            var nucleotides = new Dictionary<string, AmrNucleotideReferences>(StringComparer.Ordinal);
            if (nucleotideReferences is not null)
            {
                foreach (var (organism, (fasta, table)) in nucleotideReferences)
                    nucleotides[organism] = new AmrNucleotideReferences([.. ReadAmrFasta(fasta)], ParseDnaMutations(table));
            }

            var stxProteins = stxProteinFasta is null ? [] : ReadAmrFasta(stxProteinFasta).ToList();
            return new AmrOrganismData(taxGroups, mutations, susceptible, suppress, susceptibleProteins, nucleotides, stxProteins);
        }

        /// <summary>Reads the organism files of a database directory (<c>taxgroup.tsv</c>, <c>AMRProt-mutation.tsv</c>, <c>AMRProt-susceptible.tsv/.fa</c>,
        /// <c>AMRProt-suppress.tsv</c>, <c>AMR_DNA-*.fa/.tsv</c>, and StxTyper's <c>stx.prot</c> or <c>stx/stx.prot</c>); a missing file is an
        /// absent table.</summary>
        /// <exception cref="ArgumentException">If the directory does not exist.</exception>
        public static AmrOrganismData ReadDirectory(string directory)
        {
            ArgumentException.ThrowIfNullOrWhiteSpace(directory);
            if (!Directory.Exists(directory))
                throw new ArgumentException($"Database directory '{directory}' does not exist.", nameof(directory));
            string? Read(string name)
            {
                string path = Path.Combine(directory, name);
                return File.Exists(path) ? File.ReadAllText(path) : null;
            }

            var nucleotides = new Dictionary<string, (string Fasta, string Table)>(StringComparer.Ordinal);
            foreach (string fasta in Directory.GetFiles(directory, "AMR_DNA-*.fa"))
            {
                string table = Path.ChangeExtension(fasta, ".tsv");
                if (File.Exists(table))
                    nucleotides[Path.GetFileNameWithoutExtension(fasta)["AMR_DNA-".Length..]] = (File.ReadAllText(fasta), File.ReadAllText(table));
            }

            return Parse(Read("taxgroup.tsv"), Read("AMRProt-mutation.tsv"), Read("AMRProt-susceptible.tsv"), Read("AMRProt-suppress.tsv"),
                Read("AMRProt-susceptible.fa"), nucleotides, Read("stx.prot") ?? Read(Path.Combine("stx", "stx.prot")));
        }

        private static List<AmrDnaMutationRow> ParseDnaMutations(string table)
        {
            var rows = new List<AmrDnaMutationRow>();
            foreach (var f in Fields(table, '\t'))
            {
                if (f.Length < 7 || !int.TryParse(f[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int position) || position <= 0)
                    throw new FormatException($"AMR_DNA table: bad row '{string.Join('\t', f)}'.");
                rows.Add(new AmrDnaMutationRow(f[0], position, f[2], f[3], f[4], f[5], f[6]));
            }

            return rows;
        }

        // Non-empty lines that are not comments; separator null: any white space (an istringstream)
        private static IEnumerable<string[]> Fields(string? text, char? separator)
        {
            if (text is null)
                yield break;
            foreach (var raw in text.Replace("\r", string.Empty, StringComparison.Ordinal).Split('\n'))
            {
                if (raw.Length == 0 || raw[0] == '#')
                    continue;
                yield return separator is { } c ? raw.Split(c) : raw.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            }
        }
    }

    /// <summary>The result of an AMRFinderPlus run with an organism: the report and, for <c>--mutation_all</c>, all point mutations.</summary>
    /// <param name="Hits">The rows of the report.</param>
    /// <param name="AllMutations">The rows of the <c>--mutation_all</c> file (empty unless requested).</param>
    public sealed record AmrFinderReport(IReadOnlyList<AmrFinderHit> Hits, IReadOnlyList<AmrFinderHit> AllMutations);

    // amr_report.cpp struct Susceptible
    private sealed class AmrSusceptible
    {
        public required string GeneSymbol, Class, Subclass, Name;
        public double Cutoff; // fraction; 0: a broken gene confers resistance
    }

    // The tables of the organism, as amr_report.cpp Batch keeps them.
    private sealed class AmrOrganismState
    {
        public required string Organism;
        public Dictionary<string, List<AmrMutation>> Mutations = new(StringComparer.Ordinal);
        public Dictionary<string, AmrSusceptible> Susceptible = new(StringComparer.Ordinal);
        public HashSet<string> Alien = new(StringComparer.Ordinal);
        public HashSet<string> Suppress = new(StringComparer.Ordinal);
        public AmrNucleotideReferences? Nucleotides;

        public static AmrOrganismState Create(AmrOrganismData data, string organism, bool suppressCommon)
        {
            var state = new AmrOrganismState { Organism = organism, Nucleotides = data.Nucleotides.GetValueOrDefault(organism) };
            foreach (var row in data.Mutations)
            {
                if (row.Organism == organism)
                {
                    if (!state.Mutations.TryGetValue(row.Accession, out var list))
                        state.Mutations[row.Accession] = list = [];
                    list.Add(AmrMutation.Create(true, row.Position, row.StandardSymbol, row.ReportedSymbol, row.Class, row.Subclass, row.Name));
                }
                else
                {
                    state.Alien.Add(row.Accession);
                }
            }

            foreach (var (accession, list) in state.Mutations)
            {
                list.Sort(AmrMutation.Compare);
                for (int i = 1; i < list.Count; i++)
                {
                    if (AmrMutation.Compare(list[i - 1], list[i]) == 0)
                        throw new FormatException($"Duplicate mutations for {accession}.");
                }
            }

            foreach (var row in data.Susceptible)
            {
                if (row.Organism == organism)
                {
                    if (!state.Susceptible.TryAdd(row.Accession, new AmrSusceptible
                    {
                        GeneSymbol = row.GeneSymbol,
                        Cutoff = row.CutoffPercent / 100.0,
                        Class = row.Class.Replace('_', ' '),
                        Subclass = row.Subclass.Replace('_', ' '),
                        Name = row.Name.Replace('_', ' '),
                    }))
                    {
                        throw new FormatException($"Duplicate protein accession {row.Accession} in the susceptible table.");
                    }
                }
                else
                {
                    state.Alien.Add(row.Accession);
                }
            }

            if (suppressCommon)
            {
                foreach (var (org, accession) in data.Suppress)
                {
                    if (org == organism)
                        state.Suppress.Add(accession);
                }
            }

            return state;
        }
    }

    /// <summary>amrfinder.cpp <c>--organism</c> handling: the organism name of the tables, or null for no organism.</summary>
    /// <exception cref="ArgumentException">If the organism is unknown (the message lists the possible organisms).</exception>
    private static string? ResolveAmrOrganism(AmrFinderOptions options, AmrOrganismData? data)
    {
        if (string.IsNullOrWhiteSpace(options.Organism))
        {
            if (options.ReportCommon)
                throw new ArgumentException("ReportCommon requires an organism.", nameof(options));
            return null;
        }

        if (options.ReportCommon && !options.Plus)
            throw new ArgumentException("ReportCommon requires Plus.", nameof(options));
        if (data is null)
            throw new ArgumentException("An organism needs the organism tables of the database.", nameof(options));
        string organism = options.Organism.Trim().Replace(' ', '_');
        if (options.GpipeOrganism)
        {
            var group = data.TaxGroups.FirstOrDefault(t => t.GpipeTaxGroups.Contains(organism, StringComparer.Ordinal));
            if (group is null)
                return null; // amrfinder warns "Non-existant GPipe taxgroup" and runs without an organism
            organism = group.TaxGroup;
        }

        if (!data.Organisms.Contains(organism, StringComparer.Ordinal))
            throw new ArgumentException("Possible organisms: " + string.Join(", ", data.Organisms), nameof(options));
        return organism;
    }
}
