namespace Seqeron.Genomics.Metagenomics;

/// <summary>
/// The files of a ResFinder database (<c>resfinder_db</c>) and of a DisinFinder database, read as ResFinder 4.7.3
/// reads them: the gene files, <c>config</c>, <c>phenotypes.txt</c> (<c>PhenoDB.load_acquired_db</c> /
/// <c>load_disinfectant_db</c>), <c>antibiotic_classes.txt</c> (<c>ABClassDefinition</c>) and
/// <c>phenotype_panels.txt</c>.
/// </summary>
public static partial class MetagenomicsAnalyzer
{
    /// <summary>The files of a DisinFinder database (ResFinder <c>--disinfectant</c>).</summary>
    /// <param name="Fasta">Database (file name without <c>.fsa</c>) → content of the gene file.</param>
    /// <param name="PhenotypesTxt">Content of <c>phenotypes.txt</c>.</param>
    /// <param name="ClassesTxt">Content of <c>disinfectant_classes.txt</c>.</param>
    /// <param name="ConfigTxt">Content of <c>config</c>; null: the databases in the order of <paramref name="Fasta"/>.</param>
    public sealed record DisinFinderDatabaseFiles(
        IReadOnlyDictionary<string, string> Fasta, string PhenotypesTxt, string ClassesTxt, string? ConfigTxt = null);

    // One gene file (one BLAST / KMA database).
    private sealed record ResFinderGeneFile(string Database, string Profile, List<(string Header, string Sequence)> Genes);

    /// <summary>A parsed ResFinder database (acquired genes and phenotype tables).</summary>
    public sealed class ResFinderDatabase
    {
        private ResFinderDatabase()
        {
        }

        internal List<(string Database, string Profile, List<(string Header, string Sequence)> Genes)> Acquired { get; } = new();

        internal List<(string Database, string Profile, List<(string Header, string Sequence)> Genes)> Disinfectant { get; } = new();

        /// <summary>Phenotype rows per <c>gene_accession</c> id.</summary>
        internal Dictionary<string, List<ResFinderPhenotypeRow>> Phenotypes { get; } = new(StringComparer.Ordinal);

        /// <summary><c>gene_accession</c> → the full id of its last row (<c>id_to_idwithvar</c>).</summary>
        internal Dictionary<string, string> IdWithVariant { get; } = new(StringComparer.Ordinal);

        /// <summary>Class → antibiotics of the gene tables, in the order ResFinder lists them.</summary>
        internal OrderedDictionary<string, List<string>> ClassAntibiotics { get; } = new(StringComparer.Ordinal);

        /// <summary>Antibiotic → classes (<c>antibiotic_classes.txt</c>).</summary>
        internal Dictionary<string, List<string>> AntibioticClasses { get; private set; } = new(StringComparer.Ordinal);

        /// <summary>The <c>Phenotype</c> column of the result tables (<c>ResFinder.load_phenos</c>).</summary>
        internal Dictionary<string, string> GenePhenotypes { get; } = new(StringComparer.Ordinal);

        internal Dictionary<string, string> DisinfectantPhenotypes { get; } = new(StringComparer.Ordinal);

        internal string? Panels { get; private set; }

        /// <summary>True when the database holds DisinFinder genes.</summary>
        public bool HasDisinfectants => Disinfectant.Count > 0;

        /// <summary>
        /// Parses a ResFinder database.
        /// </summary>
        /// <param name="databaseFasta">Database (file name without <c>.fsa</c>, e.g. <c>beta-lactam</c>) → content of
        /// the gene file.</param>
        /// <param name="phenotypesTxt">Content of <c>phenotypes.txt</c>.</param>
        /// <param name="antibioticClassesTxt">Content of <c>antibiotic_classes.txt</c>.</param>
        /// <param name="configTxt">Content of <c>config</c> (database order and names); null: the databases in the
        /// order of <paramref name="databaseFasta"/>, named by their file names.</param>
        /// <param name="phenotypePanelsTxt">Content of <c>phenotype_panels.txt</c>; null: no species panels.</param>
        /// <param name="disinfectant">A DisinFinder database to search as well.</param>
        /// <exception cref="ArgumentNullException">If a required argument is null.</exception>
        /// <exception cref="ArgumentException">If a database of <paramref name="configTxt"/> has no gene file.</exception>
        /// <exception cref="FormatException">If a <c>config</c> line or a phenotype id is one ResFinder cannot read.</exception>
        public static ResFinderDatabase Parse(
            IReadOnlyDictionary<string, string> databaseFasta,
            string phenotypesTxt,
            string antibioticClassesTxt,
            string? configTxt = null,
            string? phenotypePanelsTxt = null,
            DisinFinderDatabaseFiles? disinfectant = null)
        {
            ArgumentNullException.ThrowIfNull(databaseFasta);
            ArgumentNullException.ThrowIfNull(phenotypesTxt);
            ArgumentNullException.ThrowIfNull(antibioticClassesTxt);

            var database = new ResFinderDatabase { Panels = phenotypePanelsTxt };
            database.Acquired.AddRange(ParseGeneFiles(databaseFasta, configTxt));
            database.AntibioticClasses = ParseAntibioticClassDefinitions(antibioticClassesTxt);
            database.LoadGenePhenotypes(phenotypesTxt, database.AntibioticClasses, ResFinderDb);
            LoadPhenotypeColumn(phenotypesTxt, database.GenePhenotypes);
            if (disinfectant is not null)
            {
                ArgumentNullException.ThrowIfNull(disinfectant.Fasta);
                ArgumentNullException.ThrowIfNull(disinfectant.PhenotypesTxt);
                ArgumentNullException.ThrowIfNull(disinfectant.ClassesTxt);
                database.Disinfectant.AddRange(ParseGeneFiles(disinfectant.Fasta, disinfectant.ConfigTxt));
                database.LoadGenePhenotypes(disinfectant.PhenotypesTxt,
                    ParseAntibioticClassDefinitions(disinfectant.ClassesTxt), DisinFinderDb);
                LoadPhenotypeColumn(disinfectant.PhenotypesTxt, database.DisinfectantPhenotypes);
            }

            return database;
        }

        // ResFinder.load_db_config and the FASTA files.
        private static IEnumerable<(string, string, List<(string, string)>)> ParseGeneFiles(
            IReadOnlyDictionary<string, string> fasta, string? configTxt)
        {
            if (configTxt is null)
                return fasta.Select(f => (f.Key, f.Key, PointFinderDatabase.ParsePointFinderFasta(f.Value))).ToList();

            var profiles = new OrderedDictionary<string, string>(StringComparer.Ordinal);
            foreach (var raw in configTxt.Split('\n'))
            {
                string line = raw.Trim();
                if (line.Length == 0 || line[0] == '#')
                    continue;
                var columns = line.Split('\t');
                if (columns.Length != 3)
                    throw new FormatException($"A config line needs 3 tab-separated columns: '{line}'.");
                profiles.TryAdd(columns[0].Trim(), columns[1].Split('#')[0].Trim());
            }

            if (profiles.Count == 0)
                throw new FormatException("No databases were found in the database config.");

            return profiles.Select(p => fasta.TryGetValue(p.Key, out var content)
                ? (p.Key, p.Value, PointFinderDatabase.ParsePointFinderFasta(content))
                : throw new ArgumentException($"No gene file for database '{p.Key}' of the config.")).ToList();
        }

        // PhenoDB.load_acquired_db / load_disinfectant_db.
        private void LoadGenePhenotypes(string table, Dictionary<string, List<string>> classes, string database)
        {
            var lines = table.Split('\n');
            for (int l = 1; l < lines.Length; l++)
            {
                if (lines[l].StartsWith('#'))
                    continue;
                string line = lines[l].TrimEnd();
                if (line.Length == 0)
                    continue;
                var row = line.Split('\t').Select(f => f.TrimEnd()).ToArray();
                var parts = row[0].Split('_');
                if (parts.Length < 3)
                    throw new FormatException($"Phenotype id '{row[0]}' is not <gene>_<variant>_<accession>.");
                string id = $"{parts[0]}_{string.Join('_', parts.Skip(2))}";
                IdWithVariant[id] = row[0];
                if (row.Length < 4)
                    continue;   // the reference reports the line and skips it

                var published = ResFinderCsv(row[2]);
                if (published.Contains("unknown") || published.Contains("none"))
                    published = [];

                var antibiotics = new List<string>();
                foreach (var name in published)
                {
                    if (name == "see notes" || !classes.TryGetValue(name, out var ofClass))
                        continue;   // "antibiotic not found in ab class def file"
                    antibiotics.Add(name);
                    AntibioticClasses.TryAdd(name, ofClass);
                    foreach (var antibioticClass in ofClass)
                    {
                        if (!ClassAntibiotics.TryGetValue(antibioticClass, out var members))
                            ClassAntibiotics[antibioticClass] = members = new();
                        if (!members.Contains(name))
                            members.Add(name);
                    }
                }

                if (!Phenotypes.TryGetValue(id, out var rows))
                    Phenotypes[id] = rows = new();
                rows.Add(new ResFinderPhenotypeRow(
                    antibiotics, ResFinderCsv(row[3]), row.Length > 5 ? row[5] : string.Empty, database));
            }
        }

        // ResFinder.load_phenos: pandas columns 0 and 2, gene -> the set of its phenotype strings.
        private static void LoadPhenotypeColumn(string table, Dictionary<string, string> phenotypes)
        {
            var groups = new OrderedDictionary<string, List<string>>(StringComparer.Ordinal);
            var lines = table.Split('\n');
            for (int l = 1; l < lines.Length; l++)
            {
                string line = lines[l].TrimEnd('\r');
                if (line.Length == 0)
                    continue;
                var row = line.Split('\t');
                string gene = PandasField(row[0]).Split('_')[0];
                if (!groups.TryGetValue(gene, out var values))
                    groups[gene] = values = new();
                string value = row.Length > 2 ? PandasField(row[2]) : string.Empty;
                if (!PandasMissing.Contains(value) && !values.Contains(value))
                    values.Add(value);
            }

            // Python joins a set, so its order varies between runs; here it is the order of first appearance.
            foreach (var (gene, values) in groups)
                phenotypes[gene] = string.Join(", ", values);
        }

        private static string PandasField(string field)
            => field.Length >= 2 && field[0] == '"' && field[^1] == '"'
                ? field[1..^1].Replace("\"\"", "\"", StringComparison.Ordinal)
                : field;

        private static readonly HashSet<string> PandasMissing = new(StringComparer.Ordinal)
        {
            "", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN", "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A",
            "NA", "NULL", "NaN", "None", "n/a", "nan", "null",
        };
    }

    // get_csv_tuple: lower case, comma separated, empty entries removed.
    private static List<string> ResFinderCsv(string text)
        => text.ToLowerInvariant().Split(',').Where(v => v.Length > 0).Select(v => v.Trim()).ToList();

    // abclassdef.py: antibiotic (lower case) -> classes.
    private static Dictionary<string, List<string>> ParseAntibioticClassDefinitions(string text)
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

    /// <summary>One row of a phenotype table (<c>Phenotype</c> of <c>res_profile.py</c>) for a gene.</summary>
    internal sealed record ResFinderPhenotypeRow(
        IReadOnlyList<string> Antibiotics, IReadOnlyList<string> Pmids, string Notes, string Database,
        IReadOnlyList<IReadOnlyList<PointFinderRequiredMutation>>? Required = null);

    // phenotype_panels.txt -> panel -> antibiotics (load_amr_panel / load_amr_panels). An included panel is taken
    // with what it holds at that moment.
    private static Dictionary<string, List<string>> ParseResFinderPanels(string text)
    {
        var panels = new Dictionary<string, List<string>>(StringComparer.Ordinal);
        var inclusions = new OrderedDictionary<string, List<string>>(StringComparer.Ordinal);
        string? panel = null;
        foreach (var raw in text.Split('\n'))
        {
            string line = raw.TrimEnd();
            if (line.Length == 0 || line.StartsWith('#'))
                continue;
            var name = System.Text.RegularExpressions.Regex.Match(line, @":Panel:\s?(.+)$");
            if (name.Success)
            {
                panel = name.Groups[1].Value.ToLowerInvariant();
                panels[panel] = new();
                continue;
            }

            var include = System.Text.RegularExpressions.Regex.Match(line, @":Include:\s?(.+)$");
            if (panel is null)
                continue;
            if (include.Success)
            {
                if (!inclusions.TryGetValue(panel, out var list))
                    inclusions[panel] = list = new();
                list.Add(include.Groups[1].Value.ToLowerInvariant());
                continue;
            }

            panels[panel].Add(line.ToLowerInvariant());
        }

        foreach (var (name, included) in inclusions)
        {
            var merged = included.SelectMany(i => panels.TryGetValue(i, out var list)
                ? list
                : throw new FormatException($"Panel '{name}' includes the unknown panel '{i}'.")).ToList();
            panels[name] = [.. panels[name], .. merged];
        }

        return panels;
    }
}
