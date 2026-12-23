using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Analysis;

public static partial class ProteinMotifFinder
{
    /// <summary>Kind of a <c>prosite.dat</c> entry (second word of its <c>ID</c> line).</summary>
    public enum PrositeEntryType
    {
        /// <summary><c>PATTERN</c>: a regular-expression-like signature (<c>PA</c> lines).</summary>
        Pattern,

        /// <summary><c>MATRIX</c>: a generalized profile (<c>MA</c> lines), see <see cref="PrositeProfile"/>.</summary>
        Profile,

        /// <summary>Any other type, e.g. <c>RULE</c> of old releases; not scanned.</summary>
        Other,
    }

    /// <summary>
    /// One entry of a PROSITE data file, with the fields that <c>ps_scan.pl</c> uses for scanning.
    /// </summary>
    /// <param name="Accession"><c>AC</c> line, e.g. <c>PS00016</c>.</param>
    /// <param name="Id"><c>ID</c> line, e.g. <c>RGD</c>.</param>
    /// <param name="Type">Entry type of the <c>ID</c> line.</param>
    /// <param name="Description"><c>DE</c> lines, joined with a space.</param>
    /// <param name="Pattern"><c>PA</c> lines, joined, without the final period; empty for other entry types.</param>
    /// <param name="Documentation"><c>DO</c> line, e.g. <c>PDOC00016</c>; empty when absent.</param>
    /// <param name="SkipFlag"><c>CC /SKIP-FLAG=TRUE</c>: the motif matches too often to be specific.</param>
    /// <param name="TaxonomicRange"><c>CC /TAXO-RANGE</c> (<c>A</c> archaea, <c>B</c> bacteriophages, <c>E</c> eukaryotes,
    /// <c>P</c> prokaryotes, <c>V</c> eukaryotic viruses, <c>?</c> other); empty when absent, as in all entries of release
    /// 2026_04. For information: ps_scan does not filter by it.</param>
    public sealed record PrositeEntry(
        string Accession,
        string Id,
        PrositeEntryType Type,
        string Description,
        string Pattern,
        string Documentation,
        bool SkipFlag,
        string TaxonomicRange)
    {
        /// <summary>Content of the <c>MA</c> lines, for <see cref="PrositeProfile.Parse"/>; empty for pattern entries.</summary>
        public string Matrix { get; init; } = "";

        /// <summary>Content of the <c>PP</c> lines, one per line: how hits of other entries affect the level of the hits of
        /// this one (<see cref="PrositeProfileDatabaseScanOptions"/>); mostly empty.</summary>
        public string PostProcessing { get; init; } = "";
    }

    /// <summary>Options of a scan against PROSITE entries. The default instance is <c>ps_scan.pl -r -d prosite.dat</c>.</summary>
    /// <param name="SkipFrequentMotifs"><c>-s</c>: leave out entries with <see cref="PrositeEntry.SkipFlag"/>, also when
    /// they are named in <paramref name="Accessions"/>. The ScanProsite web form does this by default.</param>
    /// <param name="Accessions"><c>-p PSnnnnn</c>: scan only these entries. <c>null</c> or empty = all.</param>
    /// <param name="NonGreedy"><c>-g</c>, see <see cref="PrositeScanOptions"/>.</param>
    /// <param name="NoOverlaps"><c>-v</c>, see <see cref="PrositeScanOptions"/>.</param>
    /// <param name="AllowIncludes"><c>-i</c>, see <see cref="PrositeScanOptions"/>.</param>
    /// <param name="MaxUnknownResidues">
    /// <c>-x</c>, see <see cref="PrositeScanOptions"/>. <c>null</c> = option not given. That differs from 0: ps_scan
    /// then lets an element run over sequence X and discards the hit, where <c>-x 0</c> finds the shorter hit
    /// without X (<c>A-C(1,3)</c> on <c>ACX</c>: no hit against <c>AC</c>).
    /// </param>
    public sealed record PrositeDatabaseScanOptions(
        bool SkipFrequentMotifs = false,
        IReadOnlyCollection<string>? Accessions = null,
        bool NonGreedy = false,
        bool NoOverlaps = false,
        bool AllowIncludes = false,
        int? MaxUnknownResidues = null)
    {
        /// <summary><c>-b evaluator.dat</c>: mini-profiles that rate the pattern hits, see <see cref="PrositeEvaluator"/>.
        /// <c>null</c> = hits are not evaluated.</summary>
        public PrositeEvaluator? Evaluator { get; init; }

        /// <summary><c>-l</c>, used only by <see cref="Evaluator"/>: the lowest cut-off level of the mini-profile matches
        /// that confirm a hit. 0 (default) and -1 are the same, as in ps_scan.</summary>
        public int EvaluatorLevel { get; init; }

        /// <summary><c>-f PSnnnnn</c>: scan these entries together with every entry that <c>PP</c> lines link to them, and
        /// report the hits of these (and of <paramref name="Accessions"/>) only. Pattern hits do not depend on other
        /// entries, so for them this selects like <paramref name="Accessions"/>.</summary>
        public IReadOnlyCollection<string>? PostProcessingAccessions { get; init; }
    }

    /// <summary>
    /// Reads the entries of a PROSITE data file (<c>prosite.dat</c>), in file order.
    /// </summary>
    /// <remarks>
    /// Format: PROSITE User Manual (two-letter line codes, content from column 6, entries closed by <c>//</c>); the
    /// fields are extracted as by <c>ps_scan.pl</c> <c>parseProsite</c>. A block with neither <c>ID</c> nor <c>AC</c>
    /// (the copyright header) is skipped. The file is not part of this library: PROSITE is copyrighted by the
    /// SIB Swiss Institute of Bioinformatics and distributed under CC BY-NC-ND 4.0; download it from
    /// https://ftp.expasy.org/databases/prosite/prosite.dat.
    /// </remarks>
    /// <param name="reader">Text of the file; read lazily and not disposed.</param>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">Thrown while enumerating: an entry lacks its <c>ID</c>, <c>AC</c> or (pattern
    /// entries) <c>PA</c> or (profile entries) <c>MA</c> line, or the text ends inside an entry. ps_scan drops such entries silently.</exception>
    public static IEnumerable<PrositeEntry> ReadPrositeEntries(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return Read(reader);

        static IEnumerable<PrositeEntry> Read(TextReader reader)
        {
            var builder = new PrositeEntryBuilder();
            int lineNumber = 0;
            while (reader.ReadLine() is { } line)
            {
                lineNumber++;
                if (!line.StartsWith("//", StringComparison.Ordinal))
                {
                    builder.Add(line);
                    continue;
                }

                if (builder.Build(lineNumber) is { } entry)
                    yield return entry;
                builder = new PrositeEntryBuilder();
            }

            if (builder.HasContent)
                throw new FormatException($"PROSITE data end inside entry {builder.Label}: no closing \"//\" line.");
        }
    }

    /// <summary>
    /// The accessions that <c>ps_scan.pl -f</c> scans for <paramref name="accessions"/>: these and, transitively, every
    /// entry that a <c>PP</c> line links to one of them, in either direction.
    /// </summary>
    /// <remarks>
    /// This is the documented behaviour of <c>-f</c> ("scan against together with all its related post-processing
    /// motifs"). <c>ps_scan.pl</c> 1.93 itself finds no links in a <c>prosite.dat</c> (its expressions expect one blank
    /// after the line code, the file has three), so there <c>-f</c> acts like <c>-p</c>.
    /// </remarks>
    /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>.</param>
    /// <param name="accessions">Accessions to start from.</param>
    /// <returns>The group, the given accessions included, in ordinal order.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static IReadOnlyList<string> FindPrositePostProcessingGroup(
        IEnumerable<PrositeEntry> entries, IReadOnlyCollection<string> accessions)
    {
        ArgumentNullException.ThrowIfNull(entries);
        ArgumentNullException.ThrowIfNull(accessions);

        var links = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        foreach (PrositeEntry entry in entries)
        {
            foreach ((_, string linked, _) in PrositePostProcessing.ParseRules(entry.PostProcessing))
            {
                if (linked == entry.Accession)
                    continue;
                Link(entry.Accession, linked);
                Link(linked, entry.Accession);
            }
        }

        var group = new HashSet<string>(StringComparer.Ordinal);
        var pending = new Stack<string>(accessions);
        while (pending.TryPop(out string? accession))
        {
            if (group.Add(accession) && links.TryGetValue(accession, out HashSet<string>? linked))
            {
                foreach (string other in linked)
                    pending.Push(other);
            }
        }

        return group.Order(StringComparer.Ordinal).ToList();

        void Link(string from, string to)
        {
            if (!links.TryGetValue(from, out HashSet<string>? set))
                links[from] = set = new HashSet<string>(StringComparer.Ordinal);
            set.Add(to);
        }
    }

    /// <summary>
    /// The entries to scan of one type when <c>-f</c> is given: the explicit accessions (checked as usual) and those of
    /// <paramref name="related"/> that have this type. Every related accession must exist, as in ps_scan.
    /// </summary>
    private static (List<PrositeEntry> Entries, IReadOnlyCollection<string> Accessions) NarrowToRelated(
        IEnumerable<PrositeEntry> entries, PrositeEntryType type, IReadOnlyCollection<string>? accessions,
        IReadOnlyCollection<string> related, string parameterName)
    {
        var all = entries.ToList();
        var types = new Dictionary<string, PrositeEntryType>(StringComparer.Ordinal);
        foreach (PrositeEntry entry in all)
            types.TryAdd(entry.Accession, entry.Type);

        string[] missing = related.Where(a => !types.ContainsKey(a)).Order(StringComparer.Ordinal).ToArray();
        if (missing.Length > 0)
            throw new ArgumentException($"PROSITE entries not found: {string.Join(", ", missing)}.", parameterName);

        var wanted = new HashSet<string>(accessions ?? [], StringComparer.Ordinal);
        wanted.UnionWith(related.Where(a => types[a] == type));
        return (all, wanted);
    }

    /// <summary>
    /// The entries that <see cref="FindPrositeEntryMatches"/> scans under <paramref name="options"/>: pattern entries,
    /// restricted by accession and by the skip flag.
    /// </summary>
    /// <exception cref="ArgumentException">A requested accession is not among <paramref name="entries"/> or is not a
    /// pattern entry (ps_scan stops in both cases).</exception>
    public static IReadOnlyList<PrositeEntry> SelectPrositePatterns(
        IEnumerable<PrositeEntry> entries, PrositeDatabaseScanOptions? options = null)
    {
        options ??= new PrositeDatabaseScanOptions();
        IReadOnlyCollection<string>? accessions = options.Accessions;
        if (options.PostProcessingAccessions is { Count: > 0 } followed)
        {
            ArgumentNullException.ThrowIfNull(entries);
            (entries, accessions) = NarrowToRelated(entries, PrositeEntryType.Pattern, accessions, followed, nameof(options));
            if (accessions.Count == 0)
                return [];
        }

        return SelectPrositeEntries(entries, PrositeEntryType.Pattern, accessions, options.SkipFrequentMotifs, nameof(options));
    }

    private static List<PrositeEntry> SelectPrositeEntries(
        IEnumerable<PrositeEntry> entries, PrositeEntryType type, IReadOnlyCollection<string>? requested, bool skipFrequentMotifs,
        string parameterName)
    {
        ArgumentNullException.ThrowIfNull(entries);
        HashSet<string>? wanted = requested is { Count: > 0 } accessions
            ? new HashSet<string>(accessions, StringComparer.Ordinal)
            : null;

        var selected = new List<PrositeEntry>();
        foreach (PrositeEntry entry in entries)
        {
            // Remove: as in ps_scan, the first entry with a requested accession is the one used.
            if (wanted is not null && !wanted.Remove(entry.Accession))
                continue;

            if (entry.Type != type)
            {
                if (wanted is not null)
                    throw new ArgumentException(
                        $"PROSITE entry {entry.Accession} ({entry.Id}) is not a {type.ToString().ToLowerInvariant()}.", parameterName);
                continue;
            }

            if (!(skipFrequentMotifs && entry.SkipFlag))
                selected.Add(entry);
        }

        if (wanted is { Count: > 0 })
            throw new ArgumentException(
                $"PROSITE entries not found: {string.Join(", ", wanted.Order(StringComparer.Ordinal))}.", parameterName);

        return selected;
    }

    /// <summary>
    /// Scans a protein against the patterns of a PROSITE data file, as <c>ps_scan.pl -r -d prosite.dat</c> does:
    /// entry by entry in file order, each with the matching rules of
    /// <see cref="FindMotifByProsite(string, string, PrositeScanOptions, string)"/>.
    /// </summary>
    /// <remarks>
    /// Profile (<c>MATRIX</c>) entries, about half of PROSITE, are not scanned (ps_scan <c>-r</c>); use
    /// <see cref="FindPrositeProfileMatches(string, IEnumerable{PrositeEntry}, PrositeProfileDatabaseScanOptions)"/> for them.
    /// ps_scan prints 1-based positions. With <see cref="PrositeDatabaseScanOptions.Evaluator"/> the hits carry a
    /// <see cref="MotifMatch.LevelTag"/>.
    /// </remarks>
    /// <param name="proteinSequence">Protein sequence, any case; null/empty gives no hits.</param>
    /// <param name="entries">Entries from <see cref="ReadPrositeEntries"/>.</param>
    /// <param name="options">Entry selection and matching options; null = defaults.</param>
    /// <returns>Hits with <see cref="MotifMatch.MotifName"/> = entry ID and <see cref="MotifMatch.Pattern"/> = accession.</returns>
    /// <exception cref="ArgumentException">See <see cref="SelectPrositePatterns"/>.</exception>
    /// <exception cref="FormatException">The pattern of a scanned entry is not valid PROSITE syntax.</exception>
    public static IEnumerable<MotifMatch> FindPrositeEntryMatches(
        string proteinSequence, IEnumerable<PrositeEntry> entries, PrositeDatabaseScanOptions? options = null)
    {
        options ??= new PrositeDatabaseScanOptions();
        var scanOptions = new PrositeScanOptions(
            options.NonGreedy, options.NoOverlaps, options.AllowIncludes, options.MaxUnknownResidues ?? 0);
        bool acceptUnknown = options.MaxUnknownResidues != 0;

        // Materialized: a malformed pattern throws at call time, the scans themselves stay lazy.
        List<IEnumerable<MotifMatch>> scans = [];
        foreach (PrositeEntry entry in SelectPrositePatterns(entries, options))
        {
            try
            {
                IEnumerable<MotifMatch> hits =
                    ScanProsite(proteinSequence, entry.Pattern, scanOptions, acceptUnknown, entry.Id, entry.Accession);
                scans.Add(options.Evaluator is { } evaluator
                    ? evaluator.Evaluate(entry, proteinSequence, hits, options.EvaluatorLevel)
                    : hits);
            }
            catch (FormatException e)
            {
                throw new FormatException($"PROSITE entry {entry.Accession}: {e.Message}", e);
            }
        }

        return scans.SelectMany(hits => hits);
    }

    /// <summary>Collects the lines of one entry.</summary>
    private sealed class PrositeEntryBuilder
    {
        private const int ContentColumn = 5;

        private readonly StringBuilder _pattern = new();
        private readonly StringBuilder _matrix = new();
        private readonly List<string> _postProcessing = [];
        private readonly List<string> _description = [];
        private string _id = "";
        private string _type = "";
        private string _accession = "";
        private string _documentation = "";
        private string _taxonomicRange = "";
        private bool _skipFlag;

        public bool HasContent { get; private set; }

        public string Label
        {
            get
            {
                if (_accession.Length > 0)
                    return _accession;
                return _id.Length > 0 ? _id : "(unnamed)";
            }
        }

        public void Add(string line)
        {
            HasContent |= !string.IsNullOrWhiteSpace(line);
            if (line.Length <= ContentColumn)
                return;

            ReadOnlySpan<char> content = line.AsSpan(ContentColumn).Trim();
            switch (line.AsSpan(0, ContentColumn))
            {
                case "ID   " when _id.Length == 0:
                    int separator = content.IndexOf(';');
                    if (separator < 0)
                        throw new FormatException($"PROSITE ID line without entry type: \"{line}\".");
                    _id = content[..separator].ToString();
                    _type = content[(separator + 1)..].Trim().TrimEnd('.').ToString();
                    break;
                case "AC   " when _accession.Length == 0:
                    _accession = content.TrimEnd(';').ToString();
                    break;
                case "DE   ":
                    _description.Add(content.ToString());
                    break;
                case "PA   ":
                    _pattern.Append(content);
                    break;
                case "MA   ":
                    _matrix.Append(content).Append('\n');
                    break;
                case "PP   ":
                    _postProcessing.Add(content.ToString());
                    break;
                case "DO   " when _documentation.Length == 0:
                    _documentation = content.TrimEnd(';').ToString();
                    break;
                case "CC   ":
                    _skipFlag |= content.StartsWith("/SKIP-FLAG=TRUE", StringComparison.Ordinal);
                    const string TaxoRange = "/TAXO-RANGE=";
                    if (_taxonomicRange.Length == 0 && content.StartsWith(TaxoRange, StringComparison.Ordinal))
                    {
                        ReadOnlySpan<char> value = content[TaxoRange.Length..];
                        int end = value.IndexOf(';');
                        _taxonomicRange = (end < 0 ? value : value[..end]).ToString();
                    }

                    break;
            }
        }

        /// <summary>The profile of a single entry given on its own: <c>ID</c> and <c>AC</c> are optional. Null when the
        /// block has no <c>MA</c> line, as a file header.</summary>
        public PrositeEntry? BuildProfile()
        {
            if (_matrix.Length == 0)
                return _id.Length == 0 ? null : throw new FormatException($"PROSITE entry {Label} has no MA line.");
            if (_type.Length > 0 && _type != "MATRIX")
                throw new FormatException($"PROSITE entry {Label} is a {_type}, not a MATRIX (profile) entry.");
            return Create(PrositeEntryType.Profile, "");
        }

        private PrositeEntry Create(PrositeEntryType type, string pattern) =>
            new(_accession, _id, type, string.Join(' ', _description), pattern, _documentation, _skipFlag, _taxonomicRange)
            {
                Matrix = _matrix.ToString(),
                PostProcessing = string.Join('\n', _postProcessing),
            };

        /// <summary>The entry closed at <paramref name="lineNumber"/>, or null for the file header.</summary>
        public PrositeEntry? Build(int lineNumber)
        {
            if (_id.Length == 0 && _accession.Length == 0)
                return _pattern.Length == 0 ? null : throw Missing("ID and AC lines");

            if (_id.Length == 0)
                throw Missing("ID line");
            if (_accession.Length == 0)
                throw Missing("AC line");

            PrositeEntryType type = _type switch
            {
                "PATTERN" => PrositeEntryType.Pattern,
                "MATRIX" => PrositeEntryType.Profile,
                _ => PrositeEntryType.Other,
            };
            string pattern = _pattern.ToString();
            if (pattern.EndsWith('.'))
                pattern = pattern[..^1];
            if (type == PrositeEntryType.Pattern && pattern.Length == 0)
                throw Missing("PA line");
            if (type == PrositeEntryType.Profile && _matrix.Length == 0)
                throw Missing("MA line");

            return Create(type, pattern);

            FormatException Missing(string what) =>
                new(string.Create(CultureInfo.InvariantCulture, $"PROSITE entry {Label} that ends at line {lineNumber} has no {what}."));
        }
    }
}
