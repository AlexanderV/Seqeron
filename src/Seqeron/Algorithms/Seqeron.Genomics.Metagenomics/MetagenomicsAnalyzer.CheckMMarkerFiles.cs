// Readers for CheckM's marker-set files (Parks et al. 2015), following checkm-genome 1.4.0:
// checkm/markerSets.py (MarkerSetParser, BinMarkerSets, MarkerSet, parseMarkerSetStr), checkm/defaultValues.py
// (file headers, MARKERS_TO_EXCLUDE) and checkm/hmmerModelParser.py.

using System.Globalization;
using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Metagenomics;

public static partial class MetagenomicsAnalyzer
{
    #region CheckM marker-set files

    /// <summary>Kind of a CheckM marker file, told apart by its first line.</summary>
    public enum CheckMMarkerFileType
    {
        /// <summary><c># [Taxon Marker File]</c> (<c>checkm taxon_set</c>): one list of marker sets for every bin.</summary>
        Taxonomic,

        /// <summary><c># [Lineage Marker File]</c> (<c>lineage.ms</c>): marker sets per bin.</summary>
        Lineage,

        /// <summary>A HMMER3 profile file: all its accessions form one marker set.</summary>
        HmmModels,
    }

    /// <summary>One CheckM marker set: the collocated sets of a lineage.</summary>
    /// <param name="Uid">CheckM's id of the marker set.</param>
    /// <param name="Lineage">Taxonomic string.</param>
    /// <param name="NumGenomes">Genomes the set was derived from (-1 for HMM files).</param>
    /// <param name="Sets">
    /// Collocated sets (ids in ordinal order), usable with <see cref="EstimateBinQualityFromMarkerCounts(IEnumerable{MarkerSet}, IReadOnlyDictionary{string, int})"/>.
    /// </param>
    public sealed record CheckMMarkerSet(string Uid, string Lineage, int NumGenomes, IReadOnlyList<MarkerSet> Sets);

    /// <summary>The marker sets of a bin, most specific first.</summary>
    /// <param name="BinId">Bin id (lineage file), taxon id (taxonomic file) or empty (HMM file).</param>
    /// <param name="MarkerSets">The marker sets in file order.</param>
    /// <param name="Selected">
    /// The set CheckM assesses the bin with: the first one (taxonomic and HMM files); for a lineage file the one named
    /// by the selected-marker-set table, or null when no table was given.
    /// </param>
    public sealed record CheckMBinMarkerSets(
        string BinId, IReadOnlyList<CheckMMarkerSet> MarkerSets, CheckMMarkerSet? Selected);

    /// <summary>A parsed marker file.</summary>
    /// <param name="Type">Kind of file.</param>
    /// <param name="Bins">One entry per bin of a lineage file (in file order), else a single entry for all bins.</param>
    public sealed record CheckMMarkerFile(CheckMMarkerFileType Type, IReadOnlyList<CheckMBinMarkerSets> Bins);

    private const string TaxonMarkerFileHeader = "# [Taxon Marker File]";
    private const string LineageMarkerFileHeader = "# [Lineage Marker File]";

    // defaultValues.py MARKERS_TO_EXCLUDE.
    private static readonly string[] CheckMExcludedMarkers = ["TIGR00398", "TIGR00399"];

    /// <summary>
    /// Reads a CheckM marker file as <c>MarkerSetParser.getMarkerSets</c> does: the excluded markers
    /// (<c>TIGR00398</c>, <c>TIGR00399</c> and <paramref name="excludedMarkers"/>) are removed from every collocated
    /// set and sets left empty are dropped.
    /// </summary>
    /// <param name="reader">File content.</param>
    /// <param name="selectedMarkerSets">
    /// Content of <c>checkm_data/selected_marker_sets.tsv</c> (<see cref="ParseCheckMSelectedMarkerSets"/>), used for
    /// lineage files.
    /// </param>
    /// <param name="excludedMarkers">Further markers to remove (<c>--exclude_markers</c>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">
    /// Unrecognised header, malformed line, or (with a table) a bin whose selected marker set cannot be found.
    /// </exception>
    public static CheckMMarkerFile ParseCheckMMarkerSets(
        TextReader reader,
        IReadOnlyDictionary<string, string>? selectedMarkerSets = null,
        IEnumerable<string>? excludedMarkers = null)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var excluded = new HashSet<string>(excludedMarkers ?? [], StringComparer.Ordinal);
        excluded.UnionWith(CheckMExcludedMarkers);

        string header = reader.ReadLine() ?? "";
        if (header.Contains(TaxonMarkerFileHeader, StringComparison.Ordinal))
        {
            string line = reader.ReadLine() ?? throw new FormatException("Marker file has no marker-set line.");
            var sets = ReadMarkerSetLine(line, excluded, out string taxonId);
            return new CheckMMarkerFile(CheckMMarkerFileType.Taxonomic,
                [new CheckMBinMarkerSets(taxonId, sets, sets.Count > 0 ? sets[0] : null)]);
        }

        if (header.Contains(LineageMarkerFileHeader, StringComparison.Ordinal))
        {
            var bins = new List<CheckMBinMarkerSets>();
            var index = new Dictionary<string, int>(StringComparer.Ordinal);
            for (string? line; (line = reader.ReadLine()) is not null;)
            {
                var sets = ReadMarkerSetLine(line, excluded, out string binId);
                var bin = new CheckMBinMarkerSets(binId, sets,
                    selectedMarkerSets is null ? null : SelectLineageMarkerSet(binId, sets, selectedMarkerSets));
                if (index.TryGetValue(binId, out int at))
                {
                    bins[at] = bin; // a repeated bin replaces the earlier line, as in CheckM's dictionary
                }
                else
                {
                    index[binId] = bins.Count;
                    bins.Add(bin);
                }
            }

            return new CheckMMarkerFile(CheckMMarkerFileType.Lineage, bins);
        }

        if (header.Contains("HMMER3", StringComparison.Ordinal))
        {
            var accessions = ReadHmmAccessions(header, reader);
            accessions.ExceptWith(excluded);
            var set = new CheckMMarkerSet("0", "N/A", -1, ToCollocatedSets([accessions]));
            return new CheckMMarkerFile(CheckMMarkerFileType.HmmModels, [new CheckMBinMarkerSets("", [set], set)]);
        }

        throw new FormatException("Unrecognized CheckM marker file type.");
    }

    /// <summary>
    /// <see cref="ParseCheckMMarkerSets"/> of a file that may be gzip-compressed (told by its content, as CheckM does).
    /// </summary>
    /// <param name="path">Marker file.</param>
    /// <param name="selectedMarkerSets">See <see cref="ParseCheckMMarkerSets"/>.</param>
    /// <param name="excludedMarkers">See <see cref="ParseCheckMMarkerSets"/>.</param>
    public static CheckMMarkerFile LoadCheckMMarkerFile(
        string path,
        IReadOnlyDictionary<string, string>? selectedMarkerSets = null,
        IEnumerable<string>? excludedMarkers = null)
    {
        ArgumentNullException.ThrowIfNull(path);
        using var file = File.OpenRead(path);
        Span<byte> magic = stackalloc byte[2];
        bool gzipped = file.ReadAtLeast(magic, 2, throwOnEndOfStream: false) == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
        file.Position = 0;
        using var reader = new StreamReader(gzipped ? new GZipStream(file, CompressionMode.Decompress) : file);
        return ParseCheckMMarkerSets(reader, selectedMarkerSets, excludedMarkers);
    }

    /// <summary>Reads <c>selected_marker_sets.tsv</c>: marker-set id of a tree node, selected marker-set id.</summary>
    /// <param name="reader">File content.</param>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line without two columns.</exception>
    public static IReadOnlyDictionary<string, string> ParseCheckMSelectedMarkerSets(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var map = new Dictionary<string, string>(StringComparer.Ordinal);
        for (string? line; (line = reader.ReadLine()) is not null;)
        {
            var fields = line.Split('\t');
            if (fields.Length < 2)
                throw new FormatException($"Selected-marker-set line without two columns: '{line}'.");
            map[fields[0]] = fields[1].TrimEnd();
        }

        return map;
    }

    // BinMarkerSets.setLineageSpecificSelectedMarkerSet: the reduced tree may lack the selected set, so the chain of
    // selections is followed until a set of the bin is found, else the next (less specific) set of the bin is tried.
    private static CheckMMarkerSet SelectLineageMarkerSet(
        string binId, IReadOnlyList<CheckMMarkerSet> sets, IReadOnlyDictionary<string, string> selected)
    {
        var byUid = new Dictionary<string, CheckMMarkerSet>(StringComparer.Ordinal);
        foreach (var set in sets)
            byUid.TryAdd(set.Uid, set);

        foreach (var set in sets)
        {
            var visited = new HashSet<string>(StringComparer.Ordinal);
            string? id = selected.GetValueOrDefault(set.Uid);
            while (id is not null && visited.Add(id))
            {
                if (byUid.TryGetValue(id, out var found))
                    return found;
                id = selected.GetValueOrDefault(id);
            }
        }

        throw new FormatException($"No selected lineage-specific marker set for bin '{binId}'.");
    }

    // BinMarkerSets.read: binId, number of marker sets, then uid / lineage / genomes / sets for each.
    private static List<CheckMMarkerSet> ReadMarkerSetLine(string line, HashSet<string> excluded, out string binId)
    {
        var fields = line.Split('\t');
        if (fields.Length < 2 || !int.TryParse(fields[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int count)
            || count < 0 || fields.Length < 2 + 4L * count)
            throw new FormatException($"Malformed marker-set line for '{fields[0]}'.");

        binId = fields[0];
        var result = new List<CheckMMarkerSet>(count);
        for (int i = 0; i < count; i++)
        {
            int at = i * 4 + 2;
            if (!int.TryParse(fields[at + 2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int genomes))
                throw new FormatException($"Malformed genome count '{fields[at + 2]}' for '{binId}'.");
            var sets = ParseCheckMSetList(fields[at + 3]);
            foreach (var set in sets)
                set.ExceptWith(excluded);
            result.Add(new CheckMMarkerSet(fields[at], fields[at + 1], genomes, ToCollocatedSets(sets)));
        }

        return result;
    }

    private static List<MarkerSet> ToCollocatedSets(IEnumerable<HashSet<string>> sets)
        => sets.Where(s => s.Count > 0)
            .Select(s => new MarkerSet(s.Order(StringComparer.Ordinal).ToList()))
            .ToList();

    // parseMarkerSetStr: a Python list of sets as str() writes it: [{'a', 'b'}, set(['c']), set()] (lists and tuples
    // of strings are accepted as CheckM's ast.literal_eval fallback does).
    private static List<HashSet<string>> ParseCheckMSetList(string text)
    {
        int position = 0;

        FormatException Error() => new($"Malformed marker-set list at position {position}: '{text}'.");

        bool Accept(char c)
        {
            while (position < text.Length && char.IsWhiteSpace(text[position]))
                position++;
            if (position >= text.Length || text[position] != c)
                return false;
            position++;
            return true;
        }

        // Comma-separated items up to the closing character (a trailing comma is allowed).
        void Sequence(char close, Action item)
        {
            while (!Accept(close))
            {
                item();
                if (Accept(','))
                    continue;
                if (!Accept(close))
                    throw Error();
                return;
            }
        }

        string Quoted()
        {
            Accept('u'); // Python 2 unicode literal
            char quote = '\'';
            if (!Accept(quote))
            {
                quote = '"';
                if (!Accept(quote))
                    throw Error();
            }

            var value = new StringBuilder();
            while (position < text.Length && text[position] != quote)
            {
                // Only the escapes of a backslash or a quote occur in marker ids.
                if (text[position] == '\\' && (++position >= text.Length || text[position] is not ('\\' or '\'' or '"')))
                    throw Error();

                value.Append(text[position++]);
            }

            if (position++ >= text.Length)
                throw Error();
            return value.ToString();
        }

        HashSet<string> Set()
        {
            var items = new HashSet<string>(StringComparer.Ordinal);
            void Items(char close) => Sequence(close, () => items.Add(Quoted()));

            if (Accept('{')) Items('}');
            else if (Accept('[')) Items(']');
            else if (Accept('('))
                Items(')');
            else if (Accept('s') && Accept('e') && Accept('t') && Accept('('))
            {
                if (!Accept(')'))
                {
                    if (Accept('[')) Items(']');
                    else if (Accept('{')) Items('}');
                    else throw Error();
                    if (!Accept(')'))
                        throw Error();
                }
            }
            else
            {
                throw Error();
            }

            return items;
        }

        var sets = new List<HashSet<string>>();
        if (!Accept('['))
            throw Error();
        Sequence(']', () => sets.Add(Set()));
        while (position < text.Length && char.IsWhiteSpace(text[position]))
            position++;
        return position == text.Length ? sets : throw Error();
    }

    // HmmModelParser.parse: the accession (else the name) of every profile of the file.
    private static HashSet<string> ReadHmmAccessions(string firstLine, TextReader reader)
    {
        var accessions = new HashSet<string>(StringComparer.Ordinal);
        string? name = null, accession = null;
        bool inModel = false;
        for (string? line = firstLine; line is not null; line = reader.ReadLine())
        {
            if (inModel)
            {
                // The model body runs to "//"; an unterminated model is not reported.
                if (line.StartsWith("//", StringComparison.Ordinal))
                {
                    accessions.Add(accession ?? name ?? throw new FormatException("HMM profile without NAME."));
                    name = accession = null;
                    inModel = false;
                }
            }
            else if (line.StartsWith("HMM", StringComparison.Ordinal) && !line.StartsWith("HMMER", StringComparison.Ordinal))
            {
                inModel = true;
            }
            else if (!line.StartsWith("HMMER", StringComparison.Ordinal))
            {
                var fields = line.TrimEnd().Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries);
                if (fields.Length != 2)
                    throw new FormatException($"Malformed HMM header line: '{line}'.");
                if (fields[0] == "NAME") name = fields[1].TrimStart();
                else if (fields[0] == "ACC") accession = fields[1].TrimStart();
            }
        }

        return accessions;
    }

    #endregion
}
