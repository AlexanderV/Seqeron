using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R19f (F1785): the SSPACE-Basic driver (SSPACE_Basic_v2.0.pl: format/extend contigs, then every library in turn; the scaffolds of one library are the
// contigs of the next), verified against the real sspace 2.1.1 final.scaffolds.fasta / .final.evidence / .summaryfile.txt.

/// <summary>One library of the SSPACE library file.</summary>
/// <param name="Name">Library name (SSPACE ignores a following line with the same name).</param>
/// <param name="Pairs">Mate 1 / mate 2 of every pair (the lines of the same library concatenated).</param>
/// <param name="InsertSize">Insert size (&gt; 0).</param>
/// <param name="InsertSizeError">Allowed error fraction (0-1).</param>
/// <param name="Orientation">Library orientation.</param>
public sealed record SspaceLibrary(
    string Name, IReadOnlyList<(string Read1, string Read2)> Pairs, double InsertSize, double InsertSizeError, SequenceAssembler.LibraryOrientation Orientation = SequenceAssembler.LibraryOrientation.FR)
{
    /// <summary>A <c>TAB</c> library (library-file column 2 = <c>TAB</c>): the pairs are given as positions on the contigs instead of reads (<see cref="Pairs"/> empty);
    /// no mapping, no <c>N</c> and duplicate filters. Null = a read library.</summary>
    public IReadOnlyList<SspaceTabRecord>? TabRecords { get; init; }
}

/// <summary>One line of a SSPACE <c>TAB</c> file: the two reads of a pair as contig name (first word of the <c>-s</c> FASTA header) and start / end on the contig
/// (start &gt; end = the read lies on the reverse strand).</summary>
public sealed record SspaceTabRecord(string Contig1, double Start1, double End1, string Contig2, double Start2, double End2);

/// <summary>Options of <see cref="SequenceAssembler.RunSspace"/> (the SSPACE-Basic command line).</summary>
/// <param name="Extend"><c>-x 1</c>: extend the contigs with the unmapped reads first.</param>
/// <param name="Extension"><c>-m -o -r -t</c> (and the extension part of <c>-g</c>).</param>
/// <param name="MaxMismatches"><c>-g</c>: Bowtie <c>-v</c> for the extension and the pairing (0-3).</param>
/// <param name="MinContigLength"><c>-z</c>: contigs shorter than this are removed before scaffolding (with <c>-x 1</c> SSPACE filters the <i>original</i> contigs, not the extended ones).</param>
/// <param name="MinLinks"><c>-k</c>.</param>
/// <param name="MaxLinkRatio"><c>-a</c>.</param>
/// <param name="MinContigOverlap"><c>-n</c>: minimum overlap to merge two joined contigs.</param>
public sealed record SspaceOptions(
    bool Extend = false, SspaceExtensionOptions? Extension = null, int MaxMismatches = 0, int MinContigLength = 0,
    int MinLinks = 5, double MaxLinkRatio = 0.7, int MinContigOverlap = 15)
{
    /// <summary>The names of the contigs (first word of the <c>-s</c> FASTA headers) that <c>TAB</c> records refer to; default <c>contig0</c>, <c>contig1</c>, …</summary>
    public IReadOnlyList<string>? ContigNames { get; init; }
}

/// <summary>Per-library result of <see cref="SequenceAssembler.RunSspace"/>.</summary>
/// <param name="Library">Library name.</param>
/// <param name="Links">The scaffold chains found (consecutive contigs of the contig set the library was mapped to).</param>
/// <param name="Statistics">"READ PAIRS STATS".</param>
/// <param name="ReadsAligned">"Number of single reads found on contigs".</param>
/// <param name="PairsFound">The <c>/ total pairs</c> of "Number of pairs used for pairing contigs".</param>
/// <param name="Scaffolds">The scaffold sequences after this library (the contig set of the next one), in SSPACE's order (seed contigs longest first).</param>
public sealed record SspaceLibraryResult(
    string Library, IReadOnlyList<SequenceAssembler.ScaffoldLink> Links, SspacePairingStatistics Statistics, int ReadsAligned, int PairsFound, IReadOnlyList<string> Scaffolds);

/// <summary>Result of <see cref="SequenceAssembler.RunSspace"/>.</summary>
/// <param name="Scaffolds">The final scaffolds (<c>.final.scaffolds.fasta</c>).</param>
/// <param name="Extension">The extension step (null without <c>-x 1</c>).</param>
/// <param name="Libraries">The libraries in the order they were scaffolded.</param>
public sealed record SspaceResult(
    IReadOnlyList<string> Scaffolds, SspaceExtensionResult? Extension, IReadOnlyList<SspaceLibraryResult> Libraries)
{
    /// <summary>The text of <c>.final.evidence</c>: per scaffold the contigs (<c>f_tigN|sizeL|linksK|gapsG[|mergedO]</c>, N = 1-based contig number).</summary>
    public string Evidence { get; init; } = "";
}

public static partial class SequenceAssembler
{
    /// <summary>
    /// SSPACE-Basic as a whole. The contigs are upper-cased and empty ones dropped; with <c>-x 1</c> they are extended by <see cref="ExtendContigsSspace"/> using the unmapped reads of
    /// all libraries (<c>-z</c> &gt; 0 makes SSPACE scaffold the filtered <i>original</i> contigs instead); then, library by library, the reads are mapped by
    /// <see cref="PlaceReadPairsSspace"/>, the links built by <see cref="BuildScaffoldLinksWithStatistics"/> and the contigs merged by
    /// <see cref="Scaffold(IReadOnlyList{string}, IReadOnlyList{ScaffoldLink}, char, int, bool, bool, int, double, bool, bool, int?, int?)"/> with <c>sspaceMinOverlap</c>; the scaffolds of a library
    /// (ordered by their seed contig, longest first) are the contigs of the next library.
    /// </summary>
    /// <param name="contigs">Contig sequences.</param>
    /// <param name="libraries">Libraries in library-file order.</param>
    /// <param name="options">SSPACE options (defaults of the script).</param>
    /// <param name="unpairedReads"><c>-u</c> reads for the extension.</param>
    public static SspaceResult RunSspace(
        IReadOnlyList<string> contigs, IReadOnlyList<SspaceLibrary> libraries, SspaceOptions? options = null, IEnumerable<string>? unpairedReads = null)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(libraries);
        var o = options ?? new SspaceOptions();
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MinContigLength, 0);
        ArgumentOutOfRangeException.ThrowIfLessThan(o.MinContigOverlap, 0);
        RequireNoNullReads(contigs, nameof(contigs));
        var start = contigs.Where(c => c.Length > 0).Select(c => c.ToUpperInvariant()).ToList();

        var names = o.ContigNames ?? Enumerable.Range(0, contigs.Count).Select(i => "contig" + i.ToString(CultureInfo.InvariantCulture)).ToList();
        if (names.Count != contigs.Count)
            throw new ArgumentException("ContigNames must name every contig.", nameof(options));
        if (libraries.Any(l => l?.TabRecords is not null))
        {
            if (o.MinContigLength > 0)
                throw new ArgumentException("Can't apply filtering using the -z option and insertion of a TAB file.", nameof(options));
            if (contigs.Any(c => c.Length == 0))
                throw new ArgumentException("TAB libraries need non-empty contigs (the records refer to contig numbers).", nameof(contigs));
        }

        SspaceExtensionResult? extension = null;
        List<string> cur;
        if (o.Extend)
        {
            var ext = o.Extension ?? new SspaceExtensionOptions();
            // SSPACE reads file1 of every library name for the extension: the pairs of the first line of each library (TAB libraries have no reads).
            var seen = new HashSet<string>();
            var libReads = libraries.Where(l => seen.Add(l.Name)).Select(l => l.Pairs).ToList();
            extension = ExtendContigsSspace(start, libReads, ext with { MaxMismatches = o.MaxMismatches }, unpairedReads);
            cur = o.MinContigLength > 0
                ? start.Where(c => c.Length >= o.MinContigLength).ToList()
                : extension.Contigs.Select(c => c.Sequence).ToList();
        }
        else
        {
            cur = start.Where(c => c.Length >= o.MinContigLength).ToList();
        }

        // name -> contig number of updateContigs (a repeated name keeps the last)
        var numberOfName = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < names.Count; i++) numberOfName[names[i]] = i;

        var results = new List<SspaceLibraryResult>();
        List<List<SspaceEvidenceEntry>>? evidence = null;
        string? prev = null;
        foreach (var lib in libraries)
        {
            ArgumentNullException.ThrowIfNull(lib);
            if (lib.Name == prev) continue;
            prev = lib.Name;
            var lengths = cur.Select(c => c.Length).ToList();
            IReadOnlyList<ScaffoldLink> links;
            SspacePairingStatistics stats;
            int readsAligned = 0, pairsFound = 0;
            if (lib.TabRecords is { } records)
            {
                (links, stats) = BuildSspaceTabLinks(records, numberOfName, evidence, lengths, lib, o);
            }
            else
            {
                var placed = PlaceReadPairsSspace(cur, lib.Pairs, lib.InsertSize, lib.InsertSizeError, o.MaxMismatches);
                (links, stats) = BuildScaffoldLinksWithStatistics(
                    lengths, placed.Placements, lib.InsertSize, 0, o.MinLinks, o.MaxLinkRatio, lib.Orientation, 0, lib.InsertSizeError);
                (readsAligned, pairsFound) = (placed.ReadsAligned, placed.PairsFound);
            }

            (cur, evidence) = SspaceMergeInSeedOrder(cur, links, o.MinContigOverlap, evidence);
            results.Add(new SspaceLibraryResult(lib.Name, links, stats, readsAligned, pairsFound, cur));
        }

        return new SspaceResult(cur, extension, results) { Evidence = SspaceEvidenceText(evidence, cur) };
    }

    /// <summary>One line of SSPACE's evidence: a contig (number, orientation, size) and the join to the next one.</summary>
    private readonly record struct SspaceEvidenceEntry(int Number, bool Reversed, int Size, int? Links, int? Gap, int? Merged);

    /// <summary>Parses the lines of a SSPACE <c>TAB</c> file (<c>contig1 TAB start1 TAB end1 TAB contig2 TAB start2 TAB end2</c>).</summary>
    public static IReadOnlyList<SspaceTabRecord> ParseSspaceTabFile(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var records = new List<SspaceTabRecord>();
        var lines = text.Split('\n');
        for (int i = 0; i < lines.Length; i++)
        {
            if (i == lines.Length - 1 && lines[i].Length == 0) break;
            string[] f = lines[i].TrimEnd('\r').Split('\t');
            if (f.Length < 6 || !Number(f[1], out double s1) || !Number(f[2], out double e1) || !Number(f[4], out double s2) || !Number(f[5], out double e2))
                throw new FormatException($"TAB file line {i + 1} is not 'contig start end contig start end' (tab separated).");
            records.Add(new SspaceTabRecord(f[0], s1, e1, f[3], s2, e2));
        }

        return records;

        static bool Number(string s, out double v) => double.TryParse(s, NumberStyles.Float, CultureInfo.InvariantCulture, out v);
    }

    // PairingAndScaffolding.pl parseTabFile (with parseEvidenceFile for every library after the first): only reads within insert*(1+error)+200 of a contig end pair
    private static (IReadOnlyList<ScaffoldLink> Links, SspacePairingStatistics Statistics) BuildSspaceTabLinks(
        IReadOnlyList<SspaceTabRecord> records, Dictionary<string, int> numberOfName, List<List<SspaceEvidenceEntry>>? evidence,
        IReadOnlyList<int> lengths, SspaceLibrary lib, SspaceOptions o)
    {
        // parseEvidenceFile: begin / end / direction of every contig on the scaffolds of the previous library
        Dictionary<int, (int Scaffold, long Begin, long End, bool Reversed)>? onScaffold = null;
        if (evidence is not null)
        {
            onScaffold = new();
            for (int s = 0; s < evidence.Count; s++)
            {
                long total = 0;
                foreach (var e in evidence[s])
                {
                    long begin = total;
                    if (e.Merged is { } m) total += e.Size - m;
                    else if (e.Gap is { } g) total += e.Size + (g < 0 ? 1 : g);
                    else total += e.Size;
                    onScaffold[e.Number] = (s, begin, total, e.Reversed);
                }
            }
        }

        double lower = lib.InsertSize + lib.InsertSizeError * lib.InsertSize + 200;
        var hits = new List<SspaceHit>();
        foreach (var r in records)
        {
            ArgumentNullException.ThrowIfNull(r);
            var (c1, s1, e1) = Locate(r.Contig1, r.Start1, r.End1);
            var (c2, s2, e2) = Locate(r.Contig2, r.Start2, r.End2);
            bool near1 = s1 < lower || e1 > lengths[c1] - lower, near2 = s2 < lower || e2 > lengths[c2] - lower;
            if (near1 && near2) hits.Add(new SspaceHit(c1, s1, e1, c2, s2, e2, 0));
        }

        var stats = new SspacePairingCollector();
        var links = BuildScaffoldLinksFromHits(lengths, hits, lib.InsertSize, 0, o.MinLinks, o.MaxLinkRatio, lib.Orientation, 0, lib.InsertSizeError, false, false, stats);
        return (links, stats.ToStatistics() with { PairsUsed = records.Count });

        (int Contig, double Start, double End) Locate(string name, double start, double end)
        {
            if (!numberOfName.TryGetValue(name, out int index))
                throw new ArgumentException($"could not find an header containing {name} (TAB library '{lib.Name}').");
            if (onScaffold is null)
                return (index, start, end);
            var (scaffold, begin, stop, reversed) = onScaffold[index + 1];
            double a = start + begin, b = end + begin;
            if (reversed) (a, b) = (stop + begin - a, stop + begin - b);
            return (scaffold, a, b);
        }
    }

    // .evidence text (mergeContigs): >scaffoldN|sizeS|tigsT, the entries, an empty line
    private static string SspaceEvidenceText(List<List<SspaceEvidenceEntry>>? evidence, IReadOnlyList<string> scaffolds)
    {
        var text = new StringBuilder();
        if (evidence is null) return "";
        for (int s = 0; s < evidence.Count; s++)
        {
            text.Append(CultureInfo.InvariantCulture, $">scaffold{s + 1}|size{scaffolds[s].Length}|tigs{evidence[s].Count}");
            foreach (var e in evidence[s])
            {
                text.Append(CultureInfo.InvariantCulture, $"\n{(e.Reversed ? 'r' : 'f')}_tig{e.Number}|size{e.Size}");
                if (e.Links is { } k) text.Append(CultureInfo.InvariantCulture, $"|links{k}|gaps{e.Gap}");
                if (e.Merged is { } m) text.Append(CultureInfo.InvariantCulture, $"|merged{m}");
            }

            text.Append("\n\n");
        }

        return text.ToString();
    }

    /// <summary>
    /// The <c>-p 1</c> output of SSPACE (<c>.visual_scaffolds.part1.dot</c>, <c>visualiseScaffolds</c> with <c>DotLib.pm</c>): one cluster per scaffold of the
    /// final evidence, a node per contig (arrow direction = orientation) and an edge per join with its gap and link count. <c>-p</c> changes no result.
    /// SSPACE starts a new file after 5 000 000 bytes; this text is the whole graph in one.
    /// </summary>
    public static string SspaceDotGraph(SspaceResult result)
    {
        ArgumentNullException.ThrowIfNull(result);
        var dot = new StringBuilder("digraph ROOT {\n  rankdir = LR\n  orientation = landscape\n  ranksep = 0.3\n  nodesep = 0.3\n  fontsize = 8\n  margin = \".2,.2\"\n\n");
        int scaffold = 0;
        string previous = "", gap = "", links = "";
        foreach (string line in result.Evidence.Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (scaffold > 0) dot.Append("  }\n");
                scaffold++;
                dot.Append(CultureInfo.InvariantCulture, $"  subgraph cluster_{scaffold} {{\n    label = \"{line.Replace('>', ' ').Replace('|', ' ')}\"\n");
                (previous, gap, links) = ("", "", "");
            }
            else if (line.StartsWith('f') || line.StartsWith('r'))
            {
                string[] f = line.Split('|');
                string tig = f[0][2..];
                dot.Append(CultureInfo.InvariantCulture, $"    {tig} [ label = \"{tig} ({f[1]})\" height = 0.2, fontsize = 8, shape = \"house\", orientation = {(f[0][0] == 'f' ? -90 : 90)} ]\n");
                if (previous.Length > 0)
                    dot.Append(CultureInfo.InvariantCulture, $"    {previous} -> {tig} [ label =\"gap = {gap} links = {links}\" fontsize = 8  ]\n");
                previous = tig;
                links = f.Length > 2 ? f[2]["links".Length..] : "";
                gap = f.Length > 3 ? f[3]["gaps".Length..] : "";
            }
        }

        if (scaffold > 0) dot.Append("  }\n");
        return dot.Append("}\n").ToString();
    }

    /// <summary>Spells the chains of <paramref name="links"/> as <c>mergeContigs</c> does, seed (the longest contig of the scaffold, lower index first) forward, in
    /// seed order, and carries the evidence of the previous library onto the new scaffolds.</summary>
    private static (List<string> Scaffolds, List<List<SspaceEvidenceEntry>> Evidence) SspaceMergeInSeedOrder(
        IReadOnlyList<string> contigs, IReadOnlyList<ScaffoldLink> links, int minOverlap, List<List<SspaceEvidenceEntry>>? previous)
    {
        int n = contigs.Count;
        // the links of a chain follow each other in reading order, seed forward
        var chains = new List<(List<(int Contig, bool Reversed)> Contigs, List<ScaffoldLink> Joins)>();
        var used = new bool[n];
        for (int i = 0; i < links.Count; i++)
        {
            var l = links[i];
            if (chains.Count == 0 || chains[^1].Contigs[^1].Contig != l.Contig1)
            {
                chains.Add((new List<(int, bool)> { (l.Contig1, l.Contig1Reversed) }, new List<ScaffoldLink>()));
                used[l.Contig1] = true;
            }

            chains[^1].Contigs.Add((l.Contig2, l.Contig2Reversed));
            chains[^1].Joins.Add(l);
            used[l.Contig2] = true;
        }

        for (int i = 0; i < n; i++)
            if (!used[i]) chains.Add((new List<(int, bool)> { (i, false) }, new List<ScaffoldLink>()));

        var ordered = chains
            .Select(c => (Chain: c, Seed: c.Contigs.Select(x => x.Contig).OrderByDescending(x => contigs[x].Length).ThenBy(x => x).First()))
            .OrderByDescending(x => contigs[x.Seed].Length).ThenBy(x => x.Seed);

        var scaffolds = new List<string>();
        var evidence = new List<List<SspaceEvidenceEntry>>();
        foreach (var ((members, joins), _) in ordered)
        {
            var path = members.Select((m, i) => new PlacedContig(m.Contig, m.Reversed, i)).ToList();
            var joinGap = new int[members.Count];
            for (int i = 1; i < members.Count; i++) joinGap[i] = joins[i - 1].GapSize;
            var merged = new int[members.Count];
            scaffolds.Add(SpellScaffoldSspace(path, contigs, joinGap, 'N', minOverlap, merged));

            var entries = new List<SspaceEvidenceEntry>();
            for (int i = 0; i < members.Count; i++)
            {
                var (contig, reversed) = members[i];
                if (previous is null)
                {
                    entries.Add(new SspaceEvidenceEntry(contig + 1, reversed, contigs[contig].Length, null, null, null));
                }
                else
                {
                    var sub = previous[contig];
                    if (reversed)
                    {
                        for (int j = 0; j < sub.Count; j++)
                        {
                            var e = sub[sub.Count - 1 - j];
                            var join = j < sub.Count - 1 ? sub[sub.Count - 2 - j] : default;
                            entries.Add(new SspaceEvidenceEntry(e.Number, !e.Reversed, e.Size, join.Links, join.Gap, join.Merged));
                        }
                    }
                    else
                    {
                        entries.AddRange(sub);
                    }
                }

                if (i < members.Count - 1)
                    entries[^1] = entries[^1] with
                    {
                        Links = joins[i].Weight,
                        Gap = joins[i].GapSize,
                        Merged = merged[i + 1] > 0 ? merged[i + 1] : null,
                    };
            }

            evidence.Add(entries);
        }

        return (scaffolds, evidence);
    }
}
