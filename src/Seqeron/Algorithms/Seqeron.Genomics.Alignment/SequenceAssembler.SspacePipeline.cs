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
    string Name, IReadOnlyList<(string Read1, string Read2)> Pairs, double InsertSize, double InsertSizeError, SequenceAssembler.LibraryOrientation Orientation = SequenceAssembler.LibraryOrientation.FR);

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
    int MinLinks = 5, double MaxLinkRatio = 0.7, int MinContigOverlap = 15);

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
    IReadOnlyList<string> Scaffolds, SspaceExtensionResult? Extension, IReadOnlyList<SspaceLibraryResult> Libraries);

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

        SspaceExtensionResult? extension = null;
        List<string> cur;
        if (o.Extend)
        {
            var ext = o.Extension ?? new SspaceExtensionOptions();
            // SSPACE reads file1 of every library name for the extension: the pairs of the first line of each library.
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

        var results = new List<SspaceLibraryResult>();
        string? prev = null;
        foreach (var lib in libraries)
        {
            ArgumentNullException.ThrowIfNull(lib);
            if (lib.Name == prev) continue;
            prev = lib.Name;
            var placed = PlaceReadPairsSspace(cur, lib.Pairs, lib.InsertSize, lib.InsertSizeError, o.MaxMismatches);
            var (links, stats) = BuildScaffoldLinksWithStatistics(
                cur.Select(c => c.Length).ToList(), placed.Placements, lib.InsertSize, 0, o.MinLinks, o.MaxLinkRatio, lib.Orientation, 0, lib.InsertSizeError);
            cur = SspaceMergeInSeedOrder(cur, links, o.MinContigOverlap);
            results.Add(new SspaceLibraryResult(lib.Name, links, stats, placed.ReadsAligned, placed.PairsFound, cur));
        }

        return new SspaceResult(cur, extension, results);
    }

    /// <summary>Merges the chains of <paramref name="links"/> as <c>mergeContigs</c> does and orders the scaffolds by their seed (the longest contig of the scaffold, lower index first), each written with its seed forward.</summary>
    private static List<string> SspaceMergeInSeedOrder(IReadOnlyList<string> contigs, IReadOnlyList<ScaffoldLink> links, int minOverlap)
    {
        int n = contigs.Count;
        var spelled = Scaffold(contigs, links, sspaceMinOverlap: minOverlap);
        var parent = Enumerable.Range(0, n).ToArray();
        int Find(int x)
        {
            while (parent[x] != x)
            {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }

            return x;
        }

        foreach (var l in links) parent[Find(l.Contig1)] = Find(l.Contig2);

        // Scaffold() lists the scaffolds by lowest contig index.
        var groups = new List<List<int>>();
        var groupOf = new Dictionary<int, int>();
        for (int i = 0; i < n; i++)
        {
            int root = Find(i);
            if (!groupOf.TryGetValue(root, out int gi)) { groupOf[root] = gi = groups.Count; groups.Add(new List<int>()); }
            groups[gi].Add(i);
        }

        if (groups.Count != spelled.Count)
            throw new InvalidOperationException("Scaffold chains and scaffolds disagree.");
        var items = new List<(int Seed, string Seq)>();
        for (int g = 0; g < groups.Count; g++)
        {
            int seed = groups[g].OrderByDescending(i => contigs[i].Length).ThenBy(i => i).First();
            string seq = spelled[g];
            if (groups[g].Count > 1)
            {
                string forward = contigs[seed];
                string rc = ReverseComplementKeepCase(forward);
                if (!seq.Contains(forward, StringComparison.OrdinalIgnoreCase) && seq.Contains(rc, StringComparison.OrdinalIgnoreCase))
                    seq = ReverseComplementKeepCase(seq);
            }

            items.Add((seed, seq));
        }

        return items.OrderByDescending(x => contigs[x.Seed].Length).ThenBy(x => x.Seed).Select(x => x.Seq).ToList();
    }
}
