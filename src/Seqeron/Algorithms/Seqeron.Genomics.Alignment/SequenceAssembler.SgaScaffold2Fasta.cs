using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The <c>-g</c> switch of <c>sga scaffold2fasta</c> (needs the contig graph).</summary>
public enum SgaGraphResolveMode
{
    /// <summary><c>unique</c> (default): a gap is filled only when exactly one walk fits.</summary>
    Unique,

    /// <summary><c>best-unique</c>: the walk closest to the estimate, unless there is a tie.</summary>
    BestUnique,

    /// <summary><c>best-any</c>: the walk closest to the estimate.</summary>
    BestAny,

    /// <summary><c>none</c>.</summary>
    None,
}

/// <summary>Switches of <c>sga scaffold2fasta</c> with the defaults of SGA 0.10.15.</summary>
public sealed record SgaScaffold2FastaOptions
{
    /// <summary><c>-g</c>.</summary>
    public SgaGraphResolveMode GraphResolve { get; init; } = SgaGraphResolveMode.Unique;

    /// <summary><c>-d</c> (3): a walk is accepted within this many standard deviations of the estimate.</summary>
    public float DistanceFactor { get; init; } = 3.0f;

    /// <summary><c>--use-overlap</c>: join contigs with a negative estimate by their overlap.</summary>
    public bool UseOverlap { get; init; }

    /// <summary><c>--min-gap-length</c> (25): the shortest run of N between two contigs.</summary>
    public int MinGapLength { get; init; } = 25;

    /// <summary><c>--no-singleton</c>: skip scaffolds of one contig.</summary>
    public bool NoSingletons { get; init; }

    /// <summary><c>--write-unplaced</c>: append the contigs that no scaffold holds.</summary>
    public bool WriteUnplaced { get; init; }

    /// <summary><c>--write-names</c>: the contig names in the FASTA header.</summary>
    public bool WriteNames { get; init; }

    /// <summary><c>-m</c> (200): shortest unplaced contig written.</summary>
    public int MinLength { get; init; } = 200;
}

/// <summary>Result of <see cref="SequenceAssembler.SgaScaffoldToFasta"/>.</summary>
/// <param name="Fasta">Text of the output file.</param>
/// <param name="ScaffoldCount">Scaffolds written.</param>
/// <param name="GapsAttempted">Links processed.</param>
/// <param name="GapsResolved">Links closed by a graph walk or an overlap.</param>
public sealed record SgaScaffoldFastaResult(string Fasta, int ScaffoldCount, int GapsAttempted, int GapsResolved);

public static partial class SequenceAssembler
{
    #region sga scaffold2fasta (SGA/scaffold2fasta.cpp, Scaffold/ScaffoldRecord.cpp)

    /// <summary>
    /// <c>sga scaffold2fasta</c> (SGA 0.10.15): the sequences of a <c>.scaf</c> file. With <paramref name="asqg"/> (the <c>-a</c> contig graph of <c>sga assemble</c>) the contigs come from the graph and gaps are filled with
    /// graph walks (<see cref="SgaScaffold2FastaOptions.GraphResolve"/>); with <paramref name="contigs"/> (<c>-f</c>) graph resolution is off, as in the program.
    /// </summary>
    /// <param name="scaffolds">Text of the <c>.scaf</c> file.</param>
    /// <param name="contigs">The contig sequences (<c>-f</c>); null when <paramref name="asqg"/> is given.</param>
    /// <param name="asqg">The contig graph (<c>-a</c>), or null.</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <exception cref="ArgumentException">Not exactly one of <paramref name="contigs"/> and <paramref name="asqg"/>.</exception>
    /// <exception cref="KeyNotFoundException">A scaffold names an unknown contig (the program exits).</exception>
    /// <exception cref="FormatException">A malformed link.</exception>
    public static SgaScaffoldFastaResult SgaScaffoldToFasta(
        string scaffolds, IReadOnlyList<SgaRead>? contigs = null, string? asqg = null, SgaScaffold2FastaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(scaffolds);
        if ((contigs is null) == (asqg is null))
            throw new ArgumentException("Give exactly one of the contigs (-f) and the ASQG graph (-a).", nameof(contigs));
        var opt = options ?? new SgaScaffold2FastaOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(opt.MinGapLength);
        var mode = asqg is null ? SgaGraphResolveMode.None : opt.GraphResolve;

        SgaGraph? graph = null;
        var sequences = new SortedDictionary<string, string>(StringComparer.Ordinal);
        var placed = new HashSet<string>(StringComparer.Ordinal);
        if (asqg != null)
        {
            var file = ParseAsqg(asqg);
            graph = RunSgaGraph(file.Vertices, file.Overlaps, file.Options with { FullAssemble = false, Simplify = false, SmoothingRounds = 0 }, false, false).G;
        }
        else
        {
            foreach (var c in contigs!)
            {
                if (c.Id is null || c.Sequence is null)
                    throw new ArgumentException("A contig has a null id or sequence.", nameof(contigs));
                sequences[c.Id] = c.Sequence;
            }
        }

        string Sequence(string id)
        {
            string? s = graph != null ? graph.Vertex(id)?.Seq : sequences.GetValueOrDefault(id);
            return s ?? throw new KeyNotFoundException($"Sequence with id {id} not found in input sequence collection.");
        }

        var fasta = new StringBuilder();
        int index = 0, attempted = 0, resolvedCount = 0;
        foreach (string line in ScafLines(scaffolds))
        {
            var fields = line.Split('\t').ToList();
            if (fields.Count > 1 && fields[^1].Length == 0)
                fields.RemoveAt(fields.Count - 1);
            string root = fields[0];
            var links = fields.Skip(1).Select(ScafParseLink).ToList();
            int components = root.Length == 0 ? 0 : 1 + links.Count;
            if (components <= 1 && opt.NoSingletons)
                continue;

            var ids = new List<string>();
            var sequence = new StringBuilder(Sequence(root));
            placed.Add(root);
            ids.Add(root + "+");
            if (links.Count > 0)
            {
                bool relative = false, previous = false;
                string current = root;
                bool reverseAll = links[0].Antisense;
                if (reverseAll)
                    Reverse(sequence);
                foreach (var link in links)
                {
                    attempted++;
                    Sequence(link.Endpoint);
                    placed.Add(link.Endpoint);
                    if (link.Reverse)
                        relative = !relative;
                    string? resolved = null;
                    if (mode != SgaGraphResolveMode.None)
                    {
                        resolved = graph!.ResolveGapByWalk(current, link, mode, opt.DistanceFactor, placed);
                        if (resolved != null)
                        {
                            if (previous)
                                resolved = SgaReverseComplementIupac(resolved);
                            if (reverseAll)
                                resolved = SgaReverse(resolved);
                            resolvedCount++;
                        }
                    }

                    if (resolved == null)
                    {
                        string append = Sequence(link.Endpoint);
                        if (relative)
                            append = SgaReverseComplementIupac(append);
                        if (reverseAll)
                            append = SgaReverse(append);
                        if (link.Distance < 0 && opt.UseOverlap)
                        {
                            resolved = SgaOverlapResolve(sequence.ToString(), append);
                            if (resolved != null)
                                resolvedCount++;
                        }

                        resolved ??= SgaIntroduceGap(opt.MinGapLength, append, link.Distance);
                    }

                    sequence.Append(resolved);
                    current = link.Endpoint;
                    ids.Add(current + (relative ? "-" : "+"));
                    previous = relative;
                }

                if (reverseAll)
                {
                    Reverse(sequence);
                    ids.Reverse();
                }
            }

            string name = "scaffold-" + index.ToString(CultureInfo.InvariantCulture);
            if (opt.WriteNames)
                name += "\tContigs=" + string.Concat(ids.Select(i => i + ";"));
            SgaWriteFasta(fasta, name, sequence.ToString());
            index++;
        }

        if (opt.WriteUnplaced)
        {
            int unplaced = 0;
            IEnumerable<(string Id, string Seq)> all = graph != null
                ? graph.Contigs().Select(c => (c.Id, c.Seq))
                : sequences.Select(p => (p.Key, p.Value));
            foreach (var (id, seq) in all)
                if (!placed.Contains(id) && seq.Length >= opt.MinLength)
                    SgaWriteFasta(fasta, "unplaced-" + (unplaced++).ToString(CultureInfo.InvariantCulture), seq);
        }

        return new SgaScaffoldFastaResult(fasta.ToString(), index, attempted, resolvedCount);
    }

    private static void Reverse(StringBuilder sb)
    {
        for (int i = 0, j = sb.Length - 1; i < j; i++, j--)
            (sb[i], sb[j]) = (sb[j], sb[i]);
    }

    private static string SgaReverse(string s)
    {
        var a = s.ToCharArray();
        Array.Reverse(a);
        return new string(a);
    }

    private static string SgaReverseComplementIupac(string s)
    {
        var a = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            char c = s[s.Length - 1 - i];
            char cmp = char.ToUpperInvariant(c) switch
            {
                'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'M' => 'K', 'R' => 'Y', 'W' => 'W', 'S' => 'S', 'Y' => 'R', 'K' => 'M',
                'V' => 'B', 'H' => 'D', 'D' => 'H', 'B' => 'V', 'N' => 'N',
                _ => throw new ArgumentException($"'{c}' is not an IUPAC nucleotide code."),
            };
            a[i] = char.IsLower(c) ? char.ToLowerInvariant(cmp) : cmp;
        }

        return new string(a);
    }

    private static ScafLink ScafParseLink(string text)
    {
        var f = text.Split(',');
        if (f.Length != 6
            || !int.TryParse(f[1], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int distance)
            || !double.TryParse(f[2], NumberStyles.Float, CultureInfo.InvariantCulture, out double sd)
            || !int.TryParse(f[3], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int dir)
            || !int.TryParse(f[4], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int comp)
            || f[5].Length == 0)
            throw new FormatException($"Malformed scaffold link: {text}");
        var type = f[5][0] switch { 'D' => ScafLinkType.DistanceEstimate, 'R' => ScafLinkType.Reference, 'I' => ScafLinkType.Inferred, _ => ScafLinkType.None };
        return new ScafLink(f[0], dir != 0, comp != 0, distance, sd, 0, type);
    }

    private static void SgaWriteFasta(StringBuilder sb, string id, string sequence)
    {
        const int Width = 80;
        sb.Append('>').Append(id).Append(' ').Append(sequence.Length.ToString(CultureInfo.InvariantCulture)).Append('\n');
        for (int i = 0; i < sequence.Length; i += Width)
            sb.Append(sequence, i, Math.Min(sequence.Length - i, Width)).Append('\n');
    }

    private static string SgaIntroduceGap(int minGapLength, string contig, int distance)
    {
        if (distance < 0)
        {
            int overlap = -distance;
            if (overlap >= contig.Length)
                throw new InvalidOperationException("SGA assertion expectedOverlap < contigString.length() failed.");
            return new string('N', minGapLength) + contig[overlap..];
        }

        return new string('N', Math.Max(distance, minGapLength)) + contig;
    }

    /// <summary>
    /// <c>ScaffoldRecord::overlapResolve</c> with <c>OverlapTools::boundedOverlapDP</c> (at most 100 bases of each sequence, overlap ≥ 20, error rate &lt; 0.05f; <c>DPAlignment</c> similarity 2 / -1 / -1):
    /// the part of <paramref name="second"/> after the overlap, or null.
    /// </summary>
    private static string? SgaOverlapResolve(string first, string second)
    {
        const int MinOverlap = 20, MaxOverlap = 100;
        const double MaxErrorRate = 0.05f;
        const int Match = 2, Mismatch = -1, Gap = -1;
        if (first.Length == 0 || second.Length == 0)
            return null;
        int sublen = Math.Min(MaxOverlap, Math.Min(first.Length, second.Length));
        string s1 = first[^sublen..], s2 = second[..sublen];
        var m = new int[sublen + 1, sublen + 1];
        for (int j = 0; j <= sublen; j++)
            m[0, j] = Gap * j;
        for (int i = 1; i <= sublen; i++)
            for (int j = 1; j <= sublen; j++)
                m[i, j] = Math.Max(Math.Max(m[i - 1, j] + Gap, m[i, j - 1] + Gap), m[i - 1, j - 1] + (s1[i - 1] == s2[j - 1] ? Match : Mismatch));

        int row = sublen;
        int bestLength = -1, bestScore = 0, bestStart = 0;
        for (int j = MinOverlap; j <= sublen; j++)
        {
            // the last operation into (row, j): diagonal first, then up (delete), then left (insert, not a candidate)
            int score = m[row, j];
            bool diagonalOk = score == m[row - 1, j - 1] + (s1[row - 1] == s2[j - 1] ? Match : Mismatch);
            if (score <= bestScore || (!diagonalOk && score != m[row - 1, j] + Gap))
                continue;

            int x = row, y = j, start = 0, edits = 0;
            while (x != 0 || y != 0)
            {
                int current = m[x, y];
                char op;
                if (x > 0 && y > 0 && current == m[x - 1, y - 1] + (s1[x - 1] == s2[y - 1] ? Match : Mismatch))
                {
                    op = s1[x - 1] == s2[y - 1] ? 'M' : 'S';
                    x--;
                    y--;
                }
                else if (x > 0 && current == m[x - 1, y] + (y == 0 ? 0 : Gap))
                {
                    op = 'D';
                    x--;
                }
                else
                {
                    op = 'I';
                    y--;
                }

                if (y == 0 && x > start)
                    start = x;
                if (op != 'M' && !(y == 0 && op == 'D'))
                    edits++;
            }

            // match coordinates: [start, row - 1] of the first and [0, j - 1] of the second sequence
            int minLength = Math.Min(row - start, j);
            if ((double)edits / minLength < MaxErrorRate && minLength >= MinOverlap)
            {
                bestLength = j;
                bestScore = score;
                bestStart = start;
            }
        }

        if (bestLength <= 0)
            return null;

        // containment within the clipped regions while both sequences are longer than them: not an overlap
        bool contained = bestStart == 0 || bestLength == sublen;
        if (contained && sublen < first.Length && sublen < second.Length)
            return null;
        return second[bestLength..];
    }

    private sealed partial class SgaGraph
    {
        /// <summary><c>ScaffoldRecord::graphResolve</c>: the extension of the chosen walk from <paramref name="startId"/> to the linked contig, or null.</summary>
        public string? ResolveGapByWalk(string startId, ScafLink link, SgaGraphResolveMode mode, float distanceFactor, HashSet<string> placed)
        {
            var start = Get(startId) ?? throw new InvalidOperationException($"SGA assertion pStartVertex != NULL failed ({startId}).");
            var end = Get(link.Endpoint) ?? throw new InvalidOperationException($"SGA assertion pEndVertex != NULL failed ({link.Endpoint}).");
            int threshold = (int)(distanceFactor * link.StdDev);
            int maxDistance = link.Distance + threshold;
            int maxExtension = maxDistance + end.Seq.Length;

            var tree = new SgaSearchTree<SgaVertex, SgaEdge>(start, end, link.Antisense, maxExtension, 10000,
                (v, dir) => v.GetEdges(dir), e => e.End, e => !e.Twin.Antisense, e => e.SeqLen);
            bool stepping;
            do
                stepping = tree.StepOnce();
            while (stepping);
            var walks = tree.Aborted ? new List<List<SgaEdge>>() : tree.WalksToGoal();

            int valid = 0, closestCount = 0, selected = -1, closest = int.MaxValue;
            for (int i = 0; i < walks.Count; i++)
            {
                var walk = walks[i];
                if (walk.Count == 0)
                    continue;
                bool orientation = false;
                foreach (var e in walk)
                    orientation ^= e.Reverse;
                if (orientation != link.Reverse)
                    continue;
                int distance = walk.Sum(e => e.SeqLen) - walk[^1].End.Seq.Length;
                int diff = Math.Abs(link.Distance - distance);
                if (diff > threshold)
                    continue;
                valid++;
                if (diff < closest)
                {
                    selected = i;
                    closest = diff;
                    closestCount = 1;
                }
                else if (diff == closest)
                {
                    closestCount++;
                }
            }

            bool use = valid > 0 && mode switch
            {
                SgaGraphResolveMode.BestAny => true,
                SgaGraphResolveMode.BestUnique => closestCount == 1,
                _ => valid == 1,
            };
            if (!use)
                return null;

            // SGWalk::getString(SGWT_EXTENSION)
            var chosen = walks[selected];
            var sb = new StringBuilder();
            bool current = false;
            bool reverseAll = chosen[0].Antisense;
            foreach (var e in chosen)
            {
                string label = e.Label;
                if (current)
                    label = ReverseComplement(label);
                if (reverseAll)
                    label = SgaReverse(label);
                sb.Append(label);
                if (e.Reverse)
                    current = !current;
            }

            placed.Add(start.Id);
            foreach (var e in chosen)
                placed.Add(e.End.Id);
            string extension = sb.ToString();
            return reverseAll ? SgaReverse(extension) : extension;
        }
    }

    #endregion
}
