using System.Globalization;
using System.Text.RegularExpressions;
using SuffixTree;

namespace SuffixTree.Esa.Tests.S3;

/// <summary>
/// The second parser of the recorded <c>mummer</c> and <c>mgaps</c> texts: a pattern match per line (anchored regular expressions) where the loader splits the line at blanks. A line that matches no pattern
/// is an error, never skipped. It shares no code with <see cref="MummerCorpus"/> except <see cref="RecordedCluster.Create"/> (the extent formula, which a test recomputes independently).
/// </summary>
public static partial class MummerTextTwin
{
    [GeneratedRegex(@"^>\s*\S+(\s+Reverse)?\s*$")]
    private static partial Regex Header();

    [GeneratedRegex(@"^\s*(\d+)\s+(\d+)\s+(\d+)\s*$")]
    private static partial Regex MatchLine();

    [GeneratedRegex(@"^\s*(\d+)\s+(\d+)\s+(\d+)\s+(none|-\d+)\s+(-|\d+)\s+(-|\d+)\s*$")]
    private static partial Regex GapLine();

    private static int Int(Group g) => int.Parse(g.Value, CultureInfo.InvariantCulture);

    /// <summary>The matches of a <c>mummer</c> text.</summary>
    public static IReadOnlyList<RecordedMatch> ParseMatches(string text)
    {
        var result = new List<RecordedMatch>();
        bool reverse = false;
        foreach (string line in text.Split('\n'))
        {
            if (line.Length == 0) continue;
            Match h = Header().Match(line);
            if (h.Success)
            {
                reverse = h.Groups[1].Success;
                continue;
            }

            Match m = MatchLine().Match(line);
            if (!m.Success) throw new FormatException("A line of the mummer text matches no pattern: " + line);
            result.Add(new RecordedMatch(reverse, Int(m.Groups[1]), Int(m.Groups[2]), Int(m.Groups[3])));
        }

        return result;
    }

    /// <summary>The clusters of an <c>mgaps</c> text.</summary>
    public static IReadOnlyList<RecordedCluster> ParseClusters(string text, int queryLength)
    {
        var clusters = new List<RecordedCluster>();
        var lines = new List<ClusterLine>();
        bool reverse = false;
        foreach (string line in text.Split('\n').Append("#"))
        {
            if (line.Length == 0) continue;
            Match h = Header().Match(line);
            if (h.Success || line == "#")
            {
                if (lines.Count > 0) clusters.Add(RecordedCluster.Create(reverse, [.. lines], queryLength));
                lines.Clear();
                if (h.Success) reverse = h.Groups[1].Success;
                continue;
            }

            Match m = GapLine().Match(line);
            if (!m.Success) throw new FormatException("A line of the mgaps text matches no pattern: " + line);
            lines.Add(new ClusterLine(new RecordedMatch(reverse, Int(m.Groups[1]), Int(m.Groups[2]), Int(m.Groups[3])),
                m.Groups[4].Value == "none" ? null : Int(m.Groups[4]), m.Groups[5].Value == "-" ? null : Int(m.Groups[5]), m.Groups[6].Value == "-" ? null : Int(m.Groups[6])));
        }

        return clusters;
    }
}

/// <summary>The replay of a recorded mgaps row by the definitions (R4): the matches of the row's mode on both strands, as recorded matches.</summary>
public static class MummerReplay
{
    /// <summary>The matches by the existing definition-level code over the reference and over the reverse complement of the query.</summary>
    public static IReadOnlyList<StrandMatch> ByDefinition(MgapsRow row)
    {
        string reference = row.References[0].Sequence, query = row.Queries[0].Sequence;
        int l = row.Args.MinMatch;
        return row.Mode switch
        {
            "-maxmatch" => StrandsByDefinition.Mems(reference, query, l, OracleStrandMode.Both, OracleAlphabet.Dna),
            "-mum" => StrandsByDefinition.Mums(reference, query, l, MumUniqueness.Both, OracleStrandMode.Both, OracleAlphabet.Dna),
            _ => StrandsByDefinition.Mums(reference, query, l, MumUniqueness.Reference, OracleStrandMode.Both, OracleAlphabet.Dna),
        };
    }

    /// <summary>The matches by the independent diagonal-run twin.</summary>
    public static IReadOnlyList<StrandMatch> ByTwin(MgapsRow row)
    {
        string reference = row.References[0].Sequence, query = row.Queries[0].Sequence;
        int l = row.Args.MinMatch;
        return row.Mode switch
        {
            "-maxmatch" => StrandsTwin.Mems(reference, query, l, OracleStrandMode.Both, OracleAlphabet.Dna),
            "-mum" => StrandsTwin.Mums(reference, query, l, MumUniqueness.Both, OracleStrandMode.Both, OracleAlphabet.Dna),
            _ => StrandsTwin.Mums(reference, query, l, MumUniqueness.Reference, OracleStrandMode.Both, OracleAlphabet.Dna),
        };
    }

    /// <summary>Splits matches into the recorded form (1-based, query start on the strand searched) per strand.</summary>
    public static (HashSet<RecordedMatch> Forward, HashSet<RecordedMatch> Reverse) Split(IReadOnlyList<StrandMatch> matches)
        => ([.. matches.Where(m => m.Strand == OracleStrand.Forward).Select(m => new RecordedMatch(false, m.TextStart + 1, m.QueryStart + 1, m.Length))],
            [.. matches.Where(m => m.Strand == OracleStrand.Reverse).Select(m => new RecordedMatch(true, m.TextStart + 1, m.QueryStart + 1, m.Length))]);
}

/// <summary>The seeding of the alignments of a nucmer row by the anchors of the definitions (reported, not gated: the corpus records the final delta, not the anchors).</summary>
public sealed class NucoptsSeeding
{
    private NucoptsSeeding(int alignments, int seeded, int anchors)
    {
        Alignments = alignments;
        Seeded = seeded;
        Anchors = anchors;
    }

    /// <summary>The alignments of the recorded delta.</summary>
    public int Alignments { get; }

    /// <summary>The alignments that contain an anchor of the definitions (same strand, inside both intervals).</summary>
    public int Seeded { get; }

    /// <summary>The anchors that the definitions find (the references pooled with a separator, per query record and strand).</summary>
    public int Anchors { get; }

    private static string Fold(string s, char other) => new([.. s.Select(char.ToUpperInvariant).Select(c => c is 'A' or 'C' or 'G' or 'T' ? c : other)]);

    /// <summary>The anchors by definition (the pooled references, never-match letters for what is not A, C, G, T) and how many alignments contain one.</summary>
    public static NucoptsSeeding Analyze(NucoptsRow row)
    {
        // a non-ACGT letter of a reference becomes X and of a query N, so that the two never match each other (the NeverMatch letters of ADR-006 section 8)
        CollectionLayout pooled = CollectionsByDefinition.Build([.. row.References.Select(r => Fold(r.Sequence, 'X'))], '#');
        OracleStrandMode mode = row.Strand switch { "f" => OracleStrandMode.Forward, "r" => OracleStrandMode.Reverse, _ => OracleStrandMode.Both };
        var anchorsOf = new Dictionary<string, List<(int Ref, int Offset, int QueryStart, int Length, bool Reverse)>>(StringComparer.Ordinal);
        int anchors = 0;
        foreach (MummerRecord q in row.Queries)
        {
            string query = Fold(q.Sequence, 'N');
            IReadOnlyList<StrandMatch> matches = row.Mode switch
            {
                "maxmatch" => StrandsByDefinition.Mems(pooled.Text, query, row.MinMatch, mode, OracleAlphabet.Dna),
                "mum" => StrandsByDefinition.Mums(pooled.Text, query, row.MinMatch, MumUniqueness.Both, mode, OracleAlphabet.Dna),
                _ => StrandsByDefinition.Mums(pooled.Text, query, row.MinMatch, MumUniqueness.Reference, mode, OracleAlphabet.Dna),
            };
            var list = new List<(int, int, int, int, bool)>();
            foreach (StrandMatch m in matches)
            {
                if (!CollectionsByDefinition.TryDocumentOf(pooled, m.TextStart, out int d, out long o)) continue;
                list.Add((d, (int)o, m.ForwardQueryStart, m.Length, m.Strand == OracleStrand.Reverse));
            }

            anchorsOf[q.Name] = list;
            anchors += list.Count;
        }

        int seeded = 0;
        foreach (DeltaAlignment a in row.Alignments)
        {
            int refIndex = row.References.ToList().FindIndex(r => r.Name == a.Reference);
            if (!anchorsOf.TryGetValue(a.Query, out var list)) continue;
            int r0 = Math.Min(a.ReferenceStart, a.ReferenceEnd) - 1, r1 = Math.Max(a.ReferenceStart, a.ReferenceEnd);
            int q0 = Math.Min(a.QueryStart, a.QueryEnd) - 1, q1 = Math.Max(a.QueryStart, a.QueryEnd);
            if (list.Any(x => x.Ref == refIndex && x.Reverse == a.Reverse && x.Offset >= r0 && x.Offset + x.Length <= r1 && x.QueryStart >= q0 && x.QueryStart + x.Length <= q1)) seeded++;
        }

        return new NucoptsSeeding(row.Alignments.Count, seeded, anchors);
    }
}
