using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// SGA ASQG text: reader (SGUtil::loadASQG record loop with ASQG::HeaderRecord / VertexRecord / EdgeRecord::parse, SQG::tokenizeRecord / TagValue::fromString,
// Overlap / Match / SeqCoord / Interval stream extraction) and writer (Bigraph::writeASQG, HeaderRecord / VertexRecord / EdgeRecord::write, SQG::TagValue::toTagString).
// Sources opened as text (jts/sga master, raw.githubusercontent.com, nothing built or run): src/StringGraph/SGUtil.cpp, src/SQG/ASQG.cpp + ASQG.h, src/SQG/SQG.h + SQG.cpp,
// src/Bigraph/Bigraph.cpp (writeASQG) + Edge.cpp (getMatch / getOverlap), src/Util/Match.cpp + SeqCoord.cpp + Util.cpp (split).

/// <summary>A parsed ASQG file: the graph parameters of the header, the <c>VT</c> vertices and the <c>ED</c> overlaps in file order.</summary>
/// <param name="Options">Header values (<c>OL</c>, <c>ER</c>, <c>CN</c>, <c>TE</c>) and the load parameters of <c>SGUtil::loadASQG</c>.</param>
/// <param name="Vertices">The <c>VT</c> records.</param>
/// <param name="Overlaps">The <c>ED</c> records (all of them; <see cref="SgaGraphOptions.LoadMinOverlap"/> filters when the graph is built).</param>
/// <param name="Warnings">stderr messages of <c>loadASQG</c> (no <c>TE</c> tag: <c>Warning: ASQG does not have transitive tag</c>).</param>
public sealed record SgaAsqgFile(SgaGraphOptions Options, IReadOnlyList<SgaVertexInput> Vertices, IReadOnlyList<SgaOverlapInput> Overlaps, IReadOnlyList<string> Warnings);

/// <summary>Result of <see cref="SequenceAssembler.ProcessSgaAsqg"/>: the processed graph and its ASQG text.</summary>
/// <param name="Graph">The graph after <c>SGUtil::loadASQG</c> and the containment rounds.</param>
/// <param name="Asqg">The graph written as <c>Bigraph::writeASQG</c> does (tab-separated records, header, vertices, edges).</param>
/// <param name="Warnings">The warnings of <see cref="SequenceAssembler.ParseAsqg"/>.</param>
public sealed record SgaAsqgRun(SgaGraphResult Graph, string Asqg, IReadOnlyList<string> Warnings);

public static partial class SequenceAssembler
{
    #region ASQG reader and writer

    /// <summary>
    /// Reads ASQG text as <c>SGUtil::loadASQG</c> does before building the graph: lines in order, the record type is the first two characters (<c>HT</c>, <c>VT</c>, <c>ED</c>; anything
    /// else, or a line shorter than two characters, aborts SGA), fields are tab separated; the header tags <c>OL:i:</c>, <c>ER:f:</c>, <c>CN:i:</c> and <c>TE:i:</c> are read as the first two
    /// characters of a field select them (tag values are <c>tag:type:value</c>), a vertex record is <c>VT id seq [SS:i:n]</c> and an edge record <c>ED</c> followed by the overlap
    /// <c>id1 id2 s1 e1 l1 s2 e2 l2 isReverse numDiff</c> as one space-separated field. Stages: a header only before the first vertex, a vertex only before the first edge, an edge only after a vertex.
    /// </summary>
    /// <param name="text">ASQG text.</param>
    /// <param name="minOverlap">The <c>-m</c> argument of <c>loadASQG</c> (default 0).</param>
    /// <param name="maxEdges">The <c>--max-edges</c> argument (default 128).</param>
    /// <param name="exactMode"><c>sga assemble --exact</c>.</param>
    /// <returns>The vertices, overlaps and graph options.</returns>
    /// <exception cref="FormatException">Where SGA prints an error and exits: unknown or too short record, misplaced record, incomplete record, bad tag.</exception>
    public static SgaAsqgFile ParseAsqg(string text, int minOverlap = 0, int maxEdges = 128, bool exactMode = false)
    {
        ArgumentNullException.ThrowIfNull(text);
        var vertices = new List<SgaVertexInput>();
        var overlaps = new List<SgaOverlapInput>();
        var warnings = new List<string>();
        int stage = 0, lineNo = 0;
        int? overlapTag = null, containmentTag = null, transitiveTag = null;
        double errorRate = 0.0;
        // std::getline: lines end at '\n'; a final line without '\n' is a line, an empty last piece (text ending in '\n') is not.
        var lines = text.Split('\n').ToList();
        if (lines.Count > 0 && lines[^1].Length == 0) lines.RemoveAt(lines.Count - 1);
        foreach (string record in lines)
        {
            if (record.Length < 2) throw new FormatException($"ASQG line {lineNo}: record does not have a valid record-type tag.");
            string tag = record[..2];
            string[] tokens = record.Split('\t');
            switch (tag)
            {
                case "HT":
                    if (stage != 0) throw new FormatException($"Unexpected header record found at line {lineNo}.");
                    foreach (string t in tokens.Skip(1))
                    {
                        string f = t.Length >= 2 ? t[..2] : t;
                        if (f == "OL") overlapTag = (int)ParseAsqgTag(t, 'i');
                        else if (f == "ER") errorRate = ParseAsqgTag(t, 'f');
                        else if (f == "CN") containmentTag = (int)ParseAsqgTag(t, 'i');
                        else if (f == "TE") transitiveTag = (int)ParseAsqgTag(t, 'i');
                    }

                    break;
                case "VT":
                    if (stage == 0) stage = 1;
                    if (stage != 1) throw new FormatException($"Unexpected vertex record found at line {lineNo}.");
                    if (tokens.Length < 3) throw new FormatException($"ASQG line {lineNo}: vertex record is incomplete.");
                    bool ss = false;
                    foreach (string t in tokens.Skip(3))
                        if (t.Length >= 2 && t[..2] == "SS") ss = (int)ParseAsqgTag(t, 'i') == 1;
                    vertices.Add(new SgaVertexInput(tokens[1], tokens[2], ss));
                    break;
                case "ED":
                    if (stage == 1) stage = 2;
                    if (stage != 2) throw new FormatException($"Unexpected edge record found at line {lineNo}.");
                    if (tokens.Length < 2) throw new FormatException($"ASQG line {lineNo}: edge record is incomplete.");
                    overlaps.Add(ParseAsqgOverlap(tokens[1], lineNo));
                    break;
                default:
                    throw new FormatException($"Unknown ASQG file record tag: {tag}");
            }

            lineNo++;
        }

        if (transitiveTag is null) warnings.Add("Warning: ASQG does not have transitive tag");
        // loadASQG sets the flags while reading the header; a header-less file keeps Bigraph's defaults (no error rate tag: setErrorRate is not called).
        var options = new SgaGraphOptions(
            ErrorRate: (double)(float)errorRate, MinOverlap: overlapTag ?? 0, HasTransitive: transitiveTag is null || transitiveTag != 0, ExactMode: exactMode,
            LoadMinOverlap: minOverlap, MaxEdges: maxEdges, HasContainmentHeader: containmentTag is null ? null : containmentTag != 0);
        return new SgaAsqgFile(options, vertices, overlaps, warnings);
    }

    /// <summary><c>SQG::TagValue::fromString</c>: <c>tag:type:value</c> (three <c>:</c>-separated tokens), the value extracted like <c>operator&gt;&gt;</c> of an int or a float.</summary>
    private static double ParseAsqgTag(string field, char type)
    {
        string[] parts = field.Split(':');
        if (parts.Length != 3) throw new FormatException($"Incorrect format for tagged value: {field}");
        string v = parts[2];
        // stringstream extraction: the longest numeric prefix (int: optional sign and digits; float: strtod grammar)
        int i = 0;
        if (i < v.Length && (v[i] == '+' || v[i] == '-')) i++;
        int digits = i;
        while (i < v.Length && char.IsAsciiDigit(v[i])) i++;
        if (type == 'f')
        {
            if (i < v.Length && v[i] == '.') { i++; while (i < v.Length && char.IsAsciiDigit(v[i])) i++; }
            if (i < v.Length && (v[i] == 'e' || v[i] == 'E'))
            {
                int j = i + 1;
                if (j < v.Length && (v[j] == '+' || v[j] == '-')) j++;
                int d0 = j;
                while (j < v.Length && char.IsAsciiDigit(v[j])) j++;
                if (j > d0) i = j;
            }
        }

        if (i == digits || !double.TryParse(v[..i], NumberStyles.Float, CultureInfo.InvariantCulture, out double r))
            throw new FormatException($"Tagged value is not a number: {field}");
        return type == 'f' ? (double)(float)r : r;
    }

    /// <summary><c>operator&gt;&gt;(istream, Overlap)</c>: <c>id1 id2</c> then two <c>SeqCoord</c>s (<c>start end seqlen</c>), <c>isReverse</c> and <c>numDiff</c>.</summary>
    private static SgaOverlapInput ParseAsqgOverlap(string field, int lineNo)
    {
        string[] t = field.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (t.Length < 10) throw new FormatException($"ASQG line {lineNo}: the overlap of an edge record needs 10 fields, got {t.Length}.");
        int N(int k) => int.TryParse(t[k], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v) ? v : throw new FormatException($"ASQG line {lineNo}: '{t[k]}' is not an integer.");
        return new SgaOverlapInput(t[0], t[1], N(2), N(3), N(4), N(5), N(6), N(7), N(8) != 0, N(9));
    }

    /// <summary>
    /// <c>sga assemble</c> up to the containment rounds on ASQG text: <see cref="ParseAsqg"/>, the graph model of <see cref="ProcessSgaStringGraph"/> and the ASQG text of the result
    /// (<c>Bigraph::writeASQG</c>).
    /// </summary>
    /// <param name="asqg">ASQG text.</param>
    /// <param name="minOverlap">The <c>-m</c> argument of <c>loadASQG</c>.</param>
    /// <param name="maxEdges">The <c>--max-edges</c> argument.</param>
    /// <param name="exactMode"><c>--exact</c>.</param>
    /// <param name="removeIdentical">Run <c>SGIdenticalRemoveVisitor</c> first (opt-in).</param>
    /// <param name="removeContained">Run <c>SGContainRemoveVisitor</c> rounds (default).</param>
    /// <param name="resolveSmallRepeatLength"><c>--resolve-small</c> (default 0 = off).</param>
    /// <param name="simplify"><c>Bigraph::simplify</c> after the small-repeat step (merge unbranched chains into contigs; default off).</param>
    /// <param name="smoothingRounds"><c>--bubble</c>: <c>SGSmoothingVisitor</c> rounds after the first simplify (implies <paramref name="simplify"/>; default 0 = off, SGA default 3).</param>
    /// <param name="maxBubbleDivergence"><c>-d</c> (default 0.05f).</param>
    /// <param name="maxBubbleGapDivergence"><c>-g</c> (default 0.01f).</param>
    /// <param name="maxBubbleIndelLength"><c>--max-indel</c> (default 20).</param>
    /// <returns>The graph result, the written ASQG and the warnings.</returns>
    public static SgaAsqgRun ProcessSgaAsqg(
        string asqg, int minOverlap = 0, int maxEdges = 128, bool exactMode = false, bool removeIdentical = false, bool removeContained = true, int resolveSmallRepeatLength = 0, bool simplify = false,
        int smoothingRounds = 0, double maxBubbleDivergence = 0.05f, double maxBubbleGapDivergence = 0.01f, int maxBubbleIndelLength = 20)
    {
        var file = ParseAsqg(asqg, minOverlap, maxEdges, exactMode);
        var run = RunSgaGraph(file.Vertices, file.Overlaps, file.Options with { ResolveSmallRepeatLength = resolveSmallRepeatLength, Simplify = simplify,
            SmoothingRounds = smoothingRounds, MaxBubbleDivergence = maxBubbleDivergence, MaxBubbleGapDivergence = maxBubbleGapDivergence, MaxBubbleIndelLength = maxBubbleIndelLength }, removeIdentical, removeContained);
        return new SgaAsqgRun(run.G.ToResult(run.Rounds, run.Identical, run.Contained, run.Dups), run.G.WriteAsqg(), file.Warnings);
    }

    /// <summary>C++ <c>ostream &lt;&lt; float</c> (default precision 6, <c>%g</c>): fixed or exponent form with trailing zeros removed.</summary>
    private static string FormatCFloat(float value)
    {
        double v = value;
        if (v == 0) return BitConverter.DoubleToInt64Bits(v) < 0 ? "-0" : "0";
        if (double.IsNaN(v)) return "nan";
        if (double.IsInfinity(v)) return v > 0 ? "inf" : "-inf";
        string e = v.ToString("E5", CultureInfo.InvariantCulture); // d.ddddde+XXX, correctly rounded to 6 significant digits
        int pos = e.IndexOf('E');
        int exp = int.Parse(e[(pos + 1)..], CultureInfo.InvariantCulture);
        string mant = e[..pos];
        if (exp < -4 || exp >= 6)
        {
            mant = mant.Contains('.') ? mant.TrimEnd('0').TrimEnd('.') : mant;
            return mant + "e" + (exp < 0 ? "-" : "+") + Math.Abs(exp).ToString("00", CultureInfo.InvariantCulture);
        }

        string fixedText = v.ToString("F" + Math.Max(0, 5 - exp).ToString(CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);
        return fixedText.Contains('.') ? fixedText.TrimEnd('0').TrimEnd('.') : fixedText;
    }

    #endregion
}
