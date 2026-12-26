// SPDX-License-Identifier: GPL-2.0-or-later
// ProbCons 1.12 (Do, Mahabhashyam, Brudno, Batzoglou 2005) is in the public domain: CompareToRef.cc, ProjectPairwise.cc and MakeGnuPlot.cc are restated here.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;

using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.TCoffee;

// =====================================================================================================================
// The programs shipped with ProbCons (package probcons-extra: pc-compare, pc-project, pc-makegnuplot).
// =====================================================================================================================
public static partial class ProbConsProgram
{
    private const string CompareUsage = "Usage: score TEST_ALIGNMENT REFERENCE_ALIGNMENT [BALIBASE_ANNOT_FILE] [-col] [-core] [-caps] [-annot FILENAME]\n";
    private const string ProjectUsage = "Usage: project ALIGNMENT [-nocompressgaps]\n";
    private const string GnuPlotUsage = "Usage: makegnuplot annotscores [refscores]\n";

    /// <summary>The name of the file <see cref="RunMakeGnuPlot"/> writes.</summary>
    public const string GnuPlotScriptName = "temporary_gnuplot_script";

    private sealed record Row(string Header, string Residues);

    private static ProbConsProgramResult Failed(StringBuilder err, string message, Dictionary<string, string> outFiles)
    {
        err.Append(message).Append('\n');
        return new ProbConsProgramResult(1, string.Empty, err.ToString(), outFiles);
    }

    // `MultiSequence (filename)`: LoadMFA keeping the gaps
    private static List<Row> ReadAlignmentRows(string file, IReadOnlyDictionary<string, string> files)
    {
        if (!files.TryGetValue(file, out var text))
            throw new ArgumentException("ERROR: Could not open file '" + file + "' for reading.");
        var names = new List<string>();
        var residues = new List<string>();
        LoadMfa(text, names, residues, stripGaps: false);
        return names.Select((n, i) => new Row(n, residues[i])).ToList();
    }

    // ---------- compare (CompareToRef.cc) ----------

    /// <summary>
    /// <c>pc-compare TEST REFERENCE [BALIBASE_ANNOT_FILE] [-col] [-core] [-caps] [-annot FILE]</c> (ProbCons <c>compare</c>): the line <c>name TP TP+FN TP+FP fD fM</c> of the residue pairs (or, with <c>-col</c>, the columns)
    /// of the test alignment found in the reference. Sequences are matched by their full header; <c>-core</c> counts only reference pairs of core residues (<c>h</c>; upper case with <c>-caps</c>; the <c>BPOS</c> ranges of
    /// a BAliBASE annotation file given as a further argument); <c>-annot</c> writes the percentage of correct pairs of every test column.
    /// </summary>
    /// <remarks>Where the program reads outside its arrays or a freed sequence (a row shorter than the first one, a BPOS range outside the first reference sequence, no sequence in common with <c>-col</c> or <c>-annot</c>,
    /// <c>-annot</c> without a name) the result has exit status 1. A test file that cannot be opened is reported and the reference is counted alone, as in the program.</remarks>
    /// <param name="arguments">The command-line arguments (without the program name).</param>
    /// <param name="files">Input files (name to text).</param>
    /// <param name="cancellationToken">Cancellation.</param>
    public static ProbConsProgramResult RunCompare(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string>? files = null, CancellationToken cancellationToken = default)
    {
        SequenceAligner.RequireProgramCall(arguments, files);
        using var cancelScope = AlignmentCancellation.Enter(cancellationToken);
        files ??= new Dictionary<string, string>();
        var err = new StringBuilder();
        var outFiles = new Dictionary<string, string>();
        if (arguments.Count < 2) return Failed(err, CompareUsage.TrimEnd('\n'), outFiles);
        try
        {
            List<Row>? test = null;
            if (files.ContainsKey(arguments[0])) test = ReadAlignmentRows(arguments[0], files);
            else err.Append("ERROR: Could not open file '").Append(arguments[0]).Append("' for reading.\n"); // the program goes on without a test alignment
            var reference = ReadAlignmentRows(arguments[1], files);

            bool core = false, columns = false, caps = false;
            string? annotationFile = null;
            HashSet<int>? coreColumns = null;
            int next = 2;
            while (next < arguments.Count)
            {
                string argument = arguments[next++];
                switch (argument)
                {
                    case "-core": core = true; break;
                    case "-col": columns = true; break;
                    case "-caps": caps = true; break;
                    case "-annot":
                        if (next >= arguments.Count) throw new ArgumentException("ERROR: -annot without a file name (the program aborts)");
                        annotationFile = arguments[next++];
                        break;
                    default:
                        coreColumns ??= new HashSet<int>();
                        ReadBaliAnnotation(argument, files, reference[0].Residues, coreColumns);
                        break;
                }
            }

            if (columns) annotationFile = null;
            if (test != null)
            {
                var referenceHeaders = reference.Select(r => r.Header).ToHashSet(StringComparer.Ordinal);
                test.RemoveAll(r => !referenceHeaders.Contains(r.Header));
                var testHeaders = test.Select(r => r.Header).ToHashSet(StringComparer.Ordinal);
                reference.RemoveAll(r => !testHeaders.Contains(r.Header));
                SortByHeader(test);
                SortByHeader(reference);
            }

            bool IsCore(char c, int column)
            {
                if (c == '-') return false;
                if (coreColumns != null) return coreColumns.Contains(column);
                return caps ? char.IsAsciiLetterUpper(c) : c == 'h';
            }

            var annotation = new List<int>();
            int tp, tpfn, tpfp;
            if (columns)
            {
                var referenceColumns = ComputeColumns(reference, core ? IsCore : null);
                var testColumns = test == null ? new HashSet<string>() : ComputeColumns(test, null);
                (tp, tpfn, tpfp) = (testColumns.Count(referenceColumns.Contains), referenceColumns.Count, testColumns.Count);
            }
            else if (test != null && reference.Count == 0 && annotationFile == null)
            {
                (tp, tpfn, tpfp) = (0, 0, 0); // no name in common: there is no pair to count
            }
            else
            {
                var referencePairs = ComputePairs(reference, core ? IsCore : null, null, null);
                var testPairs = new HashSet<(int, int)>();
                if (test != null)
                    testPairs = annotationFile == null ? ComputePairs(test, null, null, null) : ComputePairs(test, null, referencePairs, annotation);
                (tp, tpfn, tpfp) = (testPairs.Count(referencePairs.Contains), referencePairs.Count, testPairs.Count);
            }

            static string Ratio(int part, int whole) => whole == 0 ? "-nan" : CFormat.General((double)part / whole, 6);
            var line = new StringBuilder(ProgramName(arguments[1]));
            line.Append(' ').Append(tp).Append(' ').Append(tpfn).Append(' ').Append(tpfp).Append(' ').Append(Ratio(tp, tpfn)).Append(' ').Append(Ratio(tp, tpfp)).Append('\n');
            if (annotationFile != null)
                outFiles[annotationFile] = string.Concat(annotation.Select(v => v.ToString(CultureInfo.InvariantCulture) + "\n"));
            return new ProbConsProgramResult(0, line.ToString(), err.ToString(), outFiles);
        }
        catch (ArgumentException e)
        {
            return Failed(err, e.Message.StartsWith("ERROR: ", StringComparison.Ordinal) ? e.Message : "ERROR: " + e.Message, outFiles);
        }
    }

    // `GetName`: the file name without directory and extension
    private static string ProgramName(string path)
    {
        int start = path.LastIndexOf('/') + 1;
        int end = path.LastIndexOf('.');
        if (end < start) end = path.Length;
        return path[start..end];
    }

    // `SortByHeader`: the program's exchange sort (equal headers can change their order)
    private static void SortByHeader(List<Row> rows)
    {
        for (int i = 0; i < rows.Count - 1; i++)
            for (int j = i + 1; j < rows.Count; j++)
                if (string.CompareOrdinal(rows[i].Header, rows[j].Header) > 0)
                    (rows[i], rows[j]) = (rows[j], rows[i]);
    }

    // the "BPOS b=e ..." lines of a BAliBASE annotation file: columns of the first reference sequence from residue b to residue e
    private static void ReadBaliAnnotation(string file, IReadOnlyDictionary<string, string> files, string first, HashSet<int> coreColumns)
    {
        if (!files.TryGetValue(file, out var text)) throw new ArgumentException("ERROR: Could not read BAliBASE annotation file.");
        var mapping = new List<int> { 0 };
        for (int i = 0; i < first.Length; i++)
            if (first[i] != '-')
                mapping.Add(i + 1);
        foreach (var line in text.Split('\n'))
        {
            if (line.Length > 9999) break; // getline into 10000 bytes fails: the rest of the file is not read
            var tokens = line.Split(new[] { ' ', '\t', '\r', '\f', '\v' }, StringSplitOptions.RemoveEmptyEntries);
            if (tokens.Length == 0 || tokens[0] != "BPOS") continue;
            foreach (var token in tokens.Skip(1))
            {
                int pos = 0;
                if (!ScanInt(token, ref pos, out int begin) || pos >= token.Length || token[pos++] != '=' || !ScanInt(token, ref pos, out int end)) continue;
                if (begin < 0 || begin >= mapping.Count || end < 0 || end >= mapping.Count)
                    throw new ArgumentException("ERROR: BPOS " + token + " is outside the first reference sequence (the program reads outside its array)");
                for (int c = mapping[begin]; c <= mapping[end]; c++) coreColumns.Add(c);
            }
        }
    }

    // `%d` of sscanf and `>>` of an int: blanks, sign, digits
    private static bool ScanInt(string text, ref int pos, out int value)
    {
        value = 0;
        while (pos < text.Length && IsSpace(text[pos])) pos++;
        int start = pos;
        if (pos < text.Length && text[pos] is '+' or '-') pos++;
        int digits = pos;
        while (pos < text.Length && char.IsAsciiDigit(text[pos])) pos++;
        return pos > digits && int.TryParse(text.AsSpan(start, pos - start), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out value);
    }

    private static int RowLength(List<Row> rows)
    {
        if (rows.Count == 0) throw new ArgumentException("ERROR: no sequence in common (the program reads a missing sequence)");
        int length = rows[0].Residues.Length;
        if (rows.Any(r => r.Residues.Length < length)) throw new ArgumentException("ERROR: a row is shorter than the first one (the program reads past its end)");
        return length;
    }

    // `ComputePairs`; isCore restricts the pairs (reference with -core); with annotation the share of correct pairs per column is collected
    private static HashSet<(int, int)> ComputePairs(List<Row> rows, Func<char, int, bool>? isCore, HashSet<(int, int)>? referencePairs, List<int>? annotation)
    {
        int n = rows.Count, length = RowLength(rows);
        var pairs = new HashSet<(int, int)>();
        var counter = new int[n];
        for (int i = 0; i < length; i++)
        {
            AlignmentCancellation.ThrowIfRequested();
            for (int j = 0; j < n; j++)
                if (rows[j].Residues[i] != '-')
                    counter[j]++;
            int good = 0, total = 0;
            for (int j = 0; j < n - 1; j++)
                for (int k = j + 1; k < n; k++)
                {
                    char x = rows[j].Residues[i], y = rows[k].Residues[i];
                    if (x == '-' || y == '-') continue;
                    if (isCore != null && (!isCore(x, i + 1) || !isCore(y, i + 1))) continue;
                    var pair = (unchecked((10000 * j) + counter[j]), unchecked((10000 * k) + counter[k]));
                    if (annotation != null)
                    {
                        total++;
                        if (referencePairs!.Contains(pair)) good++;
                    }

                    pairs.Add(pair);
                }

            annotation?.Add(total == 0 ? 0 : 100 * good / total);
        }

        return pairs;
    }

    // `ComputeColumns`; isCore (reference with -core) keeps only the columns with a core residue
    private static HashSet<string> ComputeColumns(List<Row> rows, Func<char, int, bool>? isCore)
    {
        int n = rows.Count, length = RowLength(rows);
        var result = new HashSet<string>(StringComparer.Ordinal);
        var counter = new int[n];
        var key = new StringBuilder();
        for (int i = 0; i < length; i++)
        {
            AlignmentCancellation.ThrowIfRequested();
            bool use = isCore == null;
            key.Clear();
            for (int j = 0; j < n; j++)
            {
                char c = rows[j].Residues[i];
                if (c != '-') counter[j]++;
                if (isCore != null && isCore(c, i + 1)) use = true;
                key.Append(c == '-' ? -1 : counter[j]).Append(',');
            }

            if (use) result.Add(key.ToString());
        }

        return result;
    }

    // ---------- project (ProjectPairwise.cc) ----------

    /// <summary>
    /// <c>pc-project ALIGNMENT [-nocompressgaps]</c> (ProbCons <c>project</c>): every pair of the alignment as a FASTA file <c>name1-name2.fasta</c>, without the columns in which both have a gap
    /// (kept with <c>-nocompressgaps</c>). A name with <c>/</c> or a file name longer than 255 bytes gives no file, as in the program; a later pair with the same file name replaces the earlier one.
    /// </summary>
    /// <param name="arguments">The command-line arguments (without the program name).</param>
    /// <param name="files">Input files (name to text).</param>
    /// <param name="cancellationToken">Cancellation.</param>
    public static ProbConsProgramResult RunProject(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string>? files = null, CancellationToken cancellationToken = default)
    {
        SequenceAligner.RequireProgramCall(arguments, files);
        using var cancelScope = AlignmentCancellation.Enter(cancellationToken);
        files ??= new Dictionary<string, string>();
        var err = new StringBuilder();
        var outFiles = new Dictionary<string, string>();
        if (arguments.Count < 1) return Failed(err, ProjectUsage.TrimEnd('\n'), outFiles);
        bool compress = true;
        for (int i = 1; i < arguments.Count; i++)
        {
            if (arguments[i] != "-nocompressgaps") return Failed(err, "Unrecognized option: " + arguments[i], outFiles);
            compress = false;
        }

        try
        {
            var rows = ReadAlignmentRows(arguments[0], files);
            long written = 0;
            for (int i = 0; i < rows.Count; i++)
                for (int j = i + 1; j < rows.Count; j++)
                {
                    AlignmentCancellation.ThrowIfRequested();
                    string a = rows[i].Residues, b = rows[j].Residues;
                    if (compress)
                    {
                        if (b.Length < a.Length) throw new ArgumentException("ERROR: a row is shorter than an earlier one (the program reads past its end)");
                        var keptA = new StringBuilder();
                        var keptB = new StringBuilder();
                        for (int c = 0; c < a.Length; c++)
                        {
                            if (a[c] == '-' && b[c] == '-') continue;
                            keptA.Append(a[c]);
                            keptB.Append(b[c]);
                        }

                        (a, b) = (keptA.ToString(), keptB.ToString());
                    }

                    string name = rows[i].Header + "-" + rows[j].Header + ".fasta";
                    if (name.Contains('/') || Encoding.UTF8.GetByteCount(name) > 255) continue;
                    string text = WriteMfa(new[] { rows[i].Header, rows[j].Header }, new[] { a, b });
                    written += text.Length;
                    if (written > MaxProjectionCharacters)
                        throw new ArgumentException("ERROR: the pairwise files would exceed " + MaxProjectionCharacters.ToString(CultureInfo.InvariantCulture) + " characters");
                    outFiles[name] = text;
                }

            return new ProbConsProgramResult(0, string.Empty, err.ToString(), outFiles);
        }
        catch (ArgumentException e)
        {
            return Failed(err, e.Message.StartsWith("ERROR: ", StringComparison.Ordinal) ? e.Message : "ERROR: " + e.Message, outFiles);
        }
    }

    // bound of the files held in memory by RunProject (the number of files grows with the square of the number of sequences)
    private const long MaxProjectionCharacters = 200_000_000;

    // ---------- makegnuplot (MakeGnuPlot.cc) ----------

    /// <summary>
    /// <c>pc-makegnuplot ANNOTSCORES [REFSCORES]</c> (ProbCons <c>makegnuplot</c>): the gnuplot script <see cref="GnuPlotScriptName"/> of the column reliability scores (the numbers of the files written by
    /// <c>probcons -annot</c> or <c>pc-compare -annot</c>). The program then runs <c>gnuplot</c> on the script to draw <c>reliability.ps</c>; no external program is run here.
    /// </summary>
    /// <param name="arguments">The command-line arguments (without the program name).</param>
    /// <param name="files">Input files (name to text).</param>
    public static ProbConsProgramResult RunMakeGnuPlot(IReadOnlyList<string> arguments, IReadOnlyDictionary<string, string>? files = null)
    {
        SequenceAligner.RequireProgramCall(arguments, files);
        files ??= new Dictionary<string, string>();
        var err = new StringBuilder();
        var outFiles = new Dictionary<string, string>();
        if (arguments.Count == 0 || arguments.Count > 2) return Failed(err, GnuPlotUsage.TrimEnd('\n'), outFiles);
        if (!files.TryGetValue(arguments[0], out var data)) return Failed(err, "ERROR: Could not open file " + arguments[0], outFiles);
        int count = 0, pos = 0;
        while (ScanInt(data, ref pos, out _)) count++;
        var script = new StringBuilder();
        script.Append("set title \"Column Reliability Scores\"\nset xlabel \"Alignment Position\"\nset ylabel \"Column Reliability\"\n")
            .Append("set xr [1:").Append(count.ToString(CultureInfo.InvariantCulture)).Append("]\nset term postscript enhanced color\nset output \"reliability.ps\"\n");
        if (arguments.Count == 2)
            script.Append("set style fill solid 0.5 noborder\nplot \"").Append(arguments[1]).Append("\" title \"actual\" with boxes lt 2, \\\n     \"")
                .Append(arguments[0]).Append("\" title \"predicted\" with histeps lt 1 lw 3\n");
        else
            script.Append("plot \"").Append(arguments[0]).Append("\" title \"predicted\" with histeps lt 1 lw 3\n");
        outFiles[GnuPlotScriptName] = script.ToString();
        return new ProbConsProgramResult(0, string.Empty, err.ToString(), outFiles);
    }
}
