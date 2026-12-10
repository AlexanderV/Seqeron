// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.ClustalW;

/// <summary>Number formatting of the C++ streams the ClustalW tree code writes to (the numbers are printed in fixed notation: the streams are put into it by the first distance line).</summary>
internal static class ClustalWTreeFormat
{
    /// <summary><c>os &lt;&lt; setw(width) &lt;&lt; fixed &lt;&lt; setprecision(precision) &lt;&lt; value</c> (right aligned); a NaN prints as glibc prints the x86 default NaN, <c>-nan</c>.</summary>
    public static string Fixed(double value, int precision, int width = 0)
    {
        string text = CFormat.Fixed(value, precision);
        if (double.IsNaN(value))
            text = double.IsNegative(value) ? "-nan" : "nan";
        return text.PadLeft(width);
    }

    /// <summary><c>os &lt;&lt; setw(width) &lt;&lt; value</c> of an integer.</summary>
    public static string Int(long value, int width = 0) => value.ToString(CultureInfo.InvariantCulture).PadLeft(width);
}

/// <summary>
/// What <c>NJTree::generateTree</c> leaves in the <c>PhyloTree</c> it is given (the <c>treeDesc</c> rows: the leaves below each cycle's new node, <c>leftBranch</c>, <c>rightBranch</c>) and, when the tree is built verbose, the text it
/// writes to the <c>.nj</c> / <c>.njb</c> file. Rows and branches are 1-based as in the program.
/// </summary>
internal sealed class ClustalWNjTrace
{
    /// <summary>Creates a trace.</summary>
    /// <param name="verbose">Whether the program writes the cycle log (the clustal tree file is open).</param>
    public ClustalWNjTrace(bool verbose)
    {
        if (verbose)
            Log = new StringBuilder();
    }

    /// <summary>The cycle log, null when the program does not write one.</summary>
    public StringBuilder? Log { get; }

    /// <summary><c>treeDesc[row][column]</c>, (n + 1) x (n + 1).</summary>
    public int[,] TreeDesc { get; set; } = new int[0, 0];

    /// <summary><c>leftBranch</c>, n + 2 entries.</summary>
    public double[] LeftBranch { get; private set; } = [];

    /// <summary><c>rightBranch</c>, n + 2 entries.</summary>
    public double[] RightBranch { get; private set; } = [];

    /// <summary>The number of sequences.</summary>
    public int Count { get; private set; }

    internal void Begin(int n)
    {
        Count = n;
        TreeDesc = new int[n + 1, n + 1];
        LeftBranch = new double[n + 2];
        RightBranch = new double[n + 2];
    }

    internal void Join(int nc, int mini, int minj, double bi, double bj, bool iIsNode, bool jIsNode)
    {
        if (Log != null)
        {
            Log.Append("\n Cycle").Append(ClustalWTreeFormat.Int(nc, 4)).Append("     = ");
            Log.Append(iIsNode ? "Node:" : " SEQ:").Append(ClustalWTreeFormat.Int(mini, 4)).Append(" (").Append(ClustalWTreeFormat.Fixed(bi, 5, 9)).Append(") joins ");
            Log.Append(jIsNode ? "Node:" : " SEQ:").Append(ClustalWTreeFormat.Int(minj, 4)).Append(" (").Append(ClustalWTreeFormat.Fixed(bj, 5, 9)).Append(")\n");
        }

        LeftBranch[nc] = bi;
        RightBranch[nc] = bj;
        for (int i = 1; i <= Count; i++)
            TreeDesc[nc, i] = 0;
        Merge(nc, mini, iIsNode);
        Merge(nc, minj, jIsNode);
    }

    private void Merge(int nc, int index, bool isNode)
    {
        if (!isNode)
        {
            TreeDesc[nc, index] = 1;
            return;
        }

        for (int i = nc - 1; i >= 1; i--)
        {
            if (TreeDesc[i, index] != 1)
                continue;
            for (int j = 1; j <= Count; j++)
            {
                if (TreeDesc[i, j] == 1)
                    TreeDesc[nc, j] = 1;
            }

            break;
        }
    }

    internal void Last(int nc, int[] left, double[] branch, bool[] isNode)
    {
        int n = Count;
        LeftBranch[n - 2] = branch[0];
        LeftBranch[n - 1] = branch[1];
        LeftBranch[n] = branch[2];
        for (int i = 1; i <= n; i++)
            TreeDesc[n - 2, i] = 0;
        Log?.Append("\n Cycle").Append(ClustalWTreeFormat.Int(nc, 4)).Append(" (Last cycle, trichotomy):\n");
        for (int i = 1; i <= 3; i++)
        {
            int l = left[i - 1];
            if (isNode[i - 1])
            {
                Log?.Append("\n\t\t Node:").Append(ClustalWTreeFormat.Int(l, 4)).Append(" (").Append(ClustalWTreeFormat.Fixed(branch[i - 1], 5, 9)).Append(") ");
                for (int k = n - 3; k >= 1; k--)
                {
                    if (TreeDesc[k, l] != 1)
                        continue;
                    for (int j = 1; j <= n; j++)
                    {
                        if (TreeDesc[k, j] == 1)
                            TreeDesc[n - 2, j] = i;
                    }

                    break;
                }
            }
            else
            {
                Log?.Append("\n\t\t  SEQ:").Append(ClustalWTreeFormat.Int(l, 4)).Append(" (").Append(ClustalWTreeFormat.Fixed(branch[i - 1], 5, 9)).Append(") ");
                TreeDesc[n - 2, l] = i;
            }

            if (i < 3)
                Log?.Append("joins");
        }

        Log?.Append('\n');
    }
}

/// <summary><c>RandomGenerator</c> of ClustalW (the additive congruential generator of <c>-BOOTSTRAP</c>: 55 words, modulus 10^8).</summary>
internal sealed class ClustalWRandomGenerator
{
    private const ulong M = 100000000;
    private const ulong M1 = 10000;
    private readonly ulong[] _a = new ulong[55];
    private int _j;

    /// <summary>Seeds the generator (<c>RandomGenerator::RandomGenerator</c>).</summary>
    /// <param name="seed">The <c>-SEED</c> value.</param>
    public ClustalWRandomGenerator(ulong seed)
    {
        _a[0] = seed;
        _j = 0;
        do
        {
            ++_j;
            _a[_j] = (Mult(31, _a[_j - 1]) + 1) % M;
        }
        while (_j < 54);
    }

    /// <summary>A number in 0 to <paramref name="r"/> - 1 (<c>RandomGenerator::addRand</c>).</summary>
    public ulong AddRand(ulong r)
    {
        _j = (_j + 1) % 55;
        int x = (_j + 23) % 55;
        int y = (_j + 54) % 55;
        _a[_j] = (_a[x] + _a[y]) % M;
        return unchecked((_a[_j] / M1 * r) / M1);
    }

    private static ulong Mult(ulong p, ulong q)
    {
        ulong p1 = p / M1, p0 = p % M1, q1 = q / M1, q0 = q % M1;
        return unchecked((((p0 * q1 + p1 * q0) % M1) * M1 + p0 * q0) % M);
    }
}

/// <summary>An <c>ostream</c> with the sticky state the ClustalW code relies on (<c>fixed</c>, precision, <c>left</c>); the width applies to the next insertion only.</summary>
internal sealed class ClustalWCxxStream
{
    private int _width;

    /// <summary>What was written.</summary>
    public StringBuilder Text { get; } = new();

    /// <summary><c>fixed</c> was applied.</summary>
    public bool IsFixed { get; set; }

    /// <summary><c>left</c> was applied (the default is right).</summary>
    public bool IsLeft { get; set; }

    /// <summary><c>setprecision</c> (the default is 6).</summary>
    public int Precision { get; set; } = 6;

    /// <summary><c>setw</c>.</summary>
    public ClustalWCxxStream W(int width)
    {
        _width = width;
        return this;
    }

    /// <summary>Text (<c>operator&lt;&lt;(string)</c>).</summary>
    public ClustalWCxxStream Put(string value)
    {
        string padded = IsLeft ? value.PadRight(_width) : value.PadLeft(_width);
        Text.Append(padded);
        _width = 0;
        return this;
    }

    /// <summary>An integer.</summary>
    public ClustalWCxxStream Put(long value) => Put(value.ToString(CultureInfo.InvariantCulture));

    /// <summary>A double in the current notation and precision.</summary>
    public ClustalWCxxStream Put(double value)
    {
        string text;
        if (double.IsNaN(value))
            text = double.IsNegative(value) ? "-nan" : "nan";
        else if (IsFixed)
            text = CFormat.Fixed(value, Precision);
        else
            text = CFormat.General(value, Precision);
        return Put(text);
    }
}

/// <summary>A file the program writes (<c>OutputFile</c>): opened empty, its "file created" message is printed when the object goes out of scope (<see cref="ClustalWProcess.Close"/>).</summary>
internal sealed class ClustalWOutputFile
{
    public ClustalWOutputFile(string name, string typeMessage)
    {
        Name = name;
        TypeMessage = typeMessage;
    }

    public string Name { get; }

    public string TypeMessage { get; }

    public ClustalWCxxStream S { get; } = new();
}

/// <summary>The streams and files of one run of the program: standard output, standard error, the files it wrote.</summary>
internal sealed class ClustalWProcess
{
    public ClustalWProcess(IReadOnlyDictionary<string, string> files, string seqName, bool quiet)
    {
        Files = new Dictionary<string, string>(files, StringComparer.Ordinal);
        SeqName = seqName;
        Quiet = quiet;
    }

    public StringBuilder Out { get; } = new();

    public StringBuilder Err { get; } = new();

    /// <summary>All files: those given, overwritten or created by the run.</summary>
    public Dictionary<string, string> Files { get; }

    /// <summary>Only the files the run wrote.</summary>
    public Dictionary<string, string> Written { get; } = new(StringComparer.Ordinal);

    /// <summary>The exception of the port that stands for what the program printed when it refused the run (an input file it cannot read, a guide-tree file it rejects, an abort of the alignment): <see cref="ClustalWProgram.Run"/> throws it, <see cref="ClustalWProgram.Execute"/> only shows the text.</summary>
    public Exception? Refusal { get; set; }

    /// <summary><c>UserParameters::getSeqName</c>: the input file read last (the output file of the program must not have its name).</summary>
    public string SeqName { get; set; }

    /// <summary><c>-QUIET</c>: <c>Utility::info</c> prints nothing.</summary>
    public bool Quiet { get; }

    /// <summary><c>Utility::info</c>.</summary>
    public void Info(string text)
    {
        if (!Quiet)
            Out.Append('\n').Append(text);
    }

    private int _temporaryNames;

    /// <summary>The name <c>tmpnam</c> gives the temporary guide-tree file of one realignment of the iteration (the program's names are random: <c>/tmp/file</c> and six characters).</summary>
#pragma warning disable S5443 // the text only reports the name the program printed: no file is opened here
    public string NextTempTreeName() => $"/tmp/file{++_temporaryNames:D6}.dnd";
#pragma warning restore S5443

    /// <summary><c>FullPairwiseAlign::pairwiseAlign</c>: the line of an aligned pair of the full stage (nothing for a pair with an empty sequence).</summary>
    public void ReportFullPair(int i, int j, float? identity)
    {
        if (identity is { } mm)
            Info($"Sequences ({i}:{j}) Aligned. Score:  {(int)mm}");
    }

    /// <summary><c>FastPairwiseAlign::pairwiseAlign</c>: the line of a pair of the fast stage (<c>%lg</c> of the score; "Not Aligned" up to 0.1), after the "(Partial alignment)" of a pair whose fragment list overflowed.</summary>
    public void ReportQuickPair(int i, int j, ClustalWQuickPairwiseResult result)
    {
        if (result.PartialAlignment)
            Info("(Partial alignment)");
        Info(result.Aligned ? $"Sequences ({i}:{j}) Aligned. Score: {CFormat.General(result.Score, 6)}" : $"Sequences ({i}:{j}) Not Aligned");
    }

    /// <summary><c>Utility::error</c>.</summary>
    public void Error(string text) => Err.Append("\n\nERROR: ").Append(text).Append("\n\n");

    /// <summary><c>Utility::warning</c>.</summary>
    public void Warning(string text) => Err.Append("\n\nWARNING: ").Append(text).Append("\n\n");

    /// <summary><c>OutputFile::openFile</c> without a name given: the name is the input name without its extension plus <paramref name="extension"/>.</summary>
    public ClustalWOutputFile Open(string path, string extension, string typeMessage)
    {
        string name = path + extension;
        if (name == SeqName)
            Err.Append("WARNING: Output file name is the same as input file.\n");
        var file = new ClustalWOutputFile(name, typeMessage);
        Written[name] = "";
        Files[name] = "";
        return file;
    }

    /// <summary>The destructor of <c>OutputFile</c>: the file is closed and its message printed.</summary>
    public void Close(ClustalWOutputFile? file)
    {
        if (file == null)
            return;
        string text = file.S.Text.ToString();
        Written[file.Name] = text;
        Files[file.Name] = text;
        Info($"{file.TypeMessage} file created:   [{file.Name}]\n");
    }
}
