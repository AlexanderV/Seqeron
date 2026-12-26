// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.Repeats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S1481
using System.Text;

namespace Seqeron.Genomics.Emboss.Repeats;

using Seqeron.Genomics.Analysis;

internal static partial class EmbossRepeatCommandPrograms
{
    private const int EinvertedRogue = 1000000;
    private const string EinvertedBase = "acgt-";

    // the cells of the matrix are allocated by rows as the program touches them; a request of more cells than this has no model here (the reference program allocates maxrepeat * maxrepeat integers)
    private const long EinvertedMaxMatrixCells = 1L << 27;

    // ajIntGet / ajIntPut of an AjPInt: an index below zero is read as a huge unsigned index (a fault of the reference program)
    private static int IntGet(int[] a, int index) => index >= 0 && index < a.Length
        ? a[index]
        : throw new InvalidOperationException("einverted reads an element of an integer array at an index outside of it (ajIntGet: bad ajint array index): the reference program faults.");

    private static void IntPut(int[] a, int index, int value)
    {
        if (index < 0 || index >= a.Length)
            throw new InvalidOperationException("einverted writes an element of an integer array at an index outside of it (ajIntPut): the reference program faults.");
        a[index] = value;
    }

    // a list of integers that grows with ajIntPut (the new elements are zero)
    private static void ListPut(List<int> l, int index, int value)
    {
        while (l.Count <= index)
            l.Add(0);
        l[index] = value;
    }

    private static int ListGet(List<int> l, int index) => index >= 0 && index < l.Count ? l[index] : 0;

    private sealed class EinvertedState
    {
        public int Match, Mismatch, Gap, Threshold, MaxSave, SeqLength;
        public int[] Sq = [];                      // the numbers 0-3 of ACGT, 4 for the others, then the NUL of the string
        public int[][] RevMatch = new int[5][];
        public int[]?[] Matrix = [];               // maxsave rows of maxsave integers (rows never touched are zero)
        public StringBuilder Out = new();
        public readonly List<string> ListSeq = [];
        public readonly List<int> ListStart = [], ListEnd = [];
        public int Pos;                            // NOT reset between the sequences (as in the program)
    }

    private static int[] EinvertedRow(EinvertedState s, int index)
    {
        if (index < 0 || index >= s.MaxSave)
            throw new InvalidOperationException("einverted reads a row of its matrix outside of it: the reference program faults.");
        return s.Matrix[index] ??= new int[s.MaxSave];
    }

    private static int EinvertedSq(EinvertedState s, int index) => index >= 0 && index <= s.SeqLength
        ? (index == s.SeqLength ? 0 : s.Sq[index])
        : throw new InvalidOperationException("einverted reads its numbered sequence outside of it: the reference program faults.");

    private static int EinvertedRevMatch(EinvertedState s, int code, int index) => index >= 0 && index < s.SeqLength + s.MaxSave
        ? s.RevMatch[code][index]
        : throw new InvalidOperationException("einverted reads its match arrays outside of them: the reference program faults.");

    /// <summary>
    /// <c>einverted</c> (<c>emboss/einverted.c</c>): the inverted repeats of a nucleotide sequence by Gene Myers' dynamic programming (a match of <c>-match</c>, a mismatch of <c>-mismatch</c>, a gap of <c>-gap</c>) over a window of <c>-maxrepeat</c> bases,
    /// reported when the score reaches <c>-threshold</c>, with the sequences of their two arms to <c>-outseq</c>. The program numbers the arms of a later sequence from the count of all the earlier ones (<c>pos</c> is never reset): the names of those arms follow it.
    /// </summary>
    internal static EmbossRunResult Einverted(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("einverted");
        var all = EmbossProgramBase.Open("einverted", a, files, ctx, "dna");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var first = all.Peek();
        var st = new EinvertedState();
        string outfile = "";
        EmbossOutseqOptions outOptions;
        try
        {
            st.Gap = a.IntLimited("gap", 12, 0, int.MaxValue, ctx);
            st.Threshold = a.IntLimited("threshold", 50, 0, int.MaxValue, ctx);
            st.Match = a.IntLimited("match", 3, 0, int.MaxValue, ctx);
            st.Mismatch = a.IntLimited("mismatch", -4, int.MinValue, 0, ctx);
            st.MaxSave = a.IntLimited("maxrepeat", 2000, 0, int.MaxValue, ctx);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName(first.Name, a.Raw("sequence") ?? "") + ".inv", files);
            outOptions = a.Seqout("outseq", first.Name, a.Raw("sequence") ?? "") with { Files = files, ExistingDirectories = EmbossReportArgs.ExistingDirectories(files) };
        }
        catch (EmbossAcdDieException e)
        {
            return WithOpenedFile(EmbossProgramBase.Died(ctx, e), outfile);
        }

        // -outseq has nullok: an empty value is no sequence output at all (the program tests `if(seqout)`)
        bool noSeqout = a.Raw("outseq") is { Length: 0 };
        var stream = noSeqout ? null : new EmbossSeqoutStream("einverted", ctx, outOptions, null);
        if (stream is { OpenFailed: true })
            return WithOpenedFile(EmbossRunResults.From(stream.DiedOutput()), outfile);

        int maxsave = st.MaxSave;
        if (maxsave < 2)
            throw new InvalidOperationException(maxsave == 0
                ? "einverted divides by -maxrepeat (i % maxsave): the reference program dies by a floating point exception (SIGFPE) with -maxrepeat 0."
                : "einverted writes the last two elements of a row of maxrepeat - 1 integers (t1[maxsave-2], t1[maxsave-1]): the reference program corrupts its heap with -maxrepeat 1.");
        bool seqToStdout = !noSeqout && StripUsaFormat(outOptions.OutSeq) == "stdout" && !outOptions.Single;
        var ordered = new StringBuilder();
        a.OutputWritten(outfile, st.Out.ToString);
        int reportTaken = 0, takenLen = 0;
        // two outputs that name one file (or /dev/stdout) are two streams on it
        EmbossSharedOutputs? shared = !noSeqout && !outOptions.Single && !(outfile == "stdout" && seqToStdout) && EmbossSharedOutputs.SameTarget(outfile, stream!.MainPath) ? new() : null;
        int reportStream = shared?.Open(outfile) ?? -1, seqStream = shared?.Open(stream!.MainPath) ?? -1;
        while (EmbossSeqretPrograms.TryNext(all, ctx, out var sequence))
        {
            EmbossSeqRange.Trim(sequence);
            string text = sequence.SeqText;
            int seqlength = text.Length;
            st.SeqLength = seqlength;
            st.Sq = new int[seqlength];
            for (int k = 0; k < seqlength; k++)
                st.Sq[k] = char.ToUpperInvariant(text[k]) switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };
            bool rev = sequence.Reversed;
            int ioffset = rev ? sequence.Offend : sequence.Offset;
            st.ListSeq.Clear();
            st.ListStart.Clear();
            st.ListEnd.Clear();
            if ((long)Math.Min(seqlength, maxsave) * maxsave > EinvertedMaxMatrixCells)
                throw new InvalidOperationException("einverted allocates maxrepeat * maxrepeat integers for its matrix: the request is beyond the size this port can hold (2^27 cells).");
            st.Matrix = new int[]?[maxsave];

            for (int k = 0; k < 5; k++)
            {
                var arr = st.RevMatch[k] = new int[seqlength + maxsave];
                for (int j = 0; j < seqlength; j++)
                    arr[j] = st.Mismatch;
                for (int j = 0; j < maxsave; j++)
                    arr[seqlength + j] = EinvertedRogue;
            }

            // reverse order important here: the loop walks the sequence forward while j counts down
            {
                int cp = 0;
                for (int j = seqlength; j-- > 0;)
                {
                    switch (st.Sq[cp++])
                    {
                        case 0: st.RevMatch[3][j] = st.Match; break;
                        case 1: st.RevMatch[2][j] = st.Match; break;
                        case 2: st.RevMatch[1][j] = st.Match; break;
                        case 3: st.RevMatch[0][j] = st.Match; break;
                    }
                }
            }

            var back = new int[maxsave];
            var localMax = new int[maxsave];
            int lastReported = -1;
            int jmax = 0;
            for (int i = 0; i < seqlength + maxsave; ++i)
            {
                int irel = i % maxsave;
                if (IntGet(back, irel) != 0)
                {
                    int jback = IntGet(back, irel);
                    bool ok = false;
                    while (!ok && IntGet(back, irel) != 0)
                    {
                        int imax = 0;
                        jmax = jback;
                        for (int j = jback; j > i - maxsave; --j)
                        {
                            int testscore = IntGet(localMax, j % maxsave);
                            if (testscore != 0 && testscore > imax)
                            {
                                jmax = j;
                                imax = testscore;
                            }
                        }

                        if (imax != 0)
                        {
                            int jmin = i - maxsave;
                            ok = EinvertedReport(st, imax, jmax, jmin, sequence, rev, ioffset);
                            if (!ok)
                                IntPut(localMax, jmax % maxsave, 0);
                        }
                        else
                        {
                            ok = true;
                        }
                    }

                    lastReported = jmax;
                    for (int j = jmax; j >= i - maxsave; --j)
                    {
                        int jpos = j % maxsave;
                        IntPut(back, jpos, 0);
                        IntPut(localMax, jpos, 0);
                    }
                }

                if (i >= seqlength)
                    continue;

                int[] t0row = EinvertedRow(st, i == 0 ? maxsave - 1 : (i - 1) % maxsave);
                int[] t1row = EinvertedRow(st, irel);
                Array.Copy(st.RevMatch[st.Sq[i]], seqlength - i, t1row, 0, maxsave - 1);
                t1row[maxsave - 2] = t1row[maxsave - 1] = EinvertedRogue;

                // Gene Myers' version of dynamic programming: a is the current *t0, d the diagonal sum, c the working *t1 value
                int maxval = st.Threshold - 1;
                jmax = 0;
                int p1 = 0, p0 = -1;                    // t1 = row, t0 = row - 1 (offset by one)
                int c = t1row[0];
                int av = -EinvertedRogue;
                while (true)
                {
                    if (p1 + 1 >= maxsave)
                        throw new InvalidOperationException("einverted runs past the end of a row of its matrix (the loop ends only at a score of the rogue value above -threshold): the reference program reads memory it does not own and faults.");
                    int d = t1row[++p1];
                    if (av > 0)
                        d += av;
                    ++p0;
                    av = p0 < 0 ? throw new InvalidOperationException("einverted: bad matrix pointer") : t0row[p0];
                    if (av > c)
                        c = av;
                    c -= st.Gap;
                    if (d > c)
                        c = d;
                    t1row[p1] = c;
                    if (c > maxval)
                    {
                        if (c >= EinvertedRogue)
                            break;
                        maxval = c;
                        jmax = p1;
                    }
                }

                if (jmax != 0)
                {
                    int jstart = i - jmax - 1;
                    int j = jstart % maxsave;
                    int jback = IntGet(back, j);
                    if (jstart > lastReported && (jback == 0 || IntGet(localMax, jback % maxsave) < maxval))
                    {
                        IntPut(back, j, i);
                        IntPut(localMax, irel, maxval);
                    }
                }
                else
                {
                    IntPut(localMax, irel, 0);
                }
            }

            // the regions of the sequence: the arms of every repeat, the names from the positions of the list
            int temppos = 0;
            foreach (string region in st.ListSeq)
            {
                string name = rev
                    ? $"{sequence.Name}_{Int(ioffset + seqlength + 1 - ListGet(st.ListEnd, temppos))}_{Int(ioffset + seqlength + 1 - ListGet(st.ListStart, temppos))}_rev"
                    : $"{sequence.Name}_{Int(ioffset + ListGet(st.ListStart, temppos))}_{Int(ioffset + ListGet(st.ListEnd, temppos))}";
                stream?.Write(EmbossProgramBase.NewSeq(name, "", region, ""));
                temppos++;
            }

            // the report of this sequence, then the sequences written for it (one stream when both outputs are the standard output)
            string found = st.Out.ToString(reportTaken, st.Out.Length - reportTaken);
            ordered.Append(found);
            shared?.Write(reportStream, found);
            reportTaken = st.Out.Length;
            string taken = stream?.Take() ?? "";
            shared?.Write(seqStream, taken);
            takenLen += taken.Length;
            if (seqToStdout)
                ordered.Append(taken);
        }

        var seqOut = stream?.Close() ?? new EmbossSeqretOutput("", "", 0, [.. ctx.Messages]);
        if (ctx.Fatal)
            return WithOpenedFile(EmbossRunResults.From(seqOut), outfile);
        var seqRun = EmbossRunResults.From(seqOut);
        if (shared is not null)
        {
            shared.Write(seqStream, stream!.Take());
            shared.Close(seqStream);
            return shared.Apply(seqRun with { Stdout = "" });
        }

        var files2 = new Dictionary<string, string>(seqRun.Files);
        string stdout = seqRun.Stdout;
        if (outfile is "stdout" or "/dev/stdout")
            stdout = ordered.ToString() + (seqToStdout ? seqRun.Stdout[takenLen..] : seqRun.Stdout);
        else
            files2[outfile] = st.Out.ToString();
        return new EmbossRunResult(stdout, seqRun.Stderr, 0, files2);
    }

    // the name of the output file of "format::file" (the format is not part of the name)
    private static string StripUsaFormat(string usa)
    {
        int c = usa.IndexOf("::", StringComparison.Ordinal);
        return c >= 0 ? usa[(c + 2)..] : usa;
    }

    // einverted_report: false when the path of the alignment goes back beyond the window (jmin)
    private static bool EinvertedReport(EinvertedState s, int max, int imax, int jmin, EmbossSeq seq, bool rev, int ioffset)
    {
        int maxsave = s.MaxSave, gap = s.Gap;
        var align1 = new int[2 * maxsave + 2];
        var align2 = new int[2 * maxsave + 2];
        int nmatch = 0, nmis = 0, ngap = 0, saveMax = max;
        int length = s.SeqLength;
        int[] t1 = EinvertedRow(s, imax % maxsave);
        int j;
        for (j = 0; j < maxsave; ++j)
            if (t1[j] == max)
                break;
        int i = imax;
        int ip = 0, jp = 0;
        while (max > 0 && j >= 1)
        {
            if (i < jmin)
                return false;
            align1[ip++] = i;
            align2[jp++] = i - j;
            if (t1[j - 1] == max + gap)
            {
                max += gap;
                ++ngap;
                --j;
                continue;
            }

            t1 = EinvertedRow(s, (i - 1) % maxsave);
            if (t1[j - 1] == max + gap)
            {
                max += gap;
                ++ngap;
                --i;
                --j;
                continue;
            }

            int rm = EinvertedRevMatch(s, EinvertedSq(s, i), length - i + j);
            max -= rm;
            if (rm == s.Match)
                ++nmatch;
            else
                ++nmis;
            --i;
            j -= 2;
        }

        align1[ip] = align2[jp] = 0;
        if (nmatch + nmis == 0)
            throw new InvalidOperationException("einverted divides by the number of aligned pairs of an alignment that has none: the reference program dies by a floating point exception (SIGFPE).");

        var o = s.Out;
        o.Append('\n').Append(seq.Name).Append(": Score ").Append(Int(saveMax)).Append(": ").Append(Int(nmatch)).Append('/').Append(Int(nmatch + nmis))
            .Append(" (").Append(Int((100 * nmatch) / (nmatch + nmis)).PadLeft(3)).Append("%) matches, ").Append(Int(ngap)).Append(" gaps\n");

        var regionA = new StringBuilder();
        var regionB = new StringBuilder();
        ListPut(s.ListStart, s.Pos, align2[0]);
        o.Append(Int(rev ? ioffset + length + 1 - align2[0] : ioffset + align2[0]).PadLeft(8)).Append(' ');
        for (jp = 0; align2[jp] != 0; ++jp)
        {
            if (align2[jp] == align2[jp + 1])
                o.Append('-');
            else
            {
                char ch = EinvertedBase[EinvertedSq(s, align2[jp] - 1)];
                o.Append(ch);
                regionA.Append(ch);
            }
        }

        o.Append(' ').Append(Int(rev ? ioffset + length + 1 - align2[jp - 1] : ioffset + align2[jp - 1]).PadRight(8)).Append('\n');
        ListPut(s.ListEnd, s.Pos, align2[jp - 1]);
        s.Pos++;

        o.Append("         ");
        for (ip = 0, jp = 0; align1[ip] != 0; ++ip, ++jp)
        {
            if (align1[ip] == align1[ip + 1] || align2[jp] == align2[jp + 1])
                o.Append(' ');
            else if (EinvertedSq(s, align1[ip]) + EinvertedSq(s, align2[jp] - 1) == 3)
                o.Append('|');
            else
                o.Append(' ');
        }

        o.Append('\n');
        ListPut(s.ListEnd, s.Pos, align1[0] + 1);
        o.Append(Int(rev ? ioffset + length + 1 - align1[0] - 1 : ioffset + align1[0] + 1).PadLeft(8)).Append(' ');
        for (ip = 0; align1[ip] != 0; ++ip)
        {
            if (align1[ip] == align1[ip + 1])
                o.Append('-');
            else
            {
                char ch = EinvertedBase[EinvertedSq(s, align1[ip])];
                o.Append(ch);
                regionB.Append(ch);
            }
        }

        var arr = regionB.ToString().ToCharArray();
        Array.Reverse(arr);
        s.ListSeq.Add(regionA.ToString());
        s.ListSeq.Add(new string(arr));
        o.Append(' ').Append(Int(rev ? ioffset + length + 1 - align1[ip - 1] - 1 : ioffset + align1[ip - 1] + 1).PadRight(8)).Append('\n');
        ListPut(s.ListStart, s.Pos, align1[ip - 1] + 1);
        s.Pos++;
        return true;
    }
}
