// SPDX-License-Identifier: GPL-2.0-or-later
// Port of EMBOSS 6.6.0 (application sources; the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.PairwiseAlignment, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
#pragma warning disable S3776, S107, S1854, S1066, S3358, S1125, S127, S1905, S2234, S4143
using System.Globalization;
using System.Numerics;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Emboss.PairwiseAlignment;

using Seqeron.Genomics.Analysis;

public static partial class EmbossPairwisePrograms
{
    // ------------------------------------------------------------------------------------------------------------ what the three programs share

    private const int ProfileAz = 27;                  // prophecy.c, profit.c
    private const int ProphetAz = 28;                  // prophet.c: the 26 letters, the gap-open (26) and the gap-extension (27) columns
    private const int ProfileGapOpen = 26, ProfileGapExtend = 27;

    // ajBasecodeToInt: A..Z (any case) are 0..25, everything else 27
    private static int BaseCode(char c) => c is >= 'A' and <= 'Z' ? c - 'A' : c is >= 'a' and <= 'z' ? c - 'a' : 27;

    // the conversion of a float to an int on x86-64 (cvttss2si): what does not fit, and NaN, gives the "integer indefinite" value
    private static int CInt(float x) => float.IsNaN(x) || x >= 2147483648f || x < -2147483648f ? int.MinValue : (int)x;

    // printf("%.Nf") of a float: glibc writes the sign of a NaN
    private static string CFloatText(float x, int decimals)
    {
        if (float.IsNaN(x))
            return BitConverter.SingleToInt32Bits(x) < 0 ? "-nan" : "nan";
        return CFormat.Fixed(x, decimals);
    }

    // ajSysFuncStrtok: the next run of characters that are no delimiters (the delimiters in front of it are skipped); null when the rest is empty
    private sealed class SysTok
    {
        private string _s = "";
        private int _p;

        public string? First(string source, string delimiters)
        {
            _s = source;
            _p = 0;
            return Next(delimiters);
        }

        public string? Next(string delimiters)
        {
            if (_p >= _s.Length)
                return null;
            while (_p < _s.Length && delimiters.Contains(_s[_p], StringComparison.Ordinal))
                _p++;
            if (_p >= _s.Length)
                return null;
            int start = _p;
            while (_p < _s.Length && !delimiters.Contains(_s[_p], StringComparison.Ordinal))
                _p++;
            return _s[start.._p];
        }
    }

    private static bool CIsSpace(char c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';

    // sscanf(text, "%*s ... %d" / "%f"): skip words words (%*s), then the number; null when the conversion fails (the variable keeps its value)
    private static int? ScanInt(string text, int skipWords)
    {
        int i = ScanSkipWords(text, skipWords);
        if (i < 0)
            return null;
        while (i < text.Length && CIsSpace(text[i]))
            i++;
        int start = i;
        if (i < text.Length && text[i] is '+' or '-')
            i++;
        int digits = i;
        while (i < text.Length && text[i] is >= '0' and <= '9')
            i++;
        if (i == digits)
            return null;
        // glibc: strtol (saturating at the range of a long), stored as an int
        var v = BigInteger.Parse(text.AsSpan(start, i - start), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        long l = v > long.MaxValue ? long.MaxValue : v < long.MinValue ? long.MinValue : (long)v;
        return unchecked((int)l);
    }

    private static float? ScanFloat(string text, int skipWords)
    {
        int i = ScanSkipWords(text, skipWords);
        if (i < 0)
            return null;
        while (i < text.Length && CIsSpace(text[i]))
            i++;
        return ScanFloatAt(text, i);
    }

    // the text of a "%f" conversion of glibc: sign, then inf / infinity / nan, a hexadecimal number, or digits with an optional point and exponent
    private static float? ScanFloatAt(string text, int i)
    {
        bool negative = false;
        if (i < text.Length && text[i] is '+' or '-')
        {
            negative = text[i] == '-';
            i++;
        }

        string rest = text[i..];
        if (rest.StartsWith("inf", StringComparison.OrdinalIgnoreCase))
            return negative ? float.NegativeInfinity : float.PositiveInfinity;
        if (rest.StartsWith("nan", StringComparison.OrdinalIgnoreCase))
            return BitConverter.Int32BitsToSingle(negative ? unchecked((int)0xFFC00000) : 0x7FC00000);
        int j = i;
        if (rest.Length >= 2 && rest[0] == '0' && rest[1] is 'x' or 'X')
        {
            // hexadecimal floating point: 0x h[.h] [p[+-]d]
            int k = i + 2;
            double mantissa = 0;
            int digits = 0, fraction = 0;
            bool seenPoint = false;
            for (; k < text.Length; k++)
            {
                char c = text[k];
                int d = c is >= '0' and <= '9' ? c - '0' : c is >= 'a' and <= 'f' ? c - 'a' + 10 : c is >= 'A' and <= 'F' ? c - 'A' + 10 : -1;
                if (d >= 0)
                {
                    mantissa = mantissa * 16 + d;
                    digits++;
                    if (seenPoint)
                        fraction++;
                }
                else if (c == '.' && !seenPoint)
                {
                    seenPoint = true;
                }
                else
                {
                    break;
                }
            }

            if (digits == 0)
                return null;
            int exponent = 0;
            if (k < text.Length && text[k] is 'p' or 'P')
            {
                int m = k + 1;
                bool eneg = false;
                if (m < text.Length && text[m] is '+' or '-')
                {
                    eneg = text[m] == '-';
                    m++;
                }

                int ed = m;
                long ev = 0;
                while (m < text.Length && text[m] is >= '0' and <= '9')
                {
                    ev = Math.Min(ev * 10 + (text[m] - '0'), 100000);
                    m++;
                }

                if (m > ed)
                    exponent = (int)(eneg ? -ev : ev);
            }

            double value = Math.ScaleB(mantissa, exponent - 4 * fraction);
            return (float)(negative ? -value : value);
        }

        int intDigits = 0;
        while (j < text.Length && text[j] is >= '0' and <= '9')
        {
            j++;
            intDigits++;
        }

        int fracDigits = 0;
        if (j < text.Length && text[j] == '.')
        {
            int q = j + 1;
            while (q < text.Length && text[q] is >= '0' and <= '9')
            {
                q++;
                fracDigits++;
            }

            if (intDigits + fracDigits > 0)
                j = q;
        }

        if (intDigits + fracDigits == 0)
            return null;
        if (j < text.Length && text[j] is 'e' or 'E')
        {
            int q = j + 1;
            if (q < text.Length && text[q] is '+' or '-')
                q++;
            int ed = q;
            while (q < text.Length && text[q] is >= '0' and <= '9')
                q++;
            if (q > ed)
                j = q;
        }

        float f = float.Parse(text.AsSpan(i, j - i), NumberStyles.Float, CultureInfo.InvariantCulture);
        return negative ? -f : f;
    }

    // "%*s" repeated: the index of the first character after the skipped words, -1 when the line has fewer words
    private static int ScanSkipWords(string text, int words)
    {
        int i = 0;
        for (int w = 0; w < words; w++)
        {
            while (i < text.Length && CIsSpace(text[i]))
                i++;
            int start = i;
            while (i < text.Length && !CIsSpace(text[i]))
                i++;
            if (i == start)
                return -1;
        }

        return i;
    }

    // ajFmtPrintF("%S"): a message of ajFatal
    private static string FatalMessage(string source, int line, string message) => $"\n   EMBOSS An error in {source} at line {line.ToString(CultureInfo.InvariantCulture)}:\n{message}";

    // ajReadlineTrim over the text of a file: the lines without their line end (a last line without one is a line as well)
    private sealed class ProfileLines
    {
        private readonly List<string> _lines;
        private int _next;

        public ProfileLines(string text)
        {
            _lines = [];
            foreach (string l in EmbossSequencePrograms.ReadLines(text))
            {
                string t = l;
                if (t.EndsWith('\n'))
                    t = t[..^1];
                if (t.EndsWith('\r'))
                    t = t[..^1];
                _lines.Add(t);
            }
        }

        public string? Next() => _next < _lines.Count ? _lines[_next++] : null;
    }

    // profit_getType / prophet_getType: the first line that is not empty, a comment (# or !); the pointer of a file with no such line is the last line (a file without any line: NULL)
    private static string ProfileType(ProfileLines inf)
    {
        string? line;
        string? p = null;
        while ((line = inf.Next()) is not null)
        {
            p = line;
            if (p.Length == 0 || p[0] == '#' || p[0] == '!')
                continue;
            return p;
        }

        return p ?? throw new InvalidOperationException("The profile file has no line: the reference program dereferences a null pointer.");
    }

    // the fields of the header of a profile file
    private sealed class ProfileHeader
    {
        public string Name = "", Matrix = "", Consensus = "";
        public int? Length, Threshold, MaxInt;
        public float? MaxFloat, GapOpen, GapExtend;
    }

    private readonly record struct HeaderField(string Prefix, string Kind, int EofLine, int FormatLine);

    // the header lines of profit_read_simple / profit_read_profile / prophet_read_profile: every line must start with its keyword; the values are read as the programs do (a value that cannot be read leaves the variable as it was: not set)
    private static ProfileHeader ReadProfileHeader(ProfileLines inf, string source, HeaderField[] fields)
    {
        var header = new ProfileHeader();
        var tok = new SysTok();
        foreach (var f in fields)
        {
            string? p = inf.Next();
            if (p is null)
                throw new EmbossProgramFatalException(FatalMessage(source, f.EofLine, "Premature EOF in profile file"));
            if (!p.StartsWith(f.Prefix, StringComparison.Ordinal))
                throw new EmbossProgramFatalException(FatalMessage(source, f.FormatLine, "Incorrect profile/matrix file format"));
            switch (f.Kind)
            {
                case "name":
                    tok.First(p, " \t");
                    header.Name = tok.Next(" \t") ?? "";
                    break;
                case "matrix":
                    tok.First(p, " \t");
                    header.Matrix = tok.Next(" \t") ?? "";
                    break;
                case "length":
                    header.Length = ScanInt(p, 1) ?? header.Length;
                    break;
                case "maxint":
                    header.MaxInt = ScanInt(p, 2) ?? header.MaxInt;
                    break;
                case "maxfloat":
                    header.MaxFloat = ScanFloat(p, 1) ?? header.MaxFloat;
                    break;
                case "thresh":
                    header.Threshold = ScanInt(p, 1) ?? header.Threshold;
                    break;
                case "gapopen":
                    header.GapOpen = ScanFloat(p, 1) ?? header.GapOpen;
                    break;
                case "gapextend":
                    header.GapExtend = ScanFloat(p, 1) ?? header.GapExtend;
                    break;
                case "cons":
                    tok.First(p, " \t\n");
                    header.Consensus = tok.Next(" \t\n") ?? "";
                    break;
            }
        }

        return header;
    }

    private static readonly HeaderField[] ProfitSimpleFields =
    [
        new("Name", "name", 312, 316), new("Length", "length", 322, 326), new("Maximum", "maxint", 330, 334), new("Thresh", "thresh", 338, 342), new("Consensus", "cons", 346, 350),
    ];

    private static readonly HeaderField[] ProfitProfileFields =
    [
        new("Name", "name", 389, 393), new("Matrix", "matrix", 399, 403), new("Length", "length", 410, 414), new("Max_score", "maxfloat", 418, 422), new("Threshold", "thresh", 426, 430),
        new("Gap_open", "gapopen", 435, 439), new("Gap_extend", "gapextend", 443, 447), new("Consensus", "cons", 451, 455),
    ];

    private static readonly HeaderField[] ProphetProfileFields =
    [
        new("Name", "name", 286, 290), new("Matrix", "matrix", 297, 301), new("Length", "length", 308, 312), new("Max_score", "maxfloat", 316, 320), new("Threshold", "thresh", 324, 328),
        new("Gap_open", "gapopen", 333, 337), new("Gap_extend", "gapextend", 341, 345), new("Consensus", "cons", 349, 353),
    ];

    // the number of rows the reference program allocates for a Length: a Length that is negative or so large that the allocation depends on the memory of the machine is not reproduced
    private static int ProfileRows(int? length, string program)
    {
        if (length is not { } n)
            throw new InvalidOperationException($"The Length of the profile is not a number: {program} uses a variable that was never set.");
        if (n < 0 || n > 100_000_000)
            throw new InvalidOperationException($"The Length {n} of the profile makes {program} fail to allocate its matrix (whether the allocation succeeds depends on the memory of the machine).");
        return n;
    }

    // the rows of the matrix of a profile file: AZ values per line, read with sscanf; a line with fewer values makes sscanf read a null pointer
    private static T[][] ReadProfileMatrix<T>(ProfileLines inf, int rows, int width, int values, int fatalLine, string source, Func<string, T?> scan) where T : struct
    {
        var tok = new SysTok();
        var matrix = new T[rows][];
        for (int i = 0; i < rows; i++)
        {
            matrix[i] = new T[width];
            string? line = inf.Next();
            if (line is null)
                throw new EmbossProgramFatalException(FatalMessage(source, fatalLine, "Missing matrix line"));
            string? p = tok.First(line, " \t");
            for (int j = 0; j < values; j++)
            {
                if (p is null)
                    throw new InvalidOperationException("A line of the matrix of the profile has fewer values than the program reads: sscanf reads a null pointer.");
                if (scan(p) is { } v)
                    matrix[i][j] = v;
                p = tok.Next(" \t");
            }
        }

        return matrix;
    }

    private static EmbossRunResult ProfileFatalResult(EmbossFeatureReadContext ctx, EmbossProgramFatalException e, string? outfile)
    {
        var died = EmbossProgramBase.Fatal(ctx, e.Message);
        return outfile is null || outfile == "stdout" ? died : died with { Files = new Dictionary<string, string> { [outfile] = "" } };
    }

    private static EmbossRunResult ProfileDirectoryResult(EmbossFeatureReadContext ctx, string directory, string? outfile)
        => ProfileFatalResult(ctx, new EmbossProgramFatalException(FatalMessage("ajfileio.c", 289, $"Error reading from file '{directory}' ferror:1 21: Is a directory\n")), outfile);

    // ------------------------------------------------------------------------------------------------------------ prophecy

    /// <summary>
    /// <c>prophecy</c> of EMBOSS 6.6.0 (B09 WP111, F439, R15-11): a profile of an alignment, a simple frequency matrix (<c>-type F</c>), a Gribskov profile (<c>G</c>: the weighted residue counts scored with the matrix <c>Epprofile</c>) or a Henikoff profile
    /// (<c>H</c>: weights 1 / (number of different residues x count of the residue) scored with <c>-datafile</c>), with the gap penalty of every position (the best score of the matrix over the longest gap through it); the arithmetic is that of the
    /// program, in single precision.
    /// </summary>
    internal static EmbossRunResult Prophecy(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("prophecy");
        ctx.InputType ??= "gapany";
        EmbossSeqset? set;
        string type, name, outfile;
        int thresh;
        float gapopen, gapextend;
        EmbossMatrixf? imtx;
        try
        {
            set = EmbossSeqset.Read("prophecy", a.Raw("sequence") ?? "", files, a.Sequence("sequence"), ctx, "gapany", aligned: true);
            if (set is null)
                return EmbossProgramBase.Died(ctx, "sequence");
            type = a.List("type", "F", "F:Frequency,G:Gribskov,H:Henikoff", 1, 1, ",")[0];
            string matrixName = a.Raw("datafile") ?? (type == "G" ? "Epprofile" : "EBLOSUM62");
            if (matrixName.Length == 0)
            {
                ctx.Error("Matrix is required");
                throw a.Die("datafile");
            }

            try
            {
                imtx = EmbossMatrixf.NewFile(matrixName, files, ctx.Warn);
            }
            catch (EmbossProgramFatalException e)
            {
                return EmbossProgramBase.Fatal(ctx, e.Message);
            }

            if (imtx is null)
            {
                ctx.Error($"Unable to read matrix '{matrixName}'");
                throw a.Die("datafile");
            }

            name = a.String("name", "mymatrix");
            thresh = a.IntLimited("threshold", 75, 1, 100, ctx);
            gapopen = a.Float("open", 3.0f);
            gapextend = a.Float("extension", 0.3f);
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName("", a.Raw("sequence") ?? "") + ".prophecy", files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        gapopen = RoundFloat(gapopen, 8);
        gapextend = RoundFloat(gapextend, 8);
        var o = new StringBuilder();
        string opened = outfile;
        try
        {
            switch (type)
            {
                case "F":
                    ProphecySimple(set, o, name, thresh, ctx);
                    break;
                case "G":
                    ProphecyGribskov(set, o, name, thresh, gapopen, gapextend, files, ctx);
                    break;
                default:
                    ProphecyHenikoff(set, imtx, o, name, thresh, gapopen, gapextend);
                    break;
            }
        }
        catch (EmbossProgramFatalException e)
        {
            return ProfileFatalResult(ctx, e, opened);
        }

        return ProfileOutfileResult(ctx, outfile, o.ToString());
    }

    private static EmbossRunResult ProfileOutfileResult(EmbossFeatureReadContext ctx, string outfile, string text)
        => outfile == "stdout"
            ? new EmbossRunResult(text, EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string>())
            : new EmbossRunResult("", EmbossRunResult.Join(ctx.Messages), 0, new Dictionary<string, string> { [outfile] = text });

    private static void ProphecySimple(EmbossSeqset set, StringBuilder o, string name, int thresh, EmbossFeatureReadContext ctx)
    {
        int nseqs = set.Seqs.Count;
        if (nseqs < 2)
            throw new EmbossProgramFatalException(FatalMessage("prophecy.c", 153, $"Insufficient sequences ({nseqs.ToString(CultureInfo.InvariantCulture)}) to create a matrix"));
        int mlen = set.Length;
        foreach (var s in set.Seqs)
        {
            if (s.SeqText.Length != mlen)
                ctx.Warn("Sequence lengths are not equal!");
        }

        var matrix = new int[ProfileAz + 2][];
        for (int i = 0; i < matrix.Length; i++)
            matrix[i] = new int[mlen];
        foreach (var s in set.Seqs)
        {
            string p = s.SeqText;
            for (int j = 0; j < p.Length; j++)
                matrix[BaseCode(p[j])][j]++;
        }

        var cons = new StringBuilder();
        for (int i = 0; i < mlen; i++)
        {
            int px = -int.MaxValue, x = -int.MaxValue;
            for (int j = 0; j < ProfileAz - 1; j++)
            {
                if (matrix[j][i] > x)
                {
                    x = matrix[j][i];
                    px = j;
                }
            }

            cons.Append((char)(px + 'A'));
        }

        int maxscore = 0;
        for (int i = 0; i < mlen; i++)
        {
            int score = 0;
            for (int j = 0; j < ProfileAz; j++)
                score = Math.Max(score, matrix[j][i]);
            maxscore += score;
        }

        o.Append("# Pure Frequency Matrix\n# Columns are amino acid counts A->Z\n# Rows are alignment positions 1->n\nSimple\n");
        o.Append("Name\t\t").Append(name).Append('\n');
        o.Append("Length\t\t").Append(mlen.ToString(CultureInfo.InvariantCulture)).Append('\n');
        o.Append("Maximum score\t").Append(maxscore.ToString(CultureInfo.InvariantCulture)).Append('\n');
        o.Append("Thresh\t\t").Append(thresh.ToString(CultureInfo.InvariantCulture)).Append('\n');
        o.Append("Consensus\t").Append(cons).Append('\n');
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz; j++)
                o.Append(matrix[j][i].ToString(CultureInfo.InvariantCulture).PadRight(2)).Append(' ');
            o.Append('\n');
        }
    }

    private const string ValidResidues = "ACDEFGHIKLMNPQRSTVWY";

    // the longest gap through every position of the alignment: a gap is a run of characters that are no letters in one sequence
    private static int[] ProfileGaps(IReadOnlyList<string> seqs, int mlen)
    {
        var gaps = new int[mlen];
        for (int i = 0; i < mlen; i++)
        {
            int gsum = 0;
            foreach (string p in seqs)
            {
                if (i >= p.Length)
                    continue;
                if (BaseCode(p[i]) != 27)
                    continue;
                int pos = i;
                while (pos >= 0 && BaseCode(p[pos]) == 27)
                    --pos;
                int start = ++pos;
                pos = i;
                while (pos < mlen && pos < p.Length && BaseCode(p[pos]) == 27)
                    ++pos;
                int end = pos - 1;
                gsum = Math.Max(gsum, end - start + 1);
            }

            gaps[i] = gsum;
        }

        return gaps;
    }

    // sub[CodeK(p)][CodeK(q)] of the matrix: a row that the file does not have is a read outside the array of the reference program
    private static float ProfileScore(EmbossMatrixf imtx, char p, char q)
    {
        int row = imtx.CodeK(p), col = imtx.CodeK(q);
        if (row > imtx.RowCount)
            throw new InvalidOperationException($"The matrix '{imtx.Name}' has no row {row} (it has {imtx.RowCount}): the reference program reads outside its array.");
        return imtx.Matrix[row][col];
    }

    private static void ProphecyGribskov(EmbossSeqset set, StringBuilder o, string name, int thresh, float gapopen, float gapextend, IReadOnlyDictionary<string, string> files, EmbossFeatureReadContext ctx)
    {
        var imtx = EmbossMatrixf.NewFile("Epprofile", files, ctx.Warn) ?? throw new InvalidOperationException("The matrix Epprofile cannot be read: the reference program dereferences a null pointer.");
        int nseqs = set.Seqs.Count;
        int mlen = set.Length;
        var texts = set.Seqs.Select(s => s.SeqText).ToList();
        var gaps = ProfileGaps(texts, mlen);
        float mmax = 0.0f;
        foreach (char p in ValidResidues)
        {
            foreach (char q in ValidResidues)
            {
                float s = ProfileScore(imtx, p, q);
                mmax = mmax > s ? mmax : s;
            }
        }

        var weights = new float[mlen][];
        for (int i = 0; i < mlen; i++)
            weights[i] = new float[ProfileAz + 1];
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < nseqs; j++)
            {
                string p = texts[j];
                if (i >= p.Length)
                    continue;
                weights[i][BaseCode(p[i])] += set.Seqs[j].Weight;
            }
        }

        var cons = new StringBuilder();
        int px = -int.MaxValue;
        for (int i = 0; i < mlen; i++)
        {
            float x = -(float)int.MaxValue;
            for (int j = 0; j < ProfileAz - 1; j++)
            {
                if (weights[i][j] > x)
                {
                    x = weights[i][j];
                    px = j;
                }
            }

            cons.Append((char)(px + 'A'));
        }

        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz; j++)
                weights[i][j] /= (float)nseqs;
        }

        var mat = new float[mlen][];
        for (int i = 0; i < mlen; i++)
            mat[i] = new float[ProfileAz];
        for (int i = 0; i < mlen; i++)
        {
            foreach (char p in ValidResidues)
            {
                float sum = 0.0f;
                foreach (char q in ValidResidues)
                {
                    float score = weights[i][BaseCode(q)];
                    score *= ProfileScore(imtx, p, q);
                    sum += score;
                }

                mat[i][BaseCode(p)] = sum;
            }
        }

        for (int i = 0; i < mlen; i++)
            mat[i][ProfileAz - 1] = mmax / (gapopen + gapextend + (float)gaps[i]);
        float psum = 0.0f;
        for (int i = 0; i < mlen; i++)
        {
            float pmax = -(float)int.MaxValue;
            for (int j = 0; j < ProfileAz; j++)
                pmax = pmax > mat[i][j] ? pmax : mat[i][j];
            psum += pmax;
        }

        ProfileHead(o, "Gribskov Protein Profile", "Gribskov", name, "pprofile", mlen, psum, thresh, gapopen, gapextend, cons.ToString());
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz; j++)
                o.Append(CFloatText(mat[i][j], 2)).Append(' ');
            o.Append(CFloatText(mat[i][ProfileAz - 1], 2)).Append('\n');
        }
    }

    private static void ProfileHead(StringBuilder o, string title, string kind, string name, string matrix, int mlen, float psum, int thresh, float gapopen, float gapextend, string cons)
    {
        o.Append("# ").Append(title).Append('\n');
        o.Append("# Columns are amino acids A->Z\n# Last column is indel penalty\n# Rows are alignment positions 1->n\n");
        o.Append(kind).Append('\n');
        o.Append("Name\t\t").Append(name).Append('\n');
        o.Append("Matrix\t\t").Append(matrix).Append('\n');
        o.Append("Length\t\t").Append(mlen.ToString(CultureInfo.InvariantCulture)).Append('\n');
        o.Append("Max_score\t").Append(CFloatText(psum, 2)).Append('\n');
        o.Append("Threshold\t").Append(thresh.ToString(CultureInfo.InvariantCulture)).Append('\n');
        o.Append("Gap_open\t").Append(CFloatText(gapopen, 2)).Append('\n');
        o.Append("Gap_extend\t").Append(CFloatText(gapextend, 2)).Append('\n');
        o.Append("Consensus\t").Append(cons).Append('\n');
    }

    private static void ProphecyHenikoff(EmbossSeqset set, EmbossMatrixf imtx, StringBuilder o, string name, int thresh, float gapopen, float gapextend)
    {
        int nseqs = set.Seqs.Count;
        int mlen = set.Length;
        var texts = set.Seqs.Select(s => s.SeqText).ToList();
        var gaps = ProfileGaps(texts, mlen);
        int mmax = 0;
        foreach (char p in ValidResidues)
        {
            foreach (char q in ValidResidues)
            {
                float s = ProfileScore(imtx, p, q);
                mmax = (float)mmax > s ? mmax : CInt(s);
            }
        }

        var weights = new float[mlen][];
        for (int i = 0; i < mlen; i++)
            weights[i] = new float[ProfileAz + 1];
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < nseqs; j++)
            {
                string p = texts[j];
                if (i >= p.Length)
                    continue;
                weights[i][BaseCode(p[i])] += set.Seqs[j].Weight;
            }
        }

        var cons = new StringBuilder();
        int px = -int.MaxValue;
        for (int i = 0; i < mlen; i++)
        {
            float x = -(float)int.MaxValue;
            for (int j = 0; j < ProfileAz - 1; j++)
            {
                if (weights[i][j] > x)
                {
                    x = weights[i][j];
                    px = j;
                }
            }

            cons.Append((char)(px + 'A'));
        }

        var pcnt = new int[mlen];
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz - 1; j++)
            {
                if (weights[i][j] != 0)
                    ++pcnt[i];
            }
        }

        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz - 1; j++)
            {
                if (weights[i][j] != 0)
                    weights[i][j] = (float)1.0 / (weights[i][j] * (float)pcnt[i]);
            }
        }

        var mat = new float[mlen][];
        for (int i = 0; i < mlen; i++)
            mat[i] = new float[ProfileAz];
        for (int i = 0; i < mlen; i++)
        {
            foreach (char p in ValidResidues)
            {
                float sum = 0.0f;
                foreach (char q in ValidResidues)
                {
                    float score = weights[i][BaseCode(q)];
                    score *= ProfileScore(imtx, p, q);
                    sum += score;
                }

                mat[i][BaseCode(p)] = sum;
            }
        }

        for (int i = 0; i < mlen; i++)
            mat[i][ProfileAz - 1] = (float)mmax / (gapopen + gapextend + (float)gaps[i]);
        float psum = 0.0f;
        for (int i = 0; i < mlen; i++)
        {
            float pmax = -(float)int.MaxValue;
            for (int j = 0; j < ProfileAz - 1; j++)
                pmax = pmax > mat[i][j] ? pmax : mat[i][j];
            psum += pmax;
        }

        ProfileHead(o, "Henikoff Protein Profile", "Henikoff", name, imtx.Name, mlen, psum, thresh, gapopen, gapextend, cons.ToString());
        for (int i = 0; i < mlen; i++)
        {
            for (int j = 0; j < ProfileAz; j++)
                o.Append(CFloatText(mat[i][j], 2)).Append(' ');
            o.Append(CFloatText(mat[i][ProfileAz - 1], 2)).Append('\n');
        }
    }

    // ------------------------------------------------------------------------------------------------------------ profit

    /// <summary>
    /// <c>profit</c> of EMBOSS 6.6.0 (B09 WP111, F439, R15-11): the sequences are scanned with a simple frequency matrix, a Gribskov profile or a Henikoff profile (the file of <c>prophecy</c>; its first line that is no comment names the type). Every window of the
    /// length of the matrix scores the sum of the values of the residues (a residue is a letter; anything else is the column after Z) as a percentage of the maximum score; the windows at or above the threshold of the file are listed. A profile scan also tells the
    /// length of every sequence and every new highest score on the standard error.
    /// </summary>
    internal static EmbossRunResult Profit(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("profit");
        var died = EmbossProgramBase.OpenInfile(ctx, a, files, "profit", "infile", out string text, out string? directory);
        if (died is not null)
            return died;
        var all = EmbossProgramBase.Open("profit", a, files, ctx, "any");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        string outfile;
        try
        {
            outfile = EmbossOutPath.OpenOutfile(a, "outfile", EmbossOutPath.DefaultBaseName("", a.Raw("infile") ?? "") + ".profit", files);
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        if (directory is not null)
            return ProfileDirectoryResult(ctx, directory, outfile);
        var o = new StringBuilder();
        a.OutputWritten(outfile, o.ToString);
        try
        {
            var inf = new ProfileLines(text);
            string typeLine = ProfileType(inf);
            int type = typeLine.StartsWith("Simple", StringComparison.Ordinal) ? 1 : typeLine.StartsWith("Gribskov", StringComparison.Ordinal) ? 2 : typeLine.StartsWith("Henikoff", StringComparison.Ordinal) ? 3 : 0;
            if (type == 0)
                throw new EmbossProgramFatalException(FatalMessage("profit.c", 111, "Unrecognised profile/matrix file format"));
            ProfileHeader header;
            int[][]? imatrix = null;
            float[][]? fmatrix = null;
            int mlen, thresh;
            float maxfs = 0;
            int maxs = 0;
            if (type == 1)
            {
                header = ReadProfileHeader(inf, "profit.c", ProfitSimpleFields);
                mlen = ProfileRows(header.Length, "profit");
                imatrix = ReadProfileMatrix<int>(inf, mlen, ProfileAz, ProfileAz, 124, "profit.c", t => ScanInt(t, 0));
                thresh = header.Threshold ?? throw new InvalidOperationException("The Thresh of the profile is not a number: profit prints a variable that was never set.");
                maxs = header.MaxInt ?? throw new InvalidOperationException("The Maximum score of the profile is not a number: profit prints a variable that was never set.");
                o.Append("# PROF scan using simple frequency matrix ").Append(header.Name).Append('\n');
                o.Append("# Scores >= threshold ").Append(thresh.ToString(CultureInfo.InvariantCulture)).Append(" (max score ").Append(maxs.ToString(CultureInfo.InvariantCulture)).Append(")\n#\n");
            }
            else
            {
                header = ReadProfileHeader(inf, "profit.c", ProfitProfileFields);
                mlen = ProfileRows(header.Length, "profit");
                fmatrix = ReadProfileMatrix<float>(inf, mlen, ProfileAz + 1, ProfileAz, type == 2 ? 147 : 170, "profit.c", t => ScanFloat(t, 0));
                thresh = header.Threshold ?? throw new InvalidOperationException("The Threshold of the profile is not a number: profit prints a variable that was never set.");
                maxfs = header.MaxFloat ?? throw new InvalidOperationException("The Max_score of the profile is not a number: profit prints a variable that was never set.");
                o.Append(type == 2 ? "# PROF scan using Gribskov profile " : "# PROF scan using Henikoff profile ").Append(header.Name).Append('\n');
                o.Append("# Scores >= threshold ").Append(thresh.ToString(CultureInfo.InvariantCulture)).Append(" (max score ").Append(CFloatText(maxfs, 2)).Append(")\n#\n");
            }

            float maxscore = 0.0f;
            uint seqnum = 0;
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                seqnum++;
                int begin = all.GetSeqBegin(seq), end = all.GetSeqEnd(seq);
                string substr = EmbossProgramBase.SubS(seq.SeqText, begin - 1, end - 1);
                int len = substr.Length;
                int lim = len - mlen + 1;
                if (type == 1)
                {
                    for (int i = 0; i < lim; i++)
                    {
                        int sum = 0;
                        for (int j = 0; j < mlen; j++)
                        {
                            int code = BaseCode(substr[i + j]);
                            if (code >= ProfileAz)
                                throw new InvalidOperationException("The sequence has a residue that is no letter: profit reads one value beyond the end of the row of the matrix.");
                            sum = unchecked(sum + imatrix![j][code]);
                        }

                        int score;
                        try
                        {
                            score = unchecked(sum * 100) / maxs;
                        }
                        catch (Exception ex) when (ex is DivideByZeroException or OverflowException)
                        {
                            throw new InvalidOperationException("The maximum score of the matrix makes profit divide by zero.", ex);
                        }

                        if (score >= thresh)
                            o.Append(seq.Name).Append(' ').Append((i + 1).ToString(CultureInfo.InvariantCulture)).Append(" Percentage: ").Append(score.ToString(CultureInfo.InvariantCulture)).Append('\n');
                    }
                }
                else
                {
                    ctx.Messages.Add($"scan_profile mlen:{mlen.ToString(CultureInfo.InvariantCulture)} len:{len.ToString(CultureInfo.InvariantCulture)} lim:{lim.ToString(CultureInfo.InvariantCulture)} '{seq.Name}'");
                    for (int i = 0; i < lim; i++)
                    {
                        float sum = 0.0f;
                        for (int j = 0; j < mlen; j++)
                            sum += fmatrix![j][BaseCode(substr[i + j])];
                        float score = sum * (float)100.0 / maxfs;
                        if (CInt(score) >= thresh)
                            o.Append(seq.Name).Append(' ').Append((i + 1).ToString(CultureInfo.InvariantCulture)).Append(" Percentage: ").Append(CInt(score).ToString(CultureInfo.InvariantCulture)).Append('\n');
                        if (score > maxscore)
                        {
                            ctx.Messages.Add($"maxscore: {CFloatText(score, 6)} sum: {CFloatText(sum, 6)} i:{i.ToString(CultureInfo.InvariantCulture)} '{seq.Name}' {seqnum.ToString(CultureInfo.InvariantCulture)} maxs:{CFloatText(maxfs, 6)}");
                            maxscore = score;
                        }
                    }
                }
            }
        }
        catch (EmbossProgramFatalException e)
        {
            return ProfileFatalResult(ctx, e, outfile);
        }

        return ProfileOutfileResult(ctx, outfile, o.ToString());
    }

    // ------------------------------------------------------------------------------------------------------------ prophet

    /// <summary>
    /// <c>prophet</c> of EMBOSS 6.6.0 (B09 WP111, F439, R15-11): every sequence is aligned to a Gribskov or Henikoff profile by the local dynamic programming of <c>embAlignProfilePathCalc</c> (single-precision matrix, double-precision gap bookkeeping), walked back
    /// by <c>embAlignWalkProfileMatrix</c> and written as an alignment of the consensus of the profile (named like the profile) with the sequence in <c>-aformat</c> (the matrix name of the profile is named to the alignment; <c>alignConsStats</c> replaces it).
    /// </summary>
    internal static EmbossRunResult Prophet(EmbossAcdArgs a, IReadOnlyDictionary<string, string> files)
    {
        var ctx = EmbossProgramBase.Context("prophet");
        var all = EmbossProgramBase.Open("prophet", a, files, ctx, "any");
        if (all is null)
            return EmbossProgramBase.Died(ctx);
        var died = EmbossProgramBase.OpenInfile(ctx, a, files, "prophet", "infile", out string text, out string? directory);
        if (died is not null)
            return died;
        float opencoeff, extendcoeff;
        EmbossAlignArgs.Opened? align;
        try
        {
            opencoeff = a.FloatClamped("gapopen", 1.0f, 0.0f, 100.0f, ctx);
            extendcoeff = a.FloatClamped("gapextend", 1.0f, 0.0f, 100.0f, ctx);
            align = EmbossAlignArgs.Open(a, ctx, "outfile", "prophet", "simple", EmbossOutPath.DefaultBaseName(all.Peek().Name, a.Raw("sequence") ?? ""), EmbossRunEnvironment.Current.RunDate ?? DateTime.Now, files, null, null, null,
                new EmbossAlignArgs.AlignAdmission { MinSequences = 0, MaxSequences = 0, UnsetStrings = true });
            if (align is null)
                return EmbossProgramBase.Died(ctx, "outfile");
        }
        catch (EmbossAcdDieException e)
        {
            return EmbossProgramBase.Died(ctx, e);
        }

        opencoeff = RoundFloat(opencoeff, 8);
        extendcoeff = RoundFloat(extendcoeff, 8);
        if (directory is not null)
            return ProfileDirectoryResult(ctx, directory, align.File);
        try
        {
            var inf = new ProfileLines(text);
            string typeLine = ProfileType(inf);
            if (!typeLine.StartsWith("Gribskov", StringComparison.Ordinal) && !typeLine.StartsWith("Henikoff", StringComparison.Ordinal))
                throw new EmbossProgramFatalException(FatalMessage("prophet.c", 123, "Unrecognised profile/matrix file format"));
            var header = ReadProfileHeader(inf, "prophet.c", ProphetProfileFields);
            int mlen = ProfileRows(header.Length, "prophet");
            // ajAlignSetMatrixName: the name only, no matrix
            var writer = new EmbossAlignmentWriter(align.Format, align.Options with { MatrixName = header.Matrix, MatrixNameOnly = true });
            var fmatrix = ReadProfileMatrix<float>(inf, mlen, ProphetAz, ProphetAz, 134, "prophet.c", t => ScanFloat(t, 0));
            string cons = header.Consensus;
            while (EmbossSeqretPrograms.TryNext(all, ctx, out var seq))
            {
                int begin = all.GetSeqBegin(seq), end = all.GetSeqEnd(seq);
                string substr = EmbossProgramBase.SubS(seq.SeqText, begin - 1, end - 1);
                int slen = substr.Length;
                if (mlen == 0 || slen == 0)
                    throw new InvalidOperationException("The profile or the sequence has no position: the reference program reads a null pointer or an array it never filled.");
                if ((long)slen * mlen > 50_000_000)
                    throw new InvalidOperationException("The path matrix of the alignment is too large to compute.");
                var path = new float[slen * mlen];
                var compass = new int[slen * mlen];
                float score = ProfilePathCalc(substr, mlen, slen, opencoeff, extendcoeff, path, fmatrix, compass);
                var (m, n, start1, start2) = ProfileWalk(path, compass, opencoeff, extendcoeff, cons, substr, mlen, slen, fmatrix);
                // embAlignReportProfile: ajAlignSetRange(start1, start1 + mlen - 1, mlen, 1, start2, start2 + slen - 1, slen, 1) with the lengths of the aligned strings
                int rowLength = m.Length;
                var first = new EmbossAlignedSequence(header.Name, m, Offset: 1, Offend: 0, Usa: "<null>::<null>", Start: start1, End: start1 + rowLength - 1, Len: rowLength, RangeSet: true);
                var second = new EmbossAlignedSequence(seq.Name, n, Offset: 1, Offend: 0, Usa: "<null>::<null>", Start: start2, End: start2 + rowLength - 1, Len: rowLength, RangeSet: true);
                writer.Write(new EmbossPairAlignment(first, second, score) { ConsensusStats = true });
            }

            string outText = writer.Close();
            return ProfileOutfileResult(ctx, align.File, outText);
        }
        catch (EmbossProgramFatalException e)
        {
            return ProfileFatalResult(ctx, e, align.File);
        }
    }

    private const int ProfileDiag = 0, ProfileLeft = 1, ProfileDown = 2;

    // embAlignProfilePathCalc
    private static float ProfilePathCalc(string a, int proflen, int seqlen, float gapopen, float gapextend, float[] path, float[][] pmatrix, int[] compass)
    {
        float ret = -float.MaxValue;
        var maxs = new double[seqlen];
        for (int column = 0; column < seqlen; ++column)
        {
            path[column] = pmatrix[0][BaseCode(a[column])];
            if (path[column] < 0.0)
                path[column] = 0.0f;
            compass[column] = ProfileDiag;
            maxs[column] = path[column] - (pmatrix[0][ProfileGapOpen] * gapopen);
        }

        for (int row = 0; row < proflen; ++row)
        {
            path[row * seqlen] = pmatrix[row][BaseCode(a[0])];
            if (path[row * seqlen] < 0.0)
                path[row * seqlen] = 0.0f;
            compass[row * seqlen] = ProfileDiag;
        }

        for (int row = 1; row < proflen; ++row)
        {
            int column = 1;
            double maxp = path[row * seqlen] - (pmatrix[row][ProfileGapOpen] * gapopen);
            while (column != seqlen)
            {
                double fmscore = pmatrix[row][BaseCode(a[column])];
                double mscore = fmscore + path[(row - 1) * seqlen + (column - 1)];
                compass[row * seqlen + column] = ProfileDiag;
                path[row * seqlen + column] = (float)mscore;

                maxs[column] -= gapextend * pmatrix[row][ProfileGapExtend];
                double fnew = path[row * seqlen + column - 1];
                fnew -= gapopen * pmatrix[row][ProfileGapOpen];
                if (fnew > maxs[column])
                    maxs[column] = fnew;
                if (maxs[column] > mscore)
                {
                    mscore = maxs[column];
                    path[row * seqlen + column] = (float)mscore;
                    compass[row * seqlen + column] = ProfileLeft;
                }

                maxp -= gapextend * pmatrix[row - 1][ProfileGapExtend];
                fnew = path[(row - 1) * seqlen + column];
                fnew -= gapopen * pmatrix[row - 1][ProfileGapOpen];
                if (fnew > maxp)
                    maxp = fnew;
                if (maxp > mscore)
                {
                    mscore = maxp;
                    path[row * seqlen + column] = (float)mscore;
                    compass[row * seqlen + column] = ProfileDown;
                }

                if (mscore < 0.0)
                {
                    path[row * seqlen + column] = 0.0f;
                    compass[row * seqlen + column] = ProfileDiag;
                    mscore = 0.0;
                }

                if (mscore > ret)
                    ret = (float)mscore;
                ++column;
            }
        }

        return ret;
    }

    // embAlignWalkProfileMatrix: the aligned strings (the gaps are '.') and the starts
    private static (string M, string N, int Start1, int Start2) ProfileWalk(float[] path, int[] compass, float gapopen, float gapextend, string cons, string seq, int proflen, int seqlen, float[][] pmatrix)
    {
        const double errbounds = 0.01;
        double pathmax = -(double)int.MaxValue;
        int xpos = 0, ypos = 0;
        for (int row0 = 0; row0 < proflen; ++row0)
        {
            for (int column0 = 0; column0 < seqlen; ++column0)
            {
                if (path[row0 * seqlen + column0] > pathmax)
                {
                    pathmax = path[row0 * seqlen + column0];
                    xpos = column0;
                    ypos = row0;
                }
            }
        }

        int column = xpos, row = ypos;
        var m = new StringBuilder();
        var n = new StringBuilder();
        char ConsAt(int r)
        {
            if (r >= cons.Length)
                throw new InvalidOperationException("The consensus of the profile is shorter than its Length: the reference program reads beyond the end of the string.");
            return cons[r];
        }

        while (row >= 0 && column >= 0)
        {
            double score = path[row * seqlen + column];
            int direction = compass[row * seqlen + column];
            if (direction == ProfileDiag)
            {
                m.Append(ConsAt(row--));
                n.Append(seq[column--]);
                if (row < 0 || column < 0)
                    break;
                if (path[row * seqlen + column] <= 0.0)
                    break;
                continue;
            }

            if (direction == ProfileLeft)
            {
                int gapcnt = 0;
                int ix = column - 1;
                double bimble;
                while (true)
                {
                    bimble = path[row * seqlen + ix] - pmatrix[row][ProfileGapOpen] * gapopen - (gapcnt * pmatrix[row][ProfileGapExtend] * gapextend);
                    if (ix == 0 || Math.Abs(score - bimble) < errbounds)
                        break;
                    --ix;
                    ++gapcnt;
                }

                if (bimble <= 0.0)
                    break;
                for (int i = 0; i <= gapcnt; ++i)
                {
                    m.Append('.');
                    n.Append(seq[column--]);
                }

                continue;
            }

            if (direction == ProfileDown)
            {
                int gapcnt = 0;
                int iy = row - 1;
                double bimble;
                while (true)
                {
                    bimble = path[iy * seqlen + column] - pmatrix[row - 1][ProfileGapOpen] * gapopen - (gapcnt * pmatrix[row - 1][ProfileGapExtend] * gapextend);
                    if (iy == 0 || Math.Abs(score - bimble) < errbounds)
                        break;
                    --iy;
                    ++gapcnt;
                }

                if (bimble <= 0.0)
                    break;
                for (int i = 0; i <= gapcnt; ++i)
                {
                    m.Append(ConsAt(row--));
                    n.Append('.');
                }

                continue;
            }

            throw new EmbossProgramFatalException(FatalMessage("embaln.c", 2433, "Walk Error in Profile Walk"));
        }

        char[] mr = m.ToString().ToCharArray(), nr = n.ToString().ToCharArray();
        Array.Reverse(mr);
        Array.Reverse(nr);
        return (new string(mr), new string(nr), row + 1, column + 1);
    }
}
