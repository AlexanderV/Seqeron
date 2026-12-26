using System.Runtime.CompilerServices;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// The protein scoring matrix of ssearch36 over the whole alphabet of the program (B09 WP114n, row R15-14l): the 23 letters of the built-in matrices, the stop symbol, and the letters J, O and U that init_altpam derives
// (J from the larger of I and L, O from K, U from C); a matrix FILE as initpam of apam.c reads it. Ported from the Apache-2.0 sources of FASTA 36.3.8i (apam.c, initfa.c); see THIRD-PARTY-NOTICES.md.
internal static class FastaProteinMatrix
{
    /// <summary>The letters of the extended matrix: the 23 of the built-in matrices, the stop symbol, then J, O and U.</summary>
    internal const string Letters = "ARNDCQEGHILKMFPSTWYVBZX*JOU";

    // the program's own code order (NCBIstdaa, 0 = the gap slot) and the order of the 1-D matrices (apam_sq)
    private const string Ncbi = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    private const string PamSq = "ARNDCQEGHILKMFPSTWYVBZX*";

    internal sealed record Info(int[,] Ncbi, int Low, int High, bool FromFile, bool MassSpec = false);

    private static readonly ConditionalWeakTable<SubstitutionMatrix, Info> Infos = new();
    private static readonly Dictionary<string, SubstitutionMatrix> Extended = new(StringComparer.Ordinal);

    internal static bool TryInfo(SubstitutionMatrix matrix, out Info info) => Infos.TryGetValue(matrix, out info!);

    /// <summary>True when the matrix already has the letters of the program (built by this class).</summary>
    internal static bool IsExtended(SubstitutionMatrix matrix) => Infos.TryGetValue(matrix, out _);

    /// <summary>The built-in matrix with the stop symbol and the letters J, O, U added (init_pam2 + init_altpam).</summary>
    internal static SubstitutionMatrix Extend(SubstitutionMatrix matrix)
    {
        if (IsExtended(matrix))
            return matrix;
        lock (Extended)
        {
            if (Extended.TryGetValue(matrix.Name, out var cached))
                return cached;
            var (table, low, high) = FastaShuffleStatistics.BuiltInNcbiTable(matrix);
            return Extended[matrix.Name] = Build(matrix.Name, table, low, high, fromFile: false);
        }
    }

    // std_pams[]: the abbreviations of the program (case-sensitive) and the matrix they stand for
    internal static readonly Dictionary<string, string> StandardAbbreviations = new(StringComparer.Ordinal)
    {
        ["VT10"] = "VT10", ["P10"] = "MD10", ["M10"] = "MD10", ["MD10"] = "MD10", ["VT20"] = "VT20", ["P20"] = "MD20", ["M20"] = "MD20", ["MD20"] = "MD20",
        ["VT40"] = "VT40", ["P40"] = "MD40", ["M40"] = "MD40", ["MD40"] = "MD40", ["VT80"] = "VT80", ["BL80"] = "BL80", ["VT120"] = "VT120", ["P120"] = "P120",
        ["BL62"] = "BL62", ["BP62"] = "BL62", ["VT160"] = "VT160", ["BL50"] = "BL50", ["OPT5"] = "OPT5", ["VT200"] = "VT200", ["P250"] = "P250",
    };

    /// <summary>pam_opts: splits <c>NAME-MS</c>, <c>NAME-n</c> and <c>NAME+n</c> into the name, the offset of the scores and the mass-spectrometry flag.</summary>
    internal static (string Name, int Offset, bool MassSpec) PamOpts(string spec)
    {
        int dash = spec.IndexOf('-', StringComparison.Ordinal);
        if (dash >= 0)
        {
            string rest = spec[(dash + 1)..];
            bool ms = rest.StartsWith("MS", StringComparison.Ordinal) || rest.StartsWith("ms", StringComparison.Ordinal);
            return (spec[..dash], ms ? 0 : Atoi(rest), ms);
        }

        int plus = spec.IndexOf('+', StringComparison.Ordinal);
        if (plus >= 0)
            return (spec[..plus], -Atoi(spec[(plus + 1)..]), false);
        return (spec, 0, false);
    }

    /// <summary>A built-in matrix with the scores moved by the offset of its name (<c>BL50+2</c>, <c>BL50-3</c>) and, for <c>-MS</c>, with I/L and Q/K made identical (initfa.c).</summary>
    internal static SubstitutionMatrix Standard(string canonical, int offset, bool massSpec)
    {
        var baseMatrix = FastaBuiltInMatrices.Get(canonical);
        if (offset == 0 && !massSpec)
            return Extend(baseMatrix);
        string key = $"{canonical}|{offset}|{massSpec}";
        lock (Extended)
        {
            if (Extended.TryGetValue(key, out var cached))
                return cached;
            var (bt, _, _) = FastaShuffleStatistics.BuiltInNcbiTable(baseMatrix);
            var t = new int[Ncbi.Length + 1, Ncbi.Length + 1];
            int low = 1, high = -1;
            foreach (char a in PamSq)
            {
                foreach (char b in PamSq)
                {
                    int v = bt[Code(a), Code(b)] - offset;
                    t[Code(a), Code(b)] = v;
                    low = Math.Min(low, v);
                    high = Math.Max(high, v);
                }
            }

            AlsoJou(t);
            int xm = t[Code('A'), Code('X')];
            for (int p = 1; p <= Ncbi.Length; p++)
                t[Ncbi.Length, p] = t[p, Ncbi.Length] = xm;
            if (massSpec)
                MassSpec(t);
            return Extended[key] = Build(canonical, t, low, high, fromFile: false, massSpec);
        }
    }

    // initfa.c, pam_ms: L/I get the larger of their scores, Q/K the rounded mean
    private static void MassSpec(int[,] t)
    {
        int l = Code('L'), i0 = Code('I');
        t[i0, i0] = Math.Max(t[l, l], t[i0, i0]);
        t[l, l] = t[i0, i0];
        t[i0, l] = t[i0, i0];
        t[l, i0] = t[i0, i0];
        for (int i = 1; i <= Ncbi.Length; i++)
        {
            int m = Math.Max(t[i, l], t[i, i0]);
            t[i, l] = m;
            t[i, i0] = m;
            m = Math.Max(t[i0, i], t[l, i]);
            t[l, i] = m;
            t[i0, i] = m;
        }

        int q = Code('Q'), k = Code('K');
        int mean = (t[q, q] + t[k, k] + 1) / 2;
        t[k, k] = mean;
        t[q, q] = mean;
        t[k, q] = mean;
        t[q, k] = mean;
        for (int i = 1; i <= Ncbi.Length; i++)
        {
            int m = (t[i, q] + t[i, k] + 1) / 2;
            t[i, k] = m;
            t[i, q] = m;
            m = (t[k, i] + t[q, i] + 1) / 2;
            t[q, i] = m;
            t[k, i] = m;
        }
    }

    private static int Code(char c) => Ncbi.IndexOf(c, StringComparison.Ordinal);

    // init_altpam: the rows and columns of J, O and U (not in the 1-D matrices); the pairs among J, O and U stay 0
    internal static void AlsoJou(int[,] t)
    {
        int i = Code('I'), l = Code('L'), j = Code('J'), k = Code('K'), o = Code('O'), c0 = Code('C'), u = Code('U'), star = Code('*');
        t[j, j] = Math.Max(t[i, i], t[l, l]);
        foreach (char pc in PamSq)
        {
            int p = Code(pc);
            t[j, p] = Math.Max(t[i, p], t[l, p]);
            t[p, j] = Math.Max(t[p, i], t[p, l]);
        }

        t[o, o] = t[k, k];
        foreach (char pc in PamSq)
        {
            int p = Code(pc);
            t[o, p] = t[k, p];
            t[p, o] = t[p, k];
        }

        t[u, u] = t[c0, c0];
        foreach (char pc in PamSq)
        {
            int p = Code(pc);
            t[u, p] = t[c0, p];
            t[p, u] = t[p, c0];
        }

        t[u, star] = t[star, u] = t[star, star];
    }

    private static SubstitutionMatrix Build(string name, int[,] ncbi, int low, int high, bool fromFile, bool massSpec = false)
    {
        if (fromFile)
        {
            // the program fills the extra slot (the internal gap) with pam_xm = pam2[A][X]
            int xm = ncbi[Code('A'), Code('X')];
            for (int p = 1; p <= Ncbi.Length; p++)
                ncbi[Ncbi.Length, p] = ncbi[p, Ncbi.Length] = xm;
        }

        var sb = new System.Text.StringBuilder();
        sb.Append(' ');
        foreach (char c in Letters)
            sb.Append(' ').Append(c);
        sb.Append('\n');
        foreach (char a in Letters)
        {
            sb.Append(a);
            foreach (char b in Letters)
                sb.Append(' ').Append(ncbi[Code(a), Code(b)]);
            sb.Append('\n');
        }

        var m = SubstitutionMatrix.Parse(sb.ToString(), name);
        Infos.Add(m, new Info(ncbi, low, high, fromFile, massSpec));
        return m;
    }

    /// <summary>
    /// initpam of apam.c for a protein matrix file: the comment lines (<c>#</c>) before the letter line are skipped, the letters of that line are the residues of the following rows IN THE ORDER OF THE LINES (the first token of a row is
    /// skipped, not read), every score is read by <c>atoi</c>; a letter the file lacks scores 0; without a stop symbol in the file the stop symbol takes the row of X (read as codes 0 .. n - 1); with -S X:X is made negative.
    /// </summary>
    internal static SubstitutionMatrix FromFile(string text, string name, bool extSq)
    {
        var lines = SplitLines(text);
        int at = 0;
        while (at < lines.Count && lines[at].StartsWith('#'))
            at++;
        if (at >= lines.Count)
            throw new NotSupportedException("A matrix file without a letter line: the program reads a missing line and stops (refused).");
        var sq = new List<char> { '\0' };
        foreach (char c in lines[at])
        {
            if (char.IsAsciiLetter(c) || c == '*')
                sq.Add(c);
        }

        int lNsq = sq.Count;
        at++;
        var t = new int[Ncbi.Length + 1, Ncbi.Length + 1];
        int maxVal = -1, minVal = 1;
        for (int iaa = 1; iaa < lNsq; iaa++)
        {
            int pi = Code(char.ToUpperInvariant(sq[iaa]));
            if (at >= lines.Count)
                throw new NotSupportedException("A matrix file with fewer rows than letters: the program stops (refused).");
            string[] tok = lines[at++].Split([' ', '\t', '\n'], StringSplitOptions.RemoveEmptyEntries);
            for (int j = 1; j < lNsq; j++)
            {
                int pj = Code(char.ToUpperInvariant(sq[j]));
                if (j >= tok.Length)
                    throw new NotSupportedException("A matrix row with fewer scores than letters: the program reads a null pointer (refused).");
                int v = Atoi(tok[j]);
                if (pi > 0 && pj > 0)
                    t[pi, pj] = v;
                maxVal = Math.Max(maxVal, v);
                minVal = Math.Min(minVal, v);
            }
        }

        AlsoJou(t);
        // apam.c: "is protein but do not have '*' in alphabet": strchr(l_sq, '*') is tested on a string that starts with the NUL of l_sq[0], so it never finds the stop symbol and the
        // stop symbol takes the row and column of X for the codes 0 .. l_nsq - 1 whether or not the file has it (measured: the stop-symbol scores of a file are dead for every code below l_nsq)
        int star = Code('*'), x = Code('X');
        for (int i = 0; i < lNsq && i < Ncbi.Length; i++)
        {
            t[star, i] = t[x, i];
            t[i, star] = t[i, x];
        }

        if (extSq && t[x, x] >= 0)
            t[x, x] = -1;
        return Build(name, t, minVal, maxVal, fromFile: true);
    }

    /// <summary>The letters (and the stop symbol) of the letter line of a matrix file, as initpam collects them.</summary>
    internal static string FileLetters(string text)
    {
        var lines = SplitLines(text);
        int at = 0;
        while (at < lines.Count && lines[at].StartsWith('#'))
            at++;
        return at >= lines.Count ? string.Empty : new string([.. lines[at].Where(c => char.IsAsciiLetter(c) || c == '*')]);
    }

    private static List<string> SplitLines(string text)
    {
        var lines = new List<string>();
        foreach (string l in text.Replace("\r\n", "\n", StringComparison.Ordinal).Split('\n'))
            lines.Add(l);
        if (lines.Count > 0 && lines[^1].Length == 0)
            lines.RemoveAt(lines.Count - 1);
        return lines;
    }

    // the C atoi: optional blanks, a sign, digits; anything else ends the number
    private static int Atoi(string s)
    {
        int i = 0, sign = 1;
        long v = 0;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
            sign = s[i++] == '-' ? -1 : 1;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
            v = Math.Min(v * 10 + (s[i++] - '0'), int.MaxValue);
        return (int)(sign * v);
    }
}
