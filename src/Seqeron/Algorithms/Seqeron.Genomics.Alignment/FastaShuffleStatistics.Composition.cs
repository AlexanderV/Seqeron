using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// -z 6 (B09 WP114e2, row R15-14d3): maximum likelihood with the composition of the library sequence. Ported from the Apache-2.0 sources of FASTA 36.3.8i: scaleswn.c (proc_hist_ml2, mle_cen2, mle2_func, the
// Nelder-Mead simplex of Numerical Recipes in C) and karlin.c (init_karlin, do_karlin, karlin); see THIRD-PARTY-NOTICES.md.
public static partial class FastaShuffleStatistics
{
    private const int SimplexIterationLimit = 50_000;   // the program has no limit; the 548 measured fits end within 166 iterations, a fit that needs more is one of those the program never ends (every such oracle row is a timeout)

    // proc_hist_ml2 (-z 6): geometric mean of the compositions, then the four-parameter fit; with do_trim the lowest and highest f_cen/2 of the scores are censored
    private static Stat ProcHistMl2(Entry[] e, int nstats, HistContext c, bool doTrim)
    {
        int n0 = c.N0;
        double aveComp = 0.0;
        int ns = 0;
        for (int i = 0; i < nstats; i++)
        {
            if (e[i].Comp > 0.0)
            {
                aveComp += Math.Log(e[i].Comp);
                ns++;
            }
        }

        if (ns == 0)
            throw new NotSupportedException("-z 6 where the Karlin lambda of the composition is undefined for every sequence (non-negative expected score): the average composition is not a number and the Nelder-Mead fit of the program never ends (refused).");
        aveComp /= ns;
        aveComp = Math.Exp(aveComp);
        for (int i = 0; i < nstats; i++)
        {
            if (e[i].Comp < 0.0)
                e[i].Comp = aveComp;
        }

        double fCen = 0.0;
        if (doTrim)
            fCen = nstats / 20 > 500 ? 500.0 / nstats : 0.05;
        var p = MleCen2(e, nstats, n0, fCen);
        if (p is null)
            return ProcHistN(e, nstats, c, doTrim);
        double aveLambda = 1.0 / (aveComp * p[3]);
        string label = c.ShuffledLabel(nstats);
        string text = doTrim
            ? label + " MLE-2-cen statistics: a0= " + CFormatF(p[0], 4).PadLeft(6) + ";  a1=" + CFormatF(p[1], 4).PadLeft(6) + "; a2=" + CFormatF(p[2], 4).PadLeft(6) + "; b1=" + CFormatF(p[3], 4).PadLeft(6)
                + " (cen=" + Inv((int)((double)nstats * fCen)) + ")\n  ave Lambda:" + CFormatF(aveLambda, 4).PadLeft(6)
            : label + " MLE-2 statistics: a0= " + CFormatF(p[0], 4).PadLeft(6) + ";  a1=" + CFormatF(p[1], 4).PadLeft(6) + "; a2=" + CFormatF(p[2], 4).PadLeft(6) + "; b1=" + CFormatF(p[3], 4).PadLeft(6)
                + "\n  ave Lamdba: " + CFormatF(aveLambda, 4).PadLeft(6);
        return new Stat
        {
            Branch = StatisticsBranch.MaximumLikelihoodComposition,
            A0 = p[0],
            A1 = p[1],
            A2 = p[2],
            B1 = p[3],
            AveComp = aveComp,
            Lambda = aveLambda,
            ANo = n0,
            Text = text,
        };
    }

    // mle_cen2: the censored fit (null = the program returns -1 and proc_hist_n follows)
    private static double[]? MleCen2(Entry[] sptr, int n, int m, double fc)
    {
        int nf = (int)((fc / 2.0) * n);
        int start = nf, stop = n - nf;
        StSort(sptr, n);
        double avglenL, avglenH, avgcompL, avgcompH, cenL, cenH;
        if (nf > 0)
        {
            avglenL = avglenH = 0.0;
            avgcompL = avgcompH = 0.0;
            for (int i = 0; i < start; i++)
            {
                avglenL += sptr[i].N1;
                avgcompL += sptr[i].Comp;
            }

            avglenL /= start;
            avgcompL /= start;
            for (int i = stop; i < n; i++)
            {
                avglenH += sptr[i].N1;
                avgcompH += sptr[i].Comp;
            }

            avglenH /= n - stop;
            avgcompH /= n - stop;
            cenL = sptr[start].Score;
            cenH = sptr[stop].Score;
            if (cenL >= cenH)
                return null;
        }
        else
        {
            avglenL = avglenH = cenL = cenH = 0.0;
            avgcompL = avgcompH = 1.0;
        }

        double[] prm = [10.0, -10.0, 1.0, 1.0];
        double[] lambdas = [1.0, 0.5, 0.1, 0.01];
        Simplex(prm, lambdas, p => Mle2Func(p, sptr, n, start, stop, m, cenL, cenH, avglenL, avglenH, avgcompL, avgcompH));
        return prm;
    }

    // mle2_func: the log-likelihood of the scores start .. stop with the censored low and high scores counted by their averages
    private static double Mle2Func(double[] prm, Entry[] values, int n, int start, int stop, int m, double cenL, double cenH, double avglenL, double avglenH, double avgcompL, double avgcompH)
    {
        double a0 = prm[0], a1 = prm[1], a2 = prm[2], b1 = prm[3];
        double l = 0, y;
        if (start > 0)
        {
            y = -(cenL - (a0 + a1 * avgcompL + a2 * avgcompL * Math.Log(m * avglenL))) / (b1 * avgcompL);
            l += (double)start * Math.Exp(y);
        }

        for (int i = start; i < stop; i++)
        {
            double score = values[i].Score;
            double length = values[i].N1;
            double comp = values[i].Comp;
            y = -(score - (a0 + a1 * comp + a2 * comp * Math.Log(m * length))) / (b1 * comp);
            l += -y + Math.Exp(y) + Math.Log(b1 * comp);
        }

        if (stop < n)
        {
            y = -(cenH - (a0 + a1 * avgcompH + a2 * avgcompH * Math.Log(m * avglenH))) / (b1 * avgcompH);
            l -= (double)(n - stop) * Math.Exp(y);
        }

        return l;
    }

    // the Nelder-Mead simplex of the program (Numerical Recipes in C), statement by statement; TOLERANCE 1e-12, TINY 1e-6
    private static void Simplex(double[] fitparams, double[] lambda, Func<double[], double> minfunc)
    {
        const double tolerance = 1.0e-12;
        int nparam = fitparams.Length;
        var psum = new double[nparam];
        var ptry = new double[nparam];
        var vals = new double[nparam + 1];
        var param = new double[nparam + 1][];
        for (int i = 0; i <= nparam; i++)
            param[i] = new double[nparam];

        for (int i = 0; i < nparam; i++)
            param[0][i] = fitparams[i];
        for (int i = 1; i < nparam + 1; i++)
        {
            for (int j = 0; j < nparam; j++)
                param[i][j] = fitparams[j] + lambda[j] * ((i - 1) == j ? 1 : 0);
        }

        for (int i = 0; i < nparam + 1; i++)
            vals[i] = minfunc(param[i]);

        for (int j = 0; j < nparam; j++)
        {
            double sum = 0.0;
            for (int i = 0; i < nparam + 1; i++)
                sum += param[i][j];
            psum[j] = sum;
        }

        int iteration = 0;
        while (true)
        {
            if (iteration++ > SimplexIterationLimit)
                throw new NotSupportedException("The Nelder-Mead fit of -z 6 does not converge (the program has no iteration limit and does not end; refused).");
            int ilo = 0, ihi, inhi;
            if (vals[0] > vals[1])
            {
                ihi = 0;
                inhi = 1;
            }
            else
            {
                ihi = 1;
                inhi = 0;
            }

            for (int i = 0; i < nparam + 1; i++)
            {
                if (vals[i] <= vals[ilo])
                    ilo = i;
                if (vals[i] > vals[ihi])
                {
                    inhi = ihi;
                    ihi = i;
                }
                else if (vals[i] > vals[inhi] && i != ihi)
                {
                    inhi = i;
                }
            }

            double rtol = 2.0 * Math.Abs(vals[ihi] - vals[ilo]) / (Math.Abs(vals[ihi]) + Math.Abs(vals[ilo]) + Tiny);
            if (rtol < tolerance)
            {
                (vals[0], vals[ilo]) = (vals[ilo], vals[0]);
                for (int i = 0; i < nparam; i++)
                    (param[0][i], param[ilo][i]) = (param[ilo][i], param[0][i]);
                break;
            }

            bool changed = false;
            double ytry = EvalFunc(param, vals, psum, ptry, nparam, minfunc, ihi, -1.0, ref changed);
            if (ytry <= vals[ilo])
            {
                EvalFunc(param, vals, psum, ptry, nparam, minfunc, ihi, 2.0, ref changed);
            }
            else if (ytry >= vals[inhi])
            {
                double ysave = vals[ihi];
                ytry = EvalFunc(param, vals, psum, ptry, nparam, minfunc, ihi, 0.5, ref changed);
                if (ytry >= ysave)
                {
                    changed = true;
                    for (int i = 0; i < nparam + 1; i++)
                    {
                        if (i == ilo)
                            continue;
                        for (int j = 0; j < nparam; j++)
                            param[i][j] = psum[j] = 0.5 * (param[i][j] + param[ilo][j]);
                        vals[i] = minfunc(psum);
                    }

                    for (int j = 0; j < nparam; j++)
                    {
                        double sum = 0.0;
                        for (int i = 0; i < nparam + 1; i++)
                            sum += param[i][j];
                        psum[j] = sum;
                    }
                }
            }

            // the program has no iteration limit: a pass that leaves the simplex unchanged (every trial value is NaN or not better) repeats forever
            if (!changed)
                throw new NotSupportedException("The Nelder-Mead fit of -z 6 reaches a state that no step changes (the function values are not numbers) and never ends in the program (refused).");
        }

        for (int i = 0; i < nparam; i++)
            fitparams[i] = param[0][i];
    }

    private static double EvalFunc(double[][] param, double[] vals, double[] psum, double[] ptry, int nparam, Func<double[], double> minfunc, int ihi, double factor, ref bool changed)
    {
        double fac1 = (1.0 - factor) / nparam;
        double fac2 = fac1 - factor;
        for (int j = 0; j < nparam; j++)
            ptry[j] = psum[j] * fac1 - param[ihi][j] * fac2;
        double ytry = minfunc(ptry);
        if (ytry < vals[ihi])
        {
            changed = true;
            vals[ihi] = ytry;
            for (int j = 0; j < nparam; j++)
            {
                psum[j] += ptry[j] - param[ihi][j];
                param[ihi][j] = ptry[j];
            }
        }

        return ytry;
    }

    // do_karlin / init_karlin: the Karlin lambda and H of the score distribution of a query frame and a library sequence. Residues are counted by the program's hash class (hsqx: slot 0 is the slot of the first class and is
    // never read, as in the program), every code of the alphabet counts once more, the weights are 100 / (length + nsq); the score table is indexed by the codes of the alphabet (1 .. nsq, nsq the internal slot).
    // comp = 1 / lambda; (-1, -1) where karlin() fails.
    internal static (double Comp, double H) KarlinComposition(int[] query, int[] library, int[,] table, int nsq, int[] hash, int high, int low, int length = -1)
    {
        double[] f0 = Frequencies(query, nsq, hash, -1);
        double[] f1 = Frequencies(library, nsq, hash, length);
        int range = high - low + 1;
        var p = new double[range + 1];
        for (int i = 1; i <= nsq; i++)
        {
            for (int j = 1; j <= nsq; j++)
            {
                int ix = table[i, j] - low;
                if (ix < 0 || ix > range)
                    throw new NotSupportedException("A matrix score outside the extreme pair of the matrix: the program writes outside its array (undefined behaviour, refused).");
                p[ix] += f0[i] * f1[j];
            }
        }

        double total = 0.0;
        for (int i = 0; i <= range; i++)
            total += p[i];
        if (total <= 0.00001)
            return (-1.0, -1.0);
        for (int i = 0; i <= range; i++)
            p[i] /= total;
        if (!FastaUngappedKarlin.Karlin(low, high, p, out double lambda, out double h))
            return (-1.0, -1.0);
        return (1.0 / lambda, h);
    }

    private const int Nmap = 33, NmapX = 23;   // karlin.c NMAP, NMAP_X: unmapped residues count for the residue of code 23

    private static double[] Frequencies(int[] sequence, int nsq, int[] hash, int length)
    {
        var count = new int[Nmap + 1];
        for (int i = 1; i <= nsq; i++)
            count[i] = 1;
        foreach (int code in sequence)
        {
            if (code == 0)
                break;   // the program counts up to the first NUL (the reverse complement of X)
            count[hash[code]]++;
        }

        count[NmapX] += count[Nmap];
        double weight = 100.0 / ((length >= 0 ? length : sequence.Length) + nsq);   // the counts run to the first NUL of the string, the weight takes the length n1 of the sequence
        var f = new double[nsq + 1];
        for (int i = 1; i <= nsq; i++)
            f[i] = weight * count[i];
        return f;
    }

    // the hash classes of the nucleotide codes (hntx): A 0, C 1, G 2, T 3, U 3, R 0, Y 1, M 0, W 0, S 1, K 2, D 0, H 0, V 0, B 1, N and X unmapped (33)
    private static readonly int[] NucleotideHash = Ssearch36Extended.ExtendNucleotideHash([33, 0, 1, 2, 3, 3, 0, 1, 0, 0, 1, 2, 0, 0, 0, 1, 33, 33]);

    internal static (double Comp, double H) NucleotideComposition(int[] query, int[] library, FastaNucleotideScoring.Scoring scoring, int length = -1)
        => KarlinComposition(query, library, scoring.Table, FastaNucleotideScoring.XCode, NucleotideHash, scoring.High, scoring.Low, length);

    // the 28 codes of the program's protein alphabet (NCBIstdaa) and the class of every code for the composition counts (h_NCBIstdaa_ext; 33 = not mapped)
    internal const string NcbiAlphabet = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    private static readonly int[] ProteinHash = Ssearch36Extended.ExtendProteinHash([33, 1, 13, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 33, 21, 5, 3, 33, 10, 11]);
    private const string FastaLetters = "ARNDCQEGHILKMFPSTWYVBZX*";   // pam_sq: the symbols of the program's 1-D matrices

    // the `*` row of the matrices of the program, which no residue pair reaches (`*` ends a sequence): measured with extract_fasta_protein_star.py from the comp / H values that `ssearch36 -z 6` prints
    // (the only candidate of 'the row of X' or 'a constant', and `*:*`, that reproduces all printed values of 30 pairs per matrix): name, constant (null = the row of X), `*:*`
    private static readonly Dictionary<string, (int? Constant, int StarStar)> StarRows = new(StringComparer.Ordinal)
    {
        ["BL50"] = (null, 7), ["BL62"] = (null, 6), ["BL80"] = (null, 6), ["P250"] = (null, 8), ["OPT5"] = (-2, 10), ["VT200"] = (-1, 6), ["VT160"] = (-7, 6), ["P120"] = (null, 6),
        ["VT120"] = (-1, 6), ["VT80"] = (-1, 8), ["MD40"] = (-1, 9), ["VT40"] = (-1, 8), ["MD20"] = (-1, 9), ["VT20"] = (-1, 8), ["MD10"] = (-1, 9), ["VT10"] = (-1, 8),
    };

    private static readonly Dictionary<string, (int[,] Table, int Low, int High)> ProteinTables = new(StringComparer.Ordinal);

    // init_pam2 + init_altpam + init_pamx for a built-in protein matrix: the table over the codes 1 .. 28 (28 = the internal slot, scored pam_xm), and pam_l / pam_h
    internal static (int[,] Table, int Low, int High) ProteinNcbiTable(SubstitutionMatrix matrix)
        => FastaProteinMatrix.TryInfo(matrix, out var info) ? (info.Ncbi, info.Low, info.High) : BuiltInNcbiTable(matrix);

    internal static (int[,] Table, int Low, int High) BuiltInNcbiTable(SubstitutionMatrix matrix)
    {
        lock (ProteinTables)
        {
            if (ProteinTables.TryGetValue(matrix.Name, out var cached))
                return cached;
            if (!StarRows.TryGetValue(matrix.Name.ToUpperInvariant(), out var star))
                throw new NotSupportedException($"The composition table (-z 6) was measured for the built-in matrices only (not for '{matrix.Name}').");
            var t = new int[NcbiAlphabet.Length + 1, NcbiAlphabet.Length + 1];
            int Code(char c) => NcbiAlphabet.IndexOf(c, StringComparison.Ordinal);
            foreach (char a in FastaLetters[..^1])
            {
                foreach (char b in FastaLetters[..^1])
                    t[Code(a), Code(b)] = matrix.GetScore(a, b);
                int v = star.Constant ?? matrix.GetScore('X', a);
                t[Code(a), Code('*')] = t[Code('*'), Code(a)] = v;
            }

            int star2 = Code('*');
            t[star2, star2] = star.StarStar;
            int low = 1, high = -1;
            foreach (char a in FastaLetters)
            {
                foreach (char b in FastaLetters)
                {
                    low = Math.Min(low, t[Code(a), Code(b)]);
                    high = Math.Max(high, t[Code(a), Code(b)]);
                }
            }

            int i = Code('I'), l = Code('L'), j = Code('J'), k = Code('K'), o = Code('O'), c0 = Code('C'), u = Code('U');
            t[j, j] = Math.Max(t[i, i], t[l, l]);
            foreach (char pc in FastaLetters)
            {
                int p = Code(pc);
                t[j, p] = Math.Max(t[i, p], t[l, p]);
                t[p, j] = Math.Max(t[p, i], t[p, l]);
            }

            t[o, o] = t[k, k];
            foreach (char pc in FastaLetters)
            {
                int p = Code(pc);
                t[o, p] = t[k, p];
                t[p, o] = t[p, k];
            }

            t[u, u] = t[c0, c0];
            foreach (char pc in FastaLetters)
            {
                int p = Code(pc);
                t[u, p] = t[c0, p];
                t[p, u] = t[p, c0];
            }

            t[u, star2] = t[star2, u] = t[star2, star2];
            // the program fills the extra slot (nsq) with pam_xm = pam2[A][X]
            int xm = matrix.GetScore('A', 'X');
            for (int p = 1; p <= NcbiAlphabet.Length; p++)
                t[NcbiAlphabet.Length, p] = t[p, NcbiAlphabet.Length] = xm;
            return ProteinTables[matrix.Name] = (t, low, high);
        }
    }

    // -z 6 with the extended alphabet (-S): the sequences are already in the codes of the program, the lower-case codes count as not mapped
    internal static (double Comp, double H) ProteinCompositionNcbi(SubstitutionMatrix matrix, int[] query, int[] library, int length = -1)
    {
        var (table, low, high) = ProteinNcbiTable(matrix);
        return KarlinComposition(query, library, table, NcbiAlphabet.Length, ProteinHash, high, low, length);
    }

    private static (double Comp, double H) ProteinComposition(SubstitutionMatrix matrix, int[] query, int[] library, int length = -1)
    {
        var (table, low, high) = ProteinNcbiTable(matrix);
        int[] ToNcbi(int[] codes) => [.. codes.Select(c => c >= matrix.Alphabet.Length ? 0 : NcbiAlphabet.IndexOf(matrix.Alphabet[c], StringComparison.Ordinal))];   // the code of a NUL byte (one beyond the alphabet) is the code 0
        return KarlinComposition(ToNcbi(query), ToNcbi(library), table, NcbiAlphabet.Length, ProteinHash, high, low, length);
    }
}
