namespace Seqeron.Genomics.Alignment;

// E1_to_s of scaleswn.c (B09 WP114g, row R15-14f): the score that has an E() value, the threshold of the search for further local alignments of a library sequence. Ported from the Apache-2.0 sources of FASTA 36.3.8i; see THIRD-PARTY-NOTICES.md.
public static partial class FastaShuffleStatistics
{
    internal const int BigScore = 500000000;

    // E_to_zs
    private static double EToZs(double e, long entries)
    {
        double ev = e / entries;
        double z = (Math.Log(ev) + EulerG) / -PiSqrt6;
        return z * 10.0 + 50.0;
    }

    /// <summary>E1_to_s: <paramref name="stat"/> null = no statistics (-z -1); a statistics branch the function does not know (-z 6) gives 999 and a warning.</summary>
    internal static int E1ToS(double eValue, int n0, int n1, int dbSize, Stat? stat, Action<string>? warn)
    {
        if (stat is null || n0 < LengthCutoff || n1 < LengthCutoff)
            return BigScore;
        double a0 = n0, a1 = n1;
        double zs = (EToZs(eValue, dbSize) - 50.0) / 10.0;
        double p = eValue / dbSize;
        int score;
        switch (stat.Branch)
        {
            case StatisticsBranch.UnscaledNormal:
                score = CInt(zs * stat.MeanVarSqrt + stat.Mu);
                break;
            case StatisticsBranch.LengthRegression:
            case StatisticsBranch.LengthRegressionIterated:
                score = CInt(zs * stat.MeanVarSqrt + stat.Rho * (LnFact * Math.Log(a1)) + stat.Mu);
                break;
            case StatisticsBranch.MaximumLikelihood:
                score = CInt((Math.Log(stat.K * a0 * a1) - Math.Log(p)) / stat.Lambda + 0.5);
                break;
            case StatisticsBranch.AltschulGish:
            {
                double a0f = Math.Log(stat.K * a0 * a1) / stat.H;
                double mp = a0 - a0f, np = a1 - a0f;
                if (np < 1.0)
                    np = 1.0;
                if (mp < 1.0)
                    mp = 1.0;
                score = CInt((Math.Log(stat.K * mp * np) - Math.Log(p)) / stat.Lambda + 0.5);
                break;
            }

            default:
                warn?.Invoke("*** Warning [scaleswn.c:2828] statistics method: 6 not yet supported ***\n");
                score = 999;
                break;
        }

        return score < 0 ? 0 : score;
    }
}
