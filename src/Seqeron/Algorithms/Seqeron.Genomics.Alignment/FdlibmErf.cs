namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Error function rounded like the C library's <c>erf</c> (Sun fdlibm <c>s_erf.c</c>, the code behind CPython's <c>math.erf</c> / glibc;
/// transcribed from the Go port of the same file). The BESST log-normal gap estimator (mathstats <c>log_normal_param_est.py</c>
/// calls <c>math.erf</c>) differences values that are equal to 1 up to 1e-9..1e-16, so a different (even 1e-16 accurate) erf changes its
/// derivative-based root search; this one reproduces the reference bit for bit except for last-bit differences of <c>exp</c>.
/// </summary>
internal static class FdlibmErf
{
    private const double erx = 8.45062911510467529297e-01;
    private const double efx = 1.28379167095512586316e-01;
    private const double efx8 = 1.02703333676410069053e+00;
    private const double pp0 = 1.28379167095512558561e-01;
    private const double pp1 = -3.25042107247001499370e-01;
    private const double pp2 = -2.84817495755985104766e-02;
    private const double pp3 = -5.77027029648944159157e-03;
    private const double pp4 = -2.37630166566501626084e-05;
    private const double qq1 = 3.97917223959155352819e-01;
    private const double qq2 = 6.50222499887672944485e-02;
    private const double qq3 = 5.08130628187576562776e-03;
    private const double qq4 = 1.32494738004321644526e-04;
    private const double qq5 = -3.96022827877536812320e-06;
    private const double pa0 = -2.36211856075265944077e-03;
    private const double pa1 = 4.14856118683748331666e-01;
    private const double pa2 = -3.72207876035701323847e-01;
    private const double pa3 = 3.18346619901161753674e-01;
    private const double pa4 = -1.10894694282396677476e-01;
    private const double pa5 = 3.54783043256182359371e-02;
    private const double pa6 = -2.16637559486879084300e-03;
    private const double qa1 = 1.06420880400844228286e-01;
    private const double qa2 = 5.40397917702171048937e-01;
    private const double qa3 = 7.18286544141962662868e-02;
    private const double qa4 = 1.26171219808761642112e-01;
    private const double qa5 = 1.36370839120290507362e-02;
    private const double qa6 = 1.19844998467991074170e-02;
    private const double ra0 = -9.86494403484714822705e-03;
    private const double ra1 = -6.93858572707181764372e-01;
    private const double ra2 = -1.05586262253232909814e+01;
    private const double ra3 = -6.23753324503260060396e+01;
    private const double ra4 = -1.62396669462573470355e+02;
    private const double ra5 = -1.84605092906711035994e+02;
    private const double ra6 = -8.12874355063065934246e+01;
    private const double ra7 = -9.81432934416914548592e+00;
    private const double sa1 = 1.96512716674392571292e+01;
    private const double sa2 = 1.37657754143519042600e+02;
    private const double sa3 = 4.34565877475229228821e+02;
    private const double sa4 = 6.45387271733267880336e+02;
    private const double sa5 = 4.29008140027567833386e+02;
    private const double sa6 = 1.08635005541779435134e+02;
    private const double sa7 = 6.57024977031928170135e+00;
    private const double sa8 = -6.04244152148580987438e-02;
    private const double rb0 = -9.86494292470009928597e-03;
    private const double rb1 = -7.99283237680523006574e-01;
    private const double rb2 = -1.77579549177547519889e+01;
    private const double rb3 = -1.60636384855821916062e+02;
    private const double rb4 = -6.37566443368389627722e+02;
    private const double rb5 = -1.02509513161107724954e+03;
    private const double rb6 = -4.83519191608651397019e+02;
    private const double sb1 = 3.03380607434824582924e+01;
    private const double sb2 = 3.25792512996573918826e+02;
    private const double sb3 = 1.53672958608443695994e+03;
    private const double sb4 = 3.19985821950859553908e+03;
    private const double sb5 = 2.55305040643316442583e+03;
    private const double sb6 = 4.74528541206955367215e+02;
    private const double sb7 = -2.24409524465858183362e+01;

    public static double Erf(double x)
    {
        const double veryTiny = 2.848094538889218e-306, small = 1.0 / (1 << 28);
        if (double.IsNaN(x)) return double.NaN;
        if (double.IsPositiveInfinity(x)) return 1;
        if (double.IsNegativeInfinity(x)) return -1;
        bool sign = false;
        if (x < 0) { x = -x; sign = true; }
        if (x < 0.84375)
        {
            double temp;
            if (x < small)
                temp = x < veryTiny ? 0.125 * (8.0 * x + efx8 * x) : x + efx * x;
            else
            {
                double z = x * x;
                double r = pp0 + z * (pp1 + z * (pp2 + z * (pp3 + z * pp4)));
                double s = 1 + z * (qq1 + z * (qq2 + z * (qq3 + z * (qq4 + z * qq5))));
                temp = x + x * (r / s);
            }
            return sign ? -temp : temp;
        }
        if (x < 1.25)
        {
            double s = x - 1;
            double p = pa0 + s * (pa1 + s * (pa2 + s * (pa3 + s * (pa4 + s * (pa5 + s * pa6)))));
            double q = 1 + s * (qa1 + s * (qa2 + s * (qa3 + s * (qa4 + s * (qa5 + s * qa6)))));
            return sign ? -erx - p / q : erx + p / q;
        }
        if (x >= 6) return sign ? -1 : 1;
        double t = 1 / (x * x), rr, ss;
        if (x < 1 / 0.35)
        {
            rr = ra0 + t * (ra1 + t * (ra2 + t * (ra3 + t * (ra4 + t * (ra5 + t * (ra6 + t * ra7))))));
            ss = 1 + t * (sa1 + t * (sa2 + t * (sa3 + t * (sa4 + t * (sa5 + t * (sa6 + t * (sa7 + t * sa8)))))));
        }
        else
        {
            rr = rb0 + t * (rb1 + t * (rb2 + t * (rb3 + t * (rb4 + t * (rb5 + t * rb6)))));
            ss = 1 + t * (sb1 + t * (sb2 + t * (sb3 + t * (sb4 + t * (sb5 + t * (sb6 + t * sb7))))));
        }
        double zz = BitConverter.Int64BitsToDouble(BitConverter.DoubleToInt64Bits(x) & unchecked((long)0xffffffff00000000UL));
        double e = Math.Exp(-zz * zz - 0.5625) * Math.Exp((zz - x) * (zz + x) + rr / ss);
        return sign ? e / x - 1 : 1 - e / x;
    }
}
