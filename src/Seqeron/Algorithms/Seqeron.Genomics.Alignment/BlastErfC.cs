namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The complementary error function exactly as the BLAST+ 2.12 core library evaluates it inside the Spouge finite-size E-value
/// (<c>BLAST_SpougeStoE</c> calls <c>ErfC</c>, a rational-approximation erf/erfc with five ranges: |z| &lt; 0.5 by erf, then erfc on [0.5, 1.5), [1.5, 2.5), [2.5, 4.5) and above).
/// </summary>
/// <remarks>
/// The implementation of BLAST+ 2.12 is not a correctly rounded erfc: in the range [0.5, 1.5) the denominator polynomial of the shipped build has degree 5
/// (the sixth-degree term of the underlying minimax fit is missing), so the values differ from the true erfc by up to about 1.0·10⁻⁷ (relative, growing towards z = 1.5, 6·10⁻⁸ at z = 1.4; elsewhere the two agree to rounding).
/// The Spouge area subtracts nearly equal terms, so that error reaches the sixth printed digit of an E-value in a few per cent of the alignments of a protein search.
/// To reproduce what BLAST+ 2.12 prints the coefficients here are the numbers measured from the installed library (its read-only data section, 53-bit doubles)
/// and the operation order is the one of the compiled function. The approximation family is that of the Boost.Math erf (Boost Software License 1.0, see THIRD-PARTY-NOTICES.md).
/// </remarks>
internal static class BlastErfC
{
    // z < 0.5: erf(z) = z (Y + P(z²)/Q(z²))
    private const double Y0 = 1.0449485778808594;
    private static readonly double[] P0 = [0.08343058921465318, -0.3381651344593609, -0.050999073514677744, -0.007727583458021333, -0.0003227801209646057];
    private static readonly double[] Q0 = [1.0, 0.455004033050794, 0.08752226001422525, 0.008585719250744061, 0.000370900071787748];

    // 0.5 <= z < 1.5: erfc(z) = (Y + P(z - 0.5)/Q(z - 0.5)) e^(-z²)/z, degree-5 denominator
    private const double Y1 = 0.40593576431274414;
    private static readonly double[] P1 = [-0.09809059221628125, 0.17811466584112035, 0.19100369579677542, 0.08889003689678844, 0.01950490012512188, 0.0018042453829701423];
    private static readonly double[] Q1 = [1.0, 1.8475907098300222, 1.4262800484551132, 0.5780528048899024, 0.12385097467900864, 0.011338523357700142];

    // 1.5 <= z < 2.5, shift 1.5
    private const double Y2 = 0.5067281723022461;
    private static readonly double[] P2 = [-0.024350047620769845, 0.03865403750357072, 0.04394818964209516, 0.017567943631180208, 0.0032396240629084215, 0.00023583911559688073];
    private static readonly double[] Q2 = [1.0, 1.5399149494855244, 0.9824037091579202, 0.3257329247824444, 0.05639218374204782, 0.004103697239789046];

    // 2.5 <= z < 4.5, shift 3.5
    private const double Y3 = 0.5405750274658203;
    private static readonly double[] P3 = [0.0029527671653097167, 0.013738442589635533, 0.008408076155555853, 0.0021282562091461863, 0.00025026996154479465, 1.1321240664884757e-05];
    private static readonly double[] Q3 = [1.0, 1.0421781416693843, 0.4425976594815631, 0.09584927263010615, 0.010598290648487654, 0.00047941126952171447];

    // z >= 4.5, variable 1/z
    private const double Y4 = 0.5579090118408203;
    private static readonly double[] P4 = [0.006280571706269649, 0.01753898340524933, -0.21265225287280423, -0.68771768115365, -2.5518551727311523, -3.2272945176414374, -2.817540111451338];
    private static readonly double[] Q4 = [1.0, 2.792577509805753, 11.056723792780016, 15.930646027911795, 22.93673765228806, 13.506417019180288, 5.484091822386417];

    /// <summary>erfc(z) as BLAST+ 2.12 computes it.</summary>
    public static double ErfC(double z) => Impl(z, true);

    private static double Poly(double[] c, double x)
    {
        double r = c[^1];
        for (int i = c.Length - 2; i >= 0; i--)
            r = (r * x) + c[i];
        return r;
    }

    private static double Impl(double z, bool invert)
    {
        if (z < 0)
        {
            if (!invert)
                return -Impl(-z, invert);
            return z < -0.5 ? 2.0 - Impl(-z, invert) : 1.0 + Impl(-z, false);
        }

        double result;
        if (z < 0.5)
        {
            if (z < 1e-10)
                result = z == 0 ? 0.0 : (z * 1.125) + (z * 0.0033791670955125737);
            else
            {
                double zz = z * z;
                result = z * (Y0 + (Poly(P0, zz) / Poly(Q0, zz)));
            }
        }
        else if (invert ? z < 28.0 : z < 5.8)
        {
            invert = !invert;
            if (z < 1.5)
                result = (Y1 + (Poly(P1, z - 0.5) / Poly(Q1, z - 0.5))) * (Math.Exp(-z * z) / z);
            else if (z < 2.5)
                result = (Y2 + (Poly(P2, z - 1.5) / Poly(Q2, z - 1.5))) * (Math.Exp(-z * z) / z);
            else if (z < 4.5)
                result = (Y3 + (Poly(P3, z - 3.5) / Poly(Q3, z - 3.5))) * (Math.Exp(-z * z) / z);
            else
            {
                double x = 1.0 / z;
                result = (Y4 + (Poly(P4, x) / Poly(Q4, x))) * (Math.Exp(-z * z) / z);
            }
        }
        else
        {
            result = 0;
            invert = !invert;
        }

        return invert ? 1.0 - result : result;
    }
}
