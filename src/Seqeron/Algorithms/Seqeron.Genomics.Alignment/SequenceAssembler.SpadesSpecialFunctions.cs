namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// <c>erfc</c>, <c>zeta</c> and the skew-normal density bit for bit as the Boost.Math calls of <c>kmer_coverage_model.cpp</c> evaluate them: with the default
    /// <c>promote_double</c> policy Boost runs its 53-bit rational approximations (<c>erf_imp</c>, <c>zeta_imp_prec</c>, Boost Software License 1.0) in x87
    /// <c>long double</c> and rounds the result to <c>double</c>, and multiplies <c>pdf(normal) · cdf(normal) · 2 / scale</c>. The k-mer coverage model is fitted by
    /// Nelder-Mead on a likelihood with flat directions (e.g. a large <c>zp</c>), where the last bit of a value decides the path of the simplex, so the x87 arithmetic
    /// (64-bit significand, rounding after every operation) is reproduced here with double-doubles (F2702).
    /// </summary>
    private static class SpadesBoostMath
    {
        private readonly record struct Dd(double Hi, double Lo)
        {
            public static Dd Of(double x) => new(x, 0);

            private static Dd Norm(double hi, double lo)
            {
                double s = hi + lo;
                return new Dd(s, lo - (s - hi));
            }

            public static Dd operator +(Dd a, Dd b)
            {
                double s = a.Hi + b.Hi, bv = s - a.Hi, e = (a.Hi - (s - bv)) + (b.Hi - bv);
                return Norm(s, e + a.Lo + b.Lo);
            }

            public static Dd operator -(Dd a) => new(-a.Hi, -a.Lo);
            public static Dd operator -(Dd a, Dd b) => a + -b;

            public static Dd operator *(Dd a, Dd b)
            {
                double p = a.Hi * b.Hi, e = Math.FusedMultiplyAdd(a.Hi, b.Hi, -p);
                return Norm(p, e + a.Hi * b.Lo + a.Lo * b.Hi);
            }

            public static Dd operator /(Dd a, Dd b)
            {
                double q1 = a.Hi / b.Hi;
                Dd r = a - b * Of(q1);
                double q2 = r.Hi / b.Hi;
                r -= b * Of(q2);
                return Norm(q1, q2) + Of(r.Hi / b.Hi);
            }
        }

        /// <summary>An x87 extended-precision value: a double-double rounded to a 64-bit significand (half to even) after every operation.</summary>
        private readonly record struct X87(double Hi, double Lo)
        {
            public static X87 Of(double x) => new(x, 0);

            public static X87 Round(Dd v)
            {
                long bits = BitConverter.DoubleToInt64Bits(v.Hi);
                int e = (int)((bits >> 52) & 0x7FF) - 1023;
                if (v.Lo == 0 || e < -950 || e > 1000) return new X87(v.Hi, v.Lo); // zero, non-finite and the far ends of the range stay as they are
                if ((bits & 0x000FFFFFFFFFFFFFL) == 0 && (v.Lo < 0) != (bits < 0)) e--; // just below a power of two
                double quantum = BitConverter.Int64BitsToDouble((long)(e - 63 + 1023) << 52);
                double lo = Math.Round(v.Lo / quantum) * quantum, hi = v.Hi + lo;
                return new X87(hi, lo - (hi - v.Hi));
            }

            private Dd Wide => new(Hi, Lo);
            public static X87 operator +(X87 a, X87 b) => Round(a.Wide + b.Wide);
            public static X87 operator -(X87 a, X87 b) => Round(a.Wide - b.Wide);
            public static X87 operator *(X87 a, X87 b) => Round(a.Wide * b.Wide);
            public static X87 operator /(X87 a, X87 b) => Round(a.Wide / b.Wide);

            /// <summary><c>(double)value</c>: <see cref="Hi"/> is the half-to-even rounding of the value.</summary>
            public double ToDouble() => Hi;

            /// <summary><c>expl(x)</c> as significand and binary exponent (the exponent is applied after the last operation).</summary>
            public static (X87 Value, int Scale) Exp(X87 x)
            {
                (Dd value, int scale) = ExpParts(x.Wide);
                return (Round(value), scale);
            }

            public static X87 Polynomial(X87[] coefficients, X87 x)
            {
                Dd sum = coefficients[^1].Wide, at = x.Wide;
                for (int i = coefficients.Length - 2; i >= 0; i--) sum = sum * at + coefficients[i].Wide;
                return Round(sum);
            }
        }

        private static readonly Dd Ln2 = new(0.69314718055994529, 2.3190468138462996e-17);

        private const int ExpSteps = 256;
        private static readonly Dd Sixth = Dd.Of(1) / Dd.Of(6);

        // 2^(j/256): the square roots 2^(1/2), 2^(1/4), ..., 2^(1/256) by Newton steps, then their products
        private static readonly Dd[] PowersOfTwo = BuildPowersOfTwo();

        private static Dd[] BuildPowersOfTwo()
        {
            var roots = new Dd[8];
            Dd value = Dd.Of(2);
            for (int i = 0; i < roots.Length; i++)
            {
                Dd y = Dd.Of(Math.Sqrt(value.Hi));
                for (int step = 0; step < 2; step++) y = (y + value / y) * Dd.Of(0.5);
                roots[i] = value = y;
            }

            var result = new Dd[ExpSteps];
            for (int j = 0; j < result.Length; j++)
            {
                Dd product = Dd.Of(1);
                for (int bit = 0; bit < roots.Length; bit++)
                    if ((j & (1 << bit)) != 0) product *= roots[7 - bit];
                result[j] = product;
            }

            return result;
        }

        // e^x for a double-double x: x = (256·k + j)·ln2/256 + r, e^x = 2^k · 2^(j/256) · e^r with |r| <= ln2/512; the scaling by 2^k is applied last
        private static (Dd Value, int Scale) ExpParts(Dd x)
        {
            int n = (int)Math.Round(x.Hi * (ExpSteps / Ln2.Hi));
            Dd r = x - Ln2 * Dd.Of((double)n / ExpSteps);
            // the terms of e^r - 1 above the third are below 2^-30 of it, so plain doubles carry them beyond 2^-83
            double h = r.Hi, tail = h * h * h * h * (1.0 / 24 + h * (1.0 / 120 + h * (1.0 / 720 + h * (1.0 / 5040 + h / 40320))));
            Dd r2 = r * r, sum = r + r2 * Dd.Of(0.5) + r2 * r * Sixth + Dd.Of(tail);
            Dd power = PowersOfTwo[n & (ExpSteps - 1)];
            return (power + power * sum, n >> 8);
        }

        /// <summary><c>boost::math::erfc(double)</c>.</summary>
        public static double Erfc(double x)
        {
            if (double.IsNaN(x)) return double.NaN;
            if (x <= -6) return 2;                  // erfc(6) < 2^-54
            if (x < -0.5) return (X87.Of(2) - ErfcNonNegative(-x)).ToDouble();
            if (x < 0) return (X87.Of(1) + Erf(-x)).ToDouble();
            return ErfcNonNegative(x).ToDouble();
        }

        // erf_imp, 0 <= z < 0.5
        private static X87 Erf(double z)
        {
            X87 x = X87.Of(z);
            if (z < 1e-10)
                return z == 0 ? X87.Of(0) : x * X87.Of(1.125) + x * ErfTiny;
            X87 zz = x * x;
            return x * (X87.Of(1.044948577880859375) + X87.Polynomial(ErfSmallP, zz) / X87.Polynomial(ErfSmallQ, zz));
        }

        // erf_imp(z, invert = true), z >= 0
        private static X87 ErfcNonNegative(double z)
        {
            if (z < 0.5) return X87.Of(1) - Erf(z);
            if (z >= 28) return X87.Of(0);
            X87 x = X87.Of(z), result;
            if (z < 1.5)
            {
                X87 t = x - X87.Of(0.5);
                result = X87.Of(0.405935764312744140625) + X87.Polynomial(ErfMidP, t) / X87.Polynomial(ErfMidQ, t);
                (X87 exp, int scale) = X87.Exp(X87.Of(0) - x * x);
                result *= exp / x;
                return new X87(Math.ScaleB(result.Hi, scale), Math.ScaleB(result.Lo, scale));
            }

            if (z < 2.5)
            {
                X87 t = x - X87.Of(1.5);
                result = X87.Of(0.50672817230224609375) + X87.Polynomial(ErfUpperP, t) / X87.Polynomial(ErfUpperQ, t);
            }
            else if (z < 4.5)
            {
                X87 t = x - X87.Of(3.5);
                result = X87.Of(0.5405750274658203125) + X87.Polynomial(ErfFarP, t) / X87.Polynomial(ErfFarQ, t);
            }
            else
            {
                X87 t = X87.Of(1) / x;
                result = X87.Of(0.5579090118408203125) + X87.Polynomial(ErfTailP, t) / X87.Polynomial(ErfTailQ, t);
            }

            // hi = the top 26 bits of z, so that hi * hi is exact
            int e = Math.ILogB(z) + 1;
            double top = Math.ScaleB(Math.Floor(Math.ScaleB(z, 26 - e)), e - 26);
            X87 hi = X87.Of(top), lo = x - hi, sq = x * x, errSqr = ((hi * hi - sq) + X87.Of(2) * hi * lo) + lo * lo;
            (X87 expSq, int scaleSq) = X87.Exp(X87.Of(0) - sq);
            (X87 expErr, int scaleErr) = X87.Exp(X87.Of(0) - errSqr);
            result *= expSq * expErr / x;
            return new X87(Math.ScaleB(result.Hi, scaleSq + scaleErr), Math.ScaleB(result.Lo, scaleSq + scaleErr));
        }

        private static Dd Ln(int n)
        {
            double y = Math.Log(n);
            (Dd e, int k) = ExpParts(Dd.Of(y));
            Dd exp = new(Math.ScaleB(e.Hi, k), Math.ScaleB(e.Lo, k));
            return Dd.Of(y) + (Dd.Of(n) - exp) / exp; // one Newton step
        }

        private const int ZetaTerms = 16;
        private static readonly Dd[] Logs = Enumerable.Range(1, ZetaTerms).Select(Ln).ToArray();

        // B_2j / (2j)!, j = 1..12
        private static readonly Dd[] BernoulliOverFactorial = BuildBernoulli();

        private static Dd[] BuildBernoulli()
        {
            (double Num, double Den)[] b =
            {
                (1, 6), (-1, 30), (1, 42), (-1, 30), (5, 66), (-691, 2730), (7, 6), (-3617, 510), (43867, 798), (-174611, 330),
                (854513, 138), (-236364091, 2730),
            };
            var result = new Dd[b.Length];
            Dd fact = Dd.Of(1);
            for (int j = 1; j <= b.Length; j++)
            {
                fact *= Dd.Of((2 * j - 1) * (2 * j));
                result[j - 1] = Dd.Of(b[j - 1].Num) / Dd.Of(b[j - 1].Den) / fact;
            }

            return result;
        }

        private static Dd PowMinus(int n, double s)
        {
            (Dd e, int k) = ExpParts(-(Logs[n - 1] * Dd.Of(s)));
            return new Dd(Math.ScaleB(e.Hi, k), Math.ScaleB(e.Lo, k));
        }

        /// <summary><c>boost::math::zeta(double)</c> for <c>s &gt; 1</c>.</summary>
        public static double Zeta(double s)
        {
            if (s > 56) return 1;
            // integer arguments take closed forms and tables, whose values are the correctly rounded ones
            if (s == Math.Floor(s)) return ZetaExact(s);
            X87 x = X87.Of(s), sc = X87.Of(1) - x, one = X87.Of(1), minusSc = X87.Of(0) - sc, result;
            if (s <= 2)
                return (X87.Polynomial(ZetaTo2P, minusSc) / X87.Polynomial(ZetaTo2Q, minusSc) + one / minusSc).ToDouble();
            if (s <= 4)
            {
                X87 t = x - X87.Of(2);
                result = X87.Polynomial(ZetaTo4P, t) / X87.Polynomial(ZetaTo4Q, t);
                return (result + (X87.Of(0.6986598968505859375) + one / minusSc)).ToDouble();
            }

            if (s <= 7)
            {
                X87 t = x - X87.Of(4);
                result = X87.Polynomial(ZetaTo7P, t) / X87.Polynomial(ZetaTo7Q, t);
            }
            else if (s < 15)
            {
                X87 t = x - X87.Of(7);
                result = X87.Polynomial(ZetaTo15P, t) / X87.Polynomial(ZetaTo15Q, t);
            }
            else if (s < 36)
            {
                X87 t = x - X87.Of(15);
                result = X87.Polynomial(ZetaTo36P, t) / X87.Polynomial(ZetaTo36Q, t);
            }
            else
            {
                (Dd power, int k) = ExpParts(-(Ln2 * Dd.Of(s)));
                X87 term = X87.Round(power);
                return (one + new X87(Math.ScaleB(term.Hi, k), Math.ScaleB(term.Lo, k))).ToDouble();
            }

            (X87 exp, int scale) = X87.Exp(result);
            return (one + new X87(Math.ScaleB(exp.Hi, scale), Math.ScaleB(exp.Lo, scale))).ToDouble();
        }

        // Riemann zeta by Euler-Maclaurin in double-double, rounded once
        private static double ZetaExact(double s)
        {
            Dd sum = Dd.Of(0);
            for (int n = 1; n < ZetaTerms; n++) sum += PowMinus(n, s);
            Dd nPow = PowMinus(ZetaTerms, s), sd = Dd.Of(s), size = Dd.Of(ZetaTerms);
            sum += nPow * size / (sd - Dd.Of(1)) + nPow * Dd.Of(0.5);
            Dd rising = sd, power = nPow / size;
            for (int j = 1; j <= BernoulliOverFactorial.Length; j++)
            {
                if (j > 1) rising *= (sd + Dd.Of(2 * j - 3)) * (sd + Dd.Of(2 * j - 2));
                sum += BernoulliOverFactorial[j - 1] * rising * power;
                power /= size * size;
            }

            return sum.Hi + sum.Lo;
        }

        /// <summary><c>boost::math::pdf(skew_normal(location, scale, shape), x)</c>, factor by factor in Boost's order.</summary>
        public static double SkewNormalPdf(double x, double location, double scale, double shape)
        {
            double t = (x - location) / scale;
            if (double.IsInfinity(t)) return 0;
            double exponent = t;
            exponent *= -exponent;
            exponent /= 2;
            double density = Math.Exp(exponent) / Math.Sqrt(2 * Math.PI);
            if (density == 0) return 0;
            double cumulative = Erfc(-(shape * t / Math.Sqrt(2))) / 2;
            return density * cumulative * 2 / scale;
        }

        // tools/review/oracles/B10/spades_r30a_gen_boost_tables.py over the Boost headers
        private static readonly X87 ErfTiny = new(0.0033791670955125737, 1.5670109524204556e-19);

        private static readonly X87[] ErfSmallP =
        {
            new(0.08343058921465318, -2.710505431213761e-19), new(-0.3381651344593609, -1.8512752095189988e-17), new(-0.050999073514677744, 5.183841637196318e-19),
            new(-0.007727583458021333, 3.2356658585114273e-19), new(-0.0003227801209646057, -5.293955920339377e-21),
        };
        private static readonly X87[] ErfSmallQ =
        {
            new(1.0, 0), new(0.455004033050794, 1.4474099002681484e-17), new(0.08752226001422525, 4.47911022508074e-18),
            new(0.008585719250744061, 8.597384414631148e-19), new(0.000370900071787748, -1.6861249606280916e-20),
        };
        private static readonly X87[] ErfMidP =
        {
            new(-0.09809059221628125, 6.932117640329194e-18), new(0.17811466584112035, -4.241940999849536e-18), new(0.19100369579677542, 9.459663954936026e-18),
            new(0.08889003689678844, 5.8817967857338616e-18), new(0.01950490012512188, -9.656175598699024e-20), new(0.0018042453829701423, -1.514071393217062e-20),
        };
        private static readonly X87[] ErfMidQ =
        {
            new(1.0, 0), new(1.8475907098300222, 1.8648277366750676e-17), new(1.4262800484551132, -2.2768245622195593e-18),
            new(0.5780528048899024, -2.710505431213761e-19), new(0.12385097467900864, -1.212951180468158e-18), new(0.011338523357700142, -6.318865786517081e-19),
            new(3.3751147248309467e-06, 9.926167350636332e-23),
        };
        private static readonly X87[] ErfUpperP =
        {
            new(-0.024350047620769845, 7.860465750519907e-19), new(0.03865403750357072, -1.8736368793265124e-18), new(0.04394818964209516, 2.5817564232311074e-18),
            new(0.017567943631180208, 1.3772755722354924e-18), new(0.0032396240629084215, -1.6771252355635147e-19), new(0.00023583911559688073, -1.3181950241645049e-20),
        };
        private static readonly X87[] ErfUpperQ =
        {
            new(1.0, 0), new(1.5399149494855244, 4.0440741033709315e-17), new(0.9824037091579202, 4.4289658746032856e-17),
            new(0.3257329247824444, 2.667137344314341e-17), new(0.05639218374204782, -1.4907779871675686e-18), new(0.004103697239789046, -3.993760346304026e-19),
        };
        private static readonly X87[] ErfFarP =
        {
            new(0.0029527671653097167, -4.870439446712227e-20), new(0.013738442589635533, 8.978549240895584e-20), new(0.008408076155555853, 4.70950318673391e-19),
            new(0.0021282562091461863, 1.996880173152013e-19), new(0.00025026996154479465, -1.717888696150128e-20), new(1.1321240664884757e-05, -5.459392042849983e-22),
        };
        private static readonly X87[] ErfFarQ =
        {
            new(1.0, 0), new(1.0421781416693843, -9.085614205428527e-17), new(0.4425976594815631, 2.76742604526925e-17),
            new(0.09584927263010615, -4.716279450311944e-18), new(0.010598290648487654, -8.46185914307046e-19), new(0.00047941126952171447, 2.310811759228138e-20),
        };
        private static readonly X87[] ErfTailP =
        {
            new(0.006280571706269649, -1.6559494118821572e-19), new(0.01753898340524933, -7.826584432629735e-19), new(-0.21265225287280423, 1.1763593571467723e-17),
            new(-0.68771768115365, 2.0599841277224584e-17), new(-2.5518551727311523, -1.448494102440634e-16), new(-3.2272945176414374, 1.9168694409543718e-16),
            new(-2.817540111451338, 2.1467203015212988e-16),
        };
        private static readonly X87[] ErfTailQ =
        {
            new(1.0, 0), new(2.792577509805753, 1.1058862159352145e-17), new(11.056723792780016, 4.423544863740858e-16),
            new(15.930646027911795, -8.170547571850761e-16), new(22.93673765228806, -1.330532906074211e-15), new(13.506417019180288, 5.507747036226363e-16),
            new(5.484091822386417, 4.0158848468863084e-16),
        };
        private static readonly X87[] ZetaTo2P =
        {
            new(0.5772156649015329, -5.041540102057596e-18), new(0.24321064694010716, 2.7511630126819675e-18), new(0.04173646739882165, 1.1248597539537109e-18),
            new(0.003902520870728433, -8.237395412048071e-20), new(0.0002496063671518772, -1.2017279939170386e-20), new(1.101084409767329e-05, -4.673570460924606e-22),
        };
        private static readonly X87[] ZetaTo2Q =
        {
            new(1.0, 0), new(0.29520127712663174, 1.6940658945086007e-17), new(0.043460910607305496, -1.2536087619363645e-19),
            new(0.004349305820858264, -3.578714202149419e-19), new(0.0002557842261404885, -8.285041015331125e-21), new(1.0991819782396113e-05, -6.774609216809297e-22),
        };
        private static readonly X87[] ZetaTo4P =
        {
            new(-0.053725830002359504, 6.098637220230962e-19), new(0.04451634732923656, -2.1345230270808369e-19), new(0.012867767353451996, -2.532628512290358e-19),
            new(0.0009754177045739176, -3.552244422547722e-20), new(7.698751015736541e-05, -9.330597309598152e-22), new(3.280325100003831e-06, -2.957170689877074e-23),
        };
        private static readonly X87[] ZetaTo4Q =
        {
            new(1.0, 0), new(0.3338319455303405, 1.6805133673525319e-18), new(0.048779843129140764, -1.7211709488207383e-18),
            new(0.0047903970857355845, 4.188577924172515e-19), new(0.00027077670395633634, 2.1969917069408415e-20), new(1.0695186753205734e-05, -2.324377521274008e-22),
            new(2.3627662397497864e-08, 1.6478988765704848e-25),
        };
        private static readonly X87[] ZetaTo7P =
        {
            new(-2.497101906022594, -2.47198095326695e-17), new(-2.600133018094757, 1.7824283715661693e-16), new(-0.9392604353771099, -3.5778671692021646e-17),
            new(-0.13844861799574154, 9.879792296774159e-18), new(-0.007017212405498024, 3.7354152973914645e-19), new(-2.2925731059489392e-05, -1.4723814903443893e-21),
        };
        private static readonly X87[] ZetaTo7Q =
        {
            new(1.0, 0), new(0.7060390259377451, -1.2414114874959026e-17), new(0.15739599649558628, -1.3118846287074604e-17),
            new(0.010611795097684508, 1.3467823861343375e-19), new(-3.6910273311764616e-05, -3.196225886904899e-21), new(4.9340956392759e-06, 4.214485220957676e-22),
            new(-2.3405548702528722e-07, 5.997059441009451e-24), new(7.188337293654598e-09, -2.2093154055981745e-25), new(-1.1292001134749475e-10, 3.862262991962074e-27),
        };
        private static readonly X87[] ZetaTo15P =
        {
            new(-4.785580284951356, 4.0766001685454967e-17), new(-1.8919736488197254, 4.2717565595928875e-17), new(-0.21140713487441282, -3.618524750670371e-18),
            new(-0.0001892047582600767, 6.220398206398768e-22), new(0.0011514092388917874, 5.3151317440207346e-20), new(6.399492042131645e-05, 4.367513634279986e-21),
            new(1.393489324453249e-06, -3.7223127564886245e-23),
        };
        private static readonly X87[] ZetaTo15Q =
        {
            new(1.0, 0), new(0.24434533737818856, -1.802486111757151e-18), new(0.008733707544922887, -6.691560283308973e-20),
            new(-0.0011759276533443448, 6.088049308390284e-20), new(-7.437436828999331e-05, -4.771177773205864e-21), new(-2.1750464515767985e-06, 1.7577588016751838e-23),
            new(4.710012640030765e-09, -1.8013796542902849e-25), new(-8.333784406253855e-11, 1.274799222837155e-27), new(6.998415452048457e-13, -2.5983106065717076e-29),
        };
        private static readonly X87[] ZetaTo36P =
        {
            new(-10.39489505733089, 5.707240235963695e-16), new(-2.858272196711067, -5.702903427273753e-17), new(-0.34772826653924577, -2.0030635136669694e-17),
            new(-0.025115606465534634, -3.7608262858090935e-19), new(-0.001194591734169687, 4.881027358552906e-20), new(-3.825293235079675e-05, -8.602678370551488e-23),
            new(-7.855236337967234e-07, -3.603405543434127e-23), new(-8.214657090954655e-09, 9.693522803355793e-27),
        };
        private static readonly X87[] ZetaTo36Q =
        {
            new(1.0, 0), new(0.2081963335726719, -2.371692252312041e-18), new(0.019568765731720502, 1.3332298589782687e-18),
            new(0.0011107963810248593, -6.363335016247931e-20), new(4.0850774626603926e-05, -7.444625512977249e-22), new(9.555611230656935e-07, 3.1743056006722437e-23),
            new(1.185071534740229e-08, 3.513902016216475e-25), new(2.226094836273526e-15, -1.4059288594026822e-32),
        };
    }
}
