namespace Seqeron.Genomics.Chromosome;

// ─────────────────────────────────────────────────────────────────────────────────────────────
// ASSEMBLY-GENOMESCOPE R2-WP8 (A19-19 remainder): MINPACK Levenberg–Marquardt as used by R's minpack.lm::nlsLM.
// Sources (cran/minpack.lm master, src/): lmdif.f, lmder.f, fdjac2.f, lmpar.f, qrfac.f, qrsolv.f, enorm.f, dpmpar.f and the R-side
// driver nls_lm.c + fcn_lmdif.c / fcn_lmder.c (bounds are applied by CLAMPING the trial point inside the callback, in place; the
// iteration counter of the callback with iflag = 0 stops the fit with info = −1 when it reaches maxiter) and R/nls.lm.R (control
// defaults ftol = ptol = √ε, gtol = 0, epsfcn = 0, factor = 100, maxfev = 100·(n+1), maxiter = 50, nprint = 0).
// Transcribed (0-based, column-major semantics kept) from the authors' Fortran/C; nlsLM calls lmdif (finite-difference Jacobian,
// fdjac2) because its `jac` argument defaults to NULL; lmder (analytic Jacobian) is the same routine with the Jacobian supplied.
// ─────────────────────────────────────────────────────────────────────────────────────────────
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>Optimiser used by <see cref="FitGenomeScopeModel"/> for the nonlinear least-squares fits.</summary>
    public enum GenomeScopeOptimizer
    {
        /// <summary>Deterministic bounded Levenberg–Marquardt of this library (active-set bounds, central differences): the historical default up to R10-WP2, kept as an explicit option (agrees with the scipy bounded-least-squares oracle to the optimiser tolerance).</summary>
        BoundedLevenbergMarquardt,

        /// <summary>Port of MINPACK <c>lmdif</c> with the clamped-bounds driver of <c>minpack.lm::nlsLM</c> (what GenomeScope 2.0 runs; the default of <see cref="FitGenomeScopeModel"/> since R10-WP2): <see cref="MinpackLeastSquares"/>.</summary>
        Minpack,
    }

    /// <summary>Control parameters of <see cref="MinpackLeastSquares"/> (defaults = <c>nls.lm.control()</c> of minpack.lm).</summary>
    /// <param name="Ftol">Relative reduction tolerance (default √ε = 1.4901161193847656e-8).</param>
    /// <param name="Ptol">Relative step tolerance <c>xtol</c> of MINPACK (default √ε).</param>
    /// <param name="Gtol">Orthogonality tolerance (default 0).</param>
    /// <param name="Epsfcn">Relative error of the function, sets the finite-difference step √max(epsfcn, ε) (default 0 → √ε).</param>
    /// <param name="Factor">Initial trust-region bound factor (default 100).</param>
    /// <param name="MaxFev">Maximum number of function calls; 0 = 100·(n+1) as <c>nls.lm</c>.</param>
    /// <param name="MaxIter">Stop (info −1) when the iteration counter of the callback reaches this value (minpack.lm: 50, capped to 1024).</param>
    /// <param name="Diag">Optional positive variable scales (MINPACK mode 2); null = internal scaling (mode 1).</param>
    public sealed record MinpackControl(
        double Ftol = 1.4901161193847656e-8, double Ptol = 1.4901161193847656e-8, double Gtol = 0, double Epsfcn = 0,
        double Factor = 100, int MaxFev = 0, int MaxIter = 50, double[]? Diag = null);

    /// <summary>Result of <see cref="MinpackLeastSquares"/>.</summary>
    /// <param name="X">Parameters at the last accepted iterate (clamped to the bounds, as <c>nlsLM</c> returns them).</param>
    /// <param name="Fvec">Residual vector at <paramref name="X"/> (as of the last accepted step).</param>
    /// <param name="Info">MINPACK termination code (1–4 converged, 5 maxfev, 6–8 tolerances too small, 0 improper input, −1 maxiter/callback stop).</param>
    /// <param name="Nfev">Function evaluations (finite-difference columns included for lmdif).</param>
    /// <param name="Njev">Jacobian evaluations (analytic variant only).</param>
    /// <param name="Niter">Value of the iteration counter of the nls_lm driver at the end (minus the final call).</param>
    public sealed record MinpackFit(double[] X, double[] Fvec, int Info, int Nfev, int Njev, int Niter);

    private const double MinpackEpsmch = 2.22044604926e-16;   // dpmpar(1) of minpack.lm (a truncated decimal, not DBL_EPSILON)
    private const double MinpackDwarf = 2.22507385852e-308;   // dpmpar(2)

    /// <summary>
    /// Nonlinear least squares with MINPACK's Levenberg–Marquardt exactly as called by <c>minpack.lm::nlsLM</c> / <c>nls.lm</c>:
    /// <c>lmdif</c> (forward-difference Jacobian by <c>fdjac2</c>) when <paramref name="jacobian"/> is null, <c>lmder</c> otherwise.
    /// Every trial point is clamped to [<paramref name="lower"/>, <paramref name="upper"/>] before the residuals are evaluated
    /// (in place, so the clamped point is the one the optimiser then continues from) — nlsLM's bounds are not an active-set method.
    /// </summary>
    /// <param name="residual">r(x): the m residuals (nlsLM: observed − predicted); must return a vector of constant length m ≥ n.</param>
    /// <param name="start">Start parameters (finite).</param>
    /// <param name="lower">Lower bounds (−∞ allowed); null = none.</param>
    /// <param name="upper">Upper bounds (+∞ allowed); null = none.</param>
    /// <param name="control">Control parameters; null = <c>nls.lm.control()</c>.</param>
    /// <param name="jacobian">Optional analytic Jacobian J[i, j] = ∂r<sub>i</sub>/∂x<sub>j</sub> (m × n) evaluated at the clamped point.</param>
    /// <exception cref="ArgumentNullException"><paramref name="residual"/> or <paramref name="start"/> is null.</exception>
    /// <exception cref="ArgumentException">Non-finite start, length mismatch of the bounds, or residual vector of invalid length.</exception>
    public static MinpackFit MinpackLeastSquares(
        Func<double[], double[]> residual, double[] start, double[]? lower = null, double[]? upper = null,
        MinpackControl? control = null, Func<double[], double[,]>? jacobian = null)
    {
        ArgumentNullException.ThrowIfNull(residual);
        ArgumentNullException.ThrowIfNull(start);
        control ??= new MinpackControl();
        int n = start.Length;
        if (n == 0) throw new ArgumentException("At least one parameter is required.", nameof(start));
        if (start.Any(v => !double.IsFinite(v)))
            throw new ArgumentException("Non-finite (or null) value for a parameter specified!", nameof(start));
        if (lower is not null && lower.Length != n) throw new ArgumentException("length(lower) must be equal to length(par)", nameof(lower));
        if (upper is not null && upper.Length != n) throw new ArgumentException("length(upper) must be equal to length(par)", nameof(upper));

        var x = (double[])start.Clone();
        int niter = 0;
        int maxiter = Math.Min(control.MaxIter, 1024);
        int m = -1;

        // fcn_lmdif.c / fcn_lmder.c: clamp the argument in place, count iterations at iflag = 0, evaluate at iflag = 1 (2 for fdjac2), stop at maxiter.
        void Fcn(double[] par, double[] fvec, double[,]? fjac, ref int iflag)
        {
            for (int i = 0; i < n; i++)
            {
                if (lower is not null && par[i] < lower[i]) par[i] = lower[i];
                if (upper is not null && par[i] > upper[i]) par[i] = upper[i];
            }

            if (iflag == 0)
                niter++;
            else if (jacobian is null ? iflag is 1 or 2 : iflag == 1)
            {
                var f = residual((double[])par.Clone());
                if (f is null || (m >= 0 && f.Length != m) || f.Length < n)
                    throw new ArgumentException("The residual function must return a vector of constant length m >= n.");
                Array.Copy(f, fvec, f.Length);
            }
            else if (iflag == 2)
            {
                var jm = jacobian!((double[])par.Clone());
                for (int j = 0; j < n; j++)
                    for (int i = 0; i < jm.GetLength(0); i++)
                        fjac![i, j] = jm[i, j];
            }

            if (niter == maxiter)
                iflag = -1;
        }

        var probe = residual((double[])x.Clone());
        if (probe is null || probe.Length == 0)
            throw new ArgumentException("evaluation of fn function returns non-sensible value!", nameof(residual));
        m = probe.Length;
        if (m < n) throw new ArgumentException("The number of residuals must be at least the number of parameters.", nameof(residual));

        int maxfev = control.MaxFev > 0 ? control.MaxFev : 100 * (n + 1);
        var fvecOut = new double[m];
        var diag = new double[n];
        int mode = 1;
        if (control.Diag is { Length: > 0 } dg)
        {
            if (dg.Length != n) throw new ArgumentException("diag must have one entry per parameter.", nameof(control));
            Array.Copy(dg, diag, n);
            mode = 2;
        }

        var (info, nfev, njev) = Lm(Fcn, m, n, x, fvecOut, jacobian is not null, control.Ftol, control.Ptol, control.Gtol, maxfev,
            control.Epsfcn, diag, mode, control.Factor);
        return new MinpackFit(x, fvecOut, info, nfev, njev, Math.Max(0, niter - 1));
    }

    private delegate void MinpackCallback(double[] par, double[] fvec, double[,]? fjac, ref int iflag);

    /// <summary>lmdif / lmder (minpack.lm src/lmdif.f, lmder.f); nprint = 1 as in nls_lm.c.</summary>
    private static (int Info, int Nfev, int Njev) Lm(
        MinpackCallback fcn, int m, int n, double[] x, double[] fvec, bool analytic,
        double ftol, double xtol, double gtol, int maxfev, double epsfcn, double[] diag, int mode, double factor)
    {
        const double p1 = 0.1, p5 = 0.5, p25 = 0.25, p75 = 0.75, p0001 = 1.0e-4;
        const int nprint = 1;
        var fjac = new double[m, n];
        var ipvt = new int[n];
        var qtf = new double[n];
        var wa1 = new double[n];
        var wa2 = new double[n];
        var wa3 = new double[n];
        var wa4 = new double[m];
        int info = 0, iflag = 0, nfev = 0, njev = 0;

        void Finish(ref int infoRef, ref int iflagRef)
        {
            if (iflagRef < 0) infoRef = iflagRef;
            iflagRef = 0;
            if (nprint > 0) fcn(x, fvec, fjac, ref iflagRef);
        }

        if (n <= 0 || m < n || ftol < 0 || xtol < 0 || gtol < 0 || maxfev <= 0 || factor <= 0)
        {
            Finish(ref info, ref iflag);
            return (info, nfev, njev);
        }

        if (mode == 2)
            for (int j = 0; j < n; j++)
                if (diag[j] <= 0)
                {
                    Finish(ref info, ref iflag);
                    return (info, nfev, njev);
                }

        iflag = 1;
        fcn(x, fvec, fjac, ref iflag);
        nfev = 1;
        if (iflag < 0) { Finish(ref info, ref iflag); return (info, nfev, njev); }

        double fnorm = Enorm(fvec, m);
        double par = 0, delta = 0, xnorm = 0, gnorm;
        int iter = 1;
        while (true) // label 30
        {
            iflag = 2;
            if (analytic)
            {
                fcn(x, fvec, fjac, ref iflag);
                njev++;
            }
            else
            {
                Fdjac2(fcn, m, n, x, fvec, fjac, ref iflag, epsfcn, wa4);
                nfev += n;
            }

            if (iflag < 0) break;
            iflag = 0;
            if ((iter - 1) % nprint == 0) fcn(x, fvec, fjac, ref iflag);
            if (iflag < 0) break;

            Qrfac(m, n, fjac, true, ipvt, wa1, wa2, wa3);
            if (iter == 1)
            {
                if (mode != 2)
                    for (int j = 0; j < n; j++)
                    {
                        diag[j] = wa2[j];
                        if (wa2[j] == 0) diag[j] = 1;
                    }

                for (int j = 0; j < n; j++) wa3[j] = diag[j] * x[j];
                xnorm = Enorm(wa3, n);
                delta = factor * xnorm;
                if (delta == 0) delta = factor;
            }

            for (int i = 0; i < m; i++) wa4[i] = fvec[i];
            for (int j = 0; j < n; j++)
            {
                if (fjac[j, j] != 0)
                {
                    double sum = 0;
                    for (int i = j; i < m; i++) sum += fjac[i, j] * wa4[i];
                    double temp = -sum / fjac[j, j];
                    for (int i = j; i < m; i++) wa4[i] += fjac[i, j] * temp;
                }

                fjac[j, j] = wa1[j];
                qtf[j] = wa4[j];
            }

            gnorm = 0;
            if (fnorm != 0)
                for (int j = 0; j < n; j++)
                {
                    int l = ipvt[j];
                    if (wa2[l] != 0)
                    {
                        double sum = 0;
                        for (int i = 0; i <= j; i++) sum += fjac[i, j] * (qtf[i] / fnorm);
                        gnorm = Math.Max(gnorm, Math.Abs(sum / wa2[l]));
                    }
                }

            if (gnorm <= gtol) info = 4;
            if (info != 0) break;
            if (mode != 2)
                for (int j = 0; j < n; j++) diag[j] = Math.Max(diag[j], wa2[j]);

            bool stop = false;
            while (true) // label 200
            {
                Lmpar(n, fjac, ipvt, diag, qtf, delta, ref par, wa1, wa2, wa3, wa4);
                for (int j = 0; j < n; j++)
                {
                    wa1[j] = -wa1[j];
                    wa2[j] = x[j] + wa1[j];
                    wa3[j] = diag[j] * wa1[j];
                }

                double pnorm = Enorm(wa3, n);
                if (iter == 1) delta = Math.Min(delta, pnorm);
                iflag = 1;
                fcn(wa2, wa4, fjac, ref iflag);
                nfev++;
                if (iflag < 0) { stop = true; break; }
                double fnorm1 = Enorm(wa4, m);
                double actred = -1;
                if (p1 * fnorm1 < fnorm) actred = 1 - (fnorm1 / fnorm) * (fnorm1 / fnorm);
                for (int j = 0; j < n; j++)
                {
                    wa3[j] = 0;
                    int l = ipvt[j];
                    double temp = wa1[l];
                    for (int i = 0; i <= j; i++) wa3[i] += fjac[i, j] * temp;
                }

                double temp1 = Enorm(wa3, n) / fnorm;
                double temp2 = Math.Sqrt(par) * pnorm / fnorm;
                double prered = temp1 * temp1 + temp2 * temp2 / p5;
                double dirder = -(temp1 * temp1 + temp2 * temp2);
                double ratio = 0;
                if (prered != 0) ratio = actred / prered;
                if (ratio <= p25)
                {
                    double temp;
                    temp = actred >= 0 ? p5 : p5 * dirder / (dirder + p5 * actred);
                    if (p1 * fnorm1 >= fnorm || temp < p1) temp = p1;
                    delta = temp * Math.Min(delta, pnorm / p1);
                    par /= temp;
                }
                else if (!(par != 0 && ratio < p75))
                {
                    delta = pnorm / p5;
                    par = p5 * par;
                }

                if (ratio >= p0001)
                {
                    for (int j = 0; j < n; j++)
                    {
                        x[j] = wa2[j];
                        wa2[j] = diag[j] * x[j];
                    }

                    for (int i = 0; i < m; i++) fvec[i] = wa4[i];
                    xnorm = Enorm(wa2, n);
                    fnorm = fnorm1;
                    iter++;
                }

                if (Math.Abs(actred) <= ftol && prered <= ftol && p5 * ratio <= 1) info = 1;
                if (delta <= xtol * xnorm) info = 2;
                if (Math.Abs(actred) <= ftol && prered <= ftol && p5 * ratio <= 1 && info == 2) info = 3;
                if (info != 0) { stop = true; break; }
                if (nfev >= maxfev) info = 5;
                if (Math.Abs(actred) <= MinpackEpsmch && prered <= MinpackEpsmch && p5 * ratio <= 1) info = 6;
                if (delta <= MinpackEpsmch * xnorm) info = 7;
                if (gnorm <= MinpackEpsmch) info = 8;
                if (info != 0) { stop = true; break; }
                if (ratio >= p0001) break; // go to 30
            }

            if (stop) break;
        }

        Finish(ref info, ref iflag);
        return (info, nfev, njev);
    }

    /// <summary>fdjac2.f: forward-difference Jacobian, h = √max(epsfcn, ε)·|x<sub>j</sub>| (√max(epsfcn, ε) when x<sub>j</sub> = 0); the callback clamps the perturbed point.</summary>
    private static void Fdjac2(MinpackCallback fcn, int m, int n, double[] x, double[] fvec, double[,] fjac, ref int iflag, double epsfcn, double[] wa)
    {
        double eps = Math.Sqrt(Math.Max(epsfcn, MinpackEpsmch));
        for (int j = 0; j < n; j++)
        {
            double temp = x[j];
            double h = eps * Math.Abs(temp);
            if (h == 0) h = eps;
            x[j] = temp + h;
            fcn(x, wa, fjac, ref iflag);
            if (iflag < 0) return;
            x[j] = temp;
            for (int i = 0; i < m; i++) fjac[i, j] = (wa[i] - fvec[i]) / h;
        }
    }

    /// <summary>enorm.f: Euclidean norm with the three-accumulator scaling of MINPACK (constants of the original).</summary>
    private static double Enorm(double[] x, int n)
    {
        const double rdwarf = 3.834e-20, rgiant = 1.304e19;
        double s1 = 0, s2 = 0, s3 = 0, x1max = 0, x3max = 0;
        double agiant = rgiant / n;
        for (int i = 0; i < n; i++)
        {
            double xabs = Math.Abs(x[i]);
            if (xabs > rdwarf && xabs < agiant)
                s2 += xabs * xabs;
            else if (xabs > rdwarf)
            {
                if (xabs > x1max)
                {
                    s1 = 1 + s1 * (x1max / xabs) * (x1max / xabs);
                    x1max = xabs;
                }
                else
                    s1 += (xabs / x1max) * (xabs / x1max);
            }
            else if (xabs > x3max)
            {
                s3 = 1 + s3 * (x3max / xabs) * (x3max / xabs);
                x3max = xabs;
            }
            else if (xabs != 0)
                s3 += (xabs / x3max) * (xabs / x3max);
        }

        if (s1 != 0) return x1max * Math.Sqrt(s1 + (s2 / x1max) / x1max);
        if (s2 != 0)
        {
            if (s2 >= x3max) return Math.Sqrt(s2 * (1 + (x3max / s2) * (x3max * s3)));
            return Math.Sqrt(x3max * ((s2 / x3max) + (x3max * s3)));
        }

        return x3max * Math.Sqrt(s3);
    }

    private static double ColumnNorm(double[,] a, int row0, int col, int count)
    {
        var tmp = new double[Math.Max(count, 0)];
        for (int i = 0; i < count; i++) tmp[i] = a[row0 + i, col];
        return Enorm(tmp, count);
    }

    /// <summary>qrfac.f with column pivoting (pivot = true) or without.</summary>
    private static void Qrfac(int m, int n, double[,] a, bool pivot, int[] ipvt, double[] rdiag, double[] acnorm, double[] wa)
    {
        for (int j = 0; j < n; j++)
        {
            acnorm[j] = ColumnNorm(a, 0, j, m);
            rdiag[j] = acnorm[j];
            wa[j] = rdiag[j];
            if (pivot) ipvt[j] = j;
        }

        int minmn = Math.Min(m, n);
        for (int j = 0; j < minmn; j++)
        {
            if (pivot)
            {
                int kmax = j;
                for (int k = j; k < n; k++)
                    if (rdiag[k] > rdiag[kmax]) kmax = k;
                if (kmax != j)
                {
                    for (int i = 0; i < m; i++)
                        (a[i, j], a[i, kmax]) = (a[i, kmax], a[i, j]);
                    rdiag[kmax] = rdiag[j];
                    wa[kmax] = wa[j];
                    (ipvt[j], ipvt[kmax]) = (ipvt[kmax], ipvt[j]);
                }
            }

            double ajnorm = ColumnNorm(a, j, j, m - j);
            if (ajnorm != 0)
            {
                if (a[j, j] < 0) ajnorm = -ajnorm;
                for (int i = j; i < m; i++) a[i, j] /= ajnorm;
                a[j, j] += 1;
                for (int k = j + 1; k < n; k++)
                {
                    double sum = 0;
                    for (int i = j; i < m; i++) sum += a[i, j] * a[i, k];
                    double temp = sum / a[j, j];
                    for (int i = j; i < m; i++) a[i, k] -= temp * a[i, j];
                    if (!pivot || rdiag[k] == 0) continue;
                    temp = a[j, k] / rdiag[k];
                    rdiag[k] *= Math.Sqrt(Math.Max(0, 1 - temp * temp));
                    double ratio = rdiag[k] / wa[k];
                    if (0.05 * ratio * ratio > MinpackEpsmch) continue;
                    rdiag[k] = ColumnNorm(a, j + 1, k, m - j - 1);
                    wa[k] = rdiag[k];
                }
            }

            rdiag[j] = -ajnorm;
        }
    }

    /// <summary>qrsolv.f: solves the damped system (R, D) x = (Q<sup>T</sup>b, 0) for the diagonal D; overwrites the lower triangle of r.</summary>
    private static void Qrsolv(int n, double[,] r, int[] ipvt, double[] diag, double[] qtb, double[] x, double[] sdiag, double[] wa)
    {
        for (int j = 0; j < n; j++)
        {
            for (int i = j; i < n; i++) r[i, j] = r[j, i];
            x[j] = r[j, j];
            wa[j] = qtb[j];
        }

        for (int j = 0; j < n; j++)
        {
            int l = ipvt[j];
            if (diag[l] != 0)
            {
                for (int k = j; k < n; k++) sdiag[k] = 0;
                sdiag[j] = diag[l];
                double qtbpj = 0;
                for (int k = j; k < n; k++)
                {
                    if (sdiag[k] == 0) continue;
                    double cos, sin;
                    if (Math.Abs(r[k, k]) < Math.Abs(sdiag[k]))
                    {
                        double cotan = r[k, k] / sdiag[k];
                        sin = 0.5 / Math.Sqrt(0.25 + 0.25 * cotan * cotan);
                        cos = sin * cotan;
                    }
                    else
                    {
                        double tan = sdiag[k] / r[k, k];
                        cos = 0.5 / Math.Sqrt(0.25 + 0.25 * tan * tan);
                        sin = cos * tan;
                    }

                    r[k, k] = cos * r[k, k] + sin * sdiag[k];
                    double temp = cos * wa[k] + sin * qtbpj;
                    qtbpj = -sin * wa[k] + cos * qtbpj;
                    wa[k] = temp;
                    for (int i = k + 1; i < n; i++)
                    {
                        temp = cos * r[i, k] + sin * sdiag[i];
                        sdiag[i] = -sin * r[i, k] + cos * sdiag[i];
                        r[i, k] = temp;
                    }
                }
            }

            sdiag[j] = r[j, j];
            r[j, j] = x[j];
        }

        int nsing = n;
        for (int j = 0; j < n; j++)
        {
            if (sdiag[j] == 0 && nsing == n) nsing = j;
            if (nsing < n) wa[j] = 0;
        }

        for (int j = nsing - 1; j >= 0; j--)
        {
            double sum = 0;
            for (int i = j + 1; i < nsing; i++) sum += r[i, j] * wa[i];
            wa[j] = (wa[j] - sum) / sdiag[j];
        }

        for (int j = 0; j < n; j++) x[ipvt[j]] = wa[j];
    }

    /// <summary>lmpar.f: Levenberg–Marquardt parameter for the trust-region step (at most 10 inner iterations).</summary>
    private static void Lmpar(int n, double[,] r, int[] ipvt, double[] diag, double[] qtb, double delta, ref double par,
        double[] x, double[] sdiag, double[] wa1, double[] wa2)
    {
        const double p1 = 0.1, p001 = 0.001;
        int nsing = n;
        for (int j = 0; j < n; j++)
        {
            wa1[j] = qtb[j];
            if (r[j, j] == 0 && nsing == n) nsing = j;
            if (nsing < n) wa1[j] = 0;
        }

        for (int j = nsing - 1; j >= 0; j--)
        {
            wa1[j] /= r[j, j];
            double temp = wa1[j];
            for (int i = 0; i < j; i++) wa1[i] -= r[i, j] * temp;
        }

        for (int j = 0; j < n; j++) x[ipvt[j]] = wa1[j];
        int iter = 0;
        for (int j = 0; j < n; j++) wa2[j] = diag[j] * x[j];
        double dxnorm = Enorm(wa2, n);
        double fp = dxnorm - delta;
        if (fp <= p1 * delta)
        {
            par = 0; // iter == 0
            return;
        }

        double parl = 0;
        if (nsing >= n)
        {
            for (int j = 0; j < n; j++)
            {
                int l = ipvt[j];
                wa1[j] = diag[l] * (wa2[l] / dxnorm);
            }

            for (int j = 0; j < n; j++)
            {
                double sum = 0;
                for (int i = 0; i < j; i++) sum += r[i, j] * wa1[i];
                wa1[j] = (wa1[j] - sum) / r[j, j];
            }

            double temp = Enorm(wa1, n);
            parl = fp / delta / temp / temp;
        }

        for (int j = 0; j < n; j++)
        {
            double sum = 0;
            for (int i = 0; i <= j; i++) sum += r[i, j] * qtb[i];
            int l = ipvt[j];
            wa1[j] = sum / diag[l];
        }

        double gnorm = Enorm(wa1, n);
        double paru = gnorm / delta;
        if (paru == 0) paru = MinpackDwarf / Math.Min(delta, p1);
        par = Math.Max(par, parl);
        par = Math.Min(par, paru);
        if (par == 0) par = gnorm / dxnorm;

        while (true)
        {
            iter++;
            if (par == 0) par = Math.Max(MinpackDwarf, p001 * paru);
            double temp = Math.Sqrt(par);
            for (int j = 0; j < n; j++) wa1[j] = temp * diag[j];
            Qrsolv(n, r, ipvt, wa1, qtb, x, sdiag, wa2);
            for (int j = 0; j < n; j++) wa2[j] = diag[j] * x[j];
            dxnorm = Enorm(wa2, n);
            temp = fp;
            fp = dxnorm - delta;
            if (Math.Abs(fp) <= p1 * delta || (parl == 0 && fp <= temp && temp < 0) || iter == 10)
                break;
            for (int j = 0; j < n; j++)
            {
                int l = ipvt[j];
                wa1[j] = diag[l] * (wa2[l] / dxnorm);
            }

            for (int j = 0; j < n; j++)
            {
                wa1[j] /= sdiag[j];
                temp = wa1[j];
                for (int i = j + 1; i < n; i++) wa1[i] -= r[i, j] * temp;
            }

            temp = Enorm(wa1, n);
            double parc = fp / delta / temp / temp;
            if (fp > 0) parl = Math.Max(parl, par);
            if (fp < 0) paru = Math.Min(paru, par);
            par = Math.Max(parl, par + parc);
        }

        if (iter == 0) par = 0;
    }
}
