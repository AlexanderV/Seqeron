namespace Seqeron.Genomics.Oncology;

/// <summary>
/// ν-support-vector regression with a linear kernel, solved exactly as <b>LIBSVM</b> (Chang &amp; Lin, 2011) solves it —
/// the engine behind R <c>e1071::svm(type = "nu-regression", kernel = "linear", scale = FALSE)</c>, which is what the
/// CIBERSORT script calls (Newman et al., 2015).
/// <para>
/// This is a port of LIBSVM's <c>solve_nu_svr</c>, the 2ℓ-variable dual of <c>SVR_Q</c>, and the SMO-type decomposition
/// method <c>Solver</c> / <c>Solver_NU</c>: the working-set selection of Fan, Chen &amp; Lin (2005) "Working set
/// selection using second order information for training SVM" (J Mach Learn Res 6:1889-1918) restricted to pairs of the same
/// sign class (Chen, Lin &amp; Schölkopf 2005, "A tutorial on ν-support vector machines", Appl Stoch Models Bus Ind 21:111-136),
/// shrinking, gradient reconstruction and the stopping rule <c>max(Gmaxp+Gmaxp2, Gmaxn+Gmaxn2) &lt; eps</c> (eps = 0.001,
/// the e1071 default <c>tolerance</c>). The kernel rows are held in single precision (<c>Qfloat</c>) as in LIBSVM, so
/// the iterates — and with them the solution, which is only defined up to the stopping tolerance — are those of LIBSVM.
/// </para>
/// <para>
/// The dual solved (ν-SVR, Schölkopf et al. 2000; LIBSVM <c>svm.cpp</c>): minimise ½(α−α*)ᵀK(α−α*) + yᵀ(α*−α)
/// subject to eᵀ(α−α*) = 0, eᵀ(α+α*) = C·ν·ℓ, 0 ≤ α, α* ≤ C. The returned coefficients are α − α*.
/// </para>
/// <para>
/// Source: LIBSVM <c>svm.cpp</c> (https://github.com/cjlin1/libsvm, 3-clause BSD licence — see LIBSVM_NOTICE.txt);
/// the same solver code is bundled in R e1071 1.7-x. Copyright (c) 2000-2023 Chih-Chung Chang and Chih-Jen Lin.
/// </para>
/// </summary>
internal static class LibSvmNuSvr
{
    /// <summary>LIBSVM's <c>TAU</c>: replaces a non-positive curvature.</summary>
    private const double Tau = 1e-12;

    /// <summary>e1071 / LIBSVM default stopping tolerance (<c>tolerance = 0.001</c>, <c>-e</c>).</summary>
    internal const double DefaultTolerance = 1e-3;

    /// <summary>Solution of one ν-SVR fit.</summary>
    /// <param name="Coefficients">α − α* per training row (R <c>model$coefs</c>, zero for non-support vectors).</param>
    /// <param name="Rho">The bias (LIBSVM <c>rho</c>; the decision function is Σ coefs·K(x_i, x) − rho).</param>
    /// <param name="Iterations">Number of SMO iterations.</param>
    internal readonly record struct Solution(double[] Coefficients, double Rho, int Iterations);

    /// <summary>
    /// Fits the linear-kernel ν-SVR of <paramref name="y"/> on the rows of <paramref name="x"/>.
    /// </summary>
    /// <param name="x">Training matrix, ℓ rows (samples) × p columns (features).</param>
    /// <param name="y">Targets, length ℓ.</param>
    /// <param name="nu">ν ∈ (0, 1].</param>
    /// <param name="cost">C &gt; 0 (R <c>cost</c>, default 1).</param>
    /// <param name="tolerance">Stopping tolerance (R <c>tolerance</c>, default 0.001).</param>
    /// <param name="shrinking">LIBSVM shrinking heuristic (R <c>shrinking</c>, default TRUE).</param>
    /// <param name="cacheBytes">Kernel-row cache budget; affects speed only, never the result.</param>
    internal static Solution Fit(
        double[,] x, double[] y, double nu, double cost = 1.0, double tolerance = DefaultTolerance,
        bool shrinking = true, long cacheBytes = 100L << 20)
    {
        ArgumentNullException.ThrowIfNull(x);
        ArgumentNullException.ThrowIfNull(y);
        int l = x.GetLength(0);
        int p = x.GetLength(1);
        if (y.Length != l)
            throw new ArgumentException("y must have one entry per row of x.", nameof(y));
        if (!(nu > 0.0 && nu <= 1.0))
            throw new ArgumentOutOfRangeException(nameof(nu), nu, "ν must lie in (0, 1] (LIBSVM: 'nu <= 0 or nu > 1').");
        if (!(cost > 0.0))
            throw new ArgumentOutOfRangeException(nameof(cost), cost, "C must be positive.");
        if (!(tolerance > 0.0))
            throw new ArgumentOutOfRangeException(nameof(tolerance), tolerance, "The tolerance must be positive.");
        if (l == 0)
            return new Solution(Array.Empty<double>(), 0.0, 0);

        double[][] rows = new double[l][];
        for (int i = 0; i < l; i++)
        {
            var r = new double[p];
            for (int c = 0; c < p; c++)
                r[c] = x[i, c];
            rows[i] = r;
        }

        // solve_nu_svr: initial alpha, linear term and sign class of the 2l variables.
        var alpha2 = new double[2 * l];
        var linearTerm = new double[2 * l];
        var sign = new sbyte[2 * l];
        double sum = cost * nu * l / 2;
        for (int i = 0; i < l; i++)
        {
            alpha2[i] = alpha2[i + l] = Math.Min(sum, cost);
            sum -= alpha2[i];

            linearTerm[i] = -y[i];
            sign[i] = 1;

            linearTerm[i + l] = y[i];
            sign[i + l] = -1;
        }

        var q = new SvrQ(rows, cacheBytes);
        var solver = new SolverNu(2 * l, q, linearTerm, sign, alpha2, cost, cost, tolerance, shrinking);
        solver.Solve();

        var coef = new double[l];
        for (int i = 0; i < l; i++)
            coef[i] = solver.AlphaOriginalOrder[i] - solver.AlphaOriginalOrder[i + l];
        return new Solution(coef, solver.Rho, solver.Iterations);
    }

    /// <summary>
    /// LIBSVM's <c>SVR_Q</c>: the 2ℓ × 2ℓ matrix [[K, −K], [−K, K]] served row by row from the ℓ × ℓ linear-kernel matrix.
    /// Kernel values are rounded to single precision (<c>Qfloat</c>) exactly as LIBSVM's cache does; the diagonal
    /// <c>QD</c> stays in double.
    /// </summary>
    private sealed class SvrQ
    {
        private readonly double[][] _x;
        private readonly int _l;
        private readonly sbyte[] _sign;
        private readonly int[] _index;
        private readonly float[][] _buffer = new float[2][];
        private int _nextBuffer;

        // LRU cache of kernel rows keyed by the *real* sample index (a pure function of the data: it affects speed only).
        private readonly Dictionary<int, LinkedListNode<(int Real, float[] Row)>> _rows = new();
        private readonly LinkedList<(int Real, float[] Row)> _lru = new();
        private readonly int _maxRows;

        public double[] QD { get; }

        public SvrQ(double[][] x, long cacheBytes)
        {
            _x = x;
            _l = x.Length;
            _sign = new sbyte[2 * _l];
            _index = new int[2 * _l];
            QD = new double[2 * _l];
            for (int k = 0; k < _l; k++)
            {
                _sign[k] = 1;
                _sign[k + _l] = -1;
                _index[k] = k;
                _index[k + _l] = k;
                QD[k] = Dot(k, k);
                QD[k + _l] = QD[k];
            }

            _buffer[0] = new float[2 * _l];
            _buffer[1] = new float[2 * _l];
            _maxRows = (int)Math.Clamp(cacheBytes / (4L * _l), 2L, _l);
        }

        /// <summary>LIBSVM <c>SVR_Q::swap_index</c> (the kernel rows keep their real index).</summary>
        public void SwapIndex(int i, int j)
        {
            (_sign[i], _sign[j]) = (_sign[j], _sign[i]);
            (_index[i], _index[j]) = (_index[j], _index[i]);
            (QD[i], QD[j]) = (QD[j], QD[i]);
        }

        /// <summary>LIBSVM <c>SVR_Q::get_Q</c>: the first <paramref name="len"/> entries of row <paramref name="i"/>.</summary>
        public float[] GetQ(int i, int len)
        {
            int realI = _index[i];
            float[] data = GetKernelRow(realI);
            float[] buf = _buffer[_nextBuffer];
            _nextBuffer = 1 - _nextBuffer;
            sbyte si = _sign[i];
            for (int j = 0; j < len; j++)
                buf[j] = (float)si * (float)_sign[j] * data[_index[j]];
            return buf;
        }

        private float[] GetKernelRow(int realI)
        {
            if (_rows.TryGetValue(realI, out var node))
            {
                _lru.Remove(node);
                _lru.AddLast(node);
                return node.Value.Row;
            }

            if (_rows.Count >= _maxRows)
            {
                var oldest = _lru.First!;
                _lru.RemoveFirst();
                _rows.Remove(oldest.Value.Real);
            }

            var row = new float[_l];
            for (int j = 0; j < _l; j++)
                row[j] = (float)Dot(realI, j);
            _rows[realI] = _lru.AddLast((realI, row));
            return row;
        }

        // Kernel::dot over the features in ascending index order (zero features contribute exactly zero).
        private double Dot(int i, int j)
        {
            double[] a = _x[i], b = _x[j];
            double s = 0;
            for (int c = 0; c < a.Length; c++)
                s += a[c] * b[c];
            return s;
        }
    }

    /// <summary>LIBSVM <c>Solver</c> + <c>Solver_NU</c> (one class: the base-class hooks are the ν versions).</summary>
    private sealed class SolverNu
    {
        private const byte LowerBound = 0, UpperBound = 1, Free = 2;

        private readonly int _l;
        private readonly SvrQ _q;
        private readonly double[] _qd;
        private readonly double[] _p;
        private readonly sbyte[] _y;
        private readonly double[] _alpha;
        private readonly double[] _alphaOut;
        private readonly double _cp, _cn, _eps;
        private readonly bool _shrinking;

        private readonly byte[] _alphaStatus;
        private readonly int[] _activeSet;
        private readonly double[] _g;
        private readonly double[] _gBar;
        private int _activeSize;
        private bool _unshrink;

        public double Rho { get; private set; }
        public int Iterations { get; private set; }

        /// <summary>α in the original (un-shrunk) variable order, valid after <see cref="Solve"/>.</summary>
        public double[] AlphaOriginalOrder => _alphaOut;

        public SolverNu(int l, SvrQ q, double[] p, sbyte[] y, double[] alpha, double cp, double cn, double eps, bool shrinking)
        {
            _l = l;
            _q = q;
            _qd = q.QD;
            _p = (double[])p.Clone();
            _y = (sbyte[])y.Clone();
            _alpha = (double[])alpha.Clone();
            _alphaOut = new double[l];
            _cp = cp;
            _cn = cn;
            _eps = eps;
            _shrinking = shrinking;
            _alphaStatus = new byte[l];
            _activeSet = new int[l];
            _g = new double[l];
            _gBar = new double[l];
        }

        private double GetC(int i) => _y[i] > 0 ? _cp : _cn;

        private void UpdateAlphaStatus(int i)
        {
            if (_alpha[i] >= GetC(i))
                _alphaStatus[i] = UpperBound;
            else if (_alpha[i] <= 0)
                _alphaStatus[i] = LowerBound;
            else
                _alphaStatus[i] = Free;
        }

        private bool IsUpperBound(int i) => _alphaStatus[i] == UpperBound;

        private bool IsLowerBound(int i) => _alphaStatus[i] == LowerBound;

        private bool IsFree(int i) => _alphaStatus[i] == Free;

        private void SwapIndex(int i, int j)
        {
            _q.SwapIndex(i, j);
            (_y[i], _y[j]) = (_y[j], _y[i]);
            (_g[i], _g[j]) = (_g[j], _g[i]);
            (_alphaStatus[i], _alphaStatus[j]) = (_alphaStatus[j], _alphaStatus[i]);
            (_alpha[i], _alpha[j]) = (_alpha[j], _alpha[i]);
            (_p[i], _p[j]) = (_p[j], _p[i]);
            (_activeSet[i], _activeSet[j]) = (_activeSet[j], _activeSet[i]);
            (_gBar[i], _gBar[j]) = (_gBar[j], _gBar[i]);
        }

        private void ReconstructGradient()
        {
            // reconstruct inactive elements of G from G_bar and free variables
            if (_activeSize == _l)
                return;

            int nrFree = 0;
            for (int j = _activeSize; j < _l; j++)
                _g[j] = _gBar[j] + _p[j];

            for (int j = 0; j < _activeSize; j++)
                if (IsFree(j))
                    nrFree++;

            if ((long)nrFree * _l > 2L * _activeSize * (_l - _activeSize))
            {
                for (int i = _activeSize; i < _l; i++)
                {
                    float[] qi = _q.GetQ(i, _activeSize);
                    for (int j = 0; j < _activeSize; j++)
                        if (IsFree(j))
                            _g[i] += _alpha[j] * qi[j];
                }
            }
            else
            {
                for (int i = 0; i < _activeSize; i++)
                {
                    if (!IsFree(i))
                        continue;
                    float[] qi = _q.GetQ(i, _l);
                    double alphaI = _alpha[i];
                    for (int j = _activeSize; j < _l; j++)
                        _g[j] += alphaI * qi[j];
                }
            }
        }

        public void Solve()
        {
            // initialize alpha_status
            for (int i = 0; i < _l; i++)
                UpdateAlphaStatus(i);

            // initialize active set (for shrinking)
            for (int i = 0; i < _l; i++)
                _activeSet[i] = i;
            _activeSize = _l;

            // initialize gradient
            for (int i = 0; i < _l; i++)
            {
                _g[i] = _p[i];
                _gBar[i] = 0;
            }

            for (int i = 0; i < _l; i++)
            {
                if (IsLowerBound(i))
                    continue;
                float[] qi = _q.GetQ(i, _l);
                double alphaI = _alpha[i];
                for (int j = 0; j < _l; j++)
                    _g[j] += alphaI * qi[j];
                if (IsUpperBound(i))
                    for (int j = 0; j < _l; j++)
                        _gBar[j] += GetC(i) * qi[j];
            }

            // optimization step
            int iter = 0;
            long maxIter = Math.Max(10000000L, _l > int.MaxValue / 100 ? int.MaxValue : 100L * _l);
            int counter = Math.Min(_l, 1000) + 1;

            while (iter < maxIter)
            {
                // do shrinking
                if (--counter == 0)
                {
                    counter = Math.Min(_l, 1000);
                    if (_shrinking)
                        DoShrinking();
                }

                if (SelectWorkingSet(out int i, out int j) != 0)
                {
                    // reconstruct the whole gradient
                    ReconstructGradient();
                    // reset active set size and check
                    _activeSize = _l;
                    if (SelectWorkingSet(out i, out j) != 0)
                        break;
                    counter = 1; // do shrinking next iteration
                }

                ++iter;

                // update alpha[i] and alpha[j], handle bounds carefully
                float[] qi = _q.GetQ(i, _activeSize);
                float[] qj = _q.GetQ(j, _activeSize);

                double ci = GetC(i);
                double cj = GetC(j);

                double oldAlphaI = _alpha[i];
                double oldAlphaJ = _alpha[j];

                if (_y[i] != _y[j])
                {
                    double quadCoef = _qd[i] + _qd[j] + 2 * qi[j];
                    if (quadCoef <= 0)
                        quadCoef = Tau;
                    double delta = (-_g[i] - _g[j]) / quadCoef;
                    double diff = _alpha[i] - _alpha[j];
                    _alpha[i] += delta;
                    _alpha[j] += delta;

                    if (diff > 0)
                    {
                        if (_alpha[j] < 0)
                        {
                            _alpha[j] = 0;
                            _alpha[i] = diff;
                        }
                    }
                    else
                    {
                        if (_alpha[i] < 0)
                        {
                            _alpha[i] = 0;
                            _alpha[j] = -diff;
                        }
                    }

                    if (diff > ci - cj)
                    {
                        if (_alpha[i] > ci)
                        {
                            _alpha[i] = ci;
                            _alpha[j] = ci - diff;
                        }
                    }
                    else
                    {
                        if (_alpha[j] > cj)
                        {
                            _alpha[j] = cj;
                            _alpha[i] = cj + diff;
                        }
                    }
                }
                else
                {
                    double quadCoef = _qd[i] + _qd[j] - 2 * qi[j];
                    if (quadCoef <= 0)
                        quadCoef = Tau;
                    double delta = (_g[i] - _g[j]) / quadCoef;
                    double sum = _alpha[i] + _alpha[j];
                    _alpha[i] -= delta;
                    _alpha[j] += delta;

                    if (sum > ci)
                    {
                        if (_alpha[i] > ci)
                        {
                            _alpha[i] = ci;
                            _alpha[j] = sum - ci;
                        }
                    }
                    else
                    {
                        if (_alpha[j] < 0)
                        {
                            _alpha[j] = 0;
                            _alpha[i] = sum;
                        }
                    }

                    if (sum > cj)
                    {
                        if (_alpha[j] > cj)
                        {
                            _alpha[j] = cj;
                            _alpha[i] = sum - cj;
                        }
                    }
                    else
                    {
                        if (_alpha[i] < 0)
                        {
                            _alpha[i] = 0;
                            _alpha[j] = sum;
                        }
                    }
                }

                // update G
                double deltaAlphaI = _alpha[i] - oldAlphaI;
                double deltaAlphaJ = _alpha[j] - oldAlphaJ;

                for (int k = 0; k < _activeSize; k++)
                    _g[k] += qi[k] * deltaAlphaI + qj[k] * deltaAlphaJ;

                // update alpha_status and G_bar
                {
                    bool ui = IsUpperBound(i);
                    bool uj = IsUpperBound(j);
                    UpdateAlphaStatus(i);
                    UpdateAlphaStatus(j);
                    if (ui != IsUpperBound(i))
                    {
                        qi = _q.GetQ(i, _l);
                        if (ui)
                            for (int k = 0; k < _l; k++)
                                _gBar[k] -= ci * qi[k];
                        else
                            for (int k = 0; k < _l; k++)
                                _gBar[k] += ci * qi[k];
                    }

                    if (uj != IsUpperBound(j))
                    {
                        qj = _q.GetQ(j, _l);
                        if (uj)
                            for (int k = 0; k < _l; k++)
                                _gBar[k] -= cj * qj[k];
                        else
                            for (int k = 0; k < _l; k++)
                                _gBar[k] += cj * qj[k];
                    }
                }
            }

            if (iter >= maxIter && _activeSize < _l)
            {
                // reconstruct the whole gradient to calculate the objective value
                ReconstructGradient();
                _activeSize = _l;
            }

            // calculate rho
            Rho = CalculateRho();

            // put back the solution
            for (int i = 0; i < _l; i++)
                _alphaOut[_activeSet[i]] = _alpha[i];

            Iterations = iter;
        }

        // return 1 if already optimal, return 0 otherwise  (Solver_NU::select_working_set)
        private int SelectWorkingSet(out int outI, out int outJ)
        {
            outI = -1;
            outJ = -1;
            // return i,j such that y_i = y_j and
            // i: maximizes -y_i * grad(f)_i, i in I_up(alpha)
            // j: minimizes the decrease of obj value (if quadratic coefficient <= 0, replace it with tau)
            double gmaxp = double.NegativeInfinity;
            double gmaxp2 = double.NegativeInfinity;
            int gmaxpIdx = -1;

            double gmaxn = double.NegativeInfinity;
            double gmaxn2 = double.NegativeInfinity;
            int gmaxnIdx = -1;

            int gminIdx = -1;
            double objDiffMin = double.PositiveInfinity;

            for (int t = 0; t < _activeSize; t++)
            {
                if (_y[t] == +1)
                {
                    if (!IsUpperBound(t) && -_g[t] >= gmaxp)
                    {
                        gmaxp = -_g[t];
                        gmaxpIdx = t;
                    }
                }
                else
                {
                    if (!IsLowerBound(t) && _g[t] >= gmaxn)
                    {
                        gmaxn = _g[t];
                        gmaxnIdx = t;
                    }
                }
            }

            int ip = gmaxpIdx;
            int inn = gmaxnIdx;
            float[]? qip = null;
            float[]? qin = null;
            if (ip != -1)
                qip = _q.GetQ(ip, _activeSize);
            if (inn != -1)
                qin = _q.GetQ(inn, _activeSize);

            for (int j = 0; j < _activeSize; j++)
            {
                if (_y[j] == +1)
                {
                    if (!IsLowerBound(j))
                    {
                        double gradDiff = gmaxp + _g[j];
                        if (_g[j] >= gmaxp2)
                            gmaxp2 = _g[j];
                        if (gradDiff > 0)
                        {
                            double objDiff;
                            double quadCoef = _qd[ip] + _qd[j] - 2 * qip![j];
                            if (quadCoef > 0)
                                objDiff = -(gradDiff * gradDiff) / quadCoef;
                            else
                                objDiff = -(gradDiff * gradDiff) / Tau;

                            if (objDiff <= objDiffMin)
                            {
                                gminIdx = j;
                                objDiffMin = objDiff;
                            }
                        }
                    }
                }
                else
                {
                    if (!IsUpperBound(j))
                    {
                        double gradDiff = gmaxn - _g[j];
                        if (-_g[j] >= gmaxn2)
                            gmaxn2 = -_g[j];
                        if (gradDiff > 0)
                        {
                            double objDiff;
                            double quadCoef = _qd[inn] + _qd[j] - 2 * qin![j];
                            if (quadCoef > 0)
                                objDiff = -(gradDiff * gradDiff) / quadCoef;
                            else
                                objDiff = -(gradDiff * gradDiff) / Tau;

                            if (objDiff <= objDiffMin)
                            {
                                gminIdx = j;
                                objDiffMin = objDiff;
                            }
                        }
                    }
                }
            }

            if (Math.Max(gmaxp + gmaxp2, gmaxn + gmaxn2) < _eps || gminIdx == -1)
                return 1;

            outI = _y[gminIdx] == +1 ? gmaxpIdx : gmaxnIdx;
            outJ = gminIdx;
            return 0;
        }

        private bool BeShrunk(int i, double gmax1, double gmax2, double gmax3, double gmax4)
        {
            if (IsUpperBound(i))
                return _y[i] == +1 ? -_g[i] > gmax1 : -_g[i] > gmax4;
            if (IsLowerBound(i))
                return _y[i] == +1 ? _g[i] > gmax2 : _g[i] > gmax3;
            return false;
        }

        private void DoShrinking()
        {
            double gmax1 = double.NegativeInfinity; // max { -y_i * grad(f)_i | y_i = +1, i in I_up(alpha) }
            double gmax2 = double.NegativeInfinity; // max {  y_i * grad(f)_i | y_i = +1, i in I_low(alpha) }
            double gmax3 = double.NegativeInfinity; // max { -y_i * grad(f)_i | y_i = -1, i in I_up(alpha) }
            double gmax4 = double.NegativeInfinity; // max {  y_i * grad(f)_i | y_i = -1, i in I_low(alpha) }

            // find maximal violating pair first
            for (int i = 0; i < _activeSize; i++)
            {
                if (!IsUpperBound(i))
                {
                    if (_y[i] == +1)
                    {
                        if (-_g[i] > gmax1)
                            gmax1 = -_g[i];
                    }
                    else if (-_g[i] > gmax4)
                        gmax4 = -_g[i];
                }

                if (!IsLowerBound(i))
                {
                    if (_y[i] == +1)
                    {
                        if (_g[i] > gmax2)
                            gmax2 = _g[i];
                    }
                    else if (_g[i] > gmax3)
                        gmax3 = _g[i];
                }
            }

            if (!_unshrink && Math.Max(gmax1 + gmax2, gmax3 + gmax4) <= _eps * 10)
            {
                _unshrink = true;
                ReconstructGradient();
                _activeSize = _l;
            }

            for (int i = 0; i < _activeSize; i++)
            {
                if (!BeShrunk(i, gmax1, gmax2, gmax3, gmax4))
                    continue;
                _activeSize--;
                while (_activeSize > i)
                {
                    if (!BeShrunk(_activeSize, gmax1, gmax2, gmax3, gmax4))
                    {
                        SwapIndex(i, _activeSize);
                        break;
                    }

                    _activeSize--;
                }
            }
        }

        private double CalculateRho()
        {
            int nrFree1 = 0, nrFree2 = 0;
            double ub1 = double.PositiveInfinity, ub2 = double.PositiveInfinity;
            double lb1 = double.NegativeInfinity, lb2 = double.NegativeInfinity;
            double sumFree1 = 0, sumFree2 = 0;

            for (int i = 0; i < _activeSize; i++)
            {
                if (_y[i] == +1)
                {
                    if (IsUpperBound(i))
                        lb1 = Math.Max(lb1, _g[i]);
                    else if (IsLowerBound(i))
                        ub1 = Math.Min(ub1, _g[i]);
                    else
                    {
                        ++nrFree1;
                        sumFree1 += _g[i];
                    }
                }
                else
                {
                    if (IsUpperBound(i))
                        lb2 = Math.Max(lb2, _g[i]);
                    else if (IsLowerBound(i))
                        ub2 = Math.Min(ub2, _g[i]);
                    else
                    {
                        ++nrFree2;
                        sumFree2 += _g[i];
                    }
                }
            }

            double r1 = nrFree1 > 0 ? sumFree1 / nrFree1 : (ub1 + lb1) / 2;
            double r2 = nrFree2 > 0 ? sumFree2 / nrFree2 : (ub2 + lb2) / 2;
            return (r1 - r2) / 2;
        }
    }
}
