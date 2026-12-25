namespace Seqeron.Genomics.Infrastructure;

public static partial class StatisticsHelper
{
    /// <summary>Settings of <see cref="MinimizeLbfgsb"/>; the defaults are those of R <c>optim(method = "L-BFGS-B")</c>.</summary>
    /// <param name="Corrections">Number of stored steps (R <c>lmm</c>).</param>
    /// <param name="RelativeReduction">
    /// Stop when an iteration lowers the objective by at most this much times machine epsilon times max(|f|, 1) (R <c>factr</c>).
    /// </param>
    /// <param name="GradientTolerance">Stop when no component of the projected gradient is larger (R <c>pgtol</c>).</param>
    /// <param name="MaximumIterations">Iterations after which the search ends (R <c>maxit</c>).</param>
    public sealed record LbfgsbOptions(
        int Corrections = 5, double RelativeReduction = 1e7, double GradientTolerance = 0.0, int MaximumIterations = 100);

    /// <summary>
    /// Limited-memory BFGS minimisation with bounds, L-BFGS-B (Byrd, Lu, Nocedal, Zhu 1995, SIAM J Sci Comput 16:1190): the
    /// quadratic model is minimised first along the projected gradient (generalised Cauchy point), then over the variables that
    /// are not at a bound; the step length comes from the line search of Moré and Thuente (1994). Follows version 2.3 of the
    /// original program, which R <c>optim(method = "L-BFGS-B")</c> uses, so that a search that ends before the minimum ends
    /// at the same point up to rounding.
    /// </summary>
    /// <remarks>
    /// One difference: after an iteration that put every variable at a bound, the original program continues with an outdated
    /// matrix for the free variables, and usually discards the stored steps. Here the matrix is always computed from them.
    /// </remarks>
    /// <param name="objective">Value and gradient at a point; the array must not be kept or changed.</param>
    /// <param name="start">Initial parameters (not modified); values outside the bounds are moved to them.</param>
    /// <param name="lower">Lower bound of every parameter.</param>
    /// <param name="upper">Upper bound of every parameter.</param>
    /// <param name="options">Settings; null = defaults.</param>
    /// <exception cref="ArgumentNullException"><paramref name="objective"/> or <paramref name="start"/> is null.</exception>
    /// <exception cref="ArgumentException">A start value is not finite.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Bounds are not finite and ordered, or an option is out of range.</exception>
    /// <exception cref="InvalidOperationException">The objective returned a value that is not finite.</exception>
    public static OptimResult MinimizeLbfgsb(
        Func<double[], (double Value, double[] Gradient)> objective, IReadOnlyList<double> start, double lower, double upper,
        LbfgsbOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(objective);
        double[] x = CopyFiniteStart(start);
        var lowers = new double[x.Length];
        var uppers = new double[x.Length];
        Array.Fill(lowers, lower);
        Array.Fill(uppers, upper);
        return MinimizeLbfgsb(objective, x, lowers, uppers, options);
    }

    /// <summary>
    /// <see cref="MinimizeLbfgsb(Func{double[], ValueTuple{double, double[]}}, IReadOnlyList{double}, double, double, LbfgsbOptions?)"/>
    /// with a lower and an upper bound for every parameter (R <c>optim</c> with vector <c>lower</c> / <c>upper</c>).
    /// </summary>
    /// <param name="objective">Value and gradient at a point; the array must not be kept or changed.</param>
    /// <param name="start">Initial parameters (not modified); values outside the bounds are moved to them.</param>
    /// <param name="lower">Lower bounds, one per parameter.</param>
    /// <param name="upper">Upper bounds, one per parameter.</param>
    /// <param name="options">Settings; null = defaults.</param>
    /// <exception cref="ArgumentException">A start value is not finite, or the bounds are not one per parameter.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Bounds are not finite and ordered, or an option is out of range.</exception>
    /// <exception cref="InvalidOperationException">The objective returned a value that is not finite.</exception>
    public static OptimResult MinimizeLbfgsb(
        Func<double[], (double Value, double[] Gradient)> objective, IReadOnlyList<double> start,
        IReadOnlyList<double> lower, IReadOnlyList<double> upper, LbfgsbOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(objective);
        ArgumentNullException.ThrowIfNull(lower);
        ArgumentNullException.ThrowIfNull(upper);
        options ??= new LbfgsbOptions();
        double[] x = CopyFiniteStart(start);
        double[] lowers = [.. lower], uppers = [.. upper];
        if (lowers.Length != x.Length || uppers.Length != x.Length)
            throw new ArgumentException("There must be one lower and one upper bound per parameter.");
        for (int i = 0; i < x.Length; i++)
        {
            if (!(double.IsFinite(lowers[i]) && double.IsFinite(uppers[i]) && lowers[i] < uppers[i]))
                throw new ArgumentOutOfRangeException(nameof(upper), uppers[i], "The bounds must be finite and ordered.");
            x[i] = Math.Clamp(x[i], lowers[i], uppers[i]);
        }

        if (options.Corrections < 1 || !(options.RelativeReduction >= 0.0) || !(options.GradientTolerance >= 0.0) || options.MaximumIterations < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options, "An option is out of range.");
        return new LbfgsbSearch(objective, lowers, uppers, options).Run(x);
    }

    /// <summary>
    /// R <c>optim(par, fn, method = "L-BFGS-B", lower, upper)</c> without a gradient function: the search of
    /// <see cref="MinimizeLbfgsb(Func{double[], ValueTuple{double, double[]}}, IReadOnlyList{double}, IReadOnlyList{double}, IReadOnlyList{double}, LbfgsbOptions?)"/>
    /// with the finite-difference gradient of <c>optim</c> (<c>fmingr</c>): central differences with step
    /// <c>ndeps</c>, each probe cut off at its bound (one-sided there). The evaluations reported are those of the
    /// search, without the difference probes, as in R's <c>counts</c>.
    /// </summary>
    /// <param name="objective">Function to minimise; the array must not be kept or changed.</param>
    /// <param name="start">Initial parameters (not modified); values outside the bounds are moved to them.</param>
    /// <param name="lower">Lower bounds, one per parameter.</param>
    /// <param name="upper">Upper bounds, one per parameter.</param>
    /// <param name="options">Settings; null = defaults.</param>
    /// <param name="gradientStep">R <c>ndeps</c> (default 1e−3).</param>
    /// <exception cref="ArgumentException">A start value is not finite, or the bounds are not one per parameter.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Bounds, an option or the step are out of range.</exception>
    /// <exception cref="InvalidOperationException">The objective or a finite difference is not finite.</exception>
    public static OptimResult MinimizeLbfgsb(
        Func<double[], double> objective, IReadOnlyList<double> start,
        IReadOnlyList<double> lower, IReadOnlyList<double> upper, LbfgsbOptions? options = null, double gradientStep = 1e-3)
    {
        ArgumentNullException.ThrowIfNull(objective);
        ArgumentNullException.ThrowIfNull(lower);
        ArgumentNullException.ThrowIfNull(upper);
        if (!(gradientStep > 0.0 && double.IsFinite(gradientStep)))
            throw new ArgumentOutOfRangeException(nameof(gradientStep), gradientStep, "The step must be positive.");

        (double, double[]) ValueAndGradient(double[] x)
        {
            double value = objective(x);
            var gradient = new double[x.Length];
            if (!double.IsFinite(value))
                return (value, gradient); // reported by the search
            for (int i = 0; i < x.Length; i++)
            {
                double above = x[i] + gradientStep, stepAbove = gradientStep;
                if (above > upper[i])
                    (above, stepAbove) = (upper[i], upper[i] - x[i]);
                double below = x[i] - gradientStep, stepBelow = gradientStep;
                if (below < lower[i])
                    (below, stepBelow) = (lower[i], x[i] - lower[i]);
                gradient[i] = (ValueAt(x, i, above) - ValueAt(x, i, below)) / (stepAbove + stepBelow);
                if (!double.IsFinite(gradient[i]))
                    throw new InvalidOperationException("A finite difference of the objective is not finite.");
            }

            return (value, gradient);
        }

        double ValueAt(double[] x, int index, double coordinate)
        {
            var probe = (double[])x.Clone();
            probe[index] = coordinate;
            return objective(probe);
        }

        return MinimizeLbfgsb(ValueAndGradient, start, lower, upper, options);
    }

    private static double InnerProduct(double[] a, double[] b)
    {
        int width = System.Numerics.Vector<double>.Count, i = 0;
        var sums = System.Numerics.Vector<double>.Zero;
        for (; i <= a.Length - width; i += width)
            sums += new System.Numerics.Vector<double>(a, i) * new System.Numerics.Vector<double>(b, i);
        double sum = System.Numerics.Vector.Sum(sums);
        for (; i < a.Length; i++)
            sum += a[i] * b[i];
        return sum;
    }

    private sealed class LbfgsbSearch(
        Func<double[], (double Value, double[] Gradient)> objective, double[] lower, double[] upper, LbfgsbOptions options)
    {
        private const int MaximumLineEvaluations = 20;

        // The model B = scale·I − W·M·Wᵀ with W = [Y, scale·S] (Byrd et al. 1995, Eq. 3.2-3.4).
        private readonly List<double[]> _steps = [];           // S
        private readonly List<double[]> _gradientChanges = []; // Y
        private double _scale = 1.0;
        private double[,] _diagonal = new double[0, 0];        // D: sᵢ·yᵢ
        private double[,] _below = new double[0, 0];           // L: sᵢ·yⱼ for i > j
        private double[,] _stepProducts = new double[0, 0];    // scale·SᵀS
        private int _evaluations;

        public OptimResult Run(double[] x)
        {
            (double f, double[] g) = Evaluate(x);
            for (int iteration = 0; options.MaximumIterations > 0 && ProjectedGradientNorm(x, g) > options.GradientTolerance;)
            {
                double[]? target = TryMinimizeModel(x, g);
                if (target is null || !TryLineSearch(x, f, g, target, iteration == 0, out LinePoint next))
                {
                    if (_steps.Count == 0)
                        break;
                    Forget();
                    continue;
                }

                double reduction = f - next.Value, magnitude = Math.Max(Math.Max(Math.Abs(f), Math.Abs(next.Value)), 1.0);
                double[] step = Array.ConvertAll(next.Direction, d => d * next.Step);
                double[] change = Subtract(next.Gradient, g);
                double curvature = (next.Slope - next.InitialSlope) * next.Step;
                bool isInformative = curvature > DblEpsilon * -next.InitialSlope * next.Step;
                (x, f, g) = (next.X, next.Value, next.Gradient);
                if (++iteration > options.MaximumIterations || reduction <= options.RelativeReduction * DblEpsilon * magnitude)
                    break;
                if (isInformative)
                    Remember(step, change, curvature);
            }

            return new OptimResult(x, f, _evaluations);
        }

        private (double Value, double[] Gradient) Evaluate(double[] x)
        {
            _evaluations++;
            (double value, double[] gradient) = objective(x);
            return double.IsFinite(value)
                ? (value, gradient)
                : throw new InvalidOperationException("The objective is not finite.");
        }

        private double ProjectedGradientNorm(double[] x, double[] g)
        {
            double norm = 0.0;
            for (int i = 0; i < x.Length; i++)
                norm = Math.Max(norm, Math.Abs(g[i] < 0.0 ? Math.Max(g[i], x[i] - upper[i]) : Math.Min(g[i], x[i] - lower[i])));
            return norm;
        }

        private void Forget()
        {
            _steps.Clear();
            _gradientChanges.Clear();
            _scale = 1.0;
            (_diagonal, _below, _stepProducts) = (new double[0, 0], new double[0, 0], new double[0, 0]);
        }

        private void Remember(double[] step, double[] change, double curvature)
        {
            if (_steps.Count == options.Corrections)
            {
                _steps.RemoveAt(0);
                _gradientChanges.RemoveAt(0);
            }

            _steps.Add(step);
            _gradientChanges.Add(change);
            _scale = InnerProduct(change, change) / curvature;
            int c = _steps.Count;
            (_diagonal, _below, _stepProducts) = (new double[c, c], new double[c, c], new double[c, c]);
            for (int i = 0; i < c; i++)
            {
                _diagonal[i, i] = InnerProduct(_steps[i], _gradientChanges[i]);
                for (int j = 0; j < c; j++)
                {
                    _stepProducts[i, j] = _scale * InnerProduct(_steps[i], _steps[j]);
                    if (j < i)
                        _below[i, j] = InnerProduct(_steps[i], _gradientChanges[j]);
                }
            }
        }

        // Wᵀ·v
        private double[] Project(double[] v) =>
            [.. _gradientChanges.Select(y => InnerProduct(y, v)), .. _steps.Select(s => _scale * InnerProduct(s, v))];

        private double[] RowOfW(int i) => [.. _gradientChanges.Select(y => y[i]), .. _steps.Select(s => _scale * s[i])];

        // target += factor·W·v
        private void AddProduct(double[] target, double[] v, double factor)
        {
            int c = _steps.Count;
            for (int j = 0; j < c; j++)
            {
                double ofChange = factor * v[j], ofStep = factor * _scale * v[c + j];
                double[] y = _gradientChanges[j], s = _steps[j];
                for (int i = 0; i < target.Length; i++)
                    target[i] += (ofChange * y[i]) + (ofStep * s[i]);
            }
        }

        // M·v; null if the factorisation breaks down.
        private double[]? MultiplyMiddle(double[] v) => SolveBlocks(_diagonal, _below, _stepProducts, v);

        // Solves [−P, Cᵀ; C, Q]·(a, b) = v for a positive definite P: (Q + C·P⁻¹·Cᵀ)·b = v₂ + C·P⁻¹·v₁, a = P⁻¹·(Cᵀ·b − v₁).
        private static double[]? SolveBlocks(double[,] p, double[,] c, double[,] q, double[] v)
        {
            int n = p.GetLength(0);
            if (n == 0)
                return [];
            if (!TryCholesky(p, 0.0, out double[,] factor))
                return null;

            // half = K⁻¹·Cᵀ with P = K·Kᵀ, column i for row i of C; so C·P⁻¹·Cᵀ = halfᵀ·half.
            double[][] half = [.. Enumerable.Range(0, n).Select(i => ForwardSolve(factor, [.. Enumerable.Range(0, n).Select(j => c[i, j])]))];
            double[] first = ForwardSolve(factor, v[..n]);
            var schur = new double[n, n];
            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                    schur[i, j] = q[i, j] + InnerProduct(half[i], half[j]);
            }

            if (!TryCholesky(schur, 0.0, out double[,] schurFactor))
                return null;
            double[] b = BackwardSolve(schurFactor, ForwardSolve(schurFactor, [.. half.Select((h, i) => v[n + i] + InnerProduct(h, first))]));
            double[] a = BackwardSolve(factor, [.. first.Select((f, j) => half.Select((h, i) => h[j] * b[i]).Sum() - f)]);
            return [.. a, .. b];
        }

        private static double[] ForwardSolve(double[,] factor, double[] v)
        {
            var x = new double[v.Length];
            for (int i = 0; i < v.Length; i++)
            {
                double sum = v[i];
                for (int j = 0; j < i; j++)
                    sum -= factor[i, j] * x[j];
                x[i] = sum / factor[i, i];
            }

            return x;
        }

        private static double[] BackwardSolve(double[,] factor, double[] v)
        {
            var x = new double[v.Length];
            for (int i = v.Length - 1; i >= 0; i--)
            {
                double sum = v[i];
                for (int j = i + 1; j < v.Length; j++)
                    sum -= factor[j, i] * x[j];
                x[i] = sum / factor[i, i];
            }

            return x;
        }

        // Approximate minimum of the quadratic model inside the bounds; null if the stored steps have become unusable.
        private double[]? TryMinimizeModel(double[] x, double[] g)
        {
            if (FindCauchyPoint(x, g) is not { } cauchy)
                return null;
            return _steps.Count == 0 || !Array.Exists(cauchy.IsFree, static free => free)
                ? cauchy.Point
                : TryMinimizeOverFreeVariables(x, g, cauchy);
        }

        // Displacement: Wᵀ·(Point − x).
        private sealed record CauchyPoint(double[] Point, bool[] IsFree, double[] Displacement);

        // First local minimum of the model along the projected gradient (Byrd et al. 1995, algorithm CP).
        private CauchyPoint? FindCauchyPoint(double[] x, double[] g)
        {
            int n = x.Length;
            var direction = new double[n];
            var isFree = new bool[n];
            var breakpoints = new double[n];
            double slope = 0.0;
            for (int i = 0; i < n; i++)
            {
                double room = g[i] > 0.0 ? x[i] - lower[i] : upper[i] - x[i];
                isFree[i] = room > 0.0 && (g[i] != 0.0 || x[i] > lower[i]); // at a bound with zero gradient: stays there
                if (g[i] == 0.0 || room <= 0.0)
                {
                    breakpoints[i] = double.PositiveInfinity;
                    continue;
                }

                direction[i] = -g[i];
                breakpoints[i] = room / Math.Abs(g[i]);
                slope -= g[i] * g[i];
            }

            double[] p = Project(direction), c = new double[p.Length];
            if (MultiplyMiddle(p) is not { } middle)
                return null;
            double curvature = (-_scale * slope) - InnerProduct(middle, p), firstCurvature = -_scale * slope;
            double toMinimum = -slope / curvature, time = 0.0;
            var point = (double[])x.Clone();
            int[]? order = null;
            int moving = breakpoints.Count(double.IsFinite), passed = 0;
            double nextBreak = breakpoints.Min();
            while (moving > 0 && toMinimum >= nextBreak - time)
            {
                order ??= [.. Enumerable.Range(0, n).OrderBy(i => breakpoints[i])];
                int fixedVariable = order[passed++];
                double interval = nextBreak - time, d = direction[fixedVariable];
                time = nextBreak;
                moving--;
                direction[fixedVariable] = 0.0;
                isFree[fixedVariable] = false;
                point[fixedVariable] = d > 0.0 ? upper[fixedVariable] : lower[fixedVariable];
                double moved = point[fixedVariable] - x[fixedVariable];
                Accumulate(c, p, interval);
                slope += (interval * curvature) + (d * d) - (_scale * d * moved);
                curvature -= _scale * d * d;
                if (_steps.Count > 0)
                {
                    double[] row = RowOfW(fixedVariable);
                    if (MultiplyMiddle(row) is not { } m)
                        return null;
                    slope += d * InnerProduct(m, c);
                    curvature += (2.0 * d * InnerProduct(m, p)) - (d * d * InnerProduct(m, row));
                    Accumulate(p, row, -d);
                }

                curvature = Math.Max(curvature, DblEpsilon * firstCurvature);
                toMinimum = moving > 0 ? -slope / curvature : 0.0;
                nextBreak = moving > 0 ? breakpoints[order[passed]] : time;
            }

            toMinimum = Math.Max(toMinimum, 0.0);
            Accumulate(point, direction, time + toMinimum);
            Accumulate(c, p, toMinimum);
            return new CauchyPoint(point, isFree, c);
        }

        private static void Accumulate(double[] target, double[] v, double factor)
        {
            for (int i = 0; i < target.Length; i++)
                target[i] += factor * v[i];
        }

        // Newton step of the model over the free variables, shortened to the first bound (direct primal method, section 5.1).
        private double[]? TryMinimizeOverFreeVariables(double[] x, double[] g, CauchyPoint cauchy)
        {
            if (MultiplyMiddle(cauchy.Displacement) is not { } middle)
                return null;
            double[] point = cauchy.Point;
            var residual = new double[x.Length]; // −(gradient of the model at the Cauchy point)
            for (int i = 0; i < x.Length; i++)
                residual[i] = (-_scale * (point[i] - x[i])) - g[i];
            AddProduct(residual, middle, 1.0);
            KeepFree(residual, cauchy.IsFree);
            if (SolveReducedMiddle(cauchy.IsFree, Project(residual)) is not { } correction)
                return null;

            double[] step = Array.ConvertAll(residual, r => r / _scale);
            AddProduct(step, correction, 1.0 / (_scale * _scale));
            KeepFree(step, cauchy.IsFree);
            double fraction = 1.0;
            int blocking = -1;
            for (int i = 0; i < step.Length; i++)
            {
                double room = step[i] > 0.0 ? upper[i] - point[i] : point[i] - lower[i];
                if (step[i] != 0.0 && Math.Abs(step[i]) * fraction > room)
                    (fraction, blocking) = (Math.Max(0.0, room / Math.Abs(step[i])), i);
            }

            var target = (double[])point.Clone();
            Accumulate(target, step, fraction);
            if (blocking >= 0)
                target[blocking] = step[blocking] > 0.0 ? upper[blocking] : lower[blocking];
            return target;
        }

        private static void KeepFree(double[] v, bool[] isFree)
        {
            for (int i = 0; i < v.Length; i++)
                v[i] = isFree[i] ? v[i] : 0.0;
        }

        // Solves (M⁻¹ − Wᵀ·Z·Zᵀ·W/scale)·x = v, Z selecting the free variables.
        private double[]? SolveReducedMiddle(bool[] isFree, double[] v)
        {
            int c = _steps.Count;
            bool allFree = Array.TrueForAll(isFree, static free => free);
            double Restricted(double[] a, double[] b, bool free)
            {
                if (allFree)
                    return free ? InnerProduct(a, b) : 0.0;
                double sum = 0.0;
                for (int i = 0; i < a.Length; i++)
                    sum += isFree[i] == free ? a[i] * b[i] : 0.0;
                return sum;
            }

            double[,] p = new double[c, c], below = new double[c, c], q = new double[c, c];
            for (int i = 0; i < c; i++)
            {
                for (int j = 0; j < c; j++)
                {
                    p[i, j] = _diagonal[i, j] + (Restricted(_gradientChanges[i], _gradientChanges[j], true) / _scale);
                    q[i, j] = _scale * Restricted(_steps[i], _steps[j], false);
                    below[i, j] = j < i
                        ? Restricted(_steps[i], _gradientChanges[j], false)
                        : -Restricted(_steps[i], _gradientChanges[j], true);
                }
            }

            return SolveBlocks(p, below, q, v);
        }

        private sealed record LinePoint(
            double[] X, double Value, double[] Gradient, double[] Direction, double Step, double InitialSlope, double Slope);

        private bool TryLineSearch(double[] x, double f, double[] g, double[] target, bool isFirst, out LinePoint accepted)
        {
            accepted = null!;
            double[] direction = Subtract(target, x);
            double initialSlope = InnerProduct(g, direction);
            if (!(initialSlope < 0.0))
                return false;

            double largest = isFirst ? 1.0 : LargestStep(x, direction);
            double step = Math.Min(1.0, largest);
            var search = new MoreThuenteSearch(f, initialSlope, step, largest);
            for (int evaluation = 0; evaluation < MaximumLineEvaluations; evaluation++)
            {
                double t = step;
                double[] candidate = t == 1.0 ? target : [.. x.Select((v, i) => (t * direction[i]) + v)];
                (double value, double[] gradient) = Evaluate(candidate);
                double slope = InnerProduct(gradient, direction);
                if (search.IsDone(step, value, slope))
                {
                    accepted = new LinePoint(candidate, value, gradient, direction, step, initialSlope, slope);
                    return true;
                }

                step = search.NextStep(step, value, slope);
            }

            return false;
        }

        private double LargestStep(double[] x, double[] direction)
        {
            const double Unlimited = 1e10;
            double largest = Unlimited;
            for (int i = 0; i < x.Length; i++)
            {
                double room = direction[i] > 0.0 ? upper[i] - x[i] : x[i] - lower[i];
                if (direction[i] != 0.0 && Math.Abs(direction[i]) * largest > room)
                    largest = Math.Max(0.0, room / Math.Abs(direction[i]));
            }

            return largest;
        }

        private static double[] Subtract(double[] a, double[] b)
        {
            var difference = new double[a.Length];
            for (int i = 0; i < a.Length; i++)
                difference[i] = a[i] - b[i];
            return difference;
        }
    }

    /// <summary>
    /// Line search with sufficient decrease and curvature condition (Moré, Thuente 1994, ACM Trans Math Softw 20:286), with the
    /// constants of L-BFGS-B.
    /// </summary>
    private sealed class MoreThuenteSearch
    {
        private const double DecreaseTolerance = 1e-3;
        private const double CurvatureTolerance = 0.9;
        private const double IntervalTolerance = 0.1;

        private readonly record struct Trial(double Step, double Value, double Slope)
        {
            // The auxiliary function ψ = f − μ·step of the first stage.
            public Trial Tilt(double slope) => new(Step, Value - (Step * slope), Slope - slope);
        }

        private readonly Trial _start;
        private readonly double _requiredSlope;
        private readonly double _largestStep;
        private Trial _best;
        private Trial _other;
        private double _minimum;
        private double _maximum;
        private double _width;
        private double _previousWidth;
        private bool _isBracketed;
        private bool _isFirstStage = true;

        public MoreThuenteSearch(double initialValue, double initialSlope, double firstStep, double largestStep)
        {
            _start = _best = _other = new Trial(0.0, initialValue, initialSlope);
            _requiredSlope = DecreaseTolerance * initialSlope;
            _largestStep = _width = largestStep;
            _previousWidth = 2.0 * largestStep;
            _maximum = 5.0 * firstStep;
        }

        private double RequiredValue(double step) => _start.Value + (step * _requiredSlope);

        public bool IsDone(double step, double value, double slope)
        {
            bool decreases = value <= RequiredValue(step);
            _isFirstStage &= !(decreases && slope >= 0.0);
            bool noProgress = _isBracketed
                && (step <= _minimum || step >= _maximum || _maximum - _minimum <= IntervalTolerance * _maximum);
            bool atEnd = (step == _largestStep && decreases && slope <= _requiredSlope)
                || (step == 0.0 && (!decreases || slope >= _requiredSlope));
            return noProgress || atEnd || (decreases && Math.Abs(slope) <= CurvatureTolerance * -_start.Slope);
        }

        public double NextStep(double step, double value, double slope)
        {
            var trial = new Trial(step, value, slope);
            double tilt = _isFirstStage && value <= _best.Value && value > RequiredValue(step) ? _requiredSlope : 0.0;
            (_best, _other) = (_best.Tilt(tilt), _other.Tilt(tilt));
            double next = Update(trial.Tilt(tilt));
            (_best, _other) = (_best.Tilt(-tilt), _other.Tilt(-tilt));

            if (_isBracketed)
            {
                const double RequiredShrinkage = 0.66;
                double width = Math.Abs(_other.Step - _best.Step);
                if (width >= RequiredShrinkage * _previousWidth)
                    next = _best.Step + (0.5 * (_other.Step - _best.Step));
                (_previousWidth, _width) = (_width, width);
                (_minimum, _maximum) = (Math.Min(_best.Step, _other.Step), Math.Max(_best.Step, _other.Step));
            }
            else
            {
                const double SmallestExtrapolation = 1.1, LargestExtrapolation = 4.0;
                _minimum = next + (SmallestExtrapolation * (next - _best.Step));
                _maximum = next + (LargestExtrapolation * (next - _best.Step));
            }

            next = Math.Clamp(next, 0.0, _largestStep);
            return _isBracketed && (next <= _minimum || next >= _maximum || _maximum - _minimum <= IntervalTolerance * _maximum)
                ? _best.Step
                : next;
        }

        // Chooses the next step from the interpolations through the best point and the trial, and updates the interval.
        private double Update(Trial trial)
        {
            bool hasOppositeSlope = trial.Slope * Math.Sign(_best.Slope) < 0.0;
            double next;
            if (trial.Value > _best.Value)
            {
                next = StepAfterIncrease(trial);
                _isBracketed = true;
            }
            else if (hasOppositeSlope)
            {
                double cubic = CubicMinimum(trial, _best), secant = Secant(trial, _best);
                next = Math.Abs(cubic - trial.Step) > Math.Abs(secant - trial.Step) ? cubic : secant;
                _isBracketed = true;
            }
            else if (Math.Abs(trial.Slope) < Math.Abs(_best.Slope))
            {
                next = StepAfterFlattening(trial);
            }
            else if (_isBracketed)
            {
                next = CubicMinimum(trial, _other);
            }
            else
            {
                next = trial.Step > _best.Step ? _maximum : _minimum;
            }

            if (trial.Value > _best.Value)
            {
                _other = trial;
            }
            else
            {
                if (hasOppositeSlope)
                    _other = _best;
                _best = trial;
            }

            return next;
        }

        private double StepAfterIncrease(Trial trial)
        {
            double distance = trial.Step - _best.Step;
            double cubic = CubicMinimum(_best, trial);
            double quadratic = _best.Step
                + (_best.Slope / (((_best.Value - trial.Value) / distance) + _best.Slope) / 2.0 * distance);
            return Math.Abs(cubic - _best.Step) < Math.Abs(quadratic - _best.Step) ? cubic : cubic + ((quadratic - cubic) / 2.0);
        }

        // Lower value, same sign of the slope, smaller slope: the cubic counts only if its minimum lies beyond the trial.
        private double StepAfterFlattening(Trial trial)
        {
            const double LargestShare = 0.66;
            bool isForward = trial.Step > _best.Step;
            (double theta, double gamma) = CubicTerms(trial, _best);
            double ratio = (gamma - trial.Slope + theta) / (gamma + (_best.Slope - trial.Slope) + gamma);
            double end = isForward ? _maximum : _minimum;
            double cubic = ratio < 0.0 && gamma != 0.0 ? trial.Step + (ratio * (_best.Step - trial.Step)) : end;
            double secant = Secant(trial, _best);
            bool isCubicCloser = Math.Abs(cubic - trial.Step) < Math.Abs(secant - trial.Step);
            if (!_isBracketed)
            {
                bool isCubicFarther = Math.Abs(cubic - trial.Step) > Math.Abs(secant - trial.Step);
                return Math.Max(_minimum, Math.Min(_maximum, isCubicFarther ? cubic : secant));
            }

            double limit = trial.Step + (LargestShare * (_other.Step - trial.Step));
            double chosen = isCubicCloser ? cubic : secant;
            return isForward ? Math.Min(limit, chosen) : Math.Max(limit, chosen);
        }

        private static double Secant(Trial from, Trial to) =>
            from.Step + (from.Slope / (from.Slope - to.Slope) * (to.Step - from.Step));

        // Minimum of the cubic through two points with their slopes, seen from the first.
        private static double CubicMinimum(Trial from, Trial to)
        {
            (double theta, double gamma) = CubicTerms(from, to);
            double ratio = (gamma - from.Slope + theta) / (gamma - from.Slope + gamma + to.Slope);
            return from.Step + (ratio * (to.Step - from.Step));
        }

        private static (double Theta, double Gamma) CubicTerms(Trial from, Trial to)
        {
            double theta = ((from.Value - to.Value) * 3.0 / (to.Step - from.Step)) + from.Slope + to.Slope;
            double size = Math.Max(Math.Abs(theta), Math.Max(Math.Abs(from.Slope), Math.Abs(to.Slope)));
            double square = (theta / size * (theta / size)) - (from.Slope / size * (to.Slope / size));
            double gamma = square > 0.0 ? size * Math.Sqrt(square) : 0.0;
            return (theta, to.Step < from.Step ? -gamma : gamma);
        }
    }
}
