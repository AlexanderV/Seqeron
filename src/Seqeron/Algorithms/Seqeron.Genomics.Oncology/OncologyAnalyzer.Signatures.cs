namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region SBS-96 Trinucleotide Context Catalog

    /// <summary>
    /// Number of single-base-substitution channels in the SBS-96 classification: six pyrimidine substitution
    /// subtypes × four 5' bases × four 3' bases. Source: Alexandrov et al. (2013), Nature 500:415-421 — "96
    /// possible mutation types (6 types of substitution * 4 types of 5' base * 4 types of 3' base)"; COSMIC
    /// SBS96 (https://cancer.sanger.ac.uk/signatures/sbs/sbs96/). Value = 96.
    /// </summary>
    public const int Sbs96ChannelCount = 96;

    /// <summary>
    /// The four 5'/3' flanking bases of an SBS-96 trinucleotide context, in canonical alphabetical order
    /// (A, C, G, T). Source: COSMIC SBS96; SigProfilerMatrixGenerator (Bergstrom et al. 2019, BMC Genomics
    /// 20:685) — each substitution has "sixteen possible trinucleotide (4 types of 5' base * 4 types of 3' base)".
    /// </summary>
    private static readonly char[] ContextBases = { 'A', 'C', 'G', 'T' };

    /// <summary>
    /// The six single-base substitutions of the SBS-6 / SBS-96 classification, each referred to by the
    /// pyrimidine (C or T) of the mutated Watson-Crick base pair, in canonical order. Source: COSMIC SBS96 —
    /// "C>A, C>G, C>T, T>A, T>C, and T>G"; Alexandrov et al. (2013); Bergstrom et al. (2019).
    /// </summary>
    private static readonly (char Ref, char Alt)[] PyrimidineSubstitutions =
    {
        ('C', 'A'), ('C', 'G'), ('C', 'T'), ('T', 'A'), ('T', 'C'), ('T', 'G')
    };

    /// <summary>
    /// Classifies a single-base substitution into its SBS-96 trinucleotide-context channel, folded onto the
    /// pyrimidine strand. The mutated base sits in the centre of the trinucleotide; the channel is rendered as
    /// <c>5'[REF&gt;ALT]3'</c> (e.g. <c>A[C&gt;A]A</c>). Each substitution is referred to by the pyrimidine of
    /// the mutated Watson-Crick base pair: when the reference (mutated) base is a purine (A or G), the
    /// trinucleotide context and the substitution are reverse-complemented onto the pyrimidine strand before
    /// counting (e.g. a G&gt;T at 5'-T G A-3' folds to <c>T[C&gt;A]A</c>). Source: Alexandrov et al. (2013),
    /// Nature 500:415-421; COSMIC SBS96; SigProfilerMatrixGenerator (Bergstrom et al. 2019) — "using the purine
    /// base of the Watson-Crick base-pair for classifying mutation types will require taking the reverse
    /// complement sequence". Complement map A↔T, C↔G (Watson-Crick base pairing).
    /// </summary>
    /// <param name="fivePrime">Reference base immediately 5' of the mutated base (A/C/G/T, case-insensitive).</param>
    /// <param name="referenceBase">The mutated (reference) base (A/C/G/T, case-insensitive).</param>
    /// <param name="alternateBase">The substituted (alternate) base (A/C/G/T, case-insensitive, ≠ reference).</param>
    /// <param name="threePrime">Reference base immediately 3' of the mutated base (A/C/G/T, case-insensitive).</param>
    /// <returns>The SBS-96 channel label in the form <c>5'[REF&gt;ALT]3'</c> with a pyrimidine reference base.</returns>
    /// <exception cref="ArgumentException">A base is not A/C/G/T, or the reference and alternate bases are equal.</exception>
    public static string ClassifySbsContext(char fivePrime, char referenceBase, char alternateBase, char threePrime)
    {
        char five = NormalizeBase(fivePrime, nameof(fivePrime));
        char reference = NormalizeBase(referenceBase, nameof(referenceBase));
        char alternate = NormalizeBase(alternateBase, nameof(alternateBase));
        char three = NormalizeBase(threePrime, nameof(threePrime));

        if (reference == alternate)
        {
            throw new ArgumentException(
                $"A substitution requires reference ≠ alternate (got '{reference}' = '{alternate}').",
                nameof(alternateBase));
        }

        // Fold purine-reference substitutions onto the pyrimidine strand by reverse-complementing the
        // trinucleotide context AND the substitution (SigProfiler / COSMIC). For a pyrimidine reference
        // (C or T) the mutation is already on the pyrimidine strand and is kept as-is. Complementation
        // delegates to the canonical Core SequenceExtensions.GetComplementBase (A<->T, C<->G); all four
        // bases were validated as A/C/G/T above, so only the Watson-Crick branch of that map is reached.
        if (reference is 'A' or 'G')
        {
            char foldedFive = SequenceExtensions.GetComplementBase(three);   // 3' neighbour becomes the 5' neighbour after reversal
            char foldedThree = SequenceExtensions.GetComplementBase(five);   // 5' neighbour becomes the 3' neighbour after reversal
            reference = SequenceExtensions.GetComplementBase(reference);
            alternate = SequenceExtensions.GetComplementBase(alternate);
            five = foldedFive;
            three = foldedThree;
        }

        return $"{five}[{reference}>{alternate}]{three}";
    }

    /// <summary>
    /// Enumerates all 96 canonical SBS-96 channel labels (<c>5'[REF&gt;ALT]3'</c>), in deterministic
    /// substitution-major order: the six pyrimidine substitutions (C&gt;A, C&gt;G, C&gt;T, T&gt;A, T&gt;C,
    /// T&gt;G), then 5' base (A,C,G,T), then 3' base (A,C,G,T). Source: COSMIC SBS96; Alexandrov et al. (2013)
    /// — 6 × 4 × 4 = 96. The ordering is a presentation convention and does not affect per-variant classification.
    /// <para>
    /// Order note: this substitution-major order is the COSMIC SBS96 <i>plot</i> order (SigProfilerPlotting
    /// <c>plotSBS</c> groups C&gt;A, C&gt;G, C&gt;T, T&gt;A, T&gt;C, T&gt;G, each with 16 contexts 5'-major). The
    /// SigProfilerMatrixGenerator <c>.SBS96</c> matrix rows and the COSMIC v3.x reference-signature files
    /// (e.g. <c>COSMIC_v3.4_SBS_GRCh37.txt</c>) are instead in ordinal (lexicographic) label order —
    /// <c>A[C&gt;A]A, A[C&gt;A]C, …, A[C&gt;G]A, …, T[T&gt;G]T</c> — i.e. exactly this list sorted with
    /// <see cref="StringComparer.Ordinal"/>. Always align vectors by channel label, never by position.
    /// </para>
    /// </summary>
    /// <returns>The 96 distinct channel labels.</returns>
    public static IReadOnlyList<string> EnumerateSbs96Channels()
    {
        var channels = new List<string>(Sbs96ChannelCount);
        foreach (var (reference, alternate) in PyrimidineSubstitutions)
        {
            foreach (char five in ContextBases)
            {
                foreach (char three in ContextBases)
                {
                    channels.Add($"{five}[{reference}>{alternate}]{three}");
                }
            }
        }

        return channels;
    }

    /// <summary>
    /// Builds the SBS-96 mutational catalog (the 96-channel spectrum) from a collection of single-base
    /// substitutions, each given as its 5' base, reference (mutated) base, alternate base, and 3' base.
    /// Every variant is classified via <see cref="ClassifySbsContext"/> (with pyrimidine-strand folding) and
    /// tallied into its channel. All 96 channels are present in the result, including those with a zero count,
    /// so the spectrum has a fixed shape. The sum of the counts equals the number of input variants (each
    /// classifiable variant contributes exactly one count — the catalog is a partition). Source: Alexandrov
    /// et al. (2013); COSMIC SBS96; SigProfilerMatrixGenerator (Bergstrom et al. 2019).
    /// </summary>
    /// <param name="variants">
    /// SBS variants as (FivePrime, Reference, Alternate, ThreePrime) tuples; each must be a valid single-base
    /// substitution (A/C/G/T bases, reference ≠ alternate).
    /// </param>
    /// <returns>
    /// A dictionary keyed by all 96 channel labels mapping to the count of variants in each channel.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="variants"/> is null.</exception>
    /// <exception cref="ArgumentException">Any variant has an invalid base or reference == alternate.</exception>
    public static IReadOnlyDictionary<string, int> Build96ContextCatalog(
        IEnumerable<(char FivePrime, char Reference, char Alternate, char ThreePrime)> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);

        // Initialise all 96 channels to zero so the spectrum always has the full, fixed shape.
        var catalog = new Dictionary<string, int>(Sbs96ChannelCount, StringComparer.Ordinal);
        foreach (string channel in EnumerateSbs96Channels())
        {
            catalog[channel] = 0;
        }

        foreach (var (fivePrime, reference, alternate, threePrime) in variants)
        {
            string channel = ClassifySbsContext(fivePrime, reference, alternate, threePrime);
            catalog[channel]++;
        }

        return catalog;
    }

    /// <summary>
    /// Validates and upper-cases a single DNA base, rejecting anything that is not A/C/G/T.
    /// </summary>
    private static char NormalizeBase(char baseChar, string paramName)
    {
        char upper = char.ToUpperInvariant(baseChar);
        if (upper is not ('A' or 'C' or 'G' or 'T'))
        {
            throw new ArgumentException($"'{baseChar}' is not a DNA base (A/C/G/T).", paramName);
        }

        return upper;
    }

    #endregion


    #region Signature Fitting / Refitting (ONCO-SIG-002)

    /// <summary>
    /// The result of fitting (refitting) an observed mutational catalog to a set of reference signatures.
    /// </summary>
    /// <param name="Exposures">
    /// The fitted non-negative contribution (weight) of each reference signature, in signature order — the
    /// NNLS solution x of min‖S·x − d‖² with x ≥ 0 (Blokzijl et al. 2018; Lawson &amp; Hanson 1974).
    /// </param>
    /// <param name="NormalizedExposures">
    /// <paramref name="Exposures"/> divided by their sum, so they sum to 1 when the total is positive (all
    /// zero otherwise) — the proportion of mutations attributed to each signature (Rosenthal et al. 2016).
    /// </param>
    /// <param name="Reconstruction">The reconstructed catalog S·x (Rosenthal et al. 2016, R = S·W).</param>
    /// <param name="ReconstructionCosineSimilarity">
    /// Cosine similarity between the observed catalog d and the reconstruction S·x — the reconstruction
    /// quality measure (Blokzijl et al. 2018); 1.0 means the catalog is exactly representable.
    /// </param>
    public readonly record struct SignatureFitResult(
        IReadOnlyList<double> Exposures,
        IReadOnlyList<double> NormalizedExposures,
        IReadOnlyList<double> Reconstruction,
        double ReconstructionCosineSimilarity);

    /// <summary>
    /// Computes the cosine similarity between two equal-length non-negative vectors:
    /// <code>sim(A,B) = Σᵢ AᵢBᵢ / ( √(Σᵢ Aᵢ²) · √(Σᵢ Bᵢ²) )</code>
    /// i.e. the dot product divided by the product of the Euclidean norms — the cosine of the angle between
    /// the two vectors. The value lies in [0, 1] for non-negative inputs (0 = independent / orthogonal,
    /// 1 = identical direction) and is invariant to positive scaling of either vector. Source: Blokzijl et al.
    /// (2018), <i>Genome Medicine</i> 10:33 (§ "Mutational profile similarity"); Pan &amp; Wang (2020), iMutSig.
    /// When either vector has zero Euclidean norm the cosine is undefined (division by zero); this method
    /// returns 0.0 for that degenerate case (no shared direction) — the convention of SigProfilerAssignment
    /// <c>cos_sim</c> (<c>decompose_subroutines.py</c>: returns 0.0 when either vector sums to 0).
    /// </summary>
    /// <remarks>
    /// Values are not validated and the squares are not scaled, so no exception is thrown and the result is outside [0, 1] or
    /// without meaning in these cases, which mutation counts and signature weights do not reach. A NaN or infinite component
    /// gives <see cref="double.NaN"/> (0.0 when the other vector is all-zero). Components above about 1e154, whose squares
    /// overflow, give <see cref="double.NaN"/>, or 0.0 when the dot product stays finite; <c>cos_sim</c> returns the same. A
    /// vector with all components below about 1e-162, whose squares are 0, counts as all-zero.
    /// </remarks>
    /// <param name="a">First vector (e.g. a mutational profile / 96-channel catalog).</param>
    /// <param name="b">Second vector of the same length as <paramref name="a"/>.</param>
    /// <returns>
    /// Cosine similarity: in [0, 1] for non-negative vectors, where rounding can exceed 1 by a few units in the last place; 0.0
    /// when either vector is all-zero; NaN for the values named in the remarks.
    /// </returns>
    /// <exception cref="ArgumentNullException">Either argument is null.</exception>
    /// <exception cref="ArgumentException">The two vectors have different lengths, or are empty.</exception>
    public static double CosineSimilarity(IReadOnlyList<double> a, IReadOnlyList<double> b)
    {
        ArgumentNullException.ThrowIfNull(a);
        ArgumentNullException.ThrowIfNull(b);

        if (a.Count == 0 || b.Count == 0)
        {
            throw new ArgumentException("Cosine similarity is undefined for empty vectors.", nameof(a));
        }

        if (a.Count != b.Count)
        {
            throw new ArgumentException(
                $"Vectors must have the same length (got {a.Count} and {b.Count}).", nameof(b));
        }

        double dot = 0.0;
        double normASquared = 0.0;
        double normBSquared = 0.0;
        for (int i = 0; i < a.Count; i++)
        {
            dot += a[i] * b[i];
            normASquared += a[i] * a[i];
            normBSquared += b[i] * b[i];
        }

        if (normASquared == 0.0 || normBSquared == 0.0)
        {
            // Undefined (zero-norm vector has no direction); treated as no shared direction.
            return 0.0;
        }

        return dot / (Math.Sqrt(normASquared) * Math.Sqrt(normBSquared));
    }

    /// <summary>
    /// Reconstructs a mutational catalog from reference signatures and their exposures: the matrix-vector
    /// product S·x, where each entry is Σⱼ signatures[j][channel] · exposures[j]. Source: Rosenthal et al.
    /// (2016), <i>Genome Biology</i> 17:31 — the reconstructed profile is S·W.
    /// </summary>
    /// <param name="signatures">
    /// Reference signatures as a list of equal-length channel vectors (one vector per signature; element
    /// <c>signatures[j][k]</c> is the weight of signature j in channel k).
    /// </param>
    /// <param name="exposures">The per-signature exposure (weight) of each signature, same count as signatures.</param>
    /// <returns>The reconstructed catalog vector of length equal to the signature channel count.</returns>
    /// <exception cref="ArgumentNullException">Any argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">No signatures, ragged signatures, or count mismatch with exposures.</exception>
    public static IReadOnlyList<double> ReconstructCatalog(
        IReadOnlyList<IReadOnlyList<double>> signatures,
        IReadOnlyList<double> exposures)
    {
        int channelCount = ValidateSignatures(signatures);
        ArgumentNullException.ThrowIfNull(exposures);

        if (exposures.Count != signatures.Count)
        {
            throw new ArgumentException(
                $"Exposure count ({exposures.Count}) must equal signature count ({signatures.Count}).",
                nameof(exposures));
        }

        var reconstruction = new double[channelCount];
        for (int j = 0; j < signatures.Count; j++)
        {
            IReadOnlyList<double> signature = signatures[j];
            double weight = exposures[j];
            for (int k = 0; k < channelCount; k++)
            {
                reconstruction[k] += signature[k] * weight;
            }
        }

        return reconstruction;
    }

    /// <summary>
    /// Fits (refits) an observed mutational catalog to a set of caller-supplied reference signatures by solving
    /// the non-negative least-squares problem
    /// <code>minₓ ‖ S·x − d ‖₂²,  subject to x ≥ 0</code>
    /// where the columns of S are the reference signatures, d is the observed catalog, and x is the fitted
    /// per-signature exposure (contribution) vector. The decomposition is the standard signature-refitting
    /// model: the catalog is projected onto the non-negative cone spanned by the reference signatures
    /// (Blokzijl et al. 2018). Reference signature profiles are <b>not</b> hardcoded — they are supplied by the
    /// caller (e.g. COSMIC SBS profiles); this method only performs the fit. The NNLS problem is solved with
    /// the Lawson-Hanson active-set algorithm (Lawson &amp; Hanson 1974; faithful port of the reference NNLS
    /// Fortran used by <c>scipy.optimize.nnls</c>, see <see cref="SolveNonNegativeLeastSquares(double[,], double[], int)"/>). The result also exposes the
    /// proportion-normalised exposures (Rosenthal et al. 2016), the reconstruction S·x, and the cosine
    /// similarity between d and S·x as a reconstruction-quality measure (Blokzijl et al. 2018).
    /// </summary>
    /// <param name="catalog">The observed mutational catalog d (e.g. a 96-channel SBS spectrum), non-negative.</param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors (one per signature).</param>
    /// <returns>The fit result: exposures, normalised exposures, reconstruction, and reconstruction cosine.</returns>
    /// <exception cref="ArgumentNullException">Any argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged signatures, the catalog length differs from the signature channel count, or any
    /// catalog / signature value is NaN or infinite (the reference NNLS rejects non-finite input).
    /// </exception>
    public static SignatureFitResult FitSignatures(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        int channelCount = ValidateSignatures(signatures);

        if (catalog.Count != channelCount)
        {
            throw new ArgumentException(
                $"Catalog length ({catalog.Count}) must equal the signature channel count ({channelCount}).",
                nameof(catalog));
        }

        // Reference NNLS rejects non-finite input (scipy.optimize.nnls: np.asarray_chkfinite); a NaN would
        // otherwise poison every dual coefficient and silently yield the all-zero fit.
        for (int k = 0; k < channelCount; k++)
        {
            if (!double.IsFinite(catalog[k]))
            {
                throw new ArgumentException($"Catalog value at channel {k} is not finite.", nameof(catalog));
            }
        }

        RequireFiniteSignatures(signatures, channelCount, nameof(signatures));

        double[] exposures = SolveNonNegativeLeastSquares(signatures, catalog, channelCount);

        IReadOnlyList<double> reconstruction = ReconstructCatalog(signatures, exposures);
        double[] normalized = NormalizeExposures(exposures);
        double reconstructionCosine = CosineSimilarity(catalog, reconstruction);

        return new SignatureFitResult(exposures, normalized, reconstruction, reconstructionCosine);
    }

    /// <summary>
    /// Normalises exposures into proportions that sum to 1 (each divided by the total), or all zeros when the
    /// total is zero. Source: Rosenthal et al. (2016) — "the weights W are normalized between 0 and 1".
    /// </summary>
    private static double[] NormalizeExposures(double[] exposures)
    {
        double sum = 0.0;
        foreach (double e in exposures)
        {
            sum += e;
        }

        var normalized = new double[exposures.Length];
        if (sum > 0.0)
        {
            for (int i = 0; i < exposures.Length; i++)
            {
                normalized[i] = exposures[i] / sum;
            }
        }

        return normalized;
    }

    /// <summary>
    /// Adapts the signature list (column j = signatures[j]) and the catalog to the dense matrix form used by the
    /// canonical Lawson-Hanson solver <see cref="SolveNonNegativeLeastSquares(double[,], double[], int)"/>.
    /// </summary>
    private static double[] SolveNonNegativeLeastSquares(
        IReadOnlyList<IReadOnlyList<double>> signatures,
        IReadOnlyList<double> catalog,
        int channelCount)
    {
        int n = signatures.Count;
        var a = new double[channelCount, n];
        for (int j = 0; j < n; j++)
        {
            IReadOnlyList<double> signature = signatures[j];
            for (int k = 0; k < channelCount; k++)
            {
                a[k, j] = signature[k];
            }
        }

        var b = new double[channelCount];
        for (int k = 0; k < channelCount; k++)
        {
            b[k] = catalog[k];
        }

        return SolveNonNegativeLeastSquares(a, b);
    }

    /// <summary>
    /// Canonical non-negative least-squares solver: returns x minimising ‖A·x − b‖₂ subject to x ≥ 0.
    /// <para>
    /// Faithful port of Algorithm NNLS of Lawson &amp; Hanson, <i>Solving Least Squares Problems</i>
    /// (Prentice-Hall 1974, Ch. 23; SIAM reprint 1995, doi:10.1137/1.9781611971217) — the published Fortran
    /// subroutines <c>NNLS</c>, <c>H12</c> (Householder) and <c>G1</c>/<c>G2</c> (Givens) as distributed with SciPy
    /// (<c>scipy/optimize/__nnls/nnls.f</c>) and re-implemented in C by <c>scipy.optimize.nnls</c>
    /// (<c>scipy/optimize/__nnls.c</c>). The passive-set least-squares subproblems are solved by an updated
    /// Householder QR factorisation (not the normal equations), and the reference safeguards are kept:
    /// a candidate column is admitted only if it is numerically linearly independent of the passive columns
    /// (FACTOR = 0.01 test) and its proposed coefficient <c>ztest</c> is positive; the main loop stops when
    /// every dual coefficient w = Aᵀ(b − A·x) over the zero set is ≤ 0 (Kuhn-Tucker conditions) or when
    /// min(m, n) columns have been triangularised.
    /// </para>
    /// </summary>
    /// <param name="matrix">The m×n matrix A (not modified).</param>
    /// <param name="rhs">The m-vector b (not modified).</param>
    /// <param name="maxIterations">
    /// Maximum number of inner (secondary-loop) iterations; ≤ 0 selects the reference default 3·n.
    /// </param>
    /// <returns>The NNLS solution x (length n), every element ≥ 0.</returns>
    /// <exception cref="InvalidOperationException">
    /// The iteration limit was reached (reference MODE = 3; <c>scipy.optimize.nnls</c> raises
    /// "Maximum number of iterations reached").
    /// </exception>
    internal static double[] SolveNonNegativeLeastSquares(double[,] matrix, double[] rhs, int maxIterations = 0)
    {
        ArgumentNullException.ThrowIfNull(matrix);
        ArgumentNullException.ThrowIfNull(rhs);

        int m = matrix.GetLength(0);
        int n = matrix.GetLength(1);
        if (m == 0 || n == 0 || rhs.Length != m)
        {
            throw new ArgumentException("NNLS requires a non-empty m×n matrix and an m-vector.", nameof(rhs));
        }

        var a = (double[,])matrix.Clone();
        var b = (double[])rhs.Clone();
        var x = new double[n];
        var w = new double[n];
        var zz = new double[m];
        var index = new int[n];
        for (int i = 0; i < n; i++)
        {
            index[i] = i;
        }

        int iterationLimit = maxIterations > 0 ? maxIterations : 3 * n;
        int iteration = 0;
        int iz1 = 0;          // INDEX[0..iz1-1] = set P, INDEX[iz1..n-1] = set Z
        int nsetp = 0;        // |P|; also the 0-based row of the next Householder pivot (NPP1 − 1)

        while (iz1 < n && nsetp < m)
        {
            // Dual (negative-gradient) vector over Z, in the rotated frame: w_j = Σ_{l ≥ nsetp} a[l,j]·b[l].
            for (int iz = iz1; iz < n; iz++)
            {
                int col = index[iz];
                double sm = 0.0;
                for (int l = nsetp; l < m; l++)
                {
                    sm += a[l, col] * b[l];
                }

                w[col] = sm;
            }

            // Select the next column to move from Z to P (largest positive w, independent, ztest > 0).
            int j;
            int izSelected;
            double up;
            while (true)
            {
                double wmax = 0.0;
                int izmax = -1;
                for (int iz = iz1; iz < n; iz++)
                {
                    int col = index[iz];
                    if (w[col] > wmax)
                    {
                        wmax = w[col];
                        izmax = iz;
                    }
                }

                if (izmax < 0)
                {
                    // wmax ≤ 0: Kuhn-Tucker conditions satisfied.
                    return x;
                }

                izSelected = izmax;
                j = index[izSelected];
                double asave = a[nsetp, j];
                up = HouseholderConstruct(a, j, nsetp, m);

                double unorm = 0.0;
                for (int l = 0; l < nsetp; l++)
                {
                    unorm += a[l, j] * a[l, j];
                }

                unorm = Math.Sqrt(unorm);
                if ((unorm + Math.Abs(a[nsetp, j]) * NnlsIndependenceFactor) - unorm > 0.0)
                {
                    // Column j is sufficiently independent: ztest = proposed new value of x_j.
                    Array.Copy(b, zz, m);
                    HouseholderApplyToVector(a, j, nsetp, m, up, zz);
                    double ztest = zz[nsetp] / a[nsetp, j];
                    if (ztest > 0.0)
                    {
                        break;
                    }
                }

                // Reject j as a candidate; restore the pivot and test the remaining dual coefficients.
                a[nsetp, j] = asave;
                w[j] = 0.0;
            }

            // Move j from Z to P; apply the Householder transformation to the remaining Z columns.
            Array.Copy(zz, b, m);
            index[izSelected] = index[iz1];
            index[iz1] = j;
            iz1++;
            int pivotRow = nsetp;
            nsetp++;
            for (int jz = iz1; jz < n; jz++)
            {
                HouseholderApplyToColumn(a, j, pivotRow, m, up, index[jz]);
            }

            for (int l = nsetp; l < m; l++)
            {
                a[l, j] = 0.0;
            }

            w[j] = 0.0;
            SolveTriangular(a, index, nsetp, zz);

            // Secondary loop: step back towards feasibility while any passive coefficient is ≤ 0.
            while (true)
            {
                iteration++;
                if (iteration > iterationLimit)
                {
                    throw new InvalidOperationException(
                        $"NNLS did not converge within {iterationLimit} iterations (Lawson-Hanson MODE = 3).");
                }

                double alpha = 2.0;
                int jj = -1;
                for (int ip = 0; ip < nsetp; ip++)
                {
                    int l = index[ip];
                    if (zz[ip] <= 0.0)
                    {
                        double t = -x[l] / (zz[ip] - x[l]);
                        if (alpha > t)
                        {
                            alpha = t;
                            jj = ip;
                        }
                    }
                }

                if (alpha == 2.0)
                {
                    break;
                }

                for (int ip = 0; ip < nsetp; ip++)
                {
                    int l = index[ip];
                    x[l] += alpha * (zz[ip] - x[l]);
                }

                // Move coefficient index[jj] (and any other non-positive ones) from P back to Z.
                while (true)
                {
                    int i = index[jj];
                    x[i] = 0.0;
                    for (int jp = jj + 1; jp < nsetp; jp++)
                    {
                        int ii = index[jp];
                        index[jp - 1] = ii;
                        (double cc, double ss, double sig) = GivensRotation(a[jp - 1, ii], a[jp, ii]);
                        a[jp - 1, ii] = sig;
                        a[jp, ii] = 0.0;
                        for (int l = 0; l < n; l++)
                        {
                            if (l != ii)
                            {
                                double temp = a[jp - 1, l];
                                a[jp - 1, l] = cc * temp + ss * a[jp, l];
                                a[jp, l] = -ss * temp + cc * a[jp, l];
                            }
                        }

                        double tb = b[jp - 1];
                        b[jp - 1] = cc * tb + ss * b[jp];
                        b[jp] = -ss * tb + cc * b[jp];
                    }

                    nsetp--;
                    iz1--;
                    index[iz1] = i;

                    // Remaining passive coefficients should be feasible; any ≤ 0 is round-off → move it too.
                    jj = -1;
                    for (int ip = 0; ip < nsetp; ip++)
                    {
                        if (x[index[ip]] <= 0.0)
                        {
                            jj = ip;
                            break;
                        }
                    }

                    if (jj < 0)
                    {
                        break;
                    }
                }

                Array.Copy(b, zz, m);
                SolveTriangular(a, index, nsetp, zz);
            }

            for (int ip = 0; ip < nsetp; ip++)
            {
                x[index[ip]] = zz[ip];
            }
        }

        return x;
    }

    /// <summary>
    /// Lawson-Hanson NNLS linear-independence factor (Fortran <c>PARAMETER (FACTOR = 0.01d0)</c>): a candidate
    /// column is admitted only if <c>(unorm + |a_pivot|·FACTOR) − unorm &gt; 0</c> in floating point.
    /// </summary>
    private const double NnlsIndependenceFactor = 0.01;

    /// <summary>
    /// Lawson-Hanson H12, MODE 1: constructs the Householder transformation that zeroes a[l, col] for
    /// l = pivot+1 … m−1, storing the new pivot in a[pivot, col] and returning UP. Identity when pivot+1 ≥ m.
    /// </summary>
    private static double HouseholderConstruct(double[,] a, int col, int pivot, int m)
    {
        if (pivot + 1 >= m)
        {
            return 0.0;
        }

        double cl = Math.Abs(a[pivot, col]);
        for (int l = pivot + 1; l < m; l++)
        {
            cl = Math.Max(Math.Abs(a[l, col]), cl);
        }

        if (cl <= 0.0)
        {
            return 0.0;
        }

        double clinv = 1.0 / cl;
        double sm = (a[pivot, col] * clinv) * (a[pivot, col] * clinv);
        for (int l = pivot + 1; l < m; l++)
        {
            double scaled = a[l, col] * clinv;
            sm += scaled * scaled;
        }

        cl *= Math.Sqrt(sm);
        if (a[pivot, col] > 0.0)
        {
            cl = -cl;
        }

        double up = a[pivot, col] - cl;
        a[pivot, col] = cl;
        return up;
    }

    /// <summary>Lawson-Hanson H12, MODE 2, applied to a vector c (in place).</summary>
    private static void HouseholderApplyToVector(double[,] a, int col, int pivot, int m, double up, double[] c)
    {
        if (pivot + 1 >= m || Math.Abs(a[pivot, col]) <= 0.0)
        {
            return;
        }

        double bb = up * a[pivot, col];
        if (bb >= 0.0)
        {
            return;
        }

        double sm = c[pivot] * up;
        for (int l = pivot + 1; l < m; l++)
        {
            sm += c[l] * a[l, col];
        }

        if (sm == 0.0)
        {
            return;
        }

        sm /= bb;
        c[pivot] += sm * up;
        for (int l = pivot + 1; l < m; l++)
        {
            c[l] += sm * a[l, col];
        }
    }

    /// <summary>Lawson-Hanson H12, MODE 2, applied to column <paramref name="target"/> of a (in place).</summary>
    private static void HouseholderApplyToColumn(double[,] a, int col, int pivot, int m, double up, int target)
    {
        if (pivot + 1 >= m || Math.Abs(a[pivot, col]) <= 0.0)
        {
            return;
        }

        double bb = up * a[pivot, col];
        if (bb >= 0.0)
        {
            return;
        }

        double sm = a[pivot, target] * up;
        for (int l = pivot + 1; l < m; l++)
        {
            sm += a[l, target] * a[l, col];
        }

        if (sm == 0.0)
        {
            return;
        }

        sm /= bb;
        a[pivot, target] += sm * up;
        for (int l = pivot + 1; l < m; l++)
        {
            a[l, target] += sm * a[l, col];
        }
    }

    /// <summary>
    /// Lawson-Hanson G1: the rotation (c, s) with (c, s; −s, c)·(x, y)ᵀ = (√(x²+y²), 0)ᵀ, and σ = √(x²+y²).
    /// </summary>
    private static (double C, double S, double Sigma) GivensRotation(double x, double y)
    {
        if (Math.Abs(x) > Math.Abs(y))
        {
            double xr = y / x;
            double yr = Math.Sqrt(1.0 + xr * xr);
            double c = Math.CopySign(1.0 / yr, x);
            return (c, c * xr, Math.Abs(x) * yr);
        }

        if (y != 0.0)
        {
            double xr = x / y;
            double yr = Math.Sqrt(1.0 + xr * xr);
            double s = Math.CopySign(1.0 / yr, y);
            return (s * xr, s, Math.Abs(y) * yr);
        }

        return (0.0, 1.0, 0.0);
    }

    /// <summary>
    /// Lawson-Hanson NNLS internal block 400: back-substitution of the upper-triangular passive system,
    /// overwriting zz[0..nsetp−1] with the passive-set least-squares solution.
    /// </summary>
    private static void SolveTriangular(double[,] a, int[] index, int nsetp, double[] zz)
    {
        int previousColumn = -1;
        for (int step = 0; step < nsetp; step++)
        {
            int ip = nsetp - 1 - step;
            if (step != 0)
            {
                for (int ii = 0; ii <= ip; ii++)
                {
                    zz[ii] -= a[ii, previousColumn] * zz[ip + 1];
                }
            }

            previousColumn = index[ip];
            zz[ip] /= a[ip, previousColumn];
        }
    }

    /// <summary>
    /// Validates a signature matrix (non-null, at least one signature, each signature non-null and equal-length,
    /// non-empty) and returns the common channel count.
    /// </summary>
    private static int ValidateSignatures(IReadOnlyList<IReadOnlyList<double>> signatures)
    {
        ArgumentNullException.ThrowIfNull(signatures);

        if (signatures.Count == 0)
        {
            throw new ArgumentException("At least one reference signature is required.", nameof(signatures));
        }

        IReadOnlyList<double> first = signatures[0]
            ?? throw new ArgumentException("Signature vectors cannot be null.", nameof(signatures));
        int channelCount = first.Count;
        if (channelCount == 0)
        {
            throw new ArgumentException("Signature vectors cannot be empty.", nameof(signatures));
        }

        for (int j = 1; j < signatures.Count; j++)
        {
            IReadOnlyList<double> signature = signatures[j]
                ?? throw new ArgumentException("Signature vectors cannot be null.", nameof(signatures));
            if (signature.Count != channelCount)
            {
                throw new ArgumentException(
                    $"All signatures must have the same length (signature 0 has {channelCount}, " +
                    $"signature {j} has {signature.Count}).",
                    nameof(signatures));
            }
        }

        return channelCount;
    }

    /// <summary>
    /// The finiteness check that every signature entry point shares: the reference NNLS rejects non-finite input
    /// (<c>scipy.optimize.nnls</c>: <c>np.asarray_chkfinite</c>), and a NaN or infinity would otherwise travel
    /// through the fit, the bootstrap refits and the classification as a silent zero or NaN.
    /// </summary>
    /// <param name="signatures">Signature matrix, already checked for shape by <see cref="ValidateSignatures"/>.</param>
    /// <param name="channelCount">The common channel count.</param>
    /// <param name="paramName">Parameter name for the exception.</param>
    /// <exception cref="ArgumentException">A value is NaN or infinite.</exception>
    internal static void RequireFiniteSignatures(
        IReadOnlyList<IReadOnlyList<double>> signatures, int channelCount, string paramName)
    {
        for (int j = 0; j < signatures.Count; j++)
        {
            for (int k = 0; k < channelCount; k++)
            {
                if (!double.IsFinite(signatures[j][k]))
                {
                    throw new ArgumentException($"Signature {j} value at channel {k} is not finite.", paramName);
                }
            }
        }
    }

    #endregion


    #region De-novo Signature Extraction via NMF (ONCO-SIG-002)

    /// <summary>
    /// Maximum number of multiplicative-update iterations for the de-novo NMF signature extraction. Source:
    /// Lee &amp; Seung (2001), <i>Algorithms for Non-negative Matrix Factorization</i>, NIPS 13 — the
    /// multiplicative updates are iterated "Until W and H are stable"
    /// (https://en.wikipedia.org/wiki/Non-negative_matrix_factorization). NMF is non-convex, so a finite cap is
    /// a safety bound; 10 000 equals SigProfilerExtractor's min_nmf_iterations / nmf_test_conv default
    /// (sigpro.py; its max_nmf_iterations default is 1 000 000).
    /// </summary>
    public const int DefaultNmfMaxIterations = 10_000;

    /// <summary>
    /// Default relative-improvement convergence tolerance for the NMF objective: iteration stops when the
    /// per-iteration decrease of the selected objective (<see cref="NmfObjective"/>: the Frobenius residual ‖V − WH‖²_F or
    /// the Kullback-Leibler divergence D(V‖WH)), relative to the previous value, drops below
    /// this threshold. Source: Lee &amp; Seung (2001), Theorems 1 and 2 — both objectives are monotonically non-increasing,
    /// so a small relative-change stop is a valid convergence test. Value = 1e-10. Often the limit
    /// <see cref="DefaultNmfMaxIterations"/> is reached first; <see cref="SignatureExtractionResult.Iterations"/> equals it then.
    /// </summary>
    public const double DefaultNmfTolerance = 1e-10;

    /// <summary>
    /// Default RNG seed for the non-negative random initialisation of the NMF factors. Fixed so that, for a
    /// given count matrix V, rank k, iteration budget and tolerance, the extracted signatures and exposures are
    /// reproducible (NMF is non-convex and initialisation-dependent). Mirrors the fixed-seed convention used by
    /// <see cref="DefaultBootstrapSeed"/>. Value = 42.
    /// </summary>
    public const int DefaultNmfSeed = 42;

    /// <summary>
    /// A small additive floor on the multiplicative-update denominators (and on the random initialisation) to
    /// avoid 0/0 when a row or column of a factor collapses to zero. Source: standard regularisation of the
    /// Lee &amp; Seung multiplicative updates whose denominators (WᵀWH, WHHᵀ) can vanish (same practice as
    /// scikit-learn's _nmf.py, which floors at float32 eps). Value = 1e-12 is an implementation choice, far below any
    /// meaningful mutation count.
    /// </summary>
    private const double NmfEpsilon = 1e-12;

    /// <summary>
    /// The result of de-novo NMF signature extraction from a mutation-count matrix V ≈ W·H at a caller-specified
    /// rank k (Lee &amp; Seung 2001; Alexandrov et al. 2013).
    /// </summary>
    /// <param name="Signatures">
    /// The extracted signatures W as a list of k channel vectors (one vector of length <c>ChannelCount</c> per
    /// signature). Each signature is L1-normalised so its channel weights sum to 1 — a probability distribution
    /// across the mutation channels, per the COSMIC / SigProfiler convention (Alexandrov et al. 2020).
    /// </param>
    /// <param name="Exposures">
    /// The exposures H as a k × samples matrix (<c>Exposures[j][s]</c> = activity of signature j in sample s).
    /// Non-negative; absorbs the per-signature scale removed by L1-normalising <paramref name="Signatures"/>.
    /// </param>
    /// <param name="FinalResidual">
    /// The value of the selected objective after the last iteration: the Frobenius reconstruction residual ‖V − W·H‖²_F (squared), or
    /// the divergence D(V‖W·H) with <see cref="NmfObjective.KullbackLeibler"/>.
    /// </param>
    /// <param name="Iterations">The number of multiplicative-update iterations actually performed. The limit of iterations: the tolerance was not reached.</param>
    /// <param name="ObjectiveHistory">
    /// The value of the selected objective (see <paramref name="FinalResidual"/>) recorded after each iteration (length = <see cref="Iterations"/>),
    /// which is monotonically non-increasing (Lee &amp; Seung 2001, Theorems 1 and 2).
    /// </param>
    public readonly record struct SignatureExtractionResult(
        IReadOnlyList<IReadOnlyList<double>> Signatures,
        IReadOnlyList<IReadOnlyList<double>> Exposures,
        double FinalResidual,
        int Iterations,
        IReadOnlyList<double> ObjectiveHistory)
    {
        /// <summary>
        /// The labels of the channels in the order of the vectors in <see cref="Signatures"/> when the catalogs had labels, otherwise empty.
        /// </summary>
        public IReadOnlyList<string> Channels { get; init; } = [];

        /// <summary><see cref="Signatures"/> with their channel labels, named as by <see cref="NameDeNovoSignatures"/>.</summary>
        /// <exception cref="InvalidOperationException">There are no <see cref="Channels"/>.</exception>
        public IReadOnlyList<LabelledSignatureColumn> GetLabelledSignatures() => LabelSignatures(Signatures, Channels);
    }

    /// <summary>
    /// De-novo mutational-signature extraction by Non-negative Matrix Factorization (NMF). Given a non-negative
    /// mutation-count matrix V (channels × samples) and a caller-specified rank k, factorises
    /// <code>V ≈ W·H,  W ≥ 0  (channels × k),  H ≥ 0  (k × samples)</code>
    /// where the columns of W are the de-novo signatures and H holds their per-sample exposures. Unlike
    /// <see cref="FitSignatures"/> (which refits exposures against caller-supplied reference signatures), the
    /// signatures here are <b>discovered from the data</b> — no reference profiles are required. The factors are
    /// found with the Lee &amp; Seung (2001) multiplicative update rules for the squared Euclidean (Frobenius)
    /// objective ‖V − W·H‖²_F:
    /// <code>
    /// H ← H ⊙ (Wᵀ V) ⊘ (Wᵀ W H)
    /// W ← W ⊙ (V Hᵀ) ⊘ (W H Hᵀ)
    /// </code>
    /// iterated until the relative decrease of the objective falls below <paramref name="tolerance"/> or
    /// <paramref name="maxIterations"/> is reached. Each extracted signature column of W is then L1-normalised to
    /// sum to 1 (a probability distribution over the channels), with the removed scale absorbed into H, per the
    /// COSMIC / SigProfiler convention (Alexandrov et al. 2013, 2020). NMF is non-convex, so the factorisation is
    /// a local optimum dependent on the (seeded, deterministic) non-negative random initialisation.
    /// </summary>
    /// <param name="countMatrix">
    /// The mutation-count matrix V as a list of rows, one per channel (e.g. 96 SBS channels); each row is a
    /// vector over the samples (<c>countMatrix[channel][sample]</c>). All entries must be finite and ≥ 0. Every
    /// row must have the same length (the sample count), and there must be at least one sample.
    /// </param>
    /// <param name="rank">The number of signatures k to extract; 1 ≤ k ≤ channel count.</param>
    /// <param name="maxIterations">Maximum multiplicative-update iterations (&gt; 0).</param>
    /// <param name="tolerance">Relative-improvement convergence tolerance (≥ 0).</param>
    /// <param name="seed">RNG seed for the non-negative random initialisation (reproducibility).</param>
    /// <returns>The extracted signatures W (L1-normalised), exposures H, residual, iteration count and history.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="countMatrix"/> or any row is null.</exception>
    /// <exception cref="ArgumentException">
    /// Empty matrix, zero samples, ragged rows, a negative or non-finite entry, rank &lt; 1, rank &gt; channel
    /// count, maxIterations ≤ 0, or a tolerance that is negative or NaN.
    /// </exception>
    public static SignatureExtractionResult ExtractSignatures(
        IReadOnlyList<IReadOnlyList<double>> countMatrix,
        int rank,
        int maxIterations = DefaultNmfMaxIterations,
        double tolerance = DefaultNmfTolerance,
        int seed = DefaultNmfSeed)
        => ExtractSignatures(countMatrix, rank, NmfObjective.Frobenius, maxIterations, tolerance, seed);

    /// <summary>
    /// Selects the NMF objective (and hence the multiplicative-update variant) used by
    /// <see cref="ExtractSignatures(IReadOnlyList{IReadOnlyList{double}}, int, NmfObjective, int, double, int, NmfInitialization)"/>.
    /// Both variants are from Lee &amp; Seung (2001) and both are monotonically non-increasing in their respective
    /// objective (Theorems 1 and 2).
    /// </summary>
    public enum NmfObjective
    {
        /// <summary>
        /// Squared-Euclidean (Frobenius) objective ‖V − WH‖²_F with the Theorem-1 multiplicative updates
        /// <c>H ← H ⊙ (Wᵀ V) ⊘ (Wᵀ W H)</c>, <c>W ← W ⊙ (V Hᵀ) ⊘ (W H Hᵀ)</c>. Lee &amp; Seung (2001), Theorem 1.
        /// </summary>
        Frobenius = 0,

        /// <summary>
        /// Generalized Kullback-Leibler (Poisson) divergence
        /// <c>D(V‖WH) = Σ ( V·log(V/WH) − V + WH )</c> with the Theorem-2 multiplicative updates
        /// <c>H_aμ ← H_aμ · (Σ_i W_ia V_iμ/(WH)_iμ) / (Σ_i W_ia)</c> and
        /// <c>W_ia ← W_ia · (Σ_μ H_aμ V_iμ/(WH)_iμ) / (Σ_μ H_aμ)</c>. This is the objective the SigProfiler
        /// mutational-signature extractor actually optimises (Alexandrov et al. 2013; Islam et al. 2022).
        /// Lee &amp; Seung (2001), Theorem 2.
        /// </summary>
        KullbackLeibler = 1,
    }

    /// <summary>
    /// De-novo mutational-signature extraction by NMF (V ≈ W·H) at a caller-specified rank k, allowing the caller
    /// to pick the objective: the squared-Euclidean (Frobenius) variant (Lee &amp; Seung 2001, Theorem 1) or the
    /// generalized Kullback-Leibler / Poisson variant (Theorem 2) — the latter being the objective SigProfiler
    /// uses for mutational signatures (Alexandrov et al. 2013; Islam et al. 2022). The chosen objective is
    /// monotonically non-increasing across iterations; iteration stops on relative-improvement
    /// <paramref name="tolerance"/> or <paramref name="maxIterations"/>. Signatures (columns of W) are then
    /// L1-normalised to sum to 1 with the scale absorbed into H (COSMIC convention).
    /// <see cref="SignatureExtractionResult.FinalResidual"/> and
    /// <see cref="SignatureExtractionResult.ObjectiveHistory"/> hold the value of the <em>selected</em>
    /// objective (Frobenius residual ‖V − WH‖²_F, or KL divergence D(V‖WH)).
    /// </summary>
    /// <param name="countMatrix">Mutation-count matrix V (channels × samples); rows are channels.</param>
    /// <param name="rank">Number of signatures k to extract; 1 ≤ k ≤ channel count.</param>
    /// <param name="objective">Which Lee &amp; Seung objective / update variant to optimise.</param>
    /// <param name="maxIterations">Maximum multiplicative-update iterations (&gt; 0).</param>
    /// <param name="tolerance">Relative-improvement convergence tolerance (≥ 0).</param>
    /// <param name="seed">RNG seed for the non-negative random initialisation (reproducibility).</param>
    /// <param name="initialization">Start values of W and H; random numbers by default.</param>
    /// <returns>The extracted signatures W (L1-normalised), exposures H, objective value, iteration count, history.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="countMatrix"/> or any row is null.</exception>
    /// <exception cref="ArgumentException">Invalid matrix, rank, maxIterations or tolerance (see other overload).</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="initialization"/> is undefined.</exception>
    public static SignatureExtractionResult ExtractSignatures(
        IReadOnlyList<IReadOnlyList<double>> countMatrix,
        int rank,
        NmfObjective objective,
        int maxIterations = DefaultNmfMaxIterations,
        double tolerance = DefaultNmfTolerance,
        int seed = DefaultNmfSeed,
        NmfInitialization initialization = NmfInitialization.Random)
    {
        double[][] v = ValidateCountMatrix(countMatrix, out int channelCount, out int sampleCount);
        ValidateRankAndStop(rank, channelCount, maxIterations, tolerance);
        RequireDefined(initialization, nameof(initialization));

        (double[][] w, double[][] h, double finalObjective, int iterations, List<double> history, _) =
            RunNmf(v, rank, objective, maxIterations, tolerance, PositiveUniforms(new Random(seed)), initialization, channelCount, sampleCount);

        IReadOnlyList<IReadOnlyList<double>> signatures = TransposeColumnsToSignatures(w, channelCount, rank);
        IReadOnlyList<IReadOnlyList<double>> exposures = RowsToReadOnly(h);

        return new SignatureExtractionResult(signatures, exposures, finalObjective, iterations, history);
    }

    /// <summary>
    /// Validates rank and stop-criterion parameters shared by the extraction entry points.
    /// </summary>
    private static void ValidateRankAndStop(int rank, int channelCount, int maxIterations, double tolerance)
    {
        if (rank < 1)
        {
            throw new ArgumentException($"Rank k must be ≥ 1 (got {rank}).", nameof(rank));
        }

        if (rank > channelCount)
        {
            throw new ArgumentException(
                $"Rank k ({rank}) cannot exceed the channel count ({channelCount}).", nameof(rank));
        }

        if (maxIterations <= 0)
        {
            throw new ArgumentException($"maxIterations must be > 0 (got {maxIterations}).", nameof(maxIterations));
        }

        if (!(tolerance >= 0))
        {
            throw new ArgumentException($"tolerance must be ≥ 0 (got {tolerance}).", nameof(tolerance));
        }
    }

    /// <summary>
    /// Core multiplicative-update NMF loop shared by both objectives. Returns the (L1-column-normalised) factors,
    /// the final value of the selected objective, the iteration count, the per-iteration objective history and
    /// whether the tolerance, not the iteration limit, ended the loop.
    /// The objective is monotonically non-increasing (Lee &amp; Seung 2001, Theorems 1 &amp; 2).
    /// </summary>
    private static (double[][] W, double[][] H, double FinalObjective, int Iterations, List<double> History, bool Converged) RunNmf(
        double[][] v, int rank, NmfObjective objective, int maxIterations, double tolerance, Func<double> uniform,
        NmfInitialization initialization, int channelCount, int sampleCount)
    {
        (double[][] w, double[][] h) = StartFactors(v, rank, initialization, uniform); // channels × k, k × samples

        var history = new List<double>();
        double previousObjective = double.PositiveInfinity;
        int iterations = 0;
        bool converged = false;

        for (int iter = 0; iter < maxIterations; iter++)
        {
            (double[][] W, double[][] H)? before = initialization == NmfInitialization.Nndsvd ? (Copy(w), Copy(h)) : null;
            if (objective == NmfObjective.KullbackLeibler)
            {
                // H_aμ ← H_aμ · (Σ_i W_ia V_iμ/(WH)_iμ) / (Σ_i W_ia)   — Lee & Seung (2001), Theorem 2.
                UpdateHKl(w, h, v, channelCount, rank, sampleCount);
                // W_ia ← W_ia · (Σ_μ H_aμ V_iμ/(WH)_iμ) / (Σ_μ H_aμ)   — Lee & Seung (2001), Theorem 2.
                UpdateWKl(w, h, v, channelCount, rank, sampleCount);
            }
            else
            {
                // H ← H ⊙ (Wᵀ V) ⊘ (Wᵀ W H)   — Lee & Seung (2001), Theorem 1.
                UpdateH(w, h, v, channelCount, rank, sampleCount);
                // W ← W ⊙ (V Hᵀ) ⊘ (W H Hᵀ)   — Lee & Seung (2001), Theorem 1.
                UpdateW(w, h, v, channelCount, rank, sampleCount);
            }

            iterations = iter + 1;
            double currentObjective = objective == NmfObjective.KullbackLeibler
                ? KullbackLeiblerDivergence(w, h, v, channelCount, rank, sampleCount)
                : FrobeniusResidualSquared(w, h, v, channelCount, rank, sampleCount);
            history.Add(currentObjective);

            // Relative-improvement stop. The objective is monotonically non-increasing (Theorems 1 & 2), so
            // previousObjective ≥ currentObjective; the decrease is non-negative.
            double decrease = previousObjective - currentObjective;
            double denominator = previousObjective > NmfEpsilon ? previousObjective : 1.0;
            if (!double.IsInfinity(previousObjective) && decrease / denominator < tolerance
                && !(before is { } b && (IsLeavingZero(b.W, w) || IsLeavingZero(b.H, h))))
            {
                converged = true;
                break;
            }

            previousObjective = currentObjective;
        }

        // L1-normalise each signature column of W so its channel weights sum to 1, absorbing the scale into the
        // corresponding row of H (Alexandrov et al. 2013/2020; COSMIC SBS — signatures are probability
        // distributions over the channels). This fixes the NMF scaling ambiguity without changing W·H.
        NormalizeSignatureColumns(w, h, channelCount, rank, sampleCount);

        double finalObjective = objective == NmfObjective.KullbackLeibler
            ? KullbackLeiblerDivergence(w, h, v, channelCount, rank, sampleCount)
            : FrobeniusResidualSquared(w, h, v, channelCount, rank, sampleCount);

        return (w, h, finalObjective, iterations, history, converged);
    }

    private static void RequireDefined<T>(T value, string paramName)
        where T : struct, Enum
    {
        if (!Enum.IsDefined(value))
        {
            throw new ArgumentOutOfRangeException(paramName, value, $"Unrecognised {typeof(T).Name}.");
        }
    }

    /// <summary>
    /// Validates the count matrix V (non-null, non-empty, rectangular, finite, non-negative) and returns it as a
    /// dense jagged array of rows, with the channel and sample counts.
    /// </summary>
    private static double[][] ValidateCountMatrix(
        IReadOnlyList<IReadOnlyList<double>> countMatrix, out int channelCount, out int sampleCount)
    {
        ArgumentNullException.ThrowIfNull(countMatrix);

        channelCount = countMatrix.Count;
        if (channelCount == 0)
        {
            throw new ArgumentException("The count matrix must have at least one channel (row).", nameof(countMatrix));
        }

        IReadOnlyList<double> firstRow = countMatrix[0]
            ?? throw new ArgumentException("Count-matrix rows cannot be null.", nameof(countMatrix));
        sampleCount = firstRow.Count;
        if (sampleCount == 0)
        {
            throw new ArgumentException("The count matrix must have at least one sample (column).", nameof(countMatrix));
        }

        var v = new double[channelCount][];
        for (int c = 0; c < channelCount; c++)
        {
            IReadOnlyList<double> row = countMatrix[c]
                ?? throw new ArgumentException("Count-matrix rows cannot be null.", nameof(countMatrix));
            if (row.Count != sampleCount)
            {
                throw new ArgumentException(
                    $"All channel rows must have the same sample count (row 0 has {sampleCount}, " +
                    $"row {c} has {row.Count}).",
                    nameof(countMatrix));
            }

            var dense = new double[sampleCount];
            for (int s = 0; s < sampleCount; s++)
            {
                double value = row[s];
                if (double.IsNaN(value) || double.IsInfinity(value) || value < 0)
                {
                    throw new ArgumentException(
                        $"Count-matrix entries must be finite and ≥ 0 (row {c}, sample {s} = {value}).",
                        nameof(countMatrix));
                }

                dense[s] = value;
            }

            v[c] = dense;
        }

        return v;
    }

    /// <summary>
    /// Builds a non-negative factor of the given shape, row by row, from a uniform source. Source: standard
    /// non-negative random initialisation for Lee &amp; Seung NMF.
    /// </summary>
    private static double[][] InitializeNonNegativeFactor(Func<double> uniform, int rows, int cols)
    {
        var factor = new double[rows][];
        for (int i = 0; i < rows; i++)
        {
            var rowValues = new double[cols];
            for (int j = 0; j < cols; j++)
            {
                rowValues[j] = uniform();
            }

            factor[i] = rowValues;
        }

        return factor;
    }

    /// <summary>
    /// Uniform entries from (0, 1]: <see cref="NmfEpsilon"/> is added so that no entry is exactly zero (a zero
    /// row/column cannot recover under the multiplicative updates).
    /// </summary>
    private static Func<double> PositiveUniforms(Random random) => () => random.NextDouble() + NmfEpsilon;

    /// <summary>
    /// Multiplicative update of H: <c>H ← H ⊙ (Wᵀ V) ⊘ (Wᵀ W H)</c>. Source: Lee &amp; Seung (2001), Theorem 1
    /// (Euclidean objective). The denominator is floored by <see cref="NmfEpsilon"/> to avoid 0/0.
    /// </summary>
    private static void UpdateH(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        // numerator = Wᵀ V  (k × samples); denominator = Wᵀ (W H)  (k × samples).
        double[][] wh = MultiplyWh(w, h, channels, k, samples);

        for (int a = 0; a < k; a++)
        {
            for (int s = 0; s < samples; s++)
            {
                double numerator = 0.0;
                double denominator = 0.0;
                for (int c = 0; c < channels; c++)
                {
                    numerator += w[c][a] * v[c][s];
                    denominator += w[c][a] * wh[c][s];
                }

                if (denominator < NmfEpsilon)
                {
                    denominator = NmfEpsilon;
                }

                h[a][s] *= numerator / denominator;
            }
        }
    }

    /// <summary>
    /// Multiplicative update of W: <c>W ← W ⊙ (V Hᵀ) ⊘ (W H Hᵀ)</c>. Source: Lee &amp; Seung (2001), Theorem 1
    /// (Euclidean objective). The denominator is floored by <see cref="NmfEpsilon"/> to avoid 0/0.
    /// </summary>
    private static void UpdateW(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        // numerator = V Hᵀ  (channels × k); denominator = (W H) Hᵀ  (channels × k).
        double[][] wh = MultiplyWh(w, h, channels, k, samples);

        for (int c = 0; c < channels; c++)
        {
            for (int a = 0; a < k; a++)
            {
                double numerator = 0.0;
                double denominator = 0.0;
                for (int s = 0; s < samples; s++)
                {
                    numerator += v[c][s] * h[a][s];
                    denominator += wh[c][s] * h[a][s];
                }

                if (denominator < NmfEpsilon)
                {
                    denominator = NmfEpsilon;
                }

                w[c][a] *= numerator / denominator;
            }
        }
    }

    /// <summary>
    /// Multiplicative KL/Poisson update of H:
    /// <c>H_aμ ← H_aμ · (Σ_i W_ia V_iμ/(WH)_iμ) / (Σ_i W_ia)</c>. Source: Lee &amp; Seung (2001), Theorem 2
    /// (divergence objective). The reconstruction (WH)_iμ is floored by <see cref="NmfEpsilon"/> to avoid V/0,
    /// and the column-sum denominator Σ_i W_ia is floored to avoid 0/0.
    /// </summary>
    private static void UpdateHKl(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        double[][] wh = MultiplyWh(w, h, channels, k, samples);

        for (int a = 0; a < k; a++)
        {
            // Denominator Σ_i W_ia is independent of the sample μ.
            double columnSum = 0.0;
            for (int c = 0; c < channels; c++)
            {
                columnSum += w[c][a];
            }

            if (columnSum < NmfEpsilon)
            {
                columnSum = NmfEpsilon;
            }

            for (int s = 0; s < samples; s++)
            {
                double numerator = 0.0;
                for (int c = 0; c < channels; c++)
                {
                    double reconstructed = wh[c][s] < NmfEpsilon ? NmfEpsilon : wh[c][s];
                    numerator += w[c][a] * v[c][s] / reconstructed;
                }

                h[a][s] *= numerator / columnSum;
            }
        }
    }

    /// <summary>
    /// Multiplicative KL/Poisson update of W:
    /// <c>W_ia ← W_ia · (Σ_μ H_aμ V_iμ/(WH)_iμ) / (Σ_μ H_aμ)</c>. Source: Lee &amp; Seung (2001), Theorem 2
    /// (divergence objective). The reconstruction (WH)_iμ is floored by <see cref="NmfEpsilon"/> to avoid V/0,
    /// and the row-sum denominator Σ_μ H_aμ is floored to avoid 0/0.
    /// </summary>
    private static void UpdateWKl(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        double[][] wh = MultiplyWh(w, h, channels, k, samples);

        // Denominator Σ_μ H_aμ is independent of the channel i.
        var rowSum = new double[k];
        for (int a = 0; a < k; a++)
        {
            double sum = 0.0;
            for (int s = 0; s < samples; s++)
            {
                sum += h[a][s];
            }

            rowSum[a] = sum < NmfEpsilon ? NmfEpsilon : sum;
        }

        for (int c = 0; c < channels; c++)
        {
            for (int a = 0; a < k; a++)
            {
                double numerator = 0.0;
                for (int s = 0; s < samples; s++)
                {
                    double reconstructed = wh[c][s] < NmfEpsilon ? NmfEpsilon : wh[c][s];
                    numerator += h[a][s] * v[c][s] / reconstructed;
                }

                w[c][a] *= numerator / rowSum[a];
            }
        }
    }

    /// <summary>
    /// The generalized Kullback-Leibler divergence <c>D(V‖WH) = Σ_iμ ( V_iμ log(V_iμ/(WH)_iμ) − V_iμ + (WH)_iμ )</c>.
    /// Source: Lee &amp; Seung (2001), the divergence objective. The term V·log(V/WH) is taken as 0 when V = 0
    /// (limit x log x → 0); (WH)_iμ is floored by <see cref="NmfEpsilon"/> to avoid log(·/0).
    /// </summary>
    private static double KullbackLeiblerDivergence(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        double sum = 0.0;
        for (int c = 0; c < channels; c++)
        {
            for (int s = 0; s < samples; s++)
            {
                double reconstructed = 0.0;
                for (int a = 0; a < k; a++)
                {
                    reconstructed += w[c][a] * h[a][s];
                }

                if (reconstructed < NmfEpsilon)
                {
                    reconstructed = NmfEpsilon;
                }

                double observed = v[c][s];
                if (observed > 0.0)
                {
                    sum += observed * Math.Log(observed / reconstructed) - observed + reconstructed;
                }
                else
                {
                    // V = 0: the log term vanishes (limit x log x → 0); only +(WH) remains.
                    sum += reconstructed;
                }
            }
        }

        return sum;
    }

    /// <summary>
    /// Computes the dense product W·H (channels × samples) of the current factors.
    /// </summary>
    private static double[][] MultiplyWh(double[][] w, double[][] h, int channels, int k, int samples)
    {
        var wh = new double[channels][];
        for (int c = 0; c < channels; c++)
        {
            var row = new double[samples];
            for (int s = 0; s < samples; s++)
            {
                double sum = 0.0;
                for (int a = 0; a < k; a++)
                {
                    sum += w[c][a] * h[a][s];
                }

                row[s] = sum;
            }

            wh[c] = row;
        }

        return wh;
    }

    /// <summary>
    /// The squared Frobenius reconstruction residual ‖V − W·H‖²_F = Σ (V − W·H)². Source: Lee &amp; Seung (2001),
    /// the Euclidean objective F(W,H) = ‖V − WH‖²_F.
    /// </summary>
    private static double FrobeniusResidualSquared(double[][] w, double[][] h, double[][] v, int channels, int k, int samples)
    {
        double sum = 0.0;
        for (int c = 0; c < channels; c++)
        {
            for (int s = 0; s < samples; s++)
            {
                double reconstructed = 0.0;
                for (int a = 0; a < k; a++)
                {
                    reconstructed += w[c][a] * h[a][s];
                }

                double diff = v[c][s] - reconstructed;
                sum += diff * diff;
            }
        }

        return sum;
    }

    /// <summary>
    /// L1-normalises each signature column of W so its channel weights sum to 1, absorbing the removed scale into
    /// the matching row of H so that W·H is unchanged. Source: Alexandrov et al. (2013/2020); COSMIC SBS — each
    /// signature is a probability distribution over the channels. A column that sums to zero is left as zeros.
    /// </summary>
    private static void NormalizeSignatureColumns(double[][] w, double[][] h, int channels, int k, int samples)
    {
        for (int a = 0; a < k; a++)
        {
            double columnSum = 0.0;
            for (int c = 0; c < channels; c++)
            {
                columnSum += w[c][a];
            }

            if (columnSum <= NmfEpsilon)
            {
                continue;
            }

            for (int c = 0; c < channels; c++)
            {
                w[c][a] /= columnSum;
            }

            // Absorb the scale into H so W·H is invariant: H[a][·] *= columnSum.
            for (int s = 0; s < samples; s++)
            {
                h[a][s] *= columnSum;
            }
        }
    }

    /// <summary>
    /// Converts the channels × k factor W into k signature vectors (column a of W → signature a of length
    /// <paramref name="channels"/>), the per-signature channel-vector layout used elsewhere in this class.
    /// </summary>
    private static IReadOnlyList<IReadOnlyList<double>> TransposeColumnsToSignatures(double[][] w, int channels, int k)
    {
        var signatures = new List<IReadOnlyList<double>>(k);
        for (int a = 0; a < k; a++)
        {
            var signature = new double[channels];
            for (int c = 0; c < channels; c++)
            {
                signature[c] = w[c][a];
            }

            signatures.Add(signature);
        }

        return signatures;
    }

    /// <summary>
    /// Wraps the rows of H as a read-only list of read-only rows.
    /// </summary>
    private static IReadOnlyList<IReadOnlyList<double>> RowsToReadOnly(double[][] h)
    {
        var rows = new List<IReadOnlyList<double>>(h.Length);
        foreach (double[] row in h)
        {
            rows.Add(row);
        }

        return rows;
    }

    // ---- Automatic rank / model-stability selection (Brunet 2004; Alexandrov 2013 / SigProfiler) ----

    /// <summary>
    /// Default number of independent NMF runs (random restarts) per candidate rank used by
    /// <see cref="SelectRank"/>. A library choice that keeps the cost moderate; SigProfilerExtractor's
    /// <c>nmf_replicates</c> default is 100 (pass <c>runs: 100</c> to match it). Value = 20.
    /// </summary>
    public const int DefaultRankSelectionRuns = 20;

    /// <summary>
    /// Default average-stability acceptance threshold for <see cref="SelectRank"/>. Source: SigProfilerExtractor
    /// considers a solution stable when "signatures have an average stability above 0.80" (Islam et al. 2022;
    /// default <c>stability=0.8</c>). Value = 0.80.
    /// </summary>
    public const double DefaultRankStabilityThreshold = 0.80;

    /// <summary>
    /// Sample-matrix normalisation applied to every NMF replicate of <see cref="SelectRank"/> (SigProfilerExtractor
    /// <c>matrix_normalization</c>, <c>normalize_samples</c>). It limits the weight of hypermutated samples.
    /// </summary>
    public enum NmfMatrixNormalization
    {
        /// <summary>
        /// SigProfilerExtractor default <c>"gmm"</c>: samples above a cutoff are scaled down to it. The cutoff is
        /// mean + 2·SD of the sample totals left after repeatedly discarding the minority component of a
        /// two-component Gaussian mixture, and never below 100 × channel count (<c>get_normalization_cutoff</c>).
        /// </summary>
        GaussianMixture = 0,

        /// <summary>SigProfilerExtractor <c>"100X"</c>: samples above 100 × channel count are scaled down to it.</summary>
        HundredTimesChannels = 1,

        /// <summary>SigProfilerExtractor <c>"log2"</c>: every sample is rescaled to a total of log2(total).</summary>
        Log2 = 2,

        /// <summary>SigProfilerExtractor <c>"none"</c>: no normalisation.</summary>
        None = 3,
    }

    /// <summary>
    /// Distance between replicate signatures in the clustering of <see cref="SelectRank"/> and in the silhouettes, i.e. the
    /// stabilities (SigProfilerExtractor <c>clustering_distance</c>).
    /// </summary>
    public enum SignatureDistance
    {
        /// <summary><c>"cosine"</c>, the default: 1 − cosine similarity.</summary>
        Cosine = 0,

        /// <summary><c>"correlation"</c>: 1 − Pearson correlation.</summary>
        Correlation = 1,
    }

    /// <summary>
    /// Per-candidate-rank diagnostics produced by <see cref="SelectRank"/>, making the rank choice auditable.
    /// </summary>
    /// <param name="Rank">The candidate rank k.</param>
    /// <param name="CopheneticCorrelation">
    /// The cophenetic correlation coefficient of the consensus matrix over the runs — the Pearson correlation
    /// between the consensus-induced sample distances (1 − consensus) and their cophenetic distances from
    /// average-linkage hierarchical clustering (Brunet et al. 2004). 1.0 for a perfect (binary, constant)
    /// consensus; <see cref="double.NaN"/> when all pairwise distances are equal but fractional (undefined).
    /// Diagnostic only; it does not enter the rank choice.
    /// </param>
    /// <param name="AverageStability">
    /// The mean of <see cref="RankSolution.SignatureStabilities"/> (SigProfilerExtractor <c>avgStability</c>, which it
    /// rounds to 2 decimals); 1.0 by convention at k = 1.
    /// </param>
    /// <param name="MinimumStability">The smallest of <see cref="RankSolution.SignatureStabilities"/>.</param>
    /// <param name="MeanReconstructionError">
    /// The mean over runs of the final NMF objective (‖V′−WH‖²_F or D(V′‖WH)) against the replicate matrix V′: a measure
    /// of the replicate factorisations in the unit of the objective. It is not the reconstruction error that
    /// SigProfilerExtractor reports, which is <paramref name="RelativeFrobeniusError"/>.
    /// </param>
    /// <param name="MedianSampleRelativeL2Error">
    /// The median over samples of 100·‖v − S·e‖₂/‖v‖₂, where S are the consensus (cluster-mean) signatures and e
    /// the non-negative least-squares exposures of the original sample v (SigProfilerExtractor <c>L2_Norm_%</c>).
    /// </param>
    /// <param name="RankSumPValue">
    /// Wilcoxon rank-sum p-value of this rank's per-sample L2 errors against those of the largest stable rank,
    /// when the selection walk compared them; otherwise <see cref="double.NaN"/>.
    /// </param>
    /// <param name="RelativeFrobeniusError">
    /// 100·‖V − S·E‖_F/‖V‖_F in percent, where V are the original samples and S and E the
    /// <see cref="RankSolution.Signatures"/> and <see cref="RankSolution.Exposures"/> of this rank (SigProfilerExtractor
    /// <c>Matrix Frobenius%</c>, which it rounds to 2 decimals). It does not enter the rank choice.
    /// </param>
    public readonly record struct RankStability(
        int Rank,
        double CopheneticCorrelation,
        double AverageStability,
        double MinimumStability,
        double MeanReconstructionError,
        double MedianSampleRelativeL2Error = double.NaN,
        double RankSumPValue = double.NaN,
        double RelativeFrobeniusError = double.NaN)
    {
        /// <summary>
        /// The columns of SigProfilerExtractor <c>All_solutions_stat.csv</c> that summarise <see cref="RankSolution.SampleFits"/>;
        /// only the median of the L2 errors enters the rank choice, unrounded as <see cref="MedianSampleRelativeL2Error"/>.
        /// </summary>
        public SampleFitSummary SampleFits { get; init; } = SampleFitSummary.Undefined;
    }

    /// <summary>
    /// The fit of all samples at one rank, as SigProfilerExtractor <c>stabVsRError</c> derives it from <see cref="SampleFit"/>, with
    /// its roundings: 2 decimals for the percentages, 4 for the divergence, 3 for the others. Undefined values (NaN) of a sample
    /// are left out; a value is NaN when it is undefined for all samples.
    /// </summary>
    /// <param name="MedianRelativeL1Norm">Median of <see cref="SampleFit.RelativeL1Norm"/> (<c>Mean Sample L1%</c>, a median in spite of its name).</param>
    /// <param name="MaximumRelativeL1Norm">Largest <see cref="SampleFit.RelativeL1Norm"/> (<c>Maximum Sample L1%</c>).</param>
    /// <param name="MedianRelativeL2Norm">Median of <see cref="SampleFit.RelativeL2Norm"/> (<c>Mean Sample L2%</c>, a median in spite of its name).</param>
    /// <param name="MaximumRelativeL2Norm">Largest <see cref="SampleFit.RelativeL2Norm"/> (<c>Maximum Sample L2%</c>).</param>
    /// <param name="MeanKullbackLeiblerDivergence">Mean of <see cref="SampleFit.KullbackLeiblerDivergence"/> (<c>Mean Sample KL</c>).</param>
    /// <param name="MaximumKullbackLeiblerDivergence">Largest <see cref="SampleFit.KullbackLeiblerDivergence"/> (<c>Maximum Sample KL</c>).</param>
    /// <param name="MeanCosineDistance">Mean of 1 − <see cref="SampleFit.CosineSimilarity"/> (<c>Mean Cosine Distance</c>).</param>
    /// <param name="MaximumCosineDistance">Largest 1 − <see cref="SampleFit.CosineSimilarity"/> (<c>Max Cosine Distance</c>).</param>
    /// <param name="MeanCorrelation">Mean of <see cref="SampleFit.Correlation"/> (<c>Mean Correlation</c>).</param>
    /// <param name="MinimumCorrelation">Smallest <see cref="SampleFit.Correlation"/> (<c>Minimum Correlation</c>).</param>
    public readonly record struct SampleFitSummary(
        double MedianRelativeL1Norm,
        double MaximumRelativeL1Norm,
        double MedianRelativeL2Norm,
        double MaximumRelativeL2Norm,
        double MeanKullbackLeiblerDivergence,
        double MaximumKullbackLeiblerDivergence,
        double MeanCosineDistance,
        double MaximumCosineDistance,
        double MeanCorrelation,
        double MinimumCorrelation)
    {
        /// <summary>The summary of no samples: every value is NaN.</summary>
        internal static SampleFitSummary Undefined { get; } = new(
            double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN);
    }

    /// <summary>
    /// The signatures and exposures of one candidate rank of <see cref="SelectRank"/> as SigProfilerExtractor reports
    /// them (<c>All_Solutions</c>). Signatures are in descending order of their mutations, the sum of their exposures;
    /// equal sums keep the order of the clusters, which the reference leaves to an unstable sort.
    /// </summary>
    /// <param name="Rank">The candidate rank k.</param>
    /// <param name="Signatures">
    /// The k consensus signatures, each the mean of the replicate signatures of its cluster; the channel weights sum to 1.
    /// </param>
    /// <param name="Exposures">
    /// Mutations per signature and sample (<c>Exposures[signature][j]</c>, sample
    /// <see cref="RankSelectionResult.SampleIndices"/><c>[j]</c>) of the original matrix: non-negative least squares,
    /// scaled to the sample total and rounded to whole numbers; the largest exposure takes up the rounding difference, so
    /// that every column sums to the rounded sample total. With few mutations spread over many signatures that
    /// difference can make it negative, as in the reference.
    /// </param>
    /// <param name="SignatureStabilities">
    /// Mean silhouette width (cosine distance) of the cluster of each signature, rounded to 3 decimals.
    /// </param>
    /// <param name="SampleRelativeL2Errors">
    /// 100·‖v − S·e‖₂/‖v‖₂ of each sample (SigProfilerExtractor <c>L2_Norm_%</c>), the values the rank choice compares.
    /// </param>
    public sealed record RankSolution(
        int Rank,
        IReadOnlyList<IReadOnlyList<double>> Signatures,
        IReadOnlyList<IReadOnlyList<double>> Exposures,
        IReadOnlyList<double> SignatureStabilities,
        IReadOnlyList<double> SampleRelativeL2Errors)
    {
        /// <summary>
        /// Standard error of every value of <see cref="Signatures"/>: the sample standard deviation of the replicate
        /// signatures of the cluster divided by √runs (SigProfilerExtractor <c>*_Signatures_SEM_Error.txt</c>, which prints 3
        /// significant digits). NaN with one replicate.
        /// </summary>
        public IReadOnlyList<IReadOnlyList<double>> SignatureStandardErrors { get; init; } = [];

        /// <summary>
        /// Standard error over the replicates of the mutations per signature and sample (SigProfilerExtractor
        /// <c>*_NMF_Activities_SEM_Error.txt</c>), arranged like <see cref="Exposures"/>. It describes the activities of the
        /// replicate factorisations, scaled to the sample totals of their replicate and rounded to whole numbers; the
        /// <see cref="Exposures"/> themselves come from the refit of the original samples. NaN with one replicate.
        /// </summary>
        public IReadOnlyList<IReadOnlyList<double>> ExposureStandardErrors { get; init; } = [];

        /// <summary>
        /// The fit of every replicate, in replicate order (SigProfilerExtractor <c>*_NMF_Convergence_Information.txt</c>).
        /// </summary>
        public IReadOnlyList<ReplicateFit> Replicates { get; init; } = [];

        /// <summary>
        /// How well <see cref="Signatures"/> and <see cref="Exposures"/> describe each original sample, in the order of
        /// <see cref="RankSelectionResult.SampleIndices"/> (SigProfilerExtractor <c>*_Samples_stats.txt</c>).
        /// </summary>
        public IReadOnlyList<SampleFit> SampleFits { get; init; } = [];
    }

    /// <summary>
    /// How well signatures S and exposures e describe one sample v of <see cref="SelectRank"/>: one row of
    /// <c>*_Samples_stats.txt</c> of SigProfilerExtractor (<c>calculate_similarities</c>), with its roundings: 3 decimals, 5 for
    /// the divergence.
    /// </summary>
    /// <param name="TotalMutations">Σv, not rounded.</param>
    /// <param name="CosineSimilarity">Cosine similarity of v and S·e; 0 when S·e is zero.</param>
    /// <param name="L1Norm">‖v − S·e‖₁.</param>
    /// <param name="RelativeL1Norm">100·‖v − S·e‖₁/‖v‖₁.</param>
    /// <param name="L2Norm">‖v − S·e‖₂.</param>
    /// <param name="RelativeL2Norm">100·‖v − S·e‖₂/‖v‖₂, the same as <see cref="RankSolution.SampleRelativeL2Errors"/>.</param>
    /// <param name="KullbackLeiblerDivergence">
    /// Σ p·ln(p/q) in nats, where p and q are v and S·e scaled to sum 1; 1000 in place of an infinite value (S·e is zero in a
    /// channel with mutations, or negative in any), NaN when S·e is zero in all channels.
    /// </param>
    /// <param name="Correlation">
    /// Pearson correlation of v and S·e over the channels; NaN when one of them is constant.
    /// </param>
    public readonly record struct SampleFit(
        double TotalMutations,
        double CosineSimilarity,
        double L1Norm,
        double RelativeL1Norm,
        double L2Norm,
        double RelativeL2Norm,
        double KullbackLeiblerDivergence,
        double Correlation);

    /// <summary>
    /// How well one NMF replicate of <see cref="SelectRank"/> fits the matrix it was given (resampled, floored, normalised):
    /// one row of <c>*_NMF_Convergence_Information.txt</c> of SigProfilerExtractor. The first six values are means over the
    /// samples, of values rounded per sample as in <c>calculate_similarities</c>, that leave out the samples for which a value is
    /// undefined (NaN when it is undefined for all). The file rounds them again, to 3 decimals.
    /// </summary>
    /// <param name="L1Norm">‖v′ − W·h‖₁.</param>
    /// <param name="RelativeL1Norm">100·‖v′ − W·h‖₁/‖v′‖₁.</param>
    /// <param name="L2Norm">‖v′ − W·h‖₂.</param>
    /// <param name="RelativeL2Norm">100·‖v′ − W·h‖₂/‖v′‖₂.</param>
    /// <param name="KullbackLeiblerDivergence">
    /// Σ p·ln(p/q) in nats, where p and q are v′ and W·h scaled to sum 1; 1000 in place of an infinite value.
    /// </param>
    /// <param name="Correlation">Pearson correlation of v′ and W·h over the channels.</param>
    /// <param name="ConvergenceIterations">
    /// Iterations after which the replicate met the tolerance; 0 when the iteration limit ended it, as in the reference. The
    /// stopping rule is that of this library, so the number is not comparable with the reference's.
    /// </param>
    public readonly record struct ReplicateFit(
        double L1Norm,
        double RelativeL1Norm,
        double L2Norm,
        double RelativeL2Norm,
        double KullbackLeiblerDivergence,
        double Correlation,
        int ConvergenceIterations);

    /// <summary>
    /// The result of automatic NMF rank selection over a candidate range (Islam et al. 2022,
    /// SigProfilerExtractor).
    /// </summary>
    /// <param name="SelectedRank">The chosen number of signatures (see <see cref="SelectRank"/>).</param>
    /// <param name="PerRank">Per-candidate-rank diagnostics, in ascending rank order.</param>
    public readonly record struct RankSelectionResult(
        int SelectedRank,
        IReadOnlyList<RankStability> PerRank)
    {
        /// <summary>The solution of every candidate rank, in the order of <see cref="PerRank"/>.</summary>
        public IReadOnlyList<RankSolution> Solutions { get; init; } = [];

        /// <summary>
        /// The column of the count matrix behind each sample of the solutions. Samples without mutations are left out of
        /// the analysis, so their columns do not occur.
        /// </summary>
        public IReadOnlyList<int> SampleIndices { get; init; } = [];

        /// <summary>
        /// The labels of the channels in the order of the signature vectors in <see cref="Solutions"/> when the catalogs had labels, otherwise empty.
        /// </summary>
        public IReadOnlyList<string> Channels { get; init; } = [];

        /// <summary>
        /// The signatures of <see cref="GetSelectedSolution"/> with their channel labels, named as by <see cref="NameDeNovoSignatures"/>.
        /// </summary>
        /// <exception cref="InvalidOperationException">There are no <see cref="Channels"/>, or no solution of the selected rank.</exception>
        public IReadOnlyList<LabelledSignatureColumn> GetLabelledSignatures() => LabelSignatures(GetSelectedSolution().Signatures, Channels);

        /// <summary>The signatures and exposures of <see cref="SelectedRank"/>.</summary>
        /// <exception cref="InvalidOperationException"><see cref="Solutions"/> has no entry for the selected rank.</exception>
        public RankSolution GetSelectedSolution()
        {
            int rank = SelectedRank;
            return Solutions.First(solution => solution.Rank == rank);
        }
    }

    /// <summary>Default minimum of (average + minimum stability) of a stable solution (SigProfilerExtractor <c>combined_stability</c>).</summary>
    public const double DefaultCombinedStabilityThreshold = 1.0;

    /// <summary>Significance level of the rank-sum test in the rank choice (SigProfilerExtractor, genome data).</summary>
    private const double RankSumSignificance = 0.05;

    /// <summary>The same for exome data: any p-value below 1 counts, so that the medians alone decide.</summary>
    private const double ExomeRankSumSignificance = 1.0;

    /// <summary>Random restarts of the partition clustering (SigProfilerExtractor <c>cluster_converge_outerloop</c>).</summary>
    private const int PartitionClusteringRestarts = 50;

    /// <summary>Maximum re-clusterings per restart (SigProfilerExtractor <c>cluster_converge_innerloop</c>).</summary>
    private const int PartitionClusteringMaxUpdates = 10;

    /// <summary>Floor applied to every replicate-matrix cell (SigProfilerExtractor <c>prepare_replicate</c>).</summary>
    private const double ReplicateCellFloor = 1e-4;

    /// <summary>
    /// Automatically selects the number of de-novo signatures (NMF rank) for a mutation-count matrix with the
    /// SigProfilerExtractor model-selection procedure (Islam et al. 2022; <c>pnmf</c>,
    /// <c>cluster_converge_outerloop</c>, <c>stabVsRError</c>) and returns the signatures and exposures of every
    /// candidate rank. Samples without mutations are left out first. For each candidate rank k:
    /// <list type="number">
    /// <item><paramref name="runs"/> replicates: multinomial bootstrap of every sample (if
    /// <paramref name="resample"/>), cells floored at 1e-4, <paramref name="normalization"/>, then NMF.</item>
    /// <item>The runs × k signatures are partitioned into k clusters (one signature per replicate and cluster,
    /// Hungarian assignment on cosine distance to the centroids; best of 50 random restarts). Stability is the
    /// silhouette width; the consensus signatures are the cluster means.</item>
    /// <item>Every original sample is refitted to the consensus signatures by NNLS, which gives the exposures and its
    /// relative L2 error.</item>
    /// </list>
    /// A rank is stable when, on values rounded to 2 decimals, average stability ≥
    /// <paramref name="stabilityThreshold"/>, minimum stability ≥ <paramref name="minStability"/> and their sum ≥
    /// <paramref name="combinedStability"/>. Starting at the largest stable rank, the walk moves to smaller ranks
    /// of at least equal average stability while their per-sample errors are not significantly worse (Wilcoxon
    /// rank-sum p &lt; 0.05 and higher median) than those of the largest stable rank; the last rank before such a
    /// worsening is selected. As in the reference, reaching the smallest rank itself selects the rank
    /// above it. If no rank is stable, the smallest rank is returned. The cophenetic correlation of the
    /// consensus matrix (Brunet et al. 2004) is reported as a diagnostic; use <paramref name="resample"/> =
    /// <c>false</c> and <see cref="NmfMatrixNormalization.None"/> for Brunet's restarts-only consensus.
    /// </summary>
    /// <param name="countMatrix">
    /// Mutation-count matrix V (channels × samples); rows are channels. At least one sample must have mutations.
    /// </param>
    /// <param name="minRank">
    /// Smallest candidate rank (≥ 1). Both rank limits are lowered to the number of samples with mutations when they
    /// exceed it, as in SigProfilerExtractor; <see cref="RankSelectionResult.PerRank"/> shows the ranks evaluated.
    /// </param>
    /// <param name="maxRank">Largest candidate rank (≥ <paramref name="minRank"/>, ≤ channel count).</param>
    /// <param name="objective">NMF objective for the per-run extractions.</param>
    /// <param name="runs">NMF replicates per candidate rank (≥ 2 unless rank 1 is the only one evaluated).</param>
    /// <param name="stabilityThreshold">Minimum average signature stability (default 0.80).</param>
    /// <param name="minStability">Minimum per-signature stability (default 0.20).</param>
    /// <param name="maxIterations">Maximum multiplicative-update iterations per run (&gt; 0).</param>
    /// <param name="tolerance">Relative-improvement convergence tolerance (≥ 0).</param>
    /// <param name="seed">Base RNG seed; all random streams are derived from it deterministically.</param>
    /// <param name="resample">Bootstrap each replicate (SigProfilerExtractor default <c>true</c>).</param>
    /// <param name="combinedStability">Minimum average + minimum stability (default 1.0).</param>
    /// <param name="normalization">Replicate-matrix normalisation (default: the GMM cutoff).</param>
    /// <param name="stream">
    /// Random stream of the resampling and of the NMF and clustering starts. <see cref="RandomStream.NumPyPcg64Dxsm"/>
    /// gives the resampled catalogs and starting factors that SigProfilerExtractor 1.6.1 draws for the root seed
    /// <paramref name="seed"/> (<c>Seeds.txt</c>) and the same rank range and replicate count. The GMM cutoff uses the
    /// reference's random state for the seed whatever the stream.
    /// </param>
    /// <param name="manualCutoff">
    /// A positive number of mutations to which larger samples are scaled down, in place of <paramref name="normalization"/>
    /// (SigProfilerExtractor <c>matrix_normalization=5000</c>).
    /// </param>
    /// <param name="exome">
    /// The samples are exomes (SigProfilerExtractor <c>exome=True</c>): the walk stops at a smaller rank whose median error is
    /// higher unless the rank-sum p-value is 1, instead of below 0.05.
    /// </param>
    /// <param name="allowStabilityDrop">
    /// The walk visits every stable rank below the largest one, also those with a lower average stability
    /// (SigProfilerExtractor <c>allow_stability_drop=True</c>).
    /// </param>
    /// <param name="initialization">
    /// Start values of W and H in every replicate (SigProfilerExtractor <c>nmf_init</c>). Without <paramref name="resample"/> all
    /// replicates of a start without random numbers are the same, so that every rank has stability 1.
    /// </param>
    /// <param name="clusteringDistance">
    /// Distance between signatures in the clustering and the stabilities (SigProfilerExtractor <c>clustering_distance</c>).
    /// </param>
    /// <returns>The selected rank plus the diagnostics and the solution of every rank.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="countMatrix"/> or a row is null.</exception>
    /// <exception cref="ArgumentException">
    /// Invalid matrix, or one without any mutation; a sample total below 1 with <see cref="NmfMatrixNormalization.Log2"/>;
    /// minRank &lt; 1; maxRank &lt; minRank; maxRank &gt; channel count; runs &lt; 1, or runs &lt; 2 with a rank above 1
    /// (stability is undefined); bad iteration / tolerance; a stability threshold outside [0, 1]; combinedStability
    /// outside [0, 2]; or both <paramref name="manualCutoff"/> and another <paramref name="normalization"/> than the default.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// <paramref name="stream"/>, <paramref name="normalization"/>, <paramref name="initialization"/> or
    /// <paramref name="clusteringDistance"/> is undefined, <paramref name="manualCutoff"/> is not positive, or
    /// <paramref name="seed"/> is negative with a NumPy stream.
    /// </exception>
    public static RankSelectionResult SelectRank(
        IReadOnlyList<IReadOnlyList<double>> countMatrix,
        int minRank,
        int maxRank,
        NmfObjective objective = NmfObjective.KullbackLeibler,
        int runs = DefaultRankSelectionRuns,
        double stabilityThreshold = DefaultRankStabilityThreshold,
        double minStability = DefaultMinSignatureStability,
        int maxIterations = DefaultNmfMaxIterations,
        double tolerance = DefaultNmfTolerance,
        int seed = DefaultNmfSeed,
        bool resample = true,
        double combinedStability = DefaultCombinedStabilityThreshold,
        NmfMatrixNormalization normalization = NmfMatrixNormalization.GaussianMixture,
        RandomStream stream = RandomStream.DotNet,
        long? manualCutoff = null,
        bool exome = false,
        bool allowStabilityDrop = false,
        NmfInitialization initialization = NmfInitialization.Random,
        SignatureDistance clusteringDistance = SignatureDistance.Cosine)
    {
        double[][] v = ValidateCountMatrix(countMatrix, out int channelCount, out _);

        if (minRank < 1)
        {
            throw new ArgumentException($"minRank must be ≥ 1 (got {minRank}).", nameof(minRank));
        }

        if (maxRank < minRank)
        {
            throw new ArgumentException(
                $"maxRank ({maxRank}) must be ≥ minRank ({minRank}).", nameof(maxRank));
        }

        if (maxRank > channelCount)
        {
            throw new ArgumentException(
                $"maxRank ({maxRank}) cannot exceed the channel count ({channelCount}).", nameof(maxRank));
        }

        if (!(stabilityThreshold >= 0.0 && stabilityThreshold <= 1.0))
        {
            throw new ArgumentException(
                $"stabilityThreshold must be in [0, 1] (got {stabilityThreshold}).", nameof(stabilityThreshold));
        }

        if (!(minStability >= 0.0 && minStability <= 1.0))
        {
            throw new ArgumentException(
                $"minStability must be in [0, 1] (got {minStability}).", nameof(minStability));
        }

        if (!(combinedStability >= 0.0 && combinedStability <= 2.0))
        {
            throw new ArgumentException(
                $"combinedStability must be in [0, 2] (got {combinedStability}).", nameof(combinedStability));
        }

        ValidateRankAndStop(minRank, channelCount, maxIterations, tolerance);
        ValidateNormalization(normalization, manualCutoff);
        RequireDefined(initialization, nameof(initialization));
        RequireDefined(clusteringDistance, nameof(clusteringDistance));

        return SelectRank(
            v, minRank, maxRank, runs,
            new StabilityThresholds(stabilityThreshold, minStability, combinedStability, exome, allowStabilityDrop),
            seed, stream, resample, normalization, manualCutoff,
            (replicate, rank, _, uniform) =>
            {
                var factors = RunNmf(
                    replicate, rank, objective, maxIterations, tolerance, uniform, initialization, channelCount, replicate[0].Length);
                return (factors.W, factors.H, factors.FinalObjective, factors.Converged ? factors.Iterations : 0);
            },
            clusteringDistance);
    }

    /// <summary>
    /// One NMF replicate of <see cref="SelectRank"/>: W (channels × rank, columns summing to 1), H (rank × samples), the
    /// final objective and <see cref="ReplicateFit.ConvergenceIterations"/>, from a replicate matrix and the uniforms of its
    /// random start.
    /// </summary>
    internal delegate (double[][] W, double[][] H, double Objective, int ConvergenceIterations) ReplicateFactorization(
        double[][] replicate, int rank, int run, Func<double> uniform);

    /// <summary>
    /// What makes a rank stable (minimum average stability, minimum stability of a signature, minimum of their sum) and the two
    /// switches of the walk over the stable ranks.
    /// </summary>
    internal readonly record struct StabilityThresholds(
        double Average, double Minimum, double Combined, bool Exome = false, bool AllowStabilityDrop = false);

    /// <summary>
    /// The matrix_normalization check of SigProfilerExtractor (<c>check_matrix_normalization</c>): a known method or a
    /// positive whole number.
    /// </summary>
    private static void ValidateNormalization(NmfMatrixNormalization normalization, long? manualCutoff)
    {
        RequireDefined(normalization, nameof(normalization));

        if (manualCutoff <= 0)
        {
            throw new ArgumentOutOfRangeException(nameof(manualCutoff), manualCutoff, "The cutoff must be a positive number.");
        }

        if (manualCutoff is not null && normalization != NmfMatrixNormalization.GaussianMixture)
        {
            throw new ArgumentException(
                $"manualCutoff replaces the normalisation and cannot be combined with {normalization}.", nameof(manualCutoff));
        }
    }

    /// <summary>
    /// <see cref="SelectRank(IReadOnlyList{IReadOnlyList{double}}, int, int, NmfObjective, int, double, double, int, double, int, bool, double, NmfMatrixNormalization, RandomStream, long?, bool, bool, NmfInitialization, SignatureDistance)"/>
    /// on a validated matrix and with the factorisation of the replicates supplied by the caller.
    /// </summary>
    internal static RankSelectionResult SelectRank(
        double[][] countMatrix, int minRank, int maxRank, int runs, StabilityThresholds thresholds, int seed,
        RandomStream stream, bool resample, NmfMatrixNormalization normalization, long? manualCutoff,
        ReplicateFactorization factorize, SignatureDistance clusteringDistance = SignatureDistance.Cosine)
    {
        // Samples without mutations are removed from the input (sigpro.py check_input_samples).
        int[] sampleIndices = Enumerable.Range(0, countMatrix[0].Length)
            .Where(s => Array.Exists(countMatrix, row => row[s] > 0.0))
            .ToArray();
        int samples = sampleIndices.Length;
        if (samples == 0)
        {
            throw new ArgumentException("The count matrix must have at least one sample with mutations.", nameof(countMatrix));
        }

        double[][] v = countMatrix.Select(row => sampleIndices.Select(s => row[s]).ToArray()).ToArray();
        if (normalization == NmfMatrixNormalization.Log2)
        {
            // log2 of a total below 1 is negative; NMF needs a non-negative matrix.
            int small = Array.FindIndex(sampleIndices, s => countMatrix.Sum(row => row[s]) < 1.0);
            if (small >= 0)
            {
                throw new ArgumentException(
                    $"Log2 normalisation requires a total of at least 1 in every sample (sample {sampleIndices[small]}).",
                    nameof(countMatrix));
            }
        }

        // The rank range ends at the number of samples (sigpro.py startProcess, endProcess).
        minRank = Math.Min(minRank, samples);
        maxRank = Math.Min(maxRank, samples);
        if (runs < 1 || (runs < 2 && maxRank > 1))
        {
            throw new ArgumentException(
                $"runs must be ≥ 2 to measure signature stability, or ≥ 1 when only rank 1 is evaluated (got {runs}).",
                nameof(runs));
        }

        // Replicate r uses the same matrix at every rank (SigProfilerExtractor gives every rank the same noise seed per
        // replicate).
        var streams = new NmfRandomStreams(seed, stream, minRank, maxRank);
        double cutoff = manualCutoff ?? normalization switch
        {
            NmfMatrixNormalization.GaussianMixture => GaussianMixtureCutoff(
                v, v.Length, samples, streams.GaussianMixtureState),
            NmfMatrixNormalization.HundredTimesChannels => 100.0 * v.Length,
            _ => double.PositiveInfinity,
        };
        (double[][] Matrix, double[] Totals)[] replicates = Enumerable.Range(0, runs)
            .Select(r => PrepareReplicate(v, resample ? streams.Noise(r) : null, normalization, cutoff, v.Length, samples))
            .ToArray();

        var perRank = new List<RankStability>(maxRank - minRank + 1);
        var solutions = new List<RankSolution>(perRank.Capacity);
        var sampleErrors = new List<double[]>(perRank.Capacity);
        for (int k = minRank; k <= maxRank; k++)
        {
            ReplicateFactors factors = FactorizeReplicates(replicates, k, streams, factorize);
            (double[][] centroids, double[] silhouettes, int[] cluster) = PartitionSignatures(
                factors.Signatures, k, runs, v.Length, streams, clusteringDistance);
            double[][] refitted = RefitSamples(centroids, v);

            // sigpro.py orders the signatures by their mutations before it derives anything from them.
            int[] order = Enumerable.Range(0, k).OrderByDescending(a => refitted[a].Sum()).ToArray();
            double[][] signatures = order.Select(a => centroids[a]).ToArray();
            double[][] exposures = order.Select(a => refitted[a]).ToArray();
            double[] stability = order.Select(a => Math.Round(silhouettes[a], 3)).ToArray();

            (SampleFit[] fits, double matrixError) = MeasureSolution(signatures, exposures, v);
            double[] errors = fits.Select(fit => fit.RelativeL2Norm).ToArray();
            sampleErrors.Add(errors);
            double[][] signatureErrors = ClusterStandardErrors(factors.Signatures, cluster, k);
            double[][] exposureErrors = ClusterStandardErrors(factors.Activities, cluster, k);
            solutions.Add(new RankSolution(k, signatures, exposures, stability, errors)
            {
                SignatureStandardErrors = order.Select(a => signatureErrors[a]).ToArray(),
                ExposureStandardErrors = order.Select(a => exposureErrors[a]).ToArray(),
                Replicates = factors.Fits,
                SampleFits = fits,
            });
            perRank.Add(new RankStability(
                k,
                factors.Cophenetic,
                NumPyReductions.Mean(stability),
                stability.Min(),
                factors.MeanObjective,
                StatisticsHelper.Median(errors),
                RelativeFrobeniusError: matrixError)
            {
                SampleFits = Summarize(fits),
            });
        }

        int selected = ChooseRank(
            perRank, sampleErrors, thresholds.Average, thresholds.Minimum, thresholds.Combined, thresholds.Exome,
            thresholds.AllowStabilityDrop);
        return new RankSelectionResult(selected, perRank) { Solutions = solutions, SampleIndices = sampleIndices };
    }

    /// <summary>
    /// The factors of all replicates at one rank: the runs × k signatures and their activities (whole numbers of mutations per
    /// sample), replicate by replicate, the fit of every replicate, the cophenetic correlation of the consensus matrix and
    /// the mean final objective.
    /// </summary>
    private sealed record ReplicateFactors(
        double[][] Signatures, double[][] Activities, ReplicateFit[] Fits, double Cophenetic, double MeanObjective);

    /// <summary>Factorises every replicate at rank k.</summary>
    private static ReplicateFactors FactorizeReplicates(
        (double[][] Matrix, double[] Totals)[] replicates, int k, NmfRandomStreams streams, ReplicateFactorization factorize)
    {
        int runs = replicates.Length;
        int samples = replicates[0].Totals.Length;
        var signatures = new List<double[]>(runs * k);
        var activities = new List<double[]>(runs * k);
        var fits = new ReplicateFit[runs];
        double[][] consensus = Enumerable.Range(0, samples).Select(_ => new double[samples]).ToArray();
        double objectiveSum = 0.0;
        for (int r = 0; r < runs; r++)
        {
            (double[][] matrix, double[] totals) = replicates[r];
            (double[][] w, double[][] h, double objective, int iterations) = factorize(matrix, k, r, streams.Factors(k, r));
            objectiveSum += objective;
            fits[r] = MeasureReplicate(w, h, matrix, iterations);
            activities.AddRange(ScaleToTotals(h, totals));
            for (int a = 0; a < k; a++)
            {
                signatures.Add(w.Select(row => row[a]).ToArray());
            }

            // Connectivity: samples assigned to the same metagene (argmax over H column) are connected.
            int[] assignment = AssignSamplesToClusters(h, k, samples);
            for (int i = 0; i < samples; i++)
            {
                for (int j = 0; j < samples; j++)
                {
                    if (assignment[i] == assignment[j])
                    {
                        consensus[i][j] += 1.0;
                    }
                }
            }
        }

        // Consensus matrix = average connectivity over runs (Brunet 2004).
        foreach (double[] row in consensus)
        {
            for (int j = 0; j < samples; j++)
            {
                row[j] /= runs;
            }
        }

        return new ReplicateFactors(
            signatures.ToArray(), activities.ToArray(), fits, CopheneticCorrelation(consensus, samples), objectiveSum / runs);
    }

    /// <summary>
    /// Undoes the normalisation of a replicate (SigProfilerExtractor <c>denormalize_samples</c>): every sample of H is scaled to
    /// the mutations it had before, and rounded to whole numbers.
    /// </summary>
    private static double[][] ScaleToTotals(double[][] h, double[] totals)
    {
        double[] sums = totals.Select((_, s) => h.Sum(row => row[s])).ToArray();
        return h.Select(row => row.Select((x, s) => Math.Round(x / sums[s] * totals[s])).ToArray()).ToArray();
    }

    /// <summary>
    /// The diagnostics of one replicate (SigProfilerExtractor <c>replicate_diagnostics</c>): the means over the samples of
    /// <c>calculate_similarities</c> between the matrix the NMF was given and W·H.
    /// </summary>
    internal static ReplicateFit MeasureReplicate(double[][] w, double[][] h, double[][] v, int convergenceIterations)
    {
        int samples = v[0].Length;
        double[][] product = MultiplyWh(w, h, v.Length, h.Length, samples);
        SampleFit[] fits = Enumerable.Range(0, samples)
            .Select(s => MeasureSample(v.Select(row => row[s]).ToArray(), product.Select(row => row[s]).ToArray()))
            .ToArray();
        double Mean(Func<SampleFit, double> measure) => MeanOfDefined(fits.Select(measure));
        return new ReplicateFit(
            Mean(fit => fit.L1Norm), Mean(fit => fit.RelativeL1Norm), Mean(fit => fit.L2Norm), Mean(fit => fit.RelativeL2Norm),
            Mean(fit => fit.KullbackLeiblerDivergence), Mean(fit => fit.Correlation), convergenceIterations);
    }

    /// <summary>One row of SigProfilerExtractor <c>calculate_similarities</c>: a sample against its reconstruction.</summary>
    internal static SampleFit MeasureSample(double[] observed, double[] fitted)
    {
        double[] difference = observed.Zip(fitted, (x, y) => x - y).ToArray();
        double total = NumPyReductions.Sum(observed);
        double l1 = NumPyReductions.Sum(difference.Select(Math.Abs).ToArray()), l2 = Math.Sqrt(difference.Sum(x => x * x));
        double divergence = Math.Round(RelativeEntropy(observed, fitted), 5);
        return new SampleFit(
            total,
            Math.Round(CosineSimilarity(observed, fitted), 3),
            Math.Round(l1, 3), RoundedPercentage(l1, total),
            Math.Round(l2, 3), RoundedPercentage(l2, Math.Sqrt(observed.Sum(x => x * x))),
            double.IsPositiveInfinity(divergence) ? InfiniteDivergence : divergence,
            Math.Round(StatisticsHelper.PearsonCorrelation(observed, fitted), 3));
    }

    /// <summary>The columns that SigProfilerExtractor <c>stabVsRError</c> derives from the fit of the samples.</summary>
    internal static SampleFitSummary Summarize(IReadOnlyList<SampleFit> fits)
    {
        double[] Defined(Func<SampleFit, double> measure)
            => fits.Select(measure).Where(x => !double.IsNaN(x)).DefaultIfEmpty(double.NaN).ToArray();
        double Mean(Func<SampleFit, double> measure) => MeanOfDefined(fits.Select(measure));
        static double CosineDistance(SampleFit fit) => 1.0 - fit.CosineSimilarity;

        return new SampleFitSummary(
            Math.Round(StatisticsHelper.Median(Defined(fit => fit.RelativeL1Norm)), 2),
            Math.Round(Defined(fit => fit.RelativeL1Norm).Max(), 2),
            Math.Round(StatisticsHelper.Median(Defined(fit => fit.RelativeL2Norm)), 2),
            Math.Round(Defined(fit => fit.RelativeL2Norm).Max(), 2),
            Math.Round(Mean(fit => fit.KullbackLeiblerDivergence), 4),
            Math.Round(Defined(fit => fit.KullbackLeiblerDivergence).Max(), 4),
            Math.Round(Mean(CosineDistance), 3),
            Math.Round(Defined(CosineDistance).Max(), 3),
            Math.Round(Mean(fit => fit.Correlation), 3),
            Math.Round(Defined(fit => fit.Correlation).Min(), 3));
    }

    /// <summary>
    /// <c>mean</c> of a pandas column: undefined values are 0 in NumPy's sum and do not count; NaN when all are undefined.
    /// </summary>
    private static double MeanOfDefined(IEnumerable<double> column)
    {
        double[] values = column.ToArray();
        int defined = values.Count(x => !double.IsNaN(x));
        return NumPyReductions.Sum(values.Select(x => double.IsNaN(x) ? 0.0 : x).ToArray()) / defined;
    }

    /// <summary>What SigProfilerExtractor <c>calculate_similarities</c> writes in place of an infinite divergence.</summary>
    private const double InfiniteDivergence = 1000.0;

    /// <summary>
    /// Relative entropy Σ p·ln(p/q) of two vectors scaled to sum 1 (<c>scipy.stats.entropy(p, q)</c>): infinite when q is
    /// negative, or zero where p is positive (<c>scipy.special.rel_entr</c>).
    /// </summary>
    private static double RelativeEntropy(double[] observed, double[] fitted)
    {
        double observedTotal = observed.Sum(), fittedTotal = fitted.Sum(), sum = 0.0;
        for (int c = 0; c < observed.Length; c++)
        {
            double p = observed[c] / observedTotal, q = fitted[c] / fittedTotal;
            if (q < 0.0 || (q == 0.0 && p > 0.0))
            {
                sum += double.PositiveInfinity;
            }
            else if (p > 0.0 || double.IsNaN(q))
            {
                sum += p * Math.Log(p / q);
            }
        }

        return sum;
    }

    /// <summary>
    /// Error norm in percent of the norm of the data, with the two roundings to 3 decimals of SigProfilerExtractor
    /// <c>calculate_similarities</c>.
    /// </summary>
    private static double RoundedPercentage(double errorNorm, double norm)
        => Math.Round(Math.Round(errorNorm, 3) / norm * 100.0, 3);

    /// <summary>
    /// Standard error of every component over the members of each cluster (<c>scipy.stats.sem(…, ddof=1)</c> in
    /// SigProfilerExtractor <c>reclustering</c>); NaN for clusters of one member.
    /// </summary>
    private static double[][] ClusterStandardErrors(double[][] members, int[] cluster, int k)
        => Enumerable.Range(0, k).Select(c =>
        {
            double[][] own = members.Where((_, i) => cluster[i] == c).ToArray();
            return own[0].Select((_, n) => Math.Sqrt(StatisticsHelper.RSampleVariance(own.Select(x => x[n]).ToArray()))
                / Math.Sqrt(own.Length)).ToArray();
        }).ToArray();

    /// <summary>
    /// Default minimum acceptable per-signature stability for <see cref="SelectRank"/>. Source:
    /// SigProfilerExtractor requires "no individual signature having stability below 0.20" (Islam et al. 2022;
    /// default <c>min_stability=0.2</c>). Value = 0.20.
    /// </summary>
    public const double DefaultMinSignatureStability = 0.20;

    /// <summary>
    /// The random sources of one <see cref="SelectRank"/> call, each addressed by what it is used for, so that no draw
    /// depends on the order of the others. The .NET stream derives an integer seed per use. A NumPy stream derives a
    /// child of <c>SeedSequence(seed)</c> as SigProfilerExtractor 1.6.1 does (<c>sigpro.py</c>, <c>parallel_runs</c>,
    /// <c>parallel_clustering</c>): child 0 for the resampling (shared by all ranks), one child per rank for the
    /// factors, then one per rank for the clustering; replicates and restarts are grandchildren.
    /// </summary>
    internal sealed class NmfRandomStreams
    {
        private readonly int _seed;
        private readonly RandomStream _stream;
        private readonly int _minRank;
        private readonly int _rankCount;

        internal NmfRandomStreams(int seed, RandomStream stream, int minRank, int maxRank)
        {
            if (!Enum.IsDefined(stream))
            {
                throw new ArgumentOutOfRangeException(nameof(stream), stream, "Unrecognised random stream.");
            }

            if (stream != RandomStream.DotNet)
            {
                ArgumentOutOfRangeException.ThrowIfNegative(seed);
            }

            _seed = seed;
            _stream = stream;
            _minRank = minRank;
            _rankCount = maxRank - minRank + 1;
        }

        /// <summary>
        /// Random state of the Gaussian-mixture cutoff: <c>SeedSequence(seed).generate_state(1)[0]</c>. A negative
        /// seed, which NumPy does not accept, is taken as its unsigned 32-bit pattern.
        /// </summary>
        internal uint GaussianMixtureState => new NumPySeedSequence(unchecked((uint)_seed)).GenerateState(1)[0];

        /// <summary>Multinomial resampler of replicate <paramref name="run"/>, the same at every rank.</summary>
        internal CatalogResampler Noise(int run) => _stream == RandomStream.DotNet
            ? Resampler(BootstrapResampling.Multinomial, new Random(DerivedSeed(0, run)))
            : Resampler(BootstrapResampling.Multinomial, Child(0, run));

        /// <summary>Uniforms that fill W, then H, of replicate <paramref name="run"/> at rank <paramref name="k"/>.</summary>
        internal Func<double> Factors(int k, int run) => _stream == RandomStream.DotNet
            ? PositiveUniforms(new Random(DerivedSeed(k, run)))
            : Child(1 + k - _minRank, run).NextDouble;

        /// <summary>Random start centroids (k × channels) of one clustering restart at rank <paramref name="k"/>.</summary>
        internal double[][] Centroids(int k, int channels, int restart)
        {
            if (_stream == RandomStream.DotNet)
            {
                return InitializeNonNegativeFactor(PositiveUniforms(new Random(DerivedSeed(-k, restart))), k, channels);
            }

            // The reference draws a channels × k matrix.
            double[][] drawn = InitializeNonNegativeFactor(
                Child(1 + _rankCount + k - _minRank, restart).NextDouble, channels, k);
            return Enumerable.Range(0, k).Select(a => drawn.Select(row => row[a]).ToArray()).ToArray();
        }

        private NumPyRandom Child(int use, int index)
            => NumPyRandom.Create(_stream, new NumPySeedSequence(_seed, (uint)use, (uint)index));

        private int DerivedSeed(int use, int index)
        {
            unchecked
            {
                int hash = _seed;
                hash = (hash * 397) ^ use;
                hash = (hash * 397) ^ index;
                return hash;
            }
        }
    }

    /// <summary>
    /// Assigns each sample (column of H) to the cluster of its largest exposure (metagene), per Brunet et al.
    /// (2004): "Sample assignment is determined by its largest metagene expression value."
    /// </summary>
    private static int[] AssignSamplesToClusters(double[][] h, int k, int samples)
    {
        var assignment = new int[samples];
        for (int s = 0; s < samples; s++)
        {
            int best = 0;
            double bestValue = h[0][s];
            for (int a = 1; a < k; a++)
            {
                if (h[a][s] > bestValue)
                {
                    bestValue = h[a][s];
                    best = a;
                }
            }

            assignment[s] = best;
        }

        return assignment;
    }

    /// <summary>
    /// The cophenetic correlation coefficient of the consensus matrix (Brunet et al. 2004): the Pearson
    /// correlation between the sample distances induced by the consensus matrix (distance = 1 − consensus) and
    /// the cophenetic distances from average-linkage hierarchical clustering on those distances. When every
    /// pairwise distance is the same the correlation is 0/0: it is 1.0 for a perfect consensus (all distances 0,
    /// e.g. rank 1, or all 1) and NaN for a constant fractional distance (R <c>cor</c> returns NA there).
    /// </summary>
    internal static double CopheneticCorrelation(double[][] consensus, int samples)
    {
        if (samples < 2)
        {
            return 1.0;
        }

        // Distance induced by the consensus matrix: d = 1 − consensus (consensus is a similarity in [0, 1]).
        var distance = new double[samples][];
        for (int i = 0; i < samples; i++)
        {
            distance[i] = new double[samples];
            for (int j = 0; j < samples; j++)
            {
                distance[i][j] = 1.0 - consensus[i][j];
            }
        }

        double[][] cophenetic = AverageLinkageCopheneticDistances(distance, samples);

        // Strictly-upper-triangular pairs (i < j).
        var x = new double[samples * (samples - 1) / 2];
        var y = new double[x.Length];
        int n = 0;
        for (int i = 0; i < samples; i++)
        {
            for (int j = i + 1; j < samples; j++)
            {
                x[n] = distance[i][j];
                y[n] = cophenetic[i][j];
                n++;
            }
        }

        // Degenerate: a constant distance vector has zero variance (0/0). The canonical Pearson returns NaN there;
        // the perfect-consensus convention (Brunet 2004: 1.0) is applied here, outside the helper.
        if (StatisticsHelper.PopulationVariance(x) <= NmfEpsilon || StatisticsHelper.PopulationVariance(y) <= NmfEpsilon)
        {
            double meanX = x.Average();
            bool binary = meanX <= NmfEpsilon || meanX >= 1.0 - NmfEpsilon;
            return binary ? 1.0 : double.NaN;
        }

        return StatisticsHelper.PearsonCorrelation(x, y);
    }

    /// <summary>
    /// Cophenetic distance matrix of average-linkage (UPGMA) agglomerative clustering: the distance between two
    /// samples is the height at which their clusters merge. A line-by-line port of R's <c>hclust</c>
    /// (<c>stats/src/hclust.f</c>, F. Murtagh; <c>method = "average"</c>), the clustering behind the
    /// cophenetic coefficient of the R NMF package (<c>hclust(as.dist(1 − consensus), "average")</c>). It keeps
    /// the nearest-neighbour list and R's tie resolution (lowest index first), which matters because consensus
    /// distances are heavily tied.
    /// </summary>
    private static double[][] AverageLinkageCopheneticDistances(double[][] distance, int samples)
    {
        var diss = new double[samples][];
        for (int i = 0; i < samples; i++)
        {
            diss[i] = (double[])distance[i].Clone();
        }

        var members = new int[samples];
        var cluster = new List<int>[samples];
        var active = new bool[samples];
        var nearest = new int[samples];
        var nearestDistance = new double[samples];
        for (int i = 0; i < samples; i++)
        {
            members[i] = 1;
            cluster[i] = new List<int> { i };
            active[i] = true;
        }

        for (int i = 0; i < samples - 1; i++)
        {
            double minimum = double.PositiveInfinity;
            int best = i + 1;
            for (int j = i + 1; j < samples; j++)
            {
                if (minimum > diss[i][j])
                {
                    minimum = diss[i][j];
                    best = j;
                }
            }

            nearest[i] = best;
            nearestDistance[i] = minimum;
        }

        var cophenetic = new double[samples][];
        for (int i = 0; i < samples; i++)
        {
            cophenetic[i] = new double[samples];
        }

        for (int remaining = samples; remaining > 1; remaining--)
        {
            double least = double.PositiveInfinity;
            int im = 0, jm = 0;
            for (int i = 0; i < samples - 1; i++)
            {
                if (active[i] && nearestDistance[i] < least)
                {
                    least = nearestDistance[i];
                    im = i;
                    jm = nearest[i];
                }
            }

            int i2 = Math.Min(im, jm);
            int j2 = Math.Max(im, jm);
            foreach (int p in cluster[i2])
            {
                foreach (int q in cluster[j2])
                {
                    cophenetic[p][q] = least;
                    cophenetic[q][p] = least;
                }
            }

            active[j2] = false;
            double nextMinimum = double.PositiveInfinity;
            int nextNeighbour = 0;
            for (int k = 0; k < samples; k++)
            {
                if (!active[k] || k == i2)
                {
                    continue;
                }

                double updated = ((members[i2] * diss[i2][k]) + (members[j2] * diss[j2][k]))
                                 / (members[i2] + members[j2]);
                diss[i2][k] = updated;
                diss[k][i2] = updated;
                if (i2 < k)
                {
                    if (updated < nextMinimum)
                    {
                        nextMinimum = updated;
                        nextNeighbour = k;
                    }
                }
                else if (updated < nearestDistance[k])
                {
                    nearestDistance[k] = updated;
                    nearest[k] = i2;
                }
            }

            members[i2] += members[j2];
            cluster[i2].AddRange(cluster[j2]);
            nearestDistance[i2] = nextMinimum;
            nearest[i2] = nextNeighbour;

            for (int i = 0; i < samples - 1; i++)
            {
                if (active[i] && (nearest[i] == i2 || nearest[i] == j2))
                {
                    double minimum = double.PositiveInfinity;
                    int best = nearest[i];
                    for (int j = i + 1; j < samples; j++)
                    {
                        if (active[j] && diss[i][j] < minimum)
                        {
                            minimum = diss[i][j];
                            best = j;
                        }
                    }

                    nearest[i] = best;
                    nearestDistance[i] = minimum;
                }
            }
        }

        return cophenetic;
    }

    /// <summary>
    /// SigProfilerExtractor partition clustering of the replicate signatures (<c>reclustering</c> /
    /// <c>cluster_converge_outerloop</c>). <paramref name="signatures"/> holds runs × k signatures, replicate by
    /// replicate. From random centroids, each replicate's k signatures are assigned one-to-one to the centroids
    /// (Hungarian, <paramref name="metric"/>), the centroids become the cluster means, until the average silhouette stops
    /// changing (at most 10 updates); the restart with the highest average silhouette of 50 wins. Returns the
    /// centroids (consensus signatures), the mean silhouette of each cluster and the cluster of every signature.
    /// </summary>
    internal static (double[][] Centroids, double[] Stability, int[] Cluster) PartitionSignatures(
        double[][] signatures, int k, int runs, int channels, NmfRandomStreams streams, SignatureDistance metric = SignatureDistance.Cosine)
    {
        int total = signatures.Length;
        var distance = new double[total][];
        for (int i = 0; i < total; i++)
        {
            distance[i] = new double[total];
        }

        for (int i = 0; i < total; i++)
        {
            for (int j = i + 1; j < total; j++)
            {
                double d = Distance(signatures[i], signatures[j], metric);
                distance[i][j] = d;
                distance[j][i] = d;
            }
        }

        double[][] bestCentroids = Array.Empty<double[]>();
        double[] bestStability = Array.Empty<double>();
        int[] bestCluster = Array.Empty<int>();
        double bestAverage = double.NegativeInfinity;
        for (int restart = 0; restart < PartitionClusteringRestarts; restart++)
        {
            double[][] centroids = streams.Centroids(k, channels, restart);
            var cluster = new int[total];
            double[] stability;
            double average;
            double previous = 0.0;
            int update = 0;
            while (true)
            {
                for (int r = 0; r < runs; r++)
                {
                    var cost = new double[k][];
                    for (int c = 0; c < k; c++)
                    {
                        cost[c] = new double[k];
                        for (int a = 0; a < k; a++)
                        {
                            cost[c][a] = Distance(centroids[c], signatures[(r * k) + a], metric);
                        }
                    }

                    int[] assignment = SolveAssignment(cost);
                    for (int c = 0; c < k; c++)
                    {
                        cluster[(r * k) + assignment[c]] = c;
                    }
                }

                var next = new double[k][];
                for (int c = 0; c < k; c++)
                {
                    next[c] = new double[channels];
                }

                for (int i = 0; i < total; i++)
                {
                    for (int n = 0; n < channels; n++)
                    {
                        next[cluster[i]][n] += signatures[i][n] / runs;
                    }
                }

                centroids = next;
                stability = ClusterSilhouettes(distance, cluster, k, runs);
                average = stability.Average(); // every cluster holds `runs` members
                if (average == previous || update == PartitionClusteringMaxUpdates)
                {
                    break;
                }

                previous = average;
                update++;
            }

            if (average > bestAverage)
            {
                bestAverage = average;
                bestCentroids = centroids;
                bestStability = stability;
                bestCluster = cluster;
            }
        }

        return (bestCentroids, bestStability, bestCluster);
    }

    /// <summary>
    /// Distance of two signatures. The correlation with a constant signature is undefined and counts as 0; the reference
    /// (<c>scipy.spatial.distance.cdist</c>, NaN) stops there.
    /// </summary>
    private static double Distance(double[] a, double[] b, SignatureDistance metric)
    {
        if (metric == SignatureDistance.Cosine)
        {
            return 1.0 - CosineSimilarity(a, b);
        }

        double correlation = StatisticsHelper.PearsonCorrelation(a, b);
        return double.IsNaN(correlation) ? 1.0 : 1.0 - correlation;
    }

    /// <summary>
    /// Mean silhouette width (Rousseeuw 1987, s = (b − a)/max(a, b)) of each of the k clusters, every cluster
    /// having <paramref name="size"/> members. With a single cluster the silhouette is undefined and reported as
    /// 1.0 (SigProfilerExtractor <c>silhouette_stability</c> convention).
    /// </summary>
    internal static double[] ClusterSilhouettes(double[][] distance, int[] cluster, int k, int size)
    {
        var result = new double[k];
        if (k == 1)
        {
            result[0] = 1.0;
            return result;
        }

        var sums = new double[k];
        for (int i = 0; i < cluster.Length; i++)
        {
            Array.Clear(sums);
            for (int j = 0; j < cluster.Length; j++)
            {
                sums[cluster[j]] += distance[i][j]; // distance[i][i] = 0
            }

            int own = cluster[i];
            double a = sums[own] / (size - 1);
            double b = double.PositiveInfinity;
            for (int c = 0; c < k; c++)
            {
                if (c != own)
                {
                    b = Math.Min(b, sums[c] / size);
                }
            }

            double denominator = Math.Max(a, b);
            result[own] += (denominator > 0.0 ? (b - a) / denominator : 0.0) / size;
        }

        return result;
    }

    /// <summary>
    /// Minimum-cost assignment of the rows to the columns of a cost matrix, a port of
    /// <c>scipy.optimize.linear_sum_assignment</c> (<c>rectangular_lsap.cpp</c>: shortest augmenting paths, Crouse 2016,
    /// IEEE Trans Aerosp Electron Syst 52:1679) with its choice among equal costs. Returns the column of each row, −1 for the
    /// rows left over when there are more rows than columns.
    /// </summary>
    internal static int[] SolveAssignment(double[][] cost)
    {
        int rows = cost.Length, columns = cost[0].Length;
        if (rows > columns)
        {
            double[][] transposed = Enumerable.Range(0, columns).Select(j => cost.Select(row => row[j]).ToArray()).ToArray();
            int[] rowOfColumn = SolveAssignment(transposed);
            return Enumerable.Range(0, rows).Select(i => Array.IndexOf(rowOfColumn, i)).ToArray();
        }

        var u = new double[rows];
        var v = new double[columns];
        int[] col4row = Enumerable.Repeat(-1, rows).ToArray(), row4col = Enumerable.Repeat(-1, columns).ToArray();
        var path = new int[columns];
        var shortest = new double[columns];
        var visited = new List<(int Row, int Column)>(rows); // the rows of the tree and the column each one was entered for
        for (int current = 0; current < rows; current++)
        {
            // Reverse order, and a preference for free columns: a constant matrix gives the identity.
            List<int> remaining = Enumerable.Range(0, columns).Reverse().ToList();
            Array.Fill(shortest, double.PositiveInfinity);
            visited.Clear();
            double minimum = 0.0;
            int i = current, sink = -1;
            while (sink == -1)
            {
                int index = -1;
                double lowest = double.PositiveInfinity;
                for (int position = 0; position < remaining.Count; position++)
                {
                    int j = remaining[position];
                    double reduced = minimum + cost[i][j] - u[i] - v[j];
                    if (reduced < shortest[j])
                    {
                        path[j] = i;
                        shortest[j] = reduced;
                    }

                    if (shortest[j] < lowest || (shortest[j] == lowest && row4col[j] == -1))
                    {
                        lowest = shortest[j];
                        index = position;
                    }
                }

                minimum = lowest;
                int nearest = remaining[index];
                visited.Add((i, nearest));
                i = row4col[nearest];
                sink = i == -1 ? nearest : -1;
                remaining[index] = remaining[^1];
                remaining.RemoveAt(remaining.Count - 1);
            }

            u[current] += minimum;
            foreach ((int row, int column) in visited)
            {
                if (row != current)
                {
                    u[row] += minimum - shortest[col4row[row]];
                }

                v[column] -= minimum - shortest[column];
            }

            int assigned;
            do
            {
                assigned = path[sink];
                row4col[sink] = assigned;
                (col4row[assigned], sink) = (sink, col4row[assigned]);
            }
            while (assigned != current);
        }

        return col4row;
    }

    /// <summary>
    /// Builds one replicate matrix (SigProfilerExtractor <c>prepare_replicate</c>): multinomial bootstrap of each
    /// sample when <paramref name="resampler"/> is given (<c>BootstrapCancerGenomes</c>), cells floored at 1e-4, then
    /// the sample-wise normalisation (<c>normalize_samples</c>). Also returns the sample totals before the normalisation.
    /// </summary>
    internal static (double[][] Matrix, double[] Totals) PrepareReplicate(
        double[][] v, CatalogResampler? resampler, NmfMatrixNormalization normalization, double cutoff, int channels, int samples)
    {
        var result = new double[channels][];
        for (int c = 0; c < channels; c++)
        {
            result[c] = new double[samples];
        }

        var totals = new double[samples];
        var column = new double[channels];
        var drawn = new double[channels];
        for (int s = 0; s < samples; s++)
        {
            for (int c = 0; c < channels; c++)
            {
                column[c] = v[c][s];
            }

            if (resampler is not null)
            {
                resampler(column, (long)column.Sum(), drawn);
            }
            else
            {
                column.CopyTo(drawn, 0);
            }

            for (int c = 0; c < channels; c++)
            {
                drawn[c] = Math.Max(drawn[c], ReplicateCellFloor);
            }

            // Order of additions, and below of the operations, of the reference: the cells are the same to the last bit.
            double total = NumPyReductions.Sum(drawn);
            totals[s] = total;
            double target = normalization == NmfMatrixNormalization.Log2 ? Math.Log2(total) : cutoff;
            bool scaled = normalization == NmfMatrixNormalization.Log2 || total > cutoff;
            for (int c = 0; c < channels; c++)
            {
                result[c][s] = scaled ? drawn[c] / total * target : drawn[c];
            }
        }

        return (result, totals);
    }

    /// <summary>
    /// Refits every sample of the original matrix to the consensus signatures (SigProfilerAssignment
    /// <c>fit_signatures_pool</c>): NNLS exposures scaled to the sample total and rounded to integers, the largest one
    /// taking up the difference to the rounded total. Returns signatures × samples.
    /// </summary>
    internal static double[][] RefitSamples(double[][] signatures, double[][] v)
    {
        int samples = v[0].Length;
        double[][] refitted = signatures.Select(_ => new double[samples]).ToArray();
        for (int s = 0; s < samples; s++)
        {
            double[] observed = v.Select(row => row[s]).ToArray();
            double[] exposures = FitSignatures(observed, signatures).Exposures.ToArray();
            if (exposures.Sum() > 0.0)
            {
                exposures = ScaleToWholeNumbers(exposures, observed);
            }

            for (int a = 0; a < refitted.Length; a++)
            {
                refitted[a][s] = exposures[a];
            }
        }

        return refitted;
    }

    /// <summary>Fitted weights, not all 0, scaled to the sum of the sample.</summary>
    private static double[] ScaleToTotal(double[] weights, double[] observed)
    {
        double fitted = weights.Sum(), total = observed.Sum();
        return weights.Select(x => x / fitted * total).ToArray();
    }

    /// <summary>
    /// The same in whole numbers: the largest one takes up the difference to the rounded sum of the sample, and can become
    /// negative that way.
    /// </summary>
    private static double[] ScaleToWholeNumbers(double[] weights, double[] observed)
    {
        double[] scaled = ScaleToTotal(weights, observed);
        double[] rounded = scaled.Select(x => Math.Round(x)).ToArray();
        rounded[Array.IndexOf(scaled, scaled.Max())] += Math.Round(NumPyReductions.Sum(observed)) - rounded.Sum();
        return rounded;
    }

    /// <summary>
    /// The fit of V ≈ signatures · exposures: every sample (SigProfilerExtractor <c>calculate_similarities</c>) and the relative
    /// Frobenius error of the whole matrix in percent. No sample may be without mutations.
    /// </summary>
    internal static (SampleFit[] Samples, double Matrix) MeasureSolution(double[][] signatures, double[][] exposures, double[][] v)
    {
        var fits = new SampleFit[v[0].Length];
        double residualSum = 0.0, normSum = 0.0;
        for (int s = 0; s < fits.Length; s++)
        {
            double[] observed = v.Select(row => row[s]).ToArray();
            double[] fitted = ReconstructCatalog(signatures, exposures.Select(row => row[s]).ToArray()).ToArray();
            fits[s] = MeasureSample(observed, fitted);
            residualSum += observed.Zip(fitted, (x, y) => (x - y) * (x - y)).Sum();
            normSum += observed.Sum(x => x * x);
        }

        return (fits, Math.Sqrt(residualSum) / Math.Sqrt(normSum) * 100.0);
    }

    /// <summary>
    /// Two-sided Wilcoxon rank-sum p-value, normal approximation without tie or continuity correction
    /// (<c>scipy.stats.ranksums</c>, the test <c>stabVsRError</c> applies to per-sample errors).
    /// </summary>
    internal static double RankSumPValue(double[] x, double[] y)
    {
        // Midranks of the pooled sample in O(n log n); the rank sum is that of the first sample.
        double[] ranks = StatisticsHelper.AverageRanks(x.Concat(y).ToArray());
        double rankSum = 0.0;
        for (int i = 0; i < x.Length; i++)
        {
            rankSum += ranks[i];
        }

        double n1 = x.Length, n2 = y.Length;
        double z = (rankSum - (n1 * (n1 + n2 + 1) / 2.0)) / Math.Sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0);
        return StatisticsHelper.TwoSidedNormalPValue(z);
    }

    /// <summary>
    /// The SigProfilerExtractor <c>stabVsRError</c> solution choice (see <see cref="SelectRank"/>), ported
    /// line by line, with its <c>sequence</c> and <c>allow_stability_drop</c>. Records the rank-sum p-values of the ranks it
    /// compares in <paramref name="perRank"/>.
    /// </summary>
    internal static int ChooseRank(
        List<RankStability> perRank, List<double[]> sampleErrors,
        double stabilityThreshold, double minStability, double combinedStability,
        bool exome = false, bool allowStabilityDrop = false)
    {
        var rounded = perRank.Select(r => (Average: Math.Round(r.AverageStability, 2), Minimum: Math.Round(r.MinimumStability, 2))).ToList();
        List<int> pool = Enumerable.Range(0, perRank.Count)
            .Where(i => rounded[i].Average >= stabilityThreshold && rounded[i].Minimum >= minStability
                        && rounded[i].Average + rounded[i].Minimum >= combinedStability)
            .ToList();

        if (pool.Count == 0)
        {
            // The reference prints "no signature over the thresh-hold stability. We are selecting the lowest
            // possible number of signatures." and then continues with a walk that can return a rank below the
            // candidate range; the stated intent, the smallest candidate rank, is returned here.
            return perRank[0].Rank;
        }

        int anchor = pool[^1];

        List<int> byStability = pool.OrderByDescending(i => rounded[i].Average).ThenBy(i => i).ToList();
        List<int> candidates = allowStabilityDrop ? pool : byStability.Take(byStability.IndexOf(anchor) + 1).Order().ToList();
        if (candidates.Count == 1)
        {
            return perRank[anchor].Rank;
        }

        double significance = exome ? ExomeRankSumSignificance : RankSumSignificance;
        double[] reference = sampleErrors[anchor];
        double referenceMedian = StatisticsHelper.Median(reference);
        for (int position = candidates.Count - 1; position > 0; position--)
        {
            int smaller = candidates[position - 1];
            double p = RankSumPValue(reference, sampleErrors[smaller]);
            perRank[smaller] = perRank[smaller] with { RankSumPValue = p };
            bool worse = p < significance && perRank[smaller].MedianSampleRelativeL2Error > referenceMedian;
            if (worse || smaller == 0)
            {
                return perRank[candidates[position]].Rank;
            }
        }

        // The reference indexes past the start of its list here (IndexError) when the smallest candidate is not
        // the first rank; the smallest candidate is the natural end of the walk.
        return perRank[candidates[0]].Rank;
    }

    // ---- COSMIC / reference matching by cosine similarity (Alexandrov 2013/2020; Islam et al. 2022) ----

    /// <summary>
    /// The best-matching reference signature for one extracted signature, by cosine similarity
    /// (Alexandrov et al. 2013/2020; Islam et al. 2022 — de-novo signatures are matched to references by
    /// maximising cosine similarity).
    /// </summary>
    /// <param name="ExtractedIndex">Index of the extracted signature this match describes.</param>
    /// <param name="ReferenceIndex">Index of the closest reference signature.</param>
    /// <param name="CosineSimilarity">
    /// The cosine similarity in [0, 1] between the extracted signature and the closest reference (1 = identical
    /// direction). Cosine is scale-invariant, so a positively-scaled copy of a reference matches it with 1.0.
    /// </param>
    public readonly record struct SignatureMatch(
        int ExtractedIndex,
        int ReferenceIndex,
        double CosineSimilarity);

    /// <summary>
    /// Matches each extracted (de-novo) signature to its closest reference signature by cosine similarity,
    /// labelling each extracted signature with the index of the best-matching reference and the cosine value
    /// (Alexandrov et al. 2013/2020; Islam et al. 2022). The reference set is <b>caller-supplied</b> (e.g. COSMIC
    /// SBS profiles) — no profiles are hardcoded. Each extracted signature is labelled with its single nearest
    /// reference (the first on ties), as MutationalPatterns <c>rename_nmf_signatures</c> does; that function
    /// renames only when the cosine exceeds 0.85, so apply a cutoff to the returned value as needed. It is not a
    /// one-to-one assignment (unless <paramref name="oneToOne"/> is set) and not SigProfilerExtractor's
    /// decomposition into several references.
    /// <para>
    /// With <paramref name="oneToOne"/> the matching is the SigProfilerExtractor <c>subroutines.evaluation</c>
    /// pairing: the cosine-distance matrix (<c>scipy.spatial.distance.cdist(…, "cosine")</c>) is solved by
    /// <c>scipy.optimize.linear_sum_assignment</c> (Hungarian method) so that no reference is used twice and the
    /// total cosine distance is minimal; when there are more extracted than reference signatures the surplus
    /// extracted signatures stay unmatched (<see cref="SignatureMatch.ReferenceIndex"/> = −1, cosine NaN).
    /// Among equal-cost assignments the one of SciPy is returned.
    /// </para>
    /// </summary>
    /// <param name="extractedSignatures">
    /// The de-novo signatures to label (e.g. <see cref="SignatureExtractionResult.Signatures"/>); one channel
    /// vector per signature.
    /// </param>
    /// <param name="referenceSignatures">
    /// The reference signatures to match against (e.g. COSMIC SBS); one channel vector per reference, each of the
    /// same channel count as the extracted signatures.
    /// </param>
    /// <param name="oneToOne">
    /// False (default): each extracted signature takes its nearest reference independently. True: minimum-total-
    /// distance one-to-one assignment (see above).
    /// </param>
    /// <returns>One <see cref="SignatureMatch"/> per extracted signature, in extracted order.</returns>
    /// <exception cref="ArgumentNullException">Any argument or signature vector is null.</exception>
    /// <exception cref="ArgumentException">
    /// Either set is empty, signatures are ragged, hold a non-finite value, or the channel counts differ.
    /// </exception>
    public static IReadOnlyList<SignatureMatch> MatchToReferenceSignatures(
        IReadOnlyList<IReadOnlyList<double>> extractedSignatures,
        IReadOnlyList<IReadOnlyList<double>> referenceSignatures,
        bool oneToOne = false)
    {
        int extractedChannels = ValidateSignatures(extractedSignatures);
        int referenceChannels = ValidateSignatures(referenceSignatures);

        if (extractedChannels != referenceChannels)
        {
            throw new ArgumentException(
                $"Extracted signatures have {extractedChannels} channels but reference signatures have "
                + $"{referenceChannels}; they must match.", nameof(referenceSignatures));
        }

        RequireFiniteSignatures(extractedSignatures, extractedChannels, nameof(extractedSignatures));
        RequireFiniteSignatures(referenceSignatures, referenceChannels, nameof(referenceSignatures));

        if (oneToOne)
        {
            return MatchOneToOne(extractedSignatures, referenceSignatures);
        }

        var matches = new List<SignatureMatch>(extractedSignatures.Count);
        for (int e = 0; e < extractedSignatures.Count; e++)
        {
            IReadOnlyList<double> extracted = extractedSignatures[e];
            int bestRef = 0;
            double bestCosine = CosineSimilarity(extracted, referenceSignatures[0]);
            for (int r = 1; r < referenceSignatures.Count; r++)
            {
                double cosine = CosineSimilarity(extracted, referenceSignatures[r]);
                if (cosine > bestCosine)
                {
                    bestCosine = cosine;
                    bestRef = r;
                }
            }

            matches.Add(new SignatureMatch(e, bestRef, bestCosine));
        }

        return matches;
    }

    /// <summary>Linear sum assignment on the cosine-distance matrix (1 − cosine).</summary>
    private static List<SignatureMatch> MatchOneToOne(
        IReadOnlyList<IReadOnlyList<double>> extracted, IReadOnlyList<IReadOnlyList<double>> reference)
    {
        double[][] cosines = extracted.Select(e => reference.Select(r => CosineSimilarity(e, r)).ToArray()).ToArray();
        int[] assignment = SolveAssignment(cosines.Select(row => row.Select(cosine => 1.0 - cosine).ToArray()).ToArray());
        return assignment.Select((r, e) => new SignatureMatch(e, r, r < 0 ? double.NaN : cosines[e][r])).ToList();
    }

    #endregion


    #region Trinucleotide-frequency normalisation (deconstructSigs tri.counts.method)

    /// <summary>
    /// Trinucleotide-frequency normalisation of a mutation catalog before signature fitting, the
    /// <c>tri.counts.method</c> argument of deconstructSigs <c>whichSignatures</c> / <c>getTriContextFraction</c>
    /// (Rosenthal et al. 2016, Genome Biol 17:31; https://github.com/raerose01/deconstructSigs, R/normalize.data.R,
    /// v1.9.0).
    /// </summary>
    public enum TrinucleotideNormalization
    {
        /// <summary><c>"default"</c>: the counts are only scaled to sum to 1.</summary>
        Default = 0,

        /// <summary><c>"exome"</c>: each channel is divided by the frequency of its trinucleotide in the exome
        /// (<see cref="ExomeTrinucleotideCounts"/>), then scaled to sum to 1.</summary>
        Exome = 1,

        /// <summary><c>"genome"</c>: as <see cref="Exome"/> with the whole-genome frequencies
        /// (<see cref="GenomeTrinucleotideCounts"/>).</summary>
        Genome = 2,

        /// <summary><c>"exome2genome"</c>: each channel is multiplied by genome/exome trinucleotide frequency.</summary>
        ExomeToGenome = 3,

        /// <summary><c>"genome2exome"</c>: each channel is multiplied by exome/genome trinucleotide frequency.</summary>
        GenomeToExome = 4,
    }

    /// <summary>
    /// Number of times each of the 32 pyrimidine-centred trinucleotides (5' base, reference base, 3' base) occurs in
    /// the human exome as distributed with deconstructSigs 1.9.0 (<c>data/tri.counts.exome.rda</c>, object
    /// <c>tri.counts.exome</c>, dumped with R; GPL ≥ 2 data table of sequence counts).
    /// </summary>
    public static IReadOnlyDictionary<string, long> ExomeTrinucleotideCounts { get; } = ExomeCounts().AsReadOnly();

    private static Dictionary<string, long> ExomeCounts() => new()
    {
            ["ACA"] = 1749730,
            ["ACC"] = 1508395,
            ["ACG"] = 547913,
            ["ACT"] = 1401248,
            ["ATA"] = 1037577,
            ["ATC"] = 1274399,
            ["ATG"] = 1642698,
            ["ATT"] = 1433335,
            ["CCA"] = 2322895,
            ["CCC"] = 2085562,
            ["CCG"] = 913559,
            ["CCT"] = 2286274,
            ["CTA"] = 846297,
            ["CTC"] = 2067220,
            ["CTG"] = 2788113,
            ["CTT"] = 2003232,
            ["GCA"] = 1835237,
            ["GCC"] = 1986135,
            ["GCG"] = 772325,
            ["GCT"] = 1890595,
            ["GTA"] = 961770,
            ["GTC"] = 1255047,
            ["GTG"] = 1762519,
            ["GTT"] = 1226199,
            ["TCA"] = 1877510,
            ["TCC"] = 2021715,
            ["TCG"] = 542569,
            ["TCT"] = 2119281,
            ["TTA"] = 1120093,
            ["TTC"] = 1958262,
            ["TTG"] = 1593181,
            ["TTT"] = 2286246,
    };

    /// <summary>
    /// Number of times each of the 32 pyrimidine-centred trinucleotides occurs in the human genome as distributed
    /// with deconstructSigs 1.9.0 (<c>data/tri.counts.genome.rda</c>, object <c>tri.counts.genome</c>).
    /// </summary>
    public static IReadOnlyDictionary<string, long> GenomeTrinucleotideCounts { get; } = GenomeCounts().AsReadOnly();

    private static Dictionary<string, long> GenomeCounts() => new()
    {
            ["ACA"] = 115415924,
            ["ACC"] = 66550070,
            ["ACG"] = 14381094,
            ["ACT"] = 92058521,
            ["ATA"] = 117976329,
            ["ATC"] = 76401029,
            ["ATG"] = 105094288,
            ["ATT"] = 142651503,
            ["CCA"] = 105547494,
            ["CCC"] = 75238490,
            ["CCG"] = 15801067,
            ["CCT"] = 101628641,
            ["CTA"] = 73791042,
            ["CTC"] = 96335416,
            ["CTG"] = 115950255,
            ["CTT"] = 114180747,
            ["GCA"] = 82414099,
            ["GCC"] = 68090507,
            ["GCG"] = 13621251,
            ["GCT"] = 80004082,
            ["GTA"] = 64915540,
            ["GTC"] = 54055728,
            ["GTG"] = 86012414,
            ["GTT"] = 83421918,
            ["TCA"] = 112085858,
            ["TCC"] = 88336615,
            ["TCG"] = 12630597,
            ["TCT"] = 126566213,
            ["TTA"] = 119020255,
            ["TTC"] = 112827451,
            ["TTG"] = 108406418,
            ["TTT"] = 219915599,
    };

    /// <summary>
    /// Normalises a SBS-96 mutation catalog by trinucleotide frequency, as deconstructSigs
    /// <c>getTriContextFraction</c> does for <c>tri.counts.method</c>: every channel <c>A[C&gt;A]G</c> is multiplied by
    /// a per-trinucleotide factor (key = 5' base, reference base, 3' base, here <c>ACG</c>) and the row is divided
    /// by its sum. Factors: Default 1; Exome 1/exome; Genome 1/genome; ExomeToGenome genome/exome; GenomeToExome
    /// exome/genome. The result sums to 1 and is the fraction vector <c>whichSignatures</c> expects.
    /// </summary>
    /// <param name="catalog">Counts by SBS-96 channel label (e.g. from <see cref="Build96ContextCatalog"/>); every key must be a valid label.</param>
    /// <param name="method">The normalisation.</param>
    /// <returns>Fractions keyed by the input labels, summing to 1.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalog"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// A key is not an SBS-96 label (<c>N[C&gt;A]N</c>), a count is negative or non-finite, or the weighted total is
    /// zero (deconstructSigs returns NaN there).
    /// </exception>
    public static IReadOnlyDictionary<string, double> NormalizeToTrinucleotideFrequencies(
        IReadOnlyDictionary<string, double> catalog, TrinucleotideNormalization method = TrinucleotideNormalization.Default)
    {
        Func<string, double> factor = method switch
        {
            TrinucleotideNormalization.Default => _ => 1.0,
            TrinucleotideNormalization.Exome => t => 1.0 / ExomeTrinucleotideCounts[t],
            TrinucleotideNormalization.Genome => t => 1.0 / GenomeTrinucleotideCounts[t],
            TrinucleotideNormalization.ExomeToGenome => t => (double)GenomeTrinucleotideCounts[t] / ExomeTrinucleotideCounts[t],
            TrinucleotideNormalization.GenomeToExome => t => (double)ExomeTrinucleotideCounts[t] / GenomeTrinucleotideCounts[t],
            _ => throw new ArgumentOutOfRangeException(nameof(method)),
        };
        return NormalizeByTrinucleotideFactor(catalog, factor);
    }

    /// <summary>
    /// As <see cref="NormalizeToTrinucleotideFrequencies(IReadOnlyDictionary{string, double}, TrinucleotideNormalization)"/>
    /// with a caller-supplied multiplicative factor per trinucleotide (deconstructSigs: <c>tri.counts.method</c> given as a data
    /// frame, e.g. 1/counts of a custom target panel). Keys are the 32 pyrimidine-centred trinucleotides (<c>ACA</c> …).
    /// </summary>
    /// <param name="catalog">Counts by SBS-96 channel label.</param>
    /// <param name="trinucleotideFactors">Positive finite factor for each trinucleotide occurring in the catalog.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">As above; or a factor is missing, non-positive or non-finite.</exception>
    public static IReadOnlyDictionary<string, double> NormalizeToTrinucleotideFrequencies(
        IReadOnlyDictionary<string, double> catalog, IReadOnlyDictionary<string, double> trinucleotideFactors)
    {
        ArgumentNullException.ThrowIfNull(trinucleotideFactors);
        return NormalizeByTrinucleotideFactor(catalog, t =>
        {
            if (!trinucleotideFactors.TryGetValue(t, out double f) || !double.IsFinite(f) || f <= 0.0)
            {
                throw new ArgumentException($"No positive finite factor for trinucleotide '{t}'.");
            }

            return f;
        });
    }

    private static Dictionary<string, double> NormalizeByTrinucleotideFactor(
        IReadOnlyDictionary<string, double> catalog, Func<string, double> factor)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        var weighted = new Dictionary<string, double>(catalog.Count);
        double total = 0.0;
        foreach (var (label, count) in catalog)
        {
            // deconstructSigs norm.it: trimer = chars 1, 3 and 7 of "A[C>A]G".
            if (label is not { Length: 7 } || label[1] != '[' || label[3] != '>' || label[5] != ']'
                || !"ACGT".Contains(label[0]) || !"CT".Contains(label[2]) || !"ACGT".Contains(label[4]) || !"ACGT".Contains(label[6])
                || label[2] == label[4])
            {
                throw new ArgumentException($"'{label}' is not an SBS-96 channel label.", nameof(catalog));
            }

            if (!double.IsFinite(count) || count < 0.0)
            {
                throw new ArgumentException($"Count of '{label}' must be finite and non-negative.", nameof(catalog));
            }

            double w = count * factor(string.Concat(label[0], label[2], label[6]));
            weighted[label] = w;
            total += w;
        }

        if (!(total > 0.0))
        {
            throw new ArgumentException("The weighted catalog total is zero; the fractions are undefined.", nameof(catalog));
        }

        foreach (string label in weighted.Keys.ToList())
        {
            weighted[label] /= total;
        }

        return weighted;
    }

    #endregion

    #region deconstructSigs whichSignatures (greedy forward selection)

    /// <summary>
    /// Result of <see cref="FitSignaturesGreedy(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{int}?, int?, double)"/>,
    /// the list returned by deconstructSigs <c>whichSignatures</c>.
    /// </summary>
    /// <param name="Weights">Weight of every input signature (in input order; signatures that were excluded, never selected
    /// or fell below the cut-off are 0). They sum to <c>1 − Unknown</c>.</param>
    /// <param name="Unknown">1 − Σ weights after the cut-off: the part of the sample not assigned to any signature.</param>
    /// <param name="Product">Σ weightⱼ · signatureⱼ (R <c>weights %*% signatures</c>).</param>
    /// <param name="Diff">tumor − product (R <c>diff</c>).</param>
    /// <param name="Tumor">The sample fractions that were fitted (after optional trinucleotide normalisation).</param>
    public readonly record struct GreedySignatureFitResult(
        IReadOnlyList<double> Weights,
        double Unknown,
        IReadOnlyList<double> Product,
        IReadOnlyList<double> Diff,
        IReadOnlyList<double> Tumor);

    /// <summary>Default <c>signature.cutoff</c> of deconstructSigs <c>whichSignatures</c> (weights below it are dropped).</summary>
    public const double DefaultGreedySignatureCutoff = 0.06;

    /// <summary>
    /// deconstructSigs <c>whichSignatures</c> (Rosenthal et al. 2016, Genome Biol 17:31; https://github.com/raerose01/deconstructSigs,
    /// R/whichSignatures.R, R/internal.scripts.R, R/golden_section_search.R, v1.9.0), ported statement by statement:
    /// (1) signatures having a value ≥ 0.2 in a channel where the sample fraction is &lt; 0.01 are removed ("strong peak not seen in the
    /// tumor"); (2) the seed is the single signature with the smallest squared error (first on ties) and starts with weight 10;
    /// (3) repeatedly, for every signature a golden-section search (tolerance 1e-6, range [−wᵢ, 100]) finds the increment of wᵢ that
    /// minimises the squared error of the normalised weights, and the best single increment is applied (only signatures already
    /// present are tried once <paramref name="signaturesLimit"/> of them are non-zero), until the relative error decrease is ≤ 1e-3
    /// or the error is 0; (4) weights are normalised to sum 1, those below <paramref name="signatureCutoff"/> are set to 0, and
    /// <c>unknown = 1 − Σ weights</c> (the weights are not renormalised). This is a heuristic, not the NNLS optimum of
    /// <see cref="FitSignatures"/>, which is unchanged.
    /// </summary>
    /// <param name="tumor">Sample fractions per channel, summing to 1 (R requires <c>round(sum, 1) == 1</c>).</param>
    /// <param name="signatures">Reference signatures (rows) with the same channel order as <paramref name="tumor"/>.</param>
    /// <param name="associated">Optional signature indices to restrict the search to (R <c>associated</c>, by name there).</param>
    /// <param name="signaturesLimit">Maximum number of signatures that may be selected (R <c>signatures.limit</c>; default: all).</param>
    /// <param name="signatureCutoff">R <c>signature.cutoff</c>, default 0.06.</param>
    /// <returns>Weights, unknown fraction, product and difference.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Shape mismatch, non-finite or negative values, <paramref name="tumor"/> not summing to ≈ 1,
    /// an <paramref name="associated"/> index out of range, or a non-positive limit.</exception>
    /// <exception cref="InvalidOperationException">No signature remains after the strong-peak and <paramref name="associated"/> filters
    /// (R fails with an index error).</exception>
    public static GreedySignatureFitResult FitSignaturesGreedy(
        IReadOnlyList<double> tumor,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        IReadOnlyList<int>? associated = null,
        int? signaturesLimit = null,
        double signatureCutoff = DefaultGreedySignatureCutoff)
    {
        ArgumentNullException.ThrowIfNull(tumor);
        int channels = ValidateSignatures(signatures);
        if (tumor.Count != channels)
        {
            throw new ArgumentException($"Tumor length ({tumor.Count}) must equal the signature channel count ({channels}).", nameof(tumor));
        }

        double tumorSum = 0.0;
        for (int k = 0; k < channels; k++)
        {
            if (!double.IsFinite(tumor[k]) || tumor[k] < 0.0)
            {
                throw new ArgumentException($"Tumor value at channel {k} must be finite and non-negative.", nameof(tumor));
            }

            tumorSum += tumor[k];
        }

        // whichSignatures: round(rowSums(tumor), digits = 1) != 1 -> stop('... is not normalized')
        if (Math.Round(tumorSum, 1, MidpointRounding.ToEven) != 1.0)
        {
            throw new ArgumentException($"Tumor fractions must sum to 1 (sum = {tumorSum}); normalise the counts first.", nameof(tumor));
        }

        RequireFiniteSignatures(signatures, channels, nameof(signatures));

        if (signaturesLimit is { } lim && lim < 1)
        {
            throw new ArgumentException("signaturesLimit must be at least 1.", nameof(signaturesLimit));
        }

        // signatures <- signatures[rownames(signatures) %in% associated,]
        var candidates = new List<int>();
        if (associated is null)
        {
            candidates.AddRange(Enumerable.Range(0, signatures.Count));
        }
        else
        {
            foreach (int a in associated)
            {
                if (a < 0 || a >= signatures.Count)
                {
                    throw new ArgumentException($"Associated signature index {a} is out of range.", nameof(associated));
                }
            }

            var set = new HashSet<int>(associated);
            candidates.AddRange(Enumerable.Range(0, signatures.Count).Where(set.Contains));
        }

        int limit = signaturesLimit ?? candidates.Count;

        // Remove signatures with a "strong" (>= 0.2) peak in a channel that is < 0.01 in the tumor.
        var kept = candidates
            .Where(i =>
            {
                for (int k = 0; k < channels; k++)
                {
                    if (tumor[k] < 0.01 && signatures[i][k] >= 0.2)
                    {
                        return false;
                    }
                }

                return true;
            })
            .ToList();
        if (kept.Count == 0)
        {
            throw new InvalidOperationException("No reference signature remains after the strong-peak filter.");
        }

        int n = kept.Count;
        var sig = new double[n][];
        for (int i = 0; i < n; i++)
        {
            sig[i] = signatures[kept[i]].ToArray();
        }

        double[] t = tumor.ToArray();
        double[] w = new double[n];

        // findSeed: first signature with minimal error (which(w0 == min(w0))[1])
        int seed = 0;
        double best = double.PositiveInfinity;
        var unit = new double[n];
        for (int i = 0; i < n; i++)
        {
            Array.Clear(unit);
            unit[i] = 1.0;
            double e = GreedyError(t, sig, unit);
            if (e < best)
            {
                best = e;
                seed = i;
            }
        }

        w[seed] = 10.0;

        double errorDiff = double.PositiveInfinity;
        while (errorDiff > 1e-3)
        {
            double errorPre = GreedyError(t, sig, w);
            if (errorPre == 0.0)
            {
                break;
            }

            GreedyUpdateWeights(t, sig, w, limit);
            double errorPost = GreedyError(t, sig, w);
            errorDiff = (errorPre - errorPost) / errorPre;
        }

        var totalSum = new LongDoubleSum();
        foreach (double wj in w)
        {
            totalSum.Add(wj);
        }

        double total = totalSum.Value;
        var weights = new double[signatures.Count];
        double assigned = 0.0;
        double[] product = new double[channels];
        for (int i = 0; i < n; i++)
        {
            double wi = w[i] / total;
            if (wi < signatureCutoff)
            {
                wi = 0.0;
            }

            weights[kept[i]] = wi;
            assigned += wi;
            for (int k = 0; k < channels; k++)
            {
                product[k] += wi * sig[i][k];
            }
        }

        double[] diff = new double[channels];
        for (int k = 0; k < channels; k++)
        {
            diff[k] = t[k] - product[k];
        }

        return new GreedySignatureFitResult(weights, 1.0 - assigned, product, diff, t);
    }

    /// <summary>
    /// As <see cref="FitSignaturesGreedy(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{int}?, int?, double)"/>
    /// for raw SBS-96 mutation counts (<c>contexts.needed = TRUE</c>): the counts are normalised with
    /// <see cref="NormalizeToTrinucleotideFrequencies(IReadOnlyDictionary{string, double}, TrinucleotideNormalization)"/> (<c>tri.counts.method</c>)
    /// and fitted against signatures given in <see cref="EnumerateSbs96Channels"/> order.
    /// </summary>
    /// <param name="counts">Counts by SBS-96 channel label; all 96 channels must be present.</param>
    /// <param name="signatures">Signatures with 96 channels in <see cref="EnumerateSbs96Channels"/> order.</param>
    /// <param name="method">Trinucleotide normalisation (R <c>tri.counts.method</c>).</param>
    /// <param name="associated">See the vector overload.</param>
    /// <param name="signaturesLimit">See the vector overload.</param>
    /// <param name="signatureCutoff">See the vector overload.</param>
    public static GreedySignatureFitResult FitSignaturesGreedy(
        IReadOnlyDictionary<string, double> counts,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        TrinucleotideNormalization method = TrinucleotideNormalization.Default,
        IReadOnlyList<int>? associated = null,
        int? signaturesLimit = null,
        double signatureCutoff = DefaultGreedySignatureCutoff)
    {
        ArgumentNullException.ThrowIfNull(counts);
        IReadOnlyList<string> order = EnumerateSbs96Channels();
        foreach (string label in order)
        {
            if (!counts.ContainsKey(label))
            {
                throw new ArgumentException($"Channel '{label}' is missing from the counts.", nameof(counts));
            }
        }

        IReadOnlyDictionary<string, double> fractions = NormalizeToTrinucleotideFrequencies(counts, method);
        double[] tumor = order.Select(l => fractions[l]).ToArray();
        return FitSignaturesGreedy(tumor, signatures, associated, signaturesLimit, signatureCutoff);
    }

    /// <summary>
    /// R <c>sum()</c>: accumulates in <c>long double</c> (80-bit x87 on x86-64) and rounds once to double. Emulated here with a
    /// double-double accumulator (error-free TwoSum), which yields the same correctly rounded double in all but pathological cases.
    /// The golden-section search compares objective values that differ in the last bits, so this matters for reproducing
    /// the reference path exactly.
    /// </summary>
    private struct LongDoubleSum
    {
        private double hi;
        private double lo;

        public void Add(double x)
        {
            double s = hi + x;
            double bb = s - hi;
            double err = (hi - (s - bb)) + (x - bb);
            hi = s;
            lo += err;
        }

        public readonly double Value => hi + lo;
    }

    /// <summary>R <c>getError</c>: Σ (tumor − (w/Σw)·S)² (the "penalised" error multiplies negative residuals by 1).</summary>
    private static double GreedyError(double[] tumor, double[][] sig, double[] w)
    {
        var totalSum = new LongDoubleSum();
        for (int j = 0; j < w.Length; j++)
        {
            totalSum.Add(w[j]);
        }

        double total = totalSum.Value;
        var wNorm = new double[w.Length];
        for (int j = 0; j < w.Length; j++)
        {
            wNorm[j] = w[j] / total;
        }

        var sum = new LongDoubleSum();
        for (int k = 0; k < tumor.Length; k++)
        {
            double product = 0.0;
            for (int j = 0; j < w.Length; j++)
            {
                product += wNorm[j] * sig[j][k];
            }

            double e = tumor[k] - product;
            sum.Add(e * e);
        }

        return sum.Value;
    }

    /// <summary>R <c>updateW_GR</c> (bound = 100): applies the single best golden-section weight increment, in place.</summary>
    private static void GreedyUpdateWeights(double[] tumor, double[][] sig, double[] w, int signaturesLimit)
    {
        int n = w.Length;
        double errorOld = GreedyError(tumor, sig, w);
        var boo = new double[n];
        var v = new double[n];
        Array.Fill(boo, double.PositiveInfinity);
        bool addNew = w.Count(x => x != 0.0) < signaturesLimit;
        var trial = new double[n];

        for (int i = 0; i < n; i++)
        {
            if (!addNew && w[i] == 0.0)
            {
                continue;
            }

            int idx = i;
            double F(double x)
            {
                Array.Copy(w, trial, n);
                trial[idx] += x;
                return GreedyError(tumor, sig, trial);
            }

            v[i] = GoldenSectionSearch(F, -w[i], 100.0, 1e-6);
            Array.Copy(w, trial, n);
            trial[i] += v[i];
            boo[i] = GreedyError(tumor, sig, trial);
        }

        int ind = 0;
        for (int i = 1; i < n; i++)
        {
            if (boo[i] < boo[ind])
            {
                ind = i;
            }
        }

        if (boo[ind] < errorOld)
        {
            w[ind] += v[ind];
        }
    }

    /// <summary>R <c>golden.section.search</c> (both interior points re-evaluated each pass, as in the reference).</summary>
    private static double GoldenSectionSearch(Func<double, double> f, double lower, double upper, double tol)
    {
        double goldenRatio = (Math.Sqrt(5.0) - 1.0) / 2.0;
        double c = upper - goldenRatio * (upper - lower);
        double d = lower + goldenRatio * (upper - lower);
        while (Math.Abs(upper - lower) > tol)
        {
            double fc = f(c);
            double fd = f(d);
            if (fc < fd)
            {
                upper = d;
                d = c;
                c = upper - goldenRatio * (upper - lower);
            }
            else
            {
                lower = c;
                c = d;
                d = lower + goldenRatio * (upper - lower);
            }
        }

        return (lower + upper) / 2.0;
    }

    #endregion

    #region Signature Exposure Bootstrap Confidence Intervals (ONCO-SIG-003)

    /// <summary>
    /// Default number of bootstrap replicates for exposure confidence-interval estimation. Source:
    /// Senkin S. (2021), MSA — confidence intervals are derived from "1000 bootstrap variations"
    /// (https://pmc.ncbi.nlm.nih.gov/articles/PMC8567580/); Wang S. et al., sigminer
    /// <c>sig_fit_bootstrap</c> recommends "Bootstrap replicates &gt;= 100"
    /// (https://shixiangwang.github.io/sigminer-doc/sigfit.html). Default = 1000.
    /// </summary>
    public const int DefaultBootstrapReplicates = 1000;

    /// <summary>
    /// Default RNG seed for the multinomial resampling step. Fixed so that, for a given catalog,
    /// signatures, replicate count and confidence level, the returned intervals are reproducible
    /// (deterministic test/clinical re-runs). Mirrors the fixed-seed convention used by
    /// <see cref="Seqeron.Genomics.Phylogenetics"/> bootstrap. Value = 42.
    /// </summary>
    public const int DefaultBootstrapSeed = 42;

    /// <summary>
    /// Default two-sided confidence level for the percentile bootstrap interval. Source: Efron B. (1979),
    /// percentile method — a 95% interval is the [2.5%, 97.5%] percentiles of the bootstrap distribution
    /// (Senkin 2021, MSA: "95% confidence intervals … taking [2.5%, 97.5%] percentiles of the resulting
    /// bootstrap activities", https://pmc.ncbi.nlm.nih.gov/articles/PMC8567580/). Default = 0.95.
    /// </summary>
    public const double DefaultBootstrapConfidence = 0.95;

    /// <summary>
    /// Selects how each bootstrap replicate of the mutational catalog is resampled in
    /// <see cref="BootstrapExposures"/>. The schemes differ in whether the total mutational burden N = Σ catalog
    /// is held fixed and in the per-channel variance. Samplers are ports of NumPy's (<see cref="NumPyDistributions"/>).
    /// </summary>
    public enum BootstrapResampling
    {
        /// <summary>
        /// Default. Fixed-N multinomial resample: N mutations are redistributed across channels with probabilities
        /// pₖ = catalogₖ / N (sigminer <c>sig_fit_bootstrap</c>,
        /// <c>sample(K, total, replace=TRUE, prob=catalog/sum(catalog))</c>).
        /// </summary>
        Multinomial = 0,

        /// <summary>
        /// Per-channel Poisson resample: channel k is drawn independently as Poisson(catalogₖ), so N is not fixed and
        /// each channel has variance equal to its mean. This is the Poisson accumulation model that Senkin (2021),
        /// MSA, assumes for mutation classes; MSA itself samples the <see cref="Binomial"/> scheme.
        /// </summary>
        Poisson = 1,

        /// <summary>
        /// Independent-binomial resample, the MSA default (Senkin 2021; <c>bin/run_NNLS.py</c>
        /// <c>bootstrap_method='binomial'</c>: <c>np.random.binomial(N, p)</c>): channel k is drawn independently as
        /// Binomial(N, catalogₖ / N). N is not fixed; the channel variance is catalogₖ·(1 − pₖ).
        /// </summary>
        Binomial = 2,

        /// <summary>
        /// MSA <c>bootstrap_method='poisson'</c>: every channel count is multiplied by its own Poisson(1) weight
        /// (<c>d * np.random.poisson(1, size)</c>). Not <see cref="Poisson"/>: a channel is dropped with probability
        /// e⁻¹ or counted several times over, so its variance is catalogₖ² instead of catalogₖ. It resamples channels,
        /// not mutations.
        /// </summary>
        PoissonWeights = 3,

        /// <summary>
        /// MSA <c>bootstrap_method='multinomial_weight'</c>: the n channel counts are repeated Multinomial(n, 1/n) times
        /// and the result is shuffled over the channels. This has the distribution of <see cref="Channels"/> (n counts
        /// drawn with replacement, in random order), from other random numbers.
        /// </summary>
        MultinomialWeights = 4,

        /// <summary>
        /// MSA <c>bootstrap_method='classic'</c>: channel k receives the count of a channel drawn uniformly with
        /// replacement (<c>np.random.choice(n, n)</c>). The channels lose their identity, which presumes that they are
        /// exchangeable. Those of a mutational catalog are not: the expected replicate is a flat catalog, whatever the
        /// observed one looks like, so its exposures do not describe the uncertainty of the observed fit.
        /// </summary>
        Channels = 5,

        /// <summary>
        /// MSA <c>bootstrap_method='bootstrap_residuals'</c>: the fit of the observed catalog plus its residuals, drawn
        /// for every channel uniformly with replacement from all channels, negative counts set to 0. Needs a fit, so
        /// <see cref="ResampleCatalogs(IReadOnlyList{int}, int, int, BootstrapResampling, RandomStream)"/> refuses it;
        /// <see cref="ResampleResiduals"/> takes the fitted counts.
        /// </summary>
        Residuals = 6,
    }

    /// <summary>
    /// A bootstrap confidence interval for one signature's exposure (activity), produced by
    /// <see cref="BootstrapExposures"/>.
    /// </summary>
    /// <param name="PointEstimate">
    /// The exposure for this signature from the NNLS fit of the <i>observed</i> (un-resampled) catalog —
    /// the point estimate the interval is centred on (Senkin 2021; Huang et al. 2018).
    /// </param>
    /// <param name="Mean">The mean of this signature's exposure across the bootstrap replicates.</param>
    /// <param name="Lower">
    /// Lower bound of the percentile interval — the (½(1−c))·100-th percentile of the replicate exposures
    /// (2.5th percentile for c = 0.95). Source: Efron (1979) percentile method; Senkin (2021).
    /// </param>
    /// <param name="Upper">
    /// Upper bound — the (1−½(1−c))·100-th percentile of the replicate exposures (97.5th for c = 0.95).
    /// </param>
    /// <param name="Confidence">The two-sided confidence level c the interval was computed at.</param>
    public readonly record struct ExposureConfidenceInterval(
        double PointEstimate,
        double Mean,
        double Lower,
        double Upper,
        double Confidence);

    /// <summary>
    /// Estimates per-signature exposure confidence intervals by the parametric bootstrap: the observed integer
    /// mutational catalog is repeatedly resampled, each resampled catalog is refit to the reference signatures
    /// by NNLS (<see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/>), and a
    /// two-sided percentile confidence interval is taken per signature from the resulting bootstrap exposure
    /// distribution. The point estimate is the NNLS exposure of the un-resampled observed catalog. The
    /// <paramref name="resampling"/> parameter selects the resampling scheme:
    /// <list type="bullet">
    /// <item><see cref="BootstrapResampling.Multinomial"/> (default) — each replicate is a draw of
    /// N = Σ catalog mutations from the multinomial distribution with per-channel probabilities
    /// pₖ = catalogₖ / N (fixed total N).</item>
    /// <item><see cref="BootstrapResampling.Poisson"/> — each channel count is drawn independently as
    /// Poisson(observedₖ); the total burden is not fixed.</item>
    /// <item><see cref="BootstrapResampling.Binomial"/> — each channel count is drawn independently as
    /// Binomial(N, pₖ); the total burden is not fixed (Senkin 2021, MSA default).</item>
    /// <item>The other schemes of MSA resample channels or residuals instead of mutations, see
    /// <see cref="BootstrapResampling"/>.</item>
    /// </list>
    /// <para>
    /// Sources: Huang X., Wojtowicz D., Przytycka T.M. (2018), <i>Bioinformatics</i> 34(2):330–337 — bootstrap
    /// resampling of the mutation-count vector to assess decomposition confidence; Senkin S. (2021), MSA,
    /// <i>BMC Bioinformatics</i> 22:540 — "mutations are accumulated following Poisson distributions for each
    /// mutation class", "drawing counts from independent binomial distributions, so that the total mutational
    /// burden is no longer fixed … for any given mutation category … the distribution of bootstrapped mutation
    /// counts follows a Poisson distribution", "the conditional distribution of a vector of independent Poisson
    /// variables is equivalent to multinomial distribution", "95% confidence intervals … taking [2.5%, 97.5%]
    /// percentiles"; Wang S. et al., sigminer <c>sig_fit_bootstrap</c> — resample via
    /// <c>sample(K, total, replace=TRUE, prob=catalog/sum(catalog))</c> (a multinomial draw) then refit;
    /// Efron B. (1979) percentile interval. Reference signature profiles are caller-supplied (not fabricated).
    /// </para>
    /// </summary>
    /// <param name="catalog">
    /// The observed mutational catalog as non-negative integer per-channel mutation counts (e.g. a 96-channel
    /// SBS spectrum). Counts (not proportions) are required because each resample needs the per-channel totals.
    /// </param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors (one per signature).</param>
    /// <param name="replicates">Number of bootstrap replicates (≥ 1; default <see cref="DefaultBootstrapReplicates"/>).</param>
    /// <param name="confidence">Two-sided confidence level in (0, 1); default <see cref="DefaultBootstrapConfidence"/>.</param>
    /// <param name="seed">RNG seed for the resampling; fixed value makes results reproducible.</param>
    /// <param name="resampling">
    /// The bootstrap resampling scheme: <see cref="BootstrapResampling.Multinomial"/> (default, fixed N),
    /// <see cref="BootstrapResampling.Poisson"/>, <see cref="BootstrapResampling.Binomial"/> or one of the further
    /// schemes of MSA.
    /// </param>
    /// <param name="stream">
    /// Random stream of the resampling, see <see cref="ResampleCatalogs"/>. With
    /// <see cref="RandomStream.NumPyRandomState"/> and <see cref="BootstrapResampling.Binomial"/> the replicates are
    /// those of MSA <c>run_NNLS.py --seed</c>.
    /// </param>
    /// <returns>One <see cref="ExposureConfidenceInterval"/> per signature, in signature order.</returns>
    /// <exception cref="ArgumentNullException">Any argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged signatures, catalog length ≠ channel count, or a negative catalog count.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, confidence outside (0, 1), an unrecognised <paramref name="resampling"/> or
    /// <paramref name="stream"/> value, or a negative <paramref name="seed"/> with a NumPy stream.
    /// </exception>
    public static IReadOnlyList<ExposureConfidenceInterval> BootstrapExposures(
        IReadOnlyList<int> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        int replicates = DefaultBootstrapReplicates,
        double confidence = DefaultBootstrapConfidence,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet)
    {
        RequireConfidence(confidence);
        return PercentileIntervals(
            BootstrapExposureReplicates(catalog, signatures, replicates, seed, resampling, stream),
            signatures.Count,
            confidence);
    }

    /// <summary>
    /// As <see cref="BootstrapExposures(IReadOnlyList{int}, IReadOnlyList{IReadOnlyList{double}}, int, double, int, BootstrapResampling, RandomStream)"/>
    /// for a catalog that is not integral (a normalised or rescaled catalog): the resampling probabilities come
    /// from the catalog itself and the number of mutations drawn is its sum truncated towards zero, as MSA
    /// (<c>run_NNLS.py</c>) and SigProfiler do.
    /// </summary>
    /// <param name="catalog">Observed non-negative, finite per-channel counts; need not be whole numbers.</param>
    /// <param name="signatures">Reference signatures as equal-length channel vectors.</param>
    /// <param name="replicates">Number of bootstrap replicates (≥ 1).</param>
    /// <param name="confidence">Two-sided confidence level in (0, 1).</param>
    /// <param name="seed">RNG seed for the resampling.</param>
    /// <param name="resampling">The bootstrap resampling scheme.</param>
    /// <param name="stream">Random stream of the resampling.</param>
    /// <returns>One interval per signature, in signature order.</returns>
    /// <exception cref="ArgumentNullException">Any argument (or a signature vector) is null.</exception>
    /// <exception cref="ArgumentException">
    /// No signatures, ragged signatures, catalog length ≠ channel count, or a negative or non-finite count.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// replicates &lt; 1, confidence outside (0, 1), an unrecognised enum value, or a negative seed with a NumPy stream.
    /// </exception>
    public static IReadOnlyList<ExposureConfidenceInterval> BootstrapExposures(
        IReadOnlyList<double> catalog,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        int replicates = DefaultBootstrapReplicates,
        double confidence = DefaultBootstrapConfidence,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet)
    {
        RequireConfidence(confidence);
        return PercentileIntervals(
            BootstrapExposureReplicates(catalog, signatures, replicates, seed, resampling, stream),
            signatures.Count,
            confidence);
    }

    private static void RequireConfidence(double confidence)
    {
        if (double.IsNaN(confidence) || confidence <= 0.0 || confidence >= 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(confidence), confidence, "Confidence must be in the open interval (0, 1).");
        }
    }

    // The percentile interval of Efron (1979) per signature, as Senkin (2021) reports it.
    private static IReadOnlyList<ExposureConfidenceInterval> PercentileIntervals(
        SignatureExposureBootstrap bootstrap, int signatureCount, double confidence)
    {
        double lowerProbability = (1.0 - confidence) / 2.0;
        double upperProbability = 1.0 - lowerProbability;

        var intervals = new ExposureConfidenceInterval[signatureCount];
        for (int j = 0; j < intervals.Length; j++)
        {
            IReadOnlyList<double> distribution = bootstrap.Exposures[j];
            double mean = distribution.Average();
            double lower = StatisticsHelper.SampleQuantileType7(distribution, lowerProbability);
            double upper = StatisticsHelper.SampleQuantileType7(distribution, upperProbability);
            intervals[j] = new ExposureConfidenceInterval(
                bootstrap.PointEstimate[j], mean, lower, upper, confidence);
        }

        return intervals;
    }

    /// <summary>
    /// Draws one multinomial resample of the catalog: N = <paramref name="total"/> mutations are assigned to
    /// channels with probabilities pₖ = observedₖ / N, written into <paramref name="destination"/>. Implements
    /// the standard sequential conditional-binomial construction of a multinomial draw: channel k receives
    /// Binomial(remaining, pₖ / Σ_{i≥k} pᵢ) of the mutations not yet assigned. Source: Senkin (2021), MSA
    /// (multinomial/Poisson resampling); sigminer <c>sig_fit_bootstrap</c>
    /// (<c>sample(..., replace=TRUE, prob=catalog/sum(catalog))</c>). When N = 0 the resample is all zeros.
    /// </summary>
    private static void MultinomialResample(double[] observed, long total, Random random, double[] destination)
    {
        int channelCount = observed.Length;
        Array.Clear(destination, 0, channelCount);

        if (total == 0)
        {
            return;
        }

        long remaining = total;
        double remainingProbabilityMass = observed.Sum(); // un-normalized mass; equals N for integer counts.

        // As numpy random_multinomial, the last category takes what is left, so rounding of fractional weights
        // cannot lose draws.
        int lastPositive = Array.FindLastIndex(observed, w => w > 0.0);

        for (int k = 0; k < channelCount && remaining > 0; k++)
        {
            double weight = observed[k];
            if (weight > 0.0)
            {
                // Conditional probability of falling in channel k among the not-yet-assigned channels.
                double p = remainingProbabilityMass > 0.0 ? weight / remainingProbabilityMass : 0.0;
                if (k == lastPositive || p >= 1.0)
                {
                    // Last channel with any mass: it takes all remaining draws.
                    destination[k] = remaining;
                    remaining = 0;
                }
                else
                {
                    long drawn = SampleBinomial(remaining, p, random);
                    destination[k] = drawn;
                    remaining -= drawn;
                }
            }

            remainingProbabilityMass -= weight;
        }
    }

    /// <summary>
    /// Draws one Poisson resample of the catalog: each channel k is independently assigned Poisson(observedₖ)
    /// mutations. A channel with observed count 0 always resamples to 0.
    /// </summary>
    private static void PoissonResample(double[] observed, Random random, double[] destination)
    {
        for (int k = 0; k < observed.Length; k++)
        {
            destination[k] = SamplePoisson(observed[k], random);
        }
    }

    /// <summary>
    /// Draws one independent-binomial resample of the catalog (MSA <c>np.random.binomial(N, p)</c>): channel k is
    /// assigned Binomial(N, observedₖ / N) mutations. When N = 0 the resample is all zeros.
    /// </summary>
    private static void BinomialResample(double[] observed, long total, Random random, double[] destination)
    {
        double mass = observed.Sum(); // un-normalized; equals N for integer counts (MSA: p = column / sum(column)).
        for (int k = 0; k < observed.Length; k++)
        {
            destination[k] = total == 0 ? 0 : SampleBinomial(total, observed[k] / mass, random);
        }
    }

    // Without a uniform for a certain outcome, unlike NumPy, so that the seeded .NET streams stay as they were.
    internal static long SamplePoisson(double lambda, Random random)
        => lambda <= 0.0 ? 0 : NumPyDistributions.Poisson(lambda, random.NextDouble);

    internal static long SampleBinomial(long n, double p, Random random)
    {
        if (n == 0 || p <= 0.0)
        {
            return 0;
        }

        return p >= 1.0 ? n : NumPyDistributions.Binomial(n, p, random.NextDouble);
    }

    #endregion


    #region Mutational Process Classification (ONCO-SIG-004)

    /// <summary>
    /// Minimum normalized relative contribution for a single mutational signature to be reported as
    /// present/active. A signature whose contribution falls below this fraction is excluded (set to zero).
    /// Source: Rosenthal R. et al. (2016), deconstructSigs, <i>Genome Biology</i> 17:31 — "the weights W
    /// are normalized between 0 and 1 and any signature with Wᵢ &lt; 6% is excluded"
    /// (https://doi.org/10.1186/s13059-016-0893-4); reference implementation <c>whichSignatures.R</c>
    /// declares <c>signature.cutoff = 0.06</c> and applies <c>weights[weights &lt; signature.cutoff] &lt;- 0</c>.
    /// The comparison is strict less-than, so a contribution of exactly 0.06 is retained. Value = 0.06.
    /// </summary>
    public const double DefaultSignatureContributionCutoff = 0.06;

    /// <summary>
    /// A recognized mutational process (mutagenic aetiology) inferred from active COSMIC SBS signatures.
    /// Aetiology assignments are from the COSMIC SBS catalogue (https://cancer.sanger.ac.uk/signatures/sbs/;
    /// Alexandrov et al. 2020, <i>Nature</i> 578:94–101).
    /// </summary>
    public enum MutationalProcess
    {
        /// <summary>Signature label not mapped to any recognized COSMIC aetiology ("Unknown" proposed aetiology).</summary>
        Unknown = 0,

        /// <summary>
        /// Aging / clock-like mutagenesis. COSMIC SBS1 ("Spontaneous deamination of 5-methylcytosine
        /// (clock-like signature)") and SBS5 ("Unknown (clock-like signature)").
        /// </summary>
        Aging,

        /// <summary>
        /// APOBEC cytidine-deaminase activity. COSMIC SBS2 and SBS13 ("Activity of APOBEC family of
        /// cytidine deaminases").
        /// </summary>
        Apobec,

        /// <summary>Tobacco smoking. COSMIC SBS4, SBS92, SBS100, SBS109 ("Tobacco smoking").</summary>
        TobaccoSmoking,

        /// <summary>
        /// Ultraviolet light exposure. COSMIC SBS7a/7b/7c/7d ("Ultraviolet light exposure") and SBS38
        /// ("Indirect effect of ultraviolet light").
        /// </summary>
        UltravioletLight,

        /// <summary>
        /// Defective DNA mismatch repair. COSMIC SBS6, SBS15, SBS21, SBS26, SBS44 ("Defective DNA mismatch
        /// repair"), SBS14 ("Concurrent polymerase epsilon mutation and defective DNA mismatch repair") and
        /// SBS20 ("Concurrent POLD1 mutations and defective DNA mismatch repair").
        /// </summary>
        MismatchRepairDeficiency,

        // ---- Values below were appended (existing numeric values unchanged; ties order by enum value). ----

        /// <summary>Defective homologous-recombination DNA damage repair. COSMIC SBS3.</summary>
        HomologousRecombinationDeficiency,

        /// <summary>
        /// Polymerase proofreading (exonuclease-domain) defects. COSMIC SBS10a/10b ("Polymerase epsilon
        /// exonuclease domain mutations") and SBS10c/10d ("Defective POLD1 proofreading").
        /// </summary>
        PolymeraseProofreadingDeficiency,

        /// <summary>Polymerase eta somatic hypermutation activity. COSMIC SBS9.</summary>
        PolymeraseEtaHypermutation,

        /// <summary>Damage by reactive oxygen species. COSMIC SBS18.</summary>
        ReactiveOxygenSpecies,

        /// <summary>
        /// Activation-induced cytidine deaminase (AID). COSMIC SBS84 ("Activity of activation-induced cytidine
        /// deaminase (AID)") and SBS85 ("Indirect effects of activation-induced cytidine deaminase (AID)").
        /// </summary>
        ActivationInducedDeaminase,

        /// <summary>
        /// Defective DNA base-excision repair. COSMIC SBS30 (NTHL1 mutations) and SBS36 (MUTYH mutations).
        /// </summary>
        BaseExcisionRepairDeficiency,

        /// <summary>Temozolomide treatment. COSMIC SBS11.</summary>
        TemozolomideTreatment,

        /// <summary>Platinum chemotherapy treatment. COSMIC SBS31 and SBS35.</summary>
        PlatinumChemotherapy,

        /// <summary>
        /// Thiopurine-class treatment. COSMIC SBS32 ("Azathioprine treatment") and SBS87 ("Thiopurine
        /// chemotherapy treatment").
        /// </summary>
        ThiopurineTreatment,

        /// <summary>
        /// Other chemotherapy / drug exposure. COSMIC SBS25 ("Chemotherapy treatment"), SBS86 ("Unknown
        /// chemotherapy treatment"), SBS90 ("Duocarmycin exposure"), SBS99 ("Melphalan exposure") and SBS113
        /// ("Ganciclovir exposure").
        /// </summary>
        OtherChemotherapyOrDrugExposure,

        /// <summary>Aristolochic acid exposure. COSMIC SBS22a/22b/22c.</summary>
        AristolochicAcid,

        /// <summary>Aflatoxin exposure. COSMIC SBS24.</summary>
        Aflatoxin,

        /// <summary>Tobacco chewing. COSMIC SBS29.</summary>
        TobaccoChewing,

        /// <summary>Haloalkane exposure. COSMIC SBS42.</summary>
        Haloalkane,

        /// <summary>Colibactin exposure (E. coli carrying the pks island). COSMIC SBS88.</summary>
        Colibactin,

        /// <summary>
        /// Possible sequencing artefact. COSMIC "Artefact" signatures SBS27, SBS43, SBS45–SBS60, SBS95.
        /// </summary>
        SequencingArtefact,
    }

    /// <summary>
    /// COSMIC SBS signature label → mutational process map, from the COSMIC v3.6 SBS catalogue
    /// "Proposed Aetiology" strings (https://cancer.sanger.ac.uk/signatures/sbs/, opened 2026-12-23; Alexandrov
    /// et al. 2020). Every COSMIC SBS signature whose proposed aetiology is not "Unknown" is mapped; signatures
    /// whose aetiology is "Unknown" (SBS8, 12, 16, 17a/b, 19, 23, 28, 33, 34, 37, 39, 40a–c, 41, 89, 91, 93, 94,
    /// 96–98, 101–108, 110–112) resolve to <see cref="MutationalProcess.Unknown"/>. Labels are matched
    /// case-insensitively.
    /// </summary>
    private static readonly IReadOnlyDictionary<string, MutationalProcess> SbsToProcess = BuildSbsToProcess();

    private static IReadOnlyDictionary<string, MutationalProcess> BuildSbsToProcess()
    {
        var map = new Dictionary<string, MutationalProcess>(StringComparer.OrdinalIgnoreCase);
        void Add(MutationalProcess process, params string[] labels)
        {
            foreach (string label in labels)
            {
                map[label] = process;
            }
        }

        Add(MutationalProcess.Aging, "SBS1", "SBS5");
        Add(MutationalProcess.Apobec, "SBS2", "SBS13");
        Add(MutationalProcess.TobaccoSmoking, "SBS4", "SBS92", "SBS100", "SBS109");
        Add(MutationalProcess.UltravioletLight, "SBS7a", "SBS7b", "SBS7c", "SBS7d", "SBS38");
        Add(MutationalProcess.MismatchRepairDeficiency, "SBS6", "SBS14", "SBS15", "SBS20", "SBS21", "SBS26", "SBS44");
        Add(MutationalProcess.HomologousRecombinationDeficiency, "SBS3");
        Add(MutationalProcess.PolymeraseProofreadingDeficiency, "SBS10a", "SBS10b", "SBS10c", "SBS10d");
        Add(MutationalProcess.PolymeraseEtaHypermutation, "SBS9");
        Add(MutationalProcess.ReactiveOxygenSpecies, "SBS18");
        Add(MutationalProcess.ActivationInducedDeaminase, "SBS84", "SBS85");
        Add(MutationalProcess.BaseExcisionRepairDeficiency, "SBS30", "SBS36");
        Add(MutationalProcess.TemozolomideTreatment, "SBS11");
        Add(MutationalProcess.PlatinumChemotherapy, "SBS31", "SBS35");
        Add(MutationalProcess.ThiopurineTreatment, "SBS32", "SBS87");
        Add(MutationalProcess.OtherChemotherapyOrDrugExposure, "SBS25", "SBS86", "SBS90", "SBS99", "SBS113");
        Add(MutationalProcess.AristolochicAcid, "SBS22a", "SBS22b", "SBS22c");
        Add(MutationalProcess.Aflatoxin, "SBS24");
        Add(MutationalProcess.TobaccoChewing, "SBS29");
        Add(MutationalProcess.Haloalkane, "SBS42");
        Add(MutationalProcess.Colibactin, "SBS88");
        Add(MutationalProcess.SequencingArtefact,
            "SBS27", "SBS43", "SBS45", "SBS46", "SBS47", "SBS48", "SBS49", "SBS50", "SBS51", "SBS52", "SBS53",
            "SBS54", "SBS55", "SBS56", "SBS57", "SBS58", "SBS59", "SBS60", "SBS95");
        return map;
    }

    /// <summary>
    /// Resolves a COSMIC SBS signature label (e.g. <c>"SBS2"</c>, <c>"SBS7a"</c>) to its mutational process
    /// per the COSMIC proposed-aetiology assignments. Matching is case-insensitive. Unmapped or
    /// unknown-aetiology labels return <see cref="MutationalProcess.Unknown"/>. Source: COSMIC SBS catalogue
    /// (https://cancer.sanger.ac.uk/signatures/sbs/; Alexandrov et al. 2020, <i>Nature</i> 578:94–101).
    /// </summary>
    /// <param name="signatureLabel">A COSMIC SBS signature label.</param>
    /// <returns>The mapped <see cref="MutationalProcess"/>, or <see cref="MutationalProcess.Unknown"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="signatureLabel"/> is null.</exception>
    public static MutationalProcess GetMutationalProcess(string signatureLabel)
    {
        ArgumentNullException.ThrowIfNull(signatureLabel);
        if (SbsToProcess.TryGetValue(signatureLabel, out MutationalProcess process))
        {
            return process;
        }

        return SignatureLabelAliases.TryGetValue(NormalizeSignatureLabel(signatureLabel), out string? current)
            && SbsToProcess.TryGetValue(current, out process)
                ? process
                : MutationalProcess.Unknown;
    }

    /// <summary>
    /// The aggregated activity of one mutational process within a tumour sample, produced by
    /// <see cref="ClassifyMutationalProcess"/>.
    /// </summary>
    /// <param name="Process">The mutational process (aetiology).</param>
    /// <param name="Contribution">
    /// The summed normalized relative contribution of all of this process's signatures that survived the
    /// per-signature cutoff (a fraction in [0, 1]). Source: additive deconstructSigs weights (Rosenthal 2016).
    /// </param>
    public readonly record struct ProcessActivity(MutationalProcess Process, double Contribution);

    /// <summary>
    /// The result of classifying which mutational processes are active in a tumour sample.
    /// </summary>
    /// <param name="ActiveProcesses">
    /// The active processes (those with at least one surviving signature), in descending contribution order
    /// then by process for deterministic ordering. Empty when no signature survives the cutoff.
    /// </param>
    /// <param name="DominantProcess">
    /// The active process with the largest aggregated contribution, or <see cref="MutationalProcess.Unknown"/>
    /// when no process is active.
    /// </param>
    public readonly record struct MutationalProcessClassification(
        IReadOnlyList<ProcessActivity> ActiveProcesses,
        MutationalProcess DominantProcess);

    /// <summary>
    /// Classifies the mutational processes active in a tumour from per-signature exposures (activities).
    /// <para>
    /// The exposures are first converted to normalized relative contributions (each divided by their sum,
    /// so they sum to 1) per deconstructSigs ("the weights W are normalized between 0 and 1"). A signature
    /// is then declared present/active only when its normalized contribution is at least
    /// <paramref name="contributionCutoff"/> (default 6%); contributions below the cutoff are dropped, so
    /// the surviving contributions can sum to less than 1 (Rosenthal et al. 2016, deconstructSigs:
    /// "any signature with Wᵢ &lt; 6% is excluded"; <c>weights[weights &lt; signature.cutoff] &lt;- 0</c>).
    /// Each surviving signature is mapped to its mutational process via the COSMIC SBS aetiology map
    /// (<see cref="GetMutationalProcess"/>), and the per-signature contributions are summed per process.
    /// The dominant process is the active process with the largest aggregated contribution.
    /// </para>
    /// <para>
    /// Reference signature <i>profiles</i> are caller-supplied elsewhere (e.g. COSMIC SBS matrices used by
    /// <see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/>); this method
    /// consumes only the resulting exposures and their COSMIC labels.
    /// </para>
    /// Sources: Rosenthal R. et al. (2016), <i>Genome Biology</i> 17:31
    /// (https://doi.org/10.1186/s13059-016-0893-4); COSMIC SBS catalogue
    /// (https://cancer.sanger.ac.uk/signatures/sbs/); Alexandrov L.B. et al. (2020), <i>Nature</i> 578:94–101.
    /// </summary>
    /// <param name="exposures">
    /// Per-signature exposures as (COSMIC SBS label, non-negative activity) pairs. Activities are arbitrary
    /// non-negative magnitudes (mutation counts or proportions); they are normalized internally.
    /// </param>
    /// <param name="contributionCutoff">
    /// Minimum normalized relative contribution (strict lower bound is a contribution that is &lt; this value)
    /// for a signature to be active; default <see cref="DefaultSignatureContributionCutoff"/> (0.06).
    /// </param>
    /// <returns>The active processes (descending contribution) and the dominant process.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="exposures"/> (or a label) is null.</exception>
    /// <exception cref="ArgumentException">An exposure is negative.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="contributionCutoff"/> is outside [0, 1).</exception>
    public static MutationalProcessClassification ClassifyMutationalProcess(
        IReadOnlyList<(string Signature, double Exposure)> exposures,
        double contributionCutoff = DefaultSignatureContributionCutoff)
    {
        ArgumentNullException.ThrowIfNull(exposures);

        if (double.IsNaN(contributionCutoff) || contributionCutoff < 0.0 || contributionCutoff >= 1.0)
        {
            throw new ArgumentOutOfRangeException(
                nameof(contributionCutoff), contributionCutoff,
                "The contribution cutoff must be in the half-open interval [0, 1).");
        }

        double total = 0.0;
        for (int i = 0; i < exposures.Count; i++)
        {
            (string signature, double exposure) = exposures[i];
            ArgumentNullException.ThrowIfNull(signature);
            if (!double.IsFinite(exposure) || exposure < 0.0)
            {
                // +infinity made every contribution exposure/infinity = 0 (NaN for the infinite one itself), so a
                // sample with an infinite exposure was reported as having no active process at all.
                throw new ArgumentException("Exposures must be finite and non-negative.", nameof(exposures));
            }

            total += exposure;
        }

        if (!double.IsFinite(total))
        {
            // Finite exposures whose sum overflows: every contribution would be 0 and the result silently empty.
            throw new ArgumentException(
                "The exposures add up to more than a double can hold; scale them down.", nameof(exposures));
        }

        var empty = new MutationalProcessClassification(
            Array.Empty<ProcessActivity>(), MutationalProcess.Unknown);

        // Σ exposure = 0 ⇒ normalization undefined ⇒ no active processes (INV-5).
        if (total <= 0.0)
        {
            return empty;
        }

        // Per-signature normalized contribution, cutoff, then aggregate surviving contributions by process.
        var byProcess = new Dictionary<MutationalProcess, double>();
        foreach ((string signature, double exposure) in exposures)
        {
            double contribution = exposure / total;
            if (contribution < contributionCutoff || contribution <= 0.0)
            {
                // deconstructSigs: weights[weights < signature.cutoff] <- 0; a zero weight is an absent
                // signature, so it never activates a process even when the cutoff is 0.
                continue;
            }

            MutationalProcess process = GetMutationalProcess(signature);
            if (process == MutationalProcess.Unknown)
            {
                continue; // unmapped-aetiology signatures contribute to no recognized process (COSMIC)
            }

            byProcess.TryGetValue(process, out double accumulated);
            byProcess[process] = accumulated + contribution;
        }

        if (byProcess.Count == 0)
        {
            return empty;
        }

        // Deterministic order: descending contribution, then by process enum for ties.
        var active = byProcess
            .Select(kv => new ProcessActivity(kv.Key, kv.Value))
            .OrderByDescending(p => p.Contribution)
            .ThenBy(p => p.Process)
            .ToArray();

        return new MutationalProcessClassification(active, active[0].Process);
    }

    #endregion


    #region Tumor Gene Expression Outlier / Signature Score (ONCO-EXPR-001)

    /// <summary>
    /// Direction of an expression outlier relative to the reference cohort.
    /// </summary>
    public enum ExpressionDirection
    {
        /// <summary>z &gt; +threshold — expression is elevated versus the reference cohort (overexpressed).</summary>
        Over,

        /// <summary>z &lt; −threshold — expression is reduced versus the reference cohort (underexpressed).</summary>
        Under,
    }

    /// <summary>
    /// A single gene whose sample expression is an outlier relative to its reference cohort.
    /// </summary>
    /// <param name="Gene">Gene identifier.</param>
    /// <param name="ZScore">The expression z-score z = (value − μ)/σ of the gene in this sample.</param>
    /// <param name="Direction">Whether the gene is over- or under-expressed (sign of the z-score).</param>
    public readonly record struct ExpressionOutlier(string Gene, double ZScore, ExpressionDirection Direction);

    /// <summary>
    /// Computes the expression z-score of a single sample value relative to a reference cohort:
    /// z = (value − μ) / σ, where μ is the arithmetic mean and σ is the <b>sample</b> standard deviation
    /// (divisor n − 1) of the cohort.
    /// </summary>
    /// <remarks>
    /// Source: cBioPortal mRNA z-score normalization specification
    /// (https://docs.cbioportal.org/z-score-normalization-script/) — z = "(r - mu)/sigma where r is the raw
    /// expression value, and mu and sigma are the mean and standard deviation". The reference implementation
    /// <c>NormalizeExpressionLevels.java</c> (cbioportal-core) computes σ with divisor (n − 1)
    /// (<c>std = std/(double)(v.length-1)</c>), i.e. the sample standard deviation, skips missing reference values, and
    /// reports NA when σ = 0. For z-scores over a cohort see <see cref="CalculateDiploidExpressionZScores"/> and
    /// <see cref="CalculateAllSampleExpressionZScores"/>.
    /// </remarks>
    /// <param name="value">The sample expression value (raw <c>r</c>) on a normalization scale.</param>
    /// <param name="referenceCohort">Reference expression values for this gene; NaN = missing (skipped), at least two values
    /// required.</param>
    /// <returns>The z-score of <paramref name="value"/> relative to the cohort.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="referenceCohort"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// The cohort has no defined z-score (NA in the reference implementation): fewer than two values, a standard deviation
    /// of 0, or an infinite value.
    /// </exception>
    public static double CalculateExpressionZScore(double value, IReadOnlyList<double> referenceCohort)
    {
        ArgumentNullException.ThrowIfNull(referenceCohort);

        if (!TryGetExpressionReference(referenceCohort, populationDeviation: false, out double mean, out double sd))
        {
            throw new ArgumentException(
                "Reference cohort must contain at least two different finite values (standard deviation > 0).",
                nameof(referenceCohort));
        }

        return (value - mean) / sd;
    }

    /// <summary>
    /// Identifies genes whose sample expression is an outlier relative to per-gene reference cohorts, using
    /// the z-score rule z &gt; +threshold (overexpressed) or z &lt; −threshold (underexpressed).
    /// </summary>
    /// <remarks>
    /// Source: cBioPortal FAQ (https://docs.cbioportal.org/user-guide/faq/) — "samples with expression
    /// z-scores &gt;2 or &lt;-2 in any queried genes are considered altered." The default threshold is 2.0
    /// (<see cref="DefaultExpressionOutlierThreshold"/>); the comparison is strict, so |z| = threshold is not
    /// reported as an outlier. A gene whose z-score is NA (missing sample value, or a cohort with fewer than two values or no
    /// spread) is not an outlier and does not affect the other genes, as in cBioPortal's
    /// <c>NormalizeExpressionLevels.java</c>.
    /// </remarks>
    /// <param name="sampleExpression">The sample's expression value per gene.</param>
    /// <param name="referenceCohorts">Per-gene reference cohort values; must contain every gene in the sample.</param>
    /// <param name="threshold">Absolute z-score threshold (must be positive). Default 2.0.</param>
    /// <returns>The outlier genes, in the iteration order of <paramref name="sampleExpression"/>.</returns>
    /// <exception cref="ArgumentNullException">Either dictionary is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is not positive, or NaN.</exception>
    /// <exception cref="ArgumentException">A sampled gene has no entry in <paramref name="referenceCohorts"/>.</exception>
    public static IReadOnlyList<ExpressionOutlier> IdentifyOutlierGenes(
        IReadOnlyDictionary<string, double> sampleExpression,
        IReadOnlyDictionary<string, IReadOnlyList<double>> referenceCohorts,
        double threshold = DefaultExpressionOutlierThreshold)
    {
        ArgumentNullException.ThrowIfNull(sampleExpression);
        ArgumentNullException.ThrowIfNull(referenceCohorts);

        if (!(threshold > 0.0))
        {
            throw new ArgumentOutOfRangeException(
                nameof(threshold), threshold, "Outlier threshold must be positive.");
        }

        var outliers = new List<ExpressionOutlier>();

        foreach (KeyValuePair<string, double> entry in sampleExpression)
        {
            if (!referenceCohorts.TryGetValue(entry.Key, out IReadOnlyList<double>? cohort))
            {
                throw new ArgumentException(
                    $"No reference cohort supplied for gene '{entry.Key}'.", nameof(referenceCohorts));
            }

            if (!TryGetExpressionReference(cohort, populationDeviation: false, out double mean, out double sd))
            {
                continue; // z = NA
            }

            double z = (entry.Value - mean) / sd;

            // Strict thresholds: z > +t ⇒ over, z < −t ⇒ under; |z| = t is not an outlier (cBioPortal FAQ).
            if (z > threshold)
            {
                outliers.Add(new ExpressionOutlier(entry.Key, z, ExpressionDirection.Over));
            }
            else if (z < -threshold)
            {
                outliers.Add(new ExpressionOutlier(entry.Key, z, ExpressionDirection.Under));
            }
        }

        return outliers;
    }

    /// <summary>
    /// Computes the combined z-score (gene-signature / pathway activity score) over a set of member-gene
    /// z-scores: a = (Σᵢ zᵢ) / √k, where k is the number of member genes.
    /// </summary>
    /// <remarks>
    /// Source: Lee E. et al. (2008), "Inferring Pathway Activity toward Precise Disease Classification",
    /// PLoS Comput Biol 4(11):e1000217 (https://doi.org/10.1371/journal.pcbi.1000217) — the per-gene
    /// z-scores of a gene set are "averaged into a combined z-score … the square root of the number of member
    /// genes is used in the denominator to stabilize the variance of the mean." Corroborated by the GSVA
    /// "combined z-score" method. Member z-scores are caller-supplied (e.g. from
    /// <see cref="CalculateExpressionZScore"/>); the signature gene set is caller-defined.
    /// </remarks>
    /// <param name="memberZScores">The per-gene z-scores of the signature's member genes (k ≥ 1).</param>
    /// <returns>The combined z-score activity a = (Σ z) / √k.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="memberZScores"/> is null.</exception>
    /// <exception cref="ArgumentException">The signature is empty (k = 0; the score is undefined).</exception>
    public static double CalculateSignatureScore(IReadOnlyList<double> memberZScores)
    {
        ArgumentNullException.ThrowIfNull(memberZScores);

        int k = memberZScores.Count;
        if (k == 0)
        {
            throw new ArgumentException(
                "Signature must contain at least one member gene z-score.", nameof(memberZScores));
        }

        double sum = 0.0;
        for (int i = 0; i < k; i++)
        {
            sum += memberZScores[i];
        }

        return sum / Math.Sqrt(k);
    }

    #endregion
}
