namespace Seqeron.Genomics.Analysis;

public static partial class RnaSecondaryStructure
{
    #region Partition function (McCaskill 1990 on the Turner 2004 model)

    /// <summary>
    /// Result of the McCaskill (1990) equilibrium partition-function computation on the Turner 2004
    /// nearest-neighbour model — the counterpart of ViennaRNA 2.7.2 <c>fc.pf()</c> + <c>fc.bpp()</c> +
    /// <c>fc.mfe()</c> + <c>fc.pr_structure()</c> + <c>fc.mean_bp_distance()</c> + <c>fc.centroid()</c>.
    /// </summary>
    /// <param name="PartitionFunction">
    /// Z = Σ_S exp(−E(S)/RT) over every pseudoknot-free structure S of the sequence (the open chain, E = 0, is one term,
    /// so Z ≥ 1). It is <c>+∞</c> when it exceeds the range of a double (≈ e^709; very long or very cold ensembles) —
    /// use <see cref="LogPartitionFunction"/> / <see cref="EnsembleFreeEnergy"/>, which are always finite.
    /// </param>
    /// <param name="BasePairProbabilities">
    /// P[(i,j)] = (Σ_{S ∋ (i,j)} exp(−E(S)/RT)) / Z, the equilibrium probability that 0-based positions i &lt; j pair
    /// (McCaskill's outside recursion; ViennaRNA <c>bpp()</c>). Only pairs with P &gt; 0 are listed.
    /// </param>
    /// <param name="EnsembleFreeEnergy">
    /// G = −RT·ln Z (kcal/mol), ViennaRNA's <c>pf()</c> energy; G ≤ MFE.
    /// </param>
    /// <param name="LogPartitionFunction">ln Z (finite).</param>
    /// <param name="UnpairedProbabilities">
    /// p_unpaired[i] = 1 − Σ_j P[(i,j)] over both i&lt;j and j&lt;i (one entry per position), so
    /// p_unpaired[i] + Σ_j P(i,j) = 1.
    /// </param>
    /// <param name="MfeStructure">Dot-bracket of the minimum-free-energy structure (<see cref="CalculateMfeStructure"/>).</param>
    /// <param name="MfeFreeEnergy">Its free energy (kcal/mol, ViennaRNA <c>mfe()</c>).</param>
    /// <param name="MfeProbability">
    /// Boltzmann probability of the MFE structure within the ensemble, exp((G − E_mfe)/RT) (ViennaRNA <c>pr_structure(mfe_struct)</c>).
    /// </param>
    /// <param name="EnsembleDiversity">
    /// Mean base-pair distance of the ensemble ⟨d⟩ = 2·Σ_{i&lt;j} P(i,j)(1 − P(i,j)) (ViennaRNA <c>mean_bp_distance()</c>).
    /// </param>
    /// <param name="CentroidStructure">
    /// Centroid structure: every pair with P &gt; 0.5 (minimal mean base-pair distance to the ensemble; ViennaRNA <c>centroid()</c>).
    /// </param>
    /// <param name="Temperature">Absolute temperature (K) of the computation.</param>
    public readonly record struct PartitionFunctionResult(
        double PartitionFunction,
        IReadOnlyDictionary<(int I, int J), double> BasePairProbabilities,
        double EnsembleFreeEnergy,
        double LogPartitionFunction,
        IReadOnlyList<double> UnpairedProbabilities,
        string MfeStructure,
        double MfeFreeEnergy,
        double MfeProbability,
        double EnsembleDiversity,
        string CentroidStructure,
        double Temperature);

    /// <summary>
    /// Result of the McCaskill (1990) partition function evaluated on the SAME Turner-2004
    /// nearest-neighbour energy model used by <see cref="CalculateMinimumFreeEnergy"/>:
    /// the Boltzmann-weighted sum over the full ensemble of pseudoknot-free secondary
    /// structures, the equilibrium base-pair probabilities, the per-base unpaired
    /// probabilities, and the ensemble free energy.
    /// </summary>
    /// <param name="PartitionFunction">
    /// Z = Σ_S exp(−E(S)/RT) over every admissible structure S, E(S) scored with the Turner-2004
    /// model (McCaskill JS 1990, Biopolymers 29:1105; Lorenz et al. 2011, ViennaRNA). Z ≥ 1
    /// (the open chain, E = 0, is always one term).
    /// </param>
    /// <param name="BasePairProbabilities">
    /// P[(i,j)] = (Σ_{S ∋ (i,j)} exp(−E(S)/RT)) / Z, the equilibrium probability that 0-based
    /// positions i &lt; j pair, via the inside/outside recursion. Only pairs with P &gt; 0 are listed.
    /// </param>
    /// <param name="UnpairedProbabilities">
    /// p_unpaired[i] = 1 − Σ_j P[(i,j)] (summed over both i&lt;j and j&lt;i), the equilibrium
    /// probability that 0-based position i is unpaired (Lorenz et al. 2011). One entry per position.
    /// </param>
    /// <param name="EnsembleFreeEnergy">
    /// ΔG_ensemble = −RT·ln Z (kcal/mol). By the laws of statistical mechanics this is a lower
    /// bound on the MFE returned by <see cref="CalculateMinimumFreeEnergy"/> for the same input.
    /// </param>
    public readonly record struct UnpairedProbabilityResult(
        double PartitionFunction,
        IReadOnlyDictionary<(int I, int J), double> BasePairProbabilities,
        IReadOnlyList<double> UnpairedProbabilities,
        double EnsembleFreeEnergy);

    // ViennaRNA model default sfact (model.c): the partition-function scale is chosen so that the largest Boltzmann
    // factor, exp(−MFE/RT), is divided out by sfact·MFE spread evenly over the nucleotides.
    private const double PfScaleFactor = 1.07;

    // "No such column" for the first-column bounds: far above every index, and small enough that adding 1 cannot overflow.
    private const int NoCol = int.MaxValue / 2;

    // Scaled inside matrices (ViennaRNA pf_scale): every quantity for a stretch of k nucleotides is stored multiplied
    // by us^k (us = 1/pf_scale ≤ 1), which keeps all intermediate values of long sequences inside the double range.
    private sealed class PfInside<T> where T : struct, IPfNumber<T>
    {
        public required int N;
        public required int Stride;     // band width: cell (i,j) lives at i*Stride + (j−i); pairs span at most Stride nucleotides
        public required T Us;
        public required T[] Usp;   // Usp[k] = Us^k
        public required T[] V;     // V̂(i,j)  pair (i,j) closes the structure
        public required T[] Wm;    // ŴM(i,j) multiloop segment with ≥ 1 branch
        public required T[] Wm1;   // ŴM1(i,j) multiloop segment with exactly 1 branch starting at i
        public required T[] Wl;    // Wl[j] = Ŵ of the prefix of length j (positions 0..j−1), Wl[0] = 1
        // Where the multiloop tables are non-zero (exact sparsity bounds, see NoCol): the first column of each row and the last
        // start of each column holding a positive ŴM / ŴM1 value. The split loops visit only the range these bounds allow.
        public required int[] WmFirstCol;     // smallest j with ŴM(i,j) > 0
        public required int[] Wm1FirstCol;    // smallest j with ŴM1(i,j) > 0
        public required int[] Wm1LastStart;   // largest i with ŴM1(i,j) > 0
        public required int[] WmLastStart;    // largest i with ŴM(i,j) > 0
        public T ZScaled => Wl[N];
        public int Ix(int i, int j) => i * Stride + (j - i);
    }

    /// <summary>
    /// Computes the McCaskill (1990) equilibrium partition function Z of the full ensemble of pseudoknot-free
    /// secondary structures on the Turner 2004 nearest-neighbour model — the SAME energy model as
    /// <see cref="CalculateMinimumFreeEnergy"/> (ViennaRNA 2.7.2 <c>RNAfold -p</c>, d2 dangles) — together with the
    /// equilibrium base-pair probabilities, unpaired probabilities, ensemble free energy, MFE structure and its
    /// probability, ensemble diversity and centroid structure.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Every place the MFE recursion takes a <c>min</c> and ADDS a loop energy ΔG, the partition function takes a
    /// <c>sum</c> and MULTIPLIES by exp(−ΔG/RT) of the same <see cref="TurnerModel"/> loop energy. The decomposition is
    /// unambiguous (every structure has exactly one derivation; multiloop branches go through a single-branch matrix as
    /// in ViennaRNA's <c>qm1</c>), so Z = Σ_S exp(−E(S)/RT) over exactly the structures the MFE folder explores. Base-pair
    /// probabilities use McCaskill's inside/outside recursion on the same grammar (O(n³) time, O(n²) memory).
    /// </para>
    /// <para>
    /// Numerical stability: all matrices are scaled per nucleotide (ViennaRNA <c>pf_scale</c> from the MFE,
    /// <c>sfact</c> = 1.07), so n = 2000 and beyond neither overflows nor underflows; Z itself is reported as a double
    /// (+∞ beyond ≈ e^709) next to its logarithm. The partition function agrees with ViennaRNA <c>fc.pf()</c> up to the
    /// documented parameter rounding of ViennaRNA's default file (NNDB values are used here).
    /// </para>
    /// <para>
    /// Temperature: <paramref name="temperature"/> rescales every Turner 2004 parameter with its enthalpy exactly like
    /// ViennaRNA (<c>md.temperature</c>, see <see cref="TurnerModel"/>), and RT = 1.98717e-3·T kcal/mol — not just RT.
    /// </para>
    /// </remarks>
    /// <param name="sequence">RNA (or DNA; T read as U) sequence; case-insensitive. Characters other than A/C/G/U/T (N, IUPAC, gaps) never pair.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <param name="cancellationToken">
    /// Observed once per DP span of the MFE fill, the inside fill and the outside recursion (each span is a row of cells; far
    /// below 1 % of the cost); a cancelled token throws <see cref="OperationCanceledException"/> promptly.
    /// </param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> is not a positive finite number.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static PartitionFunctionResult CalculatePartitionFunction(
        string sequence, int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var model = ModelFor(temperature);
        minLoopSize = ClampMinLoop(minLoopSize);

        string seq = NormalizeRna(sequence);
        int n = seq.Length;
        var mfe = CalculateMfeStructure(seq, minLoopSize, temperature, cancellationToken);
        var noPairs = new Dictionary<(int, int), double>();

        byte[] s = TurnerModel.Encode(seq);
        if (!HasPairablePositions(s, minLoopSize))
        {
            // No pair can form (sequence too short, or no two bases that pair at a hairpin-admissible distance):
            // only the open chain (Z = 1), every base unpaired.
            var allUnpaired = new double[n];
            Array.Fill(allUnpaired, 1.0);
            return new PartitionFunctionResult(1.0, noPairs, 0.0, 0.0, allUnpaired,
                mfe.DotBracket, mfe.FreeEnergy, 1.0, 0.0, new string('.', n), temperature);
        }

        double rt = model.RT;

        if (FillScaledInside(model, s, n, minLoopSize, mfe.FreeEnergy, ct: cancellationToken) is not var (inside, logUs))
            return GroundStateEnsemble(mfe, n, rt, temperature);

        double zScaled = inside.ZScaled.Value, usN = inside.Usp[n].Value;
        double logZ = Math.Log(zScaled) - n * logUs;
        double z = usN > 1e-290 && double.IsFinite(zScaled / usN) ? zScaled / usN : Math.Exp(logZ);
        double g = -rt * logZ + 0.0; // + 0.0 turns −0 into +0 for Z = 1

        PfDouble[] prob = ComputeOutside(model, s, n, minLoopSize, inside,
            GlobalExteriorOutside(model, s, n, minLoopSize, inside), inside.ZScaled, ct: cancellationToken).Prob;

        var bpp = new Dictionary<(int I, int J), double>();
        var paired = new double[n];
        double diversity = 0.0;
        var centroid = new char[n];
        Array.Fill(centroid, '.');
        for (int i = 0; i < n; i++)
            for (int j = i + minLoopSize + 1; j < n; j++)
            {
                double p = prob[inside.Ix(i, j)].Value;
                if (!(p > 0)) continue;
                if (p > 1) p = 1; // round-off guard
                bpp[(i, j)] = p;
                paired[i] += p;
                paired[j] += p;
                diversity += p * (1 - p);
                if (p > 0.5) { centroid[i] = '('; centroid[j] = ')'; }
            }

        var unpaired = new double[n];
        for (int i = 0; i < n; i++) unpaired[i] = Math.Clamp(1.0 - paired[i], 0.0, 1.0);

        double mfeProbability = Math.Min(1.0, Math.Exp((g - mfe.FreeEnergy) / rt));

        return new PartitionFunctionResult(z, bpp, g, logZ, unpaired, mfe.DotBracket, mfe.FreeEnergy,
            mfeProbability, 2.0 * diversity, new string(centroid), temperature);
    }

    // The one scaled inside fill for a known MFE: pf_scale from that MFE; a pathological ensemble that still leaves the
    // double range is retried with other sfact values. Null when every scale fails (T → 0): the caller takes the ground
    // state, never a silent NaN or 0.
    private static (PfInside<PfDouble> Inside, double LogUs)? FillScaledInside(
        TurnerModel m, byte[] s, int n, int minLoopSize, double mfeEnergy,
        int forbiddenStart = -1, int forbiddenEnd = -1, CancellationToken ct = default)
    {
        foreach (double sfact in new[] { PfScaleFactor, 1.0, 0.9, 1.2 })
        {
            double logUs = sfact * mfeEnergy / (m.RT * n);
            var inside = FillPartitionInside(m, s, n, minLoopSize, new PfDouble(Math.Exp(logUs)), forbiddenStart, forbiddenEnd, ct: ct);
            if (double.IsFinite(inside.ZScaled.Value) && inside.ZScaled.Value > 0) return (inside, logUs);
        }
        return null;
    }

    // T → 0 limit: when a single loop's Boltzmann weight already exceeds the double range (RT below ≈ 0.01 kcal/mol,
    // i.e. a few Kelvin) the ensemble is the ground state — G = MFE, ln Z = −MFE/RT, the MFE structure has probability 1
    // (ties between degenerate ground states are not resolved).
    private static PartitionFunctionResult GroundStateEnsemble(MfeStructure mfe, int n, double rt, double temperature)
    {
        double logZ = -mfe.FreeEnergy / rt;
        double z = logZ < 709.0 ? Math.Exp(logZ) : double.PositiveInfinity;
        var bpp = new Dictionary<(int I, int J), double>();
        var unpaired = new double[n];
        Array.Fill(unpaired, 1.0);
        foreach (var (a, b) in mfe.BasePairs)
        {
            bpp[(a, b)] = 1.0;
            unpaired[a] = 0.0;
            unpaired[b] = 0.0;
        }
        return new PartitionFunctionResult(z, bpp, mfe.FreeEnergy, logZ, unpaired, mfe.DotBracket,
            mfe.FreeEnergy, 1.0, 0.0, mfe.DotBracket, temperature);
    }

    /// <summary>
    /// Calculates the Boltzmann probability of a single structure within the ensemble:
    /// p(S) = exp(−E_S/RT) / exp(−E_ensemble/RT) = exp((E_ensemble − E_S)/RT), where E_ensemble = −RT·ln Z is the
    /// ensemble free energy (ViennaRNA <c>pr_structure</c> / <c>pr_energy</c>: <c>exp((dG − e)/kT)</c>), with
    /// RT = 1.98717e-3·T kcal/mol (ViennaRNA GASCONST). Evaluated in the exponent so that large |E| cannot overflow.
    /// </summary>
    /// <remarks>
    /// Source: McCaskill JS (1990) Biopolymers 29:1105-1119, p(P|S) = Z⁻¹·exp(−βE(P)); ViennaRNA 2.7.2
    /// <c>probabilities/probs_structures.c</c>.
    /// </remarks>
    /// <param name="structureEnergy">Free energy of the structure (kcal/mol).</param>
    /// <param name="ensembleEnergy">Ensemble free energy −RT·ln Z (kcal/mol), e.g. <see cref="PartitionFunctionResult.EnsembleFreeEnergy"/>.</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> is not a positive finite number.</exception>
    public static double CalculateStructureProbability(
        double structureEnergy, double ensembleEnergy, double temperature = DefaultTemperatureKelvin)
    {
        ValidateTemperature(temperature);

        double rt = TurnerModel.GasConstantCalPerMolK * temperature / 1000.0; // kcal/mol
        return Math.Exp((ensembleEnergy - structureEnergy) / rt);
    }

    /// <summary>
    /// The McCaskill (1990) partition function on the Turner-2004 model reduced to the quantities of
    /// <see cref="UnpairedProbabilityResult"/>; identical to the corresponding fields of
    /// <see cref="CalculatePartitionFunction"/> (same engine).
    /// </summary>
    /// <param name="rnaSequence">RNA (or DNA; T read as U) sequence; case-insensitive.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3; smaller is clamped to 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <param name="cancellationToken">Observed once per DP span; see <see cref="CalculatePartitionFunction"/>.</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> is not a positive finite number.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static UnpairedProbabilityResult CalculateUnpairedProbabilities(
        string rnaSequence, int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        var r = CalculatePartitionFunction(rnaSequence ?? string.Empty, minLoopSize, temperature, cancellationToken);
        return new UnpairedProbabilityResult(r.PartitionFunction, r.BasePairProbabilities, r.UnpairedProbabilities, r.EnsembleFreeEnergy);
    }

    /// <summary>
    /// TargetScan/Agarwal-2015 structural accessibility (SA): the equilibrium probability that a
    /// contiguous window of <paramref name="windowLength"/> nucleotides ending at
    /// <paramref name="windowEnd"/> (0-based, inclusive) is entirely unpaired, computed EXACTLY
    /// from the Turner-2004 McCaskill partition function as Z_open(window) / Z, where
    /// Z_open(window) is the partition function over structures in which no base pair is incident
    /// to any position of the window (every base in the window unpaired).
    /// </summary>
    /// <remarks>
    /// RNAplfold (<c>RNAplfold -L 40 -W 80 -u 20</c> in <c>targetscan_70_context_scores.pl</c>,
    /// <c>runRNAplfold_all_UTRs</c>) reports, in row <c>i</c> column <c>L</c> of the <c>_lunp</c>
    /// file, the probability that the length-<c>L</c> stretch ENDING at position <c>i</c> is
    /// unpaired (RNAplfold man page; Bernhart et al. 2006). TargetScan's <c>getSA_contribution</c>
    /// reads column index 13 of that row (the 14th unpaired-probability column → <c>L = 14</c>)
    /// at the row 7 nt downstream of the seed-match start, i.e. the unpaired probability of the
    /// 14-nt region centred on the match to miRNA nucleotides 7–8 (Agarwal et al. 2015, eLife
    /// 4:e05005, Fig 4A: "the log10 value of the unpaired probability for a 14-nt region centered
    /// on the match to miRNA nucleotides 7 and 8"). The joint region-unpaired probability is the
    /// exact McCaskill ensemble quantity Z_open/Z.
    /// <para>
    /// Scope: the ensemble is the WHOLE sequence — the value ViennaRNA's <c>RNAplfold -u</c> reports for window
    /// W ≥ n and maximum pair span L ≥ n (verified against <c>RNA.pfl_fold_up(seq, u, n, n)</c> and against the exact
    /// hard-constraint ratio exp(−(G_constrained − G_ensemble)/RT), 600 random queries, |Δ| ≤ 1e-3). It is NOT RNAplfold's
    /// local average over sliding windows (W &lt; n, L &lt; n, Bernhart et al. 2006), which depends on the window
    /// and span limits: that is <see cref="CalculateWindowedUnpairedProbabilities"/> / <see cref="CalculateWindowedPartition"/>
    /// (identical to this method for W = L = n); the joint probability is also NOT the product of the per-base
    /// unpaired probabilities of <see cref="CalculateUnpairedProbabilities"/>.
    /// </para>
    /// </remarks>
    /// <param name="rnaSequence">RNA (or DNA; T read as U) sequence; case-insensitive.</param>
    /// <param name="windowEnd">0-based inclusive index of the last nucleotide of the unpaired window.</param>
    /// <param name="windowLength">Length of the unpaired window (TargetScan uses 14).</param>
    /// <param name="minLoopSize">Minimum hairpin loop size (NNDB minimum 3).</param>
    /// <param name="temperature">Absolute temperature in Kelvin (default 310.15 K = 37 °C).</param>
    /// <param name="cancellationToken">Observed once per DP span of the two inside fills; see <see cref="CalculatePartitionFunction"/>.</param>
    /// <returns>P(window entirely unpaired) ∈ [0,1]; 1.0 when no pair can form at all. In the T → 0 limit, where no
    /// Boltzmann weight fits a double, exp(−(MFE_unpaired − MFE)/RT) (ties between ground states are not resolved).</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> ≤ 0, or the window does not fit in the sequence.</exception>
    /// <exception cref="ArgumentException">The sequence is longer than 46340 nt (the O(n²) tables would exceed the largest array).</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static double CalculateRegionUnpairedProbability(
        string rnaSequence, int windowEnd, int windowLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        return Math.Exp(LogRegionUnpairedProbability(
            rnaSequence, windowEnd, windowLength, minLoopSize, temperature, cancellationToken));
    }

    // A scaled partition function below this is too close to the subnormal range to be trusted (terms get lost, or the
    // value sticks at the smallest subnormal): it is refilled at another scale.
    private const double PfUnderflowGuard = 1e-250;

    // ln P(region unpaired) ≤ 0, kept in the log domain so that ΔG_open stays finite where P underflows a double.
    private static double LogRegionUnpairedProbability(
        string rnaSequence, int windowEnd, int windowLength, int minLoopSize, double temperature, CancellationToken ct)
    {
        var model = ModelFor(temperature);
        if (windowLength <= 0)
            throw new ArgumentOutOfRangeException(nameof(windowLength), "Window length must be positive.");
        minLoopSize = ClampMinLoop(minLoopSize);

        string seq = NormalizeRna(rnaSequence);
        int n = seq.Length;

        // Compared without forming windowEnd − windowLength + 1 first, which wraps for extreme arguments.
        if (windowEnd < 0 || windowEnd >= n || windowLength > windowEnd + 1)
            throw new ArgumentOutOfRangeException(nameof(windowEnd),
                "The unpaired window must lie entirely within the sequence.");
        int windowStart = windowEnd - windowLength + 1;

        byte[] s = TurnerModel.Encode(seq);
        if (!HasPairablePositions(s, minLoopSize))
            return 0.0; // no pair can form anywhere → the region is unpaired with probability 1.

        double mfe = MinimumEnergy(model, s, n, minLoopSize, ct: ct);
        double ConstrainedMfe() => MinimumEnergy(model, s, n, minLoopSize, windowStart, windowEnd, ct);

        if (FillScaledInside(model, s, n, minLoopSize, mfe, ct: ct) is var (all, logUs))
        {
            double logZ = Math.Log(all.ZScaled.Value) - n * logUs;

            // Z_open: the same partition function with EVERY base in the window forbidden from pairing. At the same scale
            // it cancels in the ratio and cannot overflow (Z_open ≤ Z).
            double zOpen = FillPartitionInside(model, s, n, minLoopSize, all.Us, windowStart, windowEnd, ct: ct).ZScaled.Value;
            if (zOpen > PfUnderflowGuard)
                return Math.Min(0.0, Math.Log(zOpen) - n * logUs - logZ); // round-off guard
            if (FillScaledInside(model, s, n, minLoopSize, ConstrainedMfe(), windowStart, windowEnd, ct) is var (open, logUsOpen))
                return Math.Min(0.0, Math.Log(open.ZScaled.Value) - n * logUsOpen - logZ);
        }

        // T → 0 (no scale fits a double): both ensembles are their ground states, as in GroundStateEnsemble.
        return Math.Min(0.0, -(ConstrainedMfe() - mfe) / model.RT);
    }

    /// <summary>
    /// Opening energy ΔG_open = −RT·ln P(region unpaired) (kcal/mol): the free-energy cost of making the region
    /// single-stranded in the equilibrium ensemble (Kertesz et al. 2007, Nat Genet 39:1278, "ΔΔG_open" of the target
    /// site; RT = 1.98717e-3·T kcal/mol, ViennaRNA GASCONST). 0 when the region is always unpaired. It is computed from
    /// ln P, so it stays finite when P itself is too small for a double (the unpaired region is always admissible).
    /// </summary>
    /// <remarks>
    /// Kertesz's ΔΔG_open is ΔG_open(site) minus the same quantity when the site is unconstrained; here it is the
    /// ensemble term only (ΔG_constrained − ΔG_ensemble = −RT·ln(Z_open/Z)), identical to ViennaRNA
    /// <c>G_constrained − G_ensemble</c> with the region hard-constrained unpaired.
    /// </remarks>
    /// <inheritdoc cref="CalculateRegionUnpairedProbability"/>
    public static double CalculateRegionOpeningEnergy(
        string rnaSequence, int windowEnd, int windowLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        double logP = LogRegionUnpairedProbability(rnaSequence, windowEnd, windowLength, minLoopSize, temperature, cancellationToken);
        double rt = TurnerModel.GasConstantCalPerMolK * temperature / 1000.0;
        return -rt * logP + 0.0; // + 0.0 turns −0 into +0
    }

    /// <summary>
    /// Fills the scaled inside matrices V̂/ŴM/ŴM1/Ŵ — the Boltzmann-domain mirror of <see cref="FillDp"/>. With
    /// <paramref name="forbiddenStart"/> ≤ <paramref name="forbiddenEnd"/> every pair incident to that window is excluded.
    /// </summary>
    /// <remarks>
    /// Unambiguous decomposition of the SAME energy model as FillDp (d2 dangles, linear multiloop, ML_base = 0 ⇒ an
    /// unpaired multiloop nucleotide has weight 1), each term carrying the scale us per nucleotide it spans:
    /// <code>
    ///   ŴM1(i,j) = ŴM1(i,j−1)·us + V̂(i,j)·e^{−Mstem(i,j)/RT}                (one branch starting at i)
    ///   ŴM(i,j)  = Σ_k [ us^(k−i) + ŴM(i,k−1) ]·ŴM1(k,j)                      (≥ 1 branch)
    ///   V̂(i,j)  = e^{−H}·us^len + Σ e^{−I}·V̂(p,q)·us^(unpaired+2) + GGUC corr. + e^{−Mclose}·us²·Σ_k ŴM(i+1,k−1)·ŴM1(k,j−1)
    ///   Ŵ(j)     = Ŵ(j−1)·us + Σ_i Ŵ(i−1)·V̂(i,j)·e^{−Ext(i,j)/RT}
    /// </code>
    /// </remarks>
    private static PfInside<T> FillPartitionInside<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, T us,
        int forbiddenStart = -1, int forbiddenEnd = -1,
        int maxSpan = int.MaxValue, bool computeExterior = true, CancellationToken ct = default)
        where T : struct, IPfNumber<T>
    {
        const int MAXLOOP = Dp_MAXLOOP;
        double rt = m.RT;
        bool Forbidden(int p) => forbiddenStart <= forbiddenEnd && p >= forbiddenStart && p <= forbiddenEnd;

        var usp = new T[n + 3];
        usp[0] = T.One;
        for (int k = 1; k < usp.Length; k++) usp[k] = usp[k - 1] * us;

        // Band storage: only pairs spanning at most maxSpan (= L of RNAplfold) exist, so cell (i,j) is stored at
        // i*stride + (j−i). maxSpan ≥ n is the whole-sequence ensemble (stride n, all cells).
        int stride = Math.Max(1, Math.Min(n, maxSpan));
        int ix(int a, int b) => a * stride + (b - a);
        var v = new T[TableSize(n, stride)];
        var wm = new T[v.Length];
        var wm1 = new T[v.Length];
        var ggucWeight = T.Exp(-m.GgucCugg3Stack / rt);

        // Exact sparsity bounds of the multiloop tables (see PfInside.WmFirstCol): every cell a split loop reads is recorded
        // before the longer cell that reads it, and a split outside the bounds multiplies a zero and is `continue`d anyway.
        var wmFirstCol = new int[n];
        var wm1FirstCol = new int[n];
        var wm1LastStart = new int[n];
        var wmLastStart = new int[n];
        Array.Fill(wmFirstCol, NoCol);
        Array.Fill(wm1FirstCol, NoCol);
        Array.Fill(wm1LastStart, -1);
        Array.Fill(wmLastStart, -1);

        for (int span = minLoopSize + 2; span <= stride; span++)
        {
            ct.ThrowIfCancellationRequested(); // one poll per span (a row of n − span + 1 cells)
            for (int i = 0; i <= n - span; i++)
            {
                int j = i + span - 1;
                int ij = ix(i, j);

                if (TurnerModel.CanPair(s[i], s[j]) && !Forbidden(i) && !Forbidden(j))
                {
                    // Hairpin loop: all loop bases [i+1..j−1] unpaired.
                    var acc = T.Exp(-m.HairpinTerm(s, i, j) / rt) * usp[span];

                    // Stack / bulge / interior loop with inner pair (ip,jp).
                    for (int ip = i + 1; ip < j - 1 && ip - i - 1 <= MAXLOOP; ip++)
                    {
                        int jpMin = Math.Max(ip + 1, j - (MAXLOOP - (ip - i - 1)) - 1);
                        for (int jp = j - 1; jp >= jpMin; jp--)
                        {
                            var inner = v[ix(ip, jp)];
                            if (inner.IsNotPositive) continue;
                            double e = m.InteriorTerm(s, i, j, ip, jp);
                            if (e >= Dp_INF) continue;
                            acc += T.Exp(-e / rt) * inner * usp[(ip - i) + (j - jp)];
                        }
                    }

                    // Special GGUC/CUGG three-stack: replaces the three individual stacks (as FillDp does).
                    if (TurnerModel.IsSpecialGgucCuggStack(s, i, j) && v[ix(i + 1, j - 1)].IsPositive && v[ix(i + 2, j - 2)].IsPositive)
                    {
                        var inner3 = v[ix(i + 3, j - 3)];
                        if (inner3.IsPositive)
                            acc += (ggucWeight - T.Exp(-GgucSplitEnergy(m, s, i, j) / rt)) * inner3 * usp[6];
                    }

                    // Multiloop closed by (i,j): ≥ 2 branches inside.
                    T ml = default;
                    int kLo = Math.Max(i + 2, wmFirstCol[i + 1] + 1), kHi = Math.Min(j - 2, wm1LastStart[j - 1]);
                    for (int k = kLo; k <= kHi; k++)
                    {
                        var right = wm1[ix(k, j - 1)];
                        if (right.IsNotPositive) continue;
                        var left = wm[ix(i + 1, k - 1)];
                        if (left.IsPositive) ml += left * right;
                    }
                    if (ml.IsPositive)
                        acc += T.Exp(-m.MultiloopClosing(s, i, j) / rt) * ml * usp[2];

                    v[ij] = acc;
                }

                // ŴM1 / ŴM: multiloop parts, only meaningful for 0 < i, j < n−1 (neighbours exist).
                if (i > 0 && j < n - 1)
                {
                    T w1 = j - 1 >= i + minLoopSize + 1 ? wm1[ij - 1] * us : default;
                    if (v[ij].IsPositive) w1 += v[ij] * T.Exp(-m.MultiloopStem(s, i, j) / rt);
                    wm1[ij] = w1;
                    if (w1.IsPositive)
                    {
                        if (j < wm1FirstCol[i]) wm1FirstCol[i] = j;
                        if (i > wm1LastStart[j]) wm1LastStart[j] = i;
                    }

                    T w = default;
                    for (int k = i, kMax = Math.Min(j - minLoopSize - 1, wm1LastStart[j]); k <= kMax; k++)
                    {
                        var branch = wm1[ix(k, j)];
                        if (branch.IsNotPositive) continue;
                        var before = usp[k - i]; // Dp_ML_base = 0 ⇒ the unpaired prefix has weight 1 (× scale)
                        if (k > i) before += wm[ix(i, k - 1)];
                        w += before * branch;
                    }
                    wm[ij] = w;
                    if (w.IsPositive)
                    {
                        if (j < wmFirstCol[i]) wmFirstCol[i] = j;
                        if (i > wmLastStart[j]) wmLastStart[j] = i;
                    }
                }
            }
        }

        // Ŵ(j): exterior-loop partition function of the prefix, Wl[j] for positions 0..j−1 (whole-sequence ensemble only;
        // the windowed ensembles use per-segment exterior sums instead).
        var wl = new T[n + 1];
        if (computeExterior)
        {
            wl[0] = T.One;
            for (int j = 0; j < n; j++)
            {
                var wj = wl[j] * us; // j unpaired externally
                for (int i = Math.Max(0, j - stride + 1); i + minLoopSize + 1 <= j; i++)
                {
                    var vij = v[ix(i, j)];
                    if (vij.IsNotPositive) continue;
                    wj += wl[i] * vij * T.Exp(-m.ExteriorStem(s, i, j) / rt);
                }
                wl[j + 1] = wj;
            }
        }

        return new PfInside<T>
        {
            N = n, Stride = stride, Us = us, Usp = usp, V = v, Wm = wm, Wm1 = wm1, Wl = wl,
            WmFirstCol = wmFirstCol, Wm1FirstCol = wm1FirstCol, Wm1LastStart = wm1LastStart, WmLastStart = wmLastStart,
        };
    }

    // Energy of the three individual stacks (i,j)→(i+1,j−1)→(i+2,j−2)→(i+3,j−3) that the GGUC/CUGG special replaces.
    private static double GgucSplitEnergy(TurnerModel m, byte[] s, int i, int j)
        => m.InteriorTerm(s, i, j, i + 1, j - 1)
         + m.InteriorTerm(s, i + 1, j - 1, i + 2, j - 2)
         + m.InteriorTerm(s, i + 2, j - 2, i + 3, j - 3);

    // Outside quantities of the McCaskill recursion (band storage of the inside matrices, see PfInside.Ix).
    private sealed class PfOutside<T> where T : struct, IPfNumber<T>
    {
        public required T[] Prob;   // Σ over the ensembles of P(i,j) = V̂(i,j)·Ōv(i,j)/norm (+ GGUC corrections), at Ix(i,j)
        public required T[] Vo;     // Ōv(i,j)
        public required T[] Wmo;    // Ōwm(i,j)
        public required T[] Wm1o;   // Ōwm1(i,j)
        public required T[] Go;     // Ōg(i,j) = Σ_{jj≥j} Ōwm1(i,jj)·us^(jj−j): outside weight of ŴM1(i,j) as a link of the trailing-unpaired chain
    }

    // Aggregated unpaired strands of interior / bulge loops (QI5 of RNAplfold): Left[k*(MAXLOOP+1)+len] is the weight of
    // all structures in which pair (k,·) closes an interior loop whose 5' strand k+1..k+len is unpaired, Right[j*(MAXLOOP+1)+len]
    // the same for the 3' strand j+1..j+len (j = the 5' end of the strand's inner pair side, see ComputeOutside).
    private sealed class PfInteriorRuns<T> where T : struct, IPfNumber<T>
    {
        public required T[] Left;
        public required T[] Right;
    }

    // Outside weight of the exterior loop of the whole-sequence ensemble: Ŵ(i)·e^{−Ext(i,j)/RT}·Ŵr(j+1) (Ŵr = suffix ensemble).
    private static Func<int, int, PfDouble> GlobalExteriorOutside(
        TurnerModel m, byte[] s, int n, int minLoopSize, PfInside<PfDouble> f)
    {
        double rt = m.RT;
        double us = f.Us.Value;
        var wr = new double[n + 2];
        wr[n] = 1.0;
        for (int i = n - 1; i >= 0; i--)
        {
            double acc = wr[i + 1] * us;
            for (int j = i + minLoopSize + 1; j < n; j++)
            {
                double vij = f.V[f.Ix(i, j)].Value;
                if (vij <= 0) continue;
                acc += vij * Math.Exp(-m.ExteriorStem(s, i, j) / rt) * wr[j + 1];
            }
            wr[i] = acc;
        }
        PfDouble[] wl = f.Wl;
        return (i, j) => new PfDouble(wl[i].Value * Math.Exp(-m.ExteriorStem(s, i, j) / rt) * wr[j + 1]);
    }

    /// <summary>
    /// McCaskill's outside recursion on the grammar of <see cref="FillPartitionInside"/>: returns the Boltzmann-weighted
    /// pair probabilities (Σ of the weights of all structures containing the pair, divided by <paramref name="norm"/>).
    /// </summary>
    /// <remarks>
    /// Ōv(i,j) is the weight of everything outside a pair (i,j) given that it is formed: the exterior loop
    /// (<paramref name="exteriorOutside"/>), every enclosing interior loop (k,l), the GGUC correction, and (i,j) as a multiloop branch via
    /// ŴM1/ŴM (outside values Ōwm1, Ōwm; Ōg(i,j) = Σ_{jj≥j} Ōwm1(i,jj)·us^(jj−j)). Cells are processed by decreasing span, so
    /// every outside value is known before it is used; P(i,j) = V̂(i,j)·Ōv(i,j)/norm. Only the exterior loop differs between the
    /// whole-sequence ensemble (Ŵ·Ŵr, norm = Ẑ) and RNAplfold's sliding windows (sum over the windows of Q·Q/Q, norm = 1): every
    /// other term is the same recursion because a loop's weight does not depend on the window that contains it.
    /// </remarks>
    private static PfOutside<T> ComputeOutside<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, PfInside<T> f,
        Func<int, int, T> exteriorOutside, T norm, PfInteriorRuns<T>? runs = null, CancellationToken ct = default)
        where T : struct, IPfNumber<T>
    {
        const int MAXLOOP = Dp_MAXLOOP;
        double rt = m.RT;
        T us = f.Us;
        int stride = f.Stride;
        T[] usp = f.Usp, v = f.V, wm = f.Wm, wm1 = f.Wm1;
        T ggucWeight = T.Exp(-m.GgucCugg3Stack / rt);
        int ix(int a, int b) => a * stride + (b - a);

        var vo = new T[n * stride];     // Ōv
        var wmo = new T[n * stride];    // Ōwm
        var wm1o = new T[n * stride];   // Ōwm1
        var go = new T[n * stride];     // Ōg
        var mlOut = new T[n * stride];  // Ōv·e^{−Mclose}·us²: the pair (i,j) as the closing pair of a multiloop
        var prob = new T[n * stride];

        // Exact sparsity bounds of the outside tables, as for the inside multiloop tables (PfInside.WmFirstCol): the first
        // start in each column holding a non-zero Ōwm / Ōv·e^{−Mclose}·us² (cells of larger spans are always done first).
        int[] wm1FirstCol = f.Wm1FirstCol, wmLastStart = f.WmLastStart;
        var wmoFirstStart = new int[n];
        var mlFirstStart = new int[n];
        Array.Fill(wmoFirstStart, NoCol);
        Array.Fill(mlFirstStart, NoCol);

        for (int span = stride; span >= minLoopSize + 2; span--)
        {
            ct.ThrowIfCancellationRequested(); // one poll per span (a row of cells)
            for (int i = 0; i <= n - span; i++)
            {
                int j = i + span - 1;
                int ij = ix(i, j);
                bool inMl = i > 0 && j < n - 1;

                if (inMl)
                {
                    // Ōwm(i,j): ŴM(i,j) as the left part of a longer ŴM(i,j2), or of a multiloop closed by (i−1,j0).
                    T t = default;
                    int j2Max = Math.Min(n - 2, i + stride - 1);
                    int firstCol = wm1FirstCol[j + 1]; // ŴM1(j+1,·) is zero before this column
                    for (int j2 = Math.Max(j + minLoopSize + 2, firstCol); j2 <= j2Max; j2++)
                        t += wmo[ix(i, j2)] * wm1[ix(j + 1, j2)];
                    int j0Max = Math.Min(n - 1, i + stride - 2);
                    for (int j0 = Math.Max(j + minLoopSize + 3, firstCol + 1); j0 <= j0Max; j0++)
                        t += mlOut[ix(i - 1, j0)] * wm1[ix(j + 1, j0 - 1)];
                    wmo[ij] = t;
                    if (!t.IsZero && i < wmoFirstStart[j]) wmoFirstStart[j] = i;

                    // Ōwm1(i,j): ŴM1(i,j) as the branch of ŴM(i2,j) (i2 ≤ i), or of a multiloop closed by (i0,j+1).
                    t = default;
                    for (int i2 = Math.Max(Math.Max(1, j - stride + 1), wmoFirstStart[j]); i2 <= i; i2++)
                    {
                        var wo = wmo[ix(i2, j)];
                        if (wo.IsZero) continue;
                        t += wo * ((i > i2 ? wm[ix(i2, i - 1)] : default) + usp[i - i2]);
                    }
                    for (int i0 = Math.Max(Math.Max(0, j + 2 - stride), mlFirstStart[j + 1]),
                             i0Max = Math.Min(i - minLoopSize - 3, wmLastStart[i - 1] - 1); i0 <= i0Max; i0++)
                        t += mlOut[ix(i0, j + 1)] * wm[ix(i0 + 1, i - 1)];
                    wm1o[ij] = t;
                    go[ij] = t + (j + 1 <= n - 2 && span < stride ? us * go[ij + 1] : default);
                }

                if (v[ij].IsPositive)
                {
                    // (a) (i,j) faces the exterior loop.
                    T o = exteriorOutside(i, j);

                    // (b) (i,j) is the inner pair of a stack / bulge / interior loop closed by (k,l).
                    for (int k = i - 1; k >= 0 && i - k - 1 <= MAXLOOP; k--)
                    {
                        int lMax = Math.Min(Math.Min(n - 1, j + 1 + (MAXLOOP - (i - k - 1))), k + stride - 1);
                        for (int l = j + 1; l <= lMax; l++)
                        {
                            var outer = vo[ix(k, l)];
                            if (outer.IsNotPositive) continue;
                            double e = m.InteriorTerm(s, k, l, i, j);
                            if (e >= Dp_INF) continue;
                            var w = outer * T.Exp(-e / rt) * usp[(i - k) + (l - j)];
                            o += w;
                            if (runs is not null)
                            {
                                var wv = w * v[ij];
                                if (i - k - 1 > 0) runs.Left[k * (MAXLOOP + 1) + (i - k - 1)] += wv;
                                if (l - j - 1 > 0) runs.Right[j * (MAXLOOP + 1) + (l - j - 1)] += wv;
                            }
                        }
                    }

                    // (c) fourth pair of a special GGUC/CUGG three-stack closed by (i−3,j+3).
                    if (i >= 3 && j + 3 <= n - 1 && span + 6 <= stride && vo[ix(i - 3, j + 3)].IsPositive
                        && TurnerModel.IsSpecialGgucCuggStack(s, i - 3, j + 3)
                        && v[ix(i - 2, j + 2)].IsPositive && v[ix(i - 1, j + 1)].IsPositive)
                        o += vo[ix(i - 3, j + 3)] * (ggucWeight - T.Exp(-GgucSplitEnergy(m, s, i - 3, j + 3) / rt)) * usp[6];

                    // (d) (i,j) is a branch of a multiloop.
                    if (inMl)
                        o += go[ij] * T.Exp(-m.MultiloopStem(s, i, j) / rt);

                    vo[ij] = o;
                    mlOut[ij] = o * T.Exp(-m.MultiloopClosing(s, i, j) / rt) * usp[2];
                    if (!mlOut[ij].IsZero && i < mlFirstStart[j]) mlFirstStart[j] = i;
                    prob[ij] += v[ij] * o / norm;

                    // GGUC correction also belongs to the two middle pairs of the three-stack closed by (i,j).
                    if (TurnerModel.IsSpecialGgucCuggStack(s, i, j) && v[ix(i + 1, j - 1)].IsPositive && v[ix(i + 2, j - 2)].IsPositive)
                    {
                        var inner3 = v[ix(i + 3, j - 3)];
                        if (inner3.IsPositive)
                        {
                            var corr = o * (ggucWeight - T.Exp(-GgucSplitEnergy(m, s, i, j) / rt)) * inner3 * usp[6] / norm;
                            prob[ix(i + 1, j - 1)] += corr;
                            prob[ix(i + 2, j - 2)] += corr;
                        }
                    }
                }
            }
        }

        return new PfOutside<T> { Prob = prob, Vo = vo, Wmo = wmo, Wm1o = wm1o, Go = go };
    }

    #endregion
}
