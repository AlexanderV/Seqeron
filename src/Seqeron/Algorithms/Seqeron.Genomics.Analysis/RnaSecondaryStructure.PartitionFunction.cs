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
    /// p_unpaired[i] + Σ_j P(i,j) = 1. Small values are computed directly (summed over the loops that can hold the
    /// base), not as that difference, so they are relatively accurate.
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

    // Below RT of ≈ 200 K single-loop weights themselves become large enough to weaken the accuracy bound of the double
    // pass (see "Acceptance of the double pass").
    private const double PfDoubleMinRt = TurnerModel.GasConstantCalPerMolK * 200.0 / 1000.0;

    private const double PfMinTemperature = 1e-3; // K, floor of the T → 0 limit (see EnsembleModel)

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
        public required T Uml;     // weight of an unpaired multiloop nucleotide: Us·e^{−ML_BASE/RT} (Us when ML_BASE = 0)
        public required T[] Umlp;  // Umlp[k] = Uml^k
        public required T[] V;     // V̂(i,j)  pair (i,j) closes the structure
        public required T[] Wm;    // ŴM(i,j) multiloop segment with ≥ 1 branch
        public required T[] Wm1;   // ŴM1(i,j) multiloop segment with exactly 1 branch starting at i
        public required T[] Wl;    // Wl[j] = Ŵ of the prefix of length j (positions 0..j−1), Wl[0] = 1
        // Only where TurnerModel.SeparateGgucCuggStacksExcluded meets the motif (else null): at the cells (i+1,j−1) and
        // (i+2,j−2) of a motif closed by (i,j), V̂ without the separate-stack path to (i+3,j−3).
        public T[]? Restricted;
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
    /// Numerical range: the matrices are filled in doubles, scaled per nucleotide (ViennaRNA <c>pf_scale</c> from the MFE,
    /// <c>sfact</c> = 1.07), and accepted only if every table stays in a range where neither underflow nor overflow can
    /// change a result; otherwise (e.g. an A-only run next to a long GC helix, or below 200 K) the same recursions run in
    /// extended-exponent arithmetic. Below 0.001 K the ground-state ensemble of 0.001 K is used. Z is reported as a double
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
        => CalculatePartitionFunction(sequence, RnaEnergyParameters.Turner2004, minLoopSize, temperature, cancellationToken);

    /// <summary>
    /// <see cref="CalculatePartitionFunction(string, int, double, CancellationToken)"/> under the given parameter set
    /// (<see cref="RnaEnergyParameters.Turner2004"/> gives the same result as that overload). For
    /// <see cref="RnaEnergyParameters.Turner1999"/> and parsed files the result is that of ViennaRNA <c>fc.pf()</c> /
    /// <c>bpp()</c> with the same file and its default model: the Boltzmann factors use smoothed dangle and exterior /
    /// multibranch mismatch energies (<c>pf_smooth = 1</c>), so they differ slightly from the energies of
    /// <see cref="CalculateFreeEnergy(string, string, RnaEnergyParameters, double)"/>; the MFE structure and its energy are
    /// those of <see cref="CalculateMfeStructure(string, RnaEnergyParameters, int, double, CancellationToken)"/>.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> or <paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> is not a positive finite number.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static PartitionFunctionResult CalculatePartitionFunction(
        string sequence, RnaEnergyParameters parameters, int minLoopSize = 3,
        double temperature = DefaultTemperatureKelvin, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        var model = EnsembleModelFor(parameters, temperature);
        minLoopSize = ClampMinLoop(minLoopSize);

        string seq = NormalizeRna(sequence);
        int n = seq.Length;
        var mfe = CalculateMfeStructure(seq, parameters, minLoopSize, temperature, cancellationToken);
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

        // The ensemble (and the MFE that scales it) at the floor temperature when T is below it (T → 0).
        var (ensembleModel, ensembleMfe) = EnsembleModel(
            parameters, temperature, model, s, n, minLoopSize, mfe.FreeEnergy, cancellationToken);
        var ensemble = FillGlobalEnsemble(ensembleModel, s, n, minLoopSize, ensembleMfe, cancellationToken);

        double g = -ensembleModel.RT * ensemble.LogZ + 0.0; // + 0.0 turns −0 into +0 for Z = 1
        // Below the floor G is that of the floor (the ground state), ln Z = −G/RT at the requested temperature.
        double logZ = temperature < PfMinTemperature ? -g / model.RT : ensemble.LogZ;
        double z = temperature < PfMinTemperature ? Math.Exp(logZ) : ensemble.Z;

        var bpp = new Dictionary<(int I, int J), double>();
        var paired = new double[n];
        double diversity = 0.0;
        var centroid = new char[n];
        Array.Fill(centroid, '.');
        for (int i = 0; i < n; i++)
            for (int j = i + minLoopSize + 1; j < n; j++)
            {
                double p = ensemble.PairProbability(i * n + (j - i));
                if (!(p > 0)) continue;
                if (p > 1) p = 1; // round-off guard
                bpp[(i, j)] = p;
                paired[i] += p;
                paired[j] += p;
                diversity += p * (1 - p);
                if (p > 0.5) { centroid[i] = '('; centroid[j] = ')'; }
            }

        // 1 − Σ P is accurate (and exact for a base that never pairs) while it is large; where it is small it is a
        // difference of nearly equal numbers, and the loop-by-loop sum of the read-out is taken instead.
        var unpaired = new double[n];
        for (int i = 0; i < n; i++)
            unpaired[i] = paired[i] <= 0.5 ? 1.0 - paired[i] : ensemble.LoopUnpaired[i][0];

        double mfeProbability = Math.Min(1.0, Math.Exp((g - ensembleMfe) / ensembleModel.RT));

        return new PartitionFunctionResult(z, bpp, g, logZ, unpaired, mfe.DotBracket, mfe.FreeEnergy,
            mfeProbability, 2.0 * diversity, new string(centroid), temperature);
    }

    // ModelFor for the Boltzmann factors.
    private static TurnerModel EnsembleModelFor(RnaEnergyParameters parameters, double temperature)
    {
        ArgumentNullException.ThrowIfNull(parameters);
        ValidateTemperature(temperature);
        return parameters.ModelAt(temperature, ensemble: true);
    }

    // T → 0: below PfMinTemperature every ensemble already is its ground state, while ΔG/RT would soon lose all
    // precision, so the recursions run on the floor model (with its own MFE).
    private static (TurnerModel Model, double Mfe) EnsembleModel(
        RnaEnergyParameters parameters, double temperature, TurnerModel model, byte[] s, int n, int minLoopSize, double mfe,
        CancellationToken ct)
    {
        if (temperature >= PfMinTemperature) return (model, mfe);
        var floor = parameters.ModelAt(PfMinTemperature, ensemble: true);
        return (floor, MinimumEnergy(floor, s, n, minLoopSize, ct: ct));
    }

    // Whole-sequence inside + outside ensemble: ln Z, Z (+∞ beyond a double), P(i,j) at i·n + (j − i) and, per base
    // ([i][0]), the probability of being unpaired summed over the loops that can hold it.
    private readonly record struct GlobalEnsemble(
        double LogZ, double Z, Func<int, double> PairProbability, double[][] LoopUnpaired);

    // Doubles with the MFE-based pf_scale (us^n = e^{sfact·MFE/RT}) when every table stays in range (see
    // PfDoubleLimit), else the same recursions in extended-exponent arithmetic, which needs no scale.
    private static GlobalEnsemble FillGlobalEnsemble(
        TurnerModel m, byte[] s, int n, int minLoopSize, double mfeEnergy, CancellationToken ct)
    {
        if (m.RT >= PfDoubleMinRt)
        {
            double logUs = PfScaleFactor * mfeEnergy / (m.RT * n);
            if (TryFillGlobal(m, s, n, minLoopSize, new PfDouble(Math.Exp(logUs)), logUs, ct) is { } fast)
                return fast;
        }
        return TryFillGlobal(m, s, n, minLoopSize, PfExtended.One, 0.0, ct)!.Value;
    }

    // One inside/outside pass in the arithmetic T; null when it is a double pass that fails the accuracy test.
    private static GlobalEnsemble? TryFillGlobal<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, T us, double logUs, CancellationToken ct)
        where T : struct, IPfNumber<T>
    {
        var inside = FillPartitionInside(m, s, n, minLoopSize, us, ct: ct);
        var support = inside is PfInside<PfDouble> ? PairSupport.Of(s, n, inside.Stride, minLoopSize) : null;
        if (inside is PfInside<PfDouble> fast && !IsAccurate(fast, support!))
            return null;

        var exteriorOutside = GlobalExteriorOutside(m, s, n, minLoopSize, inside, out T[] suffix);
        if (suffix is PfDouble[] wr && !Array.TrueForAll(wr, x => Accurate(x, true)))
            return null;
        var runs = PfInteriorRuns<T>.For(n);
        var outside = ComputeOutside(m, s, n, minLoopSize, inside, exteriorOutside, inside.ZScaled, runs, ct);
        if (outside is PfOutside<PfDouble> o && !IsAccurate(o, (inside as PfInside<PfDouble>)!, support!))
            return null;

        double zScaled = inside.ZScaled.ToDouble(), usN = inside.Usp[n].ToDouble();
        double logZ = inside.ZScaled.Log() - n * logUs;
        double z = usN > 1e-290 && double.IsFinite(zScaled / usN) ? zScaled / usN : Math.Exp(logZ);
        // The same read-out as the sliding windows, for the single window [0, n−1].
        var loopUnpaired = new double[n][];
        for (int i = 0; i < n; i++) loopUnpaired[i] = new double[1];
        T[] prefix = inside.Wl;
        FillUnpairedRegions(m, s, n, minLoopSize, n, 1, inside, outside, runs,
            (a, b) => a == 0 ? prefix[b + 1] : suffix[a], [inside.ZScaled], inside.ZScaled, loopUnpaired, ct);

        var prob = outside.Prob;
        return new GlobalEnsemble(logZ, z, ij => prob[ij].ToDouble(), loopUnpaired);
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
        return CalculateUnpairedProbabilities(rnaSequence, RnaEnergyParameters.Turner2004, minLoopSize, temperature, cancellationToken);
    }

    /// <summary>
    /// <see cref="CalculateUnpairedProbabilities(string, int, double, CancellationToken)"/> under the given parameter set;
    /// see <see cref="CalculatePartitionFunction(string, RnaEnergyParameters, int, double, CancellationToken)"/>.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static UnpairedProbabilityResult CalculateUnpairedProbabilities(
        string rnaSequence, RnaEnergyParameters parameters, int minLoopSize = 3,
        double temperature = DefaultTemperatureKelvin, CancellationToken cancellationToken = default)
    {
        var r = CalculatePartitionFunction(rnaSequence ?? string.Empty, parameters, minLoopSize, temperature, cancellationToken);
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
    /// <returns>P(window entirely unpaired) ∈ [0,1]; 1.0 when no pair can form at all. Below 0.001 K the ground-state
    /// ensemble of 0.001 K is used (T → 0).</returns>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> ≤ 0, or the window does not fit in the sequence.</exception>
    /// <exception cref="ArgumentException">The sequence is longer than 46340 nt (the O(n²) tables would exceed the largest array).</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static double CalculateRegionUnpairedProbability(
        string rnaSequence, int windowEnd, int windowLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        return CalculateRegionUnpairedProbability(
            rnaSequence, RnaEnergyParameters.Turner2004, windowEnd, windowLength, minLoopSize, temperature, cancellationToken);
    }

    /// <summary>
    /// <see cref="CalculateRegionUnpairedProbability(string, int, int, int, double, CancellationToken)"/> under the given
    /// parameter set, with the Boltzmann factors of
    /// <see cref="CalculatePartitionFunction(string, RnaEnergyParameters, int, double, CancellationToken)"/> (for a
    /// parameter file: ViennaRNA <c>pfl_fold_up(seq, u, n, n)</c> with that file).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="temperature"/> ≤ 0, or the window does not fit in the sequence.</exception>
    /// <exception cref="OperationCanceledException"><paramref name="cancellationToken"/> was cancelled.</exception>
    public static double CalculateRegionUnpairedProbability(
        string rnaSequence, RnaEnergyParameters parameters, int windowEnd, int windowLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        return Math.Exp(LogRegionUnpairedProbability(
            rnaSequence, parameters, windowEnd, windowLength, minLoopSize, temperature, cancellationToken).LogP);
    }

    // ln P(region unpaired) ≤ 0, kept in the log domain so that ΔG_open stays finite where P underflows a double, with
    // the RT of the ensemble it belongs to (the floor's when T → 0).
    private static (double LogP, double Rt) LogRegionUnpairedProbability(
        string rnaSequence, RnaEnergyParameters parameters, int windowEnd, int windowLength, int minLoopSize, double temperature,
        CancellationToken ct)
    {
        var model = EnsembleModelFor(parameters, temperature);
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
            return (0.0, model.RT); // no pair can form anywhere → the region is unpaired with probability 1.

        if (temperature < PfMinTemperature) model = parameters.ModelAt(PfMinTemperature, ensemble: true);
        double logP = model.RT >= PfDoubleMinRt
            && TryLogRegionRatioDouble(model, s, n, minLoopSize, windowStart, windowEnd, ct) is { } fast
                ? fast
                : LogRegionRatio(model, s, n, minLoopSize, windowStart, windowEnd, PfExtended.One, ct);
        return (Math.Min(0.0, logP), model.RT); // round-off guard
    }

    // ln(Z_open / Z), Z_open the same partition function with EVERY base of the window forbidden from pairing; both at
    // one scale, which cancels in the ratio.
    private static double LogRegionRatio<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, int windowStart, int windowEnd, T us, CancellationToken ct)
        where T : struct, IPfNumber<T>
    {
        double logZ = FillPartitionInside(m, s, n, minLoopSize, us, ct: ct).ZScaled.Log();
        return FillPartitionInside(m, s, n, minLoopSize, us, windowStart, windowEnd, ct: ct).ZScaled.Log() - logZ;
    }

    // LogRegionRatio in doubles with the MFE-based pf_scale; null when its accuracy is not guaranteed.
    private static double? TryLogRegionRatioDouble(
        TurnerModel m, byte[] s, int n, int minLoopSize, int windowStart, int windowEnd, CancellationToken ct)
    {
        double logUs = PfScaleFactor * MinimumEnergy(m, s, n, minLoopSize, ct: ct) / (m.RT * n);
        var us = new PfDouble(Math.Exp(logUs));

        var all = FillPartitionInside(m, s, n, minLoopSize, us, ct: ct);
        if (!IsAccurate(all, PairSupport.Of(s, n, all.Stride, minLoopSize))) return null;
        double logZ = Math.Log(all.ZScaled.Value) - n * logUs;

        var open = FillPartitionInside(m, s, n, minLoopSize, us, windowStart, windowEnd, ct: ct);
        if (!IsAccurate(open, PairSupport.Of(s, n, open.Stride, minLoopSize, windowStart, windowEnd))) return null;
        return Math.Log(open.ZScaled.Value) - n * logUs - logZ;
    }

    #region Acceptance of the double pass

    // THE criterion of every double pass (region ratio, whole-sequence ensemble, sliding windows): every recursion value
    // that is mathematically positive — V̂, ŴM, ŴM1, Ŵ, the window Q, the suffix Ŵr, Ōv, Ōwm, Ōwm1, Ōg — lies in
    // [PfAccurateMin, PfAccurateMax], and every other one is ≤ PfAccurateMax (NaN and ∞ fail). Which values are positive
    // is decided from the pairable positions alone (PairSupport), never from the computed numbers, so a value lost to
    // underflow cannot pass as a structural zero. Then, for every expression of the passes:
    //  • product or quotient of two table values: in [1e−300, 1e290], a normal double (Q(a,i−1)·Q(j+1,b), ŴM·ŴM1,
    //    V̂·Ōv, Ōwm·ŴM1; the following division by Q(a,b) is of normal numbers);
    //  • a product that does underflow (below 2.3e−308) involves a Boltzmann weight (≤ 1e30 at RT ≥ PfDoubleMinRt) or a
    //    scale power us^k ≤ 1, and is then multiplied by at most one more table value (≤ 1e140) and weights: the term lost
    //    is < 1e−137, i.e. < 1e−16 of the positive value (≥ 1e−150) it is added to, and as much in a probability.
    //    The only factor chains longer than that start from a table value times a weight, e.g. (Ŵ·V̂)·e^{−Ext}·…, where
    //    the first product is normal;
    //  • every term is non-negative (the GGUC/CUGG three-stack adds its weight, or what that exceeds its three stacks by
    //    where they stay in the sum; below ≈ 45 K, where they do not, only the extended pass runs), so the sums
    //    have full relative accuracy, by induction over the fills.
    // Overflow of an intermediate gives ∞ in the value it is added to, which fails the test.
    private const double PfAccurateMin = 1e-150;
    private const double PfAccurateMax = 1e140;

    private static bool Accurate(PfDouble x, bool positive)
        => x.Value <= PfAccurateMax && (!positive || x.Value >= PfAccurateMin);

    // Where an admissible pair exists, rows of a band of width stride: PairEnd[k] = smallest l such that (k,l) can pair,
    // SegmentEnd[k] = the smallest PairEnd of the rows ≥ k, LastClose[p] = largest q and FirstOpen[q] = smallest p with
    // (p,q) pairable (none: MaxValue / MinValue as appropriate).
    private sealed class PairSupport
    {
        public required byte[] S;
        public required int MinLoopSize, Stride, ForbiddenStart, ForbiddenEnd;
        public required int[] PairEnd, SegmentEnd, LastClose, FirstOpen;

        public bool CanPair(int i, int j)
            => j - i > MinLoopSize && j - i < Stride && TurnerModel.CanPair(S[i], S[j])
               && !(i >= ForbiddenStart && i <= ForbiddenEnd) && !(j >= ForbiddenStart && j <= ForbiddenEnd);

        public static PairSupport Of(byte[] s, int n, int stride, int minLoopSize, int forbiddenStart = -1, int forbiddenEnd = -2)
        {
            var p = new PairSupport
            {
                S = s, MinLoopSize = minLoopSize, Stride = stride, ForbiddenStart = forbiddenStart, ForbiddenEnd = forbiddenEnd,
                PairEnd = new int[n + 1], SegmentEnd = new int[n + 1], LastClose = new int[n], FirstOpen = new int[n],
            };
            Array.Fill(p.PairEnd, int.MaxValue);
            Array.Fill(p.SegmentEnd, int.MaxValue);
            Array.Fill(p.LastClose, int.MinValue);
            Array.Fill(p.FirstOpen, int.MaxValue);
            for (int i = n - 1; i >= 0; i--)
            {
                for (int j = i + minLoopSize + 1; j < n && j - i < stride; j++)
                {
                    if (!p.CanPair(i, j)) continue;
                    if (p.PairEnd[i] == int.MaxValue) p.PairEnd[i] = j;
                    p.LastClose[i] = j;
                    p.FirstOpen[j] = i; // rows descend, so the last write is the smallest p
                }
                p.SegmentEnd[i] = Math.Min(p.PairEnd[i], p.SegmentEnd[i + 1]);
            }
            return p;
        }
    }

    // Inside tables: V̂ > 0 iff the pair is admissible; ŴM1(i,j) > 0 iff row i pairs by j; ŴM(i,j) > 0 iff some row ≥ i
    // pairs by j (both only for 0 < i, j < n−1); Ŵ > 0 always (filled for the whole-sequence ensemble only).
    private static bool IsAccurate(PfInside<PfDouble> f, PairSupport p)
    {
        int n = f.N;
        if (f.Wl[0].Value != 0.0) // Wl[0] = 1 marks a filled exterior table
            foreach (var x in f.Wl)
                if (!Accurate(x, true)) return false;

        for (int i = 0; i < n; i++)
            for (int j = i + p.MinLoopSize + 1; j < n && j - i < f.Stride; j++)
            {
                int ij = f.Ix(i, j);
                bool inner = i > 0 && j < n - 1;
                if (!(Accurate(f.V[ij], p.CanPair(i, j))
                      && Accurate(f.Wm1[ij], inner && j >= p.PairEnd[i])
                      && Accurate(f.Wm[ij], inner && j >= p.SegmentEnd[i])))
                    return false;
            }
        return true;
    }

    // Outside tables. Ōv(i,j) > 0 for every admissible pair (the exterior loop is always a context). ŴM(i,j) is the left
    // part of a multiloop closed by (i−1,q) only, so Ōwm(i,j) > 0 iff such a q leaves room for a branch after j.
    // Ōwm1(i,j) > 0 iff ŴM1(i,j) is the last branch of a positive Ōwm(i2,j), i2 ≤ i, or of a multiloop closed by (i0,j+1)
    // with a branch in [i0+1, i−1]. Ōg(i,j) > 0 iff some Ōwm1(i,jj ≥ j) is.
    private static bool IsAccurate(PfOutside<PfDouble> o, PfInside<PfDouble> f, PairSupport p)
    {
        int n = f.N;
        var firstWmRow = new int[n]; // per column j: smallest i with Ōwm(i,j) > 0
        Array.Fill(firstWmRow, int.MaxValue);
        for (int i = 0; i < n; i++)
        {
            bool chain = false; // some Ōwm1(i,jj) > 0 with jj ≥ j
            for (int j = Math.Min(n - 1, i + f.Stride - 1); j >= i + p.MinLoopSize + 1; j--)
            {
                int ij = f.Ix(i, j);
                bool inner = i > 0 && j < n - 1;
                bool wm = inner && p.PairEnd[j + 1] < p.LastClose[i - 1];
                if (wm && i < firstWmRow[j]) firstWmRow[j] = i;
                int i0 = inner ? p.FirstOpen[j + 1] : int.MaxValue;
                bool wm1 = inner
                    && (firstWmRow[j] <= i || (i0 <= i - p.MinLoopSize - 3 && p.SegmentEnd[i0 + 1] <= i - 1));
                chain |= wm1;
                if (!(Accurate(o.Vo[ij], p.CanPair(i, j)) && Accurate(o.Wmo[ij], wm)
                      && Accurate(o.Wm1o[ij], wm1) && Accurate(o.Go[ij], inner && chain)))
                    return false;
            }
        }
        return true;
    }

    #endregion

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
        return CalculateRegionOpeningEnergy(
            rnaSequence, RnaEnergyParameters.Turner2004, windowEnd, windowLength, minLoopSize, temperature, cancellationToken);
    }

    /// <summary>
    /// <see cref="CalculateRegionOpeningEnergy(string, int, int, int, double, CancellationToken)"/> under the given
    /// parameter set; see
    /// <see cref="CalculateRegionUnpairedProbability(string, RnaEnergyParameters, int, int, int, double, CancellationToken)"/>.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="parameters"/> is null.</exception>
    public static double CalculateRegionOpeningEnergy(
        string rnaSequence, RnaEnergyParameters parameters, int windowEnd, int windowLength,
        int minLoopSize = 3, double temperature = DefaultTemperatureKelvin,
        CancellationToken cancellationToken = default)
    {
        var (logP, rt) = LogRegionUnpairedProbability(
            rnaSequence, parameters, windowEnd, windowLength, minLoopSize, temperature, cancellationToken);
        return -rt * logP + 0.0; // + 0.0 turns −0 into +0
    }

    /// <summary>
    /// Fills the scaled inside matrices V̂/ŴM/ŴM1/Ŵ — the Boltzmann-domain mirror of <see cref="FillDp"/>. With
    /// <paramref name="forbiddenStart"/> ≤ <paramref name="forbiddenEnd"/> every pair incident to that window is excluded.
    /// </summary>
    /// <remarks>
    /// Unambiguous decomposition of the SAME energy model as FillDp (d2 dangles, linear multiloop), each term carrying the
    /// scale us per nucleotide it spans; um = us·e^{−ML_base/RT} is an unpaired multiloop nucleotide (ML_base = 0 in the
    /// bundled sets):
    /// <code>
    ///   ŴM1(i,j) = ŴM1(i,j−1)·um + V̂(i,j)·e^{−Mstem(i,j)/RT}                (one branch starting at i)
    ///   ŴM(i,j)  = Σ_k [ um^(k−i) + ŴM(i,k−1) ]·ŴM1(k,j)                      (≥ 1 branch)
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
        double rt = m.RT;
        bool Forbidden(int p) => forbiddenStart <= forbiddenEnd && p >= forbiddenStart && p <= forbiddenEnd;

        var usp = new T[n + 3];
        usp[0] = T.One;
        for (int k = 1; k < usp.Length; k++) usp[k] = usp[k - 1] * us;

        // ML_BASE is 0 in the bundled sets, not necessarily in a parameter file.
        T uml = us;
        T[] umlp = usp;
        if (m.MlBase != 0.0)
        {
            uml = us * T.Exp(-m.MlBase / rt);
            umlp = new T[usp.Length];
            umlp[0] = T.One;
            for (int k = 1; k < umlp.Length; k++) umlp[k] = umlp[k - 1] * uml;
        }

        // Band storage: only pairs spanning at most maxSpan (= L of RNAplfold) exist, so cell (i,j) is stored at
        // i*stride + (j−i). maxSpan ≥ n is the whole-sequence ensemble (stride n, all cells).
        int stride = Math.Max(1, Math.Min(n, maxSpan));
        int ix(int a, int b) => a * stride + (b - a);
        var v = new T[TableSize(n, stride)];
        var wm = new T[v.Length];
        var wm1 = new T[v.Length];
        T[]? restricted = null;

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
                    if (m.SeparateGgucCuggStacksExcluded && IsExcludedGgucMotif(s, v, stride, i, j))
                    {
                        // NNDB: the special total replaces the three stacks (see ExcludeSeparateGgucStacks): (i,j) is
                        // evaluated over V̂(i+2,j−2) without the stack to (i+3,j−3) and V̂(i+1,j−1) over that.
                        restricted ??= new T[v.Length];
                        int c1 = ix(i + 1, j - 1), c2 = ix(i + 2, j - 2), c3 = ix(i + 3, j - 3);
                        T v1 = v[c1], v2 = v[c2], v3 = v[c3];
                        v[c3] = default;
                        restricted[c2] = v[c2] = PairCell(m, s, i + 2, j - 2, stride, usp, v, wm, wm1, wmFirstCol, wm1LastStart);
                        v[c3] = v3;
                        restricted[c1] = v[c1] = PairCell(m, s, i + 1, j - 1, stride, usp, v, wm, wm1, wmFirstCol, wm1LastStart);
                        v[ij] = PairCell(m, s, i, j, stride, usp, v, wm, wm1, wmFirstCol, wm1LastStart);
                        v[c1] = v1;
                        v[c2] = v2;
                    }
                    else
                    {
                        v[ij] = PairCell(m, s, i, j, stride, usp, v, wm, wm1, wmFirstCol, wm1LastStart);
                    }
                }

                // ŴM1 / ŴM: multiloop parts, only meaningful for 0 < i, j < n−1 (neighbours exist).
                if (i > 0 && j < n - 1)
                {
                    T w1 = j - 1 >= i + minLoopSize + 1 ? wm1[ij - 1] * uml : default;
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
                        var before = umlp[k - i]; // the unpaired prefix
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
            N = n, Stride = stride, Us = us, Usp = usp, Uml = uml, Umlp = umlp, V = v, Wm = wm, Wm1 = wm1, Wl = wl,
            WmFirstCol = wmFirstCol, Wm1FirstCol = wm1FirstCol, Wm1LastStart = wm1LastStart, WmLastStart = wmLastStart,
            Restricted = restricted,
        };
    }

    // V̂(i,j) of an admissible pair from the cells of smaller span.
    private static T PairCell<T>(
        TurnerModel m, byte[] s, int i, int j, int stride, T[] usp, T[] v, T[] wm, T[] wm1, int[] wmFirstCol, int[] wm1LastStart)
        where T : struct, IPfNumber<T>
    {
        const int MAXLOOP = Dp_MAXLOOP;
        double rt = m.RT;
        int ix(int a, int b) => a * stride + (b - a);

        // Hairpin loop: all loop bases [i+1..j−1] unpaired.
        var acc = T.Exp(-m.HairpinTerm(s, i, j) / rt) * usp[j - i + 1];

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
                acc += GgucExtraWeight<T>(m) * inner3 * usp[6];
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

        return acc;
    }

    // What the GGUC/CUGG three-stack adds at the closing pair. Normally the three individual stacks are already in the sum,
    // and the motif adds the difference up to the special weight (never negative: special ≤ separate stacks, so nothing
    // cancels). Where the special total is the less stable one the separate-stack path is excluded from the sum instead
    // (IsExcludedGgucMotif) and the motif adds its whole weight.
    private static T GgucExtraWeight<T>(TurnerModel m) where T : struct, IPfNumber<T>
    {
        var special = T.Exp(-m.GgucCugg3Stack / m.RT);
        if (m.SeparateGgucCuggStacksExcluded) return special;
        return m.GgucCugg3Stack < m.GgucCuggSeparateStacks ? special - T.Exp(-m.GgucCuggSeparateStacks / m.RT) : default;
    }

    // (i,j) closes a GGUC/CUGG motif whose three stacks can all form (band cells positive).
    private static bool IsExcludedGgucMotif<T>(byte[] s, T[] v, int stride, int i, int j) where T : struct, IPfNumber<T>
        => TurnerModel.IsSpecialGgucCuggStack(s, i, j)
           && v[(i + 1) * stride + (j - i - 2)].IsPositive
           && v[(i + 2) * stride + (j - i - 4)].IsPositive
           && v[(i + 3) * stride + (j - i - 6)].IsPositive;

    // Outside quantities of the McCaskill recursion (band storage of the inside matrices, see PfInside.Ix).
    private sealed class PfOutside<T> where T : struct, IPfNumber<T>
    {
        public required T[] Prob;   // Σ over the ensembles of P(i,j) = V̂(i,j)·Ōv(i,j)/norm (+ GGUC corrections), at Ix(i,j)
        public required T[] Vo;     // Ōv(i,j)
        public required T[] Wmo;    // Ōwm(i,j)
        public required T[] Wm1o;   // Ōwm1(i,j)
        public T[]? Vx;             // outside weight of the restricted V̂ (PfInside.Restricted); null when there is none
        public required T[] Go;     // Ōg(i,j) = Σ_{jj≥j} Ōwm1(i,jj)·us^(jj−j): outside weight of ŴM1(i,j) as a link of the trailing-unpaired chain
    }

    // Aggregated unpaired strands of interior / bulge loops (QI5 of RNAplfold): Left[k*(MAXLOOP+1)+len] is the weight of
    // all structures in which pair (k,·) closes an interior loop whose 5' strand k+1..k+len is unpaired, Right[j*(MAXLOOP+1)+len]
    // the same for the 3' strand j+1..j+len (j = the 5' end of the strand's inner pair side, see ComputeOutside).
    private sealed class PfInteriorRuns<T> where T : struct, IPfNumber<T>
    {
        public required T[] Left;
        public required T[] Right;

        public static PfInteriorRuns<T> For(int n)
            => new() { Left = new T[TableSize(n, Dp_MAXLOOP + 1)], Right = new T[TableSize(n, Dp_MAXLOOP + 1)] };
    }

    // Outside weight of the exterior loop of the whole-sequence ensemble: Ŵ(i)·e^{−Ext(i,j)/RT}·Ŵr(j+1) (Ŵr = suffix ensemble).
    private static Func<int, int, T> GlobalExteriorOutside<T>(
        TurnerModel m, byte[] s, int n, int minLoopSize, PfInside<T> f, out T[] suffix)
        where T : struct, IPfNumber<T>
    {
        double rt = m.RT;
        T us = f.Us;
        var wr = new T[n + 1]; // Ŵr(i) = exterior-loop partition function of the suffix i.., all positive
        suffix = wr;
        wr[n] = T.One;
        for (int i = n - 1; i >= 0; i--)
        {
            T acc = wr[i + 1] * us;
            for (int j = i + minLoopSize + 1; j < n; j++)
            {
                var vij = f.V[f.Ix(i, j)];
                if (vij.IsNotPositive) continue;
                acc += vij * T.Exp(-m.ExteriorStem(s, i, j) / rt) * wr[j + 1];
            }
            wr[i] = acc;
        }
        T[] wl = f.Wl;
        return (i, j) => wl[i] * T.Exp(-m.ExteriorStem(s, i, j) / rt) * wr[j + 1];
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
        int stride = f.Stride;
        T[] usp = f.Usp, umlp = f.Umlp, v = f.V, wm = f.Wm, wm1 = f.Wm1;
        int ix(int a, int b) => a * stride + (b - a);

        var vo = new T[n * stride];     // Ōv
        var wmo = new T[n * stride];    // Ōwm
        var wm1o = new T[n * stride];   // Ōwm1
        var go = new T[n * stride];     // Ōg
        var mlOut = new T[n * stride];  // Ōv·e^{−Mclose}·us²: the pair (i,j) as the closing pair of a multiloop
        // Restricted cells (see PfInside.Restricted): vx is the outside weight of their restricted V̂, i.e. of the contexts
        // that reach them by stacks from a motif; vo stays that of the unrestricted V̂.
        var vr = f.Restricted;
        T[]? vx = vr is null ? null : new T[n * stride];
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
                        t += wo * ((i > i2 ? wm[ix(i2, i - 1)] : default) + umlp[i - i2]);
                    }
                    for (int i0 = Math.Max(Math.Max(0, j + 2 - stride), mlFirstStart[j + 1]),
                             i0Max = Math.Min(i - minLoopSize - 3, wmLastStart[i - 1] - 1); i0 <= i0Max; i0++)
                        t += mlOut[ix(i0, j + 1)] * wm[ix(i0 + 1, i - 1)];
                    wm1o[ij] = t;
                    go[ij] = t + (j + 1 <= n - 2 && span < stride ? f.Uml * go[ij + 1] : default);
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
                            if (vx is not null)
                            {
                                bool stack = k == i - 1 && l == j + 1;
                                if (stack && IsExcludedGgucMotif(s, v, stride, k, l))
                                {
                                    // A motif's stack leads to the restricted V̂ only.
                                    vx[ij] += outer * T.Exp(-e / rt) * usp[2];
                                    continue;
                                }
                                var x = vx[ix(k, l)];
                                if (x.IsPositive)
                                {
                                    // A restricted (k,l) closes every loop but the stack that continues its motif: from
                                    // (k,l) = (i₀+1,j₀−1) that stack leads to the restricted (i,j); from (i₀+2,j₀−2)
                                    // it does not exist.
                                    if (!stack) outer += x;
                                    else if (k > 0 && l < n - 1 && l - k + 2 < stride && IsExcludedGgucMotif(s, v, stride, k - 1, l + 1)) vx[ij] += x * T.Exp(-e / rt) * usp[2];
                                }
                            }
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
                        o += vo[ix(i - 3, j + 3)] * GgucExtraWeight<T>(m) * usp[6];

                    // (d) (i,j) is a branch of a multiloop.
                    if (inMl)
                        o += go[ij] * T.Exp(-m.MultiloopStem(s, i, j) / rt);

                    vo[ij] = o;
                    var closing = vx is null ? o : o + vx[ij]; // the loops closed by (i,j), restricted contexts included
                    mlOut[ij] = closing * T.Exp(-m.MultiloopClosing(s, i, j) / rt) * usp[2];
                    if (!mlOut[ij].IsZero && i < mlFirstStart[j]) mlFirstStart[j] = i;
                    prob[ij] += v[ij] * o / norm;
                    if (vx is not null && vx[ij].IsPositive) prob[ij] += vr![ij] * vx[ij] / norm;

                    // GGUC correction also belongs to the two middle pairs of the three-stack closed by (i,j).
                    if (TurnerModel.IsSpecialGgucCuggStack(s, i, j) && v[ix(i + 1, j - 1)].IsPositive && v[ix(i + 2, j - 2)].IsPositive)
                    {
                        var inner3 = v[ix(i + 3, j - 3)];
                        if (inner3.IsPositive)
                        {
                            var corr = o * GgucExtraWeight<T>(m) * inner3 * usp[6] / norm;
                            prob[ix(i + 1, j - 1)] += corr;
                            prob[ix(i + 2, j - 2)] += corr;
                        }
                    }
                }
            }
        }

        return new PfOutside<T> { Vx = vx, Prob = prob, Vo = vo, Wmo = wmo, Wm1o = wm1o, Go = go };
    }

    #endregion
}
