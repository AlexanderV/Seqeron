using System.Globalization;
using System.Runtime.InteropServices;

namespace Seqeron.Genomics.Analysis;

/// <summary>
/// A Plan7 profile hidden Markov model (HMMER3 architecture) parsed from a HMMER3/f ASCII
/// <c>.hmm</c> profile, with log-odds Viterbi (optimal-path) and Forward (full-likelihood) scoring.
/// </summary>
/// <remarks>
/// <para>
/// Implements the Plan7 profile-HMM scoring of Durbin, Eddy, Krogh &amp; Mitchison,
/// <i>Biological Sequence Analysis</i> (1998), §5.4, and the HMMER3 architecture of
/// Eddy (2011) <i>PLoS Comput Biol</i> 7:e1002195. Match/Insert/Delete states per node, a mute
/// Begin/End, and log-odds emission scores against a null (background) model.
/// </para>
/// <para>
/// File-format facts are taken verbatim from the HMMER User's Guide v3.4 (Eddy, Aug 2023),
/// "HMMER profile HMM files": all probability parameters are stored as <b>negative natural-log
/// probabilities</b> (e.g. probability 0.25 → <c>-ln 0.25 = 1.38629</c>), and a zero probability is
/// stored as <c>'*'</c>. For <c>ALPH amino</c> the alphabet size K = 20 in order
/// <c>ACDEFGHIKLMNPQRSTVWY</c>. The COMPO line holds the model's average emission composition, which
/// HMMER uses only as the biased state of the "filter null" (<see cref="BiasFilterScore"/>). Every
/// score is a log-odds against the null1 background, HMMER's average Swiss-Prot composition
/// (<c>p7_AminoFrequencies</c>).
/// </para>
/// </remarks>
public sealed partial class Plan7ProfileHmm
{
    private static readonly System.Buffers.SearchValues<char> s_myChars = System.Buffers.SearchValues.Create(" \t");

    // HMMER amino-acid alphabet order (HMMER User's Guide §"header section", ALPH amino):
    // "the symbol alphabet to 'ACDEFGHIKLMNPQRSTVWY' (alphabetic order)".
    internal const string AminoAlphabet = "ACDEFGHIKLMNPQRSTVWY";

    // Number of state transitions per node, in HMMER3 file order
    // (HMMER User's Guide, "State transition line"):
    //   Mk->Mk+1, Mk->Ik, Mk->Dk+1, Ik->Mk+1, Ik->Ik, Dk->Mk+1, Dk->Dk+1.
    private const int TransitionsPerNode = 7;
    private const int TMM = 0; // M_k -> M_{k+1}
    private const int TMI = 1; // M_k -> I_k
    private const int TMD = 2; // M_k -> D_{k+1}
    private const int TIM = 3; // I_k -> M_{k+1}
    private const int TII = 4; // I_k -> I_k
    private const int TDM = 5; // D_k -> M_{k+1}
    private const int TDD = 6; // D_k -> D_{k+1}

    private static readonly int[] ResidueIndex = BuildResidueIndex();

    /// <summary>The model name (NAME line); e.g. "SH3_1".</summary>
    public string Name { get; }

    /// <summary>The accession (ACC line); e.g. "PF00018.35". Empty if absent.</summary>
    public string Accession { get; }

    /// <summary>The description (DESC line). Empty if absent.</summary>
    public string Description { get; }

    /// <summary>Number of match states (LENG line), 1-based node indices 1..<see cref="Length"/>.</summary>
    public int Length { get; }

    /// <summary>Pfam gathering threshold GA1 (per-sequence bit score), or <c>null</c> if absent.</summary>
    public double? GatheringThreshold { get; }

    /// <summary>A per-sequence and per-domain bit-score cutoff pair of a GA / TC / NC profile line.</summary>
    public readonly record struct BitCutoff(double Sequence, double Domain);

    /// <summary>GA gathering cutoffs (sequence, domain) of the profile, or <c>null</c> (<c>hmmsearch --cut_ga</c>).</summary>
    public BitCutoff? GatheringCutoff { get; private init; }

    /// <summary>TC trusted cutoffs, or <c>null</c> (<c>hmmsearch --cut_tc</c>).</summary>
    public BitCutoff? TrustedCutoff { get; private init; }

    /// <summary>NC noise cutoffs, or <c>null</c> (<c>hmmsearch --cut_nc</c>).</summary>
    public BitCutoff? NoiseCutoff { get; private init; }

    /// <summary>
    /// E-value calibration parameters from the profile's <c>STATS LOCAL …</c> lines, or <c>null</c>
    /// if the profile is not calibrated (HMMER User's Guide v3.4: "All three lines or none of them
    /// must be present; when all three are present, the model is considered to be calibrated for
    /// E-value statistics."). MSV and Viterbi bit scores are Gumbel-distributed with location μ and
    /// slope λ; the Forward score's high-scoring tail is exponential with location τ and slope λ.
    /// </summary>
    public ScoreStatistics? Statistics { get; }

    // Natural-log probabilities (NOT negated): matchEmissionLn[k][a] = ln P(emit residue a | M_k).
    // k is 1-based (index 0 unused). -inf where the file stored '*'.
    private readonly double[][] _matchEmissionLn;   // [Length+1][20]
    private readonly double[][] _insertEmissionLn;  // [Length+1][20]  (node k insert I_k; index 0 = I_0)
    private readonly double[][] _transitionLn;       // [Length+1][7]   (node k; index 0 = BEGIN node)
    private readonly double[] _backgroundLn;         // [20] = ln null1 background of the glocal core-model scores (HmmerAminoBackground for a parsed profile)
    private readonly double[] _backgroundProb;       // [20] = null1 background
    private readonly float[] _compoProb;             // [20] = COMPO composition (biased state of the filter null only, p7_bg_SetFilter)

    private Plan7ProfileHmm(
        string name, string accession, string description, int length, double? gatheringThreshold,
        ScoreStatistics? statistics,
        double[][] matchEmissionLn, double[][] insertEmissionLn, double[][] transitionLn, double[] backgroundLn, double[]? compoLn)
    {
        Name = name;
        Accession = accession;
        Description = description;
        Length = length;
        GatheringThreshold = gatheringThreshold;
        Statistics = statistics;
        _matchEmissionLn = matchEmissionLn;
        _insertEmissionLn = insertEmissionLn;
        _transitionLn = transitionLn;
        _backgroundLn = backgroundLn;
        _backgroundProb = Array.ConvertAll(backgroundLn, Math.Exp);
        _compoProb = compoLn is null ? Array.ConvertAll(AverageComposition(), v => (float)v) : Array.ConvertAll(compoLn, v => MathF.Exp((float)v));
    }

    /// <summary>
    /// E-value calibration parameters parsed from a profile's three <c>STATS LOCAL …</c> lines.
    /// </summary>
    /// <remarks>
    /// HMMER User's Guide v3.4 (Eddy 2023), HMM file format: <c>STATS &lt;s1&gt; &lt;s2&gt; &lt;f1&gt; &lt;f2&gt;</c> —
    /// "&lt;f1&gt; and &lt;f2&gt; are two real-valued parameters controlling location and slope of each
    /// distribution, respectively; µ and λ for Gumbel distributions for MSV and Viterbi scores, and
    /// τ and λ for exponential tails for Forward scores. λ values must be positive."
    /// All parameters are in <b>bits</b> (HMMER reports scores in bits, log base 2; λ ≈ log 2).
    /// </remarks>
    /// <param name="MsvMu">Gumbel location μ for the MSV bit-score distribution.</param>
    /// <param name="MsvLambda">Gumbel slope λ for the MSV bit-score distribution.</param>
    /// <param name="ViterbiMu">Gumbel location μ for the Viterbi bit-score distribution.</param>
    /// <param name="ViterbiLambda">Gumbel slope λ for the Viterbi bit-score distribution.</param>
    /// <param name="ForwardTau">Exponential-tail location τ for the Forward bit-score distribution.</param>
    /// <param name="ForwardLambda">Exponential-tail slope λ for the Forward bit-score distribution.</param>
    public readonly record struct ScoreStatistics(
        double MsvMu, double MsvLambda,
        double ViterbiMu, double ViterbiLambda,
        double ForwardTau, double ForwardLambda);

    #region Parsing

    /// <summary>Parses a HMMER3 ASCII profile from a string (the first profile of a multi-profile file; see <see cref="ParseAll"/>).</summary>
    /// <exception cref="FormatException">The text is not a valid HMMER3 amino-acid profile (see <see cref="Parse(TextReader)"/>).</exception>
    public static Plan7ProfileHmm Parse(string hmmText)
    {
        ArgumentNullException.ThrowIfNull(hmmText);
        using var reader = new StringReader(hmmText);
        return Parse(reader);
    }

    /// <summary>
    /// Parses one HMMER3 ASCII profile (save-file formats 3/a to 3/f) from a reader and leaves the reader after its closing <c>//</c>.
    /// </summary>
    /// <remarks>
    /// Follows <c>read_asc30hmm</c> of HMMER 3.4 (<c>p7_hmmfile.c</c>): NAME, LENG and ALPH are mandatory; a GA, TC or NC line of an amino-acid
    /// model needs two numbers; STATS lines must be <c>LOCAL</c> and complete (all three or none); the line after node LENG must be <c>//</c>.
    /// Two leniencies: a missing final <c>//</c> at the end of the text is accepted, and the per-node annotation fields (MAP, CONS, RF, MM, CS)
    /// are neither required nor read. A profile without a COMPO line gets the composition <c>p7_hmm_SetComposition</c> would store
    /// (hmmbuild always writes the line; <c>hmmsearch</c> 3.4 computes its bias filter from an unset placeholder, −1 per residue, when it is missing).
    /// </remarks>
    /// <exception cref="FormatException">Not a HMMER3 profile, not <c>ALPH amino</c>, truncated, or a malformed line.</exception>
    public static Plan7ProfileHmm Parse(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return ParseProfile(reader, reader.ReadLine());
    }

    /// <summary>
    /// Parses every profile of a HMMER3 ASCII profile file ("a profile file consists of one or more profiles", each ending with <c>//</c>;
    /// HMMER User's Guide v3.4), e.g. a Pfam-A subset, in file order.
    /// </summary>
    /// <exception cref="FormatException">A profile is malformed (raised when the enumeration reaches it).</exception>
    public static IEnumerable<Plan7ProfileHmm> ParseAll(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        return Enumerate(reader);

        static IEnumerable<Plan7ProfileHmm> Enumerate(TextReader reader)
        {
            string? line;
            while ((line = reader.ReadLine()) is not null)
                if (!string.IsNullOrWhiteSpace(line))
                    yield return ParseProfile(reader, line);
        }
    }

    private static Plan7ProfileHmm ParseProfile(TextReader reader, string? versionLine)
    {
        string version = versionLine is null ? string.Empty : FirstToken(versionLine);
        if (version.Length != 8 || !version.StartsWith("HMMER3/", StringComparison.Ordinal) || version[7] is < 'a' or > 'f')
            throw new FormatException("Not a HMMER3 profile: missing 'HMMER3/a' to 'HMMER3/f' version line.");
        bool format3a = version[7] == 'a';

        string name = string.Empty, accession = string.Empty, description = string.Empty;
        int length = -1;
        bool amino = false;
        BitCutoff? ga = null, tc = null, nc = null;
        // STATS LOCAL <MSV|VITERBI|FORWARD> <location> <slope>. null until a line is seen.
        double? msvMu = null, msvLambda = null;
        double? vitMu = null, vitLambda = null;
        double? fwdTau = null, fwdLambda = null;

        // Header section: parsed line-by-line as tag/value until the 'HMM' keyword line.
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            var tag = FirstToken(line);
            if (tag == "HMM")
                break;

            switch (tag)
            {
                case "NAME": name = FirstToken(Rest(line)); break;
                case "ACC": accession = FirstToken(Rest(line)); break;
                case "DESC": description = Rest(line); break;
                case "LENG":
                    if (!int.TryParse(FirstToken(Rest(line)), NumberStyles.Integer, CultureInfo.InvariantCulture, out length))
                        throw new FormatException($"Invalid model length on the LENG line ('{line.Trim()}').");
                    break;
                case "ALPH": amino = string.Equals(FirstToken(Rest(line)), "amino", StringComparison.OrdinalIgnoreCase); break;
                case "GA": ga = ParseCutoff(line); break;
                case "TC": tc = ParseCutoff(line); break;
                case "NC": nc = ParseCutoff(line); break;
                case "STATS":
                    // STATS LOCAL <distribution> <location> <slope>; format 3/a: STATS LOCAL VLAMBDA|VMU|FTAU <value> (p7_hmmfile.c).
                    var sToks = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                    if (sToks.Length < (format3a ? 4 : 5) || !string.Equals(sToks[1], "LOCAL", StringComparison.OrdinalIgnoreCase))
                        throw MalformedStats(line);
                    double f1 = ParseHeaderNumber(sToks[3], line);
                    double f2 = format3a ? double.NaN : ParseHeaderNumber(sToks[4], line);
                    switch (sToks[2].ToUpperInvariant())
                    {
                        case "MSV" when !format3a: msvMu = f1; msvLambda = f2; break;
                        case "VITERBI" when !format3a: vitMu = f1; vitLambda = f2; break;
                        case "FORWARD" when !format3a: fwdTau = f1; fwdLambda = f2; break;
                        case "VLAMBDA" when format3a: msvLambda = vitLambda = fwdLambda = f1; break;
                        case "VMU" when format3a: msvMu = vitMu = f1; break;
                        case "FTAU" when format3a: fwdTau = f1; break;
                        default: throw MalformedStats(line);
                    }
                    break;
            }
        }

        if (line is null)
            throw new FormatException("Truncated profile: no 'HMM' main-model header found.");
        if (name.Length == 0)
            throw new FormatException("Missing NAME line (mandatory).");
        if (!amino)
            throw new FormatException("Only amino-acid (ALPH amino) profiles are supported.");
        if (length <= 0)
            throw new FormatException("Missing or invalid LENG (model length).");

        // "All three lines or none of them must be present" (HMMER User's Guide v3.4; p7_hmmfile.c: "Missing one or more STATS parameter lines").
        ScoreStatistics? stats = null;
        if (msvMu is not null && msvLambda is not null && vitMu is not null && vitLambda is not null && fwdTau is not null && fwdLambda is not null)
            stats = new ScoreStatistics(msvMu.Value, msvLambda.Value, vitMu.Value, vitLambda.Value, fwdTau.Value, fwdLambda.Value);
        else if (msvMu is not null || msvLambda is not null || vitMu is not null || fwdTau is not null)
            throw new FormatException("Missing one or more STATS parameter lines (all three or none must be present).");
        if (stats is { } st && !(st.MsvLambda > 0 && st.ViterbiLambda > 0 && st.ForwardLambda > 0))
            throw new FormatException("STATS slope (lambda) values must be positive.");

        // The 'HMM' tag line itself carries the symbol-alphabet header (already consumed by the
        // break above). The single line that follows is the transition column header — also for
        // human readability only. Per the HMMER User's Guide, "the parser always skips the line
        // after the HMM tag line." Skip exactly that one line.
        _ = reader.ReadLine();

        const int K = 20;
        // Grown node by node: a wrong, huge LENG fails at the first missing node instead of allocating for it.
        var matchEmissionLn = new List<double[]> { null! };
        var insertEmissionLn = new List<double[]>();
        var transitionLn = new List<double[]>();
        double[]? compoLn = null;

        // Optional COMPO line, then the two lines of the BEGIN node: insert-0 emissions and begin transitions.
        string next = ReadRequired(reader);
        if (FirstToken(next) == "COMPO")
        {
            compoLn = NegLogToLn(ParseNumbers(next, skipFirst: 1, count: K));
            next = ReadRequired(reader);
        }
        insertEmissionLn.Add(NegLogToLn(ParseNumbers(next, skipFirst: 0, count: K)));
        transitionLn.Add(NegLogToLn(ParseNumbers(ReadRequired(reader), skipFirst: 0, count: TransitionsPerNode)));

        // Each node k (1..M) has three lines: match emissions (prefixed by node number),
        // insert emissions, state transitions.
        for (int k = 1; k <= length; k++)
        {
            var matchLine = ReadRequired(reader);
            if (!int.TryParse(FirstToken(matchLine), NumberStyles.Integer, CultureInfo.InvariantCulture, out int node) || node != k)
                throw new FormatException($"Node order error: expected node {k}, found '{FirstToken(matchLine)}'.");
            matchEmissionLn.Add(NegLogToLn(ParseNumbers(matchLine, skipFirst: 1, count: K)));
            insertEmissionLn.Add(NegLogToLn(ParseNumbers(ReadRequired(reader), skipFirst: 0, count: K)));
            transitionLn.Add(NegLogToLn(ParseNumbers(ReadRequired(reader), skipFirst: 0, count: TransitionsPerNode)));
        }

        if (NextNonBlank(reader) is { } extra)
            throw new FormatException($"Expected closing '//' after node {length}; found '{FirstToken(extra)}' (LENG does not match the model?).");

        return new Plan7ProfileHmm(name, accession, description, length, ga?.Sequence, stats,
            matchEmissionLn.ToArray(), insertEmissionLn.ToArray(), transitionLn.ToArray(), HmmerAminoBackgroundLn, compoLn)
        {
            GatheringCutoff = ga,
            TrustedCutoff = tc,
            NoiseCutoff = nc,
        };
    }

    private static FormatException MalformedStats(string line)
        => new($"Failed to parse the STATS line ('{line.Trim()}').");

    private static double ParseHeaderNumber(string token, string line)
        => double.TryParse(token, NumberStyles.Float, CultureInfo.InvariantCulture, out var v) && double.IsFinite(v)
            ? v
            : throw new FormatException($"Invalid number '{token}' in the header line '{line.Trim()}'.");

    // GA / TC / NC line: "<sequence cutoff> <domain cutoff>;" (HMMER User's Guide: "GA <f> <f>"). HMMER accepts a single value for DNA/RNA
    // models only (p7_hmmfile.c: "Too few fields on GA line").
    private static BitCutoff ParseCutoff(string line)
    {
        var t = line.Split(new[] { ' ', '\t', ';' }, StringSplitOptions.RemoveEmptyEntries);
        if (t.Length < 3)
            throw new FormatException($"Too few fields on the {t[0]} line: sequence and domain cutoff expected ('{line.Trim()}').");
        return new BitCutoff(ParseHeaderNumber(t[1], line), ParseHeaderNumber(t[2], line));
    }

    /// <summary>Loads one of the bundled CC0 Pfam profiles embedded in this assembly.</summary>
    /// <param name="resourceFileName">e.g. "PF00018_SH3_1.hmm".</param>
    internal static Plan7ProfileHmm LoadEmbedded(string resourceFileName)
    {
        var asm = typeof(Plan7ProfileHmm).Assembly;
        // Embedded resource names are "<RootNamespace>.Resources.<file>".
        string resourceName = $"Seqeron.Genomics.Analysis.Resources.{resourceFileName}";
        using var stream = asm.GetManifestResourceStream(resourceName)
            ?? throw new InvalidOperationException($"Embedded profile not found: {resourceName}");
        using var reader = new StreamReader(stream);
        return Parse(reader);
    }

    #endregion

    #region Scoring

    /// <summary>
    /// Glocal Viterbi log-odds score (in nats): the best single full-profile path
    /// B → (M/I/D over nodes 1..M) → E aligned to the whole sequence.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The whole sequence has to be explained by the core model, so this score is meaningful for an already excised
    /// domain only: residues before and after the domain are charged as insertions. To find domains in a protein, or
    /// to compare with the GA thresholds and STATS calibration of a profile (both refer to HMMER's local multihit
    /// scores), use <see cref="SearchSequence(string, bool)"/> or <see cref="HmmSearch"/>.
    /// </para>
    /// <para>
    /// Recurrence (Durbin et al. 1998, §5.4; reproduced in Stanford CS273 lecture 7):
    /// V^M_j(i) = log(e_Mj(x_i)/q_xi) + max{V^M_{j-1}(i-1)+a_{M(j-1)M(j)},
    ///                                       V^I_{j-1}(i-1)+a_{I(j-1)M(j)},
    ///                                       V^D_{j-1}(i-1)+a_{D(j-1)M(j)}};
    /// V^I_j(i) = log(e_Ij(x_i)/q_xi) + max{V^M_j(i-1)+a_{M(j)I(j)}, V^I_j(i-1)+a_{I(j)I(j)}};
    /// V^D_j(i) = max{V^M_{j-1}(i)+a_{M(j-1)D(j)}, V^D_{j-1}(i)+a_{D(j-1)D(j)}}.
    /// Emissions are log-odds against the null1 background q (HMMER <c>p7_AminoFrequencies</c>).
    /// </para>
    /// <para>
    /// Equals HMMER 3.4 <c>p7_GViterbi</c> on a <c>p7_UNIGLOCAL</c> profile of target length 0, with two parameters
    /// that <c>p7_ProfileConfig</c> replaces taken from the .hmm file: the insert emissions (HMMER sets their log-odds
    /// to 0) and B→M1 (HMMER uses 1 − B→D1). As in the HMMER search profile, I0 and I_M are not used.
    /// </para>
    /// </remarks>
    public double ViterbiScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return RunGlocal(sequence, viterbi: true);
    }

    /// <summary>
    /// Glocal Forward log-odds score (in nats): the full log-likelihood summed (log-sum-exp)
    /// over all full-profile paths B → 1..M → E. Same recurrence as <see cref="ViterbiScore"/>
    /// with max replaced by log-sum-exp (Durbin et al. 1998, §3.6 / §5.4).
    /// </summary>
    public double ForwardScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return RunGlocal(sequence, viterbi: false);
    }

    private double RunGlocal(string sequence, bool viterbi)
    {
        int n = sequence.Length;
        int m = Length;

        // DP rows indexed by node j (0..m). We process residue by residue (i = 0..n).
        // Use two columns (i-1, i) for M/I/D at each node.
        double[] prevM = NewRow(m), prevI = NewRow(m), prevD = NewRow(m);
        double[] curM = NewRow(m), curI = NewRow(m), curD = NewRow(m);

        // i = 0: no residues consumed. Only the all-delete path through the profile is possible.
        // Begin is mute. V^M_j(0) = -inf (a match must emit). D states: B->D1, then D->D chain.
        prevM[0] = 0.0; // node 0 = BEGIN; -inf in every later column, so no residue can precede the path (generic_viterbi.c: XMX(0,p7G_B) = 0)
        prevD[0] = double.NegativeInfinity;
        prevI[0] = double.NegativeInfinity;
        // D_1(0): from begin B->D1
        if (m >= 1)
        {
            prevD[1] = _transitionLn[0][TMD]; // B->D1 stored as M_0->D_1
            for (int j = 2; j <= m; j++)
                prevD[j] = prevD[j - 1] + _transitionLn[j - 1][TDD];
            prevM[1] = double.NegativeInfinity;
        }

        for (int i = 1; i <= n; i++)
        {
            int a = ResidueOf(sequence[i - 1]);

            for (int j = 0; j <= m; j++) { curM[j] = curI[j] = curD[j] = double.NegativeInfinity; }

            for (int j = 1; j <= m; j++)
            {
                double matchOdds = EmissionLogOdds(_matchEmissionLn[j], a);

                // Predecessors of M_j: from node j-1 (M/I/D) at i-1. Node 0 is BEGIN: score 0 before the first residue (prevM[0]), impossible later.
                double fromM = prevM[j - 1];
                double mPred = Combine(viterbi,
                    Add(fromM, _transitionLn[j - 1][TMM]),
                    Add(prevI[j - 1], _transitionLn[j - 1][TIM]),
                    Add(prevD[j - 1], _transitionLn[j - 1][TDM]));
                curM[j] = Add(matchOdds, mPred);

                // I_j: stays at node j, from M_j/I_j/D_j at i-1.
                double insertOdds = EmissionLogOdds(_insertEmissionLn[j], a);
                double iPred = Combine(viterbi,
                    Add(prevM[j], _transitionLn[j][TMI]),
                    Add(prevI[j], _transitionLn[j][TII]));
                curI[j] = Add(insertOdds, iPred);
            }

            // D_j at current i: depends on M_{j-1}/D_{j-1} at the SAME i (mute states, no emission).
            for (int j = 1; j <= m; j++)
            {
                double fromM = curM[j - 1];
                curD[j] = Combine(viterbi,
                    Add(fromM, _transitionLn[j - 1][TMD]),
                    Add(curD[j - 1], _transitionLn[j - 1][TDD]));
            }

            (prevM, curM) = (curM, prevM);
            (prevI, curI) = (curI, prevI);
            (prevD, curD) = (curD, prevD);
        }

        // End: E is reached from M_m (and D_m) at i = n. Final node's M_m->E and D_m->E are
        // probability 1.0 (log 0) by HMMER convention for glocal full-length alignment.
        double end = Combine(viterbi, prevM[m], prevD[m]);
        return end;
    }

    // Emission log-odds in nats: ln P(a | state) - ln q_a. '*' (prob 0) → -inf.
    private double EmissionLogOdds(double[] emissionLn, int residueIndex)
    {
        if (residueIndex == NonResidue) return double.NegativeInfinity; // HMMER modelconfig.c: sc[Kp-2] (nonresidue '*') = -eslINFINITY
        if (residueIndex < 0) return 0.0; // unknown letter: treat as background (odds 1).
        if (residueIndex >= DegenerateFirst) return ExpectedLogOdds(emissionLn, _backgroundLn, _backgroundProb, residueIndex); // B/J/Z/X: expectation over the members (esl_abc_FExpectScVec)
        double e = emissionLn[residueIndex];
        if (double.IsNegativeInfinity(e)) return double.NegativeInfinity;
        return e - _backgroundLn[residueIndex];
    }

    private static double[] NewRow(int m)
    {
        var r = new double[m + 1];
        for (int j = 0; j <= m; j++) r[j] = double.NegativeInfinity;
        return r;
    }

    private static double Add(double a, double b)
    {
        if (double.IsNegativeInfinity(a) || double.IsNegativeInfinity(b)) return double.NegativeInfinity;
        return a + b;
    }

    private static double Combine(bool viterbi, double a, double b)
        => viterbi ? Math.Max(a, b) : LogSumExp(a, b);

    private static double Combine(bool viterbi, double a, double b, double c)
        => viterbi ? Math.Max(a, Math.Max(b, c)) : LogSumExp(LogSumExp(a, b), c);

    // ln(e^a + e^b): the canonical implementation (StatisticsHelper), under the name the DP recurrences use.
    private static double LogSumExp(double a, double b) => StatisticsHelper.LogAddExp(a, b);

    #endregion

    #region HMMER local-multihit Forward + null2 (opt-in; hmmsearch parity)

    // HMMER multihit unannotated-flank count nj = 1 (one J state allowed between hits); the
    // single-hit modes use nj = 0. modelconfig.c p7_ProfileConfig: "gm->nj = 1.0f" for multihit.
    private const double MultihitNj = 1.0;

    // HMMER null1 background self-transition omega for the null2 mixture weight: bg->omega = 1/256
    // (p7_bg.c: "bg->omega = 1./256."). Used in seqbias = logsum(0, log(omega) + sum n2sc).
    private const double Null2Omega = 1.0 / 256.0;

    // ln 2 — HMMER reports bit scores as nats / ln 2 (eslCONST_LOG2).
    private const double Ln2 = 0.69314718055994530941723212145818;

    // HMMER's standard amino-acid background frequencies, in alphabet order ACDEFGHIKLMNPQRSTVWY.
    // Verbatim from p7_AminoFrequencies() (EddyRivasLab/hmmer src/hmmer.c): "average Swiss-Prot
    // residue composition". Match emissions are scored against THIS background (bg->f), not the profile's
    // COMPO line, which HMMER uses for the biased-composition filter only.
    internal static readonly double[] HmmerAminoBackground =
    {
        0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
        0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
        0.0540687, 0.0673417, 0.0114135, 0.0304133,
    };
    private static readonly double[] HmmerAminoBackgroundLn = BuildBackgroundLn();

    private static double[] BuildBackgroundLn()
    {
        var ln = new double[20];
        for (int i = 0; i < 20; i++) ln[i] = Math.Log(HmmerAminoBackground[i]);
        return ln;
    }

    // Emission log-odds (nats) against HMMER's standard amino background bg->f (NOT the COMPO line):
    // ln P(a | M_k) - ln bg->f[a]. Used only by the hmmsearch-parity local/null2 path.
    private static double EmissionLogOddsHmmer(double[] emissionLn, int residueIndex)
    {
        if (residueIndex == NonResidue) return double.NegativeInfinity; // HMMER modelconfig.c: nonresidue '*' scores -eslINFINITY in every match state
        if (residueIndex < 0) return 0.0;
        if (residueIndex >= DegenerateFirst) return ExpectedLogOdds(emissionLn, HmmerAminoBackgroundLn, HmmerAminoBackground, residueIndex);
        double e = emissionLn[residueIndex];
        if (double.IsNegativeInfinity(e)) return double.NegativeInfinity;
        return e - HmmerAminoBackgroundLn[residueIndex];
    }

    // Score of a degenerate residue code (B, J, Z, X): Easel esl_abc_FExpectScVec, applied by HMMER p7_ProfileConfig (modelconfig.c) to the match-state
    // log-odds row: sc[x] = Σ_{y in degen(x)} sc[y] p[y] / Σ p[y] with p = the null background bg->f (the average of the LOG-odds, weighted by background).
    // A member scoring -infinity makes the expectation -infinity.
    private static double ExpectedLogOdds(double[] emissionLn, double[] backgroundLn, double[] backgroundProb, int code)
    {
        double num = 0.0, den = 0.0;
        foreach (int y in DegenMembers[code - DegenerateFirst])
        {
            double e = emissionLn[y];
            if (double.IsNegativeInfinity(e)) return double.NegativeInfinity;
            double p = backgroundProb[y];
            num += (e - backgroundLn[y]) * p;
            den += p;
        }
        return num / den;
    }

    // Null2 odds of a residue code in the log-odds array of the 20 residues: degenerate codes take the UNWEIGHTED average of the members' odds
    // (Easel esl_abc_FAvgScVec on the null2 odds vector; HMMER p7_GNull2_ByExpectation / p7_Null2_ByTrace); the other codes (nonresidue, unknown) are 1.
    private static double Null2LnOf(double[] null2OddsLn, int code)
    {
        if (code < 0) return 0.0;
        if (code < DegenerateFirst) return null2OddsLn[code];
        int[] members = DegenMembers[code - DegenerateFirst];
        double sum = 0.0;
        foreach (int y in members) sum += Math.Exp(null2OddsLn[y]);
        return Math.Log(sum / members.Length);
    }

    /// <summary>
    /// HMMER <c>hmmsearch</c>-style <b>local multihit</b> Forward log-odds score (in nats) of the
    /// whole sequence, summed over all local-alignment paths through the Plan7 special states
    /// N → B → (local entry M<sub>k</sub>) → … → E → {J loop | C} (Eddy 2011, <i>PLoS Comput Biol</i>
    /// 7:e1002195; HMMER <c>generic_fwdback.c</c> <c>p7_GForward</c> with <c>p7_LOCAL</c> config).
    /// </summary>
    /// <remarks>
    /// <para>
    /// This is the opt-in <b>local</b> counterpart of the glocal <see cref="ForwardScore"/>; the glocal
    /// path and all defaults are unchanged. Local entry probabilities are the occupancy-weighted
    /// B→M<sub>k</sub> of <c>modelconfig.c</c> <c>p7_ProfileConfig</c>:
    /// <c>t(B→M_k) = occ[k] / Σ_i occ[i]·(M−i+1)</c>; local exit M<sub>k</sub>→E and D<sub>k</sub>→E
    /// are probability 1 (<c>esc = 0</c>) for every node. The N/J/C self-loop and move transitions are
    /// the length-dependent <see cref="ReconfigLength"/> values
    /// <c>pmove = (2+nj)/(L+2+nj)</c>, <c>ploop = 1−pmove</c>, with the multihit E→{J,C} split of
    /// <c>−ln 2</c> each. Returns the Forward nat score <c>x_C(L) + t(C→T)</c>.
    /// </para>
    /// </remarks>
    public double LocalForwardScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return RunLocalForward(sequence);
    }

    /// <summary>
    /// HMMER <c>hmmsearch</c>-parity per-sequence <b>bit score</b>: the local-multihit Forward nat
    /// score converted to bits against the null1 model and corrected by the <b>null2</b>
    /// biased-composition score, exactly as the HMMER pipeline computes a reported sequence score
    /// (<c>p7_pipeline.c</c> <c>p7_Pipeline</c>; Eddy 2011 §"Biased composition correction").
    /// </summary>
    /// <remarks>
    /// <para>
    /// score (bits) = <c>(fwd − (nullsc + seqbias)) / ln 2</c>, where:
    /// <list type="bullet">
    /// <item><c>fwd</c> = <see cref="LocalForwardScore"/> (nats);</item>
    /// <item><c>nullsc = L·ln(p1) + ln(1−p1)</c>, <c>p1 = L/(L+1)</c> — the null1 score
    ///   (<c>p7_bg.c</c> <c>p7_bg_NullOne</c>);</item>
    /// <item><c>seqbias = logsumexp(0, ln(omega) + Σ_i ln null2[x_i])</c> over the whole sequence,
    ///   with <c>omega = 1/256</c> and the per-residue null2 odds ratios computed by posterior
    ///   expectation (<c>generic_null2.c</c> <c>p7_GNull2_ByExpectation</c>).</item>
    /// </list>
    /// </para>
    /// <para>
    /// HMMER bounds the null2 correction to the per-domain envelope after domain definition; this
    /// implementation applies the posterior-expectation null2 over the full sequence, which matches
    /// hmmsearch to within single-precision rounding for a well-resolved single-domain target (the
    /// dominant case). See the algorithm doc for the residual.
    /// </para>
    /// <para>
    /// This is the whole-sequence-null2 approximation. The score <c>hmmsearch</c> reports (and the one the BUSCO / profile-completeness callers use) is
    /// <see cref="SearchSequence"/> (<c>BitScore</c> = <c>max(seq_score, sum_score)</c>) / <see cref="HmmSearchSequenceBitScore"/> (envelope null2): on the
    /// real hmmsearch 3.4 corpus it is within the 0.1-bit rounding of the tblout column on 163 of 163 sequences (153 before the ensemble null2 of multi-domain regions, R13, F1090-F1091), this method on 101 (R10-WP18, F982).
    /// </para>
    /// </remarks>
    /// <returns>The null2-corrected per-sequence bit score (may be negative).</returns>
    public double HmmSearchBitScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0) return double.NegativeInfinity;

        double nullsc = NullOneScore(sequence.Length);
        double seqbias = SequenceNull2Bias(sequence, out double forwardNats);
        return (forwardNats - (nullsc + seqbias)) / Ln2;
    }

    /// <summary>
    /// The uncorrected (pre-null2) local-multihit Forward bit score
    /// <c>(fwd − nullsc) / ln 2</c> — HMMER's <c>pre_score</c> (<c>p7_pipeline.c</c>), the score
    /// before the biased-composition correction. Equals <see cref="HmmSearchBitScore"/> plus the
    /// bias correction in bits.
    /// </summary>
    public double LocalForwardBitScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0) return double.NegativeInfinity;
        double fwd = LocalForwardScore(sequence);
        return (fwd - NullOneScore(sequence.Length)) / Ln2;
    }

    /// <summary>
    /// The null2 biased-composition correction in <b>bits</b> for the whole sequence:
    /// <c>seqbias / ln 2</c>, where <c>seqbias = logsumexp(0, ln(omega) + Σ_i ln null2[x_i])</c>.
    /// This is HMMER's reported "bias" column. Equals
    /// <see cref="LocalForwardBitScore"/> − <see cref="HmmSearchBitScore"/>.
    /// </summary>
    public double Null2BiasBits(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0) return 0.0;
        return SequenceNull2Bias(sequence, out _) / Ln2;
    }

    /// <summary>HMMER null1 model log score: <c>L·ln(p1) + ln(1−p1)</c> with <c>p1 = L/(L+1)</c>.</summary>
    private static double NullOneScore(int length)
    {
        double p1 = (double)length / (length + 1);
        return length * Math.Log(p1) + Math.Log(1.0 - p1);
    }

    // seqbias (nats) = logsumexp(0, ln(omega) + Σ_i ln null2[x_i]) over the whole sequence, with the null2 of one Forward/Backward decoding of it
    // (generic_fwdback.c, generic_decoding.c, generic_null2.c p7_GNull2_ByExpectation); an out-of-alphabet residue uses ratio 1.
    private double SequenceNull2Bias(string sequence, out double forwardNats)
    {
        int n = sequence.Length;
        var dsq = new int[n + 1];
        for (int i = 1; i <= n; i++) dsq[i] = ResidueOf(sequence[i - 1]);
        var f = RunForwardBackward(dsq, n, configLength: n, multihit: true);
        forwardNats = f.ForwardNats;
        double[] null2OddsLn = Null2ByExpectation(f, n);
        double sum = 0.0;
        for (int i = 1; i <= n; i++) sum += Null2LnOf(null2OddsLn, dsq[i]);
        return LogSumExp(0.0, Math.Log(Null2Omega) + sum);
    }

    // Local-mode B->M_k entry scores (nats), 1-based on node k. Computed once per call from the
    // model occupancy (modelconfig.c p7_ProfileConfig local-entry block + p7_hmm.c
    // p7_hmm_CalculateOccupancy). Returns log(occ[k] / Z).
    private double[] LocalEntryLn()
    {
        int m = Length;
        double[] occ = MatchOccupancy();
        double z = 0.0;
        for (int k = 1; k <= m; k++) z += occ[k] * (m - k + 1);

        var bm = new double[m + 1];
        bm[0] = double.NegativeInfinity;
        for (int k = 1; k <= m; k++) bm[k] = Math.Log(occ[k] / z);
        return bm;
    }

    // Match-state occupancy occ[k] (probability M_k is used), p7_hmm_CalculateOccupancy:
    //   occ[1] = t0(M->I) + t0(M->M); occ[k] = occ[k-1]*(t_{k-1}(MM)+t_{k-1}(MI)) + (1-occ[k-1])*t_{k-1}(DM).
    private double[] MatchOccupancy()
    {
        var occ = new double[Length + 1];
        occ[1] = Math.Exp(_transitionLn[0][TMI]) + Math.Exp(_transitionLn[0][TMM]);
        for (int k = 2; k <= Length; k++)
        {
            double tmmMi = Math.Exp(_transitionLn[k - 1][TMM]) + Math.Exp(_transitionLn[k - 1][TMI]);
            double tdm = Math.Exp(_transitionLn[k - 1][TDM]);
            occ[k] = occ[k - 1] * tmmMi + (1.0 - occ[k - 1]) * tdm;
        }
        return occ;
    }

    // Mean residue composition emitted by the model (p7_hmm.c p7_hmm_SetComposition), i.e. what hmmbuild writes on the COMPO line:
    // emissions weighted by the match occupancy and by the expected insert occupancy iocc[k] = occ[k]*t_k(MI)/t_k(IM), normalised.
    private double[] AverageComposition()
    {
        double[] mocc = MatchOccupancy(); // mocc[0] = 0: node 0 has no match state
        var compo = new double[20];
        for (int k = 0; k <= Length; k++)
        {
            double toInsert = _transitionLn[k][TMI];
            double weight = k == 0 ? 1.0 : mocc[k];
            double iocc = double.IsNegativeInfinity(toInsert) ? 0.0 : weight * Math.Exp(toInsert - _transitionLn[k][TIM]);
            for (int a = 0; a < 20; a++)
            {
                compo[a] += iocc * Math.Exp(_insertEmissionLn[k][a]);
                if (k > 0) compo[a] += mocc[k] * Math.Exp(_matchEmissionLn[k][a]);
            }
        }
        double total = compo.Sum();
        return Array.ConvertAll(compo, c => c / total);
    }

    // Local-mode Forward in double precision and log space, after generic_fwdback.c p7_GForward (esc = 0 for local exit).
    private double RunLocalForward(string sequence)
    {
        int n = sequence.Length;
        int m = Length;
        if (n == 0) return double.NegativeInfinity;

        double[] bm = LocalEntryLn();

        // Length config (p7_ReconfigLength): N/J/C loop & move; multihit E split = -ln 2.
        double pmove = (2.0 + MultihitNj) / (n + 2.0 + MultihitNj);
        double ploop = 1.0 - pmove;
        double xLoop = Math.Log(ploop);  // N/J/C LOOP
        double xMove = Math.Log(pmove);  // N/J/C MOVE
        double eMove = -Ln2, eLoop = -Ln2; // multihit E->C / E->J
        const double esc = 0.0;            // local exit M_k/D_k -> E

        var dsq = new int[n + 1];
        for (int i = 1; i <= n; i++) dsq[i] = ResidueOf(sequence[i - 1]);

        // Full Forward matrices (needed for decoding). [i][k] for M/I/D; specials per i.
        double[][] fM = NewMatrix(n, m), fI = NewMatrix(n, m), fD = NewMatrix(n, m);
        var fN = NegRow(n); var fB = NegRow(n); var fE = NegRow(n); var fC = NegRow(n); var fJ = NegRow(n);
        fN[0] = 0.0; fB[0] = xMove;

        for (int i = 1; i <= n; i++)
        {
            int x = dsq[i];
            double e = double.NegativeInfinity;
            for (int k = 1; k < m; k++)
            {
                double mPred = LogSumExp(
                    LogSumExp(Add(fM[i - 1][k - 1], _transitionLn[k - 1][TMM]), Add(fI[i - 1][k - 1], _transitionLn[k - 1][TIM])),
                    LogSumExp(Add(fB[i - 1], bm[k]), Add(fD[i - 1][k - 1], _transitionLn[k - 1][TDM])));
                fM[i][k] = Add(mPred, EmissionLogOddsHmmer(_matchEmissionLn[k], x));
                // Insert log-odds is 0 (HMMER hardwires insert emissions to background; modelconfig.c).
                fI[i][k] = LogSumExp(Add(fM[i - 1][k], _transitionLn[k][TMI]), Add(fI[i - 1][k], _transitionLn[k][TII]));
                fD[i][k] = LogSumExp(Add(fM[i][k - 1], _transitionLn[k - 1][TMD]), Add(fD[i][k - 1], _transitionLn[k - 1][TDD]));
                e = LogSumExp(LogSumExp(Add(fM[i][k], esc), Add(fD[i][k], esc)), e);
            }
            double mPredM = LogSumExp(
                LogSumExp(Add(fM[i - 1][m - 1], _transitionLn[m - 1][TMM]), Add(fI[i - 1][m - 1], _transitionLn[m - 1][TIM])),
                LogSumExp(Add(fB[i - 1], bm[m]), Add(fD[i - 1][m - 1], _transitionLn[m - 1][TDM])));
            fM[i][m] = Add(mPredM, EmissionLogOddsHmmer(_matchEmissionLn[m], x));
            fD[i][m] = LogSumExp(Add(fM[i][m - 1], _transitionLn[m - 1][TMD]), Add(fD[i][m - 1], _transitionLn[m - 1][TDD]));
            e = LogSumExp(LogSumExp(fM[i][m], fD[i][m]), e);
            fE[i] = e;
            fJ[i] = LogSumExp(Add(fJ[i - 1], xLoop), Add(e, eLoop));
            fC[i] = LogSumExp(Add(fC[i - 1], xLoop), Add(e, eMove));
            fN[i] = Add(fN[i - 1], xLoop);
            fB[i] = LogSumExp(Add(fN[i], xMove), Add(fJ[i], xMove));
        }

        return Add(fC[n], xMove);
    }

    private static double[][] NewMatrix(int n, int m)
    {
        var mat = new double[n + 1][];
        for (int i = 0; i <= n; i++) mat[i] = NewRow(m);
        return mat;
    }

    private static double[] NegRow(int n)
    {
        var r = new double[n + 1];
        for (int i = 0; i <= n; i++) r[i] = double.NegativeInfinity;
        return r;
    }

    private static double ExpProb(double fwd, double bck, double overall)
    {
        double v = Add(fwd, bck);
        if (double.IsNegativeInfinity(v)) return 0.0;
        return Math.Exp(v - overall);
    }

    private static double SafeLog(double v) => v <= 0.0 ? double.NegativeInfinity : Math.Log(v);

    #endregion

    #region Domain / envelope decomposition (p7_domaindef; opt-in; hmmsearch parity)

    // Region-identification thresholds (p7_domaindef.c p7_domaindef_Create):
    //   ddef->rt1 = 0.25;  ddef->rt2 = 0.10;  ddef->rt3 = 0.20;
    private const float Rt1 = 0.25f; // posterior-occupancy trigger to OPEN a region
    private const float Rt2 = 0.10f; // begin/end-flank threshold that BOUNDS a region
    private const float Rt3 = 0.20f; // is_multidomain_region split-point threshold

    // Per-domain reconstruction edge cost uses the multihit-unaligned background log probability
    // ln(n/(n+3)) per unaligned residue (p7_pipeline.c: "(sq->n-Ld) * log(n/(n+3))").
    private const int UnalignedDenomOffset = 3;

    // p7_domaindef_Create() ensemble/clustering defaults (verbatim, p7_domaindef.c):
    //   ddef->nsamples = 200; min_overlap = 0.8; of_smaller = TRUE; max_diagdiff = 4;
    //   ddef->min_posterior = 0.25; ddef->min_endpointp = 0.02;
    private const int EnsembleSamples = 200;        // ddef->nsamples
    private const float MinOverlap = 0.8f;          // ddef->min_overlap (of smaller segment)
    private const int MaxDiagDiff = 4;              // ddef->max_diagdiff
    private const float MinPosterior = 0.25f;       // ddef->min_posterior
    private const float MinEndpointP = 0.02f;       // ddef->min_endpointp

    // HMMER pipeline default RNG seed (p7_pipeline.c: "--seed ... default 42"); the pipeline uses
    // esl_randomness_CreateFast(42) — the Easel LCG — and region_trace_ensemble re-seeds the RNG to
    // this fixed seed before every region (do_reseeding = TRUE for any nonzero seed), so the sampled
    // ensemble is deterministic and reproducible across runs.
    private const uint EnsembleSeed = 42;

    /// <summary>
    /// One automatically-decomposed domain of a target sequence: its posterior-defined envelope,
    /// its null2-corrected per-domain bit score, and its independent ("conditional") E-value.
    /// </summary>
    /// <remarks>
    /// Mirrors a HMMER <c>hmmsearch</c> per-domain line. Coordinates are 1-based inclusive on the
    /// target sequence, matching HMMER's reported <c>env from</c>/<c>env to</c>.
    /// </remarks>
    /// <param name="EnvelopeStart">1-based inclusive envelope start (HMMER <c>env from</c>).</param>
    /// <param name="EnvelopeEnd">1-based inclusive envelope end (HMMER <c>env to</c>).</param>
    /// <param name="BitScore">Null2-corrected per-domain bit score (HMMER per-domain <c>score</c>).</param>
    /// <param name="BiasBits">Per-domain null2 biased-composition correction in bits (HMMER <c>bias</c>).</param>
    /// <param name="IndependentEValue">
    /// Independent E-value <c>i-Evalue = Z·exp(lnP)</c>, <c>lnP = −λ(score−τ)</c> from the Forward
    /// exponential-tail STATS (HMMER per-domain <c>i-Evalue</c>); <c>NaN</c> if the profile is
    /// uncalibrated.</param>
    public readonly record struct DomainEnvelope(
        int EnvelopeStart, int EnvelopeEnd, double BitScore, double BiasBits, double IndependentEValue);

    /// <summary>
    /// Decomposes a target sequence into individual domains exactly as HMMER's
    /// <c>p7_domaindef_ByPosteriorHeuristics()</c> does (Eddy 2011, <i>PLoS Comput Biol</i>
    /// 7:e1002195; HMMER <c>p7_domaindef.c</c>): posterior-decode the multihit Forward/Backward,
    /// identify homologous regions by the per-residue occupancy thresholds, and rescore each
    /// envelope with the null2 biased-composition correction.
    /// </summary>
    /// <remarks>
    /// <para>
    /// This is an <b>opt-in</b> addition; the glocal path, the per-sequence
    /// <see cref="HmmSearchBitScore"/>, and all defaults are unchanged. The decomposition pipeline:
    /// </para>
    /// <list type="number">
    /// <item>Multihit local Forward + Backward over the whole sequence; posterior decoding to the
    ///   per-residue arrays <c>mocc</c> (probability residue i is in a homologous M/I state),
    ///   <c>btot</c>/<c>etot</c> (cumulative expected B/E occurrences) — <c>generic_decoding.c</c>
    ///   <c>p7_GDomainDecoding</c>.</item>
    /// <item>Region identification by the <c>rt1</c>=0.25 trigger and <c>rt2</c>=0.10 flank bound
    ///   (<c>p7_domaindef.c</c> region loop).</item>
    /// <item>The <c>is_multidomain_region</c> test (<c>rt3</c>=0.20): if a region's
    ///   <c>max_z min(E(z), B(z)) ≥ rt3</c> it is flagged as possibly multi-domain and would require
    ///   HMMER's stochastic-traceback clustering — see the residual below. Single-domain regions
    ///   (the well-separated case, e.g. tandem repeats) become envelopes directly.</item>
    /// <item>Per envelope: rerun Forward over the sub-sequence with the model in <b>unihit</b> mode
    ///   but the length model still configured to the <b>full</b> sequence length n (HMMER reconfigs
    ///   to unihit at <c>saveL</c>); null2 by posterior expectation over the envelope; per-domain bit
    ///   score <c>(envsc + (n−Ld)·ln(n/(n+3)) − (nullsc + dombias))/ln 2</c> with
    ///   <c>dombias = logsumexp(0, ln(omega) + Σ ln null2[x])</c> (<c>p7_pipeline.c</c>).</item>
    /// </list>
    /// <para>
    /// For regions flagged multi-domain by the <c>rt3</c> test, HMMER resolves the envelopes by
    /// stochastic-traceback clustering (<c>region_trace_ensemble</c> → <c>p7_spensemble_Cluster</c>,
    /// 200 sampled tracebacks). When <paramref name="clusterOverlapping"/> is <c>true</c> (the
    /// default), that sampling clusterer is run for such regions; when <c>false</c>, the legacy behavior is kept and a
    /// flagged region is emitted as a single envelope.
    /// </para>
    /// </remarks>
    /// <param name="sequence">The target protein sequence.</param>
    /// <param name="clusterOverlapping">
    /// When <c>true</c> (default) a region flagged multi-domain by the <c>rt3</c> test is resolved
    /// into one or more envelopes by stochastic-traceback clustering; when <c>false</c> the region is
    /// emitted as a single envelope (the prior behavior).</param>
    /// <returns>The per-domain envelopes in ascending sequence order; empty for an empty sequence.</returns>
    public IReadOnlyList<DomainEnvelope> FindDomains(string sequence, bool clusterOverlapping = true)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return FindDomainsCore(sequence, clusterOverlapping, null, new float[sequence.Length + 1], out _);
    }

    /// <summary>
    /// The per-sequence bit score exactly as <c>hmmsearch</c> reports it (<c>p7_pipeline.c</c> <c>p7_Pipeline</c> after
    /// <c>p7_domaindef_ByPosteriorHeuristics</c>): <c>seqbias = FLogsum(0, ln omega + Σ n2sc)</c> where <c>n2sc[pos]</c> is the null2 log-odds of the residue
    /// <c>pos</c> filled by <c>rescore_isolated_domain</c> for the envelopes found by <see cref="FindDomains"/> (residues outside every envelope contribute 0),
    /// and <c>score = (fwdsc − (nullsc + seqbias)) / ln 2</c> with <c>fwdsc</c> = local multihit Forward over the whole sequence.
    /// <see cref="HmmSearchBitScore"/> applies one null2 to the whole sequence instead, which equals this value only when a single envelope covers it.
    /// </summary>
    public double HmmSearchSequenceBitScore(string sequence)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (sequence.Length == 0) return double.NegativeInfinity;
        var n2sc = new float[sequence.Length + 1];
        FindDomainsCore(sequence, true, null, n2sc, out float fwdsc);
        return float.IsNaN(fwdsc) ? double.NegativeInfinity : ToBits(fwdsc, sequence.Length, BiasNats(FSum(n2sc)));
    }

    // Shared implementation of FindDomains / FindDomainHits (Plan7ProfileHmm.DomainAlignment.cs), p7_domaindef_ByPosteriorHeuristics in the single-precision arithmetic of
    // hmmsearch (Plan7ProfileHmm.SseProfile.cs). <details>, when non-null, receives one optimal-accuracy-alignment record per envelope; <n2sc> the per-residue null2 log-odds (index 1..n).
    // <forwardNats> = p7_ForwardParser score of the whole sequence.
    private IReadOnlyList<DomainEnvelope> FindDomainsCore(
        string sequence, bool clusterOverlapping, List<DomainDetail>? details, float[] n2sc, out float forwardNats, bool doNull2 = true)
    {
        var result = new List<DomainEnvelope>();
        int n = sequence.Length;
        forwardNats = float.NegativeInfinity;
        if (n == 0) return result;

        var dsq = SseDigitize(sequence);

        // Step 1: multihit Forward + Backward parsers over the whole sequence + posterior decoding of B, E and N/J/C.
        var om = Sse;
        var multihit = SseLengthModel.For(n, multihit: true);
        var oxf = om.NewMatrix(n, full: false);
        var oxb = om.NewMatrix(n, full: false);
        forwardNats = om.Forward(dsq, 1, multihit, oxf);
        // eslERANGE (no alignment at all, or a numeric overflow): no domain definition, hence no hit
        if (float.IsNaN(forwardNats) || !om.Backward(dsq, 1, multihit, oxf, oxb)
            || !SseProfile.DomainDecoding(multihit, oxf, oxb, out float[] btot, out float[] etot, out float[] mocc))
            return result;

        // Step 2: region identification (p7_domaindef.c). i = current region start (-1 = none).
        int regionStart = -1;
        bool triggered = false;
        for (int j = 1; j <= n; j++)
        {
            if (!triggered)
            {
                if (mocc[j] - (btot[j] - btot[j - 1]) < Rt2) regionStart = j;
                else if (regionStart == -1) regionStart = j;
                if (mocc[j] >= Rt1) triggered = true;
            }
            else if (mocc[j] - (etot[j] - etot[j - 1]) < Rt2)
            {
                AddEnvelopes(result, dsq, n, regionStart, j, clusterOverlapping && IsMultidomainRegion(etot, btot, regionStart, j), details, n2sc, doNull2);
                regionStart = -1;
                triggered = false;
            }
        }

        return result;
    }

    // is_multidomain_region (p7_domaindef.c): TRUE if max_z min(E(z), B(z)) >= rt3 over the region.
    private static bool IsMultidomainRegion(float[] etot, float[] btot, int i, int j)
    {
        float max = -1f;
        for (int z = i; z <= j; z++)
        {
            float expectedN = Math.Min(etot[z] - etot[i - 1], btot[j] - btot[z - 1]);
            if (expectedN > max) max = expectedN;
        }
        return max >= Rt3;
    }

    // p7_domaindef_ByPosteriorHeuristics: a region flagged multi-domain by the rt3 test is resolved into envelopes by stochastic-traceback clustering
    // (region_trace_ensemble); any other region is one envelope.
    private void AddEnvelopes(
        List<DomainEnvelope> result, int[] dsq, int n, int i, int j, bool multidomain, List<DomainDetail>? details, float[] n2sc, bool doNull2)
    {
        if (!multidomain)
        {
            RescoreEnvelope(result, dsq, n, i, j, details, n2sc, null2IsDone: false, doNull2);
            return;
        }

        // region_trace_ensemble leaves ddef->n2sc[i..j] = ln(mean over the sampled traces of the null2 odds) (p7_Null2_ByTrace) whether or not a cluster is significant; the
        // envelopes are then rescored with null2_is_done = TRUE, i.e. their domcorrection is the sum of that region-wide n2sc.
        // F2000: a region whose ensemble has no cluster of posterior >= min_posterior yields NO envelope (the loop of p7_domaindef_ByPosteriorHeuristics runs nc = 0 times;
        // p7_Pipeline then returns at nenvelopes == 0): the weakly scoring biased sequences hmmsearch --max does not report (F1630).
        foreach (var (i2, j2) in ClusterEnsemble(SampleRegion(dsq, n, i, j, n2sc, doNull2), EnsembleSamples))
            RescoreEnvelope(result, dsq, n, i2, j2, details, n2sc, null2IsDone: true, doNull2);
    }

    // rescore_isolated_domain + the per-domain bit score of p7_pipeline.c: Forward over dsq[i..j] in UNIHIT mode with the length model still at the FULL sequence length n,
    // posterior decoding, null2 by expectation (unless the region ensemble already set it) and the optimal-accuracy alignment.
    private void RescoreEnvelope(
        List<DomainEnvelope> result, int[] dsq, int n, int i, int j, List<DomainDetail>? details, float[] n2sc, bool null2IsDone, bool doNull2)
    {
        int ld = j - i + 1;
        var om = Sse;
        var unihit = SseLengthModel.For(n, multihit: false);
        var ox1 = om.NewMatrix(ld, full: true);
        var ox2 = om.NewMatrix(ld, full: true);
        float envsc = om.Forward(dsq, i, unihit, ox1);
        // eslERANGE of p7_Decoding: "domain is assumed to be repetitive garbage", the envelope is dropped (eslFAIL)
        if (float.IsNaN(envsc) || !om.Backward(dsq, i, unihit, ox1, ox2) || !SseProfile.Decoding(unihit, ox1, ox2)) return;

        float domcorrection = 0f;
        if (doNull2)
        {
            if (!null2IsDone)
            {
                float[] null2 = om.Null2ByExpectation(ox2);
                for (int p = i; p <= j; p++) n2sc[p] = dsq[p] < 0 ? 0f : MathF.Log(null2[dsq[p]]);
            }

            for (int p = i; p <= j; p++) domcorrection += n2sc[p];
        }

        // bitscore = envsc + (n-Ld)*ln(n/(n+3));  dombias = FLogsum(0, ln(omega)+domcorrection);  bitscore = (bitscore - (nullsc + dombias)) / ln 2
        float bits = (float)(envsc + (n - ld) * Math.Log((float)n / (float)(n + UnalignedDenomOffset)));
        float dombias = doNull2 ? BiasNats(domcorrection) : 0f; // --nonull2: dombias = 0 (p7_pipeline.c)
        bits = ToBits(bits, n, dombias);

        // i-Evalue = Z*exp(lnP); lnP = esl_exp_logsurv(bits, FTAU, FLAMBDA). Z handled by the caller; here Z = 1 (single target).
        double iEvalue = Statistics is { } s ? ExponentialSurvival(bits, s.ForwardTau, s.ForwardLambda) : double.NaN;
        var envelope = new DomainEnvelope(i, j, bits, dombias / Ln2, iEvalue);
        result.Add(envelope);
        if (details is null) return;
        om.OptimalAccuracy(ox2, ox1);
        details.Add(new DomainDetail(AlignEnvelope(om.OptimalAccuracyTrace(ox2, ox1), dsq, envelope), envsc, domcorrection));
    }

    // seqbias / dombias of p7_pipeline.c in nats: p7_FLogsum(0.0, log(bg->omega) + sum of the null2 log-odds)
    private static float BiasNats(float correction) => FLogsum(0f, (float)(Math.Log(Null2Omega) + correction));

    // (score - (nullsc + bias)) / eslCONST_LOG2 in the float variables of p7_pipeline.c; nullsc = p7_bg_NullOne
    private static float ToBits(float nats, int n, float biasNats) => ToBits(nats, FloatNullOneScore(n) + biasNats);

    private static float ToBits(float nats, float nullNats) => (float)((nats - nullNats) / Ln2);

    // p7_bg_NullOne in its float variables
    private static float FloatNullOneScore(int n)
    {
        float p1 = (float)n / (float)(n + 1);
        return (float)((float)n * Math.Log(p1) + Math.Log(1.0 - p1));
    }

    // Forward (+ Backward) matrices over a digital sub-sequence dsq[1..len] with the length model
    // configured to configLength (pmove/ploop) and unihit/multihit E-state split. Self-contained so
    // the existing RunLocalForward / defaults stay untouched. Mirrors generic_fwdback.c.
    private ForwardBackward RunForwardBackward(int[] dsq, int len, int configLength, bool multihit)
    {
        int m = Length;
        double[] bm = LocalEntryLn();
        double nj = multihit ? MultihitNj : 0.0;
        double pmove = (2.0 + nj) / (configLength + 2.0 + nj);
        double ploop = 1.0 - pmove;
        double xLoop = Math.Log(ploop);
        double xMove = Math.Log(pmove);
        double eMove = multihit ? -Ln2 : 0.0;        // E->C
        double eLoop = multihit ? -Ln2 : double.NegativeInfinity; // E->J (no J in unihit)
        const double esc = 0.0;

        double[][] fM = NewMatrix(len, m), fI = NewMatrix(len, m), fD = NewMatrix(len, m);
        var fN = NegRow(len); var fB = NegRow(len); var fE = NegRow(len); var fC = NegRow(len); var fJ = NegRow(len);
        fN[0] = 0.0; fB[0] = xMove;

        for (int i = 1; i <= len; i++)
        {
            int x = dsq[i];
            double e = double.NegativeInfinity;
            for (int k = 1; k < m; k++)
            {
                double mPred = LogSumExp(
                    LogSumExp(Add(fM[i - 1][k - 1], _transitionLn[k - 1][TMM]), Add(fI[i - 1][k - 1], _transitionLn[k - 1][TIM])),
                    LogSumExp(Add(fB[i - 1], bm[k]), Add(fD[i - 1][k - 1], _transitionLn[k - 1][TDM])));
                fM[i][k] = Add(mPred, EmissionLogOddsHmmer(_matchEmissionLn[k], x));
                fI[i][k] = LogSumExp(Add(fM[i - 1][k], _transitionLn[k][TMI]), Add(fI[i - 1][k], _transitionLn[k][TII]));
                fD[i][k] = LogSumExp(Add(fM[i][k - 1], _transitionLn[k - 1][TMD]), Add(fD[i][k - 1], _transitionLn[k - 1][TDD]));
                e = LogSumExp(LogSumExp(Add(fM[i][k], esc), Add(fD[i][k], esc)), e);
            }
            double mPredM = LogSumExp(
                LogSumExp(Add(fM[i - 1][m - 1], _transitionLn[m - 1][TMM]), Add(fI[i - 1][m - 1], _transitionLn[m - 1][TIM])),
                LogSumExp(Add(fB[i - 1], bm[m]), Add(fD[i - 1][m - 1], _transitionLn[m - 1][TDM])));
            fM[i][m] = Add(mPredM, EmissionLogOddsHmmer(_matchEmissionLn[m], x));
            fD[i][m] = LogSumExp(Add(fM[i][m - 1], _transitionLn[m - 1][TMD]), Add(fD[i][m - 1], _transitionLn[m - 1][TDD]));
            e = LogSumExp(LogSumExp(fM[i][m], fD[i][m]), e);
            fE[i] = e;
            fJ[i] = LogSumExp(Add(fJ[i - 1], xLoop), Add(e, eLoop));
            fC[i] = LogSumExp(Add(fC[i - 1], xLoop), Add(e, eMove));
            fN[i] = Add(fN[i - 1], xLoop);
            fB[i] = LogSumExp(Add(fN[i], xMove), Add(fJ[i], xMove));
        }
        double forwardNats = Add(fC[len], xMove);

        // Backward (generic_fwdback.c p7_GBackward, local esc=0).
        double[][] bM = NewMatrix(len, m), bI = NewMatrix(len, m), bD = NewMatrix(len, m);
        var bN = NegRow(len); var bB = NegRow(len); var bE = NegRow(len); var bC = NegRow(len); var bJ = NegRow(len);
        bC[len] = xMove; bE[len] = Add(bC[len], eMove);
        bM[len][m] = bE[len]; bD[len][m] = bE[len];
        for (int k = m - 1; k >= 1; k--)
        {
            bM[len][k] = LogSumExp(Add(bE[len], esc), Add(bD[len][k + 1], _transitionLn[k][TMD]));
            bD[len][k] = LogSumExp(Add(bE[len], esc), Add(bD[len][k + 1], _transitionLn[k][TDD]));
        }
        for (int i = len - 1; i >= 1; i--)
        {
            int xp = dsq[i + 1];
            double b = double.NegativeInfinity;
            for (int k = 1; k <= m; k++)
                b = LogSumExp(b, Add(Add(bM[i + 1][k], bm[k]), EmissionLogOddsHmmer(_matchEmissionLn[k], xp)));
            bB[i] = b;
            bJ[i] = LogSumExp(Add(bJ[i + 1], xLoop), Add(bB[i], xMove));
            bC[i] = Add(bC[i + 1], xLoop);
            bE[i] = LogSumExp(Add(bJ[i], eLoop), Add(bC[i], eMove));
            bN[i] = LogSumExp(Add(bN[i + 1], xLoop), Add(bB[i], xMove));
            bM[i][m] = bE[i]; bD[i][m] = bE[i];
            for (int k = m - 1; k >= 1; k--)
            {
                double msc1 = EmissionLogOddsHmmer(_matchEmissionLn[k + 1], xp);
                bM[i][k] = LogSumExp(
                    LogSumExp(Add(Add(bM[i + 1][k + 1], _transitionLn[k][TMM]), msc1), Add(bI[i + 1][k], _transitionLn[k][TMI])),
                    LogSumExp(Add(bE[i], esc), Add(bD[i][k + 1], _transitionLn[k][TMD])));
                bI[i][k] = LogSumExp(Add(Add(bM[i + 1][k + 1], _transitionLn[k][TIM]), msc1), Add(bI[i + 1][k], _transitionLn[k][TII]));
                bD[i][k] = LogSumExp(
                    Add(Add(bM[i + 1][k + 1], _transitionLn[k][TDM]), msc1),
                    LogSumExp(Add(bD[i][k + 1], _transitionLn[k][TDD]), Add(bE[i], esc)));
            }
        }

        return new ForwardBackward(
            forwardNats, xLoop, xMove,
            fM, fI, fD, fN, fB, fE, fC, fJ,
            bM, bI, bD, bN, bB, bE, bC, bJ);
    }

    // p7_GNull2_ByExpectation (generic_null2.c) over dsq[1..len]: posterior expected emission
    // counts → per-residue-type natural-log null2 odds ratios ln(f'_d(a)/f(a)).
    private double[] Null2ByExpectation(ForwardBackward f, int len)
    {
        int m = Length;
        double ov = f.ForwardNats;
        var ecM = new double[m + 1];
        var ecI = new double[m + 1];
        double ecN = 0.0, ecC = 0.0, ecJ = 0.0;
        for (int i = 1; i <= len; i++)
        {
            double denom = 0.0;
            var ppM = new double[m + 1];
            var ppI = new double[m + 1];
            for (int k = 1; k < m; k++)
            {
                ppM[k] = ExpProb(f.FM[i][k], f.BM[i][k], ov); denom += ppM[k];
                ppI[k] = ExpProb(f.FI[i][k], f.BI[i][k], ov); denom += ppI[k];
            }
            ppM[m] = ExpProb(f.FM[i][m], f.BM[i][m], ov); denom += ppM[m];
            double ppN = ExpProb(Add(f.FN[i - 1], f.XLoop), f.BN[i], ov);
            double ppJ = ExpProb(Add(f.FJ[i - 1], f.XLoop), f.BJ[i], ov);
            double ppC = ExpProb(Add(f.FC[i - 1], f.XLoop), f.BC[i], ov);
            denom += ppN + ppJ + ppC;
            double inv = 1.0 / denom;
            for (int k = 1; k <= m; k++) { ecM[k] += ppM[k] * inv; ecI[k] += ppI[k] * inv; }
            ecN += ppN * inv; ecC += ppC * inv; ecJ += ppJ * inv;
        }

        double lnLd = Math.Log(len);
        var lM = new double[m + 1];
        var lI = new double[m + 1];
        for (int k = 1; k <= m; k++)
        {
            lM[k] = SafeLog(ecM[k]) - lnLd;
            lI[k] = SafeLog(ecI[k]) - lnLd;
        }
        double xfactor = LogSumExp(LogSumExp(SafeLog(ecN) - lnLd, SafeLog(ecC) - lnLd), SafeLog(ecJ) - lnLd);

        var null2 = new double[20];
        for (int x = 0; x < 20; x++)
        {
            double s = double.NegativeInfinity;
            for (int k = 1; k < m; k++)
            {
                s = LogSumExp(s, Add(lM[k], EmissionLogOddsHmmer(_matchEmissionLn[k], x)));
                s = LogSumExp(s, lI[k]); // insert log-odds = 0
            }
            s = LogSumExp(s, Add(lM[m], EmissionLogOddsHmmer(_matchEmissionLn[m], x)));
            s = LogSumExp(s, xfactor);
            null2[x] = s;
        }
        return null2;
    }

    // Forward + Backward DP matrices (full, for decoding) for a single sub-sequence pass.
    // internal (not private) so the differential path-enumeration oracle (PROTMOTIF-HMM-001,
    // 08_DIFFERENTIAL) can read the Backward/posterior cells directly — they are not observable
    // through the public scores/envelopes, which re-converge under index mutations.
    internal sealed class ForwardBackward
    {
        public ForwardBackward(
            double forwardNats, double xLoop, double xMove,
            double[][] fM, double[][] fI, double[][] fD,
            double[] fN, double[] fB, double[] fE, double[] fC, double[] fJ,
            double[][] bM, double[][] bI, double[][] bD,
            double[] bN, double[] bB, double[] bE, double[] bC, double[] bJ)
        {
            ForwardNats = forwardNats; XLoop = xLoop; XMove = xMove;
            FM = fM; FI = fI; FD = fD; FN = fN; FB = fB; FE = fE; FC = fC; FJ = fJ;
            BM = bM; BI = bI; BD = bD; BN = bN; BB = bB; BE = bE; BC = bC; BJ = bJ;
        }

        public double ForwardNats { get; }
        public double XLoop { get; }
        public double XMove { get; }
        public double[][] FM { get; }
        public double[][] FI { get; }
        public double[][] FD { get; }
        public double[] FN { get; }
        public double[] FB { get; }
        public double[] FE { get; }
        public double[] FC { get; }
        public double[] FJ { get; }
        public double[][] BM { get; }
        public double[][] BI { get; }
        public double[][] BD { get; }
        public double[] BN { get; }
        public double[] BB { get; }
        public double[] BE { get; }
        public double[] BC { get; }
        public double[] BJ { get; }
    }

    #endregion

    #region Stochastic-traceback clustering of overlapping domains (region_trace_ensemble; opt-in)

    /// <summary>
    /// The sampling half of <c>region_trace_ensemble()</c> (<c>p7_domaindef.c</c>) for a closely-overlapping multi-domain region: samples
    /// <c>nsamples = 200</c> stochastic tracebacks of the region's multihit Forward matrix (<c>p7_StochasticTrace</c>), indexes each into per-domain
    /// segment pairs (<c>p7_trace_Index</c>, full-sequence coordinates) and sets <paramref name="n2sc"/> on the region to the log of the mean null2 odds
    /// (<c>p7_Null2_ByTrace</c>). <see cref="ClusterEnsemble"/> turns the segment pairs into envelopes.
    /// </summary>
    /// <remarks>
    /// HMMER seeds its RNG with the pipeline default (<c>--seed 42</c>, an Easel LCG) and re-seeds it to that fixed seed before every region
    /// (<c>do_reseeding</c>), so the ensemble is a deterministic function of the Forward matrix. It is sensitive to the last bit of that matrix: one roll within
    /// a rounding error of a path boundary changes every later trace, which is why the matrix is the single-precision striped one of
    /// <see cref="SseProfile"/> (F2193: with a double matrix 8 of 12,245 real comparisons got other envelopes).
    /// </remarks>
    /// <param name="dsq">Digitized full sequence (index 1..n; negative = no residue).</param>
    /// <param name="n">Full sequence length (the length model is configured to n).</param>
    /// <param name="ireg">1-based inclusive region start on the full sequence.</param>
    /// <param name="jreg">1-based inclusive region end on the full sequence.</param>
    /// <param name="n2sc">Receives the null2 log-odds of residues ireg..jreg.</param>
    /// <param name="doNull2"><c>false</c> = <c>--nonull2</c>: <paramref name="n2sc"/> is left alone.</param>
    private List<SegPair> SampleRegion(int[] dsq, int n, int ireg, int jreg, float[] n2sc, bool doNull2)
    {
        var om = Sse;
        var multihit = SseLengthModel.For(n, multihit: true);
        var fwd = om.NewMatrix(jreg - ireg + 1, full: true);
        var ensemble = new List<SegPair>();
        if (float.IsNaN(om.Forward(dsq, ireg, multihit, fwd))) return ensemble;

        var rng = new EslLcgRandom(EnsembleSeed);
        var trace = new List<TraceStep>();
        Span<float> odds = n2sc.AsSpan(ireg - 1, jreg - ireg + 2); // odds[1..Lr]
        if (doNull2) odds[1..].Clear();
        for (int t = 0; t < EnsembleSamples; t++)
        {
            om.StochasticTrace(multihit, fwd, rng, trace);
            var steps = CollectionsMarshal.AsSpan(trace); // reverse order: walk it from the end
            int pos = 1, begin = 0, sqFrom = 0, sqTo = 0, hmmFrom = 0, hmmTo = 0;
            for (int z = steps.Length - 1; z >= 0; z--)
            {
                var step = steps[z];
                if (step.St == StB) { begin = z; sqFrom = 0; }
                else if (step.St == StM)
                {
                    if (sqFrom == 0) { sqFrom = step.I; hmmFrom = step.K; }
                    sqTo = step.I;
                    hmmTo = step.K;
                }
                else if (step.St == StE)
                {
                    ensemble.Add(new SegPair(t, sqFrom + ireg - 1, sqTo + ireg - 1, hmmFrom, hmmTo));
                    if (!doNull2) continue;
                    float[] null2 = om.Null2ByTrace(steps[z..(begin + 1)]);
                    // residues outside domains get +1 (f'(x) = f(x)); NB the loop bound is <= sqfrom, so the first residue of a domain counts as outside, as in HMMER
                    for (; pos <= sqFrom; pos++) odds[pos] += 1f;
                    for (; pos <= sqTo; pos++) odds[pos] += dsq[ireg + pos - 1] < 0 ? 1f : null2[dsq[ireg + pos - 1]];
                }
            }

            if (doNull2)
                for (; pos < odds.Length; pos++) odds[pos] += 1f;
        }

        if (doNull2)
            for (int p = 1; p < odds.Length; p++) odds[p] = MathF.Log(odds[p] / EnsembleSamples);
        return ensemble;
    }

    // One sampled segment pair (a B..E domain of one stochastic trace). i/j are seq coords,
    // k/m are model coords; idx is the sample index (p7_spensemble's struct p7_spcoord_s).
    private readonly record struct SegPair(int Idx, int I, int J, int K, int M);

    // p7_spensemble_Cluster (p7_spensemble.c): single-linkage cluster the ensemble of segment pairs,
    // keep clusters with posterior >= min_posterior, define consensus endpoints, drop dominated
    // clusters (>=80% mutual overlap, lower posterior loses), and return the seq coords ordered by start.
    private static List<(int Start, int End)> ClusterEnsemble(List<SegPair> sp, int nsamples)
    {
        int nseg = sp.Count;
        if (nseg == 0) return new List<(int, int)>();

        // Single-linkage clustering (esl_cluster_SingleLinkage) with link_spsamples linkage rule.
        var assignment = new int[nseg];
        int nc = SingleLinkage(sp, assignment);

        var sigc = new List<(int I, int J, int K, int M, float Prob)>();
        for (int c = 0; c < nc; c++)
        {
            // Posterior probability of the cluster = (# distinct samples contributing) / nsamples.
            int ninc = 0, idxOfLast = -1;
            for (int h = 0; h < nseg; h++)
                if (assignment[h] == c)
                {
                    if (sp[h].Idx != idxOfLast) ninc++;
                    idxOfLast = sp[h].Idx;
                }
            if ((float)ninc / nsamples < MinPosterior) continue;

            int imin = 0, imax = 0, jmin = 0, jmax = 0, kmin = 0, kmax = 0, mmin = 0, mmax = 0;
            bool first = true;
            for (int h = 0; h < nseg; h++)
                if (assignment[h] == c)
                {
                    var s = sp[h];
                    if (first)
                    {
                        imin = imax = s.I; jmin = jmax = s.J; kmin = kmax = s.K; mmin = mmax = s.M;
                        first = false;
                    }
                    else
                    {
                        imin = Math.Min(imin, s.I); imax = Math.Max(imax, s.I);
                        jmin = Math.Min(jmin, s.J); jmax = Math.Max(jmax, s.J);
                        kmin = Math.Min(kmin, s.K); kmax = Math.Max(kmax, s.K);
                        mmin = Math.Min(mmin, s.M); mmax = Math.Max(mmax, s.M);
                    }
                }

            // epc_threshold = ceil(ninc * min_endpointp): an endpoint needs >= this frequency.
            int epcThreshold = (int)MathF.Ceiling(ninc * MinEndpointP);

            int bestI = ConsensusLeftmost(sp, assignment, c, imin, imax, epcThreshold, s => s.I);
            int bestK = ConsensusLeftmost(sp, assignment, c, kmin, kmax, epcThreshold, s => s.K);
            int bestJ = ConsensusRightmost(sp, assignment, c, jmin, jmax, epcThreshold, s => s.J);
            int bestM = ConsensusRightmost(sp, assignment, c, mmin, mmax, epcThreshold, s => s.M);

            // Reject inconsistent (degenerate) domains.
            if (bestI > bestJ || bestK > bestM) continue;

            sigc.Add((bestI, bestJ, bestK, bestM, (float)ninc / nsamples));
        }

        // qsort by start point (cluster_orderer; glibc's merge sort is stable) BEFORE the domination test: on equal posteriors the earlier-starting cluster is the one dropped.
        sigc = sigc.OrderBy(c => c.I).ToList();

        // Drop dominated clusters: >=80% mutual seq overlap, the lower-posterior one is removed.
        var dominated = new bool[sigc.Count];
        for (int d = 0; d < sigc.Count; d++)
            for (int d2 = d + 1; d2 < sigc.Count; d2++)
            {
                int ov = Math.Min(sigc[d].J, sigc[d2].J) - Math.Max(sigc[d].I, sigc[d2].I) + 1;
                if (ov == 0) break; // sic (p7_domaindef.c): clusters that start later are not compared once one directly adjoins this one
                int nn = Math.Min(sigc[d].J - sigc[d].I + 1, sigc[d2].J - sigc[d2].I + 1);
                if ((float)ov / nn >= 0.8)
                {
                    if (sigc[d].Prob > sigc[d2].Prob) dominated[d2] = true;
                    else dominated[d] = true;
                }
            }

        var domains = new List<(int Start, int End)>();
        for (int d = 0; d < sigc.Count; d++)
            if (!dominated[d]) domains.Add((sigc[d].I, sigc[d].J));
        return domains;
    }

    // esl_vec_IArgMax-style consensus: leftmost coord with frequency >= threshold (else argmax).
    private static int ConsensusLeftmost(
        List<SegPair> sp, int[] assignment, int c, int lo, int hi, int threshold, Func<SegPair, int> coord)
    {
        int width = hi - lo + 1;
        var epc = new int[width];
        for (int h = 0; h < sp.Count; h++)
            if (assignment[h] == c) epc[coord(sp[h]) - lo]++;
        for (int v = lo; v <= hi; v++) if (epc[v - lo] >= threshold) return v;
        return lo + ArgMax(epc, width);
    }

    private static int ConsensusRightmost(
        List<SegPair> sp, int[] assignment, int c, int lo, int hi, int threshold, Func<SegPair, int> coord)
    {
        int width = hi - lo + 1;
        var epc = new int[width];
        for (int h = 0; h < sp.Count; h++)
            if (assignment[h] == c) epc[coord(sp[h]) - lo]++;
        for (int v = hi; v >= lo; v--) if (epc[v - lo] >= threshold) return v;
        return lo + ArgMax(epc, width);
    }

    private static int ArgMax(int[] v, int n)
    {
        int best = 0;
        for (int z = 1; z < n; z++) if (v[z] > v[best]) best = z;
        return best;
    }

    // esl_cluster_SingleLinkage (esl_cluster.c) with the link_spsamples linkage rule (p7_spensemble.c):
    // breadth-first single-linkage; two segment pairs link when they overlap by >= min_overlap of the
    // smaller segment in BOTH seq and model coords AND start/end lie within max_diagdiff diagonals.
    private static int SingleLinkage(List<SegPair> sp, int[] assignment)
    {
        int n = sp.Count;
        var a = new int[n]; // stack of available vertices
        var b = new int[n]; // stack of connected-but-unextended vertices
        for (int v = 0; v < n; v++) a[v] = n - v - 1;
        int na = n, nb = 0, nc = 0;

        while (na > 0)
        {
            int v = a[na - 1]; na--;
            b[nb] = v; nb++;
            while (nb > 0)
            {
                v = b[nb - 1]; nb--;
                assignment[v] = nc;
                for (int idx = na - 1; idx >= 0; idx--)
                {
                    if (Linked(sp[v], sp[a[idx]]))
                    {
                        int w = a[idx]; a[idx] = a[na - 1]; na--;
                        b[nb] = w; nb++;
                    }
                }
            }
            nc++;
        }
        return nc;
    }

    // link_spsamples (p7_spensemble.c): the linkage predicate (of_smaller = TRUE).
    private static bool Linked(SegPair h1, SegPair h2)
    {
        // seq overlap test (fraction of the smaller seq segment).
        int nov = Math.Min(h1.J, h2.J) - Math.Max(h1.I, h2.I) + 1;
        int nn = Math.Min(h1.J - h1.I + 1, h2.J - h2.I + 1);
        if ((float)nov / nn < MinOverlap) return false;

        // hmm overlap test (NOTE: HMMER omits the +1 here — verbatim).
        nov = Math.Min(h1.M, h2.M) - Math.Max(h1.K, h2.K);
        nn = Math.Min(h1.M - h1.K + 1, h2.M - h2.K + 1);
        if ((float)nov / nn < MinOverlap) return false;

        // nearby-diagonal test: start OR end diagonals within max_diagdiff.
        int d1 = h1.I - h1.K, d2 = h2.I - h2.K;
        if (Math.Abs(d1 - d2) <= MaxDiagDiff) return true;
        d1 = h1.J - h1.M; d2 = h2.J - h2.M;
        return Math.Abs(d1 - d2) <= MaxDiagDiff;
    }

    /// <summary>
    /// Easel's portable LCG random number generator (<c>esl_randomness_CreateFast</c>,
    /// <c>esl_random.c</c>), the generator HMMER's pipeline uses for stochastic-traceback sampling
    /// (<c>esl_randomness_CreateFast(seed)</c>). State <c>x</c> is seeded by Bob Jenkins'
    /// <c>esl_mix3(seed, 87654321, 12345678)</c> (<c>easel.c</c>); each draw advances
    /// <c>x ← 69069·x + 1</c> and returns <c>x / 2³²</c> in [0,1). Ported verbatim so the ensemble is
    /// deterministic and reproducible (matching HMMER's <c>--seed 42</c> reseeding per region).
    /// </summary>
    private sealed class EslLcgRandom
    {
        private uint _x;

        public EslLcgRandom(uint seed)
        {
            // esl_randomness_Init (LCG branch): x = esl_mix3(seed,87654321,12345678); if 0 -> 42.
            _x = Mix3(seed, 87654321u, 12345678u);
            if (_x == 0) _x = 42;
        }

        // esl_random (LCG/knuth): x = 69069*x + 1; return x / 2^32 in [0,1).
        public double NextDouble()
        {
            _x = unchecked(69069u * _x + 1u);
            return _x / 4294967296.0;
        }

        // esl_mix3 (easel.c): Bob Jenkins' 3-word mix, all 32-bit unsigned wraparound.
        private static uint Mix3(uint a, uint b, uint c)
        {
            unchecked
            {
                a -= b; a -= c; a ^= c >> 13;
                b -= c; b -= a; b ^= a << 8;
                c -= a; c -= b; c ^= b >> 13;
                a -= b; a -= c; a ^= c >> 12;
                b -= c; b -= a; b ^= a << 16;
                c -= a; c -= b; c ^= b >> 5;
                a -= b; a -= c; a ^= c >> 3;
                b -= c; b -= a; b ^= a << 10;
                c -= a; c -= b; c ^= b >> 15;
                return c;
            }
        }
    }

    #endregion

    #region E-value / P-value statistics (opt-in; requires STATS calibration)

    // Numerical guard mirroring Easel esl_gumbel.c (eslSMALLX1): below this magnitude the
    // 1 - e^x ≈ -x approximation is used instead of the direct 1 - exp(ey) to avoid catastrophic
    // cancellation in the deep tail. esl_gumbel.c uses eslSMALLX1 = 5e-9.
    private const double SmallX1 = 5e-9;

    /// <summary>
    /// Gumbel (Type-I extreme value) survival function P(X ≥ <paramref name="bitScore"/>) for a
    /// Viterbi or MSV bit score: <c>1 − exp(−exp(−λ(S − μ)))</c>.
    /// </summary>
    /// <remarks>
    /// Verbatim from Easel <c>esl_gumbel_surv</c> (EddyRivasLab/easel, <c>esl_gumbel.c</c>): given
    /// <c>y = λ(x − μ)</c> and <c>ey = −exp(−y)</c>, return <c>−ey</c> when <c>|ey| &lt; eslSMALLX1</c>
    /// else <c>1 − exp(ey)</c>. This is the Gumbel "survivor function, P(X&gt;x) … the right tail's
    /// probability mass". Eddy (2008) <i>PLoS Comput Biol</i> 4:e1000069: Viterbi bit scores are
    /// Gumbel-distributed with parametric λ = log 2.
    /// </remarks>
    public static double GumbelSurvival(double bitScore, double mu, double lambda)
    {
        double y = lambda * (bitScore - mu);
        double ey = -Math.Exp(-y);
        // 1 - e^x ≈ -x for tiny |x|, avoiding cancellation in the extreme tail (Easel esl_gumbel.c).
        return Math.Abs(ey) < SmallX1 ? -ey : 1.0 - Math.Exp(ey);
    }

    /// <summary>
    /// Exponential-tail survival function P(X ≥ <paramref name="bitScore"/>) for a Forward bit score:
    /// <c>exp(−λ(S − τ))</c>, clamped to 1.0 for scores below the tail location τ.
    /// </summary>
    /// <remarks>
    /// Verbatim from Easel <c>esl_exp_surv</c> (EddyRivasLab/easel, <c>esl_exponential.c</c>):
    /// "if (x &lt; mu) return 1.0; return exp(-lambda * (x-mu));". Eddy (2008) §"the high-scoring
    /// tail of Forward scores is exponentially distributed with … λ = log 2".
    /// </remarks>
    public static double ExponentialSurvival(double bitScore, double tau, double lambda)
    {
        if (bitScore < tau) return 1.0;
        return Math.Exp(-lambda * (bitScore - tau));
    }

    /// <summary>
    /// P-value of a Viterbi <paramref name="bitScore"/> against this profile's calibrated Gumbel
    /// distribution (<see cref="ScoreStatistics.ViterbiMu"/> / <see cref="ScoreStatistics.ViterbiLambda"/>).
    /// </summary>
    /// <exception cref="InvalidOperationException">The profile has no STATS calibration.</exception>
    public double ViterbiPValue(double bitScore)
    {
        var s = RequireStatistics();
        return GumbelSurvival(bitScore, s.ViterbiMu, s.ViterbiLambda);
    }

    /// <summary>
    /// P-value of an MSV <paramref name="bitScore"/> against this profile's calibrated Gumbel
    /// distribution (<see cref="ScoreStatistics.MsvMu"/> / <see cref="ScoreStatistics.MsvLambda"/>).
    /// </summary>
    /// <exception cref="InvalidOperationException">The profile has no STATS calibration.</exception>
    public double MsvPValue(double bitScore)
    {
        var s = RequireStatistics();
        return GumbelSurvival(bitScore, s.MsvMu, s.MsvLambda);
    }

    /// <summary>
    /// P-value of a Forward <paramref name="bitScore"/> against this profile's calibrated exponential
    /// tail (<see cref="ScoreStatistics.ForwardTau"/> / <see cref="ScoreStatistics.ForwardLambda"/>).
    /// </summary>
    /// <exception cref="InvalidOperationException">The profile has no STATS calibration.</exception>
    public double ForwardPValue(double bitScore)
    {
        var s = RequireStatistics();
        return ExponentialSurvival(bitScore, s.ForwardTau, s.ForwardLambda);
    }

    /// <summary>
    /// Converts a P-value to an E-value over a database of <paramref name="databaseSize"/> sequences:
    /// <c>E = P × Z</c> (HMMER User's Guide: a hit "would be expected to happen Z times as often").
    /// </summary>
    /// <param name="pValue">A per-sequence P-value in [0, 1].</param>
    /// <param name="databaseSize">Z — the number of target sequences searched (must be ≥ 0).</param>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="databaseSize"/> is negative or NaN.</exception>
    public static double EValue(double pValue, double databaseSize)
    {
        if (!(databaseSize >= 0)) throw new ArgumentOutOfRangeException(nameof(databaseSize), "Z must be ≥ 0.");
        return pValue * databaseSize;
    }

    /// <summary>
    /// Viterbi E-value of a <paramref name="bitScore"/> over <paramref name="databaseSize"/> target
    /// sequences (<c>E = P × Z</c> with the Gumbel P-value).
    /// </summary>
    /// <exception cref="InvalidOperationException">The profile has no STATS calibration.</exception>
    public double ViterbiEValue(double bitScore, double databaseSize)
        => EValue(ViterbiPValue(bitScore), databaseSize);

    /// <summary>
    /// Forward E-value of a <paramref name="bitScore"/> over <paramref name="databaseSize"/> target
    /// sequences (<c>E = P × Z</c> with the exponential-tail P-value).
    /// </summary>
    /// <exception cref="InvalidOperationException">The profile has no STATS calibration.</exception>
    public double ForwardEValue(double bitScore, double databaseSize)
        => EValue(ForwardPValue(bitScore), databaseSize);

    private ScoreStatistics RequireStatistics()
        => Statistics ?? throw new InvalidOperationException(
            $"Profile '{Name}' is not calibrated for E-value statistics (no STATS LOCAL lines).");

    #endregion

    #region Residue / number helpers

    // Digital code of the amino-acid nonresidue symbol '*' (a stop in a translated sequence): HMMER scores it -infinity in every match
    // state (modelconfig.c "sc[abc->Kp-2] = -eslINFINITY"), so no alignment can cross it; the sequence length still counts it.
    private const int NonResidue = -2;

    // Digital codes of the multi-member degenerate amino symbols B, J, Z, X (Easel esl_alphabet.c create_amino) follow the 20 residues; DegenMembers lists their
    // member residue indices in AminoAlphabet order.
    private const int DegenerateFirst = 20;
    private static readonly int[][] DegenMembers =
    {
        new[] { AminoAlphabet.IndexOf('D'), AminoAlphabet.IndexOf('N') },
        new[] { AminoAlphabet.IndexOf('I'), AminoAlphabet.IndexOf('L') },
        new[] { AminoAlphabet.IndexOf('E'), AminoAlphabet.IndexOf('Q') },
        Enumerable.Range(0, 20).ToArray(),
    };

    // The same for the codes of SseDigitize, which keeps the one-member degeneracies O (= K) and U (= C) apart.
    private static readonly int[][] SseDegenMembers = [.. DegenMembers, [AminoAlphabet.IndexOf('K')], [AminoAlphabet.IndexOf('C')]];

    private static int ResidueOf(char c)
    {
        if (c == '*') return NonResidue;
        char u = SequenceCase.ToUpperAscii(c);
        if (u is < 'A' or > 'Z') return -1;
        return ResidueIndex[u - 'A'];
    }

    private static int[] BuildResidueIndex()
    {
        var idx = new int[26];
        Array.Fill(idx, -1);
        for (int i = 0; i < AminoAlphabet.Length; i++)
            idx[AminoAlphabet[i] - 'A'] = i;
        // Easel esl_alphabet.c create_amino: unusual residues are one-to-one degeneracies, selenocysteine U is scored as C and pyrrolysine O as K
        // (the expected score and the averaged null2 odds of a one-member degeneracy are those of the member).
        idx['U' - 'A'] = idx['C' - 'A'];
        idx['O' - 'A'] = idx['K' - 'A'];
        // genuine degeneracies get codes beyond the 20 residues (Easel: B = D|N, J = I|L, Z = Q|E, X = any)
        idx['B' - 'A'] = DegenerateFirst;
        idx['J' - 'A'] = DegenerateFirst + 1;
        idx['Z' - 'A'] = DegenerateFirst + 2;
        idx['X' - 'A'] = DegenerateFirst + 3;
        return idx;
    }

    private static string FirstToken(string line)
    {
        int s = 0;
        while (s < line.Length && char.IsWhiteSpace(line[s])) s++;
        int e = s;
        while (e < line.Length && !char.IsWhiteSpace(line[e])) e++;
        return line.Substring(s, e - s);
    }

    private static string Rest(string line)
    {
        var trimmed = line.TrimStart();
        int sp = trimmed.AsSpan().IndexOfAny(s_myChars);
        return sp < 0 ? string.Empty : trimmed[(sp + 1)..].Trim();
    }

    // Parse `count` numeric fields starting after `skipFirst` whitespace-separated tokens.
    // A '*' token (zero probability) becomes +inf (the file stores -ln p, so -ln 0 = +inf).
    private static double[] ParseNumbers(string line, int skipFirst, int count)
    {
        var toks = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (toks.Length < skipFirst + count)
            throw new FormatException(
                $"Malformed profile row: expected {count} numeric field(s) after {skipFirst} leading " +
                $"token(s) but found only {Math.Max(0, toks.Length - skipFirst)} ('{line.Trim()}').");
        var values = new double[count];
        for (int i = 0; i < count; i++)
        {
            string t = toks[skipFirst + i];
            values[i] = t == "*"
                ? double.PositiveInfinity
                : double.Parse(t, NumberStyles.Float, CultureInfo.InvariantCulture);
            if (!(values[i] >= 0.0)) // NaN, or -ln p < 0 (a probability above 1)
                throw new FormatException($"Invalid probability field '{t}': a negative natural-log probability is expected.");
        }
        return values;
    }

    // Convert stored negative-natural-log probabilities to natural-log probabilities.
    // +inf (the '*' marker) → -inf (ln of probability 0).
    private static double[] NegLogToLn(double[] negLog)
    {
        var ln = new double[negLog.Length];
        for (int i = 0; i < negLog.Length; i++)
            ln[i] = double.IsPositiveInfinity(negLog[i]) ? double.NegativeInfinity : -negLog[i];
        return ln;
    }

    private static string ReadRequired(TextReader reader)
        => NextNonBlank(reader) ?? throw new FormatException("Truncated profile: unexpected end of file.");

    private static string? NextNonBlank(TextReader reader)
    {
        string? l;
        while ((l = reader.ReadLine()) is not null)
        {
            if (l.Trim().Length == 0) continue;
            if (l.Trim() == "//") return null; // record separator
            return l;
        }
        return null;
    }

    #endregion

    /// <summary>
    /// Builds a profile HMM directly from natural-log parameters (test/construction helper).
    /// All arrays are 1-based on node index (index 0 = BEGIN node). <paramref name="backgroundLn"/> serves both as the
    /// null model of the glocal scores and as the COMPO composition of the bias filter.
    /// </summary>
    internal static Plan7ProfileHmm FromLogParameters(
        string name, int length,
        double[][] matchEmissionLn, double[][] insertEmissionLn, double[][] transitionLn, double[] backgroundLn)
        => new(name, string.Empty, string.Empty, length, null, null,
            matchEmissionLn, insertEmissionLn, transitionLn, backgroundLn, backgroundLn);

    // ---- Differential-testing hooks (PROTMOTIF-HMM-001 / 08_DIFFERENTIAL) ----
    // Test-only (Seqeron.Genomics.Tests via InternalsVisibleTo). Exposes the exact local-mode
    // Forward/Backward matrices and the model parameters/config they were computed from, so an
    // INDEPENDENT explicit-path-enumeration oracle can reconstruct every cell from first principles
    // and assert it cell-by-cell. The Backward/posterior cells are otherwise unobservable.
    internal sealed record DebugForwardBackwardSnapshot(
        ForwardBackward Fb,
        double[] LocalEntryLn,
        double[][] TransitionLn,
        double[][] MatchEmissionLn,
        double[] BackgroundLn,
        double XLoop, double XMove, double EMove, double ELoop,
        int[] Dsq);

    internal DebugForwardBackwardSnapshot DebugLocalForwardBackward(string sequence, bool multihit)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        int n = sequence.Length;
        var dsq = new int[n + 1];
        for (int i = 1; i <= n; i++) dsq[i] = ResidueOf(sequence[i - 1]);
        var fb = RunForwardBackward(dsq, n, configLength: n, multihit: multihit);
        double nj = multihit ? MultihitNj : 0.0;
        double pmove = (2.0 + nj) / (n + 2.0 + nj);
        double ploop = 1.0 - pmove;
        double eMove = multihit ? -Ln2 : 0.0;
        double eLoop = multihit ? -Ln2 : double.NegativeInfinity;
        return new DebugForwardBackwardSnapshot(
            fb, LocalEntryLn(), _transitionLn, _matchEmissionLn, HmmerAminoBackgroundLn,
            Math.Log(ploop), Math.Log(pmove), eMove, eLoop, dsq);
    }
}
