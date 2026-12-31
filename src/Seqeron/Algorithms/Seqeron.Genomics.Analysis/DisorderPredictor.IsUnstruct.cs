using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// IsUnstruct 2.02 (Lobanov & Galzitskaya 2011 "The Ising model for prediction of disordered residues from protein sequence alone",
// Phys Biol 8:035004, doi:10.1088/1478-3975/8/3/035004; web / source: http://bioinfo.protres.ru/IsUnstruct/IsUnstruct_2.02.tar.gz, pred_del.cpp,
// is_unstruct.cpp, plain-text C++). A one-dimensional Ising chain: every residue is "structured" (3D) or "unstructured" (LP); the free
// energy of a state sequence is the sum of a residue-specific term for the unstructured residues (21 values, column UNK = any other character),
// a coupling a_init for every change of state, the boundary terms fs_n / fs_c of an unstructured terminus and a term of 50 for structured
// residues inside the tag-like "pattern" regions. The partition function is evaluated exactly in log space by a forward (PredictNC) and a
// backward (PredictCN) recursion, and the probability of an unstructured residue is exp(-E_lp + E_3d) / (1 + exp(-E_lp + E_3d)).
// Parameters: the released defaults of is_unstruct.cpp (SetPoten(use_pattern, opt_type = 1)); the other four opt_type rows are "for authors
// of IsUnstruct only" (the program prints a warning) and are not ported. No licence is stated in the archive: the constants are the
// published numbers of the method, attributed here; oracle = the unmodified pred_del.cpp compiled from source (isunstruct_oracle.tsv).
public static partial class DisorderPredictor
{
    /// <summary>The pattern option of IsUnstruct (<c>-use_pattern</c>): it selects both the parameter set and the tag patterns.</summary>
    public enum IsUnstructPatterns
    {
        /// <summary>0: no patterns.</summary>
        None = 0,
        /// <summary>1: only the HHHH pattern.</summary>
        HisTagOnly = 1,
        /// <summary>2 (default): all 171 patterns (expression / purification tags, linkers, low-complexity stretches).</summary>
        All = 2,
    }

    /// <summary>Per-residue IsUnstruct output: the probability of being unstructured and the residues covered by a tag pattern.</summary>
    /// <param name="Probabilities">Probability of the residue to be unstructured (<c>plp</c>); the program calls a residue unstructured ('U') above 0.5.</param>
    /// <param name="InPattern">The residue lies in a pattern region (the 'P' column of the long output).</param>
    public sealed record IsUnstructResult(double[] Probabilities, bool[] InPattern);

    private sealed record IsUnstructSet(double[] Elong, double AInit, double FsN, double FsC);

    // Residue order of Num_Ac(): C M F I L V W Y A G T S Q N E D H R K P, then UNK (any other character).
    private const string IsUnstructOrder = "CMFILVWYAGTSQNEDHRKP";
    private const double IsUnstructPatternEnergy = 50.0;
    private const int IsUnstructPatternMismatch = 4;

    // sp[use_pattern][opt_type = 1] of pred_del.cpp SetPoten (tools/review/oracles/B15/isunstruct/gen_isunstruct.py codegen).
    private static readonly IsUnstructSet[] IsUnstructSets =
    [
        // option 0
        new IsUnstructSet([1.2544, -0.0866, 1.0124, 1.1381, 0.6706, 0.8445, 1.8639, 0.9913, 0.0760, -0.2115, -0.0062, -0.6562, -0.4710, -0.3122, -0.5493, -0.3489, -0.4508, -0.2151, -0.3369, -0.5660, 0.0000], 3.7136, -4.4191, -4.4185),
        // option 1
        new IsUnstructSet([1.1684, -0.1137, 0.9188, 1.0652, 0.6188, 0.7854, 1.7279, 0.9369, 0.0660, -0.2096, -0.0126, -0.6148, -0.4562, -0.2904, -0.5016, -0.3358, -0.0237, -0.2318, -0.3176, -0.5565, 0.0000], 3.5363, -4.2058, -4.2185),
        // option 2
        new IsUnstructSet([1.0980, 0.0899, 1.0183, 0.9935, 0.6880, 0.7298, 1.5734, 1.0513, 0.0289, -0.1192, -0.0228, -0.6032, -0.4020, -0.2612, -0.4826, -0.3638, -0.0110, -0.2658, -0.3660, -0.5851, 0.0000], 3.4848, -4.3152, -4.2289),
    ];

    // pt_all[] of pred_del.cpp, in file order (171 patterns).
    private static readonly string[] IsUnstructPatternList =
    [
        "HHHH", "ENLYFQ", "GSHM", "GPGSM", "DDDDK", "EGGHHHHH",
        "VPRGS", "ASMTGGQQMGR", "LEAHHH", "SNAM", "GGGGSGG", "GPLGS",
        "WSHPQFEK", "GSSGSSG", "TSLYKKAG", "HIEGRH", "EQKLISEEDLN", "HHHHHGGS",
        "PPPPP", "EDEREE", "AAALEHHHHHH", "GKTNFFEK", "GSRHHHH", "HHHHHHSSGLEVLFQGP",
        "GGGGG", "SSTSS", "PPAPP", "APAPA", "ENLYFQGHM", "IDPFT",
        "KKKKK", "KSCDK", "EGKPIPN", "SSSVD", "MGRGS", "DCGCKPCI",
        "APAATGA", "KKKAA", "KKTSS", "GGSGGGGSGGG", "HHHHSSG", "PTTENLYFQGAM",
        "SSSSTQ", "EAQEEEE", "EEEEEEE", "AQAQE", "EPEEPA", "DDDDEDD",
        "QQQQQG", "PPAAP", "VKPEVKP", "PAATS", "SHMAS", "RRGKKK",
        "RGEGGFG", "HHHHHHSQDP", "GPSSG", "GGAKRH", "APEDP", "PSPPP",
        "PSVSPS", "HHHHHMA", "DSVISS", "EPTESS", "AAVGGAA", "SPSPG",
        "GHMA", "RSEED", "FPSPESS", "PAPPP", "QQQQQQQ", "IKSHHNVGGLP",
        "EEEED", "YKDDD", "LDNGED", "PPPRPK", "GHHHHH", "NLREDGE",
        "PSPPSP", "YFQSM", "GGLNDIFEAQKIEWH", "NGDTPS", "GRGHHHH", "GAMDP",
        "EAEED", "EDDEDED", "DDDKD", "QQREEG", "DIPESQ", "KKGKS",
        "RGEET", "GTHHHHH", "AAHHHHHHH", "ESSSS", "DAPDI", "ASIGQA",
        "TTTATT", "NNNNN", "RRRGR", "GQRKRR", "SMAEG", "SKKKK",
        "RPQLDS", "TSAETP", "RGRPRG", "DHSPAP", "AAPPA", "GGGSSSG",
        "QQQQQP", "AGAVAGG", "SMAAGG", "KKSKK", "REEEE", "SEFGSS",
        "EKKTE", "EKKNS", "GGGDD", "GEKHHHHH", "PPAPAG", "DLVPR",
        "RGSMAS", "GSETMA", "EEEKKKE", "RGGGGSG", "KKPKNK", "RSVRSN",
        "DEEDE", "AGEGPA", "SHHHHHH", "EDDESD", "NSSSS", "CGYSD",
        "SGSGGGS", "MEEEE", "GLVPR", "EKKKS", "GVPRG", "TDNGNS",
        "GMDELYK", "DEGHHH", "GGSRS", "GAHHHHH", "AMADIGS", "HHLHHHG",
        "GGKKKK", "SDEEDSS", "EEEEG", "SGDDDD", "AQSTSA", "PPPPQ",
        "GSMTD", "GGGGSGGGGS", "EEDDD", "KKEKK", "STTST", "AELAAATA",
        "VDHHHH", "STSHHHHH", "HHHHHHHHHSSGHIDDDDKHM", "SDGKDD", "GSHMLEDP", "KSGYKD",
        "DEDSD", "DSDEE", "GGHNSS", "KSASS", "GSHGM", "MASPA",
        "SAWSHPQF", "GSEED", "ENLYFQGS",
    ];

    /// <summary>
    /// IsUnstruct 2.02: probability that each residue is unstructured (disordered), from the sequence alone (exact Ising-chain partition function).
    /// </summary>
    /// <param name="sequence">Protein sequence; whitespace is skipped, letters are upper-cased (the program matches patterns case-sensitively and expects upper case), characters other than the 20 amino acids count as the UNK residue (energy 0).</param>
    /// <param name="patterns">Pattern option of the program (default: all patterns).</param>
    /// <exception cref="ArgumentException">The sequence is null or has no residue.</exception>
    public static IsUnstructResult PredictIsUnstruct(string sequence, IsUnstructPatterns patterns = IsUnstructPatterns.All)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        if (!Enum.IsDefined(patterns)) throw new ArgumentOutOfRangeException(nameof(patterns), patterns, "Unknown pattern option.");
        var residues = sequence.Where(c => c > ' ').Select(SequenceCase.ToUpperAscii).ToArray();
        if (residues.Length == 0) throw new ArgumentException("The sequence has no residue.", nameof(sequence));

        var set = IsUnstructSets[(int)patterns];
        int n = residues.Length;
        var index = new int[n];
        for (int i = 0; i < n; i++)
        {
            int k = IsUnstructOrder.IndexOf(residues[i]);
            index[i] = k >= 0 ? k : 20;
        }

        var ept = IsUnstructPatternEnergies(residues, patterns);
        double[] e3dN = new double[n], elpN = new double[n], e3dC = new double[n], elpC = new double[n];
        double a = set.AInit;
        e3dN[0] = ept[0];
        elpN[0] = set.Elong[index[0]] + set.FsN;
        for (int i = 1; i < n; i++)
        {
            e3dN[i] = EAdd(e3dN[i - 1], elpN[i - 1] + a) + ept[i];
            elpN[i] = EAdd(elpN[i - 1], e3dN[i - 1] + a) + set.Elong[index[i]];
        }
        e3dC[n - 1] = 0;
        elpC[n - 1] = set.FsC;
        for (int i = n - 2; i >= 0; i--)
        {
            double elongNext = set.Elong[index[i + 1]];
            e3dC[i] = EAdd(e3dC[i + 1] + ept[i + 1], elpC[i + 1] + (a + elongNext));
            elpC[i] = EAdd(elpC[i + 1] + elongNext, e3dC[i + 1] + a + ept[i + 1]);
        }

        var probabilities = new double[n];
        var inPattern = new bool[n];
        for (int i = 0; i < n; i++)
        {
            probabilities[i] = StatisticsHelper.Sigmoid(-(elpN[i] + elpC[i]) + (e3dN[i] + e3dC[i]));
            inPattern[i] = ept[i] > IsUnstructPatternEnergy / 2;
        }
        return new IsUnstructResult(probabilities, inPattern);
    }

    // E_Add(a, b) = -log(exp(-a) + exp(-b)) (pred_del.cpp, with its 100 cut-off).
    private static double EAdd(double a, double b)
    {
        if (b < a) (a, b) = (b, a);
        return b - a > 100 ? a : -StatisticsHelper.LogAddExp(-a, -b);
    }

    // Pred_Pattern / Check_Pattern: a pattern is found where its first two and last two characters match and the weighted match score is positive
    // (+1 per match, -4 per mismatch, 'X' free, abandoned below -length); the region is extended to a terminus that lies within 40 residues.
    private static double[] IsUnstructPatternEnergies(char[] s, IsUnstructPatterns option)
    {
        int n = s.Length;
        var ept = new double[n];
        int count = option switch { IsUnstructPatterns.None => 0, IsUnstructPatterns.HisTagOnly => 1, _ => IsUnstructPatternList.Length };
        for (int l = 0; l < count; l++)
        {
            string p = IsUnstructPatternList[l];
            for (int i0 = 0; i0 < n; i0++)
            {
                if (n - i0 < p.Length) continue;
                if (s[i0] != p[0] || s[i0 + 1] != p[1] || s[i0 + p.Length - 1] != p[^1] || s[i0 + p.Length - 2] != p[^2]) continue;
                int k = 0;
                bool abandoned = false;
                for (int j = 0; j < p.Length && !abandoned; j++)
                {
                    if (p[j] == 'X') continue;
                    k += s[i0 + j] == p[j] ? 1 : -IsUnstructPatternMismatch;
                    abandoned = k < -p.Length;
                }
                if (abandoned || k <= 0) continue;
                int from = i0 < 40 ? 0 : i0;
                int to = i0 + p.Length;
                if (n - to < 40) to = n;
                for (int i = from; i < to; i++) ept[i] = IsUnstructPatternEnergy;
            }
        }
        return ept;
    }
}
