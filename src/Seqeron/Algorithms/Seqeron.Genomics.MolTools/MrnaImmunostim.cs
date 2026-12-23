namespace Seqeron.Genomics.MolTools;

/// <summary>An exact occurrence of a published stimulatory RNA motif; <paramref name="Start"/> is 0-based.</summary>
public sealed record ImmunostimMotifHit(string Motif, string Source, int Start, int Length);

/// <summary>
/// Uridine content of a transcript. <paramref name="UnmodifiedUridines"/> = Uridines x (1 - f);
/// <paramref name="Tlr78SsRnaChannelActive"/> is true iff there are uridines and f &lt; 1 (ASSUMPTION A8).
/// </summary>
public sealed record UridineProfile(
    int Length,
    int Uridines,
    double UridineFraction,
    double UnmodifiedUridines,
    double GuFraction,
    bool Tlr78SsRnaChannelActive);

/// <summary>
/// Helix metrics of the minimum-free-energy structure. A helix is a maximal run of stacked pairs (i,j),(i+1,j-1),...
/// (ASSUMPTION A4); the helix start is the 0-based 5' position of its first pair (-1 without a pair); partner and overhang
/// are -1 when the 5' nucleotide is unpaired.
/// </summary>
public sealed record DsRnaProfile(
    string Structure,
    int LongestUninterruptedHelix,
    int LongestHelixStart,
    int ThreePrimeTerminalHelix,
    int FivePrimePartner,
    int FivePrimeThreePrimeOverhang,
    double PairedFraction);

/// <summary>CpG content of the DNA-sense sequence; <see cref="Tlr9RelevantToRna"/> is always false (ASSUMPTION A6).</summary>
public sealed record CpgProfile(int CgCount, double? ObservedExpected, IReadOnlyList<int> KriegHexamerStarts, bool Tlr9RelevantToRna);

/// <summary>Caller-supplied facts about the transcript: fraction of uridines replaced by a modified nucleoside and the 5' cap.</summary>
public sealed record ImmunostimOptions(double ModifiedUridineFraction = 0.0, bool IsCapped = false);

/// <summary>Aggregate class of the decision table of <see cref="MrnaImmunostim.Analyze"/> (ASSUMPTION A7, not a validated score).</summary>
public enum ImmunostimRisk { Low, Elevated, High }

/// <summary>Innate-immune-sensing profile of an IVT mRNA sequence.</summary>
public sealed record ImmunostimReport(
    IReadOnlyList<ImmunostimMotifHit> Motifs,
    UridineProfile Uridines,
    DsRnaProfile DsRna,
    CpgProfile Cpg,
    bool RigI5pppRisk,
    bool ThreePrimeExtensionHazard,
    bool HelixAtLeast30,
    bool HelixAtLeast40,
    bool HelixAtLeast500,
    ImmunostimRisk Risk,
    IReadOnlyList<string> Notes);

/// <summary>
/// Innate-immune-sensing risk profile of an in-vitro-transcribed mRNA sequence: TLR7/8 ssRNA stimulatory motifs,
/// unmodified-uridine content, RIG-I / MDA5 dsRNA risk from the folded sequence and CpG content.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Sources (opened): Heil 2004 Science 303:1526 (RNA40), Diebold 2004 Science 303:1529, Hornung 2005 Nat Med 11:263
/// (9-mer GUCCUUCAA, independent of GU content), Judge 2005 Nat Biotechnol 23:457 (UGU / UGUGU, secondary quotation only),
/// Karikó 2005 Immunity 23:165 and 2008 Mol Ther 16:1833 (modification ablates TLR3/7/8), Karikó 2011 NAR 39:e142 and
/// Baiersdörfer 2019 Mol Ther Nucleic Acids 15:26 (dsRNA by-products), Mu 2018 NAR 46:5239 (modification does not change
/// existing dsRNA activity; MDA5 senses long dsRNA), Gholamalipour 2018 NAR 46:9253 (3' self-primed extension, 2-3 bp stem),
/// Hornung 2006 Science 314:994 and Schlee 2009 Immunity 31:25 (5'ppp RIG-I ligand: paired, blunt, uncapped), Krieg 1995
/// Nature 374:546 and Hemmi 2000 Nature 408:740 (CpG, DNA). The fold is <see cref="RnaSecondaryStructure.CalculateMfeStructure"/>.
/// The helix length thresholds 30 / 40 / 500 bp are assay, removal and MDA5 length-scale facts, not validated immune cut-offs
/// (ASSUMPTION A3). BLOCKED, not implemented: Forsbach 2008 TLR8 motifs and UR/URR (full text unreachable). The antisense
/// by-product at the promoter-less template end is not visible in the RNA and is not modelled (see MRNA-IVT-001).
/// </remarks>
public static class MrnaImmunostim
{
    /// <summary>RNA40, the GU-rich HIV-1 20-mer that stimulates TLR7/8 (Heil 2004, Science 303:1526).</summary>
    public const string Rna40 = "GCCCGUCUGUUGUGUGACUC";

    /// <summary>9-mer of a siRNA sense strand controlling TLR7-dependent IFN-alpha induction (Hornung 2005, Nat Med 11:263).</summary>
    public const string HornungMotif = "GUCCUUCAA";

    /// <summary>Immunostimulatory 5-mer of siRNA (Judge 2005, Nat Biotechnol 23:457; secondary quotation, ASSUMPTION A1).</summary>
    public const string JudgeMotifLong = "UGUGU";

    /// <summary>Immunostimulatory 3-mer of siRNA (Judge 2005, Nat Biotechnol 23:457; secondary quotation, ASSUMPTION A1).</summary>
    public const string JudgeMotifShort = "UGU";

    private const string Alphabet = "ACGU";
    private const int ThreePrimeStemMinimum = 2;      // ASSUMPTION A10: "2-3 bp stem" (Gholamalipour 2018)

    private static readonly (string Motif, string Source)[] Motifs =
    [
        (Rna40, "Heil 2004 (RNA40)"),
        (HornungMotif, "Hornung 2005"),
        (JudgeMotifLong, "Judge 2005"),
        (JudgeMotifShort, "Judge 2005"),
    ];

    /// <summary>
    /// Every (overlapping) exact occurrence of RNA40, the Hornung 9-mer, UGUGU and UGU; ordered by start ascending, then
    /// length descending. T is read as U, case is ignored.
    /// </summary>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Character outside ACGUT.</exception>
    public static IReadOnlyList<ImmunostimMotifHit> FindStimulatoryMotifs(string transcript)
    {
        string s = Normalize(transcript, nameof(transcript));
        var hits = new List<ImmunostimMotifHit>();
        foreach ((string motif, string source) in Motifs)
        {
            for (int i = s.IndexOf(motif, StringComparison.Ordinal); i >= 0; i = s.IndexOf(motif, i + 1, StringComparison.Ordinal))
                hits.Add(new ImmunostimMotifHit(motif, source, i, motif.Length));
        }
        return hits.OrderBy(h => h.Start).ThenByDescending(h => h.Length).ToList().AsReadOnly();
    }

    /// <summary>
    /// Uridine count and fraction, G+U fraction (informational: not the Hornung criterion) and the unmodified-uridine count
    /// U x (1 - f) (Karikó 2005, 2008). The TLR7/8 ssRNA channel is active iff there is a uridine and f &lt; 1
    /// (only complete modification suppresses it, ASSUMPTION A8).
    /// </summary>
    /// <param name="transcript">RNA or DNA coding strand.</param>
    /// <param name="modifiedUridineFraction">Fraction f of uridines replaced by a modified nucleoside, 0..1.</param>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Character outside ACGUT.</exception>
    /// <exception cref="ArgumentOutOfRangeException">f outside [0, 1] or NaN.</exception>
    public static UridineProfile ProfileUridines(string transcript, double modifiedUridineFraction = 0.0)
    {
        string s = Normalize(transcript, nameof(transcript));
        if (double.IsNaN(modifiedUridineFraction) || modifiedUridineFraction < 0.0 || modifiedUridineFraction > 1.0)
            throw new ArgumentOutOfRangeException(nameof(modifiedUridineFraction), modifiedUridineFraction, "The modified-uridine fraction must be within [0, 1].");
        int u = s.Count(c => c == 'U');
        int g = s.Count(c => c == 'G');
        double n = s.Length;
        return new UridineProfile(
            s.Length,
            u,
            s.Length == 0 ? 0.0 : u / n,
            u * (1.0 - modifiedUridineFraction),
            s.Length == 0 ? 0.0 : (u + g) / n,
            u > 0 && modifiedUridineFraction < 1.0);
    }

    /// <summary>
    /// Helix metrics of the minimum-free-energy structure (<see cref="RnaSecondaryStructure.CalculateMfeStructure"/>):
    /// longest uninterrupted helix (maximal run of stacked pairs, a lower bound of the dsRNA length), the helix containing
    /// the last nucleotide (3' self-priming, Gholamalipour 2018), the partner of the first nucleotide and the 3' overhang of
    /// the 5' end (RIG-I, Schlee 2009). The metrics do not depend on any modification (Mu 2018).
    /// </summary>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Character outside ACGUT.</exception>
    public static DsRnaProfile AnalyzeDsRna(string transcript)
    {
        string s = Normalize(transcript, nameof(transcript));
        int n = s.Length;
        if (n == 0)
            return new DsRnaProfile(string.Empty, 0, -1, 0, -1, -1, 0.0);

        RnaSecondaryStructure.MfeStructure fold = RnaSecondaryStructure.CalculateMfeStructure(s);
        var partner = new int[n];
        Array.Fill(partner, -1);
        foreach ((int i, int j) in fold.BasePairs)
        {
            partner[i] = j;
            partner[j] = i;
        }

        int best = 0, bestStart = -1;
        for (int i = 0; i < n; i++)
        {
            if (partner[i] <= i || (i > 0 && partner[i - 1] == partner[i] + 1))
                continue;                                        // unpaired, a closing base, or not the 5' end of a stack
            int run = 0;
            while (i + run < n && partner[i + run] == partner[i] - run && partner[i + run] > i + run)
                run++;
            if (run > best)
            {
                best = run;
                bestStart = i;
            }
        }

        int terminal = ThreePrimeHelixLength(partner, n);
        int five = partner[0];
        return new DsRnaProfile(
            fold.DotBracket,
            best,
            bestStart,
            terminal,
            five,
            five >= 0 ? n - 1 - five : -1,
            fold.BasePairs.Count * 2.0 / n);
    }

    /// <summary>
    /// CG dinucleotide count, observed/expected CG x L / (C x G) on the DNA-sense sequence (null when C or G is absent;
    /// same formula as Gardiner-Garden and Frommer 1987), and the starts of Krieg 1995 hexamers RRCGYY. CpG activity
    /// (TLR9) is a DNA finding (Krieg 1995, Hemmi 2000): <see cref="CpgProfile.Tlr9RelevantToRna"/> is always false and
    /// CpG never changes the risk class (ASSUMPTION A6).
    /// </summary>
    /// <remarks>
    /// The repository's <c>EpigeneticsAnalyzer.CalculateCpGObservedExpected</c> is in the Annotation assembly, which references
    /// MolTools, so MolTools cannot call it; the three-term formula is repeated here (it also returns null instead of 0).
    /// </remarks>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Character outside ACGUT.</exception>
    public static CpgProfile AnalyzeCpg(string transcript)
    {
        string dna = Normalize(transcript, nameof(transcript)).Replace('U', 'T');
        int c = dna.Count(ch => ch == 'C');
        int g = dna.Count(ch => ch == 'G');
        int cg = 0;
        var hexamers = new List<int>();
        for (int i = 0; i + 1 < dna.Length; i++)
        {
            if (dna[i] == 'C' && dna[i + 1] == 'G')
                cg++;
        }
        for (int i = 2; i + 3 < dna.Length; i++)
        {
            bool purinesBefore = dna[i - 2] is 'A' or 'G' && dna[i - 1] is 'A' or 'G';
            bool pyrimidinesAfter = dna[i + 2] is 'C' or 'T' && dna[i + 3] is 'C' or 'T';
            if (dna[i] == 'C' && dna[i + 1] == 'G' && purinesBefore && pyrimidinesAfter)
                hexamers.Add(i - 2);
        }
        double? oe = c > 0 && g > 0 ? (double)cg * dna.Length / ((double)c * g) : null;
        return new CpgProfile(cg, oe, hexamers.AsReadOnly(), false);
    }

    /// <summary>
    /// The four profiles plus the rule-based flags and a transparent decision table (ASSUMPTION A7, not a validated score):
    /// High if <see cref="ImmunostimReport.RigI5pppRisk"/> or a helix of at least 500 bp; else Elevated if the ssRNA channel
    /// is active and a motif occurs, or a helix of at least 40 bp, or a 3' extension hazard; else Low.
    /// </summary>
    /// <remarks>
    /// RigI5pppRisk = uncapped, the 5' nucleotide paired and blunt (overhang 0) (Hornung 2006, Schlee 2009); a declared complete
    /// modification (f = 1) abrogates 5'ppp detection (Hornung 2006). ThreePrimeExtensionHazard = the last nucleotide ends a
    /// helix of at least 2 bp (ASSUMPTION A10).
    /// </remarks>
    /// <exception cref="ArgumentNullException">Null transcript.</exception>
    /// <exception cref="ArgumentException">Character outside ACGUT.</exception>
    /// <exception cref="ArgumentOutOfRangeException">ModifiedUridineFraction outside [0, 1] or NaN.</exception>
    public static ImmunostimReport Analyze(string transcript, ImmunostimOptions? options = null)
    {
        options ??= new ImmunostimOptions();
        UridineProfile uridines = ProfileUridines(transcript, options.ModifiedUridineFraction);
        IReadOnlyList<ImmunostimMotifHit> motifs = FindStimulatoryMotifs(transcript);
        DsRnaProfile dsRna = AnalyzeDsRna(transcript);
        CpgProfile cpg = AnalyzeCpg(transcript);

        bool rigI = !options.IsCapped && options.ModifiedUridineFraction < 1.0 && dsRna.FivePrimePartner >= 0 && dsRna.FivePrimeThreePrimeOverhang == 0;
        bool extension = dsRna.ThreePrimeTerminalHelix >= ThreePrimeStemMinimum;
        bool h30 = dsRna.LongestUninterruptedHelix >= 30;
        bool h40 = dsRna.LongestUninterruptedHelix >= 40;
        bool h500 = dsRna.LongestUninterruptedHelix >= 500;

        ImmunostimRisk risk = ImmunostimRisk.Low;
        if (rigI || h500)
            risk = ImmunostimRisk.High;
        else if ((uridines.Tlr78SsRnaChannelActive && motifs.Count > 0) || h40 || extension)
            risk = ImmunostimRisk.Elevated;

        string[] notes =
        [
            "Research-grade, alpha, not for clinical or diagnostic use.",
            "The antisense by-product at the promoter-less template end is not modelled (template property, see MRNA-IVT-001).",
            "Helix thresholds 30/40/500 bp are assay and length-scale facts, the risk class is a transparent decision table, not a validated score.",
            "Forsbach 2008 TLR8 motifs and UR/URR are not implemented (source unreachable).",
        ];
        return new ImmunostimReport(motifs, uridines, dsRna, cpg, rigI, extension, h30, h40, h500, risk, notes);
    }

    private static int ThreePrimeHelixLength(int[] partner, int n)
    {
        int last = n - 1;
        int a = partner[last];
        if (a < 0)
            return 0;
        int length = 1;
        for (int x = a - 1, y = last + 1; x >= 0 && y < n && partner[x] == y; x--, y++)
            length++;
        for (int x = a + 1, y = last - 1; x < y && partner[x] == y; x++, y--)
            length++;
        return length;
    }

    private static string Normalize(string? transcript, string name)
    {
        if (transcript is null)
            throw new ArgumentNullException(name);
        string s = SequenceCase.ToUpperRna(transcript);
        foreach (char ch in s)
        {
            if (Alphabet.IndexOf(ch) < 0)
                throw new ArgumentException($"Character '{ch}' is outside ACGUT.", name);
        }
        return s;
    }
}
