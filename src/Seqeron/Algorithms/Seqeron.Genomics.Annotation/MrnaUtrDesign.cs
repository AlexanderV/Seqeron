using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Annotation;

/// <summary>Which end of the mRNA a <see cref="UtrElement"/> belongs to.</summary>
public enum UtrPart { FivePrime, ThreePrime }

/// <summary>
/// A 0-based, end-exclusive span inside a UTR element and its identity to the natural gene it was derived from
/// (RefSeq accession in <paramref name="Reference"/>). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
public sealed record UtrSegment(string Name, int Start, int End, string Reference, int Identities, int AlignedLength);

/// <summary>
/// A published UTR sequence (DNA alphabet) with the citation of the opened source and its natural-gene segments.
/// </summary>
public sealed record UtrElement(string Id, UtrPart Part, string Sequence, string Source, IReadOnlyList<UtrSegment> Segments);

/// <summary>Rule-of-thumb translation-initiation class of a start codon (Noderer 2014; labels are ASSUMPTION A1).</summary>
public enum KozakStrength { Weak, Adequate, Strong }

/// <summary>
/// Kozak context of one AUG. <paramref name="Context"/> is 11 characters: -6..-1, AUG, +4, +5 (RNA alphabet, '-' where the
/// position does not exist, ASSUMPTION A2).
/// </summary>
public sealed record KozakContext(
    int AugIndex,
    string Context,
    char? MinusThree,
    char? PlusFour,
    KozakStrength Strength,
    int ConsensusMatches,
    int NodererMotifMatches);

/// <summary>Kind of an AUG upstream of the main CDS start (Johnstone 2016, Calvo 2009; InFrameExtension is ASSUMPTION A3).</summary>
public enum UpstreamAugKind { UpstreamOrf, OverlappingOrf, InFrameExtension }

/// <summary>An AUG in the 5'UTR: 0-based start, frame to the CDS (0 = in frame), end of the first in-frame stop in UTR+CDS.</summary>
public sealed record UpstreamAug(int Start, int Frame, int? StopEnd, UpstreamAugKind Kind, KozakContext Context);

/// <summary>Risk class of a 5'UTR minimum free energy (Kozak 1986, Babendure 2006; cut points are ASSUMPTION A5/A7).</summary>
public enum StructureRisk { Low, TransitionBand, High, Blocking }

/// <summary>MFE of the 5'UTR alone and of the 5'UTR plus the first CDS nucleotides, with the risk class of the more stable one.</summary>
public sealed record FivePrimeStructureCheck(
    double MfeUtr,
    string DotBracketUtr,
    double MfeWithCdsHead,
    string DotBracketWithCdsHead,
    int CdsHeadLength,
    StructureRisk Risk);

/// <summary>Kozak, upstream-AUG and structure analysis of a 5'UTR in front of a CDS.</summary>
public sealed record FivePrimeUtrReport(
    string Utr,
    KozakContext Kozak,
    IReadOnlyList<UpstreamAug> UpstreamAugs,
    FivePrimeStructureCheck Structure);

/// <summary>Target sites of one miRNA in a 3'UTR (<see cref="MiRnaAnalyzer.FindTargetSites"/>).</summary>
public sealed record MiRnaSiteScreen(string MiRnaName, IReadOnlyList<MiRnaAnalyzer.TargetSite> Sites);

/// <summary>
/// 5'UTR / 3'UTR design of an mRNA construct: published UTR library, Kozak context, upstream-AUG / uORF scan,
/// miRNA target-site screen and detargeting design, and a 5'UTR structure check.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Sources (all opened): Kozak 1987 NAR 15:8125 (GCCRCCAUGG consensus, upstream AUG), Kozak 1997 EMBO J 16:2482 (+4 G),
/// Noderer 2014 Mol Syst Biol 10:748 (RYMRMVAUGGC motif; rule of thumb -3R and +4G), Johnstone 2016 EMBO J 35:706 and
/// Calvo 2009 PNAS 106:7507 (uORF / oORF), Kozak 1986 PNAS 83:2850 and Babendure 2006 RNA 12:851 (hairpin energies that
/// block scanning), Jain 2018 Nucleic Acid Ther 28:285 and Brown 2006 Nat Med 12:585 (miRNA detargeting), WHO INN 11889,
/// Moderna 3.2.S.1.2, GenBank PP544446.1/PP544445.1 and RefSeq records (library). The fold is
/// <see cref="RnaSecondaryStructure.CalculateMfeStructure"/>, the site finder is <see cref="MiRnaAnalyzer.FindTargetSites"/>.
/// The class lives in the Annotation assembly and namespace because MiRnaAnalyzer is there and Annotation references
/// MolTools (a MolTools-assembly class could not use MiRnaAnalyzer: project cycle; architecture rule 22 fixes the namespace). BLOCKED, not implemented: the numeric Noderer PWM (Supplementary Table S1)
/// and the hBg / 2hBg 3'UTR elements (Orlandini 2019 supplement).
/// </remarks>
public static class MrnaUtrDesign
{
    private const string Alphabet = "ACGU";

    // ASSUMPTION A5 / A7: whole-window MFE as a proxy for the hairpin energies of Kozak 1986 / Babendure 2006;
    // boundaries inclusive on the more stable (more severe) side.
    private const double BlockingMfe = -50.0;
    private const double HighMfe = -35.0;
    private const double TransitionMfe = -25.0;

    private static UtrSegment Seg(string name, int start, int end, string reference, int identities) =>
        new(name, start, end, reference, identities, end - start);

    private static UtrElement El(string id, UtrPart part, string seq, string source, params UtrSegment[] segments) =>
        new(id, part, seq, source, segments.AsReadOnly());

    /// <summary>The ten published UTR elements (DNA alphabet), sequences as opened in the cited records.</summary>
    public static IReadOnlyList<UtrElement> Library { get; } = new[]
    {
        El("BNT162b2_5UTR", UtrPart.FivePrime, "GAATAAACTAGTATTCTTCTGGTCCCCACAGACTCAGAGAGAACCCGCCACC",
           "WHO INN 11889 (tozinameran) positions 3-54; identical to GenBank PP544446.1 / PP544445.1 5' flank", Seg("alpha-globin (HBA1) derived", 14, 49, "NM_000558.5", 34)),
        El("BNT162b2_3UTR", UtrPart.ThreePrime, "CTCGAGCTGGTACTGCATGCACGCAATGCTAGCTGCCCCTTTCCCGTCCTGGGTACCCCGAGTCTCCCCCGACCTCGGGTCCCAGGTATGCTCCCACCTCCACCTGCCCCACTCACCACCTCTGCTAGTTCCAGACACCTCCCAAGCACGCAGCAATGCAGCTCAAAACGCTTAGCCTAGCCACACCCCCACGGGAAACAGCAGTGATTAACCTTTAGCAATAAACGAAAGTTTAACTAAGCTATACTAACCCCAGGGTTGGTCAATTTCGTGCCAGCCACACCCTGGAGCTAGC",
           "WHO INN 11889 positions 3880-4174 (AES + mtRNR1 segments; Xia 2021 Vaccines 9:734)", Seg("AES", 6, 142, "NM_001130.6", 134), Seg("mtRNR1", 142, 281, "NC_012920.1", 139)),
        El("mRNA-1273_5UTR", UtrPart.FivePrime, "GGAAATAAGAGAGAAAAGAAGAGTAAGAAGAAATATAAGACCCCGGCGCCGCCACC",
           "Moderna mRNA-1273 3.2.S.1.2 Table 1 positions 3-58 (UK FOI 22/1004)"),
        El("mRNA-1273_3UTR", UtrPart.ThreePrime, "TAATAGGCTGGAGCCTCGGTGGCCTAGCTTCTTGCCCCTTGGGCCTCCCCCCAGCCCCTCCTCCCCTTCCTGCACCCGTACCCCCGTGGTCTTTGAATAAAGTCTGAGTGGGCGGC",
           "Moderna mRNA-1273 3.2.S.1.2 Table 1 positions 3881-3996 (UK FOI 22/1004); HBA1-derived", Seg("alpha-globin (HBA1) derived", 6, 116, "NM_000558.5", 108)),
        El("HBA1_5UTR", UtrPart.FivePrime, "ACTCTTCTGGTCCCCACAGACTCAGAGAGAACCCACC",
           "RefSeq NM_000558.5 1..37 (bases before the annotated CDS)"),
        El("HBA1_3UTR", UtrPart.ThreePrime, "GCTGGAGCCTCGGTGGCCATGCTTCTTGCCCCTTGGGCCTCCCCCCAGCCCCTCCTCCCCTTCCTGCACCCGTACCCCCGTGGTCTTTGAATAAAGTCTGAGTGGGCGGCA",
           "RefSeq NM_000558.5 467..577 (bases after the annotated CDS)"),
        El("HBA2_5UTR", UtrPart.FivePrime, "ACTCTTCTGGTCCCCACAGACTCAGAGAGAACCCACC",
           "RefSeq NM_000517.6 1..37 (bases before the annotated CDS)"),
        El("HBA2_3UTR", UtrPart.ThreePrime, "GCTGGAGCCTCGGTAGCCGTTCCTCCTGCCCGCTGGGCCTCCCAACGGGCCCTCCTCCCCTCCTTGCACCGGCCCTTCCTGGTCTTTGAATAAAGTCTGAGTGGGCAGCA",
           "RefSeq NM_000517.6 467..576 (bases after the annotated CDS)"),
        El("HBB_5UTR", UtrPart.FivePrime, "ACATTTGCTTCTGACACAACTGTGTTCACTAGCAACCTCAAACAGACACC",
           "RefSeq NM_000518.5 1..50 (bases before the annotated CDS)"),
        El("HBB_3UTR", UtrPart.ThreePrime, "GCTCGCTTTCTTGCTGTCCAATTTCTATTAAAGGTTCCTTTGTTCCCTAAGTCCAACTACTAAACTGGGGGATATTATGAAGGGCCTTGAGCATCTGGATTCTGCCTAATAAAAAACATTTATTTTCATTGCAA",
           "RefSeq NM_000518.5 495..628 (bases after the annotated CDS)"),
    }.AsReadOnly();

    /// <summary>Finds a library element by id (case-insensitive); null if absent.</summary>
    public static UtrElement? Find(string id)
    {
        ArgumentNullException.ThrowIfNull(id);
        return Library.FirstOrDefault(e => string.Equals(e.Id, id, StringComparison.OrdinalIgnoreCase));
    }

    /// <summary>
    /// Kozak context of the AUG at <paramref name="augIndex"/>: -6..-1, AUG, +4, +5 (RNA alphabet, '-' where the
    /// sequence has no such position), the -3R / +4G rule-of-thumb class (Noderer 2014), the number of matches to the
    /// Kozak 1987 consensus GCCRCC-AUG-G (0..7) and to the Noderer 2014 motif RYMRMV-AUG-GC (0..8).
    /// A position that does not exist is a non-match (ASSUMPTION A2).
    /// </summary>
    /// <exception cref="ArgumentNullException">Null sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="augIndex"/> outside the sequence.</exception>
    /// <exception cref="ArgumentException">Empty sequence, character outside ACGTU, or no AUG at the index.</exception>
    public static KozakContext ScoreKozak(string sequence, int augIndex)
    {
        string s = Normalize(sequence, nameof(sequence), allowEmpty: false);
        if (augIndex < 0 || augIndex + 3 > s.Length)
            throw new ArgumentOutOfRangeException(nameof(augIndex), "The AUG must lie inside the sequence.");
        if (string.CompareOrdinal(s, augIndex, "AUG", 0, 3) != 0)
            throw new ArgumentException($"No AUG at index {augIndex}.", nameof(augIndex));
        return Kozak(s, augIndex);
    }

    /// <summary>Kozak context of the first codon of <paramref name="cds"/> placed after the 5'UTR (the context spans the junction).</summary>
    /// <exception cref="ArgumentNullException">Null input.</exception>
    /// <exception cref="ArgumentException">CDS shorter than 3 nt or not starting with AUG, or a character outside ACGTU.</exception>
    public static KozakContext ScoreKozak(string fivePrimeUtr, string cds)
    {
        (string utr, string c) = NormalizePair(fivePrimeUtr, cds);
        return Kozak(utr + c, utr.Length);
    }

    /// <summary>
    /// Every AUG triplet of the 5'UTR (overlapping ones included, increasing start): any AUG before the CDS start
    /// (Kozak 1987), its frame to the CDS, the end of the first in-frame stop in 5'UTR + CDS and its kind:
    /// <see cref="UpstreamAugKind.UpstreamOrf"/> when that stop ends within the UTR (closed uORF, Johnstone 2016);
    /// otherwise <see cref="UpstreamAugKind.InFrameExtension"/> when in frame (ASSUMPTION A3) or
    /// <see cref="UpstreamAugKind.OverlappingOrf"/> when out of frame (Calvo 2009).
    /// </summary>
    /// <exception cref="ArgumentNullException">Null input.</exception>
    /// <exception cref="ArgumentException">Empty CDS, CDS not starting with AUG, or a character outside ACGTU.</exception>
    public static IReadOnlyList<UpstreamAug> FindUpstreamAugs(string fivePrimeUtr, string cds)
    {
        (string utr, string c) = NormalizePair(fivePrimeUtr, cds);
        string full = utr + c;
        var result = new List<UpstreamAug>();
        for (int i = 0; i + 3 <= utr.Length; i++)
        {
            if (string.CompareOrdinal(utr, i, "AUG", 0, 3) != 0)
                continue;
            int frame = (utr.Length - i) % 3;
            int? stopEnd = FirstInFrameStopEnd(full, i);
            UpstreamAugKind kind = ClassifyUpstreamAug(stopEnd, utr.Length, frame);
            result.Add(new UpstreamAug(i, frame, stopEnd, kind, Kozak(full, i)));
        }
        return result.AsReadOnly();
    }

    /// <summary>
    /// Risk class of an MFE: Blocking at or below -50 kcal/mol (Kozak 1986: about -50 blocks scanning), High above -50 to
    /// -35, TransitionBand above -35 to -25 (Babendure 2006: efficiency falls between -25 and -35 near the cap), else Low.
    /// The exact cut points and the use of a whole-window MFE are ASSUMPTION A5 / A7 (boundaries on the more severe side).
    /// </summary>
    public static StructureRisk ClassifyStructureEnergy(double mfeKcalPerMol)
    {
        if (mfeKcalPerMol <= BlockingMfe)
            return StructureRisk.Blocking;
        if (mfeKcalPerMol <= HighMfe)
            return StructureRisk.High;
        return mfeKcalPerMol <= TransitionMfe ? StructureRisk.TransitionBand : StructureRisk.Low;
    }

    private static UpstreamAugKind ClassifyUpstreamAug(int? stopEnd, int utrLength, int frame)
    {
        if (stopEnd is int e && e <= utrLength)
            return UpstreamAugKind.UpstreamOrf;
        return frame == 0 ? UpstreamAugKind.InFrameExtension : UpstreamAugKind.OverlappingOrf;
    }

    /// <summary>
    /// MFE (ViennaRNA-comparable Turner 2004 fold of <see cref="RnaSecondaryStructure.CalculateMfeStructure"/>) of the
    /// 5'UTR and of the 5'UTR plus the first <paramref name="cdsHeadLength"/> nt of the CDS (clipped to the CDS length,
    /// ASSUMPTION A6); the risk is that of the more stable of the two.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">Negative head length.</exception>
    public static FivePrimeStructureCheck CheckFivePrimeStructure(string fivePrimeUtr, string cds, int cdsHeadLength = 30)
    {
        (string utr, string c) = NormalizePair(fivePrimeUtr, cds);
        ArgumentOutOfRangeException.ThrowIfNegative(cdsHeadLength);
        int head = Math.Min(cdsHeadLength, c.Length);
        RnaSecondaryStructure.MfeStructure a = RnaSecondaryStructure.CalculateMfeStructure(utr);
        RnaSecondaryStructure.MfeStructure b = RnaSecondaryStructure.CalculateMfeStructure(utr + c[..head]);
        return new FivePrimeStructureCheck(a.FreeEnergy, a.DotBracket, b.FreeEnergy, b.DotBracket, head,
            ClassifyStructureEnergy(Math.Min(a.FreeEnergy, b.FreeEnergy)));
    }

    /// <summary>The Kozak context of the CDS start, the upstream AUGs and the structure check of a 5'UTR (default 30 nt CDS head).</summary>
    /// <exception cref="ArgumentOutOfRangeException">Negative head length.</exception>
    public static FivePrimeUtrReport AnalyzeFivePrimeUtr(string fivePrimeUtr, string cds, int cdsHeadLength = 30)
    {
        (string utr, _) = NormalizePair(fivePrimeUtr, cds);
        return new FivePrimeUtrReport(utr, ScoreKozak(fivePrimeUtr, cds), FindUpstreamAugs(fivePrimeUtr, cds),
            CheckFivePrimeStructure(fivePrimeUtr, cds, cdsHeadLength));
    }

    /// <summary>
    /// Target sites of each miRNA in a 3'UTR: exactly <see cref="MiRnaAnalyzer.FindTargetSites"/> per miRNA, in input order.
    /// </summary>
    /// <exception cref="ArgumentNullException">Null UTR or miRNA list.</exception>
    /// <exception cref="ArgumentException">Character outside ACGTU in the UTR.</exception>
    public static IReadOnlyList<MiRnaSiteScreen> ScreenMiRnaSites(
        string threePrimeUtr, IReadOnlyList<MiRnaAnalyzer.MiRna> miRnas, double minScore = 0.0)
    {
        string utr = Normalize(threePrimeUtr, nameof(threePrimeUtr), allowEmpty: true);
        ArgumentNullException.ThrowIfNull(miRnas);
        return miRnas
            .Select(m => new MiRnaSiteScreen(m.Name, MiRnaAnalyzer.FindTargetSites(utr, m, minScore).ToList().AsReadOnly()))
            .ToList().AsReadOnly();
    }

    /// <summary>
    /// Detargeting design (Brown 2006; Jain 2018): the reverse complement of the whole mature miRNA (perfectly complementary
    /// site), <paramref name="copies"/> times, joined by <paramref name="spacer"/> (RNA alphabet). Number of copies and spacer
    /// are caller choices (ASSUMPTION A4).
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="copies"/> below 1.</exception>
    /// <exception cref="ArgumentException">Empty miRNA sequence or spacer outside ACGTU.</exception>
    public static string DesignTargetSites(MiRnaAnalyzer.MiRna miRna, int copies, string spacer = "")
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(copies, 1);
        string mature = Normalize(miRna.Sequence, nameof(miRna), allowEmpty: false);
        string sp = Normalize(spacer, nameof(spacer), allowEmpty: true);
        string site = MiRnaAnalyzer.GetReverseComplement(mature);
        return string.Join(sp, Enumerable.Repeat(site, copies));
    }

    private static string Normalize(string? sequence, string name, bool allowEmpty)
    {
        if (sequence is null)
            throw new ArgumentNullException(name);
        if (sequence.Length == 0 && !allowEmpty)
            throw new ArgumentException("The sequence must not be empty.", name);
        string s = SequenceCase.ToUpperRna(sequence);
        foreach (char ch in s)
        {
            if (Alphabet.IndexOf(ch) < 0)
                throw new ArgumentException($"Character '{ch}' is outside ACGTU.", name);
        }
        return s;
    }

    private static (string Utr, string Cds) NormalizePair(string fivePrimeUtr, string cds)
    {
        string utr = Normalize(fivePrimeUtr, nameof(fivePrimeUtr), allowEmpty: true);
        string c = Normalize(cds, nameof(cds), allowEmpty: false);
        if (c.Length < 3 || !c.StartsWith("AUG", StringComparison.Ordinal))
            throw new ArgumentException("The CDS must start with AUG.", nameof(cds));
        return (utr, c);
    }

    private static int? FirstInFrameStopEnd(string full, int start)
    {
        for (int i = start; i + 3 <= full.Length; i += 3)
        {
            string codon = full.Substring(i, 3);
            if (codon is "UAA" or "UAG" or "UGA")
                return i + 3;
        }
        return null;
    }

    private static bool Is(char baseRna, char iupacDna) => IupacHelper.MatchesIupac(baseRna == 'U' ? 'T' : baseRna, iupacDna);

    private static KozakContext Kozak(string s, int aug)
    {
        string up = s.Substring(Math.Max(0, aug - 6), Math.Min(6, aug));
        int downLength = Math.Min(2, s.Length - aug - 3);
        string down = s.Substring(aug + 3, downLength);
        string context = up.PadLeft(6, '-') + "AUG" + down.PadRight(2, '-');

        char? minusThree = aug >= 3 ? s[aug - 3] : null;
        char? plusFour = aug + 3 < s.Length ? s[aug + 3] : null;
        char? plusFive = aug + 4 < s.Length ? s[aug + 4] : null;
        int rule = (minusThree is 'A' or 'G' ? 1 : 0) + (plusFour == 'G' ? 1 : 0);
        KozakStrength strength = rule == 2 ? KozakStrength.Strong : KozakStrength.Weak;
        if (rule == 1)
            strength = KozakStrength.Adequate;

        int consensus = CountMatches(s, aug, "GCCRCC") + (plusFour == 'G' ? 1 : 0);
        int noderer = CountMatches(s, aug, "RYMRMV") + (plusFour == 'G' ? 1 : 0) + (plusFive == 'C' ? 1 : 0);
        return new KozakContext(aug, context, minusThree, plusFour, strength, consensus, noderer);
    }

    private static int CountMatches(string s, int aug, string pattern)
    {
        int n = 0;
        for (int k = 0; k < pattern.Length; k++)
        {
            int pos = aug - pattern.Length + k;
            if (pos >= 0 && Is(s[pos], pattern[k]))
                n++;
        }
        return n;
    }
}
