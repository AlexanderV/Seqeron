using System.Text;

namespace Seqeron.Genomics.MolTools;

/// <summary>Cap structure produced by a capping reagent (Sikorski et al. 2020, NAR 48:1607, doi:10.1093/nar/gkaa032).</summary>
public enum CapType
{
    /// <summary>Uncapped transcript (no analogue supplied).</summary>
    None,
    /// <summary>m7GpppN.</summary>
    Cap0,
    /// <summary>m7GpppNm (2'-O-methyl on the first transcribed nucleotide).</summary>
    Cap1,
    /// <summary>m7GpppN1mN2m.</summary>
    Cap2,
}

/// <summary>Severity of a design diagnostic.</summary>
public enum IssueSeverity
{
    /// <summary>Informational.</summary>
    Info,
    /// <summary>Advisory warning; the design is still usable.</summary>
    Warning,
    /// <summary>The design is not usable as specified.</summary>
    Error,
}

/// <summary>A stable-coded diagnostic of an mRNA design check.</summary>
public sealed record MrnaIssue(string Code, IssueSeverity Severity, string Message);

/// <summary>
/// A co-transcriptional cap analogue. <paramref name="RequiredInitiator"/> is the coding-strand DNA initiating sequence
/// (+1, +2) the template must carry; <paramref name="FirstNucleotide"/> is the first transcribed nucleotide (A, C, G or T).
/// </summary>
public sealed record CapAnalogue(string Name, string Notation, CapType CapType, string RequiredInitiator, char FirstNucleotide);

/// <summary>Result of <see cref="MrnaTailCap.AnalyzeTranscriptionStart"/>. <c>PromoterIndex</c> is 0-based (-1 = none).</summary>
public sealed record CapStartAnalysis(
    int PromoterIndex,
    string Initiator,
    string RequiredInitiator,
    CapType CapType,
    bool IsCompatible,
    IReadOnlyList<MrnaIssue> Issues);

/// <summary>A maximal non-A element of a poly(A) tail. <c>Start</c> is 1-based.</summary>
public sealed record PolyAElement(int Start, int Length, string Sequence);

/// <summary>Result of <see cref="MrnaTailCap.AnalyzeTail"/>.</summary>
public sealed record PolyATailReport(
    int Length,
    IReadOnlyList<int> ARuns,
    int LongestARun,
    IReadOnlyList<PolyAElement> NonAElements,
    bool HasOpenThreePrimeEnd,
    IReadOnlyList<MrnaIssue> Issues);

/// <summary>Start and tail analysis of an IVT template.</summary>
public sealed record TailCapTemplateReport(CapStartAnalysis Start, PolyATailReport Tail);

/// <summary>
/// 5' cap compatibility of an IVT template start and poly(A) tail design / diagnostics for mRNA constructs.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Sources: TriLink CleanCap Reagent AG insert N-7113 (template must start 5' AG 3'); Sikorski 2020 NAR 48:1607
/// (Cap0/Cap1/Cap2, m7GpppN(m)pG, capping efficiency 80-90 % purine vs 54-60 % C/U); Grudzien-Nogalska 2007 RNA 13:1745
/// (ARCA needs G first); Imburgio 2000 Biochemistry 39:10419 (purine at +1, GGG slippage); Kuzmine 2003 JBC 278:2819
/// (AG templates start at +2 G); BioNTech BNT162b2 3.2.S.1.2 (UK FOI 22-1116: cap analogue, 53-nt 5'-UTR, A30L70 = 110 nt);
/// EP 3 167 059 B1 (A30 + GCATATGACT + A70; position/flank embodiments); Trepotec 2019 RNA 25:507 (segmented tails);
/// Holtkamp 2006 Blood 108:4009 (A120, unmasked 3' end). Thresholds without a measurement (longest A run 70, element
/// window 21..80) are documented ASSUMPTIONS (Evidence A1, A2) and advisory only.
/// </remarks>
public static class MrnaTailCap
{
    /// <summary>T7 class III promoter (-17..-1), coding strand; +1 is the next nucleotide (TriLink N-7113; Sikorski 2020).</summary>
    public const string T7Promoter = "TAATACGACTCACTATA";

    /// <summary>BNT162b2 poly(A) linker between A30 and A70 (EP 3 167 059 B1 [0026]; 2 G, 2 C, 3 U, 3 A).</summary>
    public const string Bnt162b2Linker = "GCAUAUGACU";

    private const int MinPabpRun = 12;
    private const int MaxStableRun = 70;
    private const int ReferenceLength = 120;
    private const int WindowStart = 21;
    private const int WindowEnd = 80;
    private const int MinFlank = 20;
    private const int ElementMaxInnerARun = 3;

    /// <summary>ARCA, m2 7,3'-O GpppG: Cap0, requires G at +1 (Sikorski 2020; Grudzien-Nogalska 2007).</summary>
    public static CapAnalogue Arca { get; } = new("ARCA", "m2 7,3'-O GpppG", CapType.Cap0, "G", 'G');

    /// <summary>CleanCap Reagent AG, m7GpppAmG: Cap1, template must start 5' AG 3' (TriLink N-7113).</summary>
    public static CapAnalogue CleanCapAG { get; } = new("CleanCap AG", "m7GpppAmG", CapType.Cap1, "AG", 'A');

    /// <summary>CleanCap Reagent AG (3' OMe): Cap1, template must start 5' AG 3' (TriLink N-7113); no notation is asserted.</summary>
    public static CapAnalogue CleanCapAG3OMe { get; } = new("CleanCap AG (3' OMe)", string.Empty, CapType.Cap1, "AG", 'A');

    /// <summary>BNT162b2 cap analogue m2 7,3'-O Gppp(m1 2'-O)ApG: Cap1, AG initiator (UK FOI 22-1116, 3.2.S.1.2).</summary>
    public static CapAnalogue Bnt162b2Analogue { get; } = new("BNT162b2 analogue", "m2 7,3'-O Gppp(m1 2'-O)ApG", CapType.Cap1, "AG", 'A');

    /// <summary>
    /// Generic trinucleotide m7GpppN(m)pG (Sikorski 2020): Cap1 with 2'-O-methyl, Cap0 without; initiator N + G.
    /// </summary>
    /// <param name="firstNucleotide">A, C, G, T or U (case-insensitive).</param>
    /// <param name="with2OMe">2'-O-methylated first nucleotide (Cap1).</param>
    /// <exception cref="ArgumentException">Not one of A, C, G, T, U.</exception>
    public static CapAnalogue Trinucleotide(char firstNucleotide, bool with2OMe)
    {
        char n = char.ToUpperInvariant(firstNucleotide);
        if (n == 'U') n = 'T';
        if (n is not ('A' or 'C' or 'G' or 'T'))
            throw new ArgumentException("First nucleotide must be one of A, C, G, T, U.", nameof(firstNucleotide));
        char rna = n == 'T' ? 'U' : n;
        string notation = with2OMe ? $"m7Gppp{rna}mpG" : $"m7Gppp{rna}pG";
        return new CapAnalogue($"Trinucleotide {rna}G", notation, with2OMe ? CapType.Cap1 : CapType.Cap0, n + "G", n);
    }

    /// <summary>
    /// Checks that the transcription start of an IVT template (coding strand, 5'->3'; U read as T, case-insensitive)
    /// provides the initiator required by the cap analogue. The first T7 promoter occurrence defines +1.
    /// </summary>
    /// <param name="templateCodingStrand">Coding strand of the template.</param>
    /// <param name="analogue">Cap analogue, or null for an uncapped transcript.</param>
    /// <exception cref="ArgumentNullException">Null template.</exception>
    public static CapStartAnalysis AnalyzeTranscriptionStart(string templateCodingStrand, CapAnalogue? analogue)
    {
        ArgumentNullException.ThrowIfNull(templateCodingStrand);
        string t = templateCodingStrand.ToUpperInvariant().Replace('U', 'T');
        CapType cap = analogue?.CapType ?? CapType.None;
        string required = analogue?.RequiredInitiator ?? string.Empty;
        var issues = new List<MrnaIssue>();

        int idx = t.IndexOf(T7Promoter, StringComparison.Ordinal);
        if (idx < 0)
        {
            issues.Add(new MrnaIssue("NO_T7_PROMOTER", IssueSeverity.Error, $"T7 class III promoter {T7Promoter} not found."));
            return Finish(-1, string.Empty);
        }

        int after = idx + T7Promoter.Length;
        string initiator = t.Substring(after, Math.Min(2, t.Length - after));
        if (initiator.Length < 2)
        {
            issues.Add(new MrnaIssue("START_TOO_SHORT", IssueSeverity.Error, "Fewer than two nucleotides follow the promoter (+1 +2 needed)."));
            return Finish(idx, initiator);
        }

        if (analogue is not null && !initiator.StartsWith(required, StringComparison.Ordinal))
            issues.Add(new MrnaIssue("INITIATOR_MISMATCH", IssueSeverity.Error,
                $"{analogue.Name} requires +1+2 = {required} (TriLink N-7113; Sikorski 2020); template has {initiator}."));
        else if (analogue is not null && analogue.FirstNucleotide is 'C' or 'T')
            issues.Add(new MrnaIssue("LOW_CAPPING_PYRIMIDINE_FIRST", IssueSeverity.Warning,
                "Pyrimidine first nucleotide: capping 54-60 % against 80-90 % for purines (Sikorski 2020)."));

        if (analogue is null && initiator[0] is 'C' or 'T')
            issues.Add(new MrnaIssue("START_NOT_PURINE", IssueSeverity.Warning,
                "T7 RNA polymerase needs a purine at +1; initiation shifts to +2 with GTP (Imburgio 2000)."));
        if (analogue is null && initiator == "AG")
            issues.Add(new MrnaIssue("START_AG_WITHOUT_AG_CAP", IssueSeverity.Warning,
                "AG-start templates initiate mostly at +2 G (Kuzmine 2003); the transcript is then not 5'-AG without an AG trinucleotide cap."));
        if (string.CompareOrdinal(t, after, "GGG", 0, 3) == 0)
            issues.Add(new MrnaIssue("START_GGG_SLIPPAGE", IssueSeverity.Warning,
                "+1..+3 = GGG gives a poly(G) slippage ladder (Imburgio 2000)."));

        return Finish(idx, initiator);

        CapStartAnalysis Finish(int promoterIndex, string init) =>
            new(promoterIndex, init, required, cap, issues.TrueForAll(i => i.Severity != IssueSeverity.Error), issues);
    }

    /// <summary>Homogeneous poly(A) tail An (RNA); A120 is the reference length (Holtkamp 2006).</summary>
    /// <exception cref="ArgumentOutOfRangeException">length &lt; 1.</exception>
    public static string BuildPolyATail(int length)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(length, 1);
        return new string('A', length);
    }

    /// <summary>
    /// Segmented poly(A) tail (Trepotec 2019): A segments joined by spacers (RNA spelling; T read as U).
    /// </summary>
    /// <param name="segmentLengths">A-segment lengths (each at least 1).</param>
    /// <param name="spacers">segments-1 spacers, or one spacer reused between all segments.</param>
    /// <exception cref="ArgumentNullException">Null argument.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A segment shorter than 1.</exception>
    /// <exception cref="ArgumentException">No segment, spacer count not 1 or segments-1, empty or non-ACGU spacer.</exception>
    public static string BuildSegmentedPolyATail(IReadOnlyList<int> segmentLengths, IReadOnlyList<string> spacers)
    {
        ArgumentNullException.ThrowIfNull(segmentLengths);
        ArgumentNullException.ThrowIfNull(spacers);
        if (segmentLengths.Count == 0) throw new ArgumentException("At least one segment is required.", nameof(segmentLengths));
        foreach (int s in segmentLengths) ArgumentOutOfRangeException.ThrowIfLessThan(s, 1);
        if (spacers.Count != 1 && spacers.Count != segmentLengths.Count - 1)
            throw new ArgumentException("Spacer count must be 1 (reused) or segments-1.", nameof(spacers));

        var normalized = new string[spacers.Count];
        for (int i = 0; i < spacers.Count; i++)
        {
            string sp = spacers[i] ?? throw new ArgumentNullException(nameof(spacers));
            string u = sp.ToUpperInvariant().Replace('T', 'U');
            if (u.Length == 0 || u.Any(c => c is not ('A' or 'C' or 'G' or 'U')))
                throw new ArgumentException("Spacers must be non-empty strings of A, C, G, U.", nameof(spacers));
            normalized[i] = u;
        }

        var sb = new StringBuilder();
        for (int i = 0; i < segmentLengths.Count; i++)
        {
            if (i > 0) sb.Append(normalized[normalized.Length == 1 ? 0 : i - 1]);
            sb.Append('A', segmentLengths[i]);
        }
        return sb.ToString();
    }

    /// <summary>BNT162b2 tail A30 + GCAUAUGACU + A70 = 110 nt (EP 3 167 059 B1; UK FOI 22-1116 nt 4159..4268).</summary>
    public static string BuildBnt162b2PolyATail() => BuildSegmentedPolyATail(new[] { 30, 70 }, new[] { Bnt162b2Linker });

    /// <summary>Coding-strand DNA of an RNA tail (U -> T, upper case).</summary>
    /// <exception cref="ArgumentNullException">Null tail.</exception>
    public static string ToCodingStrandDna(string tailRna)
    {
        ArgumentNullException.ThrowIfNull(tailRna);
        return tailRna.ToUpperInvariant().Replace('U', 'T');
    }

    /// <summary>Template (bottom) strand 5'->3' = reverse complement of the coding strand (poly(A) appears as poly(T)).</summary>
    /// <exception cref="ArgumentNullException">Null tail.</exception>
    /// <exception cref="ArgumentException">A character other than A, C, G, U, T.</exception>
    public static string ToTemplateStrandDna(string tailRna)
    {
        string coding = ToCodingStrandDna(tailRna);
        var result = new char[coding.Length];
        for (int i = 0; i < coding.Length; i++)
        {
            result[coding.Length - 1 - i] = coding[i] switch
            {
                'A' => 'T',
                'T' => 'A',
                'C' => 'G',
                'G' => 'C',
                _ => throw new ArgumentException("Tail must consist of A, C, G, U/T.", nameof(tailRna)),
            };
        }
        return new string(result);
    }

    /// <summary>
    /// Poly(A) tail diagnostics (T read as U, case-insensitive): A runs, non-A elements (start and end with a non-A, no
    /// internal run of 4 or more A; EP 3 167 059 B1 [0026]), open 3' end, advisory issues.
    /// </summary>
    /// <exception cref="ArgumentNullException">Null tail.</exception>
    public static PolyATailReport AnalyzeTail(string tail)
    {
        ArgumentNullException.ThrowIfNull(tail);
        string s = tail.ToUpperInvariant().Replace('T', 'U');
        var issues = new List<MrnaIssue>();

        if (s.Length == 0)
        {
            issues.Add(new MrnaIssue("EMPTY_TAIL", IssueSeverity.Error, "The tail is empty."));
            return new PolyATailReport(0, Array.Empty<int>(), 0, Array.Empty<PolyAElement>(), false, issues);
        }
        if (s.Any(c => c is not ('A' or 'C' or 'G' or 'U')))
        {
            issues.Add(new MrnaIssue("INVALID_CHARACTER", IssueSeverity.Error, "Tail contains characters other than A, C, G, U/T."));
            return new PolyATailReport(s.Length, Array.Empty<int>(), 0, Array.Empty<PolyAElement>(), false, issues);
        }

        var runs = new List<int>();
        for (int i = 0; i < s.Length;)
        {
            if (s[i] != 'A') { i++; continue; }
            int j = i;
            while (j < s.Length && s[j] == 'A') j++;
            runs.Add(j - i);
            i = j;
        }

        // Elements: start at a non-A, extend while the next non-A is reached across at most 3 consecutive A.
        var elements = new List<(int Start0, int End0)>();
        for (int i = 0; i < s.Length;)
        {
            if (s[i] == 'A') { i++; continue; }
            int start = i, last = i, k = i + 1;
            while (k < s.Length)
            {
                if (s[k] != 'A') { last = k; k++; continue; }
                int a = k;
                while (a < s.Length && s[a] == 'A') a++;
                if (a < s.Length && a - k <= ElementMaxInnerARun) { k = a; continue; }
                break;
            }
            elements.Add((start, last));
            i = last + 1;
        }

        var reported = elements.Select(e => new PolyAElement(e.Start0 + 1, e.End0 - e.Start0 + 1, s.Substring(e.Start0, e.End0 - e.Start0 + 1))).ToList();
        int longest = runs.Count == 0 ? 0 : runs.Max();
        bool open = s[^1] == 'A';

        if (longest < MinPabpRun)
            issues.Add(new MrnaIssue("LONGEST_A_RUN_BELOW_12", IssueSeverity.Warning, "Longest A run below 12 nt; PABP binds at least 12 A (Trepotec 2019)."));
        if (longest > MaxStableRun)
            issues.Add(new MrnaIssue("LONGEST_A_RUN_ABOVE_70", IssueSeverity.Warning, "Contiguous A run above 70 nt is unstable in E. coli (Trepotec 2019; EP 3 167 059 B1; ASSUMPTION A1)."));
        if (!open)
            issues.Add(new MrnaIssue("MASKED_3_PRIME_END", IssueSeverity.Warning, "The 3' end is not A; an unmasked poly(A) end is translated better (Holtkamp 2006)."));

        bool outside = false, before = false, after = false;
        foreach (var (s0, e0) in elements)
        {
            if (s0 + 1 < WindowStart || e0 + 1 > WindowEnd) outside = true;
            int pre = 0;
            while (s0 - 1 - pre >= 0 && s[s0 - 1 - pre] == 'A') pre++;
            int post = 0;
            while (e0 + 1 + post < s.Length && s[e0 + 1 + post] == 'A') post++;
            if (pre < MinFlank) before = true;
            if (post < MinFlank) after = true;
        }
        if (outside)
            issues.Add(new MrnaIssue("NON_A_ELEMENT_OUTSIDE_21_80", IssueSeverity.Warning, "A non-A element lies outside positions 21..80 (EP 3 167 059 B1 [0020]; ASSUMPTION A2)."));
        if (before)
            issues.Add(new MrnaIssue("NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A", IssueSeverity.Warning, "A non-A element is preceded by fewer than 20 A (EP 3 167 059 B1 [0021])."));
        if (after)
            issues.Add(new MrnaIssue("NON_A_ELEMENT_FOLLOWED_BY_FEWER_THAN_20_A", IssueSeverity.Warning, "A non-A element is followed by fewer than 20 A (EP 3 167 059 B1 [0022])."));
        if (s.Length < ReferenceLength)
            issues.Add(new MrnaIssue("LENGTH_BELOW_120", IssueSeverity.Info, "Tail shorter than the A120 reference length (Holtkamp 2006)."));

        return new PolyATailReport(s.Length, runs, longest, reported, open, issues);
    }

    /// <summary>
    /// Start and tail analysis of an IVT template; the last <paramref name="tailLength"/> nucleotides are analysed as the
    /// tail (ASSUMPTION A3: no automatic tail delimiting).
    /// </summary>
    /// <exception cref="ArgumentNullException">Null template.</exception>
    /// <exception cref="ArgumentOutOfRangeException">tailLength outside 1..template length.</exception>
    public static TailCapTemplateReport AnalyzeTemplate(string templateCodingStrand, CapAnalogue? analogue, int tailLength)
    {
        ArgumentNullException.ThrowIfNull(templateCodingStrand);
        ArgumentOutOfRangeException.ThrowIfLessThan(tailLength, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(tailLength, templateCodingStrand.Length);
        return new TailCapTemplateReport(
            AnalyzeTranscriptionStart(templateCodingStrand, analogue),
            AnalyzeTail(templateCodingStrand[^tailLength..]));
    }
}
