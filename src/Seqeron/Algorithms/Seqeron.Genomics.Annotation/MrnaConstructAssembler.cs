using System.Globalization;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.MolTools;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Extension point of MRNA-EPITOPE-ORDER-001: proposes the order in which the planned epitopes are placed in the construct.
/// The assembler never reorders on its own (Evidence R13); with no orderer the given order is used.
/// </summary>
public interface IEpitopeOrderer
{
    /// <summary>Returns a permutation of <c>0..N-1</c>: the used order is <c>epitopes[result[0]], epitopes[result[1]], ...</c>.</summary>
    IReadOnlyList<int> Order(IReadOnlyList<string> epitopes);
}

/// <summary>Where the coding sequence of an assembled construct comes from.</summary>
public enum CodonMode
{
    /// <summary>Codons chosen by <see cref="CodonOptimizer"/> for the host table, with the forbidden sites designed away.</summary>
    Optimizer,
    /// <summary>Joint codon / structure design (<see cref="MrnaCodonStructure.Design"/>), coding region of at most <see cref="MrnaCodonStructure.MaxDesignLength"/> nt.</summary>
    JointStructure,
    /// <summary>Caller-supplied coding sequence (without stop codons), validated against the planned protein and never repaired.</summary>
    Supplied,
}

/// <summary>Inputs of <see cref="MrnaConstructAssembler.Assemble"/>; every default is documented in the Evidence file (A1-A8).</summary>
public sealed record MrnaConstructOptions
{
    /// <summary>The N-1 linkers between the epitopes ("None" or "" = no spacer); null = <see cref="UniformLinker"/>.</summary>
    public IReadOnlyList<string>? Linkers { get; init; }
    /// <summary>The linker used at every junction when <see cref="Linkers"/> is null (default (GGGGS)2, ASSUMPTION A3).</summary>
    public string? UniformLinker { get; init; }
    /// <summary>Signal peptide in front of the epitope string; null = none (a start Met is added when needed).</summary>
    public SignalElement? SignalPeptide { get; init; }
    /// <summary>Append the MHC class I trafficking domain (MITD) behind the epitope string.</summary>
    public bool AddMitd { get; init; } = true;
    /// <summary>5'UTR; null = the BNT162b2 element of <see cref="MrnaUtrDesign.Library"/>.</summary>
    public UtrElement? FivePrimeUtr { get; init; }
    /// <summary>3'UTR; null = the BNT162b2 element of <see cref="MrnaUtrDesign.Library"/>.</summary>
    public UtrElement? ThreePrimeUtr { get; init; }
    /// <summary>Cap analogue (default the BNT162b2 analogue, initiator AG); null = uncapped.</summary>
    public CapAnalogue? Cap { get; init; } = MrnaTailCap.Bnt162b2Analogue;
    /// <summary>Poly(A) tail in RNA spelling; null = A30-GCAUAUGACU-A70 of BNT162b2.</summary>
    public string? PolyATail { get; init; }
    /// <summary>Terminal stop codons (default one TGA, ASSUMPTION A4); the BNT162b2 ending is TGA TGA.</summary>
    public IReadOnlyList<string> StopCodons { get; init; } = new[] { "TGA" };
    /// <summary>Source of the codons.</summary>
    public CodonMode CodonMode { get; init; }
    /// <summary>The supplied coding sequence WITHOUT stop codons (<see cref="CodonMode.Supplied"/>).</summary>
    public string? SuppliedCds { get; init; }
    /// <summary>Host codon-usage table of the designed modes; null = <see cref="CodonOptimizer.Human"/>.</summary>
    public CodonOptimizer.CodonUsageTable? CodonTable { get; init; }
    /// <summary>
    /// Fill <see cref="MrnaConstruct.Stability"/> by <see cref="MrnaStability.AssessStability"/> (default false: it adds a second cubic-time fold
    /// of the whole transcript, minutes for a 4 000 nt construct). The CDS is the whole coding sequence with its stops, the 5'UTR side is
    /// leader + 5'UTR, the 3'UTR side is 3'UTR + poly(A); the codon table is <see cref="CodonTable"/> (default Human).
    /// </summary>
    public bool AssessStability { get; init; }
    /// <summary>Weight of the codon-adaptation term of <see cref="CodonMode.JointStructure"/>.</summary>
    public double JointLambda { get; init; }
    /// <summary>Cloning enzymes whose sites must not occur in the insert (transcript).</summary>
    public IReadOnlyList<string> ForbiddenEnzymes { get; init; } = Array.Empty<string>();
    /// <summary>Linearisation enzyme of the IVT template (default BspQI, ASSUMPTION A5).</summary>
    public string LinearizationEnzyme { get; init; } = "BspQI";
    /// <summary>Preferred spacer between the poly(A) and the reverse linearisation site (default C).</summary>
    public string LinearizationSpacer { get; init; } = "C";
    /// <summary>Fraction of modified parent bases f in [0, 1]; recorded and passed to the immunostimulation profile.</summary>
    public double ModifiedUridineFraction { get; init; }
    /// <summary>Kind of the modified nucleoside; null = no positions are listed.</summary>
    public ModifiedNucleoside? ModifiedNucleoside { get; init; }
    /// <summary>k of the junction neo-epitope windows (default 9, ASSUMPTION A7).</summary>
    public IReadOnlyList<int> JunctionK { get; init; } = new[] { 9 };
    /// <summary>GC window in nucleotides (default 50, ASSUMPTION A2).</summary>
    public int GcWindow { get; init; } = 50;
    /// <summary>Lower GC bound of every window (default 0.30).</summary>
    public double GcMin { get; init; } = 0.30;
    /// <summary>Upper GC bound of every window (default 0.70).</summary>
    public double GcMax { get; init; } = 0.70;
    /// <summary>Epitope order extension point; null = the given order.</summary>
    public IEpitopeOrderer? Orderer { get; init; }
}

/// <summary>
/// Nucleotide spans (0-based, end-exclusive, transcript coordinates) of the elements of an assembled transcript; the CDS-internal spans
/// (signal, epitopes, linkers, MITD, stops) lie inside <see cref="Cds"/>.
/// </summary>
public sealed record MrnaLayout(
    (int Start, int End) Leader, (int Start, int End) FivePrimeUtr, (int Start, int End) Cds, (int Start, int End) ThreePrimeUtr, (int Start, int End) PolyA,
    (int Start, int End)? Signal, IReadOnlyList<(int Start, int End)> Epitopes, IReadOnlyList<(int Start, int End)> Linkers, (int Start, int End)? Mitd, (int Start, int End) Stops);

/// <summary>A k-mer window spanning an epitope junction; <c>InPlannedEpitope</c> = the same peptide also occurs inside a planned epitope.</summary>
public sealed record JunctionKmer(int Junction, int Start, int K, string Peptide, bool InPlannedEpitope);

/// <summary>GC report of a coding sequence: global GC, minimum / maximum GC of the sliding windows, and the breach flag.</summary>
public sealed record GcReport(double GlobalGc, double MinWindowGc, double MaxWindowGc, bool Breach);

/// <summary>A recognition site of a screened enzyme in the transcript (Position = 0-based start of the recognition window).</summary>
public sealed record ConstructSite(string Enzyme, string Element, int Position, int TranscriptPosition);

/// <summary>Result of the round-trip translation check of a CDS against the planned protein.</summary>
public sealed record RoundTripReport(string TranslatedToStop, string TranslatedFull, bool Matches, bool StartsWithAtg, int StopCodonCount, int? InternalStopIndex,
    bool FrameOk, IReadOnlyList<string> RecoveredEpitopes, IReadOnlyList<MrnaIssue> Issues)
{
    /// <summary>True when no issue has severity Error.</summary>
    public bool IsValid => Issues.All(i => i.Severity != IssueSeverity.Error);
}

/// <summary>An assembled mRNA construct with every attached report. Research-grade, alpha, not for clinical or diagnostic use.</summary>
public sealed record MrnaConstruct(
    string PlannedProtein, IReadOnlyList<int> UsedOrder, IReadOnlyList<(int Start, int End)> EpitopeSpans, IReadOnlyList<(int Start, int End)> LinkerSpans,
    bool StartMethionineAdded, string Cds, string Leader, string TranscriptRna, string TranscriptDna, MrnaLayout Layout, string Template, int PolyAEndInTemplate,
    RoundTripReport RoundTrip, CapStartAnalysis Cap, PolyATailReport Tail, LinearizationAssessment Linearization, FivePrimeUtrReport FivePrimeUtr,
    ImmunostimReport Immunostim, GcReport Gc, IReadOnlyList<JunctionKmer> Junctions, double ModifiedUridineFraction,
    IReadOnlyList<NucleosideModification> Modifications, IReadOnlyList<MrnaIssue> Issues)
{
    /// <summary>Screened enzyme sites of the transcript (empty when none was found).</summary>
    public IReadOnlyList<ConstructSite> Sites { get; init; } = Array.Empty<ConstructSite>();

    /// <summary>Stability report of MRNA-STABILITY-001 (null unless <see cref="MrnaConstructOptions.AssessStability"/> was set).</summary>
    public StabilityReport? Stability { get; init; }

    /// <summary>True when no issue has severity Error.</summary>
    public bool IsValid => Issues.All(i => i.Severity != IssueSeverity.Error);
}

/// <summary>
/// Assembly of a complete mRNA construct from a planned epitope list: cap analogue, leader, 5'UTR, optional signal peptide, epitopes joined by
/// linkers (optional MITD), stop codons, 3'UTR and poly(A) tail, with the round-trip translation check and the restriction, start, linearisation,
/// UTR, GC, immunostimulation and junction screens. The class only composes the validated units (MrnaLinkerLibrary, MrnaSignal, MrnaTailCap,
/// MrnaIvtTemplate, MrnaUtrDesign, MrnaImmunostim, MrnaModifiedNucleosides, CodonOptimizer, MrnaCodonStructure, RestrictionAnalyzer, Translator).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// <para>Rules R1-R13 of docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md. Sources: WHO INN 11889 (BNT162b2 element table and sequence),
/// GenBank PP544446.1, Nature 2026 individualized neoantigen mRNA vaccine Methods (doi:10.1038/s41586-025-10004-2), Schubert and Kohlbacher 2016
/// (Genome Med 8:9), Biopython 1.89 (reference implementation of translation and restriction site search).</para>
/// <para>A CDS that does not translate to the plan is an Error issue (designed modes) or an <see cref="ArgumentException"/> (supplied CDS), never
/// silently repaired. The epitope order is an input; no immunogenicity, cleavage or expression prediction is made.</para>
/// </remarks>
public static class MrnaConstructAssembler
{
    private const string DefaultLinker = "GGGGSGGGGS";
    private const string DefaultFivePrimeUtr = "BNT162b2_5UTR";
    private const string DefaultThreePrimeUtr = "BNT162b2_3UTR";
    private const string StandardResidues = "ACDEFGHIKLMNPQRSTVWY";
    private const int MaxSpacerSearch = 12;

    private static readonly string[] StopCodonSet = ["TAA", "TAG", "TGA"];

    #region Assemble

    /// <summary>Assembles the construct of <paramref name="epitopes"/> (R1-R13).</summary>
    /// <param name="epitopes">Planned epitopes in the order of the construct (one-letter, the 20 standard residues).</param>
    /// <param name="options">Options; null = defaults.</param>
    /// <exception cref="ArgumentNullException">Null epitope list.</exception>
    /// <exception cref="ArgumentException">Empty list, residue outside the 20, linker count other than N-1, unknown enzyme, invalid stop codons,
    /// a supplied CDS that is missing or does not translate to the plan, an invalid permutation of the orderer, or a coding sequence the joint design refuses.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Modified fraction outside [0, 1] or NaN, a junction k below 1, a non-positive GC window,
    /// <see cref="MrnaConstructOptions.AssessStability"/> with a coding sequence shorter than the 14-nt AUP_init window of <see cref="MrnaStability"/>.</exception>
    public static MrnaConstruct Assemble(IReadOnlyList<string> epitopes, MrnaConstructOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(epitopes);
        if (epitopes.Count == 0) throw new ArgumentException("At least one epitope is required.", nameof(epitopes));
        MrnaConstructOptions o = options ?? new MrnaConstructOptions();
        Settings s = ValidateOptions(o);

        int[] order = ResolveOrder(epitopes, o.Orderer);
        string[] used = order.Select(i => epitopes[i]).ToArray();
        IReadOnlyList<string> linkers = o.Linkers ?? Enumerable.Repeat(o.UniformLinker ?? DefaultLinker, used.Length - 1).ToArray();
        LinkedConstruct joined = MrnaLinkerLibrary.Join(used, linkers);
        PlannedProtein plan = BuildProtein(joined, o);

        List<RestrictionEnzyme> screened = s.Screened;
        string cdsBody = DesignOrValidateCds(plan.Protein, o, screened, out bool designed);
        string cds = cdsBody + string.Concat(s.Stops);

        string utr5 = Dna(s.FivePrime.Sequence, "FivePrimeUtr");
        string utr3 = Dna(s.ThreePrime.Sequence, "ThreePrimeUtr");
        string leader = LeaderFor(utr5, o.Cap);
        string tailDna = Dna(o.PolyATail ?? MrnaTailCap.BuildBnt162b2PolyATail(), "PolyATail");
        string tailRna = tailDna.Replace('T', 'U');
        string transcript = leader + utr5 + cds + utr3 + tailDna;
        string transcriptRna = transcript.Replace('T', 'U');
        MrnaLayout layout = BuildLayout(leader, utr5, cds, utr3, tailDna, plan, o, s.Stops.Count);

        var issues = new List<MrnaIssue>();
        RoundTripReport roundTrip = VerifyRoundTrip(cds, plan.Protein, plan.EpitopeSpans);
        issues.AddRange(roundTrip.Issues);

        List<ConstructSite> sites = FindSites(transcript, screened, layout, designed);
        issues.AddRange(sites.Select(h => SiteIssue(h, designed)));

        Template tpl = BuildTemplate(transcript, o);
        issues.AddRange(tpl.Issues);
        CapStartAnalysis cap = MrnaTailCap.AnalyzeTranscriptionStart(tpl.Sequence, o.Cap);
        issues.AddRange(cap.Issues.Where(i => i.Severity == IssueSeverity.Error));
        PolyATailReport tail = MrnaTailCap.AnalyzeTail(tailRna);
        issues.AddRange(tail.Issues.Where(i => i.Severity == IssueSeverity.Error));

        FivePrimeUtrReport utr = MrnaUtrDesign.AnalyzeFivePrimeUtr(leader + utr5, cds);
        issues.AddRange(utr.UpstreamAugs.Select(a => new MrnaIssue("UPSTREAM_AUG", IssueSeverity.Warning,
            $"AUG at 0-based position {a.Start} of leader + 5'UTR is upstream of the CDS start ({a.Kind}, frame {a.Frame})." )));

        GcReport gc = AnalyzeGc(cds, o.GcWindow, o.GcMin, o.GcMax);
        if (gc.Breach)
            issues.Add(new MrnaIssue("GC_OUT_OF_RANGE", IssueSeverity.Warning, string.Create(CultureInfo.InvariantCulture,
                $"CDS window GC {gc.MinWindowGc:0.####}..{gc.MaxWindowGc:0.####} leaves the bounds {o.GcMin:0.####}..{o.GcMax:0.####} (window {o.GcWindow} nt).")));

        // First of the two cubic folds: its argument checks (CDS of at least 14 nt) fail before the immunostimulation fold is spent.
        StabilityReport? stability = o.AssessStability
            ? MrnaStability.AssessStability(cds, leader + utr5, utr3 + tailDna, o.CodonTable ?? CodonOptimizer.Human)
            : null;

        ImmunostimReport immunostim = ProfileImmunostim(transcriptRna, new ImmunostimOptions(o.ModifiedUridineFraction, o.Cap is not null && o.Cap.CapType != CapType.None));
        IReadOnlyList<NucleosideModification> modifications = o.ModifiedNucleoside is { } kind
            ? MrnaModifiedNucleosides.Substitute(transcriptRna, kind, o.ModifiedUridineFraction)
            : Array.Empty<NucleosideModification>();

        IReadOnlyList<JunctionKmer> junctions = ScreenCore(joined, o.JunctionK, plan.Offset);

        return new MrnaConstruct(plan.Protein, order, plan.EpitopeSpans, plan.LinkerSpans, plan.StartMethionineAdded, cds, leader, transcriptRna, transcript, layout,
            tpl.Sequence, tpl.PolyAEnd, roundTrip, cap, tail, tpl.Assessment, utr, immunostim, gc, junctions, o.ModifiedUridineFraction, modifications, issues)
        {
            Sites = sites,
            Stability = stability,
        };
    }

    private sealed record Settings(IReadOnlyList<string> Stops, UtrElement FivePrime, UtrElement ThreePrime, List<RestrictionEnzyme> Screened);

    private static Settings ValidateOptions(MrnaConstructOptions options)
    {
        if (double.IsNaN(options.ModifiedUridineFraction) || options.ModifiedUridineFraction < 0.0 || options.ModifiedUridineFraction > 1.0)
            throw new ArgumentOutOfRangeException(nameof(options), options.ModifiedUridineFraction, "The modified fraction must lie in [0, 1].");
        ArgumentNullException.ThrowIfNull(options.JunctionK);
        foreach (int k in options.JunctionK)
            ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.GcWindow, 1);
        if (double.IsNaN(options.GcMin) || double.IsNaN(options.GcMax) || options.GcMin > options.GcMax)
            throw new ArgumentException("The GC bounds must be numbers with GcMin <= GcMax.", nameof(options));
        if (options.StopCodons is null || options.StopCodons.Count == 0)
            throw new ArgumentException("At least one stop codon is required.", nameof(options));
        List<string> stops = options.StopCodons.Select(NormalizeStop).ToList();
        UtrElement five = options.FivePrimeUtr ?? MrnaUtrDesign.Find(DefaultFivePrimeUtr)!;
        UtrElement three = options.ThreePrimeUtr ?? MrnaUtrDesign.Find(DefaultThreePrimeUtr)!;
        if (five.Part != UtrPart.FivePrime) throw new ArgumentException("FivePrimeUtr must be a 5'UTR element.", nameof(options));
        if (three.Part != UtrPart.ThreePrime) throw new ArgumentException("ThreePrimeUtr must be a 3'UTR element.", nameof(options));
        if (options.CodonMode == CodonMode.Supplied && string.IsNullOrEmpty(options.SuppliedCds))
            throw new ArgumentException("CodonMode.Supplied needs SuppliedCds.", nameof(options));
        if (options.SignalPeptide is { } sig && (sig.AminoAcids.Length == 0 || sig.AminoAcids.Any(c => !StandardResidues.Contains(c))))
            throw new ArgumentException("The signal peptide must consist of the 20 standard residues.", nameof(options));

        var screened = new List<RestrictionEnzyme>();
        foreach (string name in (options.ForbiddenEnzymes ?? []).Append(options.LinearizationEnzyme))
        {
            RestrictionEnzyme enzyme = RestrictionAnalyzer.GetEnzyme(name ?? throw new ArgumentException("Enzyme name is null.", nameof(options)))
                ?? throw new ArgumentException($"Unknown restriction enzyme '{name}'.", nameof(options));
            if (!screened.Any(e => e.Name == enzyme.Name)) screened.Add(enzyme);
        }

        return new Settings(stops, five, three, screened);
    }

    private static string NormalizeStop(string? codon)
    {
        string c = (codon ?? string.Empty).ToUpperInvariant().Replace('U', 'T');
        if (!StopCodonSet.Contains(c))
            throw new ArgumentException($"'{codon}' is not a stop codon (TAA, TAG or TGA).");
        return c;
    }

    private static int[] ResolveOrder(IReadOnlyList<string> epitopes, IEpitopeOrderer? orderer)
    {
        int n = epitopes.Count;
        if (orderer is null) return Enumerable.Range(0, n).ToArray();
        IReadOnlyList<int> p = orderer.Order(epitopes) ?? throw new ArgumentException("The orderer returned null.", nameof(orderer));
        if (p.Count != n || p.Distinct().Count() != n || p.Any(i => i < 0 || i >= n))
            throw new ArgumentException($"The orderer must return a permutation of 0..{n - 1}.", nameof(orderer));
        return p.ToArray();
    }

    private sealed record PlannedProtein(string Protein, int Offset, bool StartMethionineAdded, IReadOnlyList<(int Start, int End)> EpitopeSpans,
        IReadOnlyList<(int Start, int End)> LinkerSpans, (int Start, int End)? Signal, (int Start, int End)? Mitd);

    private static PlannedProtein BuildProtein(LinkedConstruct joined, MrnaConstructOptions o)
    {
        string protein;
        int offset;
        if (o.SignalPeptide is { } signal)
        {
            protein = MrnaSignal.Insert(joined.Sequence, signal, o.AddMitd).Protein;
            offset = signal.AminoAcids.Length;
        }
        else
        {
            protein = joined.Sequence + (o.AddMitd ? MrnaSignal.Mitd.AminoAcids : string.Empty);
            offset = 0;
        }

        bool added = protein[0] != 'M';
        if (added)
        {
            protein = "M" + protein;
            offset++;
        }

        (int, int) Shift((int Start, int End) span) => (span.Start + offset, span.End + offset);
        int signalStart = added ? 1 : 0;
        (int, int)? signalSpan = o.SignalPeptide is { } sp ? (signalStart, signalStart + sp.AminoAcids.Length) : null;
        (int, int)? mitd = o.AddMitd ? (protein.Length - MrnaSignal.Mitd.AminoAcids.Length, protein.Length) : null;
        return new PlannedProtein(protein, offset, added, joined.EpitopeSpans.Select(Shift).ToList(), joined.LinkerSpans.Select(Shift).ToList(), signalSpan, mitd);
    }

    private static string DesignOrValidateCds(string protein, MrnaConstructOptions o, List<RestrictionEnzyme> screened, out bool designed)
    {
        designed = o.CodonMode != CodonMode.Supplied;
        if (!designed) return ValidateSuppliedCds(o.SuppliedCds!, protein);

        CodonOptimizer.CodonUsageTable table = o.CodonTable ?? CodonOptimizer.Human;
        string[] sites = screened.Select(e => e.RecognitionSequence).Distinct(StringComparer.Ordinal).ToArray();
        if (o.CodonMode == CodonMode.JointStructure)
        {
            string rna = MrnaCodonStructure.Design(protein, table, o.JointLambda).Sequence;
            if (sites.Length > 0) rna = CodonOptimizer.RemoveRestrictionSites(rna, sites, table);
            return rna.Replace('U', 'T');
        }

        string seed = string.Concat(protein.Select(a => GeneticCode.Standard.GetCodonsForAminoAcid(a).First()));
        return CodonOptimizer.OptimizeSequence(seed, table, CodonOptimizer.OptimizationStrategy.BalancedOptimization,
            o.GcMin, o.GcMax, gcWindow: o.GcWindow, avoidSites: sites).OptimizedSequence.Replace('U', 'T');
    }

    private static string ValidateSuppliedCds(string supplied, string protein)
    {
        string body = Dna(supplied, "SuppliedCds");
        if (body.Length != 3 * protein.Length)
            throw new ArgumentException($"The supplied CDS has {body.Length} nt, the planned protein needs {3 * protein.Length} nt (stop codons are added by the assembler).");
        if (!body.StartsWith("ATG", StringComparison.Ordinal))
            throw new ArgumentException("The supplied CDS must start with ATG.");
        string translated = Translator.Translate(body).Sequence;
        if (!string.Equals(translated, protein, StringComparison.Ordinal))
        {
            int at = 0;
            while (at < protein.Length && at < translated.Length && translated[at] == protein[at]) at++;
            throw new ArgumentException($"The supplied CDS does not translate to the planned protein (first difference at residue {at}); it is never repaired.");
        }

        return body;
    }

    private static string LeaderFor(string utr5Dna, CapAnalogue? cap)
    {
        string required = (cap?.RequiredInitiator ?? string.Empty).ToUpperInvariant().Replace('U', 'T');
        if (required.Length == 0 || utr5Dna.StartsWith(required, StringComparison.Ordinal)) return string.Empty;
        if (required.Length == 2 && utr5Dna.StartsWith(required[1])) return required[..1];
        return required;
    }

    private static MrnaLayout BuildLayout(string leader, string utr5, string cds, string utr3, string tail, PlannedProtein plan, MrnaConstructOptions o, int stopCount)
    {
        int p = 0;
        (int, int) Next(int length)
        {
            var span = (p, p + length);
            p += length;
            return span;
        }

        var l = Next(leader.Length);
        var u5 = Next(utr5.Length);
        var c = Next(cds.Length);
        var u3 = Next(utr3.Length);
        var a = Next(tail.Length);
        (int, int) Nt((int Start, int End) span) => (c.Item1 + 3 * span.Start, c.Item1 + 3 * span.End);
        (int, int)? signal = plan.Signal is { } sg ? Nt(sg) : null;
        (int, int)? mitd = plan.Mitd is { } m && o.AddMitd ? Nt(m) : null;
        return new MrnaLayout(l, u5, c, u3, a, signal, plan.EpitopeSpans.Select(Nt).ToList(), plan.LinkerSpans.Select(Nt).ToList(), mitd, (c.Item2 - 3 * stopCount, c.Item2));
    }

    #endregion

    #region immunostimulation memo

    // MrnaImmunostim.Analyze folds the whole transcript (cubic in its length, minutes for a 4 000 nt spike mRNA) and is a pure function of its inputs;
    // repeated assemblies of the same transcript (screens that change only an option) reuse the report instead of folding again.
    private const int ImmunostimMemoCapacity = 8;
    private static readonly Lock ImmunostimLock = new();
    private static readonly Dictionary<(string Rna, double Fraction, bool Capped), ImmunostimReport> ImmunostimMemo = new();
    private static readonly Queue<(string Rna, double Fraction, bool Capped)> ImmunostimMemoOrder = new();

    private static ImmunostimReport ProfileImmunostim(string transcriptRna, ImmunostimOptions options)
    {
        var key = (transcriptRna, options.ModifiedUridineFraction, options.IsCapped);
        lock (ImmunostimLock)
        {
            if (ImmunostimMemo.TryGetValue(key, out ImmunostimReport? known)) return known;
        }

        ImmunostimReport report = MrnaImmunostim.Analyze(transcriptRna, options);
        lock (ImmunostimLock)
        {
            if (ImmunostimMemo.TryAdd(key, report))
            {
                ImmunostimMemoOrder.Enqueue(key);
                if (ImmunostimMemoOrder.Count > ImmunostimMemoCapacity) ImmunostimMemo.Remove(ImmunostimMemoOrder.Dequeue());
            }
        }

        return report;
    }

    #endregion

    #region sites, template, linearisation

    private static List<ConstructSite> FindSites(string transcript, List<RestrictionEnzyme> enzymes, MrnaLayout layout, bool designed)
    {
        var elements = new (string Name, (int Start, int End) Span)[]
        {
            ("leader", layout.Leader), ("5'UTR", layout.FivePrimeUtr), (designed ? "designed CDS" : "supplied CDS", layout.Cds),
            ("3'UTR", layout.ThreePrimeUtr), ("poly(A) tail", layout.PolyA),
        };
        var hits = new List<ConstructSite>();
        foreach (RestrictionEnzyme enzyme in enzymes)
        {
            foreach (int position in SiteWindows(transcript, enzyme))
            {
                var el = elements.First(e => position >= e.Span.Start && position < e.Span.End);
                hits.Add(new ConstructSite(enzyme.Name, el.Name, position - el.Span.Start, position));
            }
        }

        return hits.OrderBy(h => h.TranscriptPosition).ThenBy(h => h.Enzyme, StringComparer.Ordinal).ToList();
    }

    /// <summary>Recognition windows of one enzyme on a linear molecule, counted as Biopython <c>search</c> does (both strands, a window once).</summary>
    private static IEnumerable<int> SiteWindows(string dna, RestrictionEnzyme enzyme)
    {
        var records = RestrictionAnalyzer.FindSites(dna, enzyme.Name, MoleculeTopology.Linear).ToList();
        HashSet<int> forward = RestrictionAnalyzer.FindSites(dna, enzyme.Name, MoleculeTopology.Circular)
            .Where(r => r.IsForwardStrand).Select(r => r.Position).ToHashSet();
        return records.Where(r => r.IsForwardStrand || !forward.Contains(r.Position)).Select(r => r.Position).Distinct().Order().ToList();
    }

    private static MrnaIssue SiteIssue(ConstructSite hit, bool designed)
    {
        bool recodable = designed && hit.Element == "designed CDS";
        string code = recodable ? "SITE_IN_DESIGNED_CDS" : "SITE_IN_FIXED_ELEMENT";
        string why = recodable ? "no synonymous substitution removes it" : "a fixed element cannot be recoded";
        return new MrnaIssue(code, IssueSeverity.Error, string.Create(CultureInfo.InvariantCulture,
            $"{hit.Enzyme} site in the {hit.Element} at 0-based position {hit.Position} ({why})."));
    }

    private sealed record Template(string Sequence, int PolyAEnd, LinearizationAssessment Assessment, List<MrnaIssue> Issues);

    private static Template BuildTemplate(string transcript, MrnaConstructOptions options)
    {
        RestrictionEnzyme enzyme = RestrictionAnalyzer.GetEnzyme(options.LinearizationEnzyme)!;
        string site = enzyme.RecognitionSequence.ToUpperInvariant();
        if (site.Any(c => "ACGT".IndexOf(c) < 0))
            throw new ArgumentException($"The recognition sequence of {enzyme.Name} has ambiguity codes; it cannot be placed after the poly(A).", nameof(options));
        string spacerPreference = (options.LinearizationSpacer ?? string.Empty).ToUpperInvariant().Replace('U', 'T');
        if (spacerPreference.Any(c => "ACGT".IndexOf(c) < 0))
            throw new ArgumentException("The linearisation spacer must consist of A, C, G, T.", nameof(options));

        bool typeIis = enzyme.CutPositionForward < 0 || enzyme.CutPositionForward > enzyme.RecognitionSequence.Length
            || enzyme.CutPositionReverse < 0 || enzyme.CutPositionReverse > enzyme.RecognitionSequence.Length;
        string placed = typeIis ? DnaSequence.GetReverseComplementString(site) : site;
        int polyAEnd = MrnaTailCap.T7Promoter.Length + transcript.Length;
        char filler = spacerPreference.FirstOrDefault(c => c != 'A', 'C');

        IEnumerable<string> candidates = typeIis
            ? new[] { spacerPreference }.Concat(Enumerable.Range(0, MaxSpacerSearch + 1).Select(n => new string(filler, n))).Distinct(StringComparer.Ordinal)
            : new[] { string.Empty };

        (string Sequence, LinearizationAssessment Assessment)? best = null;
        foreach (string spacer in candidates)
        {
            string tpl = MrnaTailCap.T7Promoter + transcript + spacer + placed;
            LinearizationAssessment a = MrnaIvtTemplate.AssessLinearization(tpl, polyAEnd, enzyme.Name, circular: false);
            if (best is null) best = (tpl, a);
            if (a.Status == LinearizationStatus.Eligible && a.ExtraBases == 0) { best = (tpl, a); break; }
            if (a.Status == LinearizationStatus.Eligible && best.Value.Assessment.Status != LinearizationStatus.Eligible) best = (tpl, a);
            else if (a.Status == LinearizationStatus.Eligible && a.ExtraBases < best.Value.Assessment.ExtraBases) best = (tpl, a);
        }

        var issues = new List<MrnaIssue>();
        var (sequence, assessment) = best!.Value;
        if (assessment.Status != LinearizationStatus.Eligible)
            issues.Add(new MrnaIssue("LINEARIZATION_NOT_ELIGIBLE", IssueSeverity.Error,
                $"{enzyme.Name}: {assessment.Status} ({assessment.SiteCount} site(s)); the terminal site must be unique and cut at the poly(A) end."));
        else if (assessment.ExtraBases is > 0)
            issues.Add(new MrnaIssue("LINEARIZATION_EXTRA_BASES", IssueSeverity.Warning, string.Create(CultureInfo.InvariantCulture,
                $"{enzyme.Name}: the run-off transcript ends {assessment.ExtraBases} nt past the poly(A) tail.")));
        if (CountOf(sequence, MrnaTailCap.T7Promoter) != 1 || CountOf(sequence, DnaSequence.GetReverseComplementString(MrnaTailCap.T7Promoter)) != 0)
            issues.Add(new MrnaIssue("T7_PROMOTER_COUNT", IssueSeverity.Error, "The T7 core must occur exactly once on the forward strand and nowhere on the reverse strand of the template."));
        return new Template(sequence, polyAEnd, assessment, issues);
    }

    private static int CountOf(string text, string pattern)
    {
        int n = 0;
        for (int i = text.IndexOf(pattern, StringComparison.Ordinal); i >= 0; i = text.IndexOf(pattern, i + 1, StringComparison.Ordinal)) n++;
        return n;
    }

    #endregion

    #region VerifyRoundTrip

    /// <summary>
    /// Translates <paramref name="cds"/> and compares it with the planned protein (R4, R7): ATG start, multiple of three, a terminal run of stop codons,
    /// no stop before that run, protein equal to the plan. Failures are Error issues (<c>NOT_MULTIPLE_OF_THREE</c>, <c>NO_START_ATG</c>,
    /// <c>INTERNAL_STOP</c>, <c>NO_TERMINAL_STOP</c>, <c>PROTEIN_MISMATCH</c>); nothing is repaired.
    /// </summary>
    /// <param name="cds">Coding sequence including its stop codons (DNA or RNA).</param>
    /// <param name="plannedProtein">The planned protein without stop.</param>
    /// <param name="epitopeSpans">Optional epitope spans in the protein (0-based, end-exclusive); the report lists the translated pieces.</param>
    /// <exception cref="ArgumentNullException">Null argument.</exception>
    /// <exception cref="ArgumentException">Character outside ACGTU, or a span outside the planned protein.</exception>
    public static RoundTripReport VerifyRoundTrip(string cds, string plannedProtein, IReadOnlyList<(int Start, int End)>? epitopeSpans = null)
    {
        ArgumentNullException.ThrowIfNull(cds);
        ArgumentNullException.ThrowIfNull(plannedProtein);
        foreach (var (start, end) in epitopeSpans ?? [])
            if (start < 0 || end < start || end > plannedProtein.Length)
                throw new ArgumentException($"Span [{start}, {end}) lies outside the planned protein of {plannedProtein.Length} residues.", nameof(epitopeSpans));

        string c = Dna(cds, nameof(cds));
        bool frameOk = c.Length % 3 == 0;
        string coding = c[..(c.Length / 3 * 3)];
        string toStop = Translator.Translate(coding, toFirstStop: true).Sequence;
        string full = Translator.Translate(coding).Sequence;
        int codons = coding.Length / 3;
        int run = 0;
        while (run < codons && full[codons - 1 - run] == '*') run++;
        int? internalStop = null;
        for (int i = 0; i < codons - run && internalStop is null; i++)
            if (full[i] == '*') internalStop = i;
        bool startsWithAtg = c.StartsWith("ATG", StringComparison.Ordinal);
        bool matches = string.Equals(toStop, plannedProtein, StringComparison.Ordinal);

        var issues = new List<MrnaIssue>();
        if (!frameOk) issues.Add(new MrnaIssue("NOT_MULTIPLE_OF_THREE", IssueSeverity.Error, $"CDS length {c.Length} is not a multiple of three."));
        if (!startsWithAtg) issues.Add(new MrnaIssue("NO_START_ATG", IssueSeverity.Error, "The CDS does not start with ATG."));
        if (internalStop is int at) issues.Add(new MrnaIssue("INTERNAL_STOP", IssueSeverity.Error, $"In-frame stop codon at codon index {at} before the terminal stop run."));
        if (run == 0) issues.Add(new MrnaIssue("NO_TERMINAL_STOP", IssueSeverity.Error, "The CDS does not end with a stop codon."));
        if (!matches) issues.Add(new MrnaIssue("PROTEIN_MISMATCH", IssueSeverity.Error, $"The translation '{Abbreviate(toStop)}' differs from the planned protein '{Abbreviate(plannedProtein)}'."));

        List<string> recovered = (epitopeSpans ?? []).Select(sp =>
        {
            int from = Math.Min(sp.Start, toStop.Length);
            int to = Math.Min(sp.End, toStop.Length);
            return toStop[from..to];
        }).ToList();
        return new RoundTripReport(toStop, full, matches, startsWithAtg, run, internalStop, frameOk, recovered, issues);
    }

    private static string Abbreviate(string protein) => protein.Length <= 40 ? protein : protein[..37] + "...";

    #endregion

    #region ScreenJunctions

    /// <summary>
    /// Junction neo-epitope screen (R9, report only): for each of the N-1 junctions and each k, the k-mers of <c>e_i + L_i + e_{i+1}</c> that span a junction
    /// (<see cref="MrnaLinkerLibrary.GetJunctionKmers"/>), flagged when the peptide also occurs inside a planned epitope. <c>Start</c> is in payload
    /// coordinates (0 = first residue of the first epitope).
    /// </summary>
    /// <param name="epitopes">Planned epitopes.</param>
    /// <param name="linkers">The N-1 linkers ("None" or "" = no spacer).</param>
    /// <param name="ks">Window sizes (each at least 1).</param>
    /// <exception cref="ArgumentNullException">Null argument.</exception>
    /// <exception cref="ArgumentException">Empty list, invalid residue, wrong linker count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A k below 1.</exception>
    public static IReadOnlyList<JunctionKmer> ScreenJunctions(IReadOnlyList<string> epitopes, IReadOnlyList<string> linkers, IEnumerable<int> ks)
    {
        ArgumentNullException.ThrowIfNull(epitopes);
        ArgumentNullException.ThrowIfNull(linkers);
        ArgumentNullException.ThrowIfNull(ks);
        List<int> kList = ks.Distinct().ToList();
        foreach (int k in kList) ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        return ScreenCore(MrnaLinkerLibrary.Join(epitopes, linkers), kList, 0);
    }

    private static IReadOnlyList<JunctionKmer> ScreenCore(LinkedConstruct joined, IEnumerable<int> ks, int offset)
    {
        string payload = joined.Sequence;
        string[] eps = joined.EpitopeSpans.Select(sp => payload[sp.Start..sp.End]).ToArray();
        string[] links = joined.LinkerSpans.Select(sp => payload[sp.Start..sp.End]).ToArray();
        var result = new List<JunctionKmer>();
        foreach (int k in ks.Distinct())
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
            for (int j = 0; j < links.Length; j++)
                foreach (var (start, length, peptide) in MrnaLinkerLibrary.GetJunctionKmers(eps[j], links[j], eps[j + 1], k))
                    result.Add(new JunctionKmer(j, offset + joined.EpitopeSpans[j].Start + start, length, peptide, eps.Any(e => e.Contains(peptide, StringComparison.Ordinal))));
        }

        return result.OrderBy(w => w.Junction).ThenBy(w => w.K).ThenBy(w => w.Start).ToList();
    }

    #endregion

    #region AnalyzeGc

    /// <summary>
    /// GC report (R11): global GC, minimum and maximum GC of the sliding windows of <paramref name="window"/> nucleotides (a window of at least the CDS
    /// length is the whole CDS), and a breach flag when a window leaves [<paramref name="min"/>, <paramref name="max"/>] (inclusive bounds).
    /// </summary>
    /// <exception cref="ArgumentNullException">Null CDS.</exception>
    /// <exception cref="ArgumentException">Empty CDS, character outside ACGTU, NaN bound or min above max.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Window below 1.</exception>
    public static GcReport AnalyzeGc(string cds, int window, double min, double max)
    {
        ArgumentNullException.ThrowIfNull(cds);
        if (cds.Length == 0) throw new ArgumentException("The CDS must not be empty.", nameof(cds));
        ArgumentOutOfRangeException.ThrowIfLessThan(window, 1);
        if (double.IsNaN(min) || double.IsNaN(max) || min > max) throw new ArgumentException("The bounds must be numbers with min <= max.", nameof(min));
        string c = Dna(cds, nameof(cds));
        int w = Math.Min(window, c.Length);
        double lo = double.PositiveInfinity, hi = double.NegativeInfinity;
        foreach (GcContentPoint point in GcSkewCalculator.CalculateWindowedGcContent(c, w, 1, fraction: true))
        {
            lo = Math.Min(lo, point.GcContent);
            hi = Math.Max(hi, point.GcContent);
        }

        return new GcReport(c.AsSpan().CalculateGcFraction(), lo, hi, lo < min || hi > max);
    }

    #endregion

    // ASCII-only case folding (as MrnaLinkerLibrary): ToUpperInvariant would map U+017F (long s) to 'S', and the message would then quote a character the caller never wrote.
    private static string Dna(string sequence, string paramName)
    {
        var folded = new System.Text.StringBuilder(sequence.Length);
        foreach (char c in sequence)
        {
            char u = c is >= 'a' and <= 'z' ? (char)(c - 32) : c;
            if (u == 'U') u = 'T';
            if (u is not ('A' or 'C' or 'G' or 'T'))
                throw new ArgumentException($"Character '{c}' is not A, C, G, T or U.", paramName);
            folded.Append(u);
        }

        return folded.ToString();
    }
}
