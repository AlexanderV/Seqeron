using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA construct assembly tools (MRNA-ASSEMBLE-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaConstructAssembler

    private static SpanDto ToSpan((int Start, int End) s) => new(s.Start, s.End);

    private static MrnaJunctionKmerDto ToDto(JunctionKmer j) => new(j.Junction, j.Start, j.K, j.Peptide, j.InPlannedEpitope);

    private static MrnaRoundTripResult ToDto(RoundTripReport r) => new(
        r.TranslatedToStop, r.TranslatedFull, r.Matches, r.StartsWithAtg, r.StopCodonCount, r.InternalStopIndex, r.FrameOk,
        r.RecoveredEpitopes, r.Issues.Select(ToDto).ToList(), r.IsValid);

    private static MrnaGcResult ToDto(GcReport g) => new(g.GlobalGc, g.MinWindowGc, g.MaxWindowGc, g.Breach);

    private static SpanDto? ToSpan((int Start, int End)? s) => s is { } v ? new SpanDto(v.Start, v.End) : null;

    private static CapAnalogue? ResolveConstructCap(string? cap, string? firstNucleotide, bool with2OMe) => (cap ?? "bnt162b2").Trim().ToLowerInvariant() switch
    {
        "none" => null,
        "arca" => MrnaTailCap.Arca,
        "cleancap_ag" => MrnaTailCap.CleanCapAG,
        "cleancap_ag_3ome" => MrnaTailCap.CleanCapAG3OMe,
        "bnt162b2" or "" => MrnaTailCap.Bnt162b2Analogue,
        "trinucleotide" => MrnaTailCap.Trinucleotide(
            string.IsNullOrWhiteSpace(firstNucleotide) || firstNucleotide.Trim().Length != 1
                ? throw new System.ArgumentException("first_nucleotide (one of A, C, G, T, U) is required for a trinucleotide.", nameof(firstNucleotide))
                : firstNucleotide.Trim()[0],
            with2OMe),
        _ => throw new System.ArgumentException($"Unknown cap '{cap}'. Expected: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide.", nameof(cap)),
    };

    private static SignalElement? ResolveConstructSignal(string? signal)
    {
        if (string.IsNullOrWhiteSpace(signal) || string.Equals(signal.Trim(), "none", StringComparison.OrdinalIgnoreCase)) return null;
        return MrnaSignal.SignalPeptides.FirstOrDefault(s => string.Equals(s.Name, signal.Trim(), StringComparison.OrdinalIgnoreCase))
            ?? throw new System.ArgumentException($"Unknown signal peptide '{signal}'. Expected: none | tPA | IgKappa | SEC.", nameof(signal));
    }

    private static UtrElement? ResolveConstructUtr(string? id, string? sequence, UtrPart part, string idParam)
    {
        if (!string.IsNullOrWhiteSpace(id) && !string.IsNullOrWhiteSpace(sequence))
            throw new System.ArgumentException("Provide the UTR either by library id or by sequence, not both.", idParam);
        if (!string.IsNullOrWhiteSpace(sequence))
            return new UtrElement("custom", part, sequence.Trim(), "caller-supplied sequence", Array.Empty<UtrSegment>());
        if (string.IsNullOrWhiteSpace(id)) return null;
        UtrElement e = MrnaUtrDesign.Find(id.Trim())
            ?? throw new System.ArgumentException($"Unknown UTR element '{id}'. Expected one of: {string.Join(", ", MrnaUtrDesign.Library.Select(x => x.Id))}.", idParam);
        if (e.Part != part)
            throw new System.ArgumentException($"UTR element '{id}' is a {e.Part} element.", idParam);
        return e;
    }

    private static CodonMode ResolveConstructCodonMode(string? mode) => (mode ?? "optimizer").Trim().ToLowerInvariant() switch
    {
        "optimizer" or "" => CodonMode.Optimizer,
        "joint_structure" => CodonMode.JointStructure,
        "supplied" => CodonMode.Supplied,
        _ => throw new System.ArgumentException($"Unknown codon_mode '{mode}'. Expected: optimizer | joint_structure | supplied.", nameof(mode)),
    };

    private static ModifiedNucleoside? ResolveConstructNucleoside(string? name)
    {
        if (string.IsNullOrWhiteSpace(name) || string.Equals(name.Trim(), "none", StringComparison.OrdinalIgnoreCase)) return null;
        if (!Enum.TryParse<ModifiedNucleoside>(name.Trim(), ignoreCase: true, out var parsed) || !Enum.IsDefined(parsed))
            throw new System.ArgumentException($"Unknown modified nucleoside '{name}'. Expected: none | {string.Join(" | ", Enum.GetNames<ModifiedNucleoside>())}.", nameof(name));
        return parsed;
    }

    [McpServerTool(Name = "mrna_construct_assemble", Title = "MolTools — Assemble a Full mRNA Construct From Planned Epitopes", ReadOnly = true), Description("Assembles the complete mRNA of a polyepitope (string-of-beads) construct: cap analogue + leader + 5'UTR + [signal peptide] + epitope string joined by linkers [+ MITD] + stop codon(s) + 3'UTR + poly(A) tail (rules R1-R13 of MRNA-ASSEMBLE-001; BNT162b2 element table of WHO INN 11889 reproduced exactly, Nature 2026 Methods architecture, Schubert & Kohlbacher 2016 junctions). The assembler only composes the validated units: linker/signal/MITD protein, codons (CodonOptimizer with the forbidden sites designed away, joint codon/structure design, or a supplied CDS validated against the plan and never repaired), the leader nucleotide required by the cap initiator, the T7 IVT template with a unique scarless type IIS linearisation site, round-trip translation check (ATG start, no stop before the terminal stop run, protein equal to the plan), restriction-site screen of the transcript (a site in a fixed element or supplied CDS is an Error issue naming element and 0-based position), uORF/Kozak analysis, GC window report (Warning only), junction neo-epitope windows (report only), cap/tail/linearisation reports and the innate-immune-sensing profile with the modified-nucleoside fraction. The epitope order is an input (never reordered). No immunogenicity, cleavage or expression prediction. Large outputs: the full transcript, template and CDS are returned inline. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaConstructResult mrna_construct_assemble(
        [Description("Planned epitopes in construct order (non-empty, the 20 standard amino acids; lower case accepted).")] string[] epitopes,
        [Description("One linker per junction (N-1 entries); 'None' or '' = no spacer. Omit to use uniform_linker (default (GGGGS)2 = GGGGSGGGGS).")] string[]? linkers = null,
        [Description("The same linker at every junction ('None' or '' = no spacer). Omit when linkers is given. Default GGGGSGGGGS.")] string? uniform_linker = null,
        [Description("Signal peptide in front of the epitopes: none | tPA | IgKappa | SEC (default none; a start Met is then added when the first epitope does not start with M).")] string? signal_peptide = null,
        [Description("Append the MHC class I trafficking domain (MITD) behind the epitopes (default true).")] bool add_mitd = true,
        [Description("5'UTR library id (e.g. BNT162b2_5UTR, mRNA-1273_5UTR, HBA1_5UTR; default BNT162b2_5UTR). Mutually exclusive with five_prime_utr_sequence.")] string? five_prime_utr = null,
        [Description("Custom 5'UTR sequence (A/C/G/T/U). Mutually exclusive with five_prime_utr.")] string? five_prime_utr_sequence = null,
        [Description("3'UTR library id (e.g. BNT162b2_3UTR, HBA1_3UTR; default BNT162b2_3UTR). Mutually exclusive with three_prime_utr_sequence.")] string? three_prime_utr = null,
        [Description("Custom 3'UTR sequence (A/C/G/T/U). Mutually exclusive with three_prime_utr.")] string? three_prime_utr_sequence = null,
        [Description("Cap analogue: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide (default bnt162b2, initiator AG). Fixes the leader nucleotide(s) in front of the 5'UTR.")] string cap = "bnt162b2",
        [Description("First nucleotide N (A, C, G, T/U) of a trinucleotide m7GpppN(m)pG; required when cap = trinucleotide.")] string? first_nucleotide = null,
        [Description("Trinucleotide with a 2'-O-methylated first nucleotide (Cap1; default true).")] bool with_2ome = true,
        [Description("Poly(A) tail in RNA/DNA spelling (default the BNT162b2 tail A30-GCAUAUGACU-A70, 110 nt).")] string? poly_a_tail = null,
        [Description("Terminal stop codons, each TAA, TAG or TGA (default [\"TGA\"]; BNT162b2 uses [\"TGA\",\"TGA\"]).")] string[]? stop_codons = null,
        [Description("Source of the codons: optimizer (default) | joint_structure (LinearDesign class, coding region at most 4000 nt) | supplied.")] string codon_mode = "optimizer",
        [Description("Coding sequence WITHOUT stop codons for codon_mode = supplied; it must start with ATG and translate to the planned protein exactly.")] string? supplied_cds = null,
        [Description("Host codon usage of the designed modes: EColiK12 | Yeast | Human (default Human).")] string target_organism = "Human",
        [Description("Weight lambda of the codon-adaptation term of codon_mode = joint_structure (default 0).")] double joint_lambda = 0.0,
        [Description("Cloning enzymes whose recognition sites must not occur in the transcript (REBASE names, e.g. EcoRI, BsaI).")] string[]? forbidden_enzymes = null,
        [Description("Linearisation enzyme of the IVT template (default BspQI; a unique site after the poly(A) is placed so that the run-off ends at the tail).")] string linearization_enzyme = "BspQI",
        [Description("Preferred spacer between the poly(A) and the reverse linearisation site (default C; non-A).")] string linearization_spacer = "C",
        [Description("Fraction f in [0, 1] of modified nucleosides, recorded and passed to the immunostimulation profile (default 0).")] double modified_uridine_fraction = 0.0,
        [Description("Modified nucleoside whose positions are listed: none | Pseudouridine | N1MethylPseudouridine | FiveMethylcytidine | FiveMethoxyuridine (default none).")] string modified_nucleoside = "none",
        [Description("k of the junction neo-epitope windows (each >= 1; default [9]).")] int[]? junction_k = null,
        [Description("GC window in nucleotides (default 50).")] int gc_window = 50,
        [Description("Lower GC bound of every window (default 0.30).")] double gc_min = 0.30,
        [Description("Upper GC bound of every window (default 0.70).")] double gc_max = 0.70)
    {
        if (epitopes is null || epitopes.Length == 0)
            throw new System.ArgumentException("Epitopes cannot be null or empty.", nameof(epitopes));
        if (linkers is not null && uniform_linker is not null)
            throw new System.ArgumentException("Provide at most one of linkers or uniform_linker.", nameof(linkers));

        var options = new MrnaConstructOptions
        {
            Linkers = linkers,
            UniformLinker = uniform_linker,
            SignalPeptide = ResolveConstructSignal(signal_peptide),
            AddMitd = add_mitd,
            FivePrimeUtr = ResolveConstructUtr(five_prime_utr, five_prime_utr_sequence, UtrPart.FivePrime, nameof(five_prime_utr)),
            ThreePrimeUtr = ResolveConstructUtr(three_prime_utr, three_prime_utr_sequence, UtrPart.ThreePrime, nameof(three_prime_utr)),
            Cap = ResolveConstructCap(cap, first_nucleotide, with_2ome),
            PolyATail = poly_a_tail,
            StopCodons = stop_codons is { Length: > 0 } ? stop_codons : new[] { "TGA" },
            CodonMode = ResolveConstructCodonMode(codon_mode),
            SuppliedCds = supplied_cds,
            CodonTable = ResolveCodonUsageTable(new CodonUsageTableInput(Preset: target_organism)),
            JointLambda = joint_lambda,
            ForbiddenEnzymes = forbidden_enzymes ?? Array.Empty<string>(),
            LinearizationEnzyme = linearization_enzyme,
            LinearizationSpacer = linearization_spacer ?? "C",
            ModifiedUridineFraction = modified_uridine_fraction,
            ModifiedNucleoside = ResolveConstructNucleoside(modified_nucleoside),
            JunctionK = junction_k is { Length: > 0 } ? junction_k : new[] { 9 },
            GcWindow = gc_window,
            GcMin = gc_min,
            GcMax = gc_max,
        };

        MrnaConstruct c = MrnaConstructAssembler.Assemble(epitopes, options);
        MrnaLayout l = c.Layout;
        return new MrnaConstructResult(
            c.PlannedProtein,
            c.UsedOrder,
            c.EpitopeSpans.Select(ToSpan).ToList(),
            c.LinkerSpans.Select(ToSpan).ToList(),
            c.StartMethionineAdded,
            c.Cds,
            c.Leader,
            c.TranscriptRna,
            c.TranscriptDna,
            new MrnaConstructLayoutDto(ToSpan(l.Leader), ToSpan(l.FivePrimeUtr), ToSpan(l.Cds), ToSpan(l.ThreePrimeUtr), ToSpan(l.PolyA),
                ToSpan(l.Signal), l.Epitopes.Select(ToSpan).ToList(), l.Linkers.Select(ToSpan).ToList(), ToSpan(l.Mitd), ToSpan(l.Stops)),
            c.Template,
            c.PolyAEndInTemplate,
            ToDto(c.RoundTrip),
            new CapStartResult(c.Cap.PromoterIndex, c.Cap.Initiator, c.Cap.RequiredInitiator, c.Cap.CapType.ToString(), c.Cap.IsCompatible, c.Cap.Issues.Select(ToDto).ToList()),
            new PolyAAnalysisResult(c.Tail.Length, c.Tail.ARuns, c.Tail.LongestARun,
                c.Tail.NonAElements.Select(e => new PolyAElementDto(e.Start, e.Length, e.Sequence)).ToList(), c.Tail.HasOpenThreePrimeEnd, c.Tail.Issues.Select(ToDto).ToList()),
            ToDto(c.Linearization),
            new FivePrimeUtrResult(c.FivePrimeUtr.Utr, ToDto(c.FivePrimeUtr.Kozak),
                c.FivePrimeUtr.UpstreamAugs.Select(a => new UpstreamAugDto(a.Start, a.Frame, a.StopEnd, a.Kind.ToString(), ToDto(a.Context))).ToList(),
                new FivePrimeStructureDto(c.FivePrimeUtr.Structure.MfeUtr, c.FivePrimeUtr.Structure.DotBracketUtr, c.FivePrimeUtr.Structure.MfeWithCdsHead,
                    c.FivePrimeUtr.Structure.DotBracketWithCdsHead, c.FivePrimeUtr.Structure.CdsHeadLength, c.FivePrimeUtr.Structure.Risk.ToString())),
            ToImmunostimResult(c.Immunostim),
            ToDto(c.Gc),
            c.Junctions.Select(ToDto).ToList(),
            c.ModifiedUridineFraction,
            c.Modifications.Select(m => new MrnaModificationDto(m.Position, m.Nucleoside.ToString())).ToList(),
            c.Sites.Select(s => new MrnaConstructSiteDto(s.Enzyme, s.Element, s.Position, s.TranscriptPosition)).ToList(),
            c.Issues.Select(ToDto).ToList(),
            c.IsValid);
    }

    [McpServerTool(Name = "mrna_construct_verify_round_trip", Title = "MolTools — Round-Trip Translation Check of a CDS", ReadOnly = true), Description("Translates a coding sequence (DNA or RNA, including its stop codons) and compares it with the planned protein (MRNA-ASSEMBLE-001 rules R4, R7; reference implementation Biopython 1.89 translate): ATG start (a TTG/CTG start is refused although Biopython accepts it), length a multiple of three, a terminal run of stop codons (the two tandem stops TGATGA of BNT162b2 are one valid run), no stop before that run, translation equal to the plan. Failures are Error issues NOT_MULTIPLE_OF_THREE, NO_START_ATG, INTERNAL_STOP (codon index), NO_TERMINAL_STOP, PROTEIN_MISMATCH; nothing is repaired. Optional epitope spans cut the translation into the recovered epitopes. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaRoundTripResult mrna_construct_verify_round_trip(
        [Description("Coding sequence including the stop codon(s), A/C/G/T/U, any case.")] string cds,
        [Description("Planned protein without stop (one-letter).")] string planned_protein,
        [Description("Optional epitope spans in the protein (0-based, end-exclusive) from which the recovered epitopes are cut.")] SpanDto[]? epitope_spans = null)
    {
        RequireNotEmpty(cds, nameof(cds), "CDS");
        RequireNotEmpty(planned_protein, nameof(planned_protein), "Planned protein");
        return ToDto(MrnaConstructAssembler.VerifyRoundTrip(cds, planned_protein, epitope_spans?.Select(s => (s.Start, s.End)).ToList()));
    }

    [McpServerTool(Name = "mrna_construct_junction_screen", Title = "MolTools — Junction Neo-Epitope Screen of an Epitope String", ReadOnly = true), Description("For each of the N-1 junctions of a string-of-beads construct and each k, lists the k-mers of epitope_i + linker_i + epitope_(i+1) that span a junction (Schubert & Kohlbacher 2016, Genome Med 8:9; count = max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1), spacer length 0 legal) and flags those that also occur inside a planned epitope (MRNA-ASSEMBLE-001 rule R9). Report only: no binding prediction is made. Start is 0-based in the payload (first residue of the first epitope = 0). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaJunctionScreenResult mrna_construct_junction_screen(
        [Description("Planned epitopes in construct order (non-empty, the 20 standard amino acids).")] string[] epitopes,
        [Description("One linker per junction (N-1 entries); 'None' or '' = no spacer. Omit to use uniform_linker.")] string[]? linkers = null,
        [Description("The same linker at every junction ('None' or '' = no spacer). Omit when linkers is given. Default GGGGSGGGGS.")] string? uniform_linker = null,
        [Description("Window sizes k (each >= 1; default [9]).")] int[]? k = null)
    {
        if (epitopes is null || epitopes.Length == 0)
            throw new System.ArgumentException("Epitopes cannot be null or empty.", nameof(epitopes));
        if (linkers is not null && uniform_linker is not null)
            throw new System.ArgumentException("Provide at most one of linkers or uniform_linker.", nameof(linkers));
        IReadOnlyList<string> use = linkers ?? Enumerable.Repeat(uniform_linker ?? "GGGGSGGGGS", epitopes.Length - 1).ToArray();
        var windows = MrnaConstructAssembler.ScreenJunctions(epitopes, use, k is { Length: > 0 } ? k : new[] { 9 }).Select(ToDto).ToList();
        return new MrnaJunctionScreenResult(windows, windows.Count, windows.Count(w => w.InPlannedEpitope));
    }

    [McpServerTool(Name = "mrna_construct_gc_report", Title = "MolTools — GC Report of a Coding Sequence", ReadOnly = true), Description("Global GC and the minimum / maximum GC of every sliding window of a coding sequence, with a breach flag against caller bounds (inclusive; a window at least as long as the sequence is the whole sequence). Report only, never a rewrite (MRNA-ASSEMBLE-001 rule R11; the default window 50 nt and bounds 0.30-0.70 are assumptions that enclose the published BNT162b2 CDS, 0.38-0.66). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MrnaGcResult mrna_construct_gc_report(
        [Description("Coding sequence, A/C/G/T/U, any case.")] string cds,
        [Description("Window in nucleotides (>= 1; default 50).")] int window = 50,
        [Description("Lower GC bound (default 0.30).")] double min = 0.30,
        [Description("Upper GC bound (default 0.70).")] double max = 0.70)
    {
        RequireNotEmpty(cds, nameof(cds), "CDS");
        if (window < 1)
            throw new System.ArgumentException("window must be at least 1.", nameof(window));
        return ToDto(MrnaConstructAssembler.AnalyzeGc(cds, window, min, max));
    }

    #endregion
}
