using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA construct design tools (MRNA-TAIL-CAP-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaTailCap

    private static MrnaIssueDto ToDto(MrnaIssue i) => new(i.Code, i.Severity.ToString(), i.Message);

    [McpServerTool(Name = "mrna_cap_start_check", Title = "MolTools — IVT Template Start / Cap Analogue Compatibility", ReadOnly = true), Description("Checks that the transcription start of an in-vitro-transcription template (coding strand) provides the initiator a co-transcriptional cap analogue requires: finds the T7 class III promoter TAATACGACTCACTATA (first occurrence defines +1), reads +1+2 and validates it against the analogue (ARCA needs G at +1; CleanCap AG / BNT162b2 analogue need AG, TriLink N-7113; trinucleotide m7GpppN(m)pG needs N+G, Sikorski 2020) with warnings for non-purine +1, AG start without AG cap, GGG slippage (Imburgio 2000; Kuzmine 2003) and low capping of pyrimidine-first trinucleotides. Compatible = no Error issue. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static CapStartResult mrna_cap_start_check(
        [Description("Template coding strand, 5'->3' (DNA; U read as T; case-insensitive).")] string template,
        [Description("Cap analogue: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide (case-insensitive; default none).")] string analogue = "none",
        [Description("First nucleotide N (A, C, G, T/U) of a trinucleotide m7GpppN(m)pG; required when analogue = trinucleotide.")] string? first_nucleotide = null,
        [Description("Trinucleotide with a 2'-O-methylated first nucleotide (Cap1; default true); false = Cap0.")] bool with_2ome = true)
    {
        RequireNotEmpty(template, nameof(template), "Template");
        CapAnalogue? cap = (analogue ?? "none").Trim().ToLowerInvariant() switch
        {
            "none" or "" => null,
            "arca" => MrnaTailCap.Arca,
            "cleancap_ag" => MrnaTailCap.CleanCapAG,
            "cleancap_ag_3ome" => MrnaTailCap.CleanCapAG3OMe,
            "bnt162b2" => MrnaTailCap.Bnt162b2Analogue,
            "trinucleotide" => MrnaTailCap.Trinucleotide(
                string.IsNullOrWhiteSpace(first_nucleotide) || first_nucleotide.Trim().Length != 1
                    ? throw new System.ArgumentException("first_nucleotide (one of A, C, G, T, U) is required for a trinucleotide.", nameof(first_nucleotide))
                    : first_nucleotide.Trim()[0],
                with_2ome),
            _ => throw new System.ArgumentException($"Unknown analogue '{analogue}'. Expected: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide.", nameof(analogue)),
        };

        var a = MrnaTailCap.AnalyzeTranscriptionStart(template, cap);
        return new CapStartResult(a.PromoterIndex, a.Initiator, a.RequiredInitiator, a.CapType.ToString(), a.IsCompatible, a.Issues.Select(ToDto).ToList());
    }

    [McpServerTool(Name = "mrna_polya_build", Title = "MolTools — Build Poly(A) Tail (Homopolymer, Segmented, BNT162b2)", ReadOnly = true), Description("Builds an mRNA poly(A) tail and its DNA encodings. Give exactly one of: length (homopolymer An; A120 is the reference, Holtkamp 2006), segment_lengths + spacers (segmented tail of Trepotec 2019: spacers = segments-1, or one spacer reused), or preset 'bnt162b2' (A30 + GCAUAUGACU + A70 = 110 nt, EP 3 167 059 B1; UK FOI 22-1116). Returns the RNA tail, the coding-strand DNA (U -> T) and the template-strand DNA (reverse complement; poly(A) appears as poly(T)). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static PolyATailResult mrna_polya_build(
        [Description("Homopolymer length (>= 1).")] int? length = null,
        [Description("Segment lengths of A (each >= 1) for a segmented tail.")] int[]? segment_lengths = null,
        [Description("Spacers between segments (segments-1 entries, or a single spacer reused; A, C, G, U/T).")] string[]? spacers = null,
        [Description("Preset: 'bnt162b2' (A30 + linker + A70).")] string? preset = null)
    {
        int modes = (length.HasValue ? 1 : 0) + (segment_lengths is not null ? 1 : 0) + (!string.IsNullOrWhiteSpace(preset) ? 1 : 0);
        if (modes != 1)
            throw new System.ArgumentException("Provide exactly one of length, segment_lengths (+ spacers) or preset.", nameof(length));

        string tail;
        if (length.HasValue) tail = MrnaTailCap.BuildPolyATail(length.Value);
        else if (segment_lengths is not null) tail = MrnaTailCap.BuildSegmentedPolyATail(segment_lengths, spacers ?? Array.Empty<string>());
        else if (string.Equals(preset!.Trim(), "bnt162b2", StringComparison.OrdinalIgnoreCase)) tail = MrnaTailCap.BuildBnt162b2PolyATail();
        else throw new System.ArgumentException($"Unknown preset '{preset}'. Expected: bnt162b2.", nameof(preset));

        return new PolyATailResult(tail, MrnaTailCap.ToCodingStrandDna(tail), MrnaTailCap.ToTemplateStrandDna(tail), tail.Length);
    }

    [McpServerTool(Name = "mrna_polya_analyze", Title = "MolTools — Poly(A) Tail Diagnostics", ReadOnly = true), Description("Analyses a poly(A) tail (T read as U, case-insensitive): length, A-run lengths, longest A run, non-A elements (linkers/spacers: start and end with a non-A, no internal run of 4 or more A; 1-based start), open 3' end, and coded advisory issues - longest A run below 12 (PABP, Trepotec 2019) or above 70 (ASSUMPTION: boundary not measured), masked non-A 3' end (Holtkamp 2006), non-A element outside positions 21..80 or flanked by fewer than 20 A (EP 3 167 059 B1), length below the A120 reference (Info), EMPTY_TAIL / INVALID_CHARACTER (Error). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static PolyAAnalysisResult mrna_polya_analyze(
        [Description("Tail sequence (A, C, G, U/T; case-insensitive).")] string tail)
    {
        if (tail is null)
            throw new System.ArgumentException("Tail cannot be null.", nameof(tail));
        var r = MrnaTailCap.AnalyzeTail(tail);
        return new PolyAAnalysisResult(r.Length, r.ARuns, r.LongestARun,
            r.NonAElements.Select(e => new PolyAElementDto(e.Start, e.Length, e.Sequence)).ToList(),
            r.HasOpenThreePrimeEnd, r.Issues.Select(ToDto).ToList());
    }

    #endregion
}
