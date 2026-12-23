using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA construct design tools (MRNA-UTR-001, MRNA-IMMUNOSTIM-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaUtrDesign

    private static KozakContextDto ToDto(KozakContext k) => new(
        k.AugIndex, k.Context, k.MinusThree?.ToString(), k.PlusFour?.ToString(), k.Strength.ToString(), k.ConsensusMatches, k.NodererMotifMatches);

    [McpServerTool(Name = "mrna_utr_library", Title = "MolTools — Published mRNA UTR Library", ReadOnly = true), Description("Lists the published UTR elements (DNA alphabet) with the citation of the opened source and their natural-gene segments: BNT162b2 5'UTR (52 nt) and 3'UTR (295 nt = AES 136 nt + mtRNR1 139 nt; WHO INN 11889), mRNA-1273 5'UTR (56 nt) and 3'UTR (116 nt; Moderna 3.2.S.1.2), human HBA1, HBA2 and HBB 5'/3'UTR (RefSeq). Optional id (case-insensitive) selects one element; optional part (FivePrime | ThreePrime) filters. The hBg / 2hBg 3'UTR elements are not included (source unreachable). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static UtrLibraryResult mrna_utr_library(
        [Description("Optional element id, e.g. BNT162b2_5UTR (case-insensitive).")] string? id = null,
        [Description("Optional filter: FivePrime | ThreePrime (case-insensitive).")] string? part = null)
    {
        IEnumerable<UtrElement> elements = MrnaUtrDesign.Library;
        if (!string.IsNullOrWhiteSpace(id))
        {
            UtrElement? e = MrnaUtrDesign.Find(id.Trim());
            if (e is null)
                throw new System.ArgumentException($"Unknown UTR element '{id}'. Expected one of: {string.Join(", ", MrnaUtrDesign.Library.Select(x => x.Id))}.", nameof(id));
            elements = [e];
        }
        if (!string.IsNullOrWhiteSpace(part))
        {
            if (!Enum.TryParse<UtrPart>(part.Trim(), ignoreCase: true, out var parsed) || !Enum.IsDefined(parsed))
                throw new System.ArgumentException($"Unknown part '{part}'. Expected: FivePrime | ThreePrime.", nameof(part));
            elements = elements.Where(x => x.Part == parsed);
        }
        return new UtrLibraryResult(elements.Select(x => new UtrElementDto(
            x.Id, x.Part.ToString(), x.Sequence, x.Source,
            x.Segments.Select(s => new UtrSegmentDto(s.Name, s.Start, s.End, s.Reference, s.Identities, s.AlignedLength)).ToList())).ToList());
    }

    [McpServerTool(Name = "mrna_utr_analyze_five_prime", Title = "MolTools — 5'UTR Kozak, Upstream AUG and Structure Check", ReadOnly = true), Description("Analyses a 5'UTR in front of a CDS: Kozak context of the CDS start (-6..-1, AUG, +4, +5; -3R/+4G class Strong/Adequate/Weak after Noderer 2014; matches to GCCRCC+G of Kozak 1987 and RYMRMV+GC of Noderer 2014), every upstream AUG with frame to the CDS, first in-frame stop and kind (UpstreamOrf = closed uORF, OverlappingOrf = out-of-frame oORF, InFrameExtension; Johnstone 2016, Calvo 2009), and the MFE of the UTR and of UTR + first CDS nt (Turner 2004 fold) classified Low / TransitionBand (-25..-35) / High / Blocking (<= -50 kcal/mol; Kozak 1986, Babendure 2006; cut points are assumptions). Rule-based class, not a quantitative efficiency. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static FivePrimeUtrResult mrna_utr_analyze_five_prime(
        [Description("5'UTR sequence (DNA or RNA alphabet, any case; empty allowed).")] string five_prime_utr,
        [Description("CDS or its head; must start with AUG/ATG, at least 3 nt.")] string cds,
        [Description("Number of CDS nucleotides folded together with the UTR (default 30, clipped to the CDS length).")] int cds_head_length = 30)
    {
        if (five_prime_utr is null)
            throw new System.ArgumentException("5'UTR cannot be null.", nameof(five_prime_utr));
        RequireNotEmpty(cds, nameof(cds), "CDS");
        if (cds_head_length < 0)
            throw new System.ArgumentException("cds_head_length must be non-negative.", nameof(cds_head_length));

        FivePrimeUtrReport r = MrnaUtrDesign.AnalyzeFivePrimeUtr(five_prime_utr, cds, cds_head_length);
        FivePrimeStructureCheck s = r.Structure;
        return new FivePrimeUtrResult(
            r.Utr,
            ToDto(r.Kozak),
            r.UpstreamAugs.Select(a => new UpstreamAugDto(a.Start, a.Frame, a.StopEnd, a.Kind.ToString(), ToDto(a.Context))).ToList(),
            new FivePrimeStructureDto(s.MfeUtr, s.DotBracketUtr, s.MfeWithCdsHead, s.DotBracketWithCdsHead, s.CdsHeadLength, s.Risk.ToString()));
    }

    [McpServerTool(Name = "mrna_utr_screen_mirna_sites", Title = "MolTools — Screen a 3'UTR for miRNA Target Sites", ReadOnly = true), Description("Screens a 3'UTR for target sites of the given mature miRNAs with the canonical site finder (8mer, 7mer-m8, 7mer-A1, 6mer, offset 6mer; Bartel 2009; TargetScan-style scores): one entry per miRNA, in input order. Use it to check that a vaccine 3'UTR carries no site of a detargeting miRNA (miR-122, miR-142; Brown 2006) or to verify a designed site. Sites are 0-based, end inclusive. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static MiRnaScreenResult mrna_utr_screen_mirna_sites(
        [Description("3'UTR sequence (DNA or RNA alphabet, any case).")] string three_prime_utr,
        [Description("Mature miRNAs as {name, sequence} objects (miRBase mature sequences, RNA or DNA alphabet).")] MiRnaInput[] mirnas,
        [Description("Minimum predicted-repression score of a reported site (default 0 = all sites).")] double min_score = 0.0)
    {
        RequireNotEmpty(three_prime_utr, nameof(three_prime_utr), "3'UTR");
        if (mirnas is null || mirnas.Length == 0)
            throw new System.ArgumentException("At least one miRNA is required.", nameof(mirnas));
        var list = new List<MiRnaAnalyzer.MiRna>(mirnas.Length);
        foreach (MiRnaInput m in mirnas)
        {
            if (m is null || string.IsNullOrWhiteSpace(m.Sequence))
                throw new System.ArgumentException("Every miRNA needs a non-empty sequence.", nameof(mirnas));
            list.Add(MiRnaAnalyzer.CreateMiRna(m.Name ?? string.Empty, m.Sequence));
        }

        return new MiRnaScreenResult(MrnaUtrDesign.ScreenMiRnaSites(three_prime_utr, list, min_score)
            .Select(sc => new MiRnaSiteScreenDto(sc.MiRnaName,
                sc.Sites.Select(x => new MiRnaSiteDto(x.Start, x.End, x.Type.ToString(), x.TargetSequence, x.SeedMatchLength, x.Score, x.ContextScore)).ToList()))
            .ToList());
    }

    [McpServerTool(Name = "mrna_utr_design_mirna_sites", Title = "MolTools — Design miRNA Detargeting Sites", ReadOnly = true), Description("Designs perfectly complementary miRNA target sites for the 3'UTR (detargeting): the reverse complement of the whole mature miRNA repeated copies times, joined by an optional spacer; RNA alphabet (Brown 2006 Nat Med 12:585; Jain 2018 Nucleic Acid Ther 28:285). The number of copies and the spacer are caller choices. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static TargetSiteDesignResult mrna_utr_design_mirna_sites(
        [Description("miRNA name, e.g. hsa-miR-122-5p.")] string mirna_name,
        [Description("Mature miRNA sequence (RNA or DNA alphabet).")] string mirna_sequence,
        [Description("Number of site copies (>= 1).")] int copies,
        [Description("Spacer between copies (ACGU/T; default none).")] string spacer = "")
    {
        RequireNotEmpty(mirna_sequence, nameof(mirna_sequence), "miRNA sequence");
        if (copies < 1)
            throw new System.ArgumentOutOfRangeException(nameof(copies), "copies must be at least 1.");
        string design = MrnaUtrDesign.DesignTargetSites(MiRnaAnalyzer.CreateMiRna(mirna_name ?? string.Empty, mirna_sequence), copies, spacer ?? string.Empty);
        return new TargetSiteDesignResult(design, copies, design.Length);
    }

    #endregion

    #region MrnaImmunostim

    [McpServerTool(Name = "mrna_immunostim_profile", Title = "MolTools — mRNA Innate-Immune-Sensing Profile", ReadOnly = true), Description("Profiles the innate-immune-sensing liabilities of an in-vitro-transcribed mRNA sequence: occurrences of the TLR7/8 stimulatory motifs (RNA40 of Heil 2004, GUCCUUCAA of Hornung 2005, UGUGU / UGU of Judge 2005), uridine count and unmodified-uridine count U x (1 - f) for a declared modified-uridine fraction f (Kariko 2005, 2008), dsRNA hazards of the minimum-free-energy fold (longest uninterrupted helix with the 30 / 40 / 500 bp length-scale flags, 5' paired blunt end for RIG-I when uncapped, 3' self-priming hairpin; Hornung 2006, Schlee 2009, Gholamalipour 2018, Mu 2018) and CpG content (informational, DNA-only; never changes the risk). The Low / Elevated / High class is a transparent decision table, not a validated score; the antisense by-product is not modelled. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static ImmunostimProfileResult mrna_immunostim_profile(
        [Description("Transcript, RNA or DNA coding strand (ACGUT, any case).")] string transcript,
        [Description("Fraction of uridines replaced by a modified nucleoside, 0..1 (default 0); only 1 suppresses the TLR7/8 ssRNA channel.")] double modified_uridine_fraction = 0.0,
        [Description("True when the transcript carries a 5' cap (default false: raw T7 transcript with 5' triphosphate).")] bool is_capped = false)
    {
        RequireNotEmpty(transcript, nameof(transcript), "Transcript");
        if (double.IsNaN(modified_uridine_fraction) || modified_uridine_fraction < 0.0 || modified_uridine_fraction > 1.0)
            throw new System.ArgumentException("modified_uridine_fraction must be within [0, 1].", nameof(modified_uridine_fraction));

        return ToImmunostimResult(MrnaImmunostim.Analyze(transcript, new ImmunostimOptions(modified_uridine_fraction, is_capped)));
    }

    private static ImmunostimProfileResult ToImmunostimResult(ImmunostimReport r)
    {
        return new ImmunostimProfileResult(
            r.Motifs.Select(m => new ImmunostimMotifDto(m.Motif, m.Source, m.Start, m.Length)).ToList(),
            new UridineProfileDto(r.Uridines.Length, r.Uridines.Uridines, r.Uridines.UridineFraction, r.Uridines.UnmodifiedUridines, r.Uridines.GuFraction, r.Uridines.Tlr78SsRnaChannelActive),
            new DsRnaProfileDto(r.DsRna.Structure, r.DsRna.LongestUninterruptedHelix, r.DsRna.LongestHelixStart, r.DsRna.ThreePrimeTerminalHelix, r.DsRna.FivePrimePartner, r.DsRna.FivePrimeThreePrimeOverhang, r.DsRna.PairedFraction),
            new CpgProfileDto(r.Cpg.CgCount, r.Cpg.ObservedExpected, r.Cpg.KriegHexamerStarts, r.Cpg.Tlr9RelevantToRna),
            r.RigI5pppRisk, r.ThreePrimeExtensionHazard, r.HelixAtLeast30, r.HelixAtLeast40, r.HelixAtLeast500, r.Risk.ToString(), r.Notes);
    }

    #endregion
}
