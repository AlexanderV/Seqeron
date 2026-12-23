using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.MolTools;
using Seqeron.Mcp.MolTools.Models;

namespace Seqeron.Mcp.MolTools.Tools;

// mRNA construct design tools (MRNA-LINKER-001, MRNA-SIGNAL-001). Research-grade, alpha, not for clinical or diagnostic use.
public partial class MolToolsTools
{
    #region MrnaLinkerLibrary

    [McpServerTool(Name = "mrna_linker_catalogue", Title = "MolTools — mRNA Epitope Linker Catalogue", ReadOnly = true), Description("Lists the sourced epitope linkers / spacers of polyepitope (string-of-beads) vaccine design (Flexible GGS/GGGS/GGGGS, Rigid EAAAK, cleavage-directing AAY/AAA/AAL/ADL/A/ALL/SSL, helper-epitope spacer GPGPG, designed spacers HH/HDH of Schubert & Kohlbacher 2016 Fig. 2, and the pVACvector candidates), each with the citation of its source, plus the ordered pVACvector default spacer list ('None' = no spacer). Optional linker_class filters the catalogue (Flexible, Rigid, CleavageDirecting, HelperEpitopeSpacer, DesignedSpacer, Candidate). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static LinkerCatalogueResult mrna_linker_catalogue(
        [Description("Optional class filter: Flexible | Rigid | CleavageDirecting | HelperEpitopeSpacer | DesignedSpacer | Candidate (case-insensitive). Omit for all 21 entries.")] string? linker_class = null)
    {
        IReadOnlyList<EpitopeLinker> linkers = MrnaLinkerLibrary.Catalogue;
        if (!string.IsNullOrWhiteSpace(linker_class))
        {
            if (!Enum.GetNames<LinkerClass>().Any(n => string.Equals(n, linker_class.Trim(), StringComparison.OrdinalIgnoreCase)))
                throw new System.ArgumentException(
                    $"Unknown linker class '{linker_class}'. Expected: Flexible | Rigid | CleavageDirecting | HelperEpitopeSpacer | DesignedSpacer | Candidate.",
                    nameof(linker_class));
            linkers = MrnaLinkerLibrary.GetByClass(Enum.Parse<LinkerClass>(linker_class.Trim(), ignoreCase: true));
        }

        return new LinkerCatalogueResult(
            linkers.Select(l => new EpitopeLinkerDto(l.Sequence, l.Class.ToString(), l.Source)).ToList(),
            MrnaLinkerLibrary.PvacvectorDefaultSpacers);
    }

    [McpServerTool(Name = "mrna_linker_build", Title = "MolTools — Build Flexible or Rigid Linker", ReadOnly = true), Description("Builds a repeat linker: kind 'flexible' = (GGGGS)n with n >= 1; kind 'rigid' = A(EAAAK)nA with n = 2..5 (Arai 2001 via Chen, Zaro & Shen 2013, Adv Drug Deliv Rev 65:1357). Research-grade, alpha, not for clinical or diagnostic use.")]
    public static LinkerSequenceResult mrna_linker_build(
        [Description("Linker family: flexible | rigid (case-insensitive).")] string kind,
        [Description("Number of repeats n (flexible: n >= 1; rigid: 2..5).")] int repeats)
    {
        if (string.IsNullOrWhiteSpace(kind))
            throw new System.ArgumentException("Linker kind cannot be null or empty.", nameof(kind));
        return kind.Trim().ToLowerInvariant() switch
        {
            "flexible" => new LinkerSequenceResult(MrnaLinkerLibrary.BuildFlexibleLinker(repeats)),
            "rigid" => new LinkerSequenceResult(MrnaLinkerLibrary.BuildRigidLinker(repeats)),
            _ => throw new System.ArgumentException($"Unknown linker kind '{kind}'. Expected: flexible | rigid.", nameof(kind)),
        };
    }

    [McpServerTool(Name = "mrna_linker_join", Title = "MolTools — Join Epitopes With Linkers", ReadOnly = true), Description("Assembles a polyepitope string-of-beads protein: N epitopes joined by N-1 linkers (Schubert & Kohlbacher 2016, Genome Med 8:9). Give either linkers (one per junction, in order) or uniform_linker (the same spacer at every junction); a linker of 'None' (pVACvector) or '' is no spacer. Residues are validated against the 20 standard amino acids; lower case is upper-cased. Returns the sequence plus 0-based end-exclusive epitope and linker spans. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static LinkedConstructResult mrna_linker_join(
        [Description("Epitope peptides in order (non-empty, standard amino acids).")] string[] epitopes,
        [Description("One linker per junction (N-1 entries); 'None' or '' = no spacer. Omit when uniform_linker is given.")] string[]? linkers = null,
        [Description("The same linker at every junction ('None' or '' = no spacer). Omit when linkers is given.")] string? uniform_linker = null)
    {
        if (epitopes is null || epitopes.Length == 0)
            throw new System.ArgumentException("Epitopes cannot be null or empty.", nameof(epitopes));
        if ((linkers is null) == (uniform_linker is null))
            throw new System.ArgumentException("Provide exactly one of linkers or uniform_linker.", nameof(linkers));

        var construct = linkers is not null
            ? MrnaLinkerLibrary.Join(epitopes, linkers)
            : MrnaLinkerLibrary.Join(epitopes, uniform_linker!);
        return new LinkedConstructResult(
            construct.Sequence,
            construct.EpitopeSpans.Select(s => new SpanDto(s.Start, s.End)).ToList(),
            construct.LinkerSpans.Select(s => new SpanDto(s.Start, s.End)).ToList());
    }

    [McpServerTool(Name = "mrna_linker_junction_kmers", Title = "MolTools — Junction K-mers of an Epitope Pair", ReadOnly = true), Description("Enumerates the k-mers of left + linker + right that span an epitope/linker boundary (windows lying entirely inside the left or the right epitope are excluded): the potential neo-epitopes created by a junction (Schubert & Kohlbacher 2016). Start is 0-based in the joined string. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static JunctionKmersResult mrna_linker_junction_kmers(
        [Description("Left epitope (non-empty, standard amino acids).")] string left,
        [Description("Linker between the epitopes ('None' or '' = no spacer).")] string linker,
        [Description("Right epitope (non-empty, standard amino acids).")] string right,
        [Description("k-mer length (>= 1), e.g. 8-11 for MHC class I.")] int k)
    {
        if (linker is null)
            throw new System.ArgumentException("Linker cannot be null (use '' or 'None' for no spacer).", nameof(linker));
        return new JunctionKmersResult(
            MrnaLinkerLibrary.GetJunctionKmers(left, linker, right, k)
                .Select(x => new JunctionKmerDto(x.Start, x.Length, x.Peptide)).ToList());
    }

    #endregion

    #region MrnaSignal

    [McpServerTool(Name = "mrna_signal_insert", Title = "MolTools — Insert Signal Peptide and MITD", ReadOnly = true), Description("Builds the vaccine antigen protein signal peptide + epitope string [+ MITD]: leader tPA (UniProtKB P00750 1..22), IgKappa (P01661 1..20) or SEC (HLA-C 1..24 + GS, Nature 2026 Methods) in front of the payload, and the 55-residue MHC class I trafficking domain (HLA-B*15:01 308..362) at the C terminus (Kreiter et al. 2008, J Immunol 180:309; Vormehr et al. 2015). Fusion is junction-neutral (no added residue). Returns the protein and 1-based inclusive spans. Research-grade, alpha, not for clinical or diagnostic use.")]
    public static SignalConstructResult mrna_signal_insert(
        [Description("Payload peptide / polyepitope string (standard amino acids; lower case accepted).")] string epitope_string,
        [Description("Signal peptide: tPA | IgKappa | SEC (case-insensitive).")] string signal_peptide,
        [Description("Append the MITD at the C terminus (default true).")] bool add_mitd = true)
    {
        RequireNotEmpty(epitope_string, nameof(epitope_string), "Epitope string");
        if (string.IsNullOrWhiteSpace(signal_peptide))
            throw new System.ArgumentException("Signal peptide cannot be null or empty.", nameof(signal_peptide));
        var element = MrnaSignal.SignalPeptides.FirstOrDefault(s => string.Equals(s.Name, signal_peptide.Trim(), StringComparison.OrdinalIgnoreCase))
            ?? throw new System.ArgumentException($"Unknown signal peptide '{signal_peptide}'. Expected: tPA | IgKappa | SEC.", nameof(signal_peptide));

        var c = MrnaSignal.Insert(epitope_string, element, add_mitd);
        return new SignalConstructResult(c.Protein, c.SignalPeptideLength, c.PayloadStart, c.PayloadEnd, c.MitdStart, c.MitdEnd);
    }

    #endregion
}
