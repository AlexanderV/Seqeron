namespace Seqeron.Genomics.MolTools;

/// <summary>
/// A published protein element of an mRNA vaccine construct (signal peptide or MITD).
/// <paramref name="Source"/> is the citation of an opened source.
/// </summary>
public sealed record SignalElement(string Name, string AminoAcids, string Source);

/// <summary>
/// Protein of a signal-peptide / payload / MITD construct. Spans are 1-based and inclusive;
/// <see cref="SignalPeptideLength"/> is the element length, not the in vivo cleavage site.
/// </summary>
public sealed record SignalConstruct(
    string Protein,
    int SignalPeptideLength,
    int PayloadStart,
    int PayloadEnd,
    int? MitdStart,
    int? MitdEnd);

/// <summary>
/// Insertion of a published signal peptide (tPA, Ig kappa, HLA class I "SEC") in front of, and of the MHC class I
/// trafficking domain (MITD) behind, an epitope string: protein = signal + payload [+ MITD], fused without extra residues.
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <remarks>
/// Architecture: leader - antigen - MITD (Kreiter et al. 2008, J Immunol 180:309, doi:10.4049/jimmunol.180.1.309;
/// Vormehr et al. 2015, J Immunol Res 2015:595363). tPA = UniProtKB P00750 SIGNAL 1..22; Ig kappa = UniProtKB P01661
/// SIGNAL 1..20; SEC and MITD as printed in the Methods of Nature 2026 (doi:10.1038/s41586-025-10004-2), confirmed
/// against IPD-IMGT/HLA (SEC = HLA-C 1..24 + GS; MITD = HLA-B*15:01 308..362).
/// Nucleotide-level elements are out of scope.
/// </remarks>
public static class MrnaSignal
{
    private const string StandardAminoAcids = "ACDEFGHIKLMNPQRSTVWY";

    /// <summary>tPA signal peptide, UniProtKB P00750 residues 1..22.</summary>
    public static SignalElement Tpa { get; } = new("tPA", "MDAMKRGLCCVLLLCGAVFVSP", "UniProtKB P00750 SIGNAL 1..22");

    /// <summary>Ig kappa leader, UniProtKB P01661 residues 1..20.</summary>
    public static SignalElement IgKappa { get; } = new("IgKappa", "METDTLLLWVLLLWVPGSTG", "UniProtKB P01661 SIGNAL 1..20");

    /// <summary>HLA class I secretory signal "SEC" (HLA-C 1..24 + GS), Nature 2026 Methods; IPD-IMGT/HLA.</summary>
    public static SignalElement Sec { get; } = new("SEC", "MRVMAPRTLILLLSGALALTETWAGS", "Nature 2026 Methods (doi:10.1038/s41586-025-10004-2); IPD-IMGT/HLA HLA-C 1..24 + GS");

    /// <summary>MHC class I trafficking domain, HLA-B*15:01 residues 308..362 (55 aa), Nature 2026 Methods; IPD-IMGT/HLA.</summary>
    public static SignalElement Mitd { get; } = new("MITD", "IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA", "Nature 2026 Methods (doi:10.1038/s41586-025-10004-2); IPD-IMGT/HLA HLA-B*15:01 308..362");

    /// <summary>The signal peptides in the order tPA, IgKappa, SEC.</summary>
    public static IReadOnlyList<SignalElement> SignalPeptides { get; } = new[] { Tpa, IgKappa, Sec }.AsReadOnly();

    /// <summary>
    /// Builds the protein signal + payload [+ MITD]; no residue is added at a junction.
    /// </summary>
    /// <param name="epitopeString">Payload (e.g. a linked polyepitope); lower case is accepted.</param>
    /// <param name="signalPeptide">Leader element, e.g. <see cref="Tpa"/>.</param>
    /// <param name="addMitd">Append the MITD at the C terminus (default true).</param>
    /// <exception cref="ArgumentNullException">Null payload or signal.</exception>
    /// <exception cref="ArgumentException">Empty payload or a residue outside the 20 standard amino acids.</exception>
    public static SignalConstruct Insert(string epitopeString, SignalElement signalPeptide, bool addMitd = true)
    {
        ArgumentNullException.ThrowIfNull(epitopeString);
        ArgumentNullException.ThrowIfNull(signalPeptide);
        if (epitopeString.Length == 0)
            throw new ArgumentException("The payload must not be empty.", nameof(epitopeString));

        // ASCII-only case folding: ToUpperInvariant would map e.g. U+017F (long s) to 'S' and accept a non-amino-acid letter.
        var upper = new char[epitopeString.Length];
        for (int i = 0; i < epitopeString.Length; i++)
        {
            char c = epitopeString[i];
            char u = c is >= 'a' and <= 'z' ? (char)(c - 32) : c;
            if (StandardAminoAcids.IndexOf(u) < 0)
                throw new ArgumentException($"Residue '{c}' is outside the 20 standard amino acids.", nameof(epitopeString));
            upper[i] = u;
        }

        string payload = new(upper);

        int signalLength = signalPeptide.AminoAcids.Length;
        int payloadEnd = signalLength + payload.Length;
        string protein = signalPeptide.AminoAcids + payload + (addMitd ? Mitd.AminoAcids : string.Empty);
        return new SignalConstruct(
            protein,
            signalLength,
            signalLength + 1,
            payloadEnd,
            addMitd ? payloadEnd + 1 : null,
            addMitd ? protein.Length : null);
    }
}
