namespace Seqeron.Genomics.Oncology;

// Result types of the IPD-IMGT/HLA reader (unit HLA-DB-001). Research-grade, alpha, not for clinical or diagnostic use.

/// <summary>
/// The release identity read from the <c>#</c> header of <c>release_version.txt</c> or of an IPD-IMGT/HLA list file
/// (<c># file: / # date: / # version: / # origin: / # repository: / # author:</c>). Research-grade, alpha, not for
/// clinical or diagnostic use.
/// </summary>
/// <param name="Version">The <c># version:</c> value, e.g. <c>IPD-IMGT/HLA 3.66.0</c> (empty when the header has no such line).</param>
/// <param name="ReleaseNumber">The numeric release <c>3.66.0 → 3660</c>: <c>1000·major + 10·minor + patch</c> (IPD-IMGT/HLA README
/// "Versioning"; 0 when the header has no version line).</param>
/// <param name="Date">The <c># date:</c> value (<c>yyyy-MM-dd</c>) or null.</param>
/// <param name="Header">Every header line as <c>key → value</c> (keys as written, compared case-insensitively); unknown keys such as
/// <c>disclaimer</c> are kept.</param>
public sealed record HlaReleaseInfo(string Version, int ReleaseNumber, DateOnly? Date, IReadOnlyDictionary<string, string> Header);

/// <summary>One row of <c>Allelelist.txt</c> (<c>AlleleID,Allele</c>). Research-grade, alpha, not for clinical or diagnostic use.</summary>
/// <param name="AlleleId">The IPD-IMGT/HLA accession, e.g. <c>HLA00001</c>.</param>
/// <param name="Name">The allele name as listed, without the <c>HLA-</c> prefix (e.g. <c>A*01:01:01:01</c>).</param>
/// <param name="Allele">The name parsed by <see cref="OncologyAnalyzer.ParseHlaAllele(string)"/>.</param>
public sealed record HlaAlleleListEntry(string AlleleId, string Name, OncologyAnalyzer.HlaAllele Allele);

/// <summary>
/// One line of <c>hla_nom_g.txt</c> or <c>hla_nom_p.txt</c> (<c>GENE*;members;code</c>). Research-grade, alpha, not for
/// clinical or diagnostic use.
/// </summary>
/// <param name="Gene">The gene written before the <c>*</c> (e.g. <c>A</c>, <c>DRB1</c>).</param>
/// <param name="Members">The slash-separated member names in file order, without the gene (2, 3 or 4 fields, optional suffix letter).</param>
/// <param name="GroupCode">The group code of the third field verbatim (e.g. <c>01:01:01G</c>, <c>01:01P</c>), or null when the
/// field is empty (the allele belongs to no multi-allele group).</param>
public sealed record HlaGroupLine(string Gene, IReadOnlyList<string> Members, string? GroupCode);

/// <summary>
/// One line of <c>wmda/hla_nom.txt</c> (six <c>;</c>-separated fields). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Locus">Gene plus <c>*</c> for an allele row (<c>A*</c>) or a bare serological locus for an antigen row (<c>A</c>, <c>Cw</c>).</param>
/// <param name="Name">The allele or antigen name verbatim (legacy six-digit names such as <c>020116</c> are not converted).</param>
/// <param name="DateAssigned">The date the name was assigned.</param>
/// <param name="DateDeleted">The date the name was deleted, or null.</param>
/// <param name="IdenticalOrRenamedTo">The identical-to / renamed-to name, or null.</param>
/// <param name="Reason">The reason of the deletion, or null.</param>
public sealed record HlaNomenclatureLine(
    string Locus,
    string Name,
    DateOnly DateAssigned,
    DateOnly? DateDeleted,
    string? IdenticalOrRenamedTo,
    string? Reason)
{
    /// <summary>True when the locus ends with <c>*</c> (an allele row); false for an antigen row.</summary>
    public bool IsAlleleRow => Locus.EndsWith('*');
}

/// <summary>
/// One record of <c>hla_prot.fasta</c>, <c>hla_nuc.fasta</c> or <c>hla_gen.fasta</c> (header <c>&gt;HLA:id name length bp</c>).
/// Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="AlleleId">The accession after <c>&gt;HLA:</c>.</param>
/// <param name="Name">The allele name token.</param>
/// <param name="DeclaredLength">The number in the header; the protein file also labels its amino-acid count <c>bp</c>.</param>
/// <param name="Sequence">The residues of all lines concatenated, upper-case.</param>
public sealed record HlaSequenceRecord(string AlleleId, string Name, int DeclaredLength, string Sequence);

/// <summary>
/// One feature of an <c>hla.dat</c> entry (EMBL <c>FT</c> block). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Key">The feature key (<c>source</c>, <c>CDS</c>, <c>UTR</c>, <c>exon</c>, <c>intron</c>, or any unknown key).</param>
/// <param name="Location">The location text with the continuation lines joined (e.g. <c>join(13..45,142..186)</c>).</param>
/// <param name="Start">The lowest 1-based coordinate of the location.</param>
/// <param name="End">The highest 1-based coordinate of the location.</param>
/// <param name="Qualifiers">The <c>/name=value</c> qualifiers in file order (a repeated name keeps every value; a flag such as
/// <c>/pseudo</c> has an empty value; the quotes of a quoted value are removed).</param>
public sealed record HlaDatFeature(string Key, string Location, int Start, int End, IReadOnlyList<KeyValuePair<string, string>> Qualifiers);

/// <summary>
/// The coding-sequence feature of an <c>hla.dat</c> entry. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="Segments">The 1-based inclusive exon segments of the <c>join(...)</c> in location order.</param>
/// <param name="IsPartial5">True when a <c>&lt;</c> marks the location as partial at the 5' end.</param>
/// <param name="IsPartial3">True when a <c>&gt;</c> marks the location as partial at the 3' end.</param>
/// <param name="CodonStart">The <c>/codon_start</c> value (1, 2 or 3; 1 when absent).</param>
/// <param name="IsPseudo">True when the CDS carries the <c>/pseudo</c> qualifier.</param>
public sealed record HlaCds(IReadOnlyList<(int Start, int End)> Segments, bool IsPartial5, bool IsPartial3, int CodonStart, bool IsPseudo);

/// <summary>
/// One entry of <c>hla.dat</c> (EMBL flat file). Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="AlleleId">The accession of the <c>ID</c> line (e.g. <c>HLA00001</c>).</param>
/// <param name="SequenceVersion">The <c>SV</c> number of the <c>ID</c> line.</param>
/// <param name="DeclaredLength">The length of the <c>ID</c> line (<c>BP.</c>); 0 for a deleted-allele stub.</param>
/// <param name="Description">The <c>DE</c> lines joined by one space (for a stub a free-text note).</param>
/// <param name="AlleleQualifier">The <c>/allele</c> qualifier of the CDS, or null.</param>
/// <param name="IsStub">True for a deleted-allele stub (<c>0 BP.</c>, no sequence, no CDS).</param>
/// <param name="Cds">The CDS feature, or null.</param>
/// <param name="Translation">The <c>/translation</c> of the CDS (joined over its lines), or null.</param>
/// <param name="Sequence">The <c>SQ</c> block, upper-case (empty for a stub).</param>
/// <param name="Features">All features in file order.</param>
public sealed record HlaDatEntry(
    string AlleleId,
    int SequenceVersion,
    int DeclaredLength,
    string Description,
    string? AlleleQualifier,
    bool IsStub,
    HlaCds? Cds,
    string? Translation,
    string Sequence,
    IReadOnlyList<HlaDatFeature> Features);

/// <summary>
/// One allele of an assembled <see cref="HlaAlleleDatabase"/>. Research-grade, alpha, not for clinical or diagnostic use.
/// </summary>
/// <param name="AlleleId">The accession.</param>
/// <param name="Name">The allele name as listed (without <c>HLA-</c>).</param>
/// <param name="Allele">The parsed name.</param>
/// <param name="GGroup">The G group code read from <c>hla_nom_g.txt</c> (<c>GENE*code</c>), or null.</param>
/// <param name="PGroup">The P group code read from <c>hla_nom_p.txt</c> (<c>GENE*code</c>), or null.</param>
/// <param name="Protein">The protein sequence, or null when none was supplied for this allele.</param>
/// <param name="Cds">The coding sequence, or null.</param>
/// <param name="Genomic">The genomic sequence, or null.</param>
/// <param name="IsPartial">True when the <c>hla.dat</c> CDS is partial (a <c>&lt;</c> / <c>&gt;</c> marker or the <c>/partial</c> qualifier).</param>
public sealed record HlaAlleleRecord(
    string AlleleId,
    string Name,
    OncologyAnalyzer.HlaAllele Allele,
    string? GGroup,
    string? PGroup,
    string? Protein,
    string? Cds,
    string? Genomic,
    bool IsPartial);

/// <summary>Which WHO allele-group file is meant. Research-grade, alpha, not for clinical or diagnostic use.</summary>
public enum HlaGroupKind
{
    /// <summary><c>hla_nom_g.txt</c>: identical nucleotide sequence across the peptide-binding-domain exons.</summary>
    G,

    /// <summary><c>hla_nom_p.txt</c>: identical protein sequence across the peptide-binding domain.</summary>
    P,
}
