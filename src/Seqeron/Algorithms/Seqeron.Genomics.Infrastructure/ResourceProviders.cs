namespace Seqeron.Genomics.Infrastructure;

// DATA-RESOURCES-001 - resource provider layer: descriptors, licences, the offline switch and the resource catalogue.
//
// Research-grade, alpha, not for clinical or diagnostic use.
//
// Evidence: docs/Evidence/DATA-RESOURCES-001-Evidence.md; TestSpec: tests/TestSpecs/DATA-RESOURCES-001.md.
// Sources opened for this file (see the Evidence for verbatim extracts and access dates, all 2026-12-23):
//   S1  GENCODE human release 50 directory + MD5SUMS   https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/
//   S2  GENCODE data-access page                       https://www.gencodegenes.org/pages/data_access.html
//   S3  UniProt reference proteomes RELEASE.metalink + LICENSE
//       https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/
//   S4  NCBI ClinVar vcf_GRCh38 + README               https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/
//   S5  NCBI dbSNP build 157                           https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/
//   S6  gnomAD terms of use (CC0) + GCS objects        https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md
//   S7  IPD-IMGT/HLA md5checksum.txt + LICENCE.md      https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/
//   S8  COSMIC licensing and download                  https://www.cosmickb.org/licensing/
//   S9  IEDB database export                           https://www.iedb.org/database_export_v3.php
//   S10 MHCflurry 2.5.45 downloads.yml / downloads.py  https://pypi.org/project/mhcflurry/
//   S11 datacache 2.0.0 offline.py / resume.py / bundle_store.py  https://pypi.org/project/datacache/
//   S12 RFC 9110 HTTP Semantics (STD 97)               https://www.rfc-editor.org/rfc/rfc9110.txt
//   S13 GNU coreutils md5sum / cksum output modes      https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html

/// <summary>
/// Digest algorithms the publishers of this catalogue use: MD5 (GENCODE, NCBI, IPD-IMGT/HLA, UniProt metalink, gnomAD
/// <c>x-goog-hash</c>), SHA-1 and SHA-256 (COSMIC checksum JSON, MHCflurry <c>downloads.yml</c>).
/// </summary>
/// <remarks>
/// MD5 "should not be considered secure against malicious tampering" (GNU coreutils manual, Evidence S13.4); it is used
/// here only because it is what the publishers sign their files with. Research-grade, alpha, not for clinical or
/// diagnostic use.
/// </remarks>
public enum ChecksumAlgorithm
{
    /// <summary>128-bit MD5, 32 hex digits (RFC 1321).</summary>
    Md5,

    /// <summary>160-bit SHA-1, 40 hex digits.</summary>
    Sha1,

    /// <summary>256-bit SHA-2, 64 hex digits.</summary>
    Sha256,
}

/// <summary>
/// The published layouts of a checksum manifest (Evidence "Documented Corner Cases" 2): GNU untagged
/// <c>hex␠␠name</c> / <c>hex␠*name</c> (S13.1), BSD tagged <c>MD5 (name) = hex</c> (S13.2), Metalink 3.0 XML (S3.2)
/// and the COSMIC checksum JSON (S8.3).
/// </summary>
public enum ChecksumFormat
{
    /// <summary>GNU <c>md5sum</c> default output: <c>&lt;hex&gt;&lt;space&gt;&lt;' '|'*'&gt;&lt;name&gt;</c> (Evidence S13.1).</summary>
    Untagged,

    /// <summary>BSD / <c>md5sum --tag</c> output: <c>MD5 (name) = hex</c> (Evidence S13.2, S7.1).</summary>
    Tagged,

    /// <summary>Metalink 3.0 XML with <c>&lt;size&gt;</c> and <c>&lt;verification&gt;&lt;hash&gt;</c> (Evidence S3.2).</summary>
    Metalink,

    /// <summary>The COSMIC download page's <c>"checksums": [{"algorithm": ..., "hash": ...}]</c> JSON (Evidence S8.3).</summary>
    CosmicJson,
}

/// <summary>Whether the bytes on disk were checked against a published or caller-supplied digest.</summary>
public enum ChecksumStatus
{
    /// <summary>The file's digest equals every expectation that was available (manifest, pin, response header).</summary>
    Verified,

    /// <summary>No digest is published for this resource and none was supplied (for example IEDB, Evidence S9.3).</summary>
    Unverified,
}

/// <summary>One line of a checksum manifest (Evidence S1.2, S3.2, S4.2, S5.3, S7.1, S8.3, S13.1-13.3).</summary>
/// <param name="Name">
/// The name column exactly as published. It is <b>not</b> necessarily the local file name: ClinVar writes the
/// server-side absolute path there (Evidence S4.2), so a verifier compares digests, never names.
/// </param>
/// <param name="Algorithm">The digest algorithm, from the tag or from the digest width (Evidence S13.1-13.2).</param>
/// <param name="Digest">The digest as lower-case hex.</param>
/// <param name="Binary">GNU binary mode (<c>' *'</c> separator); text mode is two spaces (Evidence S13.1).</param>
/// <param name="IsSelf">
/// The entry names the manifest itself. IPD-IMGT/HLA lists <c>md5checksum.txt</c> with the empty-input MD5
/// <c>d41d8cd98f00b204e9800998ecf8427e</c>, a line that can never verify and must be skipped (Evidence S7.1).
/// </param>
/// <param name="Size">The declared size, when the layout carries one (Metalink, Evidence S3.2).</param>
public sealed record ChecksumEntry(string Name, ChecksumAlgorithm Algorithm, string Digest,
    bool Binary = false, bool IsSelf = false, long? Size = null);

/// <summary>
/// A pinned expectation for a resource's bytes. MHCflurry's <c>get_download_integrity</c> "raises ValueError if only
/// one of sha256 or size is supplied" - a SHA-256 pin therefore always carries the size, and a pin that is not a
/// SHA-256 never does (Evidence S10.3).
/// </summary>
/// <param name="Algorithm">The digest algorithm of <paramref name="Digest"/>.</param>
/// <param name="Digest">The expected digest as hex (case-insensitive on input, normalised to lower case).</param>
/// <param name="Size">The expected size in bytes; required with <see cref="ChecksumAlgorithm.Sha256"/>, forbidden otherwise.</param>
public sealed record ChecksumPin(ChecksumAlgorithm Algorithm, string Digest, long? Size)
{
    /// <summary>The expected digest as lower-case hex (validated against the algorithm's width).</summary>
    public string Digest { get; init; } = Validate(Algorithm, Digest, Size);

    private static string Validate(ChecksumAlgorithm algorithm, string digest, long? size)
    {
        ArgumentException.ThrowIfNullOrEmpty(digest);
        if (!ChecksumVerifier.IsHexOfWidth(digest, ChecksumVerifier.HexWidth(algorithm)))
            throw new ArgumentException(
                $"A {algorithm} digest is {ChecksumVerifier.HexWidth(algorithm)} hex digits; got '{digest}'.", nameof(digest));

        // MHCflurry downloads.py: sha256 and size are pinned together or not at all (Evidence S10.3).
        bool isSha256 = algorithm == ChecksumAlgorithm.Sha256;
        if (isSha256 && size is null)
            throw new ArgumentException("A SHA-256 pin must carry the expected size (MHCflurry downloads.py, Evidence S10.3).", nameof(size));
        if (!isSha256 && size is not null)
            throw new ArgumentException("Only a SHA-256 pin carries a size (MHCflurry downloads.py, Evidence S10.3).", nameof(size));
        if (size is long bytes && bytes <= 0)
            throw new ArgumentOutOfRangeException(nameof(size), size, "The pinned size must be positive.");

        return digest.ToLowerInvariant();
    }
}

/// <summary>
/// What a publisher states about re-use of a resource. The fields record only what was read on the publisher's own
/// pages; nothing is inferred (Evidence "Assumptions" 1).
/// </summary>
/// <param name="Name">The licence's short name, for example <c>CC0 1.0</c> or <c>CC BY-ND</c>.</param>
/// <param name="Statement">The publisher's own words, abbreviated, with the Evidence section it came from.</param>
/// <param name="Redistributable">The publisher allows redistributing copies of the data as-is.</param>
/// <param name="RequiresRegistration">A registered account is required to download (COSMIC, Evidence S8.1).</param>
/// <param name="MirroringDiscouraged">
/// The publisher asks not to mirror the data (IPD-IMGT/HLA: "We are strongly opposed to the mirroring of the data",
/// Evidence S7.5), so the library fetches for the caller's own use and never bundles a copy.
/// </param>
public sealed record ResourceLicence(string Name, string Statement, bool Redistributable,
    bool RequiresRegistration, bool MirroringDiscouraged);

/// <summary>
/// Everything the provider layer needs about one published file. <paramref name="Release"/> is always an explicit
/// release, never a moving alias such as GENCODE <c>latest_release/</c>, UniProt <c>current_release/</c> or ClinVar
/// <c>clinvar.vcf.gz</c>, because those paths change under their own names (Evidence corner case 1).
/// </summary>
/// <param name="Id">Stable catalogue id, for example <c>gencode.annotation.gtf</c>.</param>
/// <param name="Release">The publisher's release/version string, for example <c>50</c> or <c>3.63.0</c>.</param>
/// <param name="FileName">The local file name under which the resource is cached.</param>
/// <param name="Url">Where the file is published; <see langword="null"/> for a resource that is only supplied by hand.</param>
/// <param name="Size">The published size in bytes (from the directory index or a HEAD), when known.</param>
/// <param name="Checksum">A digest published for the file itself, when it is not only in a manifest.</param>
/// <param name="ManifestFormat">The layout of <paramref name="ManifestUrl"/> (Evidence corner case 2).</param>
/// <param name="ManifestUrl">The checksum manifest that covers this file, when the publisher ships one.</param>
/// <param name="Licence">What the publisher states about re-use.</param>
/// <param name="AutoDownloadAllowed">
/// <see langword="false"/> for data that may not be fetched without a human accepting the publisher's terms
/// (COSMIC: registration and, for commercial use, a licence - Evidence S8.1, S8.4).
/// </param>
/// <param name="SupportsRangeResume">
/// The server was observed to honour <c>Range</c>. IEDB answers a ranged request with 200 and the whole 331 MB body
/// (Evidence S9.2), so its descriptor says <see langword="false"/>.
/// </param>
public sealed record ResourceDescriptor(string Id, string Release, string FileName, Uri? Url,
    long? Size, ChecksumPin? Checksum, ChecksumFormat? ManifestFormat, Uri? ManifestUrl,
    ResourceLicence Licence, bool AutoDownloadAllowed, bool SupportsRangeResume);

/// <summary>Options of one <see cref="ResourceFetcher.FetchAsync"/> call.</summary>
/// <param name="Offline">
/// Explicit offline switch; <see langword="null"/> falls back to the environment. datacache's <c>offline.py</c> lets an
/// explicit value win over the variables (Evidence S11.4).
/// </param>
/// <param name="Force">Re-download even when a verified copy is cached ("use force=True for an explicit repair", Evidence S11.5).</param>
/// <param name="ManualPath">
/// A file the caller downloaded by hand; it is verified and copied into the cache without any request. This is
/// MHCflurry's <c>--already-downloaded-dir</c> path (Evidence S10.4) and the only route for COSMIC (Evidence S8.4).
/// </param>
/// <param name="ExpectedOverride">A digest the caller pins, used instead of the descriptor's.</param>
/// <param name="GetEnvironmentVariable">Environment reader seam; defaults to the process environment.</param>
public sealed record ResourceFetchOptions(bool? Offline = null, bool Force = false, string? ManualPath = null,
    ChecksumPin? ExpectedOverride = null, Func<string, string?>? GetEnvironmentVariable = null);

/// <summary>The outcome of a fetch: where the bytes are and whether they were checked.</summary>
/// <param name="Path">The cached file's path. It only ever exists once the bytes passed verification (Evidence S11.5).</param>
/// <param name="Status">Whether a digest expectation existed and matched.</param>
/// <param name="Release">The release that was actually fetched, echoed from the descriptor.</param>
/// <param name="FinalUrl">
/// Where the bytes came from after redirects (GitHub release assets redirect to a short-lived signed URL, Evidence
/// S10.5). It is reported but never stored as the resource's identity.
/// </param>
public sealed record ResourceFile(string Path, ChecksumStatus Status, string Release, Uri? FinalUrl)
{
    /// <summary>
    /// Inconsistencies the provider surfaced instead of silently reconciling them, for example the IPD-IMGT/HLA
    /// manifest naming <c>Alignments_Rel_3660.zip</c> while <c>release_version.txt</c> says 3.63.0 (Evidence S7.1).
    /// </summary>
    public IReadOnlyList<string> Warnings { get; init; } = [];
}

/// <summary>Offline mode refused a request that would have gone to the network (datacache <c>OfflineError</c>, Evidence S11.4).</summary>
public sealed class ResourceOfflineException : IOException
{
    /// <summary>Creates the exception with the default message.</summary>
    public ResourceOfflineException() : base("The resource is not cached and offline mode is on.") { }

    /// <summary>Creates the exception with <paramref name="message"/>.</summary>
    public ResourceOfflineException(string message) : base(message) { }

    /// <summary>Creates the exception with <paramref name="message"/> and <paramref name="innerException"/>.</summary>
    public ResourceOfflineException(string message, Exception innerException) : base(message, innerException) { }
}

/// <summary>
/// The publisher's terms forbid an automatic download of this resource; the caller must obtain it and pass
/// <see cref="ResourceFetchOptions.ManualPath"/> (COSMIC, Evidence S8.1, S8.4).
/// </summary>
public sealed class ResourceLicenceException : InvalidOperationException
{
    /// <summary>Creates the exception with the default message.</summary>
    public ResourceLicenceException() : base("The publisher's licence does not allow an automatic download of this resource.") { }

    /// <summary>Creates the exception with <paramref name="message"/>.</summary>
    public ResourceLicenceException(string message) : base(message) { }

    /// <summary>Creates the exception with <paramref name="message"/> and <paramref name="innerException"/>.</summary>
    public ResourceLicenceException(string message, Exception innerException) : base(message, innerException) { }
}

/// <summary>The bytes do not match the expected digest (datacache <c>FileValidationError</c>, Evidence S11.5).</summary>
public sealed class ResourceIntegrityException : IOException
{
    /// <summary>Creates the exception with the default message.</summary>
    public ResourceIntegrityException() : base("The resource's digest does not match the expected value.") { }

    /// <summary>Creates the exception with <paramref name="message"/>.</summary>
    public ResourceIntegrityException(string message) : base(message) { }

    /// <summary>Creates the exception with <paramref name="message"/> and <paramref name="innerException"/>.</summary>
    public ResourceIntegrityException(string message, Exception innerException) : base(message, innerException) { }
}

/// <summary>The transfer itself failed: a refusing status, an authentication wall, or a body that broke its contract.</summary>
public sealed class ResourceDownloadException : IOException
{
    /// <summary>Creates the exception with the default message.</summary>
    public ResourceDownloadException() : base("The resource could not be downloaded.") { }

    /// <summary>Creates the exception with <paramref name="message"/>.</summary>
    public ResourceDownloadException(string message) : base(message) { }

    /// <summary>Creates the exception with <paramref name="message"/> and <paramref name="innerException"/>.</summary>
    public ResourceDownloadException(string message, Exception innerException) : base(message, innerException) { }
}

/// <summary>
/// The offline switch of datacache's <c>offline.py</c> (Evidence S11.4): an explicit value wins over the environment;
/// otherwise <c>DATACACHE_OFFLINE</c> then <c>OPENVAX_OFFLINE</c> are read, followed by this library's own
/// <c>SEQERON_OFFLINE</c>. Truthy values are <c>1/true/yes/on</c>, falsy <c>0/false/no/off</c> and the empty string,
/// case-insensitively; anything else raises instead of being guessed.
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public static class OfflineSwitch
{
    /// <summary>The environment variables that switch offline mode on, in the order datacache reads them (Evidence S11.4).</summary>
    public static IReadOnlyList<string> EnvironmentVariableNames { get; } = ["DATACACHE_OFFLINE", "OPENVAX_OFFLINE", "SEQERON_OFFLINE"];

    /// <summary>Resolves offline mode.</summary>
    /// <param name="explicitValue">The caller's explicit choice, or <see langword="null"/> to read the environment.</param>
    /// <param name="getEnv">Reads an environment variable; returns <see langword="null"/> when it is not set.</param>
    /// <returns><see langword="true"/> when no network request may be made.</returns>
    /// <exception cref="ArgumentException">An environment variable holds a value that is neither truthy nor falsy.</exception>
    public static bool Resolve(bool? explicitValue, Func<string, string?> getEnv)
    {
        ArgumentNullException.ThrowIfNull(getEnv);
        if (explicitValue is bool chosen) return chosen;

        foreach (string name in EnvironmentVariableNames)
        {
            string? raw = getEnv(name);
            if (raw is null) continue;
            return ParseFlag(raw, name);
        }

        return false;
    }

    private static bool ParseFlag(string raw, string name) => raw.Trim().ToLowerInvariant() switch
    {
        "1" or "true" or "yes" or "on" => true,
        "0" or "false" or "no" or "off" or "" => false,
        _ => throw new ArgumentException(
            $"Environment variable {name} has the value '{raw}', which is neither 1/true/yes/on nor 0/false/no/off/'' (datacache offline.py, Evidence S11.4).",
            nameof(raw)),
    };
}

/// <summary>
/// The catalogue of published reference resources of the neoantigen pipeline, with the facts read from the publishers
/// on 2026-12-23 (Evidence "Dataset: Resource inventory"). Release numbers are parameters, never a hard-coded
/// "latest": GENCODE's <c>latest_release/</c>, UniProt's <c>current_release/</c> and ClinVar's <c>clinvar.vcf.gz</c>
/// all move, and the old name then 404s (Evidence corner case 1).
/// </summary>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use. No resource is bundled with this library.</remarks>
public static class ResourceCatalog
{
    private const string GencodeDirectory = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_";
    private const string UniprotProteome = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/";
    private const string ClinvarDirectory = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/";
    private const string DbsnpDirectory = "https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/";
    private const string GnomadExomes = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/";
    private const string ImgtHlaDirectory = "https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/";
    private const string CosmicDirectory = "https://cancer.sanger.ac.uk/cosmic/file_download/GRCh38/cosmic/v105/";
    private const string MhcflurryAssets = "https://github.com/openvax/mhcflurry/releases/download/2.3.0/";
    private const string IedbExport = "https://www.iedb.org/downloader.php?file_name=doc/mhc_ligand_full_single_file.zip";

    /// <summary>GENCODE release 50 (June 2026), the release the Evidence recorded (S1.1).</summary>
    public const int GencodeRelease = 50;

    /// <summary>IPD-IMGT/HLA release from <c>release_version.txt</c>, verbatim "# version: IPD-IMGT/HLA 3.63.0" (Evidence S7.1).</summary>
    public const string ImgtHlaRelease = "3.63.0";

    /// <summary>GENCODE: "All the GENCODE project data is open access" (Evidence S2.1); no CC BY text was found (Evidence Assumptions 1).</summary>
    public static ResourceLicence GencodeLicence { get; } = new(
        "Open access (EMBL-EBI terms of use)",
        "\"All the GENCODE project data is open access\" (gencodegenes.org data_access, Evidence S2.1); the page links the EMBL-EBI terms of use, which were not opened, so no further licence is recorded; attribution is by citing GENCODE.",
        Redistributable: false, RequiresRegistration: false, MirroringDiscouraged: false);

    /// <summary>UniProt <c>LICENSE</c>, verbatim CC BY 4.0 and "may be copied and redistributed freely" (Evidence S3.4).</summary>
    public static ResourceLicence UniprotLicence { get; } = new(
        "CC BY 4.0",
        "\"We have chosen to apply the Creative Commons Attribution 4.0 International (CC BY 4.0) License to all copyrightable parts of our databases. All databases and documents in the UniProt FTP directory may be copied and redistributed freely\" (Evidence S3.4).",
        Redistributable: true, RequiresRegistration: false, MirroringDiscouraged: false);

    /// <summary>NCBI website and data usage policies (Evidence S4.5): no NCBI restriction, but submitters may claim rights.</summary>
    public static ResourceLicence NcbiLicence { get; } = new(
        "NCBI data usage policy",
        "\"NCBI itself places no restrictions on the use or distribution of the data contained therein\" but \"some submitters of the original data ... may claim patent, copyright, or other intellectual property rights\" (Evidence S4.5); not declared public domain.",
        Redistributable: false, RequiresRegistration: false, MirroringDiscouraged: false);

    /// <summary>gnomAD terms of use (Evidence S6.1): CC0 1.0, with a request for attribution and no re-identification.</summary>
    public static ResourceLicence GnomadLicence { get; } = new(
        "CC0 1.0",
        "\"The primary data from the gnomAD exomes and genomes are available free of restrictions under the Creative Commons Zero Public Domain Dedication\"; attribution requested, no re-identification, and some annotations (SpliceAI) carry CC BY-NC terms (Evidence S6.1).",
        Redistributable: true, RequiresRegistration: false, MirroringDiscouraged: false);

    /// <summary>IPD-IMGT/HLA <c>LICENCE.md</c> (Evidence S7.5): CC BY-ND, and mirroring is explicitly opposed.</summary>
    public static ResourceLicence ImgtHlaLicence { get; } = new(
        "CC BY-ND",
        "\"We have chosen to apply the Creative Commons Attribution-NoDerivs License to all copyrightable parts of our databases\"; \"We are strongly opposed to the mirroring of the data\"; a modified version needs permission first (Evidence S7.5). Cite Barker DJ et al., Nucleic Acids Res 2026;54(D1):D1152-D1158.",
        Redistributable: false, RequiresRegistration: false, MirroringDiscouraged: true);

    /// <summary>COSMIC licensing (Evidence S8.1): registration for everyone, a commercial licence for commercial use.</summary>
    public static ResourceLicence CosmicLicence { get; } = new(
        "COSMIC academic / commercial licence",
        "\"All users must be registered\"; \"COSMIC data is free for the academic community\"; R&D in a commercial setting, commercial products and patient services \"require a commercial licence\" (Evidence S8.1).",
        Redistributable: false, RequiresRegistration: true, MirroringDiscouraged: false);

    /// <summary>IEDB export page JSON-LD <c>dcterms:license</c> (Evidence S9.1).</summary>
    public static ResourceLicence IedbLicence { get; } = new(
        "CC BY 4.0",
        "The database-export page's JSON-LD records \"http://purl.org/dc/terms/license\": \"https://creativecommons.org/licenses/by/4.0/\" (Evidence S9.1); the human-readable terms page could not be read and is not cited.",
        Redistributable: true, RequiresRegistration: false, MirroringDiscouraged: false);

    /// <summary>MHCflurry <c>LICENSE</c> and PyPI <c>license_expression</c> (Evidence S10.1).</summary>
    public static ResourceLicence MhcflurryLicence { get; } = new(
        "Apache-2.0",
        "The sdist's LICENSE is the Apache License 2.0 text and PyPI records license_expression: Apache-2.0; the trained weights are distributed by the same project (Evidence S10.1).",
        Redistributable: true, RequiresRegistration: false, MirroringDiscouraged: false);

    // GENCODE release-directory files: the name pattern of S1.5 and the exact Content-Length of S1.4 (release 50 only).
    private sealed record GencodeFile(string Id, string NameTemplate, long? SizeAtRecordedRelease);

    private static readonly GencodeFile[] GencodeFiles =
    [
        new("gencode.annotation.gtf", "gencode.v{N}.annotation.gtf.gz", 124527720L),
        new("gencode.pc_translations", "gencode.v{N}.pc_translations.fa.gz", null),
        // The genome FASTA carries no release number: it is GRCh38, bound to the release by its directory (Evidence S1.5).
        new("grch38.primary_assembly", "GRCh38.primary_assembly.genome.fa.gz", 845635028L),
    ];

    private static readonly IReadOnlyList<ResourceDescriptor> Catalogue = BuildCatalogue();
    private static readonly Dictionary<string, ResourceDescriptor> ById =
        Catalogue.ToDictionary(d => d.Id, StringComparer.Ordinal);

    /// <summary>Every descriptor of the inventory, at the releases recorded in the Evidence on 2026-12-23.</summary>
    public static IReadOnlyList<ResourceDescriptor> All => Catalogue;

    /// <summary>Looks a descriptor up by its catalogue id.</summary>
    /// <param name="id">A catalogue id such as <c>uniprot.human.proteome</c>.</param>
    /// <returns>The descriptor.</returns>
    /// <exception cref="KeyNotFoundException">No resource has that id.</exception>
    public static ResourceDescriptor Get(string id) =>
        ById.TryGetValue(id, out var descriptor)
            ? descriptor
            : throw new KeyNotFoundException($"Unknown resource id '{id}'. Known ids: {string.Join(", ", ById.Keys)}.");

    /// <summary>
    /// Builds a GENCODE-release descriptor for an arbitrary release number. The release is substituted into both the
    /// directory and the file name (<c>release_{N}/gencode.v{N}....</c>, Evidence S1.1/S1.5), so an old release keeps
    /// working while the <c>latest_release/</c> alias moves on.
    /// </summary>
    /// <param name="id">One of <c>gencode.annotation.gtf</c>, <c>gencode.pc_translations</c>, <c>grch38.primary_assembly</c>.</param>
    /// <param name="release">The GENCODE release number, for example 50.</param>
    /// <returns>The descriptor for that release.</returns>
    /// <exception cref="KeyNotFoundException">The id is not a file of the GENCODE release directory.</exception>
    public static ResourceDescriptor Gencode(string id, int release)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(release);
        var template = GencodeFiles.FirstOrDefault(f => string.Equals(f.Id, id, StringComparison.Ordinal))
            ?? throw new KeyNotFoundException(
                $"'{id}' is not a GENCODE release file. Known ids: {string.Join(", ", GencodeFiles.Select(f => f.Id))}.");

        string directory = $"{GencodeDirectory}{release}/";
        string fileName = template.NameTemplate.Replace("{N}", release.ToString(), StringComparison.Ordinal);
        return new ResourceDescriptor(template.Id, release.ToString(), fileName, new Uri(directory + fileName),
            release == GencodeRelease ? template.SizeAtRecordedRelease : null, null,
            ChecksumFormat.Untagged, new Uri(directory + "MD5SUMS"), GencodeLicence,
            AutoDownloadAllowed: true, SupportsRangeResume: true);
    }

    private static IReadOnlyList<ResourceDescriptor> BuildCatalogue()
    {
        var all = new List<ResourceDescriptor>();
        foreach (var file in GencodeFiles)
            all.Add(Gencode(file.Id, GencodeRelease));

        // UniProt: size and md5 come from RELEASE.metalink and were confirmed against the HTTPS Content-Length (Evidence S3.2).
        all.Add(new ResourceDescriptor("uniprot.human.proteome", "2026_04", "UP000005640_9606.fasta.gz",
            new Uri(UniprotProteome + "UP000005640_9606.fasta.gz"), 7740211L,
            new ChecksumPin(ChecksumAlgorithm.Md5, "90bbb81def853de76e402571f730d27c", null),
            ChecksumFormat.Metalink, new Uri(UniprotProteome + "RELEASE.metalink"), UniprotLicence, true, true));

        // ClinVar: the dated copy is the stable one; clinvar.vcf.gz is replaced weekly (Evidence S4.1).
        all.Add(new ResourceDescriptor("clinvar.vcf.grch38", "20261221", "clinvar_20261221.vcf.gz",
            new Uri(ClinvarDirectory + "clinvar_20261221.vcf.gz"), null, null,
            ChecksumFormat.Untagged, new Uri(ClinvarDirectory + "clinvar_20261221.vcf.gz.md5"), NcbiLicence, true, true));

        // dbSNP build 157: 29552227779 bytes (Evidence S5.2); the .md5 holds the bare local name (Evidence S5.3).
        all.Add(new ResourceDescriptor("dbsnp.vcf.grch38", "b157", "GCF_000001405.40.gz",
            new Uri(DbsnpDirectory + "GCF_000001405.40.gz"), 29552227779L, null,
            ChecksumFormat.Untagged, new Uri(DbsnpDirectory + "GCF_000001405.40.gz.md5"), NcbiLicence, true, true));

        // gnomAD v4.1 exomes: per-chromosome shards, no checksum file - the md5 arrives base64-encoded in x-goog-hash (Evidence S6.3, S6.4).
        foreach (string chromosome in GnomadChromosomes())
        {
            string fileName = $"gnomad.exomes.v4.1.sites.{chromosome}.vcf.bgz";
            all.Add(new ResourceDescriptor($"gnomad.exomes.vcf.{chromosome}", "4.1", fileName,
                new Uri(GnomadExomes + fileName), null, null, null, null, GnomadLicence, true, true));
        }

        // IPD-IMGT/HLA: BSD-tagged md5checksum.txt; sizes and digests verified against the real bytes (Evidence S7.1-7.3).
        all.Add(ImgtFile("imgthla.hla_prot", "hla_prot.fasta", 14965890L, "d760405788f614bb43fc90e59228eab7"));
        all.Add(ImgtFile("imgthla.hla_nuc", "hla_nuc.fasta", 43164140L, "d439f282973168f0b2c12508e277c870"));
        all.Add(ImgtFile("imgthla.allelelist", "Allelelist.txt", null, "a12bfb4eba8525ce89884c5bb944c178"));
        all.Add(ImgtFile("imgthla.hla_dat", "hla.dat.zip", null, "d854cf6b3b63a12e3de178aa411c7d35"));

        // COSMIC v105: registration-only, so the catalogue never offers an automatic download (Evidence S8.2, S8.4).
        // The page publishes sha256/sha1/md5 but only an approximate size ("9.8 MB"), so no pin is recorded here:
        // a SHA-256 pin must carry an exact size (Evidence S10.3) and the exact byte count was not obtainable.
        all.Add(CosmicFile("cosmic.cancer_gene_census", "cancer_gene_census.csv"));
        all.Add(CosmicFile("cosmic.breakpoints_tsv", "Cosmic_Breakpoints_Tsv_v105_GRCh38.tar"));

        // IEDB: no Content-Length, no ETag, no Accept-Ranges, no published checksum (Evidence S9.2-9.3).
        all.Add(new ResourceDescriptor("iedb.mhc_ligand_full", "2026-12-20", "mhc_ligand_full_single_file.zip",
            new Uri(IedbExport), null, null, null, null, IedbLicence, AutoDownloadAllowed: true, SupportsRangeResume: false));

        // MHCflurry 2.3.0 weight packs: sha256 and size pinned together in downloads.yml (Evidence S10.2-10.3);
        // the GitHub release asset redirects to a signed URL and honours Range (Evidence S10.5).
        all.Add(MhcflurryPack("mhcflurry.models_class1_presentation", "models_class1_presentation.20260928.tar.bz2",
            "768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db", 160356140L));
        all.Add(MhcflurryPack("mhcflurry.models_class1_pan", "models_class1_pan.selected.20260928.tar.bz2",
            "cad3f90a84ef532b72758c00e98513421de3a74d2e0c81bfe1c3de46565d05ef", 180934105L));
        all.Add(MhcflurryPack("mhcflurry.models_class1_processing", "models_class1_processing.selected.20260928.tar.bz2",
            "a5d8fcd8836a97628db51b4b31098a27e0f16b4b8536a3e3312ea14a6afa75a4", 177897116L));

        return all;
    }

    /// <summary>The 24 gnomAD shard chromosomes: 22 autosomes plus X and Y (Evidence S6.4).</summary>
    private static IEnumerable<string> GnomadChromosomes() =>
        Enumerable.Range(1, 22).Select(i => "chr" + i.ToString()).Concat(["chrX", "chrY"]);

    private static ResourceDescriptor ImgtFile(string id, string fileName, long? size, string md5) =>
        new(id, ImgtHlaRelease, fileName, new Uri(ImgtHlaDirectory + fileName), size,
            new ChecksumPin(ChecksumAlgorithm.Md5, md5, null), ChecksumFormat.Tagged,
            new Uri(ImgtHlaDirectory + "md5checksum.txt"), ImgtHlaLicence,
            AutoDownloadAllowed: true, SupportsRangeResume: true);

    private static ResourceDescriptor CosmicFile(string id, string fileName) =>
        new(id, "v105", fileName, new Uri(CosmicDirectory + fileName), null, null,
            ChecksumFormat.CosmicJson, null, CosmicLicence,
            AutoDownloadAllowed: false, SupportsRangeResume: false);

    private static ResourceDescriptor MhcflurryPack(string id, string fileName, string sha256, long size) =>
        new(id, "2.3.0", fileName, new Uri(MhcflurryAssets + fileName), size,
            new ChecksumPin(ChecksumAlgorithm.Sha256, sha256, size), null, null, MhcflurryLicence,
            AutoDownloadAllowed: true, SupportsRangeResume: true);
}
