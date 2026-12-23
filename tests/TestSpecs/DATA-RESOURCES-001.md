# Test Specification: DATA-RESOURCES-001

**Test Unit ID:** DATA-RESOURCES-001
**Area:** Infrastructure (resource providers)
**Algorithm:** Resource provider layer: descriptors, checksum-manifest parsing and verification, local cache with atomic `.partial` publish, resumable ranged download, offline mode, manual supply, licence gate (GENCODE, GRCh38, UniProt, gnomAD, dbSNP, ClinVar, COSMIC, IEDB, IPD-IMGT/HLA, MHCflurry weights)
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use. Every test uses an injected `HttpMessageHandler` and a temp directory: no network, no wall clock, no file outside the test directory.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

Full text, verbatim extracts and access dates: `docs/Evidence/DATA-RESOURCES-001-Evidence.md` (source ids S1-S13 below refer to it).

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S12 | RFC 9110 HTTP Semantics (STD 97): 8.8.3.2, 13.1.5, 14.1.2, 14.2, 14.3, 14.4, 15.3.7, 15.5.17 | 1 | https://www.rfc-editor.org/rfc/rfc9110.txt | 2026-12-23 |
| S13 | GNU coreutils manual, md5sum / cksum output modes | 2 | https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html | 2026-12-23 |
| S1 | GENCODE release 50 directory, `MD5SUMS` | 2 | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/ | 2026-12-23 |
| S3 | UniProt reference proteome `RELEASE.metalink` | 2 | https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/RELEASE.metalink | 2026-12-23 |
| S4/S5 | NCBI ClinVar `.md5`, dbSNP build 157 `.md5` / `CHECKSUMS` | 2 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/ ; https://ftp.ncbi.nlm.nih.gov/snp/latest_release/VCF/ | 2026-12-23 |
| S6 | gnomAD terms (CC0), GCS `x-goog-hash` | 2 | https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md | 2026-12-23 |
| S7 | IPD-IMGT/HLA `md5checksum.txt`, `LICENCE.md` (CC BY-ND, no mirroring) | 2 | https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ | 2026-12-23 |
| S8 | COSMIC licensing and download | 2 | https://www.cosmickb.org/licensing/ | 2026-12-23 |
| S9 | IEDB database export (CC BY 4.0, no Range support, no checksum) | 2 | https://www.iedb.org/database_export_v3.php | 2026-12-23 |
| S10 | MHCflurry 2.5.45 sdist: `downloads.yml`, `downloads.py` (Apache-2.0) | 3 | https://pypi.org/project/mhcflurry/ | 2026-12-23 |
| S11 | datacache 2.0.0 sdist: `resume.py`, `offline.py`, `bundle_store.py` (Apache-2.0) | 3 | https://pypi.org/project/datacache/ | 2026-12-23 |

### 1.2 Key Evidence Points

1. Checksum manifests come in six publisher layouts: GNU untagged `hex␠␠name` and binary `hex␠*name` (S1.2, S13.1), BSD tagged `MD5 (name) = hex` (S7.1, S13.2), untagged with a server path (ClinVar, S4.2), untagged with a bare local name (dbSNP, S5.3), Metalink 3.0 XML (UniProt, S3.2), JSON sha1/sha256/md5 (COSMIC, S8.3); gnomAD publishes a base64 md5 in the `x-goog-hash` header (S6.3).
2. IMGT `md5checksum.txt` lists itself with the empty-input MD5 `d41d8cd98f00b204e9800998ecf8427e`; this line can never verify (S7.1).
3. RFC 9110: a server MAY ignore Range (14.2); `If-Range` with a stale validator yields a full 200 (13.1.5); a weak ETag MUST NOT be sent in `If-Range`; an invalid `Content-Range` (last < first, or complete-length <= last) MUST NOT be recombined (14.4); 416 carries `bytes */len` (14.4).
4. datacache: resume needs a known size and a strong ETag or a pinned sha256; a 206 must match `(offset, size-1, size)` exactly; 200 truncates; 416 restarts; excess bytes abort; failed refresh leaves the destination unchanged; offline env values `1/true/yes/on` / `0/false/no/off/""`, anything else raises, explicit `false` wins (S11).
5. MHCflurry pins sha256 and size together or not at all (S10.3); COSMIC is registration-only (S8); IMGT/HLA is CC BY-ND and mirroring is discouraged (S7.5); gnomAD is CC0 (S6.1).

### 1.3 Documented Corner Cases

Evidence "Documented Corner Cases": aliases that move (GENCODE `latest_release`, UniProt `current_release`, ClinVar `clinvar.vcf.gz`), the IMGT self entry and release mismatch (`Alignments_Rel_3660.zip` vs 3.63.0), ClinVar server-path names, COSMIC 302 to login then 200 `text/html`, IEDB ignores Range (200, 331 MB, no length), GitHub signed redirects, unreliable Content-Type, ETag that is not a hash, huge files.

### 1.4 Known Failure Modes / Pitfalls

1. Treating HTTP 200 as file success (COSMIC login page) — S8.2.
2. Comparing the md5 name column with the local file name (ClinVar) — S4.2.
3. Sending a weak ETag or a bare Range with a mismatching start into an append — S12.3, S12.6.
4. Publishing a partial or corrupt file under the final name — S11.5.
5. Hard-coding a "latest" release — S1.1, S3.1, S4.1.

---

## 2. Canonical Methods Under Test

Proposed public API (file `src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/ResourceProviders.cs`; namespace `Seqeron.Genomics.Infrastructure`; additive; no `unsafe`; repository check 2026-12-23: no hashing or HTTP helper exists in `src/Seqeron` outside SuffixTree, so `System.Security.Cryptography` and `System.Net.Http` are used directly; the project is a plain `net10.0` library with `Nullable` and `ImplicitUsings`). Names are a proposal; the tests assert behaviour, not file-name spelling (Evidence Assumptions 3).

```csharp
public enum ChecksumAlgorithm { Md5, Sha1, Sha256 }
public enum ChecksumFormat { Untagged, Tagged, Metalink, CosmicJson }

public sealed record ChecksumEntry(string Name, ChecksumAlgorithm Algorithm, string Digest,
    bool Binary = false, bool IsSelf = false, long? Size = null);
public sealed record ChecksumPin(ChecksumAlgorithm Algorithm, string Digest, long? Size);   // sha256 + size pinned together or not at all (S10.3)

public sealed record ResourceLicence(string Name, string Statement, bool Redistributable,
    bool RequiresRegistration, bool MirroringDiscouraged);

public sealed record ResourceDescriptor(string Id, string Release, string FileName, Uri? Url,
    long? Size, ChecksumPin? Checksum, ChecksumFormat? ManifestFormat, Uri? ManifestUrl,
    ResourceLicence Licence, bool AutoDownloadAllowed, bool SupportsRangeResume);

public static class ResourceCatalog                      // Evidence "Resource inventory"; release is a parameter, never "latest"
{
    public static IReadOnlyList<ResourceDescriptor> All { get; }
    public static ResourceDescriptor Get(string id);                       // KeyNotFoundException if unknown
    public static ResourceDescriptor Gencode(string id, int release);      // e.g. ("gencode.annotation.gtf", 50)
}

public static class ChecksumManifest
{
    public static IReadOnlyList<ChecksumEntry> Parse(ChecksumFormat format, string text, string? manifestName = null);
    public static IReadOnlyList<ChecksumEntry> ParseUntagged(string text, string? manifestName = null);   // two-space, " *", escaped names
    public static IReadOnlyList<ChecksumEntry> ParseTagged(string text, string? manifestName = null);     // MD5 (name) = hex ; entry named manifestName => IsSelf
    public static IReadOnlyList<ChecksumEntry> ParseMetalink(string xml);
    public static ChecksumEntry ParseCosmicJson(string json);                                            // sha256 > sha1 > md5
    public static string ParseGoogHashMd5Hex(string xGoogHashHeader);                                    // base64 md5 -> lower hex
}

public static class ChecksumVerifier
{
    public static string ComputeHex(ReadOnlySpan<byte> data, ChecksumAlgorithm algorithm);
    public static Task<string> ComputeHexAsync(Stream stream, ChecksumAlgorithm algorithm, CancellationToken ct = default);  // streaming
    public static Task<bool> VerifyFileAsync(string path, ChecksumAlgorithm algorithm, string expectedHex, CancellationToken ct = default);
}

public static class HttpRangeRules                        // pure RFC 9110 rules, no I/O
{
    public static bool StrongEquals(string etagA, string etagB);                                        // 8.8.3.2
    public static ContentRangeInfo ParseContentRange(string? value);                                    // 14.4
    public static bool AcceptsAppend(ContentRangeInfo cr, long offset, long expectedSize);              // exact (offset, size-1, size)
    public static ResumePlan PlanRequest(long partialLength, long? expectedSize, string? etag,
        string? lastModified, bool sha256Pinned, string? acceptRanges);                                 // Mode Full|Range, Range, IfRange
    public static ResponseAction ClassifyResponse(long offset, long expectedSize, int status, string? contentRange);
}

public static class OfflineSwitch
{
    public static bool Resolve(bool? explicitValue, Func<string, string?> getEnv);                      // keys OPENVAX_OFFLINE, DATACACHE_OFFLINE, SEQERON_OFFLINE; invalid => ArgumentException
}

public sealed class ResourceCache                        // directory cache; <root>/<id>/<release>/<fileName> + <fileName>.partial + metadata
{
    public ResourceCache(string root);
    public string? TryGetVerified(ResourceDescriptor d, ChecksumPin? expected);                         // null if absent; throws ResourceIntegrityException if present but corrupt
    public string Register(ResourceDescriptor d, string localPath, ChecksumPin? expected);              // manual supply: verify, then atomic copy in
}

public sealed record ResourceFetchOptions(bool? Offline = null, bool Force = false, string? ManualPath = null,
    ChecksumPin? ExpectedOverride = null, Func<string, string?>? GetEnvironmentVariable = null);

public sealed class ResourceFetcher                       // HttpClient is caller-owned and injectable (HttpMessageHandler in tests)
{
    public ResourceFetcher(ResourceCache cache, HttpClient http);
    public Task<ResourceFile> FetchAsync(ResourceDescriptor d, ResourceFetchOptions? options = null, CancellationToken ct = default);
}
public sealed record ResourceFile(string Path, ChecksumStatus Status, string Release, Uri? FinalUrl);   // Verified | Unverified
public enum ChecksumStatus { Verified, Unverified }

public sealed class ResourceOfflineException : IOException { }
public sealed class ResourceLicenceException : InvalidOperationException { }
public sealed class ResourceIntegrityException : IOException { }
public sealed class ResourceDownloadException : IOException { }
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `Parse*` (six layouts) | `ChecksumManifest` | Canonical | S1, S3, S4, S5, S6, S7, S8, S13 |
| `ComputeHex`, `ComputeHexAsync`, `VerifyFileAsync` | `ChecksumVerifier` | Canonical | known answers (oracle); streaming = one-shot |
| `StrongEquals`, `ParseContentRange`, `AcceptsAppend`, `PlanRequest`, `ClassifyResponse` | `HttpRangeRules` | Canonical | RFC 9110 tables (oracle B) |
| `Resolve` | `OfflineSwitch` | Canonical | S11.4 |
| `ResourceCatalog.Get` / `All` | `ResourceCatalog` | Canonical | descriptor facts S1-S10 |
| `FetchAsync` | `ResourceFetcher` | Canonical | atomic publish, resume, restart, offline, licence gate, auth wall, redirect |
| `TryGetVerified`, `Register` | `ResourceCache` | Canonical | cache hit, corruption, manual supply |
| exception types | all | Internal | tested through the canonical methods |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Streaming and one-shot digests of the same bytes are equal; both equal the hashlib / coreutils digest | Yes | oracle A `digest` rows; S13 |
| INV-2 | The final cache path never exists unless the file there passed verification (or the descriptor is `Unverified` by design: no checksum published) | Yes | S11.5 |
| INV-3 | A failed or cancelled fetch leaves any pre-existing verified file byte-identical | Yes | S11.3, S11.5 |
| INV-4 | An `If-Range` header is never sent without `Range`, and never carries a weak ETag | Yes | S12.3 (13.1.5 MUST NOT) |
| INV-5 | A 206 body is appended only when its `Content-Range` is `bytes <offset>-<size-1>/<size>`; otherwise the partial is discarded | Yes | S12.6 (14.4), S11.2 |
| INV-6 | A ranged request is made only with a known size and (strong ETag or pinned sha256) | Yes | S11.1, S11.3 |
| INV-7 | `RequiresRegistration` or `!AutoDownloadAllowed` descriptors never reach the handler | Yes | S8.4 |
| INV-8 | Offline mode never reaches the handler; cache hits and local paths still work | Yes | S11.4 |
| INV-9 | The bytes on disk never exceed the declared size | Yes | S11.2 |
| INV-10 | `ChecksumPin` has sha256 and size together or neither (when `Algorithm=Sha256` for a published pin) | Yes | S10.3 |
| INV-11 | Parsers are independent of HTTP Content-Type and of the server-side name column of the digest | Yes | Evidence corner case 7, S4.2 |
| INV-12 | Cache layout names, metadata file name and `.partial` spelling | No | **ASSUMPTION** A1 (design choice, Evidence Assumptions 3); behaviour is tested, not spelling |

---

## 4. Test Cases

Oracle files (Python hashlib/base64/xml/coreutils and RFC hand tables, `tools/review/oracles/B29/data_resources_oracle.py`), loaded with `OracleData.ReadRows`:
`Resources/data_resources_checksum_formats.jsonl.gz` (kinds `digest`, `manifest`, `cosmic_json`, `goog_hash`) and `Resources/data_resources_http_range_tables.jsonl.gz` (kinds `strong_compare`, `content_range`, `server`, `plan`, `response`). The csproj needs two `EmbeddedResource` lines for them (U4).

Test helper (test code, not production): `ScriptedHandler : HttpMessageHandler` records every request (method, URI, `Range`, `If-Range`) and answers from a queue or from a server model that implements the oracle `server` rows (RFC 14.1.2/13.1.5); `TempDir`.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Untagged GENCODE | each line of oracle manifest `gencode_real_lines`; `f25f0f9bd705f8374a9993382cb424b3  gencode.v50.tRNAs.gtf.gz` | 5 entries (Md5, name, digest as in the row); first = `2d273848c6068682fabea72fae4896a9`, `gencode.v50.annotation.gtf.gz`; `Binary=false` | Ev S1.2, S13.1; oracle `gencode_real_lines` |
| M2 | Untagged binary mode | oracle `untagged_binary_star`: `<md5> *reads.bin` | name `reads.bin` (no leading `*`), `Binary=true`, digest = hashlib md5 of bytes 0..255 | Ev S13.1; oracle |
| M3 | Tagged IMGT | oracle `imgt_real_lines`: `MD5 (hla_prot.fasta) = d760405788f614bb43fc90e59228eab7` etc. | 6 entries; `hla_prot.fasta` -> `d760405788f614bb43fc90e59228eab7`, `LICENCE.md` -> `cdf14fc241b51d7bdab12bbba0791e78` | Ev S7.1, S13.2; oracle |
| M4 | IMGT self entry | `ParseTagged(text, "md5checksum.txt")` on `imgt_real_lines` and `imgt_synthetic_with_self` | exactly the entry `md5checksum.txt` has `IsSelf=true` (digest `d41d8cd98f00b204e9800998ecf8427e`); verifier skips `IsSelf` entries; the manifest's real md5 (`selfActualMd5`) differs from the listed digest | Ev S7.1; oracle `selfActualMd5` |
| M5 | ClinVar server-path line | oracle `clinvar_real_line` / `clinvar_synthetic` | parsed digest `3ff83d17c5065a9383467ffe9baa48dc`; the file `clinvar_syn.vcf.gz` verifies by digest alone although the name column is `/netmnt/.../clinvar_20261221_papu.vcf.gz`; lookup by `basename` also works | Ev S4.2 |
| M6 | dbSNP bare names | oracle `dbsnp_real_lines` | `6a6f313e92a39c337571174dad12cfe1` / `GCF_000001405.40.gz`, `ba10bcbae4f0ad9b01244efdd564d6e2` / `GCF_000001405.40.gz.tbi` | Ev S5.3 |
| M7 | Known-answer digests | each oracle `digest` row (empty, `abc`, fasta, bytes 0..255, gtf, vcf): `ComputeHex` for Md5/Sha1/Sha256; `ComputeHexAsync` over a stream with 3-byte chunks; `VerifyFileAsync` | all equal the row values; MD5("") = `d41d8cd98f00b204e9800998ecf8427e`, MD5("abc") = `900150983cd24fb0d6963f7d28e17f72` (RFC 1321); lower-case hex; `VerifyFileAsync` true; wrong digest false | Ev S7.1, S13; oracle `digest` (hashlib = md5sum/sha256sum) |
| M8 | Digest mismatch | fetch whose body digest differs from the pin | `ResourceIntegrityException`; no file at the final path; a previously cached file for the same descriptor is byte-identical afterwards; no `.partial` left | Ev S11.5, S4.3; INV-2/3 |
| M9 | End-to-end per format | for every oracle manifest row with `files`: serve manifest + bodies from `ScriptedHandler`; descriptor with `ManifestUrl`/`ManifestFormat` | each file fetched and `Verified`; file bytes = `body_hex`; a one-bit-flipped body of each fails with `ResourceIntegrityException` | Ev S1, S3, S4, S5, S7, S13; oracle manifests |
| M10 | Atomic publish | handler body stalls then throws after half the bytes; then a normal run | during the stalled transfer and after the failure `File.Exists(finalPath)` is false and the `.partial` exists; after success final = full content, `.partial` gone | Ev S11.5; INV-2 |
| M11 | Resume request plan | every oracle `plan` row (13 rows) through `HttpRangeRules.PlanRequest` | `Mode`, `Range`, `IfRange` exactly as in the row (e.g. offset 100 + strong ETag `"e45c82-65de2506a7f7e"` -> `bytes=100-` + that ETag; weak ETag without sha256 -> Full; unknown size -> Full; offset >= size -> Full; `Accept-Ranges: none` -> Full) | RFC 9110 13.1.5, 14.3; Ev S11.1-11.3; oracle `plan` |
| M12 | Request shape on the wire | `FetchAsync` with a 100-byte `.partial` and strong ETag in metadata; record the request | `Range: bytes=100-` and `If-Range: "<etag>"`; with no partial: neither header; with weak stored ETag: no `If-Range` ever; no request has `If-Range` without `Range` | RFC 9110 13.1.5 (two MUST NOT); INV-4; Ev S11.2 |
| M13 | Content-Range table | every oracle `content_range` row (18 rows) through `ParseContentRange` + `AcceptsAppend(offset, 14965890)` | `Syntax`, `First`, `Last`, `Complete`, `Valid`, `Accept` as in the row (`bytes 100-14965889/14965890`@100 accept; `bytes 101-199/...` no; `bytes 199-100/...` invalid; `bytes 100-199/100` invalid; `bytes 100-199/*` valid but not accepted; `bytes */N` unsatisfied-range) | RFC 9110 14.4; Ev S12.6, S11.2; oracle `content_range` |
| M14 | 206 append | partial = first 100 bytes of a synthetic body, server model answers `bytes=100-` with 206 `bytes 100-(N-1)/N` | final file = full body, digest = oracle; exactly one request made | RFC 9110 14.2; Ev S7.4; INV-5 |
| M15 | Response classification table | every oracle `response` row (13 rows) through `ClassifyResponse(100, 14965890, status, contentRange)` | `append` / `discard_restart` / `replace_with_full` / `fail` as in the row (206 wrong start -> discard_restart; 200 -> replace_with_full; 416 -> discard_restart; 404/500/304/412 -> fail) | RFC 9110 14.4, 15.3.7, 15.5.17; Ev S11.2; oracle `response` |
| M16 | 206 with wrong Content-Range | server answers 206 `bytes 0-(N-1)/N` (start != offset) | partial discarded, one fresh request without `Range` from byte 0, final file correct; the wrong bytes are never appended | RFC 9110 14.4; INV-5 |
| M17 | 200 to a ranged request | server model with stale `If-Range` (oracle `server` row 3) or ignoring Range (IEDB, Ev S9.2) answers 200 full body | partial truncated, final = exactly the full body (not partial + body), digest verified | RFC 9110 14.2, 13.1.5; Ev S7.4, S9.2; oracle `server` |
| M18 | 416 | server answers 416 `Content-Range: bytes */N` to `bytes=offset-` | partial discarded, a new request from 0 without `Range` follows, final correct | RFC 9110 14.4; Ev S7.4, S11.2; oracle `server` row 4 |
| M19 | Resume refusal | stored partial but only `Last-Modified` known and no pinned sha256 (NCBI case); and a descriptor with unknown size | no request carries `Range`; full download from 0; final correct | Ev S11.1, S11.3, S4.1; INV-6 |
| M20 | Size guard, long | body longer than declared `Size` | `ResourceDownloadException` (exceeds expected size); `.partial` deleted; no final file | Ev S11.2; INV-9 |
| M21 | Size guard, short | body shorter than declared (connection closes early) | `ResourceDownloadException`/`IOException`; `.partial` kept with the received bytes; no final file; a second run resumes (M12 shape) and succeeds | Ev S11.2 |
| M22 | Offline switch values | `OfflineSwitch.Resolve(null, env)` for `1,true,yes,on` and `0,false,no,off,""` (case-insensitive) in `OPENVAX_OFFLINE` and `DATACACHE_OFFLINE`; `maybe` | true / false; `maybe` -> `ArgumentException`; `Resolve(false, env with "1")` = false; `Resolve(true, empty env)` = true | Ev S11.4 |
| M23 | Offline fetch | `Offline=true` and an uncached descriptor with an https URL | `ResourceOfflineException` with **zero** handler calls; likewise for http, ftp, ftps URLs | Ev S11.4; INV-8 |
| M24 | Offline cache hit and local path | `Offline=true`; (a) verified file already in cache; (b) `ManualPath` | both returned, zero handler calls | Ev S11.4; INV-8 |
| M25 | Manual supply | `ManualPath` + `ExpectedOverride` sha256 matching: file registered in the cache, zero handler calls, `Verified`; wrong digest -> `ResourceIntegrityException`, nothing registered; non-existent path -> `FileNotFoundException` naming the path | as stated | Ev S10.4, S8.4 |
| M26 | COSMIC licence gate | descriptor `cosmic.*` (via `ResourceCatalog.Get`): `RequiresRegistration=true`, `AutoDownloadAllowed=false`, `Redistributable=false`; `FetchAsync` without `ManualPath` | `ResourceLicenceException` **before any request** (zero handler calls); with `ManualPath` it works | Ev S8.1, S8.4; INV-7 |
| M27 | Auth wall | handler answers `302 Location: /cosmic/login` then `200 text/html` for a non-HTML descriptor (redirect followed by the client) | `ResourceDownloadException`/`ResourceIntegrityException`; nothing cached, no final file, no `.partial` | Ev S8.2 |
| M28 | Descriptor facts: files | `ResourceCatalog.Get("gencode.annotation.gtf")` v50: `Size` 124527720, URL ends `release_50/gencode.v50.annotation.gtf.gz`, manifest format Untagged; `grch38.primary_assembly` `Size` 845635028; `uniprot.human.proteome`: `Size` 7740211, md5 `90bbb81def853de76e402571f730d27c` (metalink); `dbsnp.vcf.grch38`: `Size` 29552227779; `iedb.mhc_ligand_full`: `Checksum` null, `SupportsRangeResume` false; `imgthla.hla_prot` manifest format Tagged | exactly these values | Ev S1.4, S3, S5.2, S9.2-3, S7.1 (Dataset: Resource inventory) |
| M29 | Descriptor facts: MHCflurry pin | `mhcflurry.models_class1_presentation`: sha256 `768e360832b3d45dfe9d5e8cde4ffcb90abdb87773ca65f3a86ba7cc20f614db`, `Size` 160356140, `SupportsRangeResume` true; constructing a sha256 pin without size (or size without sha256) is rejected (`ArgumentException`) | exactly these values / rejection | Ev S10.2-3 |
| M30 | Descriptor facts: licences | gnomAD `Name` = CC0 1.0 and `Redistributable=true`; IMGT/HLA CC BY-ND, `MirroringDiscouraged=true`, `Redistributable=false`; UniProt CC BY 4.0; IEDB CC BY 4.0; MHCflurry Apache-2.0; GENCODE recorded as open access / EMBL-EBI terms, **not** CC BY 4.0 | exactly these values | Ev S6.1, S7.5, S3.1, S9.1, S10.1, S2.2 |
| M31 | Redirect | `302` to a different host (GitHub signed URL style), then `206`/`200` | followed; validators (ETag/size) taken from the final response; the redirect URL is not stored as `ResourceFile.FinalUrl`-identity in the cache metadata (metadata keeps the descriptor URL) | Ev S10.5; INV-11 |
| M32 | Cache hit | file already cached and verified | returned with zero handler calls and `Verified` | Ev S11.5 |
| M33 | Corrupt cache | cached file whose digest no longer matches | `ResourceIntegrityException` (not silently replaced); with `Force=true` it is re-downloaded and replaced atomically | Ev S11.5 |
| M34 | Failed refresh keeps old | `Force=true`, server returns bad bytes | old verified file byte-identical afterwards | Ev S11.3, S11.5; INV-3 |
| M35 | Resume end-to-end (server model) | for every oracle `server` row that is a 206, simulate a partial of `start` bytes of a synthetic body of length 600 (model rows are scaled by the test: same formulae) | final file digest = hashlib digest of the whole body | RFC 9110 14.1.2; oracle `server` |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | gnomAD base64 md5 | oracle `goog_hash` rows (`md5=hIvk2FyVO8c6jk8MlwJqcg==` real; synthetic empty/abc/vcf; `crc32c=ImkCQA==,md5=...` order) | hex as in the row (`848be4d85c953bc73a8e4f0c97026a72` for the real one); a handler returning that `x-goog-hash` verifies the body | Ev S6.3 |
| S2 | Metalink | oracle `uniprot_metalink` | 2 entries: `UP000005640_9606.fasta.gz` size 7740211 md5 `90bbb81d...`; `SYN.fasta.gz`; default namespace handled | Ev S3.2 |
| S3 | COSMIC JSON | oracle `cosmic_checksums`, `cosmic_real_sha256` | sha256 preferred over sha1/md5 | Ev S8.3, S13.4 |
| S4 | Content-Type ignored | `.md5` served as `application/x-gzip` | still parsed as text | Ev S4.2 / corner case 7 |
| S5 | IEDB-style | no `Content-Length`/`ETag`/`Accept-Ranges`; Range answered 200; with a caller pin it verifies, without a pin `ChecksumStatus.Unverified` | as stated | Ev S9.2-3 |
| S6 | Accept-Ranges none / absent | `none` -> no ranged request; absent alone does not forbid when ETag strong | as stated | RFC 9110 14.3 |
| S7 | Weak ETag | `W/"x"` stored: no `If-Range` | covered on the wire | RFC 9110 13.1.5 |
| S8 | Disk space precheck | declared size > free space (injected `Func<string,long>` free-space probe) | early `IOException`, nothing written | Ev S1.4, S5.2, S6.2 sizes; **ASSUMPTION** A2 (probe seam shape) |
| S9 | Alias resolution | release `latest` resolved once, recorded in metadata; 404 for an old name is a clear `ResourceDownloadException` | as stated | Ev S1.1, S3.1 |
| S10 | Concurrency | two concurrent `FetchAsync` for one resource -> one download, one valid file | handler call count = 1 | Ev S11.5; **ASSUMPTION** A3 (in-process lock suffices) |
| S11 | Cancel | cancelled token | no final file, resumable `.partial` remains | Ev S11.5 |
| S12 | IMGT release mismatch | `Alignments_Rel_3660.zip` in the manifest vs `release_version.txt` 3.63.0 | surfaced as a warning in the result, not reconciled | Ev S7.1 |
| S13 | Parser rejects malformed | non-hex digest, wrong length for the algorithm, empty name, bare `\` | `FormatException` naming the line number | defensive; **ASSUMPTION** A4 (error type) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Escaped names | oracle `untagged_escaped_names` (names `a\b.txt`, `c<LF>d.txt`, produced by real md5sum) | decoded names equal the originals | Ev S13.3 |
| C2 | Multi-part | MHCflurry `part_urls` | parts concatenated in order, aggregate digest verified | Ev S10.2 |
| C3 | gnomAD shards | descriptor expands to 24 per-chromosome files | 24 descriptors with the `{chr}` pattern | Ev S6.4 |
| C4 | Last-Modified validator | oracle `plan` rows 6-7 (no ETag, sha256 pinned) | `If-Range` = date only when ETag absent | RFC 9110 13.1.5; Ev S11.3 |
| C5 | `StrongEquals` table | oracle `strong_compare` rows (7) | `W/"1"` vs `W/"1"` false; `"1"` vs `"1"` true | RFC 9110 8.8.3.2 |
| C6 | Real-network smoke | HEAD of `gencode.v50.tRNAs.gtf.gz`, `hla_prot.fasta` | marked, excluded from the fast tier | Ev S1, S7 |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests for a resource-provider layer exist (`src/Seqeron` has no download, cache or checksum helper outside SuffixTree; `docs/Validation/review-2026-09/DUP_MAP.md` lists none). The convention comes from the sibling `Unit/<Area>/` folders; `Unit/Infrastructure/` is new.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M35, S1-S13, C1-C6 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files** (`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/`, namespace `Seqeron.Genomics.Tests.Unit.Infrastructure`):
  - `ChecksumManifest_Parse_Tests.cs` — M1-M6, S1-S4, S13, C1
  - `ChecksumVerifier_Tests.cs` — M7, INV-1
  - `HttpRangeRules_Tests.cs` — M11, M13, M15, C4, C5, S6, S7
  - `OfflineSwitch_Resolve_Tests.cs` — M22
  - `ResourceCatalog_Get_Tests.cs` — M28-M30, C3
  - `ResourceFetcher_FetchAsync_Tests.cs` — M8-M10, M12, M14, M16-M21, M23-M27, M31-M35, S5, S8-S12, C2
  - `ResourceCache_Tests.cs` — M32, M33 (cache-level)
  - helper `Helpers/ScriptedHandler.cs`
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| (to be filled in U4/U8) | | |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M35 | ❌ Missing | pending U4 | |

**Total items:** 35 MUST (+13 SHOULD, 6 COULD)
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 54

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (after U5) | | |

---

## 6. Assumption Register

**Total assumptions:** 4 (none concerns external behaviour; all are interface or design seams)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | Cache layout, metadata file name and `.partial` suffix are an implementation choice (Evidence Assumptions 3); tests assert behaviour (no file under the final name before verification), not spelling | INV-12, M10 |
| A2 | The free-space probe is an injectable `Func<string,long>`; no external source fixes its shape | S8 |
| A3 | An in-process lock (per resource key) is sufficient for the concurrency requirement; datacache uses file locks across processes (S11.5), cross-process locking is out of scope | S10 |
| A4 | Malformed manifest lines raise `FormatException` (no source prescribes the type) | S13 |

---

## 7. Open Questions / Decisions

1. **Oracle limits.** The checksum-format and RFC tables are generated by an independent Python reference (hashlib, base64, `xml.etree`, coreutils, hand-coded RFC rules); the real published digests in the fixtures were verified against real bytes only where the Evidence says so (GENCODE tRNAs, IMGT `hla_prot.fasta`/`LICENCE.md`, ClinVar papu); the others are format fixtures (digest strings parsed, not re-hashed).
2. **gnomAD multi-GB, dbSNP 29.5 GB, MHCflurry 160 MB archives** are never fetched in tests; descriptor facts only (M28, M29).
3. **MHC-WEIGHTS-001 / HLA-DB-001** consume this layer; their descriptors (`mhcflurry.*`, `imgthla.*`) are part of the catalogue asserted here.
4. **GENCODE licence text:** the EBI terms page was not opened (Evidence Unreachable); the descriptor records only the GENCODE sentence (M30).
5. csproj: two `EmbeddedResource` entries for `TestData\Resources\*.jsonl.gz` must be added in U4 (`TestData_CorpusLayout_Tests` must stay green; no plain `.jsonl` beside the `.gz`).
