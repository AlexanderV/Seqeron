# Data Resource Providers (verified, resumable reference-data fetch)

| Field | Value |
|-------|-------|
| Algorithm Group | Infrastructure |
| Test Unit ID | DATA-RESOURCES-001 |
| Related Projects | Seqeron.Genomics.Infrastructure |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This unit obtains the public reference datasets the library's higher layers consume (GENCODE annotation, the UniProt
human proteome, ClinVar and dbSNP VCFs, gnomAD exome shards, IPD-IMGT/HLA alignments, COSMIC, the IEDB export and the
MHCflurry model assets), verifies them against the digest the publisher itself distributes, and publishes them into a
local cache atomically. It is specification-driven rather than heuristic: every transfer decision follows either
RFC 9110 "HTTP Semantics" (STD 97) [1] or the behaviour of the reference implementation the OpenVax tooling uses
(datacache 2.0.0 `resume.py` / `offline.py` / `bundle_store.py`) [13], and every digest format is the one the
publisher actually serves [2-11]. Use it whenever a dataset must be fetched once and relied upon afterwards: it
guarantees that a file under its final cache name has passed verification, that a failed or cancelled attempt never
damages a copy already held, and that data whose licence requires registration is never requested over the network.
Research-grade, alpha, not for clinical or diagnostic use.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Reference datasets are published as large immutable files beside a checksum manifest, and their licences differ in what
a client may do automatically. Four specification families govern the behaviour:

- **Checksum manifest layouts.** GNU coreutils defines two output modes: the *untagged* `digest␠␠name` (two spaces for
  text mode, `digest␠*name` for binary mode) and the *BSD / tagged* `MD5 (name) = digest`; a name containing a newline
  or a backslash is emitted with a leading `\` and the characters escaped as `\n` and `\\` [2]. GENCODE `MD5SUMS`,
  NCBI `.md5` / `CHECKSUMS` and IPD-IMGT/HLA `md5checksum.txt` are untagged; IPD-IMGT/HLA also emits BSD-tagged lines
  and lists the manifest itself with the digest of the empty file [9]. UniProt publishes Metalink 3.0 XML with
  `<file name=…><size/><verification><hash type="md5">` [4]. COSMIC serves a JSON object carrying several digests [10],
  and gnomAD's Google Cloud Storage objects carry the MD5 base64-encoded in the `x-goog-hash` response header [8].
- **HTTP range requests.** RFC 9110 defines `Range` (a server MAY ignore it, §14.2), `Accept-Ranges` (`none` means the
  server supports no range unit, §14.3), `Content-Range` validity (§14.4), 206 Partial Content (§15.3.7), 416 Range Not
  Satisfiable (§15.5.17) and the two `If-Range` prohibitions (§13.1.5); strong vs weak entity-tag comparison is
  §8.8.3.2 [1].
- **Resume preconditions and atomic publication.** datacache resumes only with a known expected size and a trusted
  validator, requires the `Content-Range` of a 206 to be exactly the requested tail, writes to a private partial file
  and moves it into place only after verification, and refuses to let a failed refresh touch an existing copy [13].
- **Licence gates.** COSMIC requires every user to be registered and answers an unauthenticated download with an HTML
  login page rather than an error [10]; MHCflurry therefore offers an `--already-downloaded-dir` path by which the user
  supplies the file [12].

### 2.2 Core Model

**Digest.** For bytes `b` and algorithm `h ∈ {MD5, SHA-1, SHA-256}`, the manifest value is the lower-case hexadecimal
encoding of `h(b)`, of width `2·|h|` — 32, 40 and 64 characters respectively [2]. gnomAD's header value is
`base64(h(b))`, so `hex = hex(base64⁻¹(v))` [8].

**Untagged line grammar** (per line, after an optional `\` escape marker) [2]:

```
line    := [ "\" ] digest SP ( SP | "*" ) name
digest  := 2n HEXDIG            ; n = digest length in bytes
name    := <rest of line; "\\" -> "\", "\n" -> LF when the escape marker is present>
```

**Tagged line grammar** [2]:

```
line    := algorithm SP "(" name ")" SP "=" SP digest
```

**Range plan.** Given `p` bytes already on disk, an expected complete size `s`, a stored entity tag `e`, a stored
`Last-Modified` `d`, a pinned SHA-256 flag `k` and a stored `Accept-Ranges` `a`, the request is ranged iff

```
p > 0  ∧  s known  ∧  p < s  ∧  a ≠ "none"  ∧  (strong(e) ∨ k)
```

with `strong(e) ⇔ e present ∧ ¬e.startsWith("W/")` (§8.8.3.2) [1]. The ranged request carries `Range: bytes=p-`
(§14.1.2) and `If-Range = e` when `strong(e)`, `= d` when no entity tag is known at all, and is omitted otherwise —
§13.1.5 forbids both a weak validator in `If-Range` and a date when the client does have an entity tag [1].

**Response classification.** For a ranged request answered with status `c` and field `Content-Range: bytes f-l/t`:

```
c = 206 ∧ f = p ∧ l = s-1 ∧ t = s   -> Append
c = 206 (otherwise)                 -> DiscardRestart      ; §14.4 "MUST NOT" recombine
c = 200                             -> ReplaceWithFull     ; §14.2 the server ignored Range
c = 416                             -> DiscardRestart      ; §15.5.17
otherwise                           -> Fail
```

A `Content-Range` is syntactically invalid when `l < f`, or `t ≤ l`, and a complete length of `*` leaves the total
unknown, so neither can be appended (§14.4) [1], [13].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | A resource identified by `(Id, Release, FileName)` is immutable: the bytes behind one release never change | A pinned digest stops matching and every fetch raises `ResourceIntegrityException` instead of refreshing |
| ASM-02 | The digest the publisher serves beside the file is authoritative for that file | Verification confirms a corrupted upstream file rather than detecting it; no second authority is consulted |
| ASM-03 | A strong `ETag` or a pinned SHA-256 identifies the exact representation whose tail is being requested, so a resumed transfer concatenates bytes of one version [13] | A resumed file silently mixes two releases; detected only if a digest is also pinned |
| ASM-04 | One process at a time publishes into a given cache directory; the gate is in-process (TestSpec assumption A3, vs datacache's cross-process file locks [13]) | Two processes may both download; the atomic move still leaves one valid file, but the work is duplicated |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | The streaming digest of a stream and the one-shot digest of the same bytes are equal, and both equal the `md5sum` / `sha256sum` / `hashlib` value | Both call the same `System.Security.Cryptography` primitive over the same byte sequence; hex encoding is lower-case as coreutils prints it [2] |
| INV-02 | A file under the final cache name has passed verification, unless the descriptor publishes no digest at all (then it is reported `Unverified`) | Bytes are written to `<name>.partial` and `File.Move`d only after the digest comparison succeeds [13] |
| INV-03 | A failed, rejected or cancelled fetch leaves a pre-existing verified file byte-identical | Nothing writes to the final path except the single move; the partial is a separate file [13] |
| INV-04 | `If-Range` is never sent without `Range`, and never carries a weak entity tag | `PlanRequest` returns `If-Range` only inside a `ResumeMode.Range` plan, and only for a strong tag or (absent any tag) a date — RFC 9110 §13.1.5 [1] |
| INV-05 | A 206 body is appended only when its `Content-Range` is `bytes <offset>-<size-1>/<size>` | `AcceptsAppend` requires first = offset, last = size-1, complete = size; everything else restarts — §14.4 [1], [13] |
| INV-06 | A ranged request is made only with a known expected size and either a strong `ETag` or a pinned SHA-256 | The guard in `PlanRequest`; datacache's `validate_resume` [13] |
| INV-07 | A descriptor with `RequiresRegistration` or `AutoDownloadAllowed = false` never reaches the HTTP handler | The licence gate precedes every request; such data arrives through `ManualPath` only [10], [12] |
| INV-08 | Offline mode never reaches the handler, while cache hits and local paths still work | The offline check follows the cache lookup and applies only to remote schemes [13] |
| INV-09 | The bytes on disk never exceed the declared size | The writer stops and fails once the declared size is passed [13] |
| INV-10 | `ChecksumPin` carries a SHA-256 digest and a size together or neither | `ChecksumPin` validates the pair in its constructor; MHCflurry's `downloads.yml` pins `sha256` and `size` together [12] |
| INV-11 | Manifest parsing is independent of the response `Content-Type` and of the server-side path in the digest's name column | Parsers take text, and `FindEntry` matches the last path segment as well as the exact name [5], [6] |
| INV-12 | The cache layout, the metadata file name and the `.partial` spelling are an implementation choice; only the behaviour above is contractual | Stated as TestSpec assumption A1; no source prescribes them |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `descriptor` | `ResourceDescriptor` | required | Identity, release, file name, URL, declared size, pinned digest, manifest format and URL, licence, auto-download and range-resume flags | `Id`, `Release`, `FileName` non-empty |
| `options.Offline` | `bool?` | `null` | Explicit offline switch; `null` falls back to the environment | — |
| `options.Force` | `bool` | `false` | Re-download even when a verified copy is cached | — |
| `options.ManualPath` | `string?` | `null` | A file the caller obtained from the publisher; verified and copied in without any request [12] | must exist |
| `options.ExpectedOverride` | `ChecksumPin?` | `null` | A digest supplied by the caller for a resource that publishes none (e.g. the IEDB export) [11] | see `ChecksumPin` |
| `options.GetEnvironmentVariable` | `Func<string,string?>?` | `Environment.GetEnvironmentVariable` | Seam for the offline keys | — |
| `cache` | `ResourceCache` | required | Cache root; one directory per `(Id, Release)` | writable path |
| `http` | `HttpClient` | required | Caller-owned transport; the handler is injectable and is never disposed here | — |
| `freeSpaceProbe` | `Func<string,long>?` | volume free space | Free bytes of the volume holding a directory, for the pre-transfer size check (TestSpec assumption A2) | — |
| `ct` | `CancellationToken` | `default` | Cancellation; leaves a resumable partial and no final file | — |

`ChecksumPin(Algorithm, Digest, Size)`: `Digest` must be hexadecimal of the algorithm's width (32 / 40 / 64) and is
normalised to lower case; `Size` is required for `Sha256` and must be absent otherwise, and must be positive [12].

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ResourceFile.Path` | `string` | Absolute path of the verified file in the cache |
| `ResourceFile.Status` | `ChecksumStatus` | `Verified` when a digest was available and matched; `Unverified` when the publisher provides none and the caller pinned none [11] |
| `ResourceFile.Release` | `string` | The release actually obtained, after any alias such as `latest` was resolved [3], [4] |
| `ResourceFile.FinalUrl` | `Uri?` | The URL the bytes came from after redirects, or `null` for a cache hit or a manually supplied file |
| `ResourceFile.Warnings` | `IReadOnlyList<string>` | Non-fatal observations, e.g. the IPD-IMGT/HLA manifest naming `Alignments_Rel_3660.zip` while `release_version.txt` says 3.63.0 [9] |

`ChecksumManifest.Parse*` return `ChecksumEntry(Name, Algorithm, Digest, Binary, IsSelf, Size)` lists;
`HttpRangeRules.PlanRequest` returns `ResumePlan(Mode, Range, IfRange)`; `ParseContentRange` returns
`ContentRangeInfo(Syntax, First, Last, Complete, Valid)`.

### 3.3 Preconditions and Validation

- Null arguments raise `ArgumentNullException`; an empty or non-hexadecimal digest, a digest of the wrong width for its
  algorithm, and a SHA-256 pin without a size (or a non-SHA-256 pin with one) raise `ArgumentException`.
- A malformed manifest line — a non-hexadecimal digest, a digest of the wrong width, an empty name, a bare trailing
  `\` — raises `FormatException` whose message names the line number (`line N`). No source prescribes the exception
  type (TestSpec assumption A4).
- An unknown catalogue id raises `KeyNotFoundException`; `ResourceCatalog.Gencode` rejects an unknown file id or a
  non-positive release with `ArgumentException`.
- Byte offsets and range positions are 0-based and inclusive on both ends, as RFC 9110 §14.1.2 defines them [1];
  `bytes=p-` therefore requests bytes `p … s-1`.
- Digest hex is compared case-insensitively and emitted lower-case [2]; entity tags are compared octet-for-octet after
  the weak check, i.e. strong comparison, RFC 9110 §8.8.3.2 [1].
- A licence-gated, offline-blocked, integrity-failed or transport-failed fetch raises `ResourceLicenceException`,
  `ResourceOfflineException`, `ResourceIntegrityException` or `ResourceDownloadException` respectively; the latter
  three derive from `IOException`, so a caller may catch that one type.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Manual supply.** If `ManualPath` is set, verify that file against the expected digest and register it in the
   cache; no request is made. This is the only route for registration-only data [10], [12].
2. **Cache hit.** Unless `Force`, return the cached file when it exists and (when a digest is known) still matches.
   A cached file whose digest no longer matches raises `ResourceIntegrityException` rather than being replaced
   silently [13].
3. **Licence gate.** Refuse to request a descriptor that is not auto-downloadable or whose licence requires
   registration [10].
4. **Offline switch.** Resolve the offline flag; when on, a remote URL raises `ResourceOfflineException` [13].
5. **Disk-space precheck.** Compare the declared size against the probe before any byte is transferred.
6. **Serialise.** Take the per-resource gate and re-check the cache, so concurrent callers produce one download.
7. **Plan.** Read the partial's length and the stored validators, fetch the publisher's manifest when no digest is
   pinned, and compute the `Range` / `If-Range` plan (§2.2).
8. **Send and classify.** Send with response-headers-read completion and classify (§2.2). `DiscardRestart` throws the
   partial away and re-requests the whole representation once, without a `Range`.
9. **Reject an authentication wall.** An HTML body for a non-HTML resource is the publisher's login page, not the
   file [10].
10. **Transfer.** Append or truncate-and-write into `<name>.partial`, stopping if the declared size is exceeded; store
    the descriptor URL and the response validators in the metadata sidecar (never a signed redirect target) [12].
11. **Verify and publish.** Compare the digest (pinned, from the manifest, or from `x-goog-hash` [8]) and move the
    partial onto the final name; a short body keeps the partial for a later resume.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

**Manifest formats** (`ChecksumFormat`):

| Value | Layout | Published by |
|-------|--------|--------------|
| `Untagged` | `digest␠␠name`, `digest␠*name`, optional `\`-escaped name | GENCODE `MD5SUMS`, NCBI `.md5` / `CHECKSUMS`, IPD-IMGT/HLA `md5checksum.txt` [2], [3], [5], [7], [9] |
| `Tagged` | `MD5 (name) = digest` | IPD-IMGT/HLA (mixed with untagged lines) [2], [9] |
| `Metalink` | Metalink 3.0 XML, `<verification><hash type="md5">`, default namespace | UniProt reference proteomes [4] |
| `CosmicJson` | JSON object with several digests; SHA-256 preferred over SHA-1 and MD5 | COSMIC [10] |

**Digest widths** (hex characters): MD5 32, SHA-1 40, SHA-256 64 [2].

**Name resolution in a manifest.** Exact name, then the last `/` segment of each entry (ClinVar's `.md5` names the file
by its server path [5]), then — for a single-entry manifest — the one entry that is not the manifest's self-listing [9].

**Response classification table.** See §2.2; realised verbatim in `HttpRangeRules.ClassifyResponse`.

**Offline environment keys**, checked in order: `DATACACHE_OFFLINE`, `OPENVAX_OFFLINE` (both from datacache's
`offline.py` [13]), then `SEQERON_OFFLINE`. The first key that is set decides. `1` / `true` / `yes` / `on` mean on,
`0` / `false` / `no` / `off` / empty mean off (case-insensitive), anything else raises `ArgumentException` [13].

**Catalogue.** `ResourceCatalog` carries the inventory recorded in the Evidence document: GENCODE release 50
(annotation GTF, protein-coding translations FASTA, GRCh38 primary-assembly FASTA) [3], the UniProt human proteome
`UP000005640_9606.fasta.gz` [4],
ClinVar GRCh38 VCF [5], dbSNP build 157 VCF [7], 24 gnomAD exome shards [8], four IPD-IMGT/HLA files at release
3.63.0 [9], two COSMIC files (`AutoDownloadAllowed = false`) [10], the IEDB MHC ligand export [11] and three MHCflurry
class-I model assets [12], each with the publisher's licence statement.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ChecksumManifest.Parse*` | O(n) in the manifest's characters | O(e) for `e` entries | Single pass per line; XML and JSON use one reader pass |
| `ChecksumVerifier.ComputeFileHex*` | O(n) in file bytes | O(1) | 80 KiB streaming buffer; the file is never buffered whole |
| `HttpRangeRules.*` | O(1) | O(1) | Field parsing is bounded by the header length |
| `ResourceFetcher.FetchAsync` | O(n) in transferred bytes, plus O(s) to verify `s` cached bytes | O(1) plus one partial file of up to `s` bytes | One digest pass over the published file; a cache hit costs only the verification pass |
| `ResourceCache.TryGetVerified` | O(s) | O(1) | Digest of the cached file; O(1) when no digest is known |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:**
[ResourceProviders.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/ResourceProviders.cs),
[ChecksumManifest.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/ChecksumManifest.cs),
[HttpRangeRules.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/HttpRangeRules.cs),
[ResourceCache.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/ResourceCache.cs),
[ResourceFetcher.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/ResourceFetcher.cs)

- `ResourceFetcher.FetchAsync(descriptor, options, ct)`: the whole fetch pipeline of §4.1.
- `ResourceCatalog.All` / `.Get(id)` / `.Gencode(id, release)`: the published inventory and its licences.
- `ChecksumManifest.Parse(format, text, manifestName)` and the four format-specific parsers; `ParseGoogHashMd5Hex`;
  `FindEntry(entries, fileName)`.
- `ChecksumVerifier.ComputeHex` / `ComputeHexAsync` / `ComputeFileHex(Async)` / `VerifyFileAsync` / `HexWidth` /
  `IsHexOfWidth`.
- `HttpRangeRules.PlanRequest` / `ClassifyResponse` / `ParseContentRange` / `AcceptsAppend` / `StrongEquals` /
  `IsStrong`.
- `ResourceCache.PathFor` / `DirectoryFor` / `TryGetVerified` / `Register`.
- `OfflineSwitch.Resolve(explicitValue, getEnv)` and `OfflineSwitch.EnvironmentVariableNames`.

### 5.2 Current Behavior

- The cache lays resources out as `<root>/<id>/<release>/<fileName>`, with `<fileName>.partial` for a transfer in
  flight and `<fileName>.meta.json` for the stored validators. Path segments are sanitised against the platform's
  invalid characters. The names are an implementation choice (INV-12).
- The metadata sidecar stores the descriptor URL, not the final redirect target: signed URLs expire and must not be
  reused as identity [12].
- Responses are read with `HttpCompletionOption.ResponseHeadersRead`, so the transfer is observable while it runs and
  nothing buffers a multi-gigabyte body in memory.
- `Accept-Encoding: identity` is requested, so the declared size and the digest describe the same bytes that arrive.
- A body shorter than the declared size keeps the `.partial` file, which the next call resumes; a body longer than the
  declared size fails and the partial is removed [13].
- When the response carries `x-goog-hash` and the descriptor pins nothing, the MD5 in that header is decoded from
  base64 and used as the expected digest [8].
- `ResourceFile.Warnings` surfaces a release-name mismatch between a manifest entry and `release_version.txt` instead
  of reconciling it [9].
- MD5 and SHA-1 are enabled deliberately in `ChecksumVerifier` (with a localized Sonar suppression and a justification
  comment): they are the algorithms the publishers sign with, not a security choice; SHA-256 is preferred wherever a
  publisher offers one [2], [10].

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Both coreutils output modes, the binary/text marker, and the `\`-escaped name form, including `\\` and `\n` [2].
- The IPD-IMGT/HLA mixture of BSD-tagged and untagged lines, and the manifest's self-listing with the empty-file
  digest [9].
- Metalink 3.0 `name` / `size` / `hash type="md5"` under a default namespace [4].
- The COSMIC JSON object with SHA-256 preferred over the weaker digests [10].
- gnomAD `x-goog-hash` base64 → hex, including a value that also carries `crc32c=` [8].
- Strong entity-tag comparison (§8.8.3.2), the `If-Range` prohibitions (§13.1.5), `bytes=p-` (§14.1.2), a server's
  right to ignore `Range` (§14.2), `Accept-Ranges: none` (§14.3), `Content-Range` validity (§14.4), 206 (§15.3.7) and
  416 (§15.5.17) [1].
- datacache's resume preconditions, exact-tail requirement, size cap, private partial, atomic publish, intact
  destination on failure, and the `DATACACHE_OFFLINE` / `OPENVAX_OFFLINE` keys with cache hits and local paths never
  blocked [13].
- MHCflurry's pinned `sha256` + `size` pair and its manually supplied directory path [12].
- The COSMIC registration gate and its HTML login-page answer to an unauthenticated download [10].

**Intentionally simplified:**

- Concurrency control: an in-process semaphore per resource, where datacache takes cross-process file locks;
  **consequence:** two processes sharing one cache root may each download the file, though the atomic move still leaves
  exactly one valid copy (ASM-04, TestSpec assumption A3) [13].
- Restart after a `DiscardRestart`: one fresh request without a `Range`, with no retry/backoff ladder;
  **consequence:** a transient failure surfaces to the caller instead of being retried internally.

**Not implemented:**

- Multi-source / mirror selection from Metalink `<resources>`; **users should rely on:** the single publisher URL in
  the descriptor.
- `ftp://` and `ftps://` transfers; the offline switch classifies them as remote, but the fetcher speaks HTTP(S) only.
  **Users should rely on:** the HTTPS mirrors the publishers serve (all catalogue entries use HTTPS), or
  `ResourceFetchOptions.ManualPath`.
- Authenticated download flows (COSMIC token exchange, IEDB credentials); **users should rely on:**
  `ResourceFetchOptions.ManualPath` with the file obtained from the publisher [10], [12].
- Multi-range (`multipart/byteranges`) responses; **users should rely on:** the single-range resume above, which is
  all the publishers' servers are asked for.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Offline key order `DATACACHE_OFFLINE`, `OPENVAX_OFFLINE`, `SEQERON_OFFLINE` | Assumption | Which key wins when two are set | accepted | The first two and their order come from datacache `offline.py` [13]; `SEQERON_OFFLINE` is this library's own alias and is checked last |
| 2 | COSMIC descriptors carry no pinned digest | Assumption | A manually supplied COSMIC file is reported `Unverified` unless the caller pins a digest | accepted | The page publishes a SHA-256 but only an approximate size ("9.8 MB"), and INV-10 requires an exact size with a SHA-256 pin [10] |
| 3 | GENCODE licence recorded as "Open access (EMBL-EBI terms of use)" | Assumption | The licence string is descriptive, not a machine-readable SPDX id | accepted | The data-access page states open access without naming a licence (Evidence assumptions) [3] |
| 4 | Cache layout, metadata file name, `.partial` suffix | Assumption | Callers must not depend on the on-disk spelling | accepted | INV-12; TestSpec assumption A1 |
| 5 | Free-space probe shape (`Func<string,long>`) | Assumption | The precheck is only as good as the injected probe | accepted | TestSpec assumption A2; no source fixes the seam |
| 6 | `FormatException` for a malformed manifest line | Assumption | Callers catch `FormatException`, not a bespoke type | accepted | TestSpec assumption A4 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| 206 whose `Content-Range` is not the exact requested tail | partial discarded, whole representation re-requested | RFC 9110 §14.4 forbids recombining an invalid field [1]; datacache requires the exact tail [13] |
| 200 answering a ranged request | the body replaces the partial entirely | A server MAY ignore `Range`, §14.2 [1] |
| 416 | partial discarded, download restarted | §15.5.17 [1] |
| `Content-Range: bytes 0-99/*` | not appendable | Complete length unknown, §14.4 [1] |
| Weak `ETag` (`W/"x"`) stored | no ranged request unless a SHA-256 is pinned; never sent in `If-Range` | §13.1.5, §8.8.3.2 [1] |
| `Accept-Ranges: none` | no ranged request | §14.3 [1] |
| `Accept-Ranges` absent but `ETag` strong | ranged request allowed | An absent header forbids nothing [1] |
| Manifest served as `application/x-gzip` | still parsed as text | Parsers take text; NCBI serves `.md5` with a binary content type [5] |
| ClinVar `.md5` naming the file by its server path | matched by the last path segment | [5], INV-11 |
| Single-entry manifest that lists only itself with the empty-file digest | the non-self entry is used; the self-listing is marked `IsSelf` | IPD-IMGT/HLA `md5checksum.txt` [9] |
| HTML body for a non-HTML resource | `ResourceDownloadException` | COSMIC answers an unauthenticated download with its login page, status 200 [10] |
| Cached file whose digest no longer matches | `ResourceIntegrityException`; `Force = true` re-downloads and replaces atomically | Silent replacement would hide upstream or local corruption [13] |
| `Force = true` and the server returns bad bytes | the previously verified file is byte-identical afterwards | INV-03 [13] |
| Cancellation mid-transfer | no final file, a resumable `.partial` remains | INV-02, INV-03 [13] |
| Body longer than the declared size | fails, partial removed | INV-09 [13] |
| Redirect to another host (signed URL) | followed; validators taken from the final response; the descriptor URL stays in the metadata | Signed URLs expire and are not identity [12] |
| No `Content-Length`, no `ETag`, no `Accept-Ranges` (IEDB) | full download; `Verified` only if the caller pinned a digest, else `Unverified` | [11] |
| Two concurrent `FetchAsync` for one resource | one download, one valid file | ASM-04 |

### 6.2 Limitations

- Integrity is only as strong as the publisher's own digest (ASM-02): a file corrupted upstream verifies cleanly. Where
  a publisher offers MD5 only [3], [4], [5], [7], [9], the check detects transfer damage, not deliberate substitution.
- No cross-process locking: a cache root shared by several processes may see duplicated work (ASM-04).
- No retry or backoff ladder; transport failures surface to the caller.
- Resume relies on the server honouring strong validators (ASM-03). A server that changes the representation while
  keeping a strong `ETag` violates RFC 9110 and would defeat the check; only a pinned digest catches it.
- FTP(S), multi-range responses, mirror selection and authenticated download flows are out of scope (§5.3).
- The catalogue is a snapshot of the releases recorded in the Evidence document (GENCODE 50, dbSNP 157, IPD-IMGT/HLA
  3.63.0, MHCflurry 2.5.45); newer releases need either `ResourceCatalog.Gencode(id, release)` or a caller-built
  `ResourceDescriptor`.
- Research-grade, alpha, not for clinical or diagnostic use: nothing here is validated for clinical data handling.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
using var http = new HttpClient();
var cache = new ResourceCache(Path.Combine(Path.GetTempPath(), "seqeron-resources"));
var fetcher = new ResourceFetcher(cache, http);

ResourceDescriptor gtf = ResourceCatalog.Get("gencode.annotation.gtf");
ResourceFile file = await fetcher.FetchAsync(gtf);
Console.WriteLine($"{file.Path} ({file.Status}, release {file.Release})");

// Registration-only data: obtain the file from the publisher, then hand it over.
ResourceDescriptor cosmic = ResourceCatalog.Get("cosmic.cancer_gene_census");
ResourceFile supplied = await fetcher.FetchAsync(
    cosmic,
    new ResourceFetchOptions(ManualPath: "/downloads/cancer_gene_census.csv"));
```

**Numerical walk-through (resume of a 600-byte representation):**

A previous attempt left 200 bytes in `<name>.partial`; the stored metadata holds `ETag: "v1"` (strong) and
`Content-Length: 600`. `PlanRequest(200, 600, "\"v1\"", …)` yields
`Range: bytes=200-`, `If-Range: "v1"`. The server answers `206` with `Content-Range: bytes 200-599/600`:
first = 200 = offset, last = 599 = 600-1, complete = 600, so `AcceptsAppend` is true and the 400 bytes are appended at
offset 200. The digest of the 600 bytes is then compared with the manifest value and the partial is moved onto the
final name. Had the server answered `Content-Range: bytes 100-599/600`, the field would not describe the requested
tail and the whole representation would be re-requested instead (§14.4) [1].

### 7.2 Applications and Use Cases

- **Reproducible pipelines:** a pinned `(sha256, size)` pair makes a run's reference data exactly identifiable, which
  is how MHCflurry pins its model assets [12].
- **Air-gapped and CI runs:** `DATACACHE_OFFLINE=1` guarantees no network call while still serving a warm cache [13].
- **Licence-respecting automation:** registration-only datasets (COSMIC) are structurally excluded from automatic
  download and must be supplied by the user [10].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ChecksumManifest_Parse_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ChecksumManifest_Parse_Tests.cs) — covers `INV-11`
- Tests: [ChecksumVerifier_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ChecksumVerifier_Tests.cs) — covers `INV-01`
- Tests: [HttpRangeRules_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/HttpRangeRules_Tests.cs) — covers `INV-04`, `INV-05`, `INV-06`
- Tests: [OfflineSwitch_Resolve_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/OfflineSwitch_Resolve_Tests.cs) — covers `INV-08`
- Tests: [ResourceCache_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ResourceCache_Tests.cs) — covers `INV-02`, `INV-12`
- Tests: [ResourceCatalog_Get_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ResourceCatalog_Get_Tests.cs) — covers `INV-07`, `INV-10`
- Tests: [ResourceFetcher_FetchAsync_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ResourceFetcher_FetchAsync_Tests.cs) — covers `INV-02`, `INV-03`, `INV-07`, `INV-08`, `INV-09`
- Tests: [ResourceFetcher_FetchAsync_Resume_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ResourceFetcher_FetchAsync_Resume_Tests.cs) — covers `INV-04`, `INV-05`, `INV-06`
- Tests: [ScriptedHandler_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Infrastructure/ScriptedHandler_Tests.cs)
- Evidence: [DATA-RESOURCES-001-Evidence.md](../../Evidence/DATA-RESOURCES-001-Evidence.md)
- TestSpec: [DATA-RESOURCES-001.md](../../../tests/TestSpecs/DATA-RESOURCES-001.md)

### 7.4 Change History

| Date | Version | Changes |
|------|---------|---------|
| 2026-12-23 | 1.0 | Initial implementation and documentation (DATA-RESOURCES-001, U5/U6) |

## 8. References

1. Fielding R, Nottingham M, Reschke J (eds). 2022. RFC 9110: HTTP Semantics (STD 97). IETF. https://www.rfc-editor.org/rfc/rfc9110.txt (§8.8.2.2, §8.8.3.2, §13.1.5, §14.1.2, §14.2, §14.3, §14.4, §15.3.7, §15.5.17)
2. GNU Project. 2026. GNU coreutils manual — cksum output modes and md5sum invocation. Free Software Foundation. https://www.gnu.org/software/coreutils/manual/html_node/cksum-output-modes.html ; https://www.gnu.org/software/coreutils/manual/html_node/md5sum-invocation.html
3. GENCODE / EMBL-EBI. 2026. GENCODE human release 50 FTP directory, MD5SUMS and data access terms. https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/ ; https://www.gencodegenes.org/pages/data_access.html
4. UniProt Consortium. 2026. Reference proteomes 2026_04 — UP000005640 RELEASE.metalink and LICENSE. https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/UP000005640/RELEASE.metalink ; https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/LICENSE
5. NCBI. 2026. ClinVar FTP README and vcf_GRCh38 directory. https://ftp.ncbi.nlm.nih.gov/pub/clinvar/README.txt ; https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/
6. NCBI. 2026. NCBI Website and Data Usage Policies and Disclaimers. https://www.ncbi.nlm.nih.gov/home/about/policies/
7. NCBI. 2026. dbSNP build 157 FTP release (release_notes.txt, VCF/). https://ftp.ncbi.nlm.nih.gov/snp/latest_release/
8. gnomAD / Broad Institute. 2026. gnomAD terms of use and public data buckets. https://raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md ; https://storage.googleapis.com/gcp-public-data--gnomad/ ; https://registry.opendata.aws/broad-gnomad/
9. Barker DJ, et al. 2026. The IPD-IMGT/HLA Database. Nucleic Acids Research 54(D1):D1152-D1158 (cited in LICENCE.md); FTP release 3.63.0 with md5checksum.txt and release_version.txt. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/
10. COSMIC / Wellcome Sanger Institute. 2026. COSMIC licensing and download pages. https://www.cosmickb.org/licensing/ ; https://cancer.sanger.ac.uk/cosmic/download/cosmic
11. IEDB. 2026. IEDB database export (v3). https://www.iedb.org/database_export_v3.php
12. O'Donnell T, Rubinsteyn A, et al. 2026. MHCflurry 2.5.45 (Apache-2.0) — downloads.yml, downloads.py, cli/downloads_command.py. https://pypi.org/project/mhcflurry/ ; https://github.com/openvax/mhcflurry
13. OpenVax. 2026. datacache 2.0.0 (Apache-2.0) — resume.py, offline.py, download.py, bundle_store.py. https://pypi.org/project/datacache/
