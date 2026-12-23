# Evidence Artifact: MCP-WORKSPACE-001

**Test Unit ID:** MCP-WORKSPACE-001
**Algorithm:** MCP workspace helper: file handles under a configured root (path containment, SHA-256 content hash), long-running jobs (start / poll / cancel / progress) and a per-call provenance record
**Date Collected:** 2026-12-23
**Status of the software:** research-grade, alpha, not for clinical or diagnostic use.

All sources below were retrieved by the B34 session (client name `Seqeron-review/1.0`, no personal data in any request) on 2026-12-23. "Opened" means the page body was downloaded and the quoted lines were read in the retrieved text.

---

## Online Sources

### S1. Model Context Protocol specification, revision 2026-07-28 (current) - Progress

**URL:** https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/progress.md (the 2025-11-25 page https://modelcontextprotocol.io/specification/2025-11-25/basic/utilities/progress carries the same rules)
**Accessed:** 2026-12-23 **Retrieved by:** curl **Authority rank:** 1 (standard)

1. "The server **MAY** send progress notifications to report the status of requests the client has issued." A client asks for them by putting a `progressToken` (string or integer, "**MUST** be unique across all active requests") into the request metadata.
2. A notification carries "the original progress token, the current progress value so far, an optional 'total' value, an optional 'message' value".
3. "The `progress` value **MUST** increase with each notification, even if the total is unknown." "The `progress` and the `total` values **MAY** be floating point."
4. "Progress notifications **MUST** only reference tokens that were provided in an active request and are associated with an in-progress operation." "Progress notifications **MUST** stop after completion." Servers may "choose not to send any progress notifications" and "omit the total value if unknown".

### S2. MCP specification 2026-07-28 - Cancellation

**URL:** https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/cancellation.md (2025-11-25: .../2025-11-25/basic/utilities/cancellation)
**Accessed:** 2026-12-23 **Authority rank:** 1

1. "A client **SHOULD** send a cancellation notification to indicate that a request it previously issued should be terminated." On stdio "the client **MUST** send a `notifications/cancelled` notification referencing the request ID" (no per-request stream to close).
2. "Servers receiving cancellation notifications **SHOULD**: Stop processing the cancelled request; Free associated resources; Not send a response for the cancelled request."
3. "Servers **MAY** ignore cancellation notifications if: The referenced request is unknown; Processing has already completed; The request cannot be cancelled."
4. "Invalid cancellation notifications **SHOULD** be ignored: Unknown request IDs; Already completed requests; Malformed notifications." "Both parties **MUST** handle these race conditions gracefully" (a cancel can arrive after completion).
5. "Implementations **SHOULD** always enforce a maximum timeout, regardless of progress notifications."

### S3. MCP Tasks extension (long-running operations)

**URL:** https://modelcontextprotocol.io/extensions/tasks/overview.md (spec repo: github.com/modelcontextprotocol/ext-tasks, not opened; only the overview page was opened)
**Accessed:** 2026-12-23 **Authority rank:** 2 (official extension documentation, status "Beta, to Core" in https://modelcontextprotocol.io/extensions/overview.md)

1. Tasks "let servers return a durable handle instead of blocking, so clients can poll for progress, provide input when needed, and retrieve the final result after reconnecting."
2. Status values: `working`, `input_required`, `completed`, `failed`, `cancelled`. `tasks/get` polls, `tasks/cancel` cancels.
3. "Cancellation is cooperative - the server acknowledges the intent but is not obligated to stop the work."
4. The client "includes `io.modelcontextprotocol/tasks` in its per-request capabilities"; the server decides per request whether to create a task; a `CreateTaskResult` carries "a `taskId`, initial status, TTL, and suggested polling interval".
5. Consequence for this unit (DEC-4): tasks need client-side capability negotiation; a host that does not negotiate the extension cannot poll. The helper therefore exposes jobs as ordinary tools (`job_status`, `job_cancel`, `job_list`) that work with every client, using the same state names, and does not preclude a later mapping onto the extension.

### S4. ModelContextProtocol C# SDK 1.0.0 (the version pinned in Directory.Packages.props: `ModelContextProtocol` 1.0.0) - docs

**URLs (tag v1.0.0, raw.githubusercontent.com/modelcontextprotocol/csharp-sdk/v1.0.0/docs/concepts/):** `progress/progress.md`, `cancellation/cancellation.md`, `tasks/tasks.md`
**Accessed:** 2026-12-23 **Authority rank:** 3 (reference implementation documentation)

1. Progress: "tools can simply add a parameter of type `McpServer` to their method signature"; the parameter to `SendNotificationAsync` is `ProgressNotificationParams` "which includes the current progress, total steps, and an optional message"; "The server must verify that the caller provided a `progressToken` in the request". A tool may also take `IProgress<ProgressNotificationValue>`.
2. Cancellation: "Server tool methods receive a `CancellationToken` that is triggered when the client sends a cancellation notification. Pass this token through to any async operations so they stop promptly"; `OperationCanceledException` "propagates back to the client as a cancellation response".
3. Tasks in the SDK are an "**experimental feature** ... (version 2025-11-25). The API may change"; statuses `working / input_required / completed / failed / cancelled`; "Tasks begin in the `working` status and transition to one of the terminal states ... Once in a terminal state, the status cannot change." `InMemoryMcpTaskStore` is "suitable for development and single-server deployments"; the sample uses `defaultTtl: 1 h`, `pollInterval: 1 s`.
4. Decision input: the SDK's task API is experimental in the pinned version, so the helper does not build on it (DEC-4).

### S5. MCP specification 2026-07-28 - stdio transport

**URL:** https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio.md (2025-11-25 transports page: "The server **MUST NOT** write anything to its stdout that is not a valid MCP message.")
**Accessed:** 2026-12-23 **Authority rank:** 1

1. "The server reads JSON-RPC messages from `stdin` and writes JSON-RPC messages to `stdout`... Messages are delimited by newlines, and **MUST NOT** contain embedded newlines." "The server **MUST NOT** write anything to its `stdout` that is not a valid MCP message." Logging goes to `stderr` ("**MAY** write UTF-8 strings to `stderr`").
2. "Servers **SHOULD** exit promptly when their standard input is closed."

### S6. MCP - Local Server Security and Security Best Practices

**URLs:** https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security.md ; https://modelcontextprotocol.io/specification/2025-11-25/basic/security_best_practices (section "Local MCP Server Compromise")
**Accessed:** 2026-12-23 **Authority rank:** 2

1. "A local MCP server is ... an ordinary operating system process, launched by your host application, with all the access that implies" (environment variables, "files your account can read and write", unrestricted outbound network). "the client and a stdio server share one trust domain ... any isolation or security fencing around a local server is the responsibility of the host application and of whoever operates the machine."
2. Consequence (DEC-1/2): the workspace root is a containment boundary enforced by the helper inside one trusted process; it is not a sandbox against hostile code. The helper makes no network calls (INV-9) so patient data stays on the machine.

### S7. MCP specification 2026-07-28 - Roots (deprecated) and Resources

**URLs:** https://modelcontextprotocol.io/specification/2026-07-28/client/roots.md ; .../server/resources.md ; .../server/tools.md
**Accessed:** 2026-12-23 **Authority rank:** 1

1. Roots: "**Deprecated**: The Roots feature is deprecated as of protocol version 2026-07-28 ... New implementations **SHOULD NOT** adopt it; existing implementations **SHOULD** migrate to passing directories or files via tool parameters, resource URIs, or server configuration." Roots "are informational guidance rather than an access-control mechanism. The protocol does not enforce that servers stay within roots."
2. Roots security: "Servers **SHOULD** ... Respect root boundaries during operations; Validate all paths against provided roots." Clients "**MUST** ... Validate all root URIs to prevent path traversal".
3. Resources security: "Servers **MUST** validate all resource URIs"; "Servers **MUST** sanitize file paths to prevent directory traversal attacks when serving `file://` resources". Resource objects carry `uri`, `name`, `mimeType`, `size` (optional, bytes).
4. Tools: a tool "**MAY** return links to Resources" as `{"type":"resource_link","uri":...,"name":...,"mimeType":...}`; "Resource links returned by tools are not guaranteed to appear in the results of a `resources/list` request."
5. Consequence (DEC-2): the root comes from server configuration (environment variable or constructor), never from a model-supplied parameter; the handle (root-relative path, size, hash) is passed as an ordinary tool parameter; a `resource_link` view of a handle is optional (COULD).

### S8. CWE-22 Improper Limitation of a Pathname to a Restricted Directory (and CWE-23, CWE-36, CWE-59, CWE-174, CWE-180, CWE-184, CWE-367)

**URLs:** https://cwe.mitre.org/data/definitions/22.html (also /23, /36, /59, /174, /180, /184, /367 .html)
**Accessed:** 2026-12-23 **Authority rank:** 1 (MITRE CWE catalogue)

1. CWE-22: "Many file operations are intended to take place within a restricted directory. By using special elements such as '..' and '/' separators, attackers can escape outside of the restricted location... This is referred to as relative path traversal. Path traversal also covers the use of absolute pathnames such as '/usr/local/bin'... absolute path traversal."
2. CWE-23 (relative): the product "does not properly neutralize sequences such as '..' that can resolve to a location that is outside of that directory." CWE-36 (absolute): "does not properly neutralize absolute path sequences such as '/abs/path'".
3. Mitigation, Input Validation: "Assume all input is malicious. Use an 'accept known good' input validation strategy... Reject any input that does not strictly conform to specifications, or transform it into something that does." "When validating filenames, use stringent allowlists... exclude directory separators".
4. Mitigation: "Inputs should be decoded and canonicalized to the application's current internal representation before being validated (CWE-180). Make sure that the application does not decode the same input twice (CWE-174)." "Use a built-in path canonicalization function (such as realpath() in C) that produces the canonical version of the pathname, which effectively removes '..' sequences and symbolic links (CWE-23, CWE-59)... GetFullPath() in ASP.NET."
5. Demonstrative example 4: a prefix check `path.startsWith("/safe_dir/")` is bypassed by `/safe_dir/../important.dat`. (Consequence: a string-prefix test is not containment; a sibling `root-evil` also shares the prefix `root`; the check must compare path segments of the canonical form.)
6. Observed example: `os.path.join` "allowing absolute path traversal because os.path.join resets the pathname to an absolute path that is specified as part of the input" (so a handle is never joined unvalidated); example listing a denylist that "did not include the '\' Windows folder separator in its denylist (CWE-184)".
7. CWE-59 (link following): "does not properly prevent that filename from identifying a link or shortcut that resolves to an unintended resource". Mitigation: "Follow the principle of least privilege ... Denying access to a file can prevent an attacker from replacing that file with a link".
8. CWE-367 (TOCTOU): "checks the state of a resource before using that resource, but the resource's state can change between the check and the use in a way that invalidates the results of the check." (Consequence: the helper resolves and opens the resolved path in one step and re-checks containment after creating; it cannot eliminate a race with a concurrent hostile process on the same machine: Known limitation L2.)

### S9. OWASP Path Traversal

**URL:** https://owasp.org/www-community/attacks/Path_Traversal
**Accessed:** 2026-12-23 **Authority rank:** 2

1. "Validate the user's input by only accepting known good - do not sanitize the data". "Ensure the user cannot supply all parts of the path - surround it with your path code."
2. Encodings that represent `../`: `%2e%2e%2f`, `%2e%2e/`, `..%2f`, `%2e%2e%5c`, `..%5c`, `%252e%252e%255c` (double encoding), `..%c0%af`, `..%c1%9c`. "web containers perform one level of decoding".
3. OS specific: UNIX root `/`, separator `/`; Windows root `<partition letter>:\`, separator `/` or `\`. "Windows allows filenames to be followed by extra . \ / characters." "null bytes %00 can be injected to terminate the filename" (`secret.doc%00.pdf`).
4. Consequence: a handle is a plain string, never URL-decoded (so `%2e%2e/x` is a literal directory name and `..%2f` is a literal name; nothing is decoded twice); `\`, drive/UNC forms and NUL are rejected on every OS.

### S10. POSIX.1-2024 (IEEE Std 1003.1-2024 / The Open Group Base Specifications Issue 8), section 4.16 Pathname Resolution

**URL:** https://pubs.opengroup.org/onlinepubs/9799919799/basedefs/V1_chap04.html
**Accessed:** 2026-12-23 **Authority rank:** 1

1. "The special filename dot shall refer to the directory specified by its predecessor. The special filename dot-dot shall refer to the parent directory of its predecessor directory. As a special case, in the root directory, dot-dot may refer to the root directory itself."
2. "A pathname consisting of a single `<slash>` shall resolve to the root directory of the process. A null pathname shall not be successfully resolved. If a pathname begins with two successive `<slash>` characters, the first component following the leading `<slash>` characters may be interpreted in an implementation-defined manner, although more than two leading `<slash>` characters shall be treated as a single `<slash>` character."
3. Symbolic links: "the system shall prefix the remaining pathname, if any, with the contents of the symbolic link". "If the system detects a loop in the pathname resolution process, pathname resolution shall fail with functions reporting an [ELOOP] error... The same may happen if during the resolution process more symbolic links were followed than the implementation allows." (A link loop is therefore an error, not a path; the helper maps it to `EscapesRoot`/unresolvable.)
4. Consequences: the empty handle is invalid; `//x` and `///x` are absolute (rejected); `a/..` cannot be trusted to mean the parent when `a` is a link, which is why `..` segments are rejected rather than normalized (RFC 3986 section 5.2.4 normalizes lexically, which is wrong for link-bearing trees).

### S11. Microsoft: File path formats on Windows systems; Naming Files, Paths, and Namespaces

**URLs:** https://learn.microsoft.com/en-us/dotnet/standard/io/file-path-formats ; https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file
**Accessed:** 2026-12-23 **Authority rank:** 2 (platform vendor documentation)

1. Path types (file-path-formats): device paths `\\?\`, `\\.\`; UNC `\\server\share`; fully qualified DOS `C:\`; legacy devices `CON`, `LPT1`; root-relative `\`; drive-relative `C:` ("Use of the second form when the first is intended is a common source of bugs"); "If a path isn't fully qualified, Windows applies the current directory to it".
2. Normalization: "All forward slashes (/) are converted into the standard Windows separator"; single/double period segments are evaluated; "If a segment ends in a single period, that period is removed... A segment of three or more periods isn't normalized and is actually a valid file/directory name"; "all trailing periods and spaces (U+0020) are removed".
   **Reconciliation (Stage-A note A3).** The quoted line about "three or more periods" is a statement about Windows *normalization*, not a permission: it says such a segment is not rewritten. It is therefore **not** the basis of rule 6e. Rule 6e rejects a bare `...` (and `....`, and any segment ending in a period) on the strength of the naming page's own instruction, "Do not end a file or directory name with a space or a period", combined with the normalization rule quoted here, "all trailing periods and spaces (U+0020) are removed": a workspace that contained `...` would not keep its meaning when moved to Windows, which is what DEC-3 exists to prevent. A segment that only *begins* with periods (`...x`, `.hidden`) is accepted, because the same page says "it is acceptable to specify a period as the first character of a name". Tested by TestSpec **S14**.
3. Naming (naming-a-file): reserved characters `< > : " / \ | ? *`; "Integer value zero ... ASCII NUL"; characters 1 through 31 "except for alternate data streams"; "Do not use the following reserved names for the name of a file: CON, PRN, AUX, NUL, COM1 ... COM9, COM¹, COM², COM³, LPT1 ... LPT9, LPT¹, LPT², and LPT³. Also avoid these names followed immediately by an extension; for example, NUL.txt and NUL.tar.gz are both equivalent to NUL." "Do not end a file or directory name with a space or a period... it is acceptable to specify a period as the first character of a name." "Do not assume case sensitivity."
4. Consequence (DEC-3): one portable segment grammar is enforced on every OS, so a workspace (and its provenance log) can be moved between Linux and Windows without a handle changing meaning.

### S12. RFC 3986 URI Generic Syntax (sections 2.1, 5.2.4, 6.2.2.3)

**URL:** https://www.rfc-editor.org/rfc/rfc3986.txt **Accessed:** 2026-12-23 **Authority rank:** 1

1. 6.2.2.3: "URI normalizers should remove dot-segments by applying the remove_dot_segments algorithm to the path, as described in Section 5.2.4." (Lexical.)
2. Percent-encoding is a URI-level transformation; a workspace handle is not a URI, so no percent-decoding is applied (S8 item 4, S9). A handle can be presented to a client as a `file://` resource link (S7) only after the helper has validated it.
3. Used as a counter-reference: RFC 3986 `remove_dot_segments` is purely lexical; for file systems with symbolic links lexical normalization does not give the real parent (S10), hence reject-instead-of-normalize.

### S13. FIPS 180-4 Secure Hash Standard; NIST example values; RFC 6234; NIST CAVP SHAVS

**URLs:** https://nvlpubs.nist.gov/nistpubs/FIPS/NIST.FIPS.180-4.pdf (retrieved, 833 kB) ; https://csrc.nist.gov/csrc/media/projects/cryptographic-standards-and-guidelines/documents/examples/sha256.pdf (SHA-256 worked examples) ; https://www.rfc-editor.org/rfc/rfc6234.txt (section 8.5 test driver) ; https://csrc.nist.gov/CSRC/media/Projects/Cryptographic-Algorithm-Validation-Program/documents/shs/shabytetestvectors.zip (`SHA256ShortMsg.rsp`, "CAVS 11.0, SHA-256 tests are configured for BYTE oriented implementations", generated 2011-03-15)
**Accessed:** 2026-12-23 **Authority rank:** 1 (standard and its official test vectors)

Extracted vectors (message -> SHA-256 digest, lower-case hex):

| Message | Digest | Where read |
|---|---|---|
| "abc" (3 bytes) | ba7816bf 8f01cfea 414140de 5dae2223 b00361a3 96177a9c b410ff61 f20015ad | NIST sha256.pdf "Message Digest is BA7816BF 8F01CFEA 414140DE 5DAE2223 B00361A3 96177A9C B410FF61 F20015AD"; RFC 6234 TEST1 |
| "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq" (56 bytes) | 248d6a61 d20638b8 e5c02693 0c3e6039 a33ce459 64ff2167 f6ecedd4 19db06c1 | NIST sha256.pdf (two-block example, "248D6A61 D20638B8"); RFC 6234 TEST2_1 |
| one million (1,000,000) times "a" | cdc76e5c 9914fb92 81a1c7e2 84d73e67 f1809a48 a497200e 046d39cc c7112cd0 | RFC 6234 TEST3 (`length(TEST3), 1000000`) |
| empty message (Len = 0) | e3b0c442 98fc1c14 9afbf4c8 996fb924 27ae41e4 649b934c a495991b 7852b855 | CAVP SHA256ShortMsg.rsp "Len = 0 / Msg = 00 / MD = e3b0c442..." (Msg = 00 is the placeholder of a zero-length message) |
| 0xd3 (Len = 8) | 28969cdf a74a12c8 2f3bad96 0b0b000a ca2ac329 deea5c23 28ebc6f2 ba9802c1 | CAVP SHA256ShortMsg.rsp |
| 0x11af (Len = 16) | 5ca7133f a7353260 81558ac3 12c620ee ca9970d1 e70a4b95 533d956f 072d1f98 | CAVP |
| 0xb4190e (Len = 24) | dff2e730 91f6c05e 528896c4 c831b944 8653dc2f f043528f 6769437b c7b975c2 | CAVP |

(The FIPS 180-4 PDF was retrieved and is cited for the algorithm definition; the digests above are read from the NIST example PDF, RFC 6234 and the CAVP file, which were opened and searched for each value.) The same values are produced by GNU coreutils 9.4 `sha256sum` and Python 3.13 `hashlib` on this machine (tools/review/oracles/B34/workspace_oracle.py asserts both).

### S14. RFC 8785 JSON Canonicalization Scheme (JCS)

**URL:** https://www.rfc-editor.org/rfc/rfc8785.txt **Accessed:** 2026-12-23 **Authority rank:** 1

1. "The output from JCS is a 'hashable' representation of JSON data that can be used by cryptographic methods."
2. "Whitespace between JSON tokens MUST NOT be emitted." "JSON object properties MUST be sorted recursively... array element order MUST NOT be changed." Sorting "is applied to property name strings in their 'raw' (unescaped) form... formatted as arrays of UTF-16 code units. The sorting is based on pure value comparisons, where code units are treated as unsigned integers, independent of locale settings."
3. Strings: "If the Unicode value falls within the traditional ASCII control character range (U+0000 through U+001F), it MUST be serialized using lowercase hexadecimal Unicode notation (\uhhhh) unless it is in the set of predefined JSON control characters U+0008, U+0009, U+000A, U+000C, or U+000D, which MUST be serialized as \b, \t, \n, \f, and \r"; characters outside that range are emitted "as is" (except lone surrogates, which are an error).
4. Use: the `inputsHash` of a provenance record is SHA-256 of the JCS text of `{inputs, parameters, tool, toolVersion}` (DEC-5). To stay inside the part of JCS that needs no number formatting, all parameter values are strings (the caller formats numbers with the invariant culture), so ES6 number serialization is never needed.

### S15. W3C PROV-O (Recommendation, 30 April 2013)

**URL:** https://www.w3.org/TR/prov-o/ **Accessed:** 2026-12-23 **Authority rank:** 1 (W3C Recommendation)

1. "An prov:Entity is a physical, digital, conceptual, or other kind of thing with some fixed aspects"; "An prov:Activity is something that occurs over a period of time and acts upon or with entities"; "An prov:Agent is something that bears some form of responsibility for an activity taking place".
2. "Activities start and end at particular points in time (prov:startedAtTime and prov:endedAtTime) and during their lifespan can use and generate a variety of Entities (prov:used and prov:wasGeneratedBy)". "prov:wasDerivedFrom" chains entities; "prov:wasAssociatedWith" links an activity to an agent.
3. Mapping used by this unit (DEC-5): tool call = Activity (`tool`, `toolVersion`, `startedAt`, `endedAt`); input handles = Entities the Activity `used` (path, size, sha256); output handles = Entities `wasGeneratedBy` it (and, as a convenience, derived from the inputs); the server (`server` name + version) = Agent `wasAssociatedWith` it. The JSONL record is a flat projection that can be turned into PROV-JSON-LD without loss; emitting PROV-O itself is COULD.

### S16. Repository sources (rank: project convention)

- `.claude/skills/bio-rigor/SKILL.md` section 3 and `reference/provenance-format.md`: a result carries a provenance block "listing every tool (MCP) or Method ID (C# API) in call order, each with its parameters and the value it produced", then `Cross-check:`, `Envelope: <guarded units touched + LimitationPolicy mode, or "none guarded">`, `Caveat:` lines; "Parameters explicit"; "Units & coordinate base stated". The record of this unit stores the same facts (tool, parameters, outputs, envelope, caveat) so the block can be rendered from the log.
- `src/Seqeron/Mcp/Seqeron.Mcp.Population/{Program.cs,ToolErrorMessages.cs,*.csproj}` (model server): static `[McpServerToolType]` classes, `WithTools<T>()`, a `CallToolFilter` that re-throws `ArgumentException`/`FormatException` as `McpException` (the SDK otherwise replaces the message by a generic text), `PublishAot` true, `TreatWarningsAsErrors`. A `WorkspaceException : ArgumentException` therefore reaches the model with its message through the existing filter without any change to the ten servers.
- `docs/Validation/LIMITATIONS.md` / `LimitationPolicy`: guards apply to algorithm units; the workspace is infrastructure, so it does not guard but records the caller's `Envelope` in the provenance record.

## Sources tried and not used

- en.wikipedia.org / NCBI / Europe PMC: blocked for this campaign (PREAMBLE); not needed.
- github.com/modelcontextprotocol/ext-tasks (full Tasks specification): not opened; only the overview page (S3) is cited.
- ISO/IEC 9945 text beyond the Open Group HTML (S10): not needed.

---

## Documented Corner Cases and Failure Modes

### From CWE-22/23/36/59, OWASP (S8, S9)
1. `..` segments (relative), `/abs` (absolute), prefix-check bypass `/safe_dir/../x`, sibling with common string prefix.
2. Encoded `..` (`%2e%2e%2f`, double encoding): literal text for a non-decoding handle; never decoded twice.
3. NUL injection `file%00.pdf`; backslash separator on Windows; extra trailing `. \ /`.
4. Symbolic link inside the root pointing outside (file, directory, dangling, chain, loop); link to `..` that lands on the root itself stays inside.

### From Microsoft (S11)
5. Drive-relative `C:foo`, drive-absolute `C:\`, UNC, `\\?\`, `\\.\`, root-relative `\x`; reserved device names with or without extension (`NUL.tar.gz`, `COM¹`); trailing space or period; alternate data stream `name:stream`; control characters 1-31.

### From POSIX (S10)
6. Null pathname does not resolve; more than two leading slashes equal one; `..` at the root may be the root itself (so a lexical `..` count cannot prove containment).

### From MCP (S1, S2, S3, S4)
7. Progress must increase; cancel can arrive after completion or for an unknown id and is then ignored; terminal task states are immutable; cancellation is cooperative.
8. stdout must carry only protocol messages (no console output from the helper).

### From the fix phase of the independent Stage A/B review (U8)
10. A link whose canonical target is the root itself (`a/up_to_root -> ..`, or an absolute link to the root) must not make the reserved directory addressable: the reserved rule is canonical, the accept rule for ordinary files through such a link is not changed (note A1).
11. A FIFO, socket or device node inside the root: refused as not a regular file instead of blocking `open(2)` for ever.
12. An unpaired surrogate in a parameter name or value, a tool name or version, or a handle: refused (RFC 8785 3.2.2.2 MUST); a paired surrogate is valid and is emitted as is.
13. A provenance line that is not a usable record (torn write, valid JSON that is not a record, not JSON at all): skipped and counted, never thrown on.
14. A bare `...` / `....`; a hard link to a file outside the root (L1); a component above `{NAME_MAX}`; NFC against NFD of one name; two handles differing only in case.

### From the hash standards (S13)
9. Empty input has a defined digest; inputs at or beyond one block (64 B) and multi-block messages hash identically whether read in one piece or streamed in chunks (million-'a' vector is the streaming test).

---

## Test Datasets

### Dataset: SHA-256 vectors and streaming fixtures
**Source:** S13 (published vectors) plus generated fixtures hashed by `hashlib` and `sha256sum` (tools/review/oracles/B34/workspace_oracle.py).
**File:** `tests/Seqeron/Seqeron.Mcp.Workspace.Tests/TestData/Workspace/workspace_sha256_fixtures.jsonl.gz` (10 rows, 0.8 kB): `id`, `generator` (hex / ascii / repeat / repeat_ramp / lcg, so the bytes are rebuilt in the test, nothing large is committed), `size`, `sha256`, `published`.
| id | size | sha256 |
|---|---|---|
| empty | 0 | e3b0c442...b855 |
| abc | 3 | ba7816bf...15ad |
| rfc6234_test2_1 | 56 | 248d6a61...06c1 |
| million_a | 1,000,000 | cdc76e5c...2cd0 |
| cavp_len8 / 16 / 24 | 1 / 2 / 3 | 28969cdf... / 5ca7133f... / dff2e730... |
| ramp_65537, lcg_300001, zeros_1MiB | 65,537 / 300,001 / 1,048,576 | (in file; hashlib = sha256sum) |

### Dataset: path-containment case table
**Source:** hand-built from S8-S11 (every row has a `why`). **Scope of the independent cross-check (corrected, Stage-A note A2):** `verify_cases` in the oracle script evaluates **37 of the 62 rows** independently - the 14 `ok`, 8 `EscapesRoot`, and the `Absolute` and `DriveOrUnc` rows - with Python `os.path.realpath` + `os.path.commonpath` and `PureWindowsPath`, plus a "contains a `..` segment" check; it exits 1 on any disagreement. The remaining **25 rows** (`Backslash`, `EmptySegment`, `DotSegment`, `IllegalCharacter`, `TrailingDotOrSpace`, `ReservedDeviceName`, `ReservedPath`, `NulCharacter`, `Empty`) are **hand-table only**: each carries a `why` quoting S9 or S11, but no second implementation decides them, because the rules they encode are Windows naming rules that a POSIX `realpath` cannot express. The earlier wording ("cross-checked for all rows realisable on a POSIX file system") over-stated this and is corrected here.
**File:** `.../TestData/Workspace/workspace_path_cases.jsonl.gz` (62 cases + the tree description). Tree: files `a/b.txt`, `.hidden`, `a b.txt`, `é.txt`, `%2e%2e/x.txt`; links `link_in -> a`, `a/up_to_root -> ..`, `link_out -> ../outside`, `link_file_out`, `dangling_out`, `up2 -> ../..`, `chain1 -> chain2 -> ../outside`, `loop1 <-> loop2`, `sib -> ../root-evil`; outside the root: `outside/secret.txt`, `root-evil/x.txt` (a sibling whose name starts with the root's name).
Violation codes: Empty, NulCharacter, Absolute, DriveOrUnc, Backslash, ParentSegment, DotSegment, EmptySegment, IllegalCharacter, TrailingDotOrSpace, ReservedDeviceName, ReservedPath, EscapesRoot. Where several rules apply to one input the code is the one in the file; the C# check order is a MUST only where the file says so (the first applicable rule in the order of the table in the TestSpec section 3.2).

### Dataset: provenance inputs-hash vectors
**Source:** canonical JSON texts written by hand from RFC 8785 (S14) and re-derived independently with Python `json`; digests by `hashlib`. **File:** `.../workspace_provenance_vectors.jsonl.gz` (3 rows: empty, escape/control characters/non-ASCII, UTF-16 code-unit ordering of U+1F600 before U+FF5E).

---

## Design decisions (not claims about the world; each is derived from the sources above)

- **DEC-1 Shared project.** New class library `src/Seqeron/Mcp/Seqeron.Mcp.Workspace` (+ tests `tests/Seqeron/Seqeron.Mcp.Workspace.Tests`). Reason: every server is a separate executable with its own csproj and only references `Seqeron.Genomics.*` algorithm libraries, which have no MCP SDK dependency and must not get one; the helper has to be referenced by all 11 servers and by the Oncology server and the B27-B33 tools; it needs `ModelContextProtocol` (tool attributes) and `Microsoft.Extensions.Hosting` abstractions, so it cannot live in `Seqeron.Genomics.Infrastructure`. A single project means one containment implementation to review, instead of eleven copies (README rule 3: reuse, never re-implement). It stays additive: no existing server changes until it opts in with one `ProjectReference`, one `AddSeqeronWorkspace()` and one `.WithTools<WorkspaceTools>()`.
- **DEC-2 Root = server configuration** (S6, S7): `SEQERON_WORKSPACE_ROOT` environment variable (or `WorkspaceRoot.Open(path)` in code). No model-supplied root, no MCP Roots (deprecated, informational only).
- **DEC-3 Handle grammar** (S8, S9, S10, S11): a handle is a root-relative path of `/`-separated segments; accept-known-good: every segment is non-empty, not `.`/`..`, has no character of `< > : " \ | ? *`, no code unit 0-31, **no unpaired surrogate** (RFC 8785 3.2.2.2 cannot canonicalize one, S14 item 3), does not end with space or period, and its part before the first `.` is not a reserved device name (case-insensitive). Anything else is rejected (not normalized). After the lexical check the helper canonicalizes (follows every existing link) and requires the canonical path to equal the canonical root or to start with `canonicalRoot + separator`, **and then applies the reserved-directory rule to that canonical path**: a handle whose canonical form is `.seqeron` or lies under it is rejected, whichever link led there. Doing the reserved test on the handle text alone is the validate-before-canonicalize ordering error of CWE-180 that S8 item 4 names, and it leaves the provenance log reachable through any link that resolves back to the root. The lexical half of the rule is kept only so that the obvious spelling fails without a file-system round trip. Comparison is ordinal; on Windows it is ordinal-ignore-case (S11 "Do not assume case sensitivity"). Neither a component length nor a path length is part of the grammar: POSIX leaves `{NAME_MAX}` and `{PATH_MAX}` implementation-defined, so the file system refuses an over-long component at create time instead (S10).
- **DEC-3a File type** (S8 item 3, S10): the accept-known-good strategy is applied to the *kind* of file as well. A handle that resolves to something other than a regular file or a directory - a FIFO, socket, character or block device node - is refused with `WorkspaceError.NotRegularFile` before anything is opened, because `open(2)` on such a path can block until the other end is opened and no MCP cancellation reaches a blocking synchronous open (S2 items 2 and 5). The .NET base class library does not expose the file type (for a FIFO, `File.Exists` is true, `Attributes` is `Normal`, `Length` is 0 and `UnixFileMode` carries permissions only), so the type is read from the operating system with `statx(2)` on Linux, whose buffer layout is fixed by the kernel interface and identical on every architecture. On platforms where that call does not exist the answer is "unknown" and the previous behaviour stands (L4).
- **DEC-4 Jobs as tools** (S3, S4): states `Working, Completed, Failed, Cancelled` (the `input_required` state is not needed: confirmations belong to the agent skill, MCP-VACCINE-FLOW-001).
- **DEC-5 Provenance** (S14, S15, S16): append-only JSON Lines file `<root>/.seqeron/provenance.jsonl`, one JCS-canonical object per record; `inputsHash` per S14. **Framing is U+000A (LF) alone**: RFC 8785 3.2.2.2 requires every character outside U+0000-U+001F to be emitted "as is", so escaping U+2028, U+2029 or U+0085 would break JCS conformance; a value may therefore contain them and a reader must split the file on LF, never on "any Unicode line break" (which is what Python `str.splitlines()` and `java.util.Scanner` do). **Appends are serialized by an operating-system lock** on `<root>/.seqeron/provenance.lock` (`FileShare.None`, i.e. an exclusive `flock(2)` on POSIX and an exclusive share mode on Windows), not merely by a lock inside one process: DEC-1's premise is one helper shared by eleven separate executables, so two processes would otherwise interleave their writes and tear a record. **`Read` takes no lock** and skips a line it cannot use - a torn write left by a killed process, or the still-incomplete tail of an append in flight - reporting how many it skipped, so one damaged line can never make `provenance_list` / `provenance_block` fail permanently (a `JsonException` is neither an `ArgumentException` nor a `FormatException`, so the servers' error filter would otherwise replace the message by the SDK's generic text).
- **DEC-6 Hash:** SHA-256 (S13) as 64 lower-case hex characters, computed by streaming (`System.Security.Cryptography.SHA256`, no memory proportional to file size).
- **DEC-7 Composition class name:** the composition root is `WorkspaceContext` (not `Workspace`): a type named `Workspace` collides with the namespace `Seqeron.Mcp.Workspace` for every consumer inside `Seqeron.Mcp.*` (compiler error CS0118, C# language rules on name lookup of a simple name that is both a namespace and a type).

## Known limitations (to be proposed for docs/Validation/LIMITATIONS.md at U5/U6)

- **L1** A hard link inside the root to a file elsewhere cannot be told apart from an ordinary file by path inspection; it is the operator's responsibility not to place one in the workspace (same reasoning as CWE-59: the helper judges symbolic links, not inode identity).
- **L2** TOCTOU (CWE-367, S8 item 8): the helper does not defend against another local process that swaps a directory for a link between resolution and open; on a single-user local stdio server this is inside the trust boundary of S6. The post-creation containment re-check in `Write` narrows, but does not close, the window.
- **L3** Not a sandbox (S6): a tool body that opens paths itself bypasses the helper; tools must obtain every path through `WorkspaceRoot`.
- **L4** Windows junctions / reparse points are followed with `FileSystemInfo.ResolveLinkTarget` where the platform exposes them; the Windows paths were not exercised in this Linux-only sandbox (hand-off to the owner's machine). The same hand-off covers the file-type check of DEC-3a: it is implemented with `statx(2)` and therefore answers on Linux only, so on Windows and macOS a non-regular file placed in a workspace is not yet refused. The lexical half of the grammar (drive, UNC, device, reserved names, trailing space/period) *is* enforced and tested on every platform.
- **L5 - foreign exception messages (scope of INV-14).** A message the helper only *stores* is not sanitised: `ToolCallScope.Fail(ex)` keeps the `Message` of a foreign exception verbatim, and `JobManager` keeps the message of whatever the work threw, because that is the diagnostic value of the record and the intended use by the B27-B33 tool bodies. A tool body that puts an absolute path in its own exception message therefore puts it in the provenance log and in `job_status`; keeping machine paths out of those messages is the tool author's duty. Everything the helper *raises* names handles only (48 violation messages and 7 error kinds, asserted by TestSpec S1). The one exception to "verbatim" is an unpaired surrogate in a foreign message, which is substituted by U+FFFD so that the record can still be written at all (INV-10).

---

## Assumptions

1. **ASSUMPTION A1: default job retention of 1 hour** - taken from the SDK documentation *sample* (`defaultTtl: 1 h`, S4 item 3), which is an example, not a requirement. It is configurable, and no test asserts the default (the retention mechanism is tested with an injected `TimeProvider` and an explicit value).
2. **ASSUMPTION A2: default cap of 64 KiB for `workspace_read_text`** - a design limit that keeps file content out of the model context; no source defines it. The cap parameter is configurable and tests assert the mechanism (truncation flag, never above the cap), not the number.

(Both assumptions are non-semantic defaults; no correctness property depends on them. Zero assumptions about hashing, containment, job semantics or the provenance schema.)

---

## Recommendations for Test Coverage

1. **MUST** SHA-256 of "abc", of the empty file, of the 56-byte message and of one million 'a' read from a FILE through the streaming path equal the published values - Evidence: S13.
2. **MUST** CAVP Len = 8/16/24 vectors; boundary fixtures (65,537 B, 300,001 B, 1 MiB) equal `hashlib`/`sha256sum` - Evidence: S13 + oracle.
3. **MUST** every accepted row of the case table resolves under the canonical root; every rejected row throws `WorkspaceException` with the table's violation and creates nothing on disk - Evidence: S8-S11 + oracle cross-check.
4. **MUST** sibling prefix (`root-evil`) rejected through a link; link to `..` landing on the root accepted - Evidence: S8 item 5, S8 item 7.
5. **MUST** percent text is not decoded (`%2e%2e/x.txt` is the literal directory) - Evidence: S8 item 4, S9.
6. **MUST** write through an escaping link is refused and nothing is created outside - Evidence: S8 item 7.
7. **MUST** job states, immutability of terminal states, cooperative cancel, cancel of unknown/finished job ignored, monotonic progress - Evidence: S1-S4.
8. **MUST** one provenance record per call, success and failure; `inputsHash` equals the JCS vectors; changes with an input byte or a parameter - Evidence: S14, S15, S16.
9. **MUST** no output to stdout; no network types in the assembly; `WorkspaceException` is an `ArgumentException` (existing filter passes the message) - Evidence: S5, S6, S16.
10. **SHOULD** error messages the helper raises never contain the absolute root path; concurrent appends keep every line intact; `provenance_block` renders the bio-rigor format.
11. **MUST** the reserved directory is unreachable through a link whose canonical target is the root, while an ordinary file through the same link stays reachable - Evidence: S8 item 4 (CWE-180), DEC-3.
12. **MUST** an unpaired surrogate terminates the canonicaliser and is refused in a handle; a paired surrogate is emitted as is - Evidence: S14 item 3.
13. **MUST** a FIFO, socket or device node in the root is refused rather than blocking a tool call, and the file-touching tools accept the cancellation token the SDK injects - Evidence: S2 items 2 and 5, S8 item 3.
14. **MUST** an append waits for an exclusive lock another process holds, and a log line that is not a usable record is skipped and counted instead of throwing - Evidence: DEC-1, DEC-5, S16.
15. **SHOULD** a negative record count, an out-of-range read cap, null job outputs and a failed write that created directories are all refused or cleaned up - Evidence: the published schemas and TestSpec M14/M19/M35.
16. **COULD** PROV-JSON-LD export; `resource_link` view of a handle; Windows-only cases (junctions, non-regular files) on the owner's machine.

---

## References

1. Model Context Protocol specification 2026-07-28 and 2025-11-25: https://modelcontextprotocol.io/specification/2026-07-28 (pages in S1, S2, S5, S7); https://modelcontextprotocol.io/specification/2025-11-25
2. MCP Tasks extension overview: https://modelcontextprotocol.io/extensions/tasks/overview.md
3. ModelContextProtocol C# SDK v1.0.0 docs: https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0/docs/concepts
4. MCP Local Server Security: https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security.md
5. MITRE CWE-22: https://cwe.mitre.org/data/definitions/22.html (and /23, /36, /59, /174, /180, /184, /367)
6. OWASP Path Traversal: https://owasp.org/www-community/attacks/Path_Traversal
7. The Open Group Base Specifications Issue 8 (POSIX.1-2024) 4.16: https://pubs.opengroup.org/onlinepubs/9799919799/basedefs/V1_chap04.html
8. Microsoft, File path formats on Windows systems: https://learn.microsoft.com/en-us/dotnet/standard/io/file-path-formats ; Naming Files, Paths, and Namespaces: https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file
9. Berners-Lee T., Fielding R., Masinter L. (2005). RFC 3986 URI Generic Syntax. https://www.rfc-editor.org/rfc/rfc3986
10. NIST (2015). FIPS 180-4 Secure Hash Standard. https://doi.org/10.6028/NIST.FIPS.180-4
11. Eastlake D., Hansen T. (2011). RFC 6234 US Secure Hash Algorithms. https://www.rfc-editor.org/rfc/rfc6234
12. NIST CAVP SHA test vectors (SHAVS 11.0, SHA256ShortMsg.rsp): https://csrc.nist.gov/projects/cryptographic-algorithm-validation-program/secure-hashing
13. Rundgren A., Jordan B., Erdtman S. (2020). RFC 8785 JSON Canonicalization Scheme. https://www.rfc-editor.org/rfc/rfc8785
14. Lebo T., Sahoo S., McGuinness D. (eds.) (2013). PROV-O: The PROV Ontology. W3C Recommendation. https://www.w3.org/TR/prov-o/
15. Seqeron `.claude/skills/bio-rigor/reference/provenance-format.md` (repository).

---

## Change History

- **2026-12-23**: Initial documentation (B34, U1/U2).
- **2026-12-23 (U8 fix phase)**: Corrections and additions after the independent Stage A/B review (`docs/Validation/review-2026-09/B34.md`): the cross-check scope of the path-containment table corrected to 37 of 62 rows (note A2); the Microsoft "three or more periods" citation reconciled with rule 6e (note A3); DEC-3 restated with the reserved rule on the canonical form (note A1, defect D1) and with unpaired surrogates rejected (defect D3); DEC-3a added for the file-type check (defect D4); DEC-5 restated with LF framing (defect D7), the cross-process append lock and the tolerant read (defect D2); L4 extended to the platform scope of the file-type check and L5 added for the scope of INV-14 (note A4). No source was re-interpreted and no value changed.
