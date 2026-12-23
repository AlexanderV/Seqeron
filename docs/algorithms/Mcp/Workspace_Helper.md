# MCP Workspace Helper (Handles, Jobs, Provenance)

| Field | Value |
|-------|-------|
| Algorithm Group | Mcp |
| Test Unit ID | MCP-WORKSPACE-001 |
| Related Projects | Seqeron.Mcp.Workspace (library referenced by the Seqeron MCP servers) |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

The workspace helper is the specification-driven infrastructure that lets an MCP tool exchange *files* with a model
without putting file contents, or absolute machine paths, into the conversation. It does three things. (a) It turns a
model-supplied string into a **handle**: a root-relative path that is validated against a portable, accept-known-good
grammar and whose canonical (link-free) form must stay inside a root directory configured by the server operator, never
by the model.[8][9][10][11][7] (b) It gives every file a **content identity**, the SHA-256 digest of its bytes as 64
lower-case hexadecimal characters, computed by streaming so that the memory cost does not grow with the file.[13]
(c) It records every tool call as a **provenance record** — a flat projection of a W3C PROV-O Activity — in an
append-only JSON Lines log, keyed by an RFC 8785 canonical `inputsHash`.[15][14] A fourth, smaller part manages
**long-running jobs** (start, poll, cooperative cancel, monotonic progress) with the state names of the MCP Tasks
extension, exposed as ordinary tools so that every client can poll them.[3][1][2]

Nothing here is heuristic: every rule is taken from a published specification or weakness catalogue, and the result is
exact. The containment check is a boundary **inside one trusted process**, not a sandbox: a local stdio server and its
client share one trust domain, and isolating that process is the host application's job.[6] The status is *Simplified*
rather than *Production* for one reason only: the containment, hashing and provenance rules are implemented as their
sources define them, but the job surface deliberately omits refinements the MCP Tasks extension defines (the
`input_required` status, the `tasks/get` and `tasks/cancel` methods, pushed progress notifications) — see 5.3.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A local MCP server "is an ordinary operating system process, launched by your host application, with all the access that
implies": the environment, every file the account can read and write, and unrestricted outbound network.[6] The protocol
offers no access control over the file system. The **Roots** feature, which once advertised directories to servers, is
deprecated as of protocol revision 2026-07-28 — "New implementations SHOULD NOT adopt it; existing implementations
SHOULD migrate to passing directories or files via tool parameters, resource URIs, or server configuration" — and even
when used, roots "are informational guidance rather than an access-control mechanism. The protocol does not enforce that
servers stay within roots."[7] What the specification does require is that servers "validate all resource URIs" and
"sanitize file paths to prevent directory traversal attacks when serving `file://` resources".[7]

Directory traversal is CWE-22: "Many file operations are intended to take place within a restricted directory. By using
special elements such as '..' and '/' separators, attackers can escape outside of the restricted location", which covers
both *relative* path traversal (CWE-23) and *absolute* path traversal such as `/usr/local/bin` (CWE-36).[8] Related
weaknesses: link following (CWE-59), double decoding (CWE-174), validate-before-canonicalize (CWE-180), an incomplete
denylist (CWE-184, whose own example is a denylist that omitted the Windows separator `\`), and check-then-use races
(CWE-367).[8]

Pathname resolution itself is defined by POSIX.1-2024 section 4.16: dot-dot "shall refer to the parent directory of its
predecessor directory" (and at the root "may refer to the root directory itself"); "A null pathname shall not be
successfully resolved"; more than two leading slashes "shall be treated as a single `<slash>`"; and for a symbolic link
"the system shall prefix the remaining pathname, if any, with the contents of the symbolic link", with a detected loop
failing as `[ELOOP]`.[10] Windows adds a second, incompatible family of path forms — device paths `\\?\` and `\\.\`,
UNC `\\server\share`, drive-absolute `C:\`, drive-*relative* `C:` ("a common source of bugs"), root-relative `\` — plus
reserved characters `< > : " / \ | ? *`, code units 0–31, the reserved device names `CON PRN AUX NUL COM1–COM9 COM¹ COM²
COM³ LPT1–LPT9 LPT¹ LPT² LPT³` ("NUL.txt and NUL.tar.gz are both equivalent to NUL"), the rule "Do not end a file or
directory name with a space or a period", and the warning "Do not assume case sensitivity".[11]

### 2.2 Core Model

**Handle grammar (accept known good).** A handle is a non-empty string of `/`-separated segments interpreted relative to
the root. It is accepted only when every one of the following holds; anything else is *rejected*, never repaired, because
"Reject any input that does not strictly conform to specifications" and "When validating filenames, use stringent
allowlists ... exclude directory separators" are the CWE-22 input-validation mitigations.[8]

| # | Rule | Violation code | Source |
|---|------|----------------|--------|
| 1 | the handle is not empty | `Empty` | a null pathname does not resolve[10] |
| 2 | it contains no NUL (U+0000) | `NulCharacter` | `secret.doc%00.pdf` null-byte injection[9]; "Integer value zero, sometimes referred to as the ASCII NUL character" is not a legal name character[11] |
| 3 | it does not start with `\\`, nor with an ASCII letter followed by `:` | `DriveOrUnc` | UNC, `\\?\`, `\\.\`, drive-absolute and drive-relative forms[11] |
| 4 | it does not start with `/` | `Absolute` | absolute path traversal (CWE-36); `os.path.join`-style "resets the pathname to an absolute path"[8] |
| 5 | it contains no `\` | `Backslash` | CWE-184 (denylist that omitted `\`); `\` is a separator on Windows[8][11] |
| 6a | no segment is empty | `EmptySegment` | `a//b` and a trailing `/` are not addressable names[10] |
| 6b | no segment is `.` | `DotSegment` | dot "shall refer to the directory specified by its predecessor"[10] |
| 6c | no segment is `..` | `ParentSegment` | relative path traversal (CWE-23)[8] |
| 6d | no segment contains `< > : " \| ? *` or a code unit 1–31 | `IllegalCharacter` | Windows reserved characters and control range; `name:stream` alternate data streams[11] |
| 6e | no segment ends with a space or a period | `TrailingDotOrSpace` | "all trailing periods and spaces (U+0020) are removed" by Windows normalization[11] |
| 6f | no segment's stem (before the first `.`, case-insensitive) is a reserved device name | `ReservedDeviceName` | `NUL.tar.gz` ≡ `NUL`[11] |
| 7 | the first segment is not the reserved directory | `ReservedPath` | the provenance log must not be rewritable through a tool (unit decision DEC-5) |
| 8 | the canonical form of the resolved path stays inside the canonical root | `EscapesRoot` | CWE-59 link following; canonicalize-then-compare[8] |

**Containment (rule 8).** Let `R` be the canonical root — `realpath` of the configured directory, so the root may itself
be a link — and `P` the canonical form of `R/handle`, obtained by walking the segments and following every existing
symbolic link, POSIX-style, with the not-yet-existing tail appended lexically.[10] The handle is contained iff

```
P = R   or   P starts with R + <separator>
```

Comparison is on whole path segments, not on the raw string: CWE-22 demonstrative example 4 shows that a
`path.startsWith("/safe_dir/")` test is defeated by `/safe_dir/../important.dat`, and a *sibling* directory whose name
merely begins with the root's name (`…/root-evil` next to `…/root`) also satisfies a naive prefix test.[8] Comparison is
ordinal, and ordinal-ignore-case on Windows ("Do not assume case sensitivity").[11]

**No decoding, ever.** A handle is not a URI, so no percent-decoding is applied: `%2e%2e/x.txt` addresses a literal
directory named `%2e%2e`. This is deliberate — "Inputs should be decoded and canonicalized ... before being validated
(CWE-180). Make sure that the application does not decode the same input twice (CWE-174)" — and the safe way to satisfy
both is to decode zero times.[8][9] Likewise, `..` segments are *rejected* rather than removed: the RFC 3986
`remove_dot_segments` algorithm of section 5.2.4 is purely lexical,[12] and in a tree that contains symbolic links the
lexical parent is not the real parent,[10] so lexical normalization is unsound here.

**Content identity.** For file bytes `m`, the handle's digest is `SHA-256(m)` per FIPS 180-4, rendered as 64 lower-case
hexadecimal characters.[13] SHA-256 processes the message in 512-bit blocks after length padding, so the digest of a
stream read in chunks equals the digest of the same bytes read at once; the published one-million-'a' vector is the
canonical streaming check.[13]

**Provenance.** A tool call is modelled as a PROV-O **Activity**: "something that occurs over a period of time and acts
upon or with entities", which "start and end at particular points in time (`prov:startedAtTime` and `prov:endedAtTime`)
and during their lifespan can use and generate a variety of Entities (`prov:used` and `prov:wasGeneratedBy`)".[15] Input
handles are the **Entities** the activity `used`, output handles the Entities that `wasGeneratedBy` it, and the server
(name + version) is the **Agent** the activity `wasAssociatedWith`.[15] The identity of the computation is

```
inputsHash = SHA-256( JCS( {"inputs":[{"path","sha256"}],"parameters":{...},"tool","toolVersion"} ) )
```

where `JCS` is the RFC 8785 JSON Canonicalization Scheme: "Whitespace between JSON tokens MUST NOT be emitted",
"JSON object properties MUST be sorted recursively" as "arrays of UTF-16 code units ... treated as unsigned integers,
independent of locale settings", and C0 control characters are escaped as `\b \t \n \f \r` or lower-case `\uhhhh`.[14]
All parameter values are strings, so the ES6 number serialization of RFC 8785 section 3.2.2.3 is never exercised.

**Jobs.** A job is a state machine over the MCP Tasks status names `working → {completed, failed, cancelled}`: "Tasks
begin in the `working` status and transition to one of the terminal states ... Once in a terminal state, the status
cannot change."[4][3] Progress follows the MCP progress rules: a notification carries "the current progress value so
far, an optional 'total' value, an optional 'message' value", and "The `progress` value MUST increase with each
notification, even if the total is unknown"; notifications "MUST stop after completion".[1] Cancellation follows the MCP
cancellation rules: a receiver SHOULD "Stop processing the cancelled request" but MAY ignore a notification when "The
referenced request is unknown", "Processing has already completed" or "The request cannot be cancelled", and both sides
"MUST handle these race conditions gracefully"; in the Tasks extension "Cancellation is cooperative — the server
acknowledges the intent but is not obligated to stop the work".[2][3]

### 2.3 Modeling Assumptions

The containment, hashing, job-state and provenance-schema rules rest on no assumption about the world. Two non-semantic
*defaults* are assumptions; no correctness property depends on either, and no test asserts either value.

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Default job retention of 1 hour. Taken from the C# SDK documentation *sample* (`defaultTtl: 1 h`), which is an example, not a requirement.[4] | A terminal job is evicted earlier or later than a client expects; `job_status` then reports `JobNotFound`. Configurable per `JobManager`. |
| ASM-02 | Default cap of 65,536 bytes for `workspace_read_text`. A design limit that keeps bulk data out of the model context; no source defines it. | More (or less) file content than intended reaches the conversation. Configurable per call up to 1,048,576 bytes. |

(ASM-01 = TestSpec assumption A1, ASM-02 = A2.)

### 2.4 Properties and Invariants

IDs are those of the TestSpec (`INV-01` here is `INV-1` there), so a test, this document and
`docs/Evidence/MCP-WORKSPACE-001-Evidence.md` name the same property.

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | For every accepted handle `h`, the canonical path of `Resolve(h)` equals the canonical root or starts with `canonicalRoot + separator`; no other path is ever returned or opened | containment is decided after canonicalization, on segment boundaries, which is the CWE-22 mitigation and defeats both the `/safe_dir/../x` and the `root-evil` bypasses[8][7] |
| INV-02 | `Validate(h) == None` iff `Resolve(h)` succeeds, and `Validate` never throws for any input string (NUL, lone surrogates, 100,000 characters) | both entry points run the same eight checks in the same order; "Assume all input is malicious ... Reject any input that does not strictly conform"[8] |
| INV-03 | Handles are never decoded or normalized: `%2e%2e/x` addresses the literal directory `%2e%2e` | zero decodings cannot be a double decoding (CWE-174/180); a handle is not a URI[8][9][12] |
| INV-04 | `FileHandle.Sha256` is the SHA-256 of the file's bytes as 64 lower-case hex characters and `Size` its byte length; equal bytes give equal digests | FIPS 180-4 is a deterministic function of the byte string[13] |
| INV-05 | Hashing is streaming: the digest is independent of the read buffer size and no allocation grows with the file | SHA-256 is defined over 512-bit blocks with length padding, so chunked absorption is the same computation[13] |
| INV-06 | A job is `Working` until it becomes exactly one of `Completed`, `Failed`, `Cancelled`, and a terminal state never changes | "Once in a terminal state, the status cannot change"[4][3] |
| INV-07 | Recorded progress strictly increases; a report not greater than the last accepted one is ignored; `Total` is optional | "The `progress` value MUST increase with each notification, even if the total is unknown"; the total MAY be omitted[1] |
| INV-08 | `Cancel` is cooperative: it signals the token of a working job and returns true at most once; for an unknown, already-signalled or finished job it returns false and changes nothing | a receiver MAY ignore cancellation for unknown or completed requests and MUST handle the completion race[2][3] |
| INV-09 | The assembly never writes to `Console.Out` and references no network namespace | "The server MUST NOT write anything to its `stdout` that is not a valid MCP message"[5]; a local server keeps data on the machine[6] |
| INV-10 | Every tool-call scope leaves exactly one record in the log — `ok`, `failed` or `cancelled` — including when it is disposed without completing | a reported result without provenance is not reportable (repository provenance rule)[16] |
| INV-11 | `inputsHash` is the SHA-256 of the JCS text of tool, version, inputs and parameters; it is independent of parameter insertion order and depends on input order, every input digest, every parameter value, the tool and its version | JCS sorts object members and preserves array order, so the text is a function of the value, not of the insertion order[14] |
| INV-12 | The log is append-only; each record occupies exactly one line with no embedded newline; a record read back equals the record written | JCS escapes every C0 control character, `\n` and `\r` included, so no value can break the line[14] |
| INV-13 | Every record carries a disclaimer containing "research-grade", "alpha" and "not for clinical or diagnostic use" | repository rule for every unit of this campaign |
| INV-14 | Exception messages and tool results never contain the root path or any absolute path | the machine layout is not the model's business; the root is configuration[6] |
| INV-15 | The reserved directory is not addressable by any handle (read, write, list) | rule 7 of the grammar, so the provenance log cannot be rewritten through a tool |
| INV-16 | `WorkspaceException` is an `ArgumentException` | the servers' existing `ToolErrorMessages` call-tool filter re-throws `ArgumentException` as an `McpException` carrying the message[16] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `rootDirectory` | string | required (`WorkspaceRoot.Open`) | Workspace root; server configuration, never a tool parameter[7] | must be an existing directory; may itself be a symbolic link (it is canonicalized) |
| `SEQERON_WORKSPACE_ROOT` | environment variable | unset | Root for `WorkspaceRoot.FromEnvironment` / `AddSeqeronWorkspace` | unset or whitespace ⇒ `WorkspaceError.NotConfigured` |
| `handle` | string | required | Root-relative, `/`-separated file or directory path | grammar of section 2.2; never decoded; `""` means the root only for `List` |
| `content` | `ReadOnlySpan<byte>` | required (`Write`) | Bytes to write | any length; written verbatim (the text tool encodes UTF-8 without a byte-order mark) |
| `overwrite` | bool | `false` | Replace an existing file | `false` ⇒ `WorkspaceError.AlreadyExists` when the target exists |
| `recursive` | bool | `false` | List sub-directories as well | links are listed but never descended |
| `maxBytes` | int | `65,536` (ASM-02) | Cap of `workspace_read_text` | 1 … 1,048,576 |
| `tool`, `toolVersion` | string | required (`BeginCall`) | Activity identity in the provenance record[15] | `tool` non-empty |
| `retention` | TimeSpan | 1 hour (ASM-01) | How long a terminal job stays readable[4] | measured from the job's finish time |
| `clock` | TimeProvider | `TimeProvider.System` | Clock used for job timestamps and eviction | injected for deterministic retention tests |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `FileHandle.Path` | string | the handle as supplied, root-relative, `/`-separated |
| `FileHandle.Size` | long | file length in bytes |
| `FileHandle.Sha256` | string | 64 lower-case hex characters, FIPS 180-4[13] |
| `FileEntry.{Path, Size, IsDirectory}` | string, long, bool | one directory entry; a link is reported as `Size = 0`, `IsDirectory = false` and is not followed |
| `JobSnapshot.{JobId, Tool, State, Progress, Outputs, Error, CreatedAt, FinishedAt}` | — | point-in-time view; `State` is `Working`/`Completed`/`Failed`/`Cancelled`[3]; `FinishedAt` is null while working |
| `JobProgress.{Progress, Total, Message}` | double, double?, string? | last accepted report; `Total` and `Message` optional[1] |
| `ProvenanceRecord` | record | `Schema`, `Id`, `Server`, `Tool`, `ToolVersion`, `StartedAt`, `EndedAt`, `Inputs`, `Parameters`, `InputsHash`, `Outputs`, `Status` (`ok`/`failed`/`cancelled`), `Error`, `Limitations`, `Disclaimer`[15][14] |

### 3.3 Preconditions and Validation

Every path-taking entry point validates the handle first and throws `WorkspaceException` — an `ArgumentException`
(INV-16) — with `Error = InvalidHandle` and the `PathViolation` of the first failing rule in the order of section 2.2.
`Validate` returns the same code instead of throwing and never throws (INV-02). Other error kinds: `NotConfigured` (no
root configured), `NotFound` (missing file or directory, a directory where a file is required, or an unreadable path),
`AlreadyExists` (write without `overwrite`), `StaleHandle` (`Verify` found a different size or digest), `JobNotFound`
(unknown or evicted job id). Handles are case-sensitive on POSIX and compared ordinal-ignore-case on Windows for
containment;[11] reserved device names and the reserved directory are matched case-insensitively on **every** operating
system, so a workspace and its provenance log keep their meaning when moved between platforms.[11] No message contains
an absolute path (INV-14).

## 4. Algorithm

### 4.1 High-Level Steps

1. **Open the root.** Canonicalize the configured directory (following links) and keep it plus `root + separator` for
   comparison; fail with `NotFound` when it is not an existing directory.
2. **Validate lexically.** Run rules 1–7 of section 2.2 left to right, segment by segment, and return the first
   violation.
3. **Canonicalize.** Walk `root/handle` segment by segment; on each existing segment that is a link, replace the walk
   position with the link target (absolute, or relative to the current directory) and re-queue the remaining segments;
   stop following once a segment does not exist and append the remaining tail lexically. A hop budget bounds link
   chains; exceeding it (a loop) is unresolvable and therefore an escape, matching the POSIX `[ELOOP]` failure.[10]
4. **Compare.** Accept only when the canonical path equals the canonical root or begins with `root + separator`
   (INV-01).
5. **Act.** Open, describe, write or list through the resolved path. `Write` creates parent directories inside the root
   and then *re-checks* containment of what was created, deleting it and refusing if the check fails — which narrows,
   but cannot close, the check-then-use window of CWE-367.[8]
6. **Hash.** Read the file in fixed-size chunks into an incremental SHA-256 and render the digest as lower-case hex
   (INV-04, INV-05).[13]
7. **Record.** On every tool call, open a scope, note inputs and outputs as described handles and parameters as strings,
   compute `inputsHash` from the JCS text, and append exactly one canonical JSON line to the log (INV-10 … INV-13).[14][15]
8. **Jobs.** Start work on the thread pool behind a generated id; accept only strictly increasing finite progress;
   signal the job's cancellation token on request; move to exactly one terminal state and evict it after the retention
   period (INV-06 … INV-08).[1][2][3]

### 4.2 Decision Rules and Reference Tables

| Constant | Value | Origin |
|----------|-------|--------|
| Digest | SHA-256, 64 lower-case hex characters | FIPS 180-4; RFC 6234 and the NIST/CAVP vectors used as the test oracle[13] |
| Reserved device names | `CON PRN AUX NUL COM1–COM9 COM¹ COM² COM³ LPT1–LPT9 LPT¹ LPT² LPT³` | Microsoft "Naming Files, Paths, and Namespaces"[11] |
| Reserved characters | `< > : " \| ? *` plus code units 1–31 (NUL handled by rule 2) | Microsoft, same page[11] |
| Job states | `Working`, `Completed`, `Failed`, `Cancelled` | MCP Tasks extension status names (`input_required` is not used: confirmations belong to the agent skill)[3][4] |
| Provenance file | `<root>/<reserved>/provenance.jsonl`, one JCS object per line | unit decision DEC-5 over RFC 8785[14] |
| Record schema id | `seqeron.provenance/1` | unit decision (versioned so a reader can refuse an unknown shape) |
| Root configuration | `SEQERON_WORKSPACE_ROOT`, reserved directory `.seqeron` | naming decisions of this unit; no external standard. The *mechanism* (configuration, not a model parameter) is the MCP guidance after the deprecation of Roots[7] |
| Hash read buffer | 81,920 bytes | implementation choice; INV-05 makes the digest independent of it |
| Link hop budget | 40 | implementation choice bounding the POSIX "more symbolic links were followed than the implementation allows" case[10] |
| Read cap | default 65,536, maximum 1,048,576 bytes | ASM-02 (design limit, no source) |
| Job retention | 1 hour by default | ASM-01, from the SDK sample[4] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `Validate` (lexical rules 1–7) | O(n) in the handle length | O(n) for the segment split | per-segment scan, single pass |
| Canonicalization + containment | O(d) file-system `stat`/`readlink` calls for d segments, plus up to 40 link hops | O(d) | dominated by file-system latency |
| `Describe` / `Sha256Hex(Stream)` | O(s) for s bytes | O(1) — one fixed buffer | streaming (INV-05) |
| `Write` | O(c) for c bytes written + one containment re-check | O(1) | content is written from the caller's span |
| `List` | O(e) entries (recursive: whole sub-tree) | O(e) | ordinal sort by name per directory |
| `InputsHash` | O(total length of handles and parameters), with an O(p log p) sort of p parameters | O(same) | JCS member sort[14] |
| `ProvenanceLog.Append` | O(record size), one append-only write | O(record size) | serialized within the process |
| `ProvenanceLog.Read` | O(total log size) | O(records) | the log is read whole, then trimmed to the last N |
| `JobManager` `Start`/`Get`/`Cancel` | O(1) amortized (plus an O(j) eviction sweep over j retained jobs) | O(j) | all state in memory |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [Seqeron.Mcp.Workspace](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace)

- [`WorkspaceRoot.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceRoot.cs) — `Open`, `FromEnvironment`,
  `Validate`, `Resolve`, `Describe`, `Verify`, `OpenRead`, `Write`, `List`, `Sha256Hex(ReadOnlySpan<byte>)`,
  `Sha256Hex(Stream)`.
- [`Handles.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Handles.cs) — `PathViolation`, `WorkspaceError`,
  `WorkspaceException`, `FileHandle`, `FileEntry`.
- [`Jobs.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Jobs.cs) — `JobState`, `JobProgress`, `JobSnapshot`,
  `IJobProgress`, `JobManager` (`Start`, `Get`, `List`, `Cancel`, `WaitAsync`).
- [`Provenance.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Provenance.cs) — `ProvenanceRecord`,
  `ProvenanceHash` (`CanonicalJson`, `InputsHash`), `ProvenanceLog` (`Append`, `Read`, `RenderBlock`), `ToolCallScope`.
- [`WorkspaceContext.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceContext.cs) — `WorkspaceContext`
  (`Root`, `Jobs`, `Provenance`, `BeginCall`) and `AddSeqeronWorkspace`.
- [`WorkspaceTools.cs`](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/WorkspaceTools.cs) — the ten MCP tools
  (`workspace_info`, `workspace_list`, `workspace_describe`, `workspace_read_text`, `workspace_write_text`,
  `job_status`, `job_list`, `job_cancel`, `provenance_list`, `provenance_block`).

### 5.2 Current Behavior

- **Library, not a server.** The project is a class library with no `Program.cs`. A server opts in with one
  `ProjectReference`, one `AddSeqeronWorkspace(name, version)` and one `.WithTools<WorkspaceTools>()`; nothing changes
  for a server that does not. The composition type is named `WorkspaceContext` rather than `Workspace` because a type
  named `Workspace` collides with the namespace `Seqeron.Mcp.Workspace` for consumers inside `Seqeron.Mcp.*` (C#
  error CS0118).
- **Lazy root.** `AddSeqeronWorkspace` registers a singleton factory, so a server whose `SEQERON_WORKSPACE_ROOT` is
  unset still starts; only the workspace tools then fail with `NotConfigured`.
- **Canonicalization is hand-rolled.** `.NET` offers no `realpath`, so the walk uses `FileSystemInfo.LinkTarget` per
  segment with its own hop budget, rather than `ResolveLinkTarget(returnFinalTarget: true)`, which cannot express
  "stop following at the first segment that does not exist" (needed so that a handle for a file that is about to be
  *created* can be validated). Link-target lookups that throw I/O, access, argument or not-supported exceptions are
  treated as "not a link".
- **Link entries are not followed by `List`.** A link is listed as a non-directory of size 0 so that a caller sees the
  name exists without the helper leaking the target, and a recursive listing cannot be steered out of the root.
- **Write re-check.** After creation, containment is verified again and the created file is deleted if it fails; a
  write is therefore never left outside the root by a link that appeared between resolution and creation (CWE-367,
  narrowed — see 6.2).
- **`workspace_read_text` never splits a character.** When the file is longer than the cap, the returned text is the
  longest prefix of the read bytes that ends on a UTF-8 character boundary, and `Truncated` is true; a file whose size
  equals the cap is not truncated.
- **Hashing** uses `IncrementalHash` with `HashAlgorithmName.SHA256` and a fixed 81,920-byte buffer, and
  `Convert.ToHexStringLower` for the rendering, so `Sha256Hex(span)`, `Sha256Hex(stream)` and `Describe` agree.
- **Provenance writes are serialized process-wide** by a static lock and opened in `FileMode.Append`, so concurrent
  appends from several roots or several tools never interleave a partial line. `Read` returns every record in call
  order and trims to the last N in memory. `RenderBlock` emits the repository's bio-rigor block: the title
  `Provenance`, one numbered `tool(param=value, …) → status = …, outputs = […]` line per call with parameters sorted by
  name, an `Envelope:` line carrying the distinct limitation notes (or `none guarded`) and a `Caveat:` line.[16]
- **`ToolCallScope` is idempotent.** The first of `Complete`, `Fail` or `Dispose` writes the record; later calls return
  it unchanged, so `using var call = …; call.Complete();` writes exactly one record (INV-10).
- **Jobs run on the thread pool.** `Start` returns a 32-character hexadecimal id immediately; a job that throws
  `OperationCanceledException` after its own token was signalled becomes `Cancelled`, any other exception `Failed` with
  the exception message. `List` returns jobs oldest first by start order. Eviction of terminal jobs past the retention
  period happens on every `Start`, `Get`, `List` and `Cancel`.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- The eight-rule handle grammar and its check order, with the full Windows reserved-character, trailing-space/period and
  device-name rules enforced on every operating system.[11][8]
- Canonicalize-then-compare containment on segment boundaries, including the `/safe_dir/../x` and sibling-prefix
  bypasses and symbolic links (file, directory, dangling, chained, looping, and a link to `..` that lands back on the
  root).[8][10]
- No decoding at any point (CWE-174/180 avoided by construction).[8][9]
- SHA-256 as the content identity, streaming, verified against the FIPS 180-4 / RFC 6234 / CAVP vectors.[13]
- RFC 8785 canonical JSON for `inputsHash` and for every log line: no whitespace, members sorted by UTF-16 code units,
  C0 controls escaped.[14]
- The PROV-O Activity / used-Entity / generated-Entity / associated-Agent mapping, with start and end times.[15]
- MCP job semantics: the four status names, immutable terminal states, strictly increasing progress with optional
  total, cooperative cancellation that is ignored for unknown or finished work.[1][2][3][4]
- stdio hygiene: the library writes nothing to standard output.[5]

**Intentionally simplified:**

- Jobs are exposed as **ordinary tools** rather than through the MCP Tasks extension: the extension requires per-request
  client capability negotiation, so a host that does not negotiate it could not poll at all, and the C# SDK's task API
  is marked experimental in the pinned version 1.0.0.[3][4] **Consequence:** a client sees `job_status` / `job_list` /
  `job_cancel` instead of `tasks/get` and `tasks/cancel`; the state names are identical, so a later mapping onto the
  extension needs no change to the state machine.
- The `input_required` status of the Tasks extension is not modelled.[3] **Consequence:** a job cannot ask the user a
  question mid-flight; confirmations belong to the agent-level flow instead.
- Progress is *recorded* (last accepted report) rather than pushed as `notifications/progress`.[1] **Consequence:** a
  client learns of progress by polling `job_status`; a tool that wants real notifications still has to take the SDK's
  `McpServer` or `IProgress<ProgressNotificationValue>` parameter itself.[4]
- The provenance record is a flat JSONL projection, not PROV-JSON-LD.[15] **Consequence:** consumers that expect
  PROV-O triples must map the record themselves; the projection was designed to be loss-free with respect to that
  mapping.

**Not implemented:**

- A `resource_link` view of a handle (`{"type":"resource_link","uri":"file:///…"}`).[7] **Users should rely on:** the
  handle itself, which is what every workspace tool consumes and produces.
- Inode-level identity (hard-link detection). **Users should rely on:** operator discipline about what is placed in the
  workspace — see 6.2 and CWE-59, which judges links, not inodes.[8]
- A maximum request timeout, which the cancellation page says implementations "SHOULD always enforce ... regardless of
  progress notifications".[2] **Users should rely on:** the host's own request timeout and `job_cancel`; the helper
  never imposes one on a tool body.
- `WorkspaceError.TooLarge` is defined for future size limits but is never raised by the current code.
  **Users should rely on:** the `maxBytes` range check of `workspace_read_text`, which reports an out-of-range cap as
  an `ArgumentOutOfRangeException` (also an `ArgumentException`, so the servers' error filter passes its message on).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | `workspace_info.maxReadBytes` reports the *maximum* accepted cap (1,048,576), not the default (65,536) | Deviation | a client reading the field as "what I get if I pass nothing" over-estimates by 16× | open | the default is documented in the tool's own parameter description and in ASM-02 |
| 2 | Canonicalization uses `LinkTarget` per segment with a 40-hop budget instead of `ResolveLinkTarget(returnFinalTarget: true)` | Assumption | behaviour on Windows junctions and other reparse points is untested | open | see limitation L4 in 6.2; the Evidence artifact names `ResolveLinkTarget`, the code does the walk itself (5.2) |
| 3 | `.seqeron` and `SEQERON_WORKSPACE_ROOT` are names chosen by this unit | Assumption | a workspace is not interchangeable with another tool's convention | accepted | no external standard exists; the *mechanism* is specification-driven[7] |
| 4 | Job retention default (ASM-01) and read-cap default (ASM-02) | Assumption | see 2.3 | accepted | configurable; no test asserts either value |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `""` | `Empty` | "A null pathname shall not be successfully resolved"[10] |
| `../x`, `a/../b` | `ParentSegment` (rejected, not normalized) | CWE-23; lexical normalization is unsound with links[8][10] |
| `/etc/passwd`, `//x`, `///x` | `Absolute` | CWE-36; more than two leading slashes are one slash[10][8] |
| `C:\x`, `C:x`, `\\server\share`, `\\?\x` | `DriveOrUnc` | Windows path families[11] |
| `a\b.txt` | `Backslash` | CWE-184's own counter-example[8] |
| `a//b`, `a/` | `EmptySegment` | no addressable name[10] |
| `NUL`, `NUL.tar.gz`, `COM¹`, `con.txt` | `ReservedDeviceName` on every OS | "NUL.txt and NUL.tar.gz are both equivalent to NUL"; portability of the workspace[11] |
| `a ` , `a.` | `TrailingDotOrSpace` | Windows strips trailing spaces and periods[11] |
| `name:stream` | `IllegalCharacter` | alternate data streams[11] |
| `%2e%2e/x.txt`, `..%2fetc/passwd`, `%252e%252e/x.txt` | accepted as **literal** names inside the root | no decoding, so no double decoding (CWE-174/180)[8][9] |
| `.seqeron/x`, `.SEQERON/x` | `ReservedPath` on every OS | the provenance log is not writable through a tool (INV-15) |
| link inside the root pointing outside (file, directory, dangling, chain) | `EscapesRoot` | CWE-59 link following[8] |
| link loop (`loop1 → loop2 → loop1`) | `EscapesRoot` (unresolvable) | POSIX `[ELOOP]` is an error, not a path[10] |
| link to `..` that lands back on the root (`a/up_to_root/a/b.txt`) | accepted | the canonical path is inside the root; containment is decided on the canonical form[8] |
| sibling root (`…/root-evil` reached through a link while the root is `…/root`) | `EscapesRoot` although a raw `StartsWith` would pass | CWE-22 demonstrative example 4[8] |
| empty file | digest `e3b0c442…b855`, size 0 | the published zero-length vector[13] |
| file of exactly one block (64 B), 65,537 B, 1 MiB, 1,000,000 × `a` | digest equals the published / oracle value regardless of buffering | block padding makes streaming exact (INV-05)[13] |
| `Describe` of a directory, or of a missing file | `NotFound` | a handle describes file content |
| `Write` without `overwrite` onto an existing file | `AlreadyExists`, file untouched | no silent overwrite (API contract) |
| `Verify` of a file whose bytes changed | `StaleHandle` | the handle is a content identity, not a name (INV-04) |
| `Cancel` of a completed, unknown or already-signalled job | `false`, no state change | a receiver MAY ignore such notifications; the completion race MUST be handled[2] |
| progress reports 10, 20, 15, 20, 30 | records 10, 20, 30 | progress MUST increase[1] |
| progress report after a terminal state, or NaN / ∞ / negative | ignored | notifications MUST stop after completion; a progress value is a number[1] |
| scope disposed without `Complete` | one `failed` record | a result without provenance is not reportable (INV-10)[16] |
| parameter value containing `\n` or `\r` | one log line, control characters escaped | JCS escaping[14] |

### 6.2 Limitations

- **L1 — hard links.** A hard link inside the root to a file elsewhere is indistinguishable from an ordinary file by
  path inspection; the helper judges symbolic links, not inode identity (the same scope as CWE-59).[8] Keeping hard
  links out of a workspace is the operator's responsibility.
- **L2 — check-then-use (CWE-367).** The helper resolves and then opens; a *concurrent local process* can swap a
  directory for a link in between.[8] The post-creation containment re-check in `Write` narrows the window but cannot
  close it. On a single-user local stdio server this race is inside the trust boundary the MCP security guidance
  describes.[6]
- **L3 — not a sandbox.** A tool body that opens a path itself bypasses the helper entirely; "any isolation or security
  fencing around a local server is the responsibility of the host application and of whoever operates the machine".[6]
  Every path a tool touches must come from `WorkspaceRoot`.
- **L4 — Windows junctions untested.** Reparse points and junctions are followed only as far as `LinkTarget` exposes
  them, and no Windows path was exercised: the unit was validated on Linux only. The lexical Windows forms (drive, UNC,
  device, reserved names, trailing space/period) *are* rejected and tested on every platform; junction behaviour and
  case-insensitive containment comparison remain a hand-off item.
- **Scope.** There is no size limit on `Write` or `Describe`, no quota, no expiry of files, no cross-process job
  registry (jobs live in the server process and are lost when it exits) and no authentication: the workspace is a
  containment and bookkeeping boundary, not an access-control system.
- **Status.** Research-grade, alpha, not for clinical or diagnostic use.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// A server opts in: one registration and one tool type.
builder.Services
    .AddMcpServer(o => o.ServerInfo = new() { Name = "Seqeron.Mcp.Population", Version = "1.0.0" })
    .WithStdioServerTransport()
    .WithTools<PopulationTools>()
    .WithTools<WorkspaceTools>();
builder.Services.AddSeqeronWorkspace("Seqeron.Mcp.Population", "1.0.0");

// A domain tool that reads a file and records what it did.
public static DiversityResult Diversity(WorkspaceContext ws, string reads, int k)
{
    using ToolCallScope call = ws.BeginCall("diversity_statistics", "1.0.0");
    FileHandle input = call.Input(reads);                 // PROV-O: used
    call.Param("k", k.ToString(CultureInfo.InvariantCulture));
    DiversityResult result = Compute(ws.Root.OpenRead(reads), k);
    FileHandle report = ws.Root.Write("out/diversity.tsv", Render(result));
    call.Output(report.Path);                             // PROV-O: wasGeneratedBy
    call.Complete();                                      // exactly one record (INV-10)
    return result;
}
```

**Canonical JSON walk-through.** For tool `t` version `1`, one input `{path: "reads/s1.fq", sha256: "ba7816bf…15ad"}`
and parameter `k = "21"`, the JCS text is one line with sorted members and no whitespace:

```json
{"inputs":[{"path":"reads/s1.fq","sha256":"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"}],"parameters":{"k":"21"},"tool":"t","toolVersion":"1"}
```

and `inputsHash` is the SHA-256 of its UTF-8 bytes.[14][13] Passing the parameters in a different insertion order gives
the same text and hash; changing the input's digest, the parameter value, the tool or the version gives a different one
(INV-11).

### 7.2 Applications and Use Cases

- **Large inputs without large contexts:** a FASTQ or VCF of gigabytes is referenced by a handle; the model sees a path,
  a size and a digest instead of the bytes.
- **Reproducible reports:** the bio-rigor provenance block of a reported result is rendered from the log rather than
  re-typed, so the tools, parameters and input digests in a report are the ones that actually ran.[16]
- **Long computations:** an assembly or a selection scan is started as a job, polled with `job_status` and stopped with
  `job_cancel`, instead of blocking one tool call for minutes.[3]

### 7.3 Related Tests, Evidence, or Documents

- Tests: [`tests/Seqeron/Seqeron.Mcp.Workspace.Tests`](../../../tests/Seqeron/Seqeron.Mcp.Workspace.Tests) —
  `WorkspaceRoot_PathContainment_Tests.cs` (INV-01 … INV-03, INV-15), `WorkspaceRoot_Hashing_Tests.cs`
  (INV-04, INV-05), `JobManager_Tests.cs` (INV-06 … INV-08), `ProvenanceHash_Tests.cs` (INV-11),
  `ToolCallScope_Provenance_Tests.cs` (INV-10, INV-12, INV-13), `Workspace_Architecture_Tests.cs`
  (INV-09, INV-14, INV-16), `WorkspaceTools_Tests.cs` (tool surface, read cap).
- Evidence: [MCP-WORKSPACE-001-Evidence.md](../../../docs/Evidence/MCP-WORKSPACE-001-Evidence.md)
- Test specification: [MCP-WORKSPACE-001.md](../../../tests/TestSpecs/MCP-WORKSPACE-001.md)
- Tool documentation: [`docs/mcp/tools/workspace/`](../../../docs/mcp/tools/workspace)
- Library README: [Seqeron.Mcp.Workspace](../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/README.md)

### 7.4 Change History

| Date | Version | Changes |
|------|---------|---------|
| 2026-12-23 | 1.0.0 | Initial document (MCP-WORKSPACE-001, B34 U6). |

## 8. References

<!-- Numbering follows the Evidence artifact: [n] = source Sn of docs/Evidence/MCP-WORKSPACE-001-Evidence.md -->

1. Model Context Protocol. 2026. *Progress*, specification revision 2026-07-28. https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/progress
2. Model Context Protocol. 2026. *Cancellation*, specification revision 2026-07-28. https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/cancellation
3. Model Context Protocol. 2026. *Tasks extension — overview*. https://modelcontextprotocol.io/extensions/tasks/overview
4. Model Context Protocol. 2026. *C# SDK v1.0.0 documentation: progress, cancellation, tasks*. https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0/docs/concepts
5. Model Context Protocol. 2026. *stdio transport*, specification revision 2026-07-28. https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio
6. Model Context Protocol. 2026. *Local Server Security* (and *Security Best Practices*, "Local MCP Server Compromise"). https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security
7. Model Context Protocol. 2026. *Roots* (deprecated), *Resources*, *Tools*, specification revision 2026-07-28. https://modelcontextprotocol.io/specification/2026-07-28/client/roots
8. MITRE. 2026. *CWE-22: Improper Limitation of a Pathname to a Restricted Directory ('Path Traversal')* (with CWE-23, CWE-36, CWE-59, CWE-174, CWE-180, CWE-184, CWE-367). https://cwe.mitre.org/data/definitions/22.html
9. OWASP. *Path Traversal*. https://owasp.org/www-community/attacks/Path_Traversal
10. IEEE and The Open Group. 2024. *POSIX.1-2024 (IEEE Std 1003.1-2024), Base Definitions section 4.16 Pathname Resolution*. https://pubs.opengroup.org/onlinepubs/9799919799/basedefs/V1_chap04.html
11. Microsoft. *File path formats on Windows systems*; *Naming Files, Paths, and Namespaces*. https://learn.microsoft.com/en-us/dotnet/standard/io/file-path-formats ; https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file
12. Berners-Lee, T., Fielding, R., Masinter, L. 2005. *RFC 3986: Uniform Resource Identifier (URI): Generic Syntax*, sections 5.2.4 and 6.2.2.3. https://www.rfc-editor.org/rfc/rfc3986
13. NIST. 2015. *FIPS 180-4: Secure Hash Standard*. https://doi.org/10.6028/NIST.FIPS.180-4 ; Eastlake, D., Hansen, T. 2011. *RFC 6234: US Secure Hash Algorithms*. https://www.rfc-editor.org/rfc/rfc6234 ; NIST CAVP *SHA Test Vectors* (SHAVS, `SHA256ShortMsg.rsp`). https://csrc.nist.gov/projects/cryptographic-algorithm-validation-program/secure-hashing
14. Rundgren, A., Jordan, B., Erdtman, S. 2020. *RFC 8785: JSON Canonicalization Scheme (JCS)*. https://www.rfc-editor.org/rfc/rfc8785
15. Lebo, T., Sahoo, S., McGuinness, D. (eds.). 2013. *PROV-O: The PROV Ontology*. W3C Recommendation, 30 April 2013. https://www.w3.org/TR/prov-o/
16. Seqeron repository. *bio-rigor provenance format*, `.claude/skills/bio-rigor/reference/provenance-format.md`, and the gold-standard server conventions of `src/Seqeron/Mcp/Seqeron.Mcp.Population`.
