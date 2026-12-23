# Test Specification: MCP-WORKSPACE-001

**Test Unit ID:** MCP-WORKSPACE-001
**Area:** MCP (shared helper of the MCP servers)
**Algorithm:** Workspace handles (path containment + SHA-256 content hash), long-running jobs (start / poll / cancel / progress), per-call provenance record
**Status:** ☑ Implemented and reviewed (U1-U7 done; independent Stage A/B at U8 returned A PASS-WITH-NOTES / B FAIL, and its defects D1-D12 and notes A1-A5 are fixed - see `docs/Validation/review-2026-09/B34.md`)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23 (fix phase of the independent Stage A/B review)

Research-grade, alpha, not for clinical or diagnostic use.

---

## 1. Evidence Summary

Full text and verbatim extracts: `docs/Evidence/MCP-WORKSPACE-001-Evidence.md` (sources S1-S16; "S" numbers below refer to it).

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | MCP specification 2026-07-28 / 2025-11-25, Progress | 1 | https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/progress.md | 2026-12-23 |
| S2 | MCP specification, Cancellation | 1 | https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/cancellation.md | 2026-12-23 |
| S3 | MCP Tasks extension overview | 2 | https://modelcontextprotocol.io/extensions/tasks/overview.md | 2026-12-23 |
| S4 | ModelContextProtocol C# SDK v1.0.0 docs (progress, cancellation, tasks) | 3 | https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0/docs/concepts | 2026-12-23 |
| S5 | MCP specification, stdio transport | 1 | https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio.md | 2026-12-23 |
| S6 | MCP Local Server Security / Security Best Practices | 2 | https://modelcontextprotocol.io/docs/2026-07-28/tutorials/security/local-server-security.md | 2026-12-23 |
| S7 | MCP specification, Roots (deprecated), Resources, Tools | 1 | https://modelcontextprotocol.io/specification/2026-07-28/client/roots.md | 2026-12-23 |
| S8 | MITRE CWE-22 (+23, 36, 59, 174, 180, 184, 367) | 1 | https://cwe.mitre.org/data/definitions/22.html | 2026-12-23 |
| S9 | OWASP Path Traversal | 2 | https://owasp.org/www-community/attacks/Path_Traversal | 2026-12-23 |
| S10 | POSIX.1-2024 4.16 Pathname Resolution | 1 | https://pubs.opengroup.org/onlinepubs/9799919799/basedefs/V1_chap04.html | 2026-12-23 |
| S11 | Microsoft file path formats; Naming Files, Paths, and Namespaces | 2 | https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file | 2026-12-23 |
| S12 | RFC 3986 (5.2.4, 6.2.2.3) | 1 | https://www.rfc-editor.org/rfc/rfc3986 | 2026-12-23 |
| S13 | FIPS 180-4; NIST SHA-256 examples; RFC 6234; NIST CAVP SHA256ShortMsg | 1 | https://doi.org/10.6028/NIST.FIPS.180-4 | 2026-12-23 |
| S14 | RFC 8785 JSON Canonicalization Scheme | 1 | https://www.rfc-editor.org/rfc/rfc8785 | 2026-12-23 |
| S15 | W3C PROV-O Recommendation | 1 | https://www.w3.org/TR/prov-o/ | 2026-12-23 |
| S16 | bio-rigor `provenance-format.md`; Population server (repo convention) | project | `.claude/skills/bio-rigor/reference/provenance-format.md` | 2026-12-23 |

### 1.2 Key Evidence Points

1. Progress values MUST increase; total optional; tokens unique; notifications stop after completion - S1.
2. Cancellation is a notification the server SHOULD honour, MAY ignore for unknown or finished requests, and MUST tolerate racing with completion - S2; task cancellation is cooperative, terminal states immutable - S3, S4.
3. stdout of a stdio server carries only MCP messages - S5. Client and stdio server share one trust domain; the helper's containment is a boundary inside one process, not a sandbox - S6.
4. The root is configuration, passed handles are tool parameters; Roots are deprecated and informational only - S7.
5. Path traversal = `..`, absolute paths, symlinks, encodings, NUL; mitigation = accept-known-good + canonicalize (realpath) + never decode twice; a string-prefix test is not containment - S8, S9.
6. Windows forms (drive, drive-relative, UNC, device paths, reserved names, trailing space/period, `: * ? " < > |`) and POSIX rules (null pathname fails, `///` = `/`, `..` at root, ELOOP) - S10, S11.
7. SHA-256 digests of "abc", the empty message, the 448-bit message and one million 'a' are published - S13.
8. JCS gives a hashable canonical JSON; PROV-O models a tool call as Activity that used input Entities and generated output Entities, associated with an Agent - S14, S15.
9. A provenance block lists tool, parameters, outputs, envelope, caveat in call order - S16.

### 1.3 Documented Corner Cases

See Evidence "Documented Corner Cases" 1-9: encoded `..` is literal text; NUL; sibling name prefix; link to `..` that lands on the root; link loop; dangling link; cancel after completion; unknown job id; equal / decreasing progress; empty file; block-boundary file sizes.

### 1.4 Known Failure Modes / Pitfalls

1. `startsWith(root)` containment bypass (`/safe_dir/../x`, `root-evil`) - S8 example 4.
2. `Path.Combine(root, userInput)` discards the root when the input is absolute - S8 observed example (os.path.join) and the same .NET behaviour documented in S11 (rooted second argument); handles are validated before any join.
3. Decode-then-validate or decode-twice - S8 (CWE-174/180).
4. Denylist missing `\` - S8 (CWE-184).
5. Check-then-use race (CWE-367) - Known limitation L2.
6. Hard links - Known limitation L1.

---

## 2. Canonical Methods Under Test

Proposed public API (namespace `Seqeron.Mcp.Workspace`, project `src/Seqeron/Mcp/Seqeron.Mcp.Workspace`, additive; all types are new). `AOT-safe`: no reflection beyond the SDK's own tool binding; JSON via source-generated `JsonSerializerContext`.

```csharp
// ---- handles ----
public enum PathViolation { None, Empty, NulCharacter, DriveOrUnc, Absolute, Backslash, EmptySegment, DotSegment,
                            ParentSegment, IllegalCharacter, TrailingDotOrSpace, ReservedDeviceName, ReservedPath, EscapesRoot }
public enum WorkspaceError { NotConfigured, InvalidHandle, NotFound, AlreadyExists, StaleHandle, TooLarge, JobNotFound,
                            NotRegularFile, Busy }   // NotRegularFile: FIFO/socket/device; Busy: the provenance lock stayed held
public sealed class WorkspaceException : ArgumentException {          // ArgumentException: the existing ToolErrorMessages filter passes the message on
    public WorkspaceError Error { get; }  public PathViolation Violation { get; } }
public readonly record struct FileHandle(string Path, long Size, string Sha256);   // Path: root-relative, '/' separated; Sha256: 64 lower-case hex
public readonly record struct FileEntry(string Path, long Size, bool IsDirectory);

public sealed class WorkspaceRoot {
    public const string EnvironmentVariable = "SEQERON_WORKSPACE_ROOT";
    public const string ReservedDirectory = ".seqeron";
    public static WorkspaceRoot Open(string rootDirectory);            // must be an existing directory; the root itself may be a link
    public static WorkspaceRoot FromEnvironment();                     // WorkspaceError.NotConfigured when unset/empty
    public PathViolation Validate(string handle);                      // None = acceptable; never throws for bad input
    public string Resolve(string handle);                              // absolute path inside the root, or WorkspaceException(InvalidHandle, violation)
    public FileHandle Describe(string handle, CancellationToken ct = default);   // size + streaming SHA-256; NotFound if absent or a directory
    public FileHandle Verify(FileHandle expected, CancellationToken ct = default);   // re-describes; StaleHandle when size or hash differ
    public Stream OpenRead(string handle);
    public FileHandle Write(string handle, ReadOnlySpan<byte> content, bool overwrite = false, CancellationToken ct = default);
    public IReadOnlyList<FileEntry> List(string directoryHandle = "", bool recursive = false);   // "" = the root; never lists ReservedDirectory
    public static string Sha256Hex(ReadOnlySpan<byte> data);
    public static string Sha256Hex(Stream data, CancellationToken ct = default);   // streaming, 81,920-byte buffer or similar; no allocation proportional to the size
}

// ---- jobs ----
public enum JobState { Working, Completed, Failed, Cancelled }
public sealed record JobProgress(double Progress, double? Total, string? Message);
public sealed record JobSnapshot(string JobId, string Tool, JobState State, JobProgress? Progress,
                                 IReadOnlyList<FileHandle> Outputs, string? Error, DateTimeOffset CreatedAt, DateTimeOffset? FinishedAt);
public interface IJobProgress { void Report(double progress, double? total = null, string? message = null); }
public sealed class JobManager {
    public JobManager(TimeProvider? clock = null, TimeSpan? retention = null);
    public string Start(string tool, Func<IJobProgress, CancellationToken, Task<IReadOnlyList<FileHandle>>> work);
    public JobSnapshot Get(string jobId);                              // WorkspaceError.JobNotFound
    public IReadOnlyList<JobSnapshot> List();
    public bool Cancel(string jobId);                                  // true only when a Working job was signalled; false for unknown / finished
    public Task<JobSnapshot> WaitAsync(string jobId, CancellationToken ct = default);   // for tests and in-process callers
}

// ---- provenance ----
public sealed record ProvenanceRecord(string Schema, string Id, string Server, string Tool, string ToolVersion,
    DateTimeOffset StartedAt, DateTimeOffset EndedAt, IReadOnlyList<FileHandle> Inputs,
    IReadOnlyDictionary<string, string> Parameters, string InputsHash, IReadOnlyList<FileHandle> Outputs,
    string Status /* "ok" | "failed" | "cancelled" */, string? Error, IReadOnlyList<string> Limitations, string Disclaimer);
public static class ProvenanceHash { public static string CanonicalJson(string tool, string toolVersion,
    IReadOnlyList<FileHandle> inputs, IReadOnlyDictionary<string,string> parameters);
    public static string InputsHash(string tool, string toolVersion, IReadOnlyList<FileHandle> inputs, IReadOnlyDictionary<string,string> parameters); }
public sealed class ProvenanceLog { public ProvenanceLog(WorkspaceRoot root);
    public const string LogFileName = "provenance.jsonl"; public const string LockFileName = "provenance.lock";
    public void Append(ProvenanceRecord record);                       // one line in <root>/.seqeron/provenance.jsonl, append-only,
                                                                       // serialized by an OS lock (cross-process, not only cross-thread)
    public IReadOnlyList<ProvenanceRecord> Read(int? last = null);      // ArgumentOutOfRangeException when last < 0
    public IReadOnlyList<ProvenanceRecord> Read(int? last, out int skippedLines);   // skips an unusable line, never throws for one
    public static string RenderBlock(IEnumerable<ProvenanceRecord> records); }   // bio-rigor "Provenance" block text

// ---- composition: what a tool author writes ----
public sealed class WorkspaceContext {                                       // DI singleton: Root + Jobs + Provenance + server identity
    public WorkspaceContext(WorkspaceRoot root, string serverName, string serverVersion, JobManager? jobs = null);
    public WorkspaceRoot Root { get; }  public JobManager Jobs { get; }  public ProvenanceLog Provenance { get; }
    public ToolCallScope BeginCall(string tool, string toolVersion);
}
public sealed class ToolCallScope : IDisposable {
    public FileHandle Input(string handle);                            // Describe + remember as input
    public FileHandle Output(string handle);                           // Describe + remember as output
    public ToolCallScope Param(string name, string value);             // value formatted by the caller (invariant culture)
    public ToolCallScope Limitation(string envelopeNote);
    public ProvenanceRecord Complete();                                // appends the record (status ok)
    public ProvenanceRecord Fail(Exception error);                     // appends the record (status failed / cancelled)
    public void Dispose();                                             // not completed -> appends a failed record: every call leaves a record
}

// ---- wiring and tools (WorkspaceTools registered with .WithTools<WorkspaceTools>()) ----
public static class WorkspaceServiceCollectionExtensions {
    public static IServiceCollection AddSeqeronWorkspace(this IServiceCollection services, string serverName, string serverVersion); }
[McpServerToolType] public sealed class WorkspaceTools(WorkspaceContext workspace) {
    // workspace_info (ReadOnly), workspace_list (ReadOnly), workspace_describe (ReadOnly), workspace_read_text (ReadOnly, capped),
    // workspace_write_text, job_status (ReadOnly), job_list (ReadOnly), job_cancel, provenance_list (ReadOnly), provenance_block (ReadOnly) }
```

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `Validate`, `Resolve` | WorkspaceRoot | **Canonical** | containment; data-driven by the oracle case table |
| `Sha256Hex(Stream)`, `Describe`, `Verify` | WorkspaceRoot | **Canonical** | published vectors + oracle fixtures |
| `Write`, `OpenRead`, `List`, `FromEnvironment`, `Open` | WorkspaceRoot | **Canonical** | containment on create, reserved dir, root as link |
| `Start`, `Get`, `Cancel`, `List`, `WaitAsync`, `IJobProgress.Report` | JobManager | **Canonical** | S1-S4 semantics |
| `CanonicalJson`, `InputsHash` | ProvenanceHash | **Canonical** | RFC 8785 vectors |
| `BeginCall`, `Input`, `Output`, `Param`, `Complete`, `Fail`, `Dispose` | ToolCallScope | **Canonical** | one record per call |
| `Append`, `Read`, `RenderBlock` | ProvenanceLog | **Canonical** | append-only JSONL, bio-rigor block |
| `WorkspaceTools.*` | WorkspaceTools | **Delegate** | Schema + Binding + one delegation test each (S16 neighbours) |
| `AddSeqeronWorkspace` | extensions | **Delegate** | DI smoke test |

Justification of the shape (kept small): one root, one handle type, one job manager, one provenance log, one scope object. A domain tool of B27-B33 needs three lines (`using var call = ws.BeginCall(...)`, `call.Input(h)`, `call.Output(h)`; `ws.Jobs.Start(...)` for long steps). Nothing existing changes (additive); `Seqeron.Mcp.Population` etc. opt in with one project reference, one `AddSeqeronWorkspace(...)` and one `.WithTools<WorkspaceTools>()`.

---

## 3. Invariants

### 3.1 Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | For every handle `h` accepted by `Resolve`, the canonical (link-free) path of `Resolve(h)` equals the canonical root or starts with `canonicalRoot + separator`; no other path is ever returned or opened | Yes | S8 items 1-5, 7; S7 item 2 |
| INV-2 | `Validate(h) == None` iff `Resolve(h)` succeeds; `Validate` never throws for any string (including NUL, lone surrogates, 100,000 characters) | Yes | S8 item 3 (reject, never crash) |
| INV-3 | Handles are never decoded or normalized: `Resolve("%2e%2e/x")` addresses the literal directory `%2e%2e` | Yes | S8 item 4, S9 item 2 |
| INV-4 | `FileHandle.Sha256` is the SHA-256 of the file's bytes (64 lower-case hex); `Size` is its length; equal bytes give equal hashes, different bytes different hashes (for the fixtures) | Yes | S13 vectors, oracle |
| INV-5 | Hashing is streaming: result is independent of the read buffer size and of file size (no memory proportional to the size) | Yes (equal to oracle for 1 MiB; allocation check COULD) | S13 (million-a), oracle |
| INV-6 | A job's state is `Working` until it becomes exactly one of `Completed / Failed / Cancelled`; a terminal state never changes | Yes | S3 item 2, S4 item 3 |
| INV-7 | Recorded progress values strictly increase; a report that is not greater than the last recorded one is ignored; `Total` is optional | Yes | S1 item 3 |
| INV-8 | `Cancel` is cooperative: it signals the `CancellationToken` of a working job and returns true once; for unknown or finished jobs it returns false and changes nothing | Yes | S2 items 3, 4; S3 item 3 |
| INV-9 | The helper assembly never writes to `Console.Out`, references no network assembly (`System.Net.Http`, `System.Net.Sockets`, `System.Net.Primitives`) of its own and no member of its own types mentions a `System.Net` type, so the helper itself makes no network call. (Scope: the MCP SDK and `Microsoft.Extensions.Hosting` pull HTTP into the *server process* transitively; that is outside what this unit can assert.) | Yes | S5 item 1; S6 item 2 |
| INV-10 | Every `ToolCallScope` leaves exactly one record in the log, `ok` or `failed`/`cancelled` (including when disposed without `Complete`) | Yes | S16 (provenance rule: result without provenance is not reportable) |
| INV-11 | `InputsHash` = SHA-256 of the JCS text of `{"inputs":[{"path","sha256"}],"parameters":{...},"tool","toolVersion"}`; it is independent of parameter insertion order, depends on input order, on every input hash, on every parameter value, tool and version | Yes | S14 items 2-4; oracle vectors |
| INV-12 | The log is append-only and **framed on U+000A (LF)**: each record occupies exactly one LF-delimited line, holds no U+000A or U+000D, and a record read back equals the record written - including appends from several processes, which an operating-system lock serializes. A reader must split on LF alone: RFC 8785 3.2.2.2 requires U+2028, U+2029 and U+0085 to be emitted *as is*, so they can occur inside a value and "any Unicode line break" is not the framing | Yes | S14 3.2.2.2 and 3.2.3 (C0 controls escaped, everything else literal); DEC-1 (eleven executables) |
| INV-13 | Every record carries `Disclaimer` containing "research-grade", "alpha", "not for clinical or diagnostic use" | Yes | PREAMBLE rule (campaign requirement RESEARCH-GRADE) |
| INV-14 | Every message the helper **itself raises**, and every field the helper itself fills in a tool result, names handles only and never the root path or any absolute path. A message the helper only **stores** - the `Message` of a foreign exception handed to `ToolCallScope.Fail` or thrown by the work of a job - is kept verbatim, because that is its diagnostic value and the intended use by the B27-B33 tool bodies; sanitising it is the tool author's duty | Yes | design (privacy of the machine layout; S6 item 1) - SHOULD, see S1 |
| INV-15 | `.seqeron/` is not addressable by any handle (read, write, list). The rule is decided on the **canonical** path, after every link is followed, so no link that resolves back to the root makes the reserved directory reachable; this is also the order CWE-22 prescribes ("decoded and canonicalized ... before being validated (CWE-180)") | Yes | DEC-3 / DEC-5 (the log cannot be rewritten through a tool); S8 item 4 |
| INV-16 | `WorkspaceException` is an `ArgumentException` | Yes | S16 (existing `ToolErrorMessages` filter) |

### 3.2 Check order of `Validate` (so that the table has one answer per input)

1. `Empty` (empty string) - 2. `NulCharacter` - 3. `DriveOrUnc` (starts with `\\`, or an ASCII letter followed by `:`) - 4. `Absolute` (starts with `/`) - 5. `Backslash` (contains `\`) - 6. per segment, left to right: `EmptySegment`, `DotSegment` (`.`), `ParentSegment` (`..`), `IllegalCharacter` (`< > : " | ? *` or code unit 1-31), `TrailingDotOrSpace`, `ReservedDeviceName` (stem before the first `.`, trimmed, case-insensitive, equals one of the S11 list) - 7. `ReservedPath`, lexical half (first segment equals `.seqeron`, ordinal-ignore-case) - 8. file-system step: canonicalization of the existing prefix, including links, loops and dangling links, then `EscapesRoot` when the canonical path is neither the canonical root nor below it, and `ReservedPath` when it **is** below the canonical root but inside `.seqeron` (rule 7 on the canonical form). Each rejected row of the oracle case table has exactly one expected code under this order.

**Resolution of the M12 / INV-15 contradiction (Stage-A note A1).** Under a purely *lexical* rule 7, M12 ("a link to `..` that lands on the root is accepted") and INV-15 (".seqeron is not addressable by any handle") cannot both hold: a handle such as `a/up_to_root/.seqeron/provenance.jsonl` passes the lexical rule and resolves into the reserved directory. Both halves are individually sourced, so neither is dropped; rule 7 is instead stated on the **canonical** form. M12 keeps its accept rule for ordinary files (`a/up_to_root/a/b.txt` is still accepted, M36 asserts it), and INV-15 becomes true for every handle, lexical or link-borne. The reserved rule is the canonical one; the lexical half stays only so that the obvious spelling fails without a file-system round trip.

---

## 4. Test Cases

Data files (committed, small): `tests/Seqeron/Seqeron.Mcp.Workspace.Tests/TestData/Workspace/workspace_sha256_fixtures.jsonl.gz` (10 rows), `workspace_path_cases.jsonl.gz` (tree + 62 cases), `workspace_provenance_vectors.jsonl.gz` (3 rows); regenerated by `python3 -I tools/review/oracles/B34/workspace_oracle.py` (hashlib + sha256sum + Python realpath/commonpath/PureWindowsPath; independent of C#). The test project loads them with a 15-line local gzip/JSONL reader (the `OracleData` helper belongs to `Seqeron.Genomics.Tests`).

### 4.1 MUST Tests (Required - every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Hash "abc" | file containing "abc" -> `Describe` | Size 3; ba7816bf...15ad | S13 (NIST example, RFC 6234 TEST1) |
| M2 | Hash empty file | 0-byte file | Size 0; e3b0c442...b855 | S13 CAVP Len=0; sha256sum |
| M3 | Hash 56-byte message | RFC 6234 TEST2_1 text | 248d6a61...06c1 | S13 |
| M4 | Hash 1,000,000 x 'a' from a file (streaming) | `Describe` on a 1 MB file | cdc76e5c...2cd0 | S13 RFC 6234 TEST3 |
| M5 | CAVP short messages | bytes d3 / 11af / b4190e | 28969cdf... / 5ca7133f... / dff2e730... | S13 CAVP |
| M6 | Buffer-boundary fixtures | ramp 65,537 B, lcg 300,001 B, zeros 1 MiB; data-driven from `workspace_sha256_fixtures` for all 10 rows | digest and size equal the oracle row | oracle (hashlib = sha256sum) |
| M7 | `Sha256Hex(ReadOnlySpan)` equals `Sha256Hex(Stream)` equals `Describe` for every fixture | consistency across the three entry points | equal; 64 chars `[0-9a-f]` | INV-4, S13 |
| M8 | Accepted rows of the case table | every `expected = ok` row (14): `Validate` None, `Resolve` returns a path whose canonical form is under the canonical root; tree built exactly as `TREE` | INV-1 holds; `Resolve` result ends with the expected file for existing rows | S8, S9, S10, S11 + oracle realpath cross-check |
| M9 | Lexical rejected rows | every non-`EscapesRoot`, non-`ok` row (40 rows): `Validate` returns the table code; `Resolve` throws `WorkspaceException` with `Error = InvalidHandle` and that `Violation` | exact code per row under the 3.2 order; nothing created on disk | S8-S11 (hand table) |
| M10 | Symlink escape rows | `link_out/secret.txt`, `link_out`, `link_file_out`, `dangling_out`, `up2/outside/secret.txt`, `chain1/secret.txt`, `loop1`, `sib/x.txt` -> `EscapesRoot` | rejected; Python `realpath`/`commonpath` agrees (oracle) | S8 item 7 (CWE-59), S10 item 3 (ELOOP) |
| M11 | Sibling with common name prefix | root `.../root`, sibling `.../root-evil`, link `sib -> ../root-evil` | `sib/x.txt` rejected although `string.StartsWith(root)` is true | S8 example 4 |
| M12 | Link to `..` that lands on the root, and link inside | `a/up_to_root/a/b.txt`, `link_in/b.txt` accepted | accepted | S8 item 4 (canonicalize then compare) |
| M13 | No decoding | `%2e%2e/x.txt` resolves to the literal directory; `..%2fetc/passwd` and `%252e%252e/x.txt` accepted and addressed literally | accepted, canonical path inside root | S8 (CWE-174/180), S9 item 2 |
| M14 | Write refuses to leave the root | `Write("link_out/new.txt", ...)` and `Write("../x", ...)` | `WorkspaceException`; no file exists under `outside/` afterwards | S8 item 7 |
| M15 | Write then Describe round trip | write bytes of fixture `abc` to `new/sub/f.txt` | returned handle equals oracle size and digest; parent dirs created inside root; second write without `overwrite` -> `AlreadyExists`, with `overwrite` replaces | S13; design (no silent overwrite) is the documented API contract |
| M16 | Verify | unchanged file -> same handle; one byte changed -> `StaleHandle`; deleted -> `NotFound` | as stated | INV-4 (abc vs empty digests differ, S13) |
| M17 | Root canonicalization | `Open` on a path that is a symlink to a directory: handles inside accepted, a link out of the real directory rejected; `Open` on a file or missing path -> `NotFound`; `FromEnvironment` unset -> `NotConfigured` | as stated | S8 item 4 (realpath), S7 item 5 |
| M18 | Reserved directory | `.seqeron/x`, `.SEQERON/x` (rejected on every OS) for read/write/list; `List("")` omits `.seqeron` | `ReservedPath` | INV-15 / DEC-3 |
| M19 | Job lifecycle | work reports 0.5 then returns outputs: state `Working` then `Completed`; `Outputs` equal the returned handles; terminal state does not change after later `Cancel` | as stated | S3 item 2, S4 item 3 |
| M20 | Job failure | work throws -> `Failed`, `Error` message set, `Get` does not throw, `Outputs` empty | as stated | S3 item 2 (`failed`) |
| M21 | Cooperative cancel | `Cancel` on a working job cancels its token, state `Cancelled`; second `Cancel` false; `Cancel` on a completed job false and state stays `Completed`; `Cancel("nope")` false | as stated | S2 items 3-4; S3 item 3 |
| M22 | Progress monotonic | reports 10, 20, 15, 20, 30 with total 100 -> recorded 10, 20, 30; message of the last accepted report kept; report after completion ignored; `Total` may be null; fractional values allowed | as stated | S1 items 2-4 |
| M23 | Unknown id | `Get("nope")` -> `WorkspaceException(JobNotFound)` | as stated | S2 item 4 (unknown ids), design for Get |
| M24 | Retention | with injected `TimeProvider` and `retention = 10 min`: terminal job still readable at 9 min, `JobNotFound` after 10 min; a Working job is never evicted | as stated | S3 item 4 (TTL), S4 item 3; value not asserted for the default (A1) |
| M25 | Provenance record content | a scope with one input (fixture abc), one output, two parameters, `Complete()` -> log has one record with tool, version, server, `Inputs[0].Sha256` = oracle digest, `Outputs`, `Parameters`, `Status = "ok"`, `StartedAt <= EndedAt`, schema string | fields as stated | S15 item 3, S16 |
| M26 | Failure and abandonment record | `Fail(ex)` -> status `failed` with message; `Dispose` without `Complete` -> status `failed`; cancelled exception -> `cancelled`; exactly one record each | INV-10 | S16 |
| M27 | `InputsHash` vectors | `prov_empty`, `prov_escape`, `prov_utf16_order` of `workspace_provenance_vectors`: `CanonicalJson` equals the `canonical` text and `InputsHash` the digest | exact strings | S14 items 2-3; oracle |
| M28 | `InputsHash` sensitivity | change one input byte (hash), one parameter value, the tool, the version, the input order -> different hash; swap parameter insertion order -> same hash | as stated | S14 item 2; INV-11 |
| M29 | Log format | after N appends: N lines, each parses as one JSON object, a parameter value containing `\n` and `\r` still occupies one line, earlier lines are byte-identical after another append, `Read(last: 2)` returns the last two equal to what was written | as stated | S14 item 3, INV-12 |
| M30 | Disclaimer | every record contains the three phrases of INV-13 | as stated | PREAMBLE (research-grade rule) |
| M31 | Provenance block | `RenderBlock` of 2 records: header `Provenance`, lines `1) tool(param=value, ...) -> ...` in call order, then `Envelope:` (from `Limitation`, or `none guarded`) and `Caveat:` lines | text equals the hand-written expected block from `provenance-format.md` layout | S16 |
| M32 | stdout silence | with `Console.Out` replaced by a StringWriter, run M8, M15, M19, M25 operations | writer empty | S5 item 1 |
| M33 | No network dependency | the assembly's referenced assemblies contain neither `System.Net.Http` nor `System.Net.Sockets` nor `System.Net.Primitives` types used by the helper (reflection over `GetReferencedAssemblies` and over its own types' members) | none | S6 item 2, roadmap "servers stay local over stdio" |
| M34 | Error type compatibility | `WorkspaceException` is assignable to `ArgumentException`; the repo's `ToolErrorMessages.Filter` shape turns it into an `McpException` carrying the message (test uses a copy of the filter delegate or the Population filter via InternalsVisibleTo-free reflection-free harness: the test calls the SDK `McpException` wrap itself) | message preserved | S16 |
| M35 | Tool schema and binding | each `WorkspaceTools` tool: name, `ReadOnly` flag, `[Description]`, model-facing parameter names (a `CancellationToken` is injected by the SDK, carries no `[Description]` and is not part of the input schema); input validation errors surface as `WorkspaceException`; `workspace_describe` of the abc fixture returns the oracle digest and size (delegation) | as stated | S16 (neighbour tests), S7 item 4, S4 item 2 |
| M36 | Reserved directory on the canonical form | with `a/up_to_root -> ..` and an absolute `selfroot -> <root>`: `Validate`, `OpenRead`, `Write(overwrite: true)` and `Describe` of `<link>/.seqeron/provenance.jsonl` -> `ReservedPath`, the log on disk unchanged, `List("<link>")` omits `.seqeron`; `<link>/a/b.txt` still accepted (M12) | `ReservedPath`; the provenance log is not readable, listable or forgeable through any link | INV-15, S8 item 4 (CWE-180 ordering), DEC-5 |
| M37 | Non-regular files and cancellation | `mkfifo <root>/pipe.fifo`: `Describe` and `Write(overwrite: true)` return within 10 s with `WorkspaceError.NotRegularFile` instead of blocking in `open(2)`; `List` reports the entry without blocking; `Describe`/`Write` with an already-signalled `CancellationToken` throw `OperationCanceledException`; `workspace_describe` / `workspace_read_text` / `workspace_write_text` each take the SDK-injected token | as stated | S2 items 2 and 5 (stop processing, enforce a maximum timeout), S4 item 2, S8 item 3 (accept known good - the file *type* too) |
| M38 | Cross-process append and tolerant read | an exclusive lock held on `.seqeron/provenance.lock` through a second descriptor (what another process does) makes `Append` wait and then succeed, with both records intact; a second workspace's `Append` is unaffected; a log holding a torn line, a valid-JSON non-record and a non-JSON line yields every intact record and `skippedLines = 3` without throwing | as stated | INV-12, DEC-1 (eleven executables), S16 (the error filter only passes `ArgumentException`/`FormatException`) |
| M39 | Lone surrogates | `CanonicalJson` / `InputsHash` throw `ArgumentException` for an unpaired surrogate in a parameter value, a parameter name, the tool, the version or an input path; a valid surrogate pair is still emitted as is; `Validate` of a handle with an unpaired surrogate -> `IllegalCharacter` and nothing is created; `Param` / `Limitation` / `BeginCall` reject one and the scope still leaves exactly one record | throws; no digest equal to the U+FFFD twin exists | S14 item 3 (3.2.2.2 MUST), INV-11, INV-10 |
| M40 | Negative `last` | `ProvenanceLog.Read(-1 / -5 / int.MinValue)` -> `ArgumentOutOfRangeException` (an `ArgumentException`); `Read(0)` returns no records | as stated | `provenance_list.mcp.json` `"minimum": 0`; INV-16 |
| M41 | `maxBytes` out of range | `workspace_read_text` with 0, -1, 1,048,577, `int.MaxValue` -> `WorkspaceException` with `Error = TooLarge`, message naming the range, no absolute path | as stated | M35 ("input validation errors surface as `WorkspaceException`"); ASM-02 for the numbers |
| M42 | `workspace_info` read caps | result carries `maxReadBytes` = 1,048,576 **and** `defaultReadBytes` = 65,536, and both are accepted caps | as stated | ASM-02; the field names of `workspace_info.mcp.json` |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | No absolute path leaks | exception messages (all violations), `workspace_info`, `job_status`, `provenance_list` contain neither the root path nor `/tmp` prefix | INV-14 | design; privacy |
| S2 | Concurrency | 8 threads x 50 `Append` -> 400 intact lines; 4 concurrent jobs complete independently | counts exact | INV-12 |
| S3 | `Validate` totality | 1,000 random strings (fixed seed) incl. NUL, lone surrogates, 100,000 chars: never throws; result agrees with `Resolve` | INV-2 | fuzz-lite, seeded |
| S4 | List | `List("a")`, `List("", recursive: true)` entries equal the tree; a link to outside is listed as an entry but not followed; `.seqeron` hidden | as stated | S8 item 7 |
| S5 | `workspace_read_text` cap | reading 1 MiB with cap parameter returns at most the cap and a truncated flag, UTF-8 sequence never split | as stated | default value is A2, not asserted |
| S6 | Job cancel race | work completes just before `Cancel`: state `Completed`, `Cancel` false | race handled | S2 item 4 ("MUST handle race conditions gracefully") |
| S7 | Parameters with non-ASCII keys sorted by UTF-16 units | covered by M27 row 3; additionally 3 keys incl. surrogate pairs | order per S14 | S14 item 2 |
| S8 | `Write` re-check | a link replaced after resolution is not testable deterministically; test that `Write` re-validates containment of the created file (create via a path whose canonical form is inside) | no escape | L2 narrowed, not closed |
| S9 | Case sensitivity | on Windows `.SEQERON` and `Con.TXT` rejected; on POSIX `.SEQERON` is rejected too (reserved name is compared case-insensitively on every OS) | rejected | S11 "do not assume case sensitivity" |
| S10 | Null job outputs | work returning `Task.FromResult<IReadOnlyList<FileHandle>>(null!)` -> state `Completed`, `Outputs` empty and never null in `job_status` and `job_list` | as stated | `JobSnapshot.Outputs` is non-nullable (section 2); M19 |
| S11 | Failed write leaves nothing | `Write("p1/p2/p3/<300 x 'z'>")` -> `NotFound` and `p1` gone again; a pre-existing `keep/me` is kept while the `sub` this call created is removed | file system unchanged | M14 ("nothing created on disk"), section 4.1 step 5 |
| S12 | Unicode line terminators | two records whose parameter value holds U+2028, U+2029, U+0085 and U+000B -> 2 LF-delimited lines, the first three present literally in the bytes, U+000B escaped, both values round-tripped | as stated | S14 item 3 (3.2.2.2: outside U+0000-U+001F "as is"); INV-12 framing |
| S13 | `List` on a link handle | `List("link_in")` lists the target's entries (a link passed as the directory handle is resolved like any other handle), while `link_in` encountered in a recursive listing is reported and not descended; every entry still satisfies INV-1 | as stated | S8 item 4 (canonicalize, then compare); algorithm doc 5.2 |
| S14 | Stage-A edge cases | bare `...` / `....` / `a/...` -> `TrailingDotOrSpace` while `...x` and `.hidden` are accepted; a hard link to a file outside the root is read through its handle (limitation L1); a 300-byte component is lexically acceptable but `NotFound` on create and a 5,000-byte path is lexically acceptable (POSIX leaves `{NAME_MAX}`/`{PATH_MAX}` implementation-defined, so no length rule is part of the grammar); NFC and NFD spellings of one name address two files and two case-differing handles address two files on POSIX | as stated | S11 items 2-3, S10, L1, INV-3 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | PROV-JSON-LD export | `ToProvJsonLd(record)` has an Activity that `used` the input entities and entities `wasGeneratedBy` it | S15 item 2 | only if the export is added |
| C2 | `resource_link` view | handle -> `{"type":"resource_link","uri":"file:///...","name","mimeType"}` | S7 item 4 | local-only note |
| C3 | Windows junction / reparse points | owner's machine | hand-off (L4) | not runnable here |
| C4 | Memory | hashing 1 GiB sparse file allocates < 1 MiB | INV-5 | heavy tier |
| C5 | Differential | random trees (seeded) with random links: C# containment == Python `realpath`+`commonpath` run by the oracle script on the same tree | heavy tier, written once at the end |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No code or tests exist for this unit (`grep -ri "workspace" src tests` finds none; the unit is new). Neighbouring conventions studied: `src/Seqeron/Mcp/Seqeron.Mcp.Population/*`, `tests/Seqeron/Seqeron.Mcp.Population.Tests/*`, `tests/Seqeron/Seqeron.Mcp.Tests.Contracts`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M35, S1-S9, C1-C5 | ❌ Missing | all new |

### 5.3 Consolidation Plan

- **Canonical files (new project `tests/Seqeron/Seqeron.Mcp.Workspace.Tests`):** `WorkspaceRoot_Hashing_Tests.cs` (M1-M7, M15-M16), `WorkspaceRoot_PathContainment_Tests.cs` (M8-M14, M17-M18, S3, S4, S8, S9), `JobManager_Tests.cs` (M19-M24, S6), `ProvenanceHash_Tests.cs` (M27-M28, S7), `ToolCallScope_Provenance_Tests.cs` (M25-M26, M29-M31, S2), `Workspace_Architecture_Tests.cs` (M32-M34, S1), `WorkspaceTools_Tests.cs` (M35, S5).
- **Remove:** nothing.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `WorkspaceRoot_Hashing_Tests.cs` | canonical | 37 |
| `WorkspaceRoot_PathContainment_Tests.cs` | canonical | 112 |
| `JobManager_Tests.cs` | canonical | 14 |
| `ProvenanceHash_Tests.cs` | canonical | 17 |
| `ToolCallScope_Provenance_Tests.cs` | canonical | 20 |
| `Workspace_Architecture_Tests.cs` | canonical | 7 |
| `WorkspaceTools_Tests.cs` | canonical | 27 |
| **total** | | **234** (0 failed, 0 skipped) |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M35, S1-S9 | ❌ | written first (red), then the code | ✅ done (U4/U5) |
| 2 | M36-M42, S10-S14 | ❌ | fix phase of the independent Stage A/B review: written first (30 of 234 tests red for the reviewer's stated reasons), then the fixes | ✅ done (U8 fix phase) |

**Total items:** 2 groups (61 test ids) **✅ Done:** 61 | **⛔ Blocked:** 0 | **Remaining:** 0

### 5.6 Post-Implementation Coverage

Every M and S row above has at least one test; the C rows stay as declared (C1/C2 not implemented, C3 is the Windows
hand-off, C4/C5 heavy tier). The fix phase of the independent Stage A/B review added M36-M42 and S10-S14 (49 test
cases, 234 total) and changed no existing assertion; the three shape assertions the reviewer named as tautological
(`OracleTable_Has62Cases_14Ok_8Escapes_40Lexical`, `OracleCorpus_HasTenRows`, `OracleVectors_AreThree`) are kept as
corpus guards and are not counted as behaviour coverage.

---

## 6. Assumption Register

**Total assumptions:** 2 (both non-semantic defaults, not asserted by any test)

| # | Assumption | Used In |
|---|-----------|---------|
| A1 | default job retention 1 hour (SDK documentation sample only) | M24 uses an explicit retention; the default value is not asserted |
| A2 | default cap 64 KiB of `workspace_read_text` (design limit to keep data out of the model context) | S5 asserts the mechanism with an explicit cap |

Design decisions DEC-1 ... DEC-6 are derived from the sources in Evidence and are tested through M-rows; known limitations L1-L4 go to `docs/Validation/LIMITATIONS.md` as a proposal at U5/U6.

---

## 7. Open Questions / Decisions

1. Environment variable name `SEQERON_WORKSPACE_ROOT` and the reserved directory name `.seqeron` are naming decisions of this unit (no external standard); they appear in the server README at U6.
2. Windows behaviour (case-insensitive containment compare, junctions) cannot be executed in this Linux sandbox; the lexical Windows forms are rejected on every OS and are fully tested here; the rest is a hand-off item for the owner's machine (L4, C3).
3. B27-B33 tools that accept a handle will call `WorkspaceContext.BeginCall` themselves; whether a thin attribute/filter should do it automatically is deferred until at least two real tools exist (keeping this API small).
