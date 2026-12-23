# job_list

List the retained long-running jobs, oldest first.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `job_list` |
| **Method ID** | `JobManager.List` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Returns a snapshot of every job this server still retains, in the order the jobs were started, with the same fields
as [job_status](job_status.md): `jobId`, `tool`, `state` (`Working`, `Completed`, `Failed`, `Cancelled`), the last
accepted `progress`, the `outputs` and, where applicable, `error`, `createdAt` and `finishedAt`; absent values are
omitted. Working jobs are never evicted. A job that reached a terminal state is retained for a configurable period —
one hour by default, a value taken from the C# SDK's task sample rather than from a specification — and is dropped
afterwards, so this list is the way to discover what can still be polled. Jobs live in the server process only: they
do not survive a restart and are not shared between servers. Takes no arguments.

## Core Documentation Reference

- Source: [JobManager.List, Jobs.cs#L85](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Jobs.cs#L85)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| — | — | — | — | No parameters |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (result) | array | Job snapshots, oldest first |
| `jobId` | string | The job id |
| `tool` | string | Name of the tool that started the job |
| `state` | string | `Working`, `Completed`, `Failed` or `Cancelled` |
| `progress` | object | Last accepted report `{ progress, total, message }`; omitted when nothing was reported |
| `outputs` | array | `{ path, size, sha256 }` per produced file |
| `error` | string | Failure message; omitted otherwise |
| `createdAt` | string | ISO 8601 timestamp of the start |
| `finishedAt` | string | ISO 8601 timestamp of the terminal transition; omitted while working |

## Errors

| Code | Message |
|------|---------|
| — | None; an empty workspace returns an empty list |

## Examples

### Example 1: One working and one finished job

**User Prompt:**
> What background jobs are there?

**Expected Tool Call:**
```json
{
  "tool": "job_list",
  "arguments": {}
}
```

**Response:**
```json
[
  {
    "jobId": "1a2b3c4d5e6f708192a3b4c5d6e7f801",
    "tool": "assemble_reads",
    "state": "Completed",
    "progress": { "progress": 100, "total": 100 },
    "outputs": [
      { "path": "out/contigs.fa", "size": 3, "sha256": "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" }
    ],
    "createdAt": "2026-12-23T10:00:00+00:00",
    "finishedAt": "2026-12-23T10:04:12+00:00"
  },
  {
    "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071",
    "tool": "scan_selection_signals",
    "state": "Working",
    "outputs": [],
    "createdAt": "2026-12-23T10:05:30+00:00"
  }
]
```

The second job has reported nothing yet, so it carries no `progress` member.

### Example 2: No jobs

**User Prompt:**
> Anything still running?

**Expected Tool Call:**
```json
{
  "tool": "job_list",
  "arguments": {}
}
```

**Response:**
```json
[]
```

## Performance

- **Time Complexity:** O(jobs retained)
- **Space Complexity:** O(jobs retained)

## References

- Model Context Protocol. *Tasks extension — overview* (a task result carries a TTL and a suggested polling interval). https://modelcontextprotocol.io/extensions/tasks/overview
- Model Context Protocol. *C# SDK v1.0.0, tasks* (`InMemoryMcpTaskStore`, sample `defaultTtl: 1 h`). https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0/docs/concepts

## See Also

- [job_status](job_status.md), [job_cancel](job_cancel.md)
