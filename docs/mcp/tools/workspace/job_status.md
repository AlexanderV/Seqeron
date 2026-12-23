# job_status

State, last progress, outputs and error of a long-running job.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `job_status` |
| **Method ID** | `JobManager.Get` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Polls one job started by a long-running tool of this server. `state` is `Working` — the only non-terminal state — or
one of the terminal states `Completed`, `Failed` and `Cancelled`; a terminal state never changes afterwards, so a
later cancellation or a late progress report cannot move it. These are the status names of the MCP Tasks extension;
the helper exposes them as ordinary tools so that every client can poll them, because the extension requires
per-request capability negotiation and its C# SDK surface is experimental in the pinned version. `progress` carries
the last *accepted* report (`progress`, optional `total`, optional `message`): recorded progress values strictly
increase, as the MCP progress rules require, so a report that is not greater than the last one, a non-finite or
negative value, or any report after the job finished is ignored and does not appear here. `outputs` holds the file
handles the work produced (empty until it completes, and empty for a failed or cancelled job), `error` the message of
the exception that failed it. Absent values (`progress`, `error`, `finishedAt`) are omitted from the result. A job id
that was never issued, or whose job finished more than the retention period ago (1 hour by default), is reported as
not found.

## Core Documentation Reference

- Source: [JobManager.Get, Jobs.cs#L82](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Jobs.cs#L82)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `jobId` | string | Yes | — | Job id returned when the job was started (32 hexadecimal characters) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `jobId` | string | The job id |
| `tool` | string | Name of the tool that started the job |
| `state` | string | `Working`, `Completed`, `Failed` or `Cancelled` |
| `progress` | object | Last accepted report `{ progress, total, message }`; omitted when nothing was reported |
| `outputs` | array | `{ path, size, sha256 }` per produced file; empty unless the job completed |
| `error` | string | Message of the exception that failed the job; omitted otherwise |
| `createdAt` | string | ISO 8601 timestamp of the start |
| `finishedAt` | string | ISO 8601 timestamp of the terminal transition; omitted while working |

## Errors

| Code | Message |
|------|---------|
| 1001 | No job with that id (unknown, or finished and past its retention period). |

## Examples

### Example 1: Job in progress

**User Prompt:**
> How far along is the assembly job?

**Expected Tool Call:**
```json
{
  "tool": "job_status",
  "arguments": { "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071" }
}
```

**Response:**
```json
{
  "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071",
  "tool": "assemble_reads",
  "state": "Working",
  "progress": { "progress": 20, "total": 100, "message": "graph built" },
  "outputs": [],
  "createdAt": "2026-12-23T10:00:00+00:00"
}
```

`finishedAt` and `error` are absent because the job has not finished.

### Example 2: Completed job with an output handle

**User Prompt:**
> Is it done, and where is the result?

**Expected Tool Call:**
```json
{
  "tool": "job_status",
  "arguments": { "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071" }
}
```

**Response:**
```json
{
  "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071",
  "tool": "assemble_reads",
  "state": "Completed",
  "progress": { "progress": 100, "total": 100, "message": "done" },
  "outputs": [
    { "path": "out/contigs.fa", "size": 3, "sha256": "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" }
  ],
  "createdAt": "2026-12-23T10:00:00+00:00",
  "finishedAt": "2026-12-23T10:04:12+00:00"
}
```

## Performance

- **Time Complexity:** O(1), plus an eviction sweep over the retained jobs
- **Space Complexity:** O(1)

## References

- Model Context Protocol. *Tasks extension — overview* (statuses `working`, `input_required`, `completed`, `failed`, `cancelled`). https://modelcontextprotocol.io/extensions/tasks/overview
- Model Context Protocol. *Progress* ("The `progress` value MUST increase with each notification"). https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/progress

## See Also

- [job_list](job_list.md), [job_cancel](job_cancel.md), [workspace_describe](workspace_describe.md)
