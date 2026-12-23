# job_cancel

Request cooperative cancellation of a working job.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `job_cancel` |
| **Method ID** | `JobManager.Cancel` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | No |

## Description

Signals the cancellation token of a working job and reports whether **this call** was the one that signalled it.
Cancellation is cooperative, as in the MCP Tasks extension: "the server acknowledges the intent but is not obligated
to stop the work" — the job stops at the next point where its work observes the token, and the state becomes
`Cancelled` only then, so poll [job_status](job_status.md) to see the transition. `cancelled` is false, and nothing
changes, for a job id that is unknown or past its retention period, for a job that already reached a terminal state,
and for a second cancellation of a job that was already signalled; this mirrors the MCP cancellation rules, under
which a receiver MAY ignore a cancellation whose request is unknown, already complete or not cancellable, and both
sides MUST handle the race in which the work finishes just before the cancellation arrives. A job that stops because
its token was signalled ends as `Cancelled` with no outputs; one that finishes first stays `Completed`. Unknown ids
are reported as a `false` result rather than an error, matching "Invalid cancellation notifications SHOULD be
ignored"; use `job_status` if the distinction matters.

## Core Documentation Reference

- Source: [JobManager.Cancel, Jobs.cs#L97](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Jobs.cs#L97)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `jobId` | string | Yes | — | Job id returned when the job was started |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `jobId` | string | The job id as supplied |
| `cancelled` | boolean | True only when this call signalled a working job; false for unknown, already signalled or finished jobs |

## Errors

| Code | Message |
|------|---------|
| — | None; an unknown job id yields `cancelled: false` |

## Examples

### Example 1: Cancel a working job

**User Prompt:**
> Stop the assembly job.

**Expected Tool Call:**
```json
{
  "tool": "job_cancel",
  "arguments": { "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071" }
}
```

**Response:**
```json
{ "jobId": "9f1c3b7a5d2e4f608a1b2c3d4e5f6071", "cancelled": true }
```

The token is signalled; `job_status` reports `Cancelled` once the work observes it.

### Example 2: Unknown or already finished job

**User Prompt:**
> Cancel job 00000000000000000000000000000000.

**Expected Tool Call:**
```json
{
  "tool": "job_cancel",
  "arguments": { "jobId": "00000000000000000000000000000000" }
}
```

**Response:**
```json
{ "jobId": "00000000000000000000000000000000", "cancelled": false }
```

Ignored, not an error: the same answer is given for a job that already completed, failed or was cancelled.

## Performance

- **Time Complexity:** O(1), plus an eviction sweep over the retained jobs
- **Space Complexity:** O(1)

## References

- Model Context Protocol. *Cancellation* ("Servers MAY ignore cancellation notifications if: The referenced request is unknown; Processing has already completed; The request cannot be cancelled"). https://modelcontextprotocol.io/specification/2026-07-28/basic/patterns/cancellation
- Model Context Protocol. *Tasks extension — overview* ("Cancellation is cooperative"). https://modelcontextprotocol.io/extensions/tasks/overview

## See Also

- [job_status](job_status.md), [job_list](job_list.md)
