# provenance_block

Render the provenance records as the text block to attach to a reported result.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Workspace |
| **Tool Name** | `provenance_block` |
| **Method ID** | `ProvenanceLog.RenderBlock` |
| **Version** | 1.0.0 |
| **Stability** | Stable |
| **Read-Only** | Yes |

## Description

Renders the provenance log — all of it, or only the last `last` records — as the plain-text *Provenance* block that
the repository's reporting rule requires next to any result derived from real data, so the block is generated from
what actually ran instead of being retyped. The layout is a title line `Provenance`, then one numbered line per call
in call order, `N) tool(param=value, …) → status = <ok|failed|cancelled>, outputs = [path, …]`, with parameters
sorted by name; then an `Envelope:` line carrying the distinct validated-envelope notes of those calls (`none
guarded` when there are none), then a `Caveat:` line with the research-grade statement. The result is one string with
`\n` line breaks and a trailing newline; an empty log renders the title, `Envelope: none guarded` and the caveat.
Use [provenance_list](provenance_list.md) when the structured records (input digests, `inputsHash`, timestamps) are
needed rather than the human-readable block. The block is rendered from the same tolerant read as that tool: a log line
that is not a usable record (a torn write left by a process killed mid-append, or the still-incomplete tail of an append
in flight) is skipped instead of failing the call, and a negative `last` is refused.

## Core Documentation Reference

- Source: [ProvenanceLog.RenderBlock, Provenance.cs#L151](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Workspace/Provenance.cs#L151)
- Algorithm doc: [Workspace_Helper.md](../../../algorithms/Mcp/Workspace_Helper.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `last` | integer | No | omitted | Only the last N records; omit for all |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| (result) | string | The rendered block: `Provenance`, one numbered line per call, `Envelope:`, `Caveat:` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Invalid workspace handle: the path leaves the workspace root (`EscapesRoot`) — the reserved directory is not inside the root |
| 1001 | last must not be negative: it is the number of records to return, counted back from the newest. (`ArgumentOutOfRangeException`) |
| — | An empty or absent log renders the title, `Envelope: none guarded` and the caveat |

## Examples

### Example 1: Two calls

**User Prompt:**
> Give me the provenance block for this result.

**Expected Tool Call:**
```json
{
  "tool": "provenance_block",
  "arguments": {}
}
```

**Response:**
```json
"Provenance\n1) diversity_statistics(k=21) \u2192 status = ok, outputs = [out/diversity.tsv]\n2) fst(estimator=hudson) \u2192 status = failed, outputs = []\nEnvelope: LimitationPolicy: Strict\nCaveat: Research-grade, alpha, not for clinical or diagnostic use.\n"
```

which reads as

```text
Provenance
1) diversity_statistics(k=21) → status = ok, outputs = [out/diversity.tsv]
2) fst(estimator=hudson) → status = failed, outputs = []
Envelope: LimitationPolicy: Strict
Caveat: Research-grade, alpha, not for clinical or diagnostic use.
```

### Example 2: Only the last call

**User Prompt:**
> Just the block for the last tool call.

**Expected Tool Call:**
```json
{
  "tool": "provenance_block",
  "arguments": { "last": 1 }
}
```

**Response:**
```json
"Provenance\n1) fst(estimator=hudson) \u2192 status = failed, outputs = []\nEnvelope: none guarded\nCaveat: Research-grade, alpha, not for clinical or diagnostic use.\n"
```

Numbering always starts at 1 for the rendered selection, and `Envelope: none guarded` appears because the selected
call recorded no envelope note.

## Performance

- **Time Complexity:** O(total log size) to read, O(records × parameters log parameters) to render
- **Space Complexity:** O(size of the rendered block)

## References

- Seqeron repository. *bio-rigor provenance format*, `.claude/skills/bio-rigor/reference/provenance-format.md`.
- Lebo, T., Sahoo, S., McGuinness, D. (eds.). 2013. *PROV-O: The PROV Ontology*. W3C Recommendation. https://www.w3.org/TR/prov-o/

## See Also

- [provenance_list](provenance_list.md), [workspace_info](workspace_info.md)
