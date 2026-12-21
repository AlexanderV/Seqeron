# detect_alternative_splicing

Detect candidate alternative splicing patterns.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `detect_alternative_splicing` |
| **Method ID** | `SpliceSitePredictor.DetectAlternativeSplicing` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Heuristically flags candidate alternative-splicing events from predicted donor/acceptor sites: **ExonSkipping**
(a donor with more than one downstream acceptor >60 nt away), **Alt5SS** (multiple donors clustered in a
50-nt window) and **Alt3SS** (multiple acceptors clustered in a 50-nt window). Each event carries its type,
a representative position, and a human-readable description.

## Core Documentation Reference

- Source: [SpliceSitePredictor.cs#L1479](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/SpliceSitePredictor.cs#L1479)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | RNA/DNA sequence to analyze |
| `minScore` | number | No | Minimum splice-site score (default 0.4) |
| `minIntronLength` | integer | No | Minimum intron length (default 60) |
| `maxIntronLength` | integer | No | Maximum intron length (default 100000) |
| `minExonLength` | integer | No | Minimum length of the exons that define an event (default 30) |
| `u12Preset` | string | No | `balanced` (default; donor > 7 / branch > 0.75 bits, sensitivity 94%) or `strict` (donor > 9 / branch > 6 bits, sensitivity 78.9%); explicit `u12Min*` values override it |
| `u12MinDonorBits` | number | No | Minimum U12-vs-U2 donor log-odds (bits, exclusive); overrides the preset |
| `u12MinBranchBits` | number | No | Minimum U12-vs-U2 branch-site log-odds (bits, exclusive); overrides the preset |
| `u12RequireCompatibleTermini` | boolean | No | Only AU-AC / GU-AG introns can be U12 (default true) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `events[].type` | string | `ExonSkipping`, `Alt5SS`, or `Alt3SS` |
| `events[].position` | integer | Representative position |
| `events[].description` | string | Human-readable description |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |

## Examples

### Example 1: Alternative 5' splice sites

Two clustered GU donors produce an `Alt5SS` event at the first donor position:

**Response:**
```json
{ "events": [ { "type": "Alt5SS", "position": 3 } ] }
```

### Example 2: Single donor

A single donor yields no alternative-splicing event:

**Response:**
```json
{ "events": [] }
```

## Performance

- **Time Complexity:** O(D·A) for D donors and A acceptors
- **Space Complexity:** O(k) for k events

## See Also

- [predict_gene_structure](predict_gene_structure.md) — full exon/intron structure
- [find_retained_intron_candidates](find_retained_intron_candidates.md) — retained-intron candidates
