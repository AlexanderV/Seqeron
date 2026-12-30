# predict_disorder_metapredict_fasta

metapredict predict_disorder_fasta.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_disorder_metapredict_fasta` |
| **Method ID** | `DisorderPredictor.PredictMetapredictFasta` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict predict_disorder_fasta on FASTA text: the per-residue disorder score of every record (header = the whole line after '>'), rounded to 4 decimals as the reference. Non-standard residues are handled as protfasta read_fasta(invalid_sequence_action) does: 'convert' (default) maps B to N, U to C, X to G, Z to Q and deletes '*', '-' and blanks; a duplicate header, an empty record or a residue that stays invalid is an error. Needs the caller's network file (the weights are not bundled).

Equals the unmodified `predict_disorder_fasta` (metapredict 3.1.1 with protfasta 0.1.28) on a FASTA of lower-case, B/U/X/Z, '*', '-' and blank residues, V1-V3 (`metapredict_synth_fasta_oracle.tsv`). The records are returned in file order.

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.Batch.cs#L185](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.Batch.cs#L185)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | FASTA text of protein records. |
| `version` | string | No | Network generation: V1, V2 or V3 (default). |
| `networkPath` | string or null | No | Server-side path to the network file or directory; default: environment variable SEQERON_METAPREDICT_DATA. |
| `normalized` | boolean | No | Clip the scores to [0,1] as metapredict does (default). |
| `invalidSequenceAction` | string | No | protfasta invalid_sequence_action: ignore, fail, remove, convert (default), convert-ignore or convert-remove. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array | Header, converted sequence and per-residue scores of each record, in file order |
| `scale` | string | disorder score 0-1 |

## Errors

| Code | Message |
|------|---------|
| 1001 | FASTA text cannot be null or empty |
| 1001 | Unknown invalidSequenceAction |
| 1001 | Found duplicate header |
| 1001 | Found a header with no sequence after it |
| 1001 | Failed on invalid amino acid |
| 1001 | metapredict network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |

## Examples

### Example 1: One record with an ambiguity code (synthetic V2 network)

**Request:**
```json
{"fasta": ">test4 short\nGSAK\n", "version": "V2", "networkPath": "/opt/metapredict/networks"}
```

**Response:**
```json
{"records": [{"header": "test4 short", "sequence": "GSAK", "scores": [0, 0, 0.0872, 0.0029]}], "scale": "disorder score 0-1"}
```

## Performance

- **Time Complexity:** O(total residues)

## See Also

- [predict_disorder_metapredict](predict_disorder_metapredict.md)
- [predict_plddt_fasta](predict_plddt_fasta.md)
- [percent_disorder](percent_disorder.md)
