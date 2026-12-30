# predict_plddt_fasta

metapredict predict_pLDDT_fasta.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `predict_plddt_fasta` |
| **Method ID** | `DisorderPredictor.PredictPlddtFasta` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

metapredict predict_pLDDT_fasta on FASTA text: the predicted pLDDT (0-100, clipped, rounded to 4 decimals as the reference) of every record (header = the whole line after '>'); non-standard residues as protfasta read_fasta(invalid_sequence_action) (default convert). Needs the caller's pLDDT network file (the weights are not bundled).

Equals the unmodified `predict_pLDDT_fasta` on the synthetic pLDDT networks (`metapredict_synth_fasta_oracle.tsv`).

## Core Documentation Reference

- Source: [DisorderPredictor.Metapredict.Batch.cs#L198](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/DisorderPredictor.Metapredict.Batch.cs#L198)
- Algorithm: [Disorder_Prediction.md](../../../algorithms/ProteinPred/Disorder_Prediction.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `fasta` | string | Yes | FASTA text of protein records. |
| `version` | string | No | Network generation: V1 or V2 (default). |
| `networkPath` | string or null | No | Server-side path to the network file or directory; default: environment variable SEQERON_METAPREDICT_DATA. |
| `invalidSequenceAction` | string | No | protfasta invalid_sequence_action: ignore, fail, remove, convert (default), convert-ignore or convert-remove. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `records` | array | Header, converted sequence and per-residue pLDDT of each record, in file order |
| `scale` | string | pLDDT 0-100 |

## Errors

| Code | Message |
|------|---------|
| 1001 | FASTA text cannot be null or empty |
| 1001 | Unknown invalidSequenceAction |
| 1001 | Unknown pLDDT network version: use V1 or V2 |
| 1001 | Found duplicate header |
| 1001 | Failed on invalid amino acid |
| 1001 | metapredict pLDDT network is third-party licensed and not bundled: give networkPath or set SEQERON_METAPREDICT_DATA |

## Examples

### Example 1: One record (synthetic V2 network)

**Request:**
```json
{"fasta": ">test4 short\nGSAK\n", "version": "V2", "networkPath": "/opt/metapredict/networks"}
```

**Response:**
```json
{"records": [{"header": "test4 short", "sequence": "GSAK", "scores": [50.0122, 0, 0, 0]}], "scale": "pLDDT 0-100"}
```

## Performance

- **Time Complexity:** O(total residues)

## See Also

- [predict_plddt](predict_plddt.md)
- [predict_disorder_metapredict_fasta](predict_disorder_metapredict_fasta.md)
