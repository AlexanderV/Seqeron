# scan_prosite_database

Scan a protein sequence against the patterns of a PROSITE data file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `scan_prosite_database` |
| **Method ID** | `ProteinMotifFinder.FindPrositeEntryMatches` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads a `prosite.dat` file from the server's disk and scans the protein with every `PATTERN` entry, as
`ps_scan.pl -r -d prosite.dat` does. Release 2026_04 has 1311 patterns; `find_protein_motifs` and
`find_protein_domains` know only a few of them.

**The file is not bundled.** PROSITE is copyrighted by the SIB Swiss Institute of Bioinformatics and distributed
under CC BY-NC-ND 4.0. Download it from `https://ftp.expasy.org/databases/prosite/prosite.dat`.

- `skipFrequent=true` (ps_scan `-s`) leaves out the motifs that PROSITE flags as matching too often to be specific
  (glycosylation and phosphorylation sites, RGD, …). ps_scan includes them by default and so does this tool; the
  ScanProsite web form leaves them out.
- `accessions` (ps_scan `-p`) restricts the scan. An unknown accession or a profile accession is an error.
- **Profile (`MATRIX`) entries are not scanned.** They are about half of PROSITE, so no hit does not mean no PROSITE
  domain; `profilesNotScanned` says how many were passed over. For domain families use `hmmsearch` with a Pfam profile.

Hits are in file order of the entries. `start` and `end` are 0-based inclusive (ps_scan prints 1-based positions).
`score` and `eValue` are those of [find_motif_by_prosite](find_motif_by_prosite.md); ps_scan prints none for patterns.

## Core Documentation Reference

- Source: [ProteinMotifFinder.PrositeDatabase.cs#L162](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.PrositeDatabase.cs#L162)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `databasePath` | string | Yes | Path of the PROSITE data file; must exist |
| `skipFrequent` | boolean | No | ps_scan -s: leave out entries with `SKIP-FLAG=TRUE`, also when named in `accessions` (default false) |
| `accessions` | string[] | No | ps_scan -p: scan only these accessions (default: all patterns) |
| `nonGreedy` | boolean | No | ps_scan -g: ranges (n,m) take as few residues as possible (default false) |
| `noOverlaps` | boolean | No | ps_scan -v: continue after the end of a hit instead of one residue after its start (default false) |
| `allowIncludes` | boolean | No | ps_scan -i: also report hits that lie entirely inside the previous hit (default false) |
| `maxUnknownResidues` | integer | No | ps_scan -x: how many X of the sequence may lie on positions that accept specific residues; negative = no limit. Default: option not given: a hit that runs over such an X is dropped, where `0` finds the shorter hit without X |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `entriesRead` | integer | Entries in the file |
| `patternsScanned` | integer | Pattern entries scanned |
| `frequentPatternsSkipped` | integer | Pattern entries left out by `skipFrequent` |
| `profilesNotScanned` | integer | Profile entries in the file (0 when `accessions` is given) |
| `hits` | array | `{ start, end, sequence, accession, id, description, documentation, skipFlag, score, eValue }` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | databasePath cannot be null or empty |
| 1003 | PROSITE data file not found |
| 1004 | No PROSITE entries in the file |
| 1005 | PROSITE entries not found, or a requested entry is not a pattern |
| 1006 | Malformed entry, truncated file or invalid pattern syntax |

## Examples

### Example 1: Specific patterns only

**User Prompt:**
> Which PROSITE signatures does YKCPECGKSFSQSSNLQKHQRTHTGEKP have? My prosite.dat is in /data.

**Expected Tool Call:**
```json
{
  "tool": "scan_prosite_database",
  "arguments": { "proteinSequence": "YKCPECGKSFSQSSNLQKHQRTHTGEKP", "databasePath": "/data/prosite.dat", "skipFrequent": true }
}
```

**Response (relevant hit):**
```json
{ "hits": [ { "start": 2, "end": 22, "sequence": "CPECGKSFSQSSNLQKHQRTH", "accession": "PS00028", "id": "ZINC_FINGER_C2H2_1", "skipFlag": false } ] }
```

### Example 2: One entry

**User Prompt:**
> Find RGD (PS00016) in MKRGDNFTAACCCRGDPKPQQFFGLM.

**Expected Tool Call:**
```json
{
  "tool": "scan_prosite_database",
  "arguments": { "proteinSequence": "MKRGDNFTAACCCRGDPKPQQFFGLM", "databasePath": "/data/prosite.dat", "accessions": ["PS00016"] }
}
```

**Response (abridged):**
```json
{ "patternsScanned": 1, "hits": [ { "start": 2, "end": 4, "accession": "PS00016" }, { "start": 13, "end": 15, "accession": "PS00016" } ] }
```

## Performance

- **Time Complexity:** O(n · P) for P scanned patterns; about 0.2 s to read release 2026_04 and 0.1 s per protein.
- **Space Complexity:** O(entries + hits).

## See Also

- [find_motif_by_prosite](find_motif_by_prosite.md) — one PROSITE pattern, no file needed
- [find_protein_motifs](find_protein_motifs.md) — the built-in catalog
- [hmmsearch](hmmsearch.md) — domain families by profile HMM
