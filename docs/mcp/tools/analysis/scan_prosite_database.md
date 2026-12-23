# scan_prosite_database

Scan a protein sequence against the patterns and profiles of a PROSITE data file.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `scan_prosite_database` |
| **Method ID** | `ProteinMotifFinder.FindPrositeEntryMatches` |
| **Version** | 1.2.0 |
| **Stability** | Stable |

## Description

Reads a `prosite.dat` file from the server's disk and scans the protein with every `PATTERN` and `MATRIX` (generalized
profile) entry, as `ps_scan.pl -d prosite.dat` with `pfscan` does. Release 2026_04 has 1311 patterns and 1452 profiles;
`find_protein_motifs` and `find_protein_domains` know only a few of them.

**The file is not bundled.** PROSITE is copyrighted by the SIB Swiss Institute of Bioinformatics and distributed
under CC BY-NC-ND 4.0. Download it from `https://ftp.expasy.org/databases/prosite/prosite.dat`.

- `skipFrequent=true` (ps_scan `-s`) leaves out the motifs that PROSITE flags as matching too often to be specific
  (glycosylation and phosphorylation sites, RGD, …). ps_scan includes them by default and so does this tool; the
  ScanProsite web form leaves them out.
- `accessions` (ps_scan `-p`) restricts the scan. It may name patterns and profiles; an unknown accession is an error.
- **Profile hits** are in `profileHits`, separate from the pattern hits in `hits`. A hit counts when it reaches cut-off
  level 0, the threshold set by the PROSITE curators; `profileLevel=-1` adds the weak hits, which need other evidence.
  `normalizedScore` is `-log10` of the expected number of random matches per residue, so 8.5 means one in 3·10^8 residues.
- PROSITE has rules that raise or lower the level of a hit when other domains or repeats are found next to it. They are
  applied by default, `levelTag` names the rule; `postProcessProfiles=false` (ps_scan `--nopp`) gives the plain levels.

- `evaluatorPath` (ps_scan `-b`) names the PROSITE file `evaluator.dat` (same source and licence as `prosite.dat`). A hit
  of a pattern PSnnnnn that is not flagged `SKIP-FLAG` and has a mini-profile MPnnnnn gets `levelTag` `(0)` when a match
  of that profile covers it, else `(-1)`. No hit is removed; `profileLevel` is also the level of these matches.
- `postProcessingAccessions` (ps_scan `-f`) scans the named entries together with everything their `PP` lines link to,
  so that their levels are those of a full scan, and reports only the named ones (plus `accessions`). ps_scan 1.93 as
  released follows no link, because of an error in the expressions that read the file; this tool does what its help says.
- `repeatRulesForAllProfiles` (ps_scan `-a`) applies the repeat rules to ordinary profiles too (`levelTag` `?R`, `?r`).
- `PP /FTREP:` lines (Fourier test for tandem repeats; none in release 2026_04) give `PROMOTED_FTREP` or
  `DEMOTED_FTREP` (level -2).

Hits are in file order of the entries. `start` and `end` are 0-based inclusive (ps_scan prints 1-based positions).
`score` and `eValue` of a pattern hit are those of [find_motif_by_prosite](find_motif_by_prosite.md); ps_scan prints none
for patterns.

## Core Documentation Reference

- Source: [ProteinMotifFinder.PrositeDatabase.cs#L276](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.PrositeDatabase.cs#L276)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `proteinSequence` | string | Yes | Protein sequence (min length 1) |
| `databasePath` | string | Yes | Path of the PROSITE data file; must exist |
| `skipFrequent` | boolean | No | ps_scan -s: leave out entries with `SKIP-FLAG=TRUE`, also when named in `accessions` (default false) |
| `accessions` | string[] | No | ps_scan -p: scan only these accessions (default: all entries) |
| `nonGreedy` | boolean | No | ps_scan -g: ranges (n,m) take as few residues as possible (default false) |
| `noOverlaps` | boolean | No | ps_scan -v: continue after the end of a hit instead of one residue after its start (default false) |
| `allowIncludes` | boolean | No | ps_scan -i: also report hits that lie entirely inside the previous hit (default false) |
| `maxUnknownResidues` | integer | No | ps_scan -x: how many X of the sequence may lie on positions that accept specific residues; negative = no limit. Default: option not given: a hit that runs over such an X is dropped, where `0` finds the shorter hit without X |
| `scanProfiles` | boolean | No | Scan the profile entries too (default true; false = ps_scan -r) |
| `profileLevel` | integer | No | ps_scan -l: lowest cut-off level of the profile hits; 0 = counted hits (default), -1 = also weak ones |
| `postProcessProfiles` | boolean | No | Apply the repeat and competition rules of PROSITE to profile hits (default true; false = ps_scan --nopp) |
| `evaluatorPath` | string | No | ps_scan -b: path of the PROSITE file evaluator.dat; pattern hits that have a mini-profile get levelTag (0) or (-1). Default: hits are not evaluated. |
| `postProcessingAccessions` | string[] | No | ps_scan -f: scan these accessions together with every entry that PP lines link to them, and report only these (and accessions). |
| `repeatRulesForAllProfiles` | boolean | No | ps_scan -a: apply the repeat rules also to profiles with cut-off text '!' (default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `entriesRead` | integer | Entries in the file |
| `patternsScanned` | integer | Pattern entries scanned |
| `frequentPatternsSkipped` | integer | Pattern entries left out by `skipFrequent` |
| `profilesNotScanned` | integer | Profile entries left out by `scanProfiles=false` or `skipFrequent` |
| `hits` | array | `{ start, end, sequence, accession, id, description, documentation, skipFlag, score, eValue, levelTag }` |
| `profilesScanned` | integer | Profile entries scanned |
| `profileHits` | array | `{ start, end, sequence, accession, id, description, documentation, skipFlag, rawScore, normalizedScore, level, levelTag, profileStart, profileEnd, alignment }`; profile positions are 1-based; in `alignment`, `-` is a deleted profile position and a lower-case letter an inserted residue |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | databasePath cannot be null or empty |
| 1003 | PROSITE data file not found |
| 1004 | No PROSITE entries in the file |
| 1005 | PROSITE entries not found, or profiles requested with `scanProfiles=false` |
| 1006 | Malformed entry, truncated file, or invalid pattern or profile syntax |
| 1007 | PROSITE evaluator file not found, or without mini-profiles |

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

### Example 3: A domain profile

**User Prompt:**
> Does this fragment of SRC contain an SH3 domain according to PROSITE PS50002?

**Expected Tool Call:**
```json
{
  "tool": "scan_prosite_database",
  "arguments": { "proteinSequence": "GGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAPSD", "databasePath": "/data/prosite.dat", "accessions": ["PS50002"] }
}
```

**Response (abridged):**
```json
{"patternsScanned": 0, "profilesScanned": 1, "hits": [], "profileHits": [{"start": 0, "end": 60, "accession": "PS50002", "id": "SH3", "rawScore": 2962, "normalizedScore": 29.772, "level": 0, "levelTag": "", "profileStart": 1, "profileEnd": 60, "alignment": "GGVTTFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLsTGQTGYIPSNYVAPSD-"}]}
```

## Performance

- **Time Complexity:** O(n · P) for P scanned patterns, O(n · L) for L profile positions in all. Release 2026_04: about 0.2 s to
  read, 0.1 s per protein for the patterns, 2-4 s for all 1452 profiles; `scanProfiles=false` or `accessions` avoids the latter.
- **Space Complexity:** O(entries + hits).

## See Also

- [find_motif_by_prosite](find_motif_by_prosite.md) — one PROSITE pattern, no file needed
- [find_protein_motifs](find_protein_motifs.md) — the built-in catalog
- [hmmsearch](hmmsearch.md) — domain families by profile HMM (Pfam)
