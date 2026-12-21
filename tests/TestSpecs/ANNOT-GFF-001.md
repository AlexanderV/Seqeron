# Test Specification: ANNOT-GFF-001

## Test Unit Information

| Field | Value |
|-------|-------|
| **Test Unit ID** | ANNOT-GFF-001 |
| **Area** | Annotation |
| **Algorithm** | GFF3 I/O |
| **Canonical Methods** | `GenomeAnnotator.ParseGff3(IEnumerable<string>)`, `GenomeAnnotator.ToGff3(IEnumerable<GeneAnnotation>, string)` |
| **Complexity** | O(n) |
| **Evidence Sources** | Sequence Ontology GFF3 Spec v1.26, Wikipedia (GFF), RFC 3986; references GenomeTools 1.6.5 gt gff3validator, gffutils 0.14, BCBio-GFF ([Evidence](../../docs/Evidence/ANNOT-GFF-001-Evidence.md)) |
| **Date** | 2026-03-05 (B11 review 2026-11-25: F8–F10) |
| **Status** | Final |

---

## Evidence Summary

### Authoritative Sources

| Source | URL/Reference | Key Information |
|--------|---------------|-----------------|
| Sequence Ontology GFF3 Specification v1.26 | https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md | 9 tab-delimited columns; 1-based coordinates; encoding rules; phase; strand |
| Wikipedia: General feature format | https://en.wikipedia.org/wiki/General_feature_format | Overview: columns, phase, meta directives |
| RFC 3986 | https://tools.ietf.org/html/rfc3986 | Percent-encoding base standard |

### Key Specification Points

- **9 tab-delimited columns** (seqid, source, type, start, end, score, strand, phase, attributes)
- **1-based coordinates**, inclusive (both start and end)
- **"."** denotes undefined values (score, phase, strand)
- **Strand**: `+`, `-`, `.`, `?` (4 values, per GFF3 Spec column 7)
- **Phase**: `0`, `1`, `2` for CDS features; `"."` for all others (NOTE 4: "The phase is REQUIRED for all CDS features")
- **Comments**: lines starting with `#`; **Directives**: lines starting with `##`
- **Attributes**: semicolon-separated `key=value` pairs in column 9; attribute names are case-sensitive; multiple values of one tag are comma-separated (`Parent=AF2312,AB2812,abc-3`)
- **Seqid**: characters outside `[a-zA-Z0-9.:^*$@!+_?-|]` must be escaped; no unescaped whitespace or leading `>`
- **Coordinates**: positive integers, start ≤ end; zero-length feature = start equals end
- **`##FASTA`** (or a line beginning with `>`) ends the annotation section

---

## Encoding Mechanism

Per GFF3 Spec v1.26, Section "Description of the Format":

> GFF3 files are nine-column, tab-delimited, plain text files. Literal use of tab, newline, carriage return, the percent (%) sign, and control characters must be encoded using RFC 3986 Percent-Encoding; **no other characters may be encoded.**

> In addition, the following characters have reserved meanings in column 9 and must be escaped when used in other contexts: `;` `=` `&` `,`

> Note that unescaped spaces are allowed within fields.

**Encoded characters (column 9 attribute values)**:

| Character | Encoding | Reason |
|-----------|----------|--------|
| Tab | %09 | General |
| Newline | %0A | General |
| CR | %0D | General |
| % | %25 | General |
| Control chars | %00–%1F, %7F | General |
| ; | %3B | Column 9 reserved |
| = | %3D | Column 9 reserved |
| & | %26 | Column 9 reserved |
| , | %2C | Column 9 reserved |
| Space | **NOT encoded** | "unescaped spaces are allowed" |

---

## Test Classification

### Must Tests (Evidence-Based)

| ID | Test | Rationale | Source |
|----|------|-----------|--------|
| M2 | ParseGff3 extracts all 9 columns with exact values | Column structure | GFF3 Spec |
| M3 | ParseGff3 parses numeric score (InvariantCulture) | Score handling | GFF3 Spec |
| M4 | ParseGff3 handles "." as null score | Undefined value | GFF3 Spec |
| M5 | ParseGff3 parses phase as integer (0, 1, 2) | CDS phase | GFF3 Spec |
| M6 | ParseGff3 handles "." as null phase | Undefined phase | GFF3 Spec |
| M7 | ParseGff3 skips comment lines (`#`), verifies surviving feature | Comment handling | GFF3 Spec |
| M8 | ParseGff3 skips directive lines (`##`) | Directive handling | GFF3 Spec |
| M9 | ParseGff3 skips empty/whitespace lines, verifies surviving features | Empty line handling | GFF3 Spec |
| M10 | ParseGff3 parses semicolon-separated attributes | Attribute format | GFF3 Spec |
| M11 | ParseGff3 decodes percent-encoded values (%20, %3B, %3D, %09, %0A) | Percent-encoding | RFC 3986 / GFF3 Spec |
| M12 | ParseGff3 skips malformed lines (< 9 fields) | Error handling | GFF3 Spec |
| M13 | ParseGff3 auto-generates ID if missing | ID attribute | GFF3 Spec: "ID optional for features without children" |
| M14 | ToGff3 emits version header | Version directive | GFF3 Spec |
| M15 | ToGff3 converts 0-based to 1-based coordinates | Coordinate system | GFF3 Spec |
| M16 | ToGff3 encodes only GFF3-required special characters (spaces NOT encoded) | Encoding rules | GFF3 Spec: "no other characters may be encoded" |
| M17 | ToGff3 produces valid 9-column output (all columns verified) | Column format | GFF3 Spec |
| M18 | ParseGff3 handles strand values (+, -, ., ?) | Strand field | GFF3 Spec |
| M19 | ToGff3 encodes all required column 9 characters (;, =, &, ,) | Encoding rules | GFF3 Spec |
| M20 | ToGff3 outputs phase "." for non-CDS features | Phase rules | GFF3 Spec NOTE 4 |
| M21 | ToGff3 outputs phase "0" for a single CDS feature | Phase rules | GFF3 Spec NOTE 4 |
| M22 | ToGff3 encodes control characters (tab, newline, CR, %) | Encoding rules | GFF3 Spec |
| M23 | ToGff3 emits the feature's real source (column 2) when present | Source column | GFF3 Spec column 2 |
| M24 | ToGff3 falls back to "." for source when absent | Undefined-field placeholder | GFF3 Spec |
| M25 | ToGff3 emits the feature's real score (column 6), culture-invariant | Score column | GFF3 Spec column 6 |
| M26 | ToGff3 falls back to "." for score when absent | Undefined-field placeholder | GFF3 Spec |
| M27 | ToGff3 round-trips real source + score through ParseGff3 | Round-trip fidelity | GFF3 Spec columns 2/6 |
| M28 | ToGff3 computes cumulative CDS phase across a + strand multi-segment transcript (0,1,1) | Phase accumulation | GFF3 Spec col 8 + canonical-gene example (cds00003) |
| M29 | ToGff3 computes cumulative CDS phase across a − strand multi-segment transcript (5'=end; 2,2,0 in genomic order) | Phase accumulation, minus strand | GFF3 Spec col 8 ("5' end … is the feature's end") |
| M30 | ToGff3 keeps phase accumulation independent per transcript (no bleed across GeneId) | Per-transcript phase | GFF3 Spec col 8 |

| M31 | ParseGff3 reads the spec canonical gene: 23 features, multiple parentage as value lists, seqid/source kept | Column 9 multi-value; columns 1/2 | GFF3 Spec canonical gene; gffutils |
| M32 | ParseGff3 splits values on the unescaped ',' only (`Note=a%2Cb` → [a,b-as-one]; `Note=a,b` → two) | Multi-value vs escaped comma (F8) | GFF3 Spec col 9; gffutils |
| M33 | ParseGff3 decodes seqid, source, type and tags | Encoding applies to every column (F8) | GFF3 Spec |
| M34 | ParseGff3 keeps value spaces, drops whitespace around tags | "unescaped spaces are allowed within fields" (F9) | GFF3 Spec; gt, gffutils |
| M35 | ParseGff3 skips spec-invalid lines (strand ∉ +-.?, phase ∉ 0/1/2, start < 1, start > end, ≠ 9 columns, repeated tag, token without '=', empty value) without consuming a feature number | Column rules (F9) | GFF3 Spec; gt gff3validator errors |
| M36 | ParseGff3 accepts spec-valid edge lines (zero-length, '?', phase on non-CDS, E-value score, column 9 ".", trailing ';', CDS phase ".") | Column rules | gt gff3validator "valid" |
| M37 | ParseGff3 stops at `##FASTA` and at a `>` line | FASTA section | GFF3 Spec |
| M38 | ToGff3 reproduces the spec canonical gene rows byte-identical (incl. 13 CDS phases); − strand mirror keeps phases | Export + phase | GFF3 Spec canonical gene; gt valid |
| M39 | ToGff3 encodes seqid outside the allowed set (UTF-8 bytes), control chars in source/type, reserved chars in tags | Encoding (F10) | GFF3 Spec |
| M40 | ToGff3 never repeats ID/product, omits empty values ("." when none left) | Column 9 (F10) | gt gff3validator |
| M41 | ToGff3 writes `AttributeValues` comma-separated and round-trips them | Multi-value export (F10) | GFF3 Spec col 9 |
| M42 | ToGff3 writes an empty interval [s,s) as zero-length s..s; rejects invalid strand, negative start, end < start, [0,0), empty type, null/empty arguments | Coordinates/strand (F10) | GFF3 Spec; gt |

### Should Tests

| ID | Test | Rationale |
|----|------|-----------|
| S1 | ParseGff3 handles multiple attributes (exact count and values) | Common use case |
| S3 | ToGff3 excludes translation attribute | Size concern |
| S4 | Roundtrip preserves core data and attributes | Data integrity |

### Could Tests

| ID | Test | Rationale |
|----|------|-----------|
| C1 | ParseGff3 handles mixed case input | Robustness |
| C2 | ToGff3 handles empty annotations | Edge case |

---

## Invariants

1. **Coordinate conversion**: Export adds 1 to 0-based internal Start (empty [s,s) → s..s)
2. **Escaping symmetry**: Decoded on parse (`Uri.UnescapeDataString`, every column and tag), encoded on export (`EncodeGff3Text`, `EncodeGff3Seqid`); ToGff3 → ParseGff3 restores seqid, source, ID, product, tags and value lists exactly (tags without surrounding whitespace)
3. **Column count**: All output lines have exactly 9 tab-separated fields
4. **Phase**: non-CDS → `.`; CDS → cumulative `(3 − (Σ preceding-segment lengths) mod 3) mod 3` over the transcript's CDS segments ordered 5'→3' (ascending start on `+`, descending start on `−`); the 5'-most segment is phase `0`
5. **Source/score fidelity**: column 2 = feature's real `Source` (else `.`); column 6 = feature's real `Score` (else `.`); a feature constructed without source/score stays spec-valid (`.`/`.`)
6. **Culture-invariant I/O**: Score parsed AND written with `CultureInfo.InvariantCulture` (GFF3 decimal = ".")

---

## Deviations from Literature

| Aspect | Literature | Implementation | Justification |
|--------|------------|----------------|---------------|
| Source column | Free text or "." | Real `GeneAnnotation.Source` if present, else "." | **Resolved** (fix): `Source` field added (default ".") |
| Score column | Floating point or "." | Real `GeneAnnotation.Score` if present, else "." | **Resolved** (fix): nullable `Score` field added (default null → ".") |
| Phase | 0, 1, or 2 for CDS, accumulated 5'→3' across segments | Cumulative `(3 − (Σ preceding lengths) mod 3) mod 3`, strand-aware | **Resolved** (fix): computed per transcript (grouped by `GeneId`); first CDS segment = 0. Phase still 0 for a single CDS segment, so prior round-trip tests hold |
| Hierarchical relationships | Parent-child feature grouping | Flat records; `Parent` available as a value list in `AttributeValues` | A line parser; gene-model assembly is `GffParser.BuildGeneModels` (PARSE-GFF-001) |
| Multi-value attributes | Comma-separated values for Parent, Alias, Note, etc. | `GenomicFeature.AttributeValues` / `GeneAnnotation.AttributeValues` (value lists); `Attributes` keeps the joined text | **Resolved** (B11 F8/F10) |
| FASTA section | `##FASTA` directive / implied by `>` | Parsing stops there | **Resolved** (B11 F9) |
| Seqid encoding | Characters not in `[a-zA-Z0-9.:^*$@!+_?-\|]` must be escaped | Encoded (UTF-8 bytes) on export, decoded on parse | **Resolved** (B11 F10) |
| Column validation | Strand, phase, coordinates, 9 columns, tag=value | Lines violating them are skipped (gt rejects the file) | Malformed-line discipline; numbers parsed strictly (gt's strtol/strtod leniency on `+7`, `-5`, `1,5` not copied) |
| CDS without phase | "REQUIRED for all CDS features" | Accepted on parse (phase null) | gt gff3validator accepts it; export always writes the phase |

## Test File Structure

```
GenomeAnnotator_GFF3_Tests.cs (94 test cases)
├── ParseGff3 - Basic Parsing
│   ├── M2: All 9 columns (exact values)
│   └── M18: Strand values (+, -, ., ?)
├── ParseGff3 - Score Handling
│   ├── M3: Numeric score
│   └── M4: Null score
├── ParseGff3 - Phase Handling
│   ├── M5: Phase values (0, 1, 2)
│   └── M6: Null phase
├── ParseGff3 - Comment and Directive Handling
│   ├── M7: Comments (with identity verification)
│   ├── M8: Directives
│   └── M9: Empty lines (with identity verification)
├── ParseGff3 - Attribute Parsing
│   ├── M10: Semicolon-separated attributes
│   ├── M11: Percent-encoded values (5 cases: %20, %3B, %3D, %09, %0A)
│   └── S1: Multiple attributes (exact count=5, all values checked)
├── ParseGff3 - Error Handling
│   ├── M12: Malformed lines
│   ├── M13: Auto-generated ID
│   ├── Empty input
│   └── Only comments
├── ToGff3 - Basic Export
│   ├── M14: Version header
│   ├── M15: 1-based coordinates
│   └── M17: All 9 columns verified with exact values
├── ToGff3 - Encoding
│   ├── M16: GFF3-compliant encoding (spaces NOT encoded)
│   ├── M19: All column 9 reserved characters encoded
│   ├── M22: Control characters encoded (tab, newline, CR, %)
│   └── S3: Translation excluded
├── ToGff3 - Source / Score fidelity
│   ├── M23: Real source emitted (column 2)
│   ├── M24: "." fallback for absent source
│   ├── M25: Real score emitted (column 6, invariant)
│   ├── M26: "." fallback for absent score
│   └── M27: Source + score survive round-trip
├── ToGff3 - CDS phase accumulation
│   ├── M28: Plus-strand multi-segment phase 0,1,1 (SO canonical example)
│   ├── M29: Minus-strand multi-segment phase (5'=end) 2,2,0 in genomic order
│   └── M30: Phase does not bleed across transcripts
├── ToGff3 - Phase
│   ├── M20: Phase "." for non-CDS
│   └── M21: Phase "0" for single CDS
├── ToGff3 - Edge Cases
│   ├── C2: Empty annotations
│   └── Default seqId
├── Roundtrip Tests
│   └── S4: Core data + attributes preserved
├── Multiple Features
│   └── Order preserved
└── B11 review (M31–M42): canonical gene parse/export, multi-value, decoding, spec-invalid lines,
    FASTA section, seqid/tag encoding, ID/product/empty values, zero-length, rejections
```

## B11 F70 note
The implementation under test moved into `GffParser` (IO); `GenomeAnnotator.ParseGff3` / `ToGff3` are adapters. All cases above are unchanged and pass against the adapter (94 cases). New IO-level tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/IO/GffParser_Gff3Line_Tests.cs` (see `PARSE-GFF-001.md`).
