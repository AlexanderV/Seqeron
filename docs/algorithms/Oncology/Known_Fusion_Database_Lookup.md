# Known Fusion Database Lookup

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Fusion |
| Test Unit ID | ONCO-FUSION-002 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Given a detected gene fusion (a 5'/3' partner pair), this unit (a) formats its HGNC designation as
`gene5p::gene3p`, and (b) looks that designation up against a caller-supplied set of known fusions to attach
a clinical annotation. The designation format and the directional 5'→3' keying are specification-driven,
defined exactly by the HGNC gene-fusion nomenclature [1]. The known-fusion set itself is supplied by the
caller, so the unit is a *Framework* algorithm: the format and
matching rule are source-backed, the data is chosen by the caller. One ready-made set is bundled:
the Mitelman Database pairs that Arriba v2.5.1 distributes [3][4].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A gene fusion joins two genes; one contributes the 5' (upstream) portion and the other the 3' (downstream)
portion of the chimeric transcript. Curated cancer fusion resources (COSMIC, Mitelman, ChimerDB, the WHO
classification) record recurrent, clinically meaningful fusions. To query such a resource, a detected fusion
must first be written in a single, unambiguous, standardized form [1].

### 2.2 Core Model

HGNC designation rules [1]:

- The two partner symbols are joined by a **double colon** `::`, e.g. `BCR::ABL1` [1].
- The **5' partner is always listed first**, before the `::`, "irrespective of chromosomal location or the
  orientation of the gene" [1]. The designation is therefore **directional**: `A::B` and `B::A` denote two
  different fusions (e.g. reciprocal fusions).
- Partners are written with their HGNC approved gene symbols [1].
- The **hyphen** is reserved for read-through transcripts that HGNC names (`INS-IGF2`) [1]: "The HGNC has approved the use of the hyphen
  separator" for "denoting readthrough transcripts, e.g., INS-IGF2"; "The double colon (::) should be used for all types of gene fusions".

A read-through flag computed from the breakpoints does not say that a call is such a transcript. Arriba flags every call whose two
breakpoints could come from a deletion below 400 kb: "Deletions with a size in the range of introns (<400kb) are flagged as `read-through`,
because there is a high chance that the fusion arises from read-through transcription rather than an underlying genomic deletion", and its
`type` column prints both possibilities, `deletion/read-through` [3]. The fusion genes `GOPC::ROS1`, `STIL::TAL1`, `P2RY8::CRLF2` and
`DNAJB1::PRKACA` arise from such deletions. A call that may be a deletion is therefore written with `::`; the hyphen needs the knowledge
that the transcript is an established read-through, which the caller states with `GetFusionAnnotation(g5, g3, isReadThrough: true)` or which
the known-fusion set states with a hyphenated entry. `FusionCall.IsReadThrough` alone never produces it.

Lookup model: build the directional key `gene5p::gene3p`; a fusion is *known* if that exact directional key
is a member of the caller's set. If it is not, `gene5p-gene3p` is looked up as well, unless the geometry of the call shows that it cannot be a
read-through (geometry given and `IsReadThrough` false, e.g. partners on two chromosomes). So `GOPC::ROS1` is found with and without
geometry, and so is `INS-IGF2`. Arriba does the same in effect: `recover_known_fusions.cpp` compares genes and never looks at the read-through flag [3]. The reciprocal key is not a match — except when the caller flags the 5'/3'
orientation as ambiguous. This is the convention of real known-fusion lists: Arriba's `known_fusions` file is directional
("The order of the given regions is important. The region given in the first column is assumed to denote the 5' end ...
If Arriba cannot determine with confidence which gene constitutes the 5' and which the 3' end ..., then the order is
ignored and the prediction is rescued in both cases" [3]; `recover_known_fusions.cpp` tries the swapped pair only when
`transcript_start_ambiguous`). HGNC also asks that IDs stay out of the notation (symbols only), that an unknown partner be
written `?` (e.g. `ABL1::?`), and that read-through keeps the hyphen [1].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Designation = `gene5p` + `::` + `gene3p` | Direct construction; HGNC 5'-first + `::` rule [1] |
| INV-02 | Directional: designation(A,B) ≠ designation(B,A) for A≠B | 5' partner fixed first by role, not sorted [1] |
| INV-03 | A match requires the directional key `5'::3'`; the reciprocal key does not match | Directionality of the designation [1] |
| INV-05 | An entry `A::B` is found whatever `FusionCall.IsReadThrough` says; an entry `A-B` is found only when no entry `A::B` exists and the geometry does not exclude a read-through. `Designation` is the key that matched, and `A::B` when none or only the reciprocal one did | The flag means "deletion/read-through" [3]; `::` is used "for all types of gene fusions", the hyphen for read-through transcripts [1] |
| INV-04 | Symbol comparison is case-insensitive, order-preserving | Implementation choice (see 5.4); does not alter the `::`/order rule |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `gene5p` | `string` | required | 5' partner symbol | non-empty, non-whitespace |
| `gene3p` | `string` | required | 3' partner symbol | non-empty, non-whitespace |
| `isReadThrough` | `bool` | `false` | The event is an established read-through transcript of adjacent genes: emit the hyphen designation `A-B` [1]. Not the place for `FusionCall.IsReadThrough`, which also covers deletions | — |
| `fusion` | `FusionCall` | required | Detected fusion; its `Gene5Prime`/`Gene3Prime` form the key | partners non-empty |
| `fusion` | `ArribaFusionEvent` or `ArribaOutputRow` | required | Event or row of `RunArriba`; key, read-through and `orientationAmbiguous` follow from it, see 4.2 | genes have names |
| `knownFusions` | `IReadOnlyDictionary<string,string>` | required | Map from `5'::3'` designation to annotation | non-null; case-insensitive comparer recommended |
| `orientationAmbiguous` | `bool` | `false` | The call's 5'/3' assignment is unreliable (Arriba `transcript_start_ambiguous`): also try the reciprocal key | — |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `GetFusionAnnotation` → | `string` | The `gene5p::gene3p` designation (`gene5p-gene3p` when `isReadThrough`) |
| `KnownFusionMatch.Designation` | `string` | The queried fusion's designation |
| `KnownFusionMatch.IsKnown` | `bool` | Whether the directional designation was in the supplied set |
| `KnownFusionMatch.Annotation` | `string?` | Caller-supplied annotation when matched, else `null` |
| `KnownFusionMatch.IsReciprocalMatch` | `bool` | `true` iff matched only via the reciprocal key (requires `orientationAmbiguous`) |

### 3.3 Preconditions and Validation

Null/empty/whitespace partner symbols throw `ArgumentException`. A null `knownFusions` map throws
`ArgumentNullException`. Symbol matching is case-insensitive (ordinal-ignore-case); the designation string
itself preserves the input case verbatim. No sequence alphabet is involved.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate the partner symbols (non-empty).
2. Build the directional designation `gene5p + "::" + gene3p`.
3. Probe `knownFusions` by that key (using the dictionary's comparer, then an explicit case-insensitive scan); if absent, by `gene5p + "-" + gene3p` unless the geometry excludes a read-through.
4. If both are absent and `orientationAmbiguous`, probe the two keys of the swapped pair the same way.
5. Return `KnownFusionMatch(Designation, IsKnown, Annotation, IsReciprocalMatch)`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The reference constants are the separators `::` and `-` ([1]). The known-fusion set is a caller-supplied
dictionary. `GetBundledMitelmanFusions()` returns such a dictionary: 545 directional pairs, tag `Mitelman`, the union of
Arriba's hg38 (542) and hg19 (545) lists [4].

**Events of `RunArriba`** (`ArribaFusionEvent`, `ArribaOutputRow`; A4-5, WP33). The overloads take from the event what the caller states for a `FusionCall`:

| Question | Rule | Source |
|---|---|---|
| 5' gene | `Gene1` if `TranscriptStartsInGene1`, else `Gene2`: the first column of `fusions.tsv` | `output_fusions.cpp` [3] |
| Reciprocal key | tried when `TranscriptStartAmbiguous` and the breakpoints are on different contigs or at least 1 000 000 bases apart ("unless the breakpoints are close to each other") | `recover_known_fusions.cpp` [3] |
| Hyphenated key | tried when `IsReadThrough` (deletion or read-through shorter than 400 kb) | 5.2 |
| Breakpoint between genes | no gene, written `?`: `ABL1::?` | assumption 3 in 5.4 |

The lookup compares gene names. Arriba itself compares coordinates, so it also finds a pair whose genes have other names in the annotation. For that rule give the bundled lines to the run and read the column `tags`:

```csharp
var options = new OncologyAnalyzer.ArribaOptions { Tags = OncologyAnalyzer.GetBundledArribaKnownFusionLines() };
OncologyAnalyzer.ArribaRun run = OncologyAnalyzer.RunArriba(assembly, annotation, alignments, options: options);
foreach (OncologyAnalyzer.ArribaOutputRow row in OncologyAnalyzer.GetArribaOutputRows(run))
{
    bool byCoordinates = row.Tags.Split(',').Contains("Mitelman");          // annotate_tags.cpp: in the order of the genes only
    bool byName = OncologyAnalyzer.MatchKnownFusions(row, OncologyAnalyzer.GetBundledMitelmanFusions()).IsKnown;
}
```

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `GetFusionAnnotation` | O(L) | O(L) | L = symbol length (string concat) |
| `MatchKnownFusions` (case-insensitive dict) | O(L) | O(1) | hash lookup |
| `MatchKnownFusions` (fallback scan) | O(k·L) | O(1) | k = set size; only when the dict comparer is case-sensitive |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Fusions.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs)

- `OncologyAnalyzer.GetFusionAnnotation(gene5p, gene3p, isReadThrough)`: formats the HGNC designation, `5'::3'` or `5'-3'`.
- `OncologyAnalyzer.MatchKnownFusions(fusion, knownFusions, orientationAmbiguous)`: directional lookup against a caller-supplied set.
- `OncologyAnalyzer.MatchKnownFusions(event, knownFusions)`, `MatchKnownFusions(row, knownFusions)`: the same for the results of `RunArriba`.
- `OncologyAnalyzer.GetBundledMitelmanFusions()`: the bundled set (`OncologyAnalyzer.KnownFusionData.cs`).
- `OncologyAnalyzer.GetBundledArribaKnownFusionLines(assembly)`: the unmodified coordinate lines (GRCh38 / GRCh37), the input of
  `RecoverArribaKnownFusions`.
- `OncologyAnalyzer.KnownFusionMatch`: result record (designation, IsKnown, annotation).
- `OncologyAnalyzer.FusionDesignationSeparator`, `ReadThroughDesignationSeparator`: the `::` and `-` constants.

### 5.2 Current Behavior

The designation is a verbatim concatenation, so it preserves the input case of the symbols. Matching is
case-insensitive: it first uses the supplied dictionary's comparer (so an `OrdinalIgnoreCase` dictionary
resolves in O(1)); if the supplied comparer is case-sensitive it falls back to a single linear case-insensitive
scan so callers are not silently order/case-trapped.

**Search reuse:** the repository suffix tree was evaluated and not used — this is an exact dictionary key
lookup over short symbol strings, not a substring/occurrence search over a long text, so a hash-map lookup is
the appropriate structure.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Double-colon `::` separator between partner symbols [1].
- 5' partner listed first; directional designation [1].
- `BCR::ABL1` worked example reproduced exactly [1].

**Intentionally simplified:**

- (none)

**Not implemented:**

- COSMIC and ChimerDB content, and per-fusion disease annotations; **users should rely on:** supplying their own
  `knownFusions` map. (The COSMIC terms require a licence for commercial use; the bundled Mitelman pairs carry only the
  source tag, no disease.)

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Case-insensitive symbol comparison | Assumption | Inputs vary in case; matching tolerates this | accepted | INV-04; HGNC symbols are case-defined but the source does not address case folding; Arriba itself matches gene names case-sensitively (`unordered_map<string,gene_t>`) |
| 2 | One annotation per key | Assumption | Arriba tags concatenate all matching tags (sorted, comma-joined); here the caller's dictionary holds one annotation per designation (join tags in the value if several apply) | accepted | `annotate_tags.cpp` |
| 3 | A breakpoint of an Arriba event that lies between genes is written `?` | Assumption | Arriba prints the neighbouring genes with their distances there (`A(120),B(3400)`), which is no designation; HGNC uses `?` for a partner that is not identified [1] | accepted | The entry `ABL1::?` of a caller's set is found |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Reciprocal `B::A` only in set, query `A::B` | not known | Directional designation [1] |
| Case-varied symbols (`eml4`/`alk`) | matches `EML4::ALK` | INV-04 |
| Only `ABL1::BCR` in set, query `BCR::ABL1`, `orientationAmbiguous = true` | known, `IsReciprocalMatch = true` | Arriba swapped match on ambiguous transcript start |
| Both orientations in set, ambiguous | direct key wins | Arriba tries the 5'/3' order first |
| `GOPC::ROS1` in set, call with `IsReadThrough = true` | known, `GOPC::ROS1` | INV-05 |
| `INS-IGF2` in set, call of `INS` and `IGF2` flagged read-through or without geometry | known, `INS-IGF2` | INV-05 |
| `INS-IGF2` in set, geometry given and `IsReadThrough = false` | not known, `INS::IGF2` | INV-05 |
| Arriba event with `TranscriptStartAmbiguous`, only the reciprocal key in the set, breakpoints 999 999 bases apart on one contig | not known; from 1 000 000 on known, `IsReciprocalMatch = true` | `recover_known_fusions.cpp` |
| Null/empty partner | `ArgumentException` | Validation contract |
| Null known-fusion map | `ArgumentNullException` | Validation contract |

### 6.2 Limitations

No transcript/exon-level breakpoint detail (that is ONCO-FUSION-003); whether a call
within 400 kb is a deletion or a read-through transcript cannot be told from RNA breakpoints, only from genomic evidence (ONCO-FUSION-001, genomic support) or from the known set; the known set
decides the coverage. The bundled Mitelman set is a 2020 snapshot with the gene symbols of that release (e.g. `WHSC1L1`, now
`NSD3`); membership means "recorded in the Mitelman Database", not clinical significance.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var known = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase)
{
    ["BCR::ABL1"] = "Chronic myeloid leukemia driver",
    ["EML4::ALK"] = "NSCLC driver, ALK TKI target",
};

string designation = OncologyAnalyzer.GetFusionAnnotation("BCR", "ABL1"); // "BCR::ABL1"

var call = new OncologyAnalyzer.FusionCall("EML4", "ALK", 5, 4, 9,
    OncologyAnalyzer.FusionReadingFrame.InFrame);
OncologyAnalyzer.KnownFusionMatch m = OncologyAnalyzer.MatchKnownFusions(call, known);
// m.IsKnown == true, m.Designation == "EML4::ALK", m.Annotation == "NSCLC driver, ALK TKI target"
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_MatchKnownFusions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_MatchKnownFusions_Tests.cs) — covers `INV-01`–`INV-05`; [OncologyAnalyzer_BundledKnownFusions_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_BundledKnownFusions_Tests.cs) — the bundled pairs that lie within 400 kb, with and without geometry (`INV-05`)
- Evidence: [ONCO-FUSION-002-Evidence.md](../../../docs/Evidence/ONCO-FUSION-002-Evidence.md)
- Related algorithms: [Fusion_Gene_Detection](Fusion_Gene_Detection.md)

## 8. References

1. Bruford EA, Antonescu CR, Carroll AJ, et al. 2021. HUGO Gene Nomenclature Committee (HGNC) recommendations for the designation of gene fusions. *Leukemia* 35(11):3040–3043. https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/ (DOI: 10.1038/s41375-021-01436-6)
3. Uhrig S et al. 2021. Arriba. *Genome Research* 31(3):448-460; input-file spec https://github.com/suhrig/arriba/wiki/04-Input-files and `source/recover_known_fusions.cpp`, `source/annotate_tags.cpp`.
2. 2021. Recommendations for future extensions to the HGNC gene fusion nomenclature. *Leukemia* 35(11):3044–3045. https://pmc.ncbi.nlm.nih.gov/articles/PMC8632684/ (DOI: 10.1038/s41375-021-01438-4)

4. Mitelman F, Johansson B, Mertens F (Eds.). Mitelman Database of Chromosome Aberrations and Gene Fusions in Cancer (2020). https://mitelmandatabase.isb-cgc.org (CC BY 4.0), via Arriba v2.5.1 `database/known_fusions_*.tsv.gz` (MIT); notices in `Resources/ARRIBA_NOTICE.txt`.

- **2026-12 (B23, A1-15)**: read-through hyphen designation (`isReadThrough`, `FusionCall.IsReadThrough`); source Bruford 2021 re-read (PMC8550944).
- **2026-12 (B23, A2-4)**: a call flagged read-through is written and looked up as `A::B` first, because Arriba's flag means "deletion/read-through"; before, 6 bundled Mitelman fusions with their real gene positions (among them `GOPC::ROS1`, `STIL::TAL1`, `P2RY8::CRLF2`, `DNAJB1::PRKACA`) were reported as unknown when the geometry was supplied.
