# Evidence Artifact: ONCO-FUSION-002

**Test Unit ID:** ONCO-FUSION-002
**Algorithm:** Known Fusion Database Lookup (HGNC gene-fusion designation + caller-supplied known-fusion match)
**Date Collected:** 2026-06-14

---

## Online Sources

### Bruford et al. (2021) — HUGO Gene Nomenclature Committee (HGNC) recommendations for the designation of gene fusions

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
**Accessed:** 2026-06-14
**Authority rank:** 2 (official nomenclature standard, HGNC) — also peer-reviewed (Leukemia)

**Retrieval:** WebSearch query `HGVS gene fusion nomenclature double colon "::" separator recommendation`
located the Leukemia/PMC article; WebFetch of the PMC full text returned the verbatim quotes below.

**Key Extracted Points:**

1. **Separator:** "HGNC recommends that a new separator—a double colon (::)—be used in describing gene
   fusions, e.g., *BCR*::*ABL1*." The double colon was chosen as a unique, instantly recognizable separator,
   replacing the previously ambiguous hyphen (-) and forward slash (/).
2. **Partner order (directional):** "the 5′ partner gene should always be listed first in the description of a
   fusion gene, i.e., before the double colon, irrespective of chromosomal location or the orientation of the
   gene." → The designation is directional: the 5′ gene is written before `::`, the 3′ gene after.
3. **Approved symbols:** "genes involved in fusions should be designated by their HGNC approved gene symbols."
4. **Read-through transcripts use a hyphen, not `::`:** "The HGNC has approved the use of the hyphen
   separator … for denoting readthrough transcripts, e.g., *INS-IGF2*." The double colon "should be used for all
   types of gene fusions"; the hyphen names read-through transcripts that HGNC has approved.
5. **Worked example (5′/3′ assignment):** "in the *BCR*::*ABL1* fusion gene—the outcome of the translocation
   t(9;22)(q34.1;q11.2)—the *BCR* gene in chromosome 22 is the 5′ gene, the *ABL1* gene from chromosome 9 is
   the 3′ gene." → `GetFusionAnnotation("BCR","ABL1")` must yield `BCR::ABL1`.

### Recommendations for future extensions to the HGNC gene fusion nomenclature (Leukemia 2021, response/consortium letter)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC8632684/
**Accessed:** 2026-06-14
**Authority rank:** 2 (consortium consensus endorsing the HGNC standard)

**Retrieval:** WebSearch query `Bruford 2021 HGNC guidelines gene fusion nomenclature 5' 3' partner ordering`;
WebFetch of the PMC text.

**Key Extracted Points:**

1. **Endorsement of `::`:** "The primary recommendation from this manuscript is for a double-colon ('::')
   delimiter for indicating fusions." / "Our consortium thus supports the use of double-colon for fusion
   representation." Confirms `::` as the cross-resource standard separator.

---

## Documented Corner Cases and Failure Modes

### From Bruford et al. (2021)

1. **Direction matters:** because the 5′ gene is always written first, the designations `A::B` and `B::A`
   describe two *different* fusions (e.g. a reciprocal fusion). A directional lookup must not treat them as
   equal. (Derived from point 2: order is fixed by 5′/3′ role, not alphabetical.)
2. **Hyphen ≠ double colon:** `INS-IGF2` (read-through, hyphen) must not be confused with a fusion
   designation. `GetFusionAnnotation(.., isReadThrough: true)` writes the hyphen for an established read-through transcript.
   Corrected 2026-12 (B23, A2-4): `FusionCall.IsReadThrough` does not establish that. It is Arriba's flag, and Arriba prints such
   events as `deletion/read-through` (`output_fusions.cpp`): "Deletions with a size in the range of introns (<400kb) are flagged as
   `read-through`, because there is a high chance that the fusion arises from read-through transcription rather than an underlying
   genomic deletion" (Arriba documentation, 05-Output-files). `GOPC::ROS1`, `STIL::TAL1`, `P2RY8::CRLF2` and `DNAJB1::PRKACA` come from
   such deletions and are in the Mitelman list with `::`. `MatchKnownFusions` therefore looks up `A::B` first and `A-B` only when that is
   absent and the geometry does not exclude a read-through. The known-fusion stage of Arriba ignores the flag too (`recover_known_fusions.cpp`).
3. **Reciprocal key (Arriba, F18):** the reciprocal `B::A` key is tried only when the caller flags the 5'/3' orientation as
   ambiguous (`orientationAmbiguous`, Arriba `known_fusions` spec / `recover_known_fusions.cpp`); the default stays strictly directional.

---

## Test Datasets

### Dataset: HGNC worked example (BCR::ABL1)

**Source:** Bruford et al. (2021), PMC8550944 (point 5 above).

| Parameter | Value |
|-----------|-------|
| 5′ gene | BCR (chromosome 22) |
| 3′ gene | ABL1 (chromosome 9) |
| Canonical designation | `BCR::ABL1` |
| Reciprocal (different fusion) | `ABL1::BCR` |

### Dataset: Caller-supplied known-fusion list (illustrative)

**Source:** designations are formatted per Bruford et al. (2021); membership is caller-supplied
or comes from the bundled Mitelman list (`GetBundledMitelmanFusions`, F57); COSMIC and ChimerDB are not bundled — see Assumption 1.

| Designation | Annotation (caller-supplied label) |
|-------------|------------------------------------|
| `BCR::ABL1` | Chronic myeloid leukemia driver |
| `EML4::ALK` | NSCLC driver, ALK TKI target |

---

## Assumptions

1. **ASSUMPTION: Known-fusion membership is caller-supplied** — `MatchKnownFusions`
   takes the known-fusion set as a parameter. The library has one ready-made set, the Mitelman fusions in the lists of Arriba (`GetBundledMitelmanFusions`, F57); it does not bundle COSMIC or ChimerDB (licences). Only the *designation format* and the *directional 5′/3′ keying*
   are evidence-defined (Bruford et al. 2021); the set contents are the caller's responsibility. This makes
   the unit a Framework algorithm: format/keying are source-backed, data is supplied.
2. **ASSUMPTION: Symbol case-insensitivity** — HGNC approved symbols are case-defined (uppercase Latin), but
   real inputs vary in case. Lookup compares symbols case-insensitively (ordinal-ignore-case) while preserving
   directionality. This affects matching only, not the formal `::`/order rule. (Not contradicted by the source;
   flagged as an assumption because Bruford et al. specify approved symbols without addressing case folding.)

---

## Recommendations for Test Coverage

1. **MUST Test:** `GetFusionAnnotation("BCR","ABL1") == "BCR::ABL1"` (5′ first, `::` separator) — Evidence: Bruford et al. (2021) points 1,2,5.
2. **MUST Test:** Direction matters — `GetFusionAnnotation("ABL1","BCR") == "ABL1::BCR"` ≠ `BCR::ABL1` — Evidence: point 2.
3. **MUST Test:** `MatchKnownFusions` returns the annotation for a designation present in the caller's set, keyed by `5′::3′` — Evidence: points 1,2.
4. **MUST Test:** `MatchKnownFusions` returns no-match when only the reciprocal `B::A` is in the set (directional, default) — Evidence: corner case 1; reciprocal rescue only with `orientationAmbiguous` (F18).
4b. **MUST Test:** an `A::B` entry is found whatever the read-through flag says, for every bundled Mitelman pair whose genes lie within 400 kb; an `A-B` entry is found unless the geometry excludes a read-through (A2-4) — Evidence: Bruford 2021, Arriba output documentation, bundled Arriba coordinates.
5. **SHOULD Test:** case-insensitive symbol match (`bcr`/`abl1`) — Rationale: Assumption 2.
6. **MUST Test:** null/empty symbol and null arguments rejected — Rationale: input-validation contract (mirrors sibling methods).
7. **COULD Test:** annotation string round-trips through `MatchKnownFusions` on a `FusionCall` produced by `DetectFusions` — Rationale: integration with ONCO-FUSION-001.

---

## References

1. Bruford EA, Antonescu CR, Carroll AJ, et al. (2021). HUGO Gene Nomenclature Committee (HGNC) recommendations for the designation of gene fusions. *Leukemia* 35(11):3040–3043. https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/ (DOI: 10.1038/s41375-021-01436-6)
2. Various authors (2021). Recommendations for future extensions to the HGNC gene fusion nomenclature. *Leukemia* 35(11):3044–3045. https://pmc.ncbi.nlm.nih.gov/articles/PMC8632684/ (DOI: 10.1038/s41375-021-01438-4)

---

## Change History

- **2026-06-14**: Initial documentation.

- **2026-12 (B23 WP5)**: stale wording refreshed (reciprocal rescue F18, read-through hyphen A1-15).
- **2026-12 (B23 WP16)**: hyphen only for established read-through transcripts; lookup of calls that may be a deletion (A2-4).

- **2026-12-23 (B23 A1-32)**: opened the Arriba v2.5.1 release tarball (md5 2368f5e6…): `database/known_fusions_hg38_GRCh38_v2.5.1.tsv.gz` (md5
  2d6975f9c9379085d67f44cf45eac15f; 542 pairs, 624 range lines), `known_fusions_hg19_hs37d5_GRCh37_v2.5.1.tsv.gz` (md5 2f063a0065c1c88d86c859b924d8d590; 545 pairs, 606 range lines),
  `LICENSE` ("License of arriba (code & executable), documentation, and database files": MIT/Expat) and `database/CREDITS` (source: Mitelman Database 2020); and
  https://mitelmandatabase.isb-cgc.org/about ("licensed under a Creative Commons Attribution 4.0 International License"). Both files are bundled unmodified with the notices.

- **2026-12-26 (B23 WP33, A4-5)**: `MatchKnownFusions` for the events and rows of `RunArriba`. Order of the genes: `output_fusions.cpp` (`gene_5` is gene 2 when `transcript_start` is `TRANSCRIPT_START_GENE2`); ambiguity: `recover_known_fusions.cpp` (`transcript_start_ambiguous`, and not on one contig closer than 1 Mb),
  the same function as in the port of this filter. Arriba itself matches coordinates, not names, and writes the tags of `-t` (`ArribaOptions.Tags`).
