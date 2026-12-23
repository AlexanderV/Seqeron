# mRNA Epitope Linker Library and Junction Assembly

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-LINKER-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

A polyepitope ("string-of-beads") vaccine joins N epitopes with N-1 spacers. This unit provides a catalogue of 21 linkers, each tied to an opened source, builders for the repeat linkers (GGGGS)n and A(EAAAK)nA, deterministic assembly of an epitope/linker string with exact spans, and enumeration of the junction-spanning k-mers (the neo-epitopes a junction can create). It is specification-driven; it does not optimise spacers or score cleavage or immunogenicity (those need predictors owned by other units), hence status Framework.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In a string-of-beads construct, the spacer between two epitopes influences proteasomal cleavage and can create junctional neo-epitopes; a spacer of length 0 is legal [1]. Gly/Ser linkers are flexible, EAAAK linkers are rigid [3]; alanine-based spacers support antigen processing [4]; GPGPG is a helper-epitope spacer [2].

### 2.2 Core Model

- Construct = e_1 s_12 e_2 ... s_(N-1)N e_N [1].
- Junction k-mers: all length-k windows of e_i + s + e_j that are not fully inside e_i and not fully inside e_j [1]. Count = (L - k + 1) - 2 max(0, |e| - k + 1) for equal-length epitopes.
- Flexible linker (GGGGS)n; rigid linker A(EAAAK)nA, n = 2..5 [3].
- pVACvector default spacer list, in order: None, AAY, HHHH, GGS, GPGPG, HHAA, AAL, HH, HHC, HHH, HHHD, HHL, HHHC; "None" means no spacer [2].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Pure-peptide scope; epitopes and linkers use the 20 standard amino acids, upper case. | Selenocysteine/ambiguity codes are rejected. |
| ASM-02 | pVACvector candidates (HHHH, HHAA, HHC, HHH, HHHD, HHL, HHHC) are labelled `Candidate`; no class is asserted. | None numeric. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Joined length = sum of epitope lengths + sum of linker lengths. | Concatenation [2]. |
| INV-02 | Slicing by the spans returns the inputs exactly. | Span construction. |
| INV-03 | N epitopes need exactly N-1 linkers. | Definition [1]. |
| INV-04 | No junction k-mer lies entirely inside one epitope. | Definition [1]. |
| INV-05 | Every catalogue entry has a non-empty source and a standard-20 upper-case sequence; KK and HEYGAGVV are absent (no opened source). | Evidence Dataset D. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| epitopes | `IReadOnlyList<string>` | required | Epitope peptides | non-empty, standard 20 residues, lower case accepted |
| linkers / uniformLinker | list / string | required | Spacers; `None` (any case) or empty = none | N-1 entries for the list form |
| repeats | int | required | Repeat count | flexible >= 1; rigid 2..5 |
| k | int | required | k-mer length | >= 1 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `LinkedConstruct.Sequence` | string | Joined protein |
| `EpitopeSpans`, `LinkerSpans` | list of (Start, End) | 0-based, end-exclusive; empty span for no spacer |
| junction k-mers | list of (Start, Length, Peptide) | Start 0-based in left + linker + right |

### 3.3 Preconditions and Validation

Null input: `ArgumentNullException`; empty epitope, residue outside `ACDEFGHIKLMNPQRSTVWY`, wrong linker count: `ArgumentException`; repeats / k out of range: `ArgumentOutOfRangeException`. Input is upper-cased.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate and upper-case inputs; map `None` to the empty spacer.
2. Concatenate epitope, spacer, epitope, ... recording spans.
3. For junction k-mers, slide a window over left + linker + right and drop windows inside the left or the right epitope.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Join | O(total length) | O(total length) | |
| GetJunctionKmers | O(n k) | O(n k) | n = windows |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaLinker.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaLinker.cs)

- `MrnaLinkerLibrary.Catalogue`, `Find`, `GetByClass`, `PvacvectorDefaultSpacers`
- `BuildFlexibleLinker`, `BuildRigidLinker`, `Join` (two overloads), `GetJunctionKmers`

MCP tools: `mrna_linker_catalogue`, `mrna_linker_build`, `mrna_linker_join`, `mrna_linker_junction_kmers`.

### 5.2 Current Behavior

The catalogue and the pVACvector list are immutable (read-only collections). `Find` is case-insensitive and returns the upper-case stored entry.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- N-1 spacers, zero-length spacer, junction windows [1]; pVACvector list and "None" semantics [2]; (GGGGS)n and A(EAAAK)nA [3].

**Intentionally simplified:**

- Class of pVACvector candidates: labelled `Candidate`; **consequence:** no flexibility or cleavage claim is made for them.

**Not implemented:**

- Spacer optimisation (Schubert & Kohlbacher TSP/cleavage models), cleavage and immunogenicity scoring; **users should rely on:** the original tool until the predictor units exist.
- KK and HEYGAGVV spacers (no opened source).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Single epitope, no linkers | The epitope itself | N-1 = 0 [1] |
| Empty or `None` linker | No spacer, empty linker span | [1], [2] |
| k larger than the window | Empty list | Window arithmetic |

### 6.2 Limitations

Peptide-level only; no codon or nucleotide design; no scoring of the junctions.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var c = MrnaLinkerLibrary.Join(new[] { "KLLEEVLLL", "ALADGVQKV", "SVASTTTGV" }, new[] { "HDH", "HH" });
// c.Sequence == "KLLEEVLLLHDHALADGVQKVHHSVASTTTGV"; epitope spans [0,9) [12,21) [23,32) (Schubert & Kohlbacher 2016, Fig. 2)
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaLinkerLibrary_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaLinkerLibrary_Tests.cs) covers INV-01 to INV-05
- Evidence: [MRNA-LINKER-001-Evidence.md](../../Evidence/MRNA-LINKER-001-Evidence.md)
- TestSpec: [MRNA-LINKER-001.md](../../../tests/TestSpecs/MRNA-LINKER-001.md)
- Related: [Mrna_Signal_Peptide_MITD](Mrna_Signal_Peptide_MITD.md)

## 8. References

1. Schubert B, Kohlbacher O. 2016. Designing string-of-beads vaccines with optimal spacers. Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
2. pVACtools / pVACvector (Hundal et al.). run_argument_parser.py, docs/pvacvector/run.rst. https://github.com/griffithlab/pVACtools
3. Chen X, Zaro JL, Shen WC. 2013. Fusion protein linkers: property, design and functionality. Adv Drug Deliv Rev 65:1357. https://doi.org/10.1016/j.addr.2012.09.039
4. Aguilar-Gurrieri C et al. 2023. Alanine-based spacers promote an efficient antigen processing and presentation in neoantigen polypeptide vaccines. Cancer Immunol Immunother. https://doi.org/10.1007/s00262-023-03409-3
