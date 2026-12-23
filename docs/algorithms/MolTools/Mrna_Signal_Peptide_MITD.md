# mRNA Signal Peptide and MITD Insertion

| Field | Value |
|-------|-------|
| Algorithm Group | MolTools / mRNA construct design |
| Test Unit ID | MRNA-SIGNAL-001 |
| Related Projects | Seqeron.Genomics.MolTools, Seqeron.Mcp.MolTools |
| Implementation Status | Reference |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

Vaccine antigens for MHC presentation are expressed as leader peptide - antigen - MITD (MHC class I trafficking domain). This unit stores the four published protein elements (tPA, Ig kappa and HLA class I "SEC" signal peptides; the 55-residue MITD) and fuses them around an epitope string with exact 1-based spans. It is specification-driven string assembly; the only modelling choice is junction-neutral fusion.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Appending a signal peptide to the N terminus and the MITD to the C terminus of an antigen routes it to the secretory pathway and to MHC class I and II compartments and enhances presentation [1][6].

### 2.2 Core Model

Protein = signal + payload [+ MITD], no residue added at a junction [1][2]. Elements: tPA = UniProtKB P00750 residues 1..22 `MDAMKRGLCCVLLLCGAVFVSP`; Ig kappa = P01661 1..20 `METDTLLLWVLLLWVPGSTG` [3]; SEC = `MRVMAPRTLILLLSGALALTETWAGS` (HLA-C 1..24 + GS) and MITD = `IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA` (HLA-B*15:01 308..362) as printed in [2], confirmed against IPD-IMGT/HLA [4].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Junction-neutral fusion (no added residue). | A vector-specific linker would shift all offsets. |
| ASM-02 | The trailing GS of SEC is retained as printed. | SEC length 26 instead of 24. |
| ASM-03 | `SignalPeptideLength` is the element length, not the in vivo cleavage site. | Predicted cleavage may differ by 0-2 residues. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Protein = signal + payload + MITD; signal first, MITD last. | [1][6] |
| INV-02 | Length = signal length + payload length + (MITD ? 55 : 0). | Concatenation |
| INV-03 | Spans are 1-based, inclusive, contiguous, disjoint. | Definition |
| INV-04 | Elements contain only the 20 standard amino acids. | Element table |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| epitopeString | string | required | Payload | non-empty, 20 standard residues, lower case accepted |
| signalPeptide | `SignalElement` | required | `Tpa`, `IgKappa` or `Sec` | not null |
| addMitd | bool | true | Append the MITD | |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| Protein | string | Fused protein |
| SignalPeptideLength | int | Element length |
| PayloadStart, PayloadEnd | int | 1-based inclusive |
| MitdStart, MitdEnd | int? | 1-based inclusive; null without MITD |

### 3.3 Preconditions and Validation

Null payload or signal: `ArgumentNullException`; empty payload or any character outside `ACDEFGHIKLMNPQRSTVWY` (including `*`, `X`, space): `ArgumentException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate and upper-case the payload.
2. Concatenate signal, payload and optionally MITD.
3. Report the spans.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Insert | O(n) | O(n) | n = construct length |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [MrnaSignal.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaSignal.cs)

- `MrnaSignal.Tpa`, `IgKappa`, `Sec`, `Mitd`, `SignalPeptides`, `Insert`

MCP tool: `mrna_signal_insert`.

### 5.2 Current Behavior

Elements are immutable records carrying their source citation.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Element sequences from UniProt [3], the Methods of [2] and IPD-IMGT/HLA [4]; leader-antigen-MITD order [1][6].

**Intentionally simplified:**

- Signal length is the annotated element length; **consequence:** no cleavage-site prediction (see `ProteinMotifFinder.PredictSignalPeptide`).

**Not implemented:**

- Nucleotide-level elements (no reachable published nucleotide sequence); **users should rely on:** the vector or construct source sequence.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Single-residue payload | Accepted; spans exact | Boundary |
| `addMitd = false` | MITD span null | Definition |
| pSecTag2 vector leader | 21 aa = Ig kappa 1..20 + D | [5] |

### 6.2 Limitations

Protein level only; the stop codon is the vector's; no check that the payload is itself free of signal-like segments.

## 7. Examples and Related Material

### 7.1 Worked Example

```csharp
var c = MrnaSignal.Insert("NLVPMVATVGILGFVFTL", MrnaSignal.Sec);
// 26 + 18 + 55 = 99 residues; payload 27..44, MITD 45..99
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [MrnaSignal_Insert_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaSignal_Insert_Tests.cs) covers INV-01 to INV-04
- Evidence: [MRNA-SIGNAL-001-Evidence.md](../../Evidence/MRNA-SIGNAL-001-Evidence.md)
- Related: [Mrna_Epitope_Linker_Library](Mrna_Epitope_Linker_Library.md)

## 8. References

1. Kreiter S et al. 2008. Increased antigen presentation efficiency by coupling antigens to MHC class I trafficking signals. J Immunol 180:309. https://doi.org/10.4049/jimmunol.180.1.309
2. Individualized mRNA vaccines (TNBC), Methods. 2026. Nature. https://doi.org/10.1038/s41586-025-10004-2
3. UniProtKB P00750, P01661, P10321, P01889. https://rest.uniprot.org/
4. IPD-IMGT/HLA hla_prot.fasta. https://github.com/ANHIG/IMGTHLA
5. pSecTag2/Hygro manual. Thermo Fisher. https://assets.thermofisher.com/TFS-Assets/LSG/manuals/psectag2hygro_man.pdf
6. Vormehr M et al. 2015. Mutanome engineered RNA immunotherapy: towards patient-centered cancer vaccines. J Immunol Res 2015:595363. https://doi.org/10.1155/2015/595363
