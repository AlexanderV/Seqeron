# mrna_construct_assemble

Assemble a three-epitope construct with a tPA signal peptide and the BNT162b2 UTRs (research-grade, alpha, not for clinical or diagnostic use).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_construct_assemble` |
| **Method ID** | `MrnaConstructAssembler.Assemble` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Assembles the complete mRNA of a polyepitope (string-of-beads) construct: cap analogue + leader + 5'UTR + [signal peptide] + epitope string joined by linkers [+ MITD] + stop codon(s) + 3'UTR + poly(A) tail (rules R1-R13 of MRNA-ASSEMBLE-001; BNT162b2 element table of WHO INN 11889 reproduced exactly, Nature 2026 Methods architecture, Schubert & Kohlbacher 2016 junctions). The assembler only composes the validated units: linker/signal/MITD protein, codons (CodonOptimizer with the forbidden sites designed away, joint codon/structure design, or a supplied CDS validated against the plan and never repaired), the leader nucleotide required by the cap initiator, the T7 IVT template with a unique scarless type IIS linearisation site, round-trip translation check (ATG start, no stop before the terminal stop run, protein equal to the plan), restriction-site screen of the transcript (a site in a fixed element or supplied CDS is an Error issue naming element and 0-based position), uORF/Kozak analysis, GC window report (Warning only), junction neo-epitope windows (report only), cap/tail/linearisation reports and the innate-immune-sensing profile with the modified-nucleoside fraction. The epitope order is an input (never reordered). No immunogenicity, cleavage or expression prediction. Large outputs: the full transcript, template and CDS are returned inline. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaConstructAssembler.cs#L163](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs#L163)
- Algorithm doc: [Mrna_Construct_Assembly](../../../algorithms/MolTools/Mrna_Construct_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `epitopes` | string[] | Yes | Planned epitopes in construct order (non-empty, the 20 standard amino acids; lower case accepted). |
| `linkers` | string[] | No | One linker per junction (N-1 entries); 'None' or '' = no spacer. Omit to use uniform_linker (default (GGGGS)2 = GGGGSGGGGS). |
| `uniform_linker` | string | No | The same linker at every junction ('None' or '' = no spacer). Omit when linkers is given. Default GGGGSGGGGS. |
| `signal_peptide` | string | No | Signal peptide in front of the epitopes: none | tPA | IgKappa | SEC (default none; a start Met is then added when the first epitope does not start with M). |
| `add_mitd` | bool | No | Append the MHC class I trafficking domain (MITD) behind the epitopes (default true). |
| `five_prime_utr` | string | No | 5'UTR library id (e.g. BNT162b2_5UTR, mRNA-1273_5UTR, HBA1_5UTR; default BNT162b2_5UTR). Mutually exclusive with five_prime_utr_sequence. |
| `five_prime_utr_sequence` | string | No | Custom 5'UTR sequence (A/C/G/T/U). Mutually exclusive with five_prime_utr. |
| `three_prime_utr` | string | No | 3'UTR library id (e.g. BNT162b2_3UTR, HBA1_3UTR; default BNT162b2_3UTR). Mutually exclusive with three_prime_utr_sequence. |
| `three_prime_utr_sequence` | string | No | Custom 3'UTR sequence (A/C/G/T/U). Mutually exclusive with three_prime_utr. |
| `cap` | string | No | Cap analogue: none | arca | cleancap_ag | cleancap_ag_3ome | bnt162b2 | trinucleotide (default bnt162b2, initiator AG). Fixes the leader nucleotide(s) in front of the 5'UTR. |
| `first_nucleotide` | string | No | First nucleotide N (A, C, G, T/U) of a trinucleotide m7GpppN(m)pG; required when cap = trinucleotide. |
| `with_2ome` | bool | No | Trinucleotide with a 2'-O-methylated first nucleotide (Cap1; default true). |
| `poly_a_tail` | string | No | Poly(A) tail in RNA/DNA spelling (default the BNT162b2 tail A30-GCAUAUGACU-A70, 110 nt). |
| `stop_codons` | string[] | No | Terminal stop codons, each TAA, TAG or TGA (default ["TGA"]; BNT162b2 uses ["TGA","TGA"]). |
| `codon_mode` | string | No | Source of the codons: optimizer (default) | joint_structure (LinearDesign class, coding region at most 4000 nt) | supplied. |
| `supplied_cds` | string | No | Coding sequence WITHOUT stop codons for codon_mode = supplied; it must start with ATG and translate to the planned protein exactly. |
| `target_organism` | string | No | Host codon usage of the designed modes: EColiK12 | Yeast | Human (default Human). |
| `joint_lambda` | double | No | Weight lambda of the codon-adaptation term of codon_mode = joint_structure (default 0). |
| `forbidden_enzymes` | string[] | No | Cloning enzymes whose recognition sites must not occur in the transcript (REBASE names, e.g. EcoRI, BsaI). |
| `linearization_enzyme` | string | No | Linearisation enzyme of the IVT template (default BspQI; a unique site after the poly(A) is placed so that the run-off ends at the tail). |
| `linearization_spacer` | string | No | Preferred spacer between the poly(A) and the reverse linearisation site (default C; non-A). |
| `modified_uridine_fraction` | double | No | Fraction f in [0, 1] of modified nucleosides, recorded and passed to the immunostimulation profile (default 0). |
| `modified_nucleoside` | string | No | Modified nucleoside whose positions are listed: none | Pseudouridine | N1MethylPseudouridine | FiveMethylcytidine | FiveMethoxyuridine (default none). |
| `junction_k` | int[] | No | k of the junction neo-epitope windows (each >= 1; default [9]). |
| `gc_window` | int | No | GC window in nucleotides (default 50). |
| `gc_min` | double | No | Lower GC bound of every window (default 0.30). |
| `gc_max` | double | No | Upper GC bound of every window (default 0.70). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `plannedProtein` | string | Signal + epitopes + linkers + MITD (start Met added when needed). |
| `usedOrder` | array | Epitope order used (permutation of 0..N-1). |
| `epitopeSpans` | array | 0-based end-exclusive epitope spans in the planned protein. |
| `linkerSpans` | array | Linker spans in the planned protein. |
| `startMethionineAdded` | boolean | True when a start Met was prepended. |
| `cds` | string | Coding sequence with the terminal stop run (DNA). |
| `leader` | string | Leader nucleotide(s) required by the cap initiator. |
| `transcriptRna` | string | leader + 5'UTR + CDS + 3'UTR + poly(A), RNA. |
| `transcriptDna` | string | The same transcript, DNA alphabet. |
| `layout` | object | Nucleotide spans of every element in the transcript. |
| `template` | string | T7 core + transcript + spacer + reverse-complemented linearisation site. |
| `polyAEndInTemplate` | integer | Template index just past the poly(A) tail. |
| `roundTrip` | object | Round-trip translation report. |
| `cap` | object | Cap and start compatibility. |
| `tail` | object | Poly(A) analysis. |
| `linearization` | object | Linearisation assessment of the template. |
| `fivePrimeUtr` | object | 5'UTR analysis (Kozak, upstream AUGs, structure). |
| `immunostim` | object | Immunostimulation profile of the transcript. |
| `gc` | object | GC report of the CDS. |
| `junctions` | array | Junction k-mers (protein coordinates). |
| `modifiedUridineFraction` | number | Requested modified fraction. |
| `modifications` | array | Positions of the modified nucleoside. |
| `sites` | array | Restriction sites of the screened enzymes with element and 0-based position. |
| `issues` | array | Error and Warning issues. |
| `isValid` | boolean | True when no issue has severity Error. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Epitopes cannot be null or empty. |
| 1002 | Linker count must be N-1, or provide at most one of linkers / uniform_linker. |
| 1003 | Unknown cap, signal peptide, UTR element, codon mode, nucleoside or enzyme. |
| 1004 | A supplied CDS must start with ATG, contain no stop codons and translate to the planned protein. |
| 1005 | Modified fraction outside [0, 1] or junction k below 1. |

## Examples

### Example 1

**User Prompt:**
> Assemble a three-epitope construct with a tPA signal peptide and the BNT162b2 UTRs.

**Expected Tool Call:**
```json
{"tool": "mrna_construct_assemble", "arguments": {"epitopes": ["KLLEEVLLL", "ALADGVQKV", "SVASTTTGV"], "linkers": ["HDH", "HH"], "signal_peptide": "tPA"}}
```

**Response (abridged):**
```json
{"plannedProtein": "MDAMKRGLCCVLLLCGAVFVSPKLLEEVLLLHDHALADGVQKVHHSVASTTTGVIVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA (109 residues)", "leader": "A", "cds": "330 nt", "template": "813 nt", "roundTrip": {"matches": true}, "isValid": true}
```

## Performance

- **Time Complexity:** dominated by the dsRNA fold of the immunostimulation profile (cubic in the transcript length); a 4283 nt transcript takes minutes

## See Also

- [mrna_construct_verify_round_trip](mrna_construct_verify_round_trip.md)
- [mrna_construct_junction_screen](mrna_construct_junction_screen.md)
- [mrna_construct_gc_report](mrna_construct_gc_report.md)
