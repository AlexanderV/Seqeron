# Average Nucleotide Identity (ANI)

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-ANI-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Average Nucleotide Identity (ANI) measures the relatedness of two prokaryotic genomes as the mean nucleotide
identity of their conserved genomic fragments [1]. About 95 % ANI corresponds to the 70 % DNA-DNA hybridization
(DDH) species boundary [1]; about 94 % was reported independently [2]. This library implements the BLASTN variant,
ANIb, as the reference tool pyani runs it [3].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

DDH fragments genomic DNA into pieces of about 1 kb and measures cross-hybridization. ANIb reproduces this in
silico by cutting one genome into 1020 nt fragments and searching each in the other genome with BLASTN [1].

### 2.2 Core Model

Query `Q` is cut into consecutive fragments `f_1 .. f_n` of length `L` = 1020 (pyani keeps the shorter trailing
remainder as a fragment) [3]. Each fragment is searched against reference `R` with
`blastn -task blastn -xdrop_gap_final 150 -dust no -evalue 1e-15 -max_target_seqs 1` [3]. For the reported match,
with `len` = alignment columns, `gaps` = gap columns, `nid` = identical columns:

```
fragment identity = nid / |f_i|            (pyani ani_pid = ani_alnids / qlen)
alignable fraction = (len - gaps) / |f_i|  (pyani ani_coverage)
match qualifies iff fragment identity > 0.30 and alignable fraction >= 0.70
ANI(Q, R) = mean over qualifying matches of nid / len   (pyani blast_pid)
```

The 30 % / 70 % cut-offs are Goris's "more than 30 % overall sequence identity (recalculated to an identity along
the entire sequence) over an alignable region of at least 70 % of their length" [1]. The recalculated identity is
the filter; the averaged value is the identity of the BLAST match (pyani `filtered["blast_pid"].mean()`, kept for
concordance with JSpecies) [3]. pyani filters coverage with `>`; this library uses Goris's "at least" (`>=`).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `0 <= ANI <= 1` | mean of identities in [0,1] |
| INV-02 | Identical genomes give ANI = 1 (when fragments are long enough to give a hit) | every fragment has an exact match |
| INV-03 | Only matches passing both cut-offs contribute | Goris clause [1] |
| INV-04 | Both strands of the reference are searched | BLASTN [3] |
| INV-05 | No qualifying match, empty or null input gives 0 | mean over the empty set is reported as 0 |

### 2.5 Comparison with Related Methods

| Aspect | ANIb (this) | OrthoANI [4] |
|--------|-------------|--------------|
| Fragment matching | best one-way BLASTN hit | reciprocal orthologous fragment pairs |
| Symmetry | direction dependent; symmetric as reciprocal mean | symmetric |

### 2.6 Reciprocal ANI

Goris also ran the reverse search "to provide reciprocal values" [1]. `CalculateReciprocalAni` returns
`(ANI(A->B) + ANI(B->A)) / 2`.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `querySequence` | `string` | required | Genome that is fragmented | IUPAC DNA/RNA, case-insensitive |
| `referenceSequence` | `string` | required | Genome searched (both strands) | same |
| `fragmentLength` | `int` | 1020 | Fragment length in nt [1] | > 0 |
| `minIdentity` | `double` | 0.30 | Cut-off on identity over the fragment [1] | [0,1] |
| `minAlignableFraction` | `double` | 0.70 | Cut-off on aligned fraction [1] | [0,1] |
| `gapped` | `bool` | true | false = ungapped BLASTN (`-ungapped`) | |

`CalculateAniForContigs(querySequences, referenceSequences, ...)` takes multi-record (draft) genomes: each query
record is fragmented on its own and all reference records form the database [3].

### 3.2 Output / Return Value

ANI as a `double` fraction in [0, 1]; 0 when no fragment has a qualifying match.

### 3.3 Preconditions and Validation

Null or empty input gives 0. `fragmentLength <= 0` throws `ArgumentOutOfRangeException`. U is read as T; a symbol
that is not an IUPAC code is read as N. Sequences too short to give a hit with E <= 1e-15 (a few dozen nt, or no
shared 11-mer) give 0.

## 4. Algorithm

### 4.1 High-Level Steps

1. Index the exact words of every reference record (suffix tree).
2. For each query fragment and both orientations: find exact 11-mer seeds; extend each seeded diagonal without gaps
   (X-drop 20 bits); from segments reaching the 27-bit gap trigger run a preliminary gapped X-drop extension
   (30 bits); keep alignments with E <= 1e-15.
3. Re-align each with traceback (X-drop 150 bits) from the BLAST start point; port of NCBI `ALIGN_EX` [5].
4. Take the best-scoring reference record; use its highest-scoring match passing both cut-offs.
5. Average the identities of those matches.

### 4.2 Constants

| Constant | Value | Source |
|----------|-------|--------|
| Fragment length, cut-offs | 1020 nt, 30 %, 70 % | [1] |
| E-value cut-off, final X-drop | 1e-15, 150 bits | pyani command line [3] |
| Word size, reward/penalty, gap costs | 11, +2/-3, 5 + 2k | BLAST+ `blastn` task |
| Ungapped X-drop, gap trigger, gapped X-drop | 20, 27, 30 bits | BLAST+ defaults [5] |
| IUPAC ambiguity score | rounded degeneracy average (N: -2) | `blast_stat.c` [5] |

### 4.3 Complexity

Seeding and ungapped extension are linear in the number of seeds times the fragment length; the X-drop DP visits a
band around each alignment. A 1 Mb pair takes about 12 s per direction on one core. Exact tandem repeats or
homopolymers produce many seeds per fragment and are much slower (20 kb homopolymer: about 15 s).

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.Ani.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Ani.cs)

- `ComparativeGenomics.CalculateANI`, `CalculateAniForContigs`, `CalculateReciprocalAni`.
- E-values come from `BlastStatistics`, scoring from `SequenceAligner.BlastDna`, the ungapped segment from the same
  helper as the ortholog significance test.

### 5.3 Conformance to Theory / Spec

**Cross-check (BLAST+ 2.12.0 with pyani's command line and filter):** 20 simulated genome pairs (substitutions 0-30 %,
indels, reverse complement, rearrangements, contigs, repeats, N runs, GC 30-70 %, unrelated): all 20 gapped and all 20
ungapped values equal to 4 decimals of a percentage, and every qualifying fragment (272 inspected) has the same
identities and columns. 120 further random pairs with injected tandem repeats, IUPAC codes and contigs: gapped 115
equal, 2 differ (largest 0.14 points); ungapped 119 equal, 1 differs by 0.59 points (IUPAC-rich input).
The engine is `ComparativeGenomics.Blastn.cs`, shared with [nucleotide reciprocal best hits](./Reciprocal_Best_Hits.md).

**Residual difference:** this is a port of the BLAST procedure, not NCBI's binary. BLAST's lookup table and byte-packed
preliminary pass are not reproduced, so in
repetitive or ambiguity-rich regions a different (higher- or lower-scoring) alignment can be reported.

**Not implemented:** ANIm (MUMmer), TETRA, OrthoANI [4], FastANI (Mashmap).

## 6. Edge Cases and Limitations

| Case | Expected Behavior |
|------|-------------------|
| Null / empty input | 0 |
| `fragmentLength <= 0` | `ArgumentOutOfRangeException` |
| Sequences of a few dozen nt or less | 0 (no significant hit) |
| Unrelated genomes | 0 |

ANIb is defined for related prokaryotic genomes; below about 70-75 % ANI few fragments align and the value is not
informative.

## 7. Examples and Related Material

```csharp
double ani = ComparativeGenomics.CalculateANI(genomeA, genomeB);              // ANIb, A fragmented
double both = ComparativeGenomics.CalculateReciprocalAni(genomeA, genomeB);   // mean of both directions
double draft = ComparativeGenomics.CalculateAniForContigs(contigsA, contigsB);
```

- Tests: [ComparativeGenomics_CalculateANI_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_CalculateANI_Tests.cs)
- Evidence: [COMPGEN-ANI-001-Evidence.md](../../../docs/Evidence/COMPGEN-ANI-001-Evidence.md)
- TestSpec: [COMPGEN-ANI-001.md](../../../tests/TestSpecs/COMPGEN-ANI-001.md)

## 8. References

1. Goris J, Konstantinidis KT, Klappenbach JA, Coenye T, Vandamme P, Tiedje JM. 2007. Int J Syst Evol Microbiol 57(1):81-91. https://doi.org/10.1099/ijs.0.64483-0
2. Konstantinidis KT, Tiedje JM. 2005. Proc Natl Acad Sci USA 102(7):2567-2572. https://doi.org/10.1073/pnas.0409727102
3. Pritchard L et al. pyani 0.2.12, `pyani/anib.py` (PyPI).
4. Lee I et al. 2016. OrthoANI. Int J Syst Evol Microbiol 66(2):1100-1103. https://doi.org/10.1099/ijsem.0.000760
5. NCBI BLAST+ source, `algo/blast/core/blast_gapalign.c`, `blast_stat.c` (github.com/ncbi/ncbi-cxx-toolkit-public).
