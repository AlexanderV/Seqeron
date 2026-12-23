# Common Motif Finding

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-COMMON-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Common Motif Finding scans a protein sequence against a curated library of well-known
functional motifs expressed as PROSITE-style patterns and reports every occurrence of
every pattern. It answers "which of the common functional signatures (N-glycosylation,
phosphorylation sites, P-loop, RGD, …) occur in this protein, and where?". The result is
specification-driven (exact pattern matching), not probabilistic: a window either satisfies
a PROSITE pattern or it does not [1][2].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Short functional motifs (active sites, post-translational-modification sites, binding
signatures) are catalogued in PROSITE as regular-expression-like patterns over the 20-letter
amino-acid alphabet [1]. A pattern is a sequence of positional elements; each element fixes
the residue(s) allowed at one sequence position [2].

### 2.2 Core Model

PROSITE pattern element syntax (verbatim from the ScanProsite documentation) [2]:

- A single IUPAC letter (e.g. `G`) — that residue only.
- `[..]` — an *allowed set*: any one of the listed residues (e.g. `[ST]` = Ser or Thr).
- `{..}` — an *excluded set*: any residue except those listed (e.g. `{P}` = any but Pro).
- `x` — any residue.
- `x(n)` — exactly `n` arbitrary residues (`x(2)` = `x-x`).
- `x(n,m)` — between `n` and `m` arbitrary residues.
- `-` separates consecutive elements.

The library holds 20 patterns. The 13 PROSITE entries equal the `ID`/`PA` lines of `prosite.dat` release 2026_04
(04-Nov-2026) [3]; the entries marked *skip* carry `SKIP-FLAG=TRUE` there (PROSITE: frequently matching patterns):

| Accession | Name | Pattern | PROSITE flag |
|-----------|------|---------|--------------|
| PS00001 | ASN_GLYCOSYLATION | `N-{P}-[ST]-{P}` | skip |
| PS00005 | PKC_PHOSPHO_SITE | `[ST]-x-[RK]` | skip |
| PS00006 | CK2_PHOSPHO_SITE | `[ST]-x(2)-[DE]` | skip |
| PS00004 | CAMP_PHOSPHO_SITE | `[RK](2)-x-[ST]` | skip |
| PS00007 | TYR_PHOSPHO_SITE_1 | `[RK]-x(2)-[DE]-x(3)-Y` | skip |
| PS60007 | TYR_PHOSPHO_SITE_2 | `[RK]-x(3)-[DE]-x(2)-Y` | skip |
| PS00008 | MYRISTYL | `G-{EDRKHPFYW}-x(2)-[STAGCN]-{P}` | skip |
| PS00009 | AMIDATION | `x-G-[RK]-[RK]` | skip |
| PS00016 | RGD | `R-G-D` | skip |
| PS00017 | ATP_GTP_A | `[AG]-x(4)-G-K-[ST]` | skip |
| PS00018 | EF_HAND_1 | `D-{W}-[DNS]-{ILVFYW}-[DENSTG]-[DNQGHRK]-{GP}-[LIVMC]-[DENQSTAGC]-x(2)-[DE]-[LIVMFYW]` | |
| PS00028 | ZINC_FINGER_C2H2_1 | `C-x(2,4)-C-x(3)-[LIVMFYWC]-x(8)-H-x(3,5)-H` | |
| PS00029 | LEUCINE_ZIPPER | `L-x(6)-L-x(6)-L-x(6)-L` | skip |

PS00007 and PS60007 are the two tyrosine kinase patterns of one PROSITE document (PDOC00007).

The other seven are published consensus sequences written in PROSITE syntax:

| Accession | Name | Pattern | Source |
|-----------|------|---------|--------|
| NLS1 | NLS_MONOPARTITE | `K-[KR]-x-[KR]` | K(K/R)X(K/R), Lys required at P1 [4]; proposed by Chelsky et al. 1989 [5] |
| NES1 | NES | `[LIVFM]-x(2,3)-[LIVFM]-x(2,3)-[LIVFM]-x-[LIVFM]` | Φ1-x(2,3)-Φ2-x(2,3)-Φ3-x-Φ4, Φ = L/V/I/F/M [6][7] |
| SIM1 | SUMO_INTERACTION | `[VIL]-x-[VIL]-[VIL]` | hydrophobic core Ψ-x-Ψ-Ψ [8] |
| SIM2 | SUMO_INTERACTION_INVERTED | `[VIL]-[VIL]-x-[VIL]` | inverted core Ψ-Ψ-x-Ψ, e.g. TTRAP (TDP2) `IVDV` [8] |
| WW1 | WW_BINDING | `P-P-x-Y` | core of XPPXY [9]; ELM LIG_WW_1 `PP.Y` |
| SH3_1 | SH3_BINDING_1 | `[RK]-x(2)-P-x(2)-P` | class I ligand +xxPxxP [10][11]; ELM LIG_SH3_1 `[RKY]..P..P` |
| SH3_2 | SH3_BINDING_2 | `P-x(2)-P-x-[RK]` | class II ligand PxxPx+ [10][11]; ELM LIG_SH3_2 `P..P.[KR]` |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Each reported match's substring equals the residues at its reported coordinates | The match is a literal window of the input scanned left to right [2] |
| INV-02 | `0 ≤ Start ≤ End < length` for every match | Matches are in-sequence hits [2] |
| INV-03 | Overlapping occurrences are all reported (unless one is fully contained in another) | PROSITE/ScanProsite default "overlaps, no includes" [2] |
| INV-04 | The scan is deterministic | Regex matching over a fixed pattern set is deterministic |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| proteinSequence | `string` | required | Protein sequence to scan | ASCII case-insensitive; `B`/`Z` match as in `ps_scan`, `X` only at `x` and `{..}` positions; other characters are ordinary non-matching symbols |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (each) `MotifMatch.Start` | `int` | 0-based, inclusive start of the matched window |
| `MotifMatch.End` | `int` | 0-based, inclusive end of the matched window |
| `MotifMatch.Sequence` | `string` | The matched residues |
| `MotifMatch.MotifName` | `string` | PROSITE entry name (e.g. `RGD`) |
| `MotifMatch.Pattern` | `string` | PROSITE accession (e.g. `PS00016`) |
| `MotifMatch.Score` / `EValue` | `double` | Information-content score / expected random count (defined under PROTMOTIF-PATTERN-001) |

### 3.3 Preconditions and Validation

Null or empty input yields an empty sequence (no exception). Coordinates are 0-based and
inclusive (repository convention; PROSITE itself reports 1-based [2]). Input is upper-cased
before matching (case-insensitive). Alphabet is protein single-letter codes; the patterns are
PROSITE-defined over the 20 standard amino acids [1]. A sequence `B` satisfies a position that accepts D or N,
a sequence `Z` one that accepts E or Q (`BGTA` is a PS00001 hit), as in `ps_scan` [2].

## 4. Algorithm

### 4.1 High-Level Steps

1. If the sequence is null/empty, return no matches.
2. Upper-case the sequence.
3. For each pattern in the `CommonMotifs` library, find every occurrence in the sequence.
4. Yield each occurrence with the originating pattern's name and accession.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The reference table is the `CommonMotifs` dictionary (PROSITE accession → pattern). Each entry
stores both the PROSITE pattern string and the equivalent .NET regex. Per-pattern matching
(including overlapping-occurrence discovery and the `B`/`Z` ambiguity codes) is delegated to the scan of
`FindMotifByProsite` (PROTMOTIF-PATTERN-001) [2].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindCommonMotifs` | O(p · n) | O(occurrences) | p = number of library patterns (constant), n = sequence length; each pattern is a bounded-width regex scan |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `ProteinMotifFinder.FindCommonMotifs(string)`: iterates `CommonMotifs.Values` and yields all matches per pattern.
- `ProteinMotifFinder.CommonMotifs`: the curated PROSITE-style pattern library.

### 5.2 Current Behavior

Returns matches grouped by pattern in dictionary-iteration order; within a pattern, matches
are in increasing start order. Matching is case-insensitive (input upper-cased). Overlapping
occurrences are reported by the shared scan loop. On 1205 human protein sequences (some with `B`/`Z`/`X`
substitutions) all 70 856 hits of the 20 patterns equal those of the original `ps_scan.pl` 1.91
(`tools/review/oracles/B14/common_motifs_ps_scan_oracle.pl`).

**Search-infrastructure decision (suffix tree):** the repository `SuffixTree`
(`FindAllOccurrences`/`CountOccurrences`) performs *exact substring* matching only and cannot
express PROSITE pattern elements — allowed sets `[ST]`, excluded sets `{P}`, wildcards `x`, or
variable gaps `x(n,m)`. Common-motif finding is therefore class-based pattern matching, not
literal substring search, so the suffix tree is **not used**; matching is delegated to the
PROSITE scan (`ScanProsite`, the engine of `FindMotifByProsite`). Using the suffix tree would require enumerating every literal
expansion of each pattern, which is exponential and incorrect for variable-length elements.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- PROSITE element semantics `[..]`, `{..}`, `x`, `x(n)`, `x(n,m)`, `-` [2].
- All 13 PROSITE entries, identical to `prosite.dat` 2026_04 [3]; the seven literature consensus sequences [4]-[11].
- Overlapping-occurrence reporting (PROSITE default) [2].

**Intentionally simplified:**

- Coordinates are reported 0-based inclusive rather than PROSITE's 1-based; **consequence:** positions are shifted by −1 versus a ScanProsite report, but matched residues and relative positions are identical [2].

**Not implemented:**

- The acidic stretch that flanks many SUMO-interacting cores [8]; SIM1 and SIM2 are the hydrophobic cores alone; **users should rely on:** `FindMotifByProsite` with the corresponding pattern.
- N-/C-terminal anchors (`<`/`>`) inside the curated library entries here (none of the bundled patterns are anchored); **users should rely on:** `FindMotifByProsite` / `ConvertPrositeToRegex` (PROTMOTIF-PROSITE-001) for arbitrary anchored PROSITE patterns.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | 0-based vs PROSITE 1-based coordinates | Assumption | Coordinate origin differs from ScanProsite output | accepted | Matched substring/relative positions unchanged; consistent with sibling units |
| 2 | `FindAllKnownMotifs` listed in Registry but absent in code | Deviation | Registry method-table naming only | accepted | Canonical method is `FindCommonMotifs`; no alias invented |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null / empty input | empty result | guard clause |
| Pro at a `{P}` position | no N-glycosylation match | PS00001 excluded set [3] |
| `RLIEDNEY` (SRC Tyr-419) | PS00007 and PS60007 hits at 0-7 | both patterns fit; `ps_scan` |
| two adjacent RGD sites | two matches reported | overlap/multi-occurrence reporting [2][6] |
| lowercase input | matched (case-insensitive) | input upper-cased |
| sequence with no motif | empty result | no window satisfies any pattern |

### 6.2 Limitations

The library is a fixed curated subset of PROSITE plus a few literature motifs; it is not the
full PROSITE database. Patterns are exact (no scoring profile / HMM); biologically these motifs
have high false-positive rates and PROSITE supplies skip-rules and profiles for some entries
that are not modelled here (the skip flags are listed in §2.2; hits are not filtered by them).
For all PROSITE patterns, with the skip flags, use `FindPrositeEntryMatches` on a downloaded `prosite.dat`. The NES consensus
finds about 65 % of known signals with about 12 % precision [7]. For arbitrary patterns use `FindMotifByProsite`.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
foreach (var m in ProteinMotifFinder.FindCommonMotifs("AARGDKK"))
    Console.WriteLine($"{m.MotifName} {m.Pattern} {m.Start}-{m.End} {m.Sequence}");
// RGD PS00016 2-4 RGD
```

**Numerical / biological walk-through:**

For `AAAANFTAAAA` and PS00001 `N-{P}-[ST]-{P}` (regex `N[^P][ST][^P]`): the only window that
satisfies all four elements is positions 4–7 = `N`,`F`(≠P),`T`(∈{S,T}),`A`(≠P) → match
`(Start=4, End=7, "NFTA")` [3].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_FindCommonMotifs_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_FindCommonMotifs_Tests.cs) — covers INV-01..INV-04
- Evidence: [PROTMOTIF-COMMON-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-COMMON-001-Evidence.md)
- Related algorithms: [PROSITE_Pattern_Matching](../ProteinMotif/PROSITE_Pattern_Matching.md)

## 8. References

1. Sigrist CJA, de Castro E, Cerutti L, et al. 2013. New and continuing developments at PROSITE. Nucleic Acids Research 41(D1):D344–D347. https://doi.org/10.1093/nar/gks1067
2. ExPASy. ScanProsite documentation — pattern syntax, overlap and coordinate reporting. https://prosite.expasy.org/scanprosite/scanprosite_doc.html (accessed 2026-06-14).
3. PROSITE, `prosite.dat` release 2026_04 (04-Nov-2026), entries as listed in §2.2 (opened 2026-12-22).
4. Lange A, Mills RE, Lange CJ, Stewart M, Devine SE, Corbett AH. 2007. Classical nuclear localization signals: definition, function, and interaction with importin α. J Biol Chem 282(8):5101–5105. PMC4502416 (opened).
5. Chelsky D, Ralph R, Jonak G. 1989. Sequence requirements for synthetic peptide-mediated translocation to the nucleus. Mol Cell Biol 9(6):2487–2492. PMC362321 (abstract opened; the consensus itself is quoted from [4]).
6. la Cour T, Kiemer L, Mølgaard A, Gupta R, Skriver K, Brunak S. 2004. Analysis and prediction of leucine-rich nuclear export signals. Protein Eng Des Sel 17(6):527–536 (not opened; consensus as restated in [7]).
7. Xu D, Marquis K, Pei J, et al. 2015. LocNES: a computational tool for locating classical NESs in CRM1 cargo proteins. Bioinformatics. PMC4410651 (opened).
8. Hecker CM, Rabiller M, Haglund K, Bayer P, Dikic I. 2006. Specification of SUMO1- and SUMO2-interacting motifs. J Biol Chem 281(23):16117–16127 (opened).
9. Chen HI, Sudol M. 1995. The WW domain of Yes-associated protein binds a proline-rich ligand that differs from the consensus established for Src homology 3-binding modules. PNAS 92(17):7819–7823. PMC41237 (abstract opened).
10. Mayer BJ. 2001. SH3 domains: complexity in moderation. J Cell Sci 114(7):1253–1263 (not opened; consensus as restated in [11]).
11. Musi V, Birdsall B, et al. New approaches to high-throughput structure characterization of SH3 complexes. Protein Science. PMC2242487 (opened). ELM patterns: http://elm.eu.org (LIG_SH3_1, LIG_SH3_2, LIG_WW_1; opened).
