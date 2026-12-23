# Protein Pattern Matching Methods

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-PATTERN-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-22 |

## 1. Overview

This unit groups the pattern-matching primitives of `ProteinMotifFinder`: enumerate occurrences of a regular-expression motif in a protein sequence (`FindMotifByPattern`), translate a PROSITE PA-line pattern into an equivalent .NET regular expression (`ConvertPrositeToRegex`), run a PROSITE pattern end-to-end against a sequence (`FindMotifByProsite`), and detect a small built-in set of domain signatures (`FindDomains`). The matching is specification-driven (exact, deterministic): a position matches iff it satisfies the regular expression derived from the PROSITE grammar. Each reported match carries an information-content score in bits and the expected number of random occurrences. `ExpectedRandomMatches` gives the per-pattern statistic ScanProsite prints. Use it to locate short functional motifs (glycosylation sites, phosphorylation sites, P-loops, zinc fingers) by pattern rather than by alignment.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

PROSITE describes short, biologically significant protein motifs as *patterns* — regular expressions over the 20-residue IUPAC amino-acid alphabet [1][2]. A pattern is a sequence of position elements separated by `-`; each element constrains the residue allowed at that position. Detecting a motif means finding substrings that satisfy every position constraint in order.

### 2.2 Core Model

**PROSITE PA-line grammar → regular expression** [1]:

| PROSITE element | Meaning | Regex |
|-----------------|---------|-------|
| `A` (letter) | exactly that residue (IUPAC one-letter code) | `A` |
| `x` | any residue | `.` |
| `[ALT]` | one of the listed residues ("Ala or Leu or Thr") | `[ALT]` |
| `{AM}` | any residue except those listed | `[^AM]` |
| `-` | element separator | (dropped) |
| `x(3)` | exactly 3 of the preceding | `.{3}` |
| `x(2,4)` | 2 to 4 of the preceding | `.{2,4}` |
| `A(3)` | exactly 3 of residue A (fixed counts on a letter are valid) | `A{3}` |
| `<` | N-terminus anchor | `^` |
| `>` | C-terminus anchor | `$` |
| trailing `.` | terminates the pattern | (ends parsing) |

Ranges `(n,m)` are valid only on `x`; a range on a residue letter (`A(2,4)`) is not a valid PROSITE element [1]. The Kleene star `*` (`<{C}*>`, "sequences without Cys") is ScanProsite extended syntax, not used in PA lines; the converter supports it as the reference scanner `ps_scan.pl` does (`prositeToRegexp`: an element may be followed by `*`), emitting regex `*` (PROTMOTIF-PROSITE-001, 2026-09 review).

**Information-content score** [3]. For an aligned position, Schneider & Stephens define the sequence conservation Rseq = log2 N − Σ pₙ log2 pₙ (bits), where N is the number of distinct symbols. For a pattern position that admits k of the 20 protein residues with uniform probability, this reduces to log2(20) − log2(k) = log2(20/k) bits. A whole-pattern score is the sum over positions:

> Score = Σᵢ log2(20 / kᵢ)

A fixed residue (k=1) contributes log2(20) ≈ 4.3219 bits; a wildcard `x` (k=20) contributes 0 bits; max per protein site is log2(20) ≈ 4.32 bits [3].

The sum runs over the residues of the hit, along the alternation branch and repeat counts that actually matched.

**E-value.** The null model is that of EMOTIF [5] (and of the ScanProsite statistic [6]): residues are independent and follow the Swiss-Prot composition; "the specificity of a motif is the product of the probabilities in each position", a group of residues matching "with the sum of the probabilities of the individual amino acids" and a wild card with probability 1.

> E(hit) = (N − L + 1) · Πᵢ Σ_{a accepted at i} p(a)

N = sequence length, L = hit length. It is the expected number of random occurrences of the hit's element configuration (same gap lengths). A hit anchored by `<`/`>` has one possible position instead of N − L + 1. p(a) are HMMER's Swiss-Prot averages (`p7_AminoFrequencies`, shared with `Plan7ProfileHmm`).

**Expected random matches of a pattern** (`ExpectedRandomMatches(pattern, residues)`) sums E over every combination of gap lengths. ScanProsite prints this number for user patterns ("Approximate number of expected random matches [Ref: PMID 11535175] in ~ 100'000 sequences (50'000'000 residues)"):

| Pattern | ScanProsite | `ExpectedRandomMatches(…, 50 000 000)` | uniform 1/20 background |
|---|---|---|---|
| `S-[DSRHP]-C-A-W` | 13 | 11.5 | 78 |
| `C-x(4)-C-x(9,15)-[FL]-x(2)-[FL]-P-x(8,9)-W` | 1.9 | 1.64 | 44 |
| `C-S-x-H-F-x(10,27)-[VI]-P` | 5.1 | 5.18 | 28 |

The remaining difference is the Swiss-Prot release behind the composition, which ScanProsite does not state.

The length distribution is streamed one length at a time, so the time is linear in the longest possible match (≤ `residues`) times the number of elements for any repetition range; `*` needs constant memory, and a bounded repetition longer than `MaxExpectedMatchRepeat` (10⁸) that fits in the text raises `ArgumentOutOfRangeException`.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Null/empty sequence or pattern yields no matches and no exception. | Guard clauses return early. |
| INV-02 | `Sequence == sequence.Substring(Start, End−Start+1)` (uppercased); `End = Start + len − 1`. | Match is sliced from the captured group. |
| INV-03 | Score = Σ log2(20/kᵢ) over the matched positions. | IC per position, Schneider & Stephens (1990) [3]. |
| INV-04 | `ConvertPrositeToRegex` maps each PA-line atom to its regex deterministically. | Direct grammar translation [1]. |
| INV-05 | Matching is case-insensitive (ASCII, culture-invariant); positions are 0-based. | Sequence folded with `SequenceCase`; `IgnoreCase \| CultureInvariant` for raw regexes. |
| INV-06 | Unsupported metacharacters (`?`,`+`, …) raise `FormatException`; `*` after an element is the supported ScanProsite Kleene star. | Reject-don't-drop policy [1]; ps_scan `prositeToRegexp`. |
| INV-07 | E-value ≥ 0 and equals (N−L+1)·Π P (1·Π P when anchored). | Definition above [5]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| proteinSequence | string | required | Protein sequence | upper/lower-cased accepted; null/empty → empty result |
| regexPattern | string | required | .NET regex for the motif | null/empty → empty; invalid regex → empty |
| motifName | string | "Custom" | Label stored on each match | — |
| patternId | string | "" | Pattern identifier stored on each match | — |
| prositePattern | string | required (PROSITE entry points) | PROSITE pattern | PA-line grammar plus `*`; `?`/`+` and inverted ranges rejected |
| noOverlaps | bool | false | ps_scan `-v` | overloads |
| allowIncludes | bool | false | ps_scan `-i` | overloads |
| options | `PrositeScanOptions` | ps_scan defaults | `NonGreedy` (`-g`), `NoOverlaps` (`-v`), `AllowIncludes` (`-i`), `MaxUnknownResidues` (`-x`) | `FindMotifByProsite` overload |

### 3.2 Output / Return Value

`MotifMatch` record per occurrence: `Start` (0-based, inclusive), `End` (0-based, inclusive), `Sequence` (matched substring, uppercased), `MotifName`, `Pattern`, `Score` (bits), `EValue`. `FindDomains` returns `ProteinDomain` records (Name, Accession, Start, End, Score, Description).

### 3.3 Preconditions and Validation

Null/empty sequence or pattern → empty enumeration (no exception). Input is upper-cased; matching is case-insensitive. Coordinates are 0-based inclusive. An invalid .NET regex yields an empty enumeration. In a raw regex letters are literal: `B`, `Z` and `X` have no ambiguity meaning, unlike in a PROSITE pattern. A pattern that exceeds the 2 s backtracking budget is continued with the linear-time `NonBacktracking` engine; if it uses a construct that engine lacks, `RegexMatchTimeoutException` is thrown, so an unfinished scan is never reported as "no matches". An unsupported PROSITE construct (`?`, `+`) throws `FormatException` from `ConvertPrositeToRegex` (and thus from `FindMotifByProsite`).

## 4. Algorithm

### 4.1 High-Level Steps

1. (PROSITE entry points) `ConvertPrositeToRegex` scans the PA line left-to-right, emitting the regex token for each atom; a trailing `.` ends parsing.
2. `FindMotifByPattern` searches for the next match, reports it unless it lies inside the previous hit, and resumes one residue after its start (after its end with `noOverlaps`): the loop of ps_scan `scanPattern`.
3. Every residue atom of the regex is a named group, so each hit gives the accepted residue set of each matched position; Score and E-value are computed from these.
4. `FindDomains` runs a fixed set of signature regexes (e.g. P-loop `[AG].{4}GK[ST]`) through step 2–3 and wraps results as `ProteinDomain`.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The accepted-residue count kᵢ per position drives the score: fixed letter → 1; `[ABC]` → class size; `[^ABC]` → 20 − size; `.` → 20; any other regex class (`\w`, `[A-F]`, `[A-Z-[CP]]`) by testing the 20 residues; a back-reference → 1. An atom contributes once per residue it matched. PROSITE `B` accepts N, D (k = 2), `Z` Q, E. Alphabet size 20 per the 20 standard amino acids [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindMotifByPattern | O(n·m) | O(n) | n = sequence length, m = pattern cost; lookahead scan over all starts |
| ConvertPrositeToRegex | O(p) | O(p) | p = pattern length, single left-to-right pass |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `ProteinMotifFinder.FindMotifByPattern(...)`: enumerate regex motif occurrences with IC score + E-value.
- `ProteinMotifFinder.ConvertPrositeToRegex(...)`: PROSITE PA-line → .NET regex.
- `ProteinMotifFinder.FindMotifByProsite(...)`: convert then match (delegate); overload with `PrositeScanOptions`.
- `ProteinMotifFinder.ExpectedRandomMatches(...)`: ScanProsite's expected random matches of a pattern.
- `ProteinMotifFinder.FindDomains(...)`: run built-in signature patterns (delegate).

### 5.2 Current Behavior

Matching uses .NET `Regex`, restarted after each hit to recover overlapping occurrences. **Suffix tree was evaluated and not used:** the repository `SuffixTree` performs exact-substring search only; it cannot evaluate the character classes, negated classes, quantifiers, and anchors that PROSITE patterns require, so it does not fit this regex-based matcher. Unsupported PROSITE constructs (`?`, `+`) are rejected with `FormatException` rather than silently dropped.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Full PA-line atom translation (`x`, `[..]`, `{..}`, `x(n)`, `x(n,m)`, `A(n)`, `<`, `>`, trailing `.`) per the PROSITE syntax [1].
- Information-content score Σ log2(20/kᵢ) per Schneider & Stephens (1990) [3].

- A terminus inside a bracket, as `ps_scan` treats it: the residues are tried first (`[<A]-x-C` on `ACC` gives 1-3), and because the scan resumes on the cut sequence `<` is satisfied again at the resume position, inside the protein (`[<A]-C` on `CCC` gives 1-1, 2-2, 3-3; 1-based, `ps_scan.pl -p`). This is a property of the tool: the PROSITE syntax defines `<` as the N-terminus. No entry of release 2026_04 uses the form, and a pattern starting with `<` matches at the N-terminus only. Raw regular expressions (`FindMotifByPattern`) keep the .NET meaning of `^`.
- E-value and `ExpectedRandomMatches` under the i.i.d. Swiss-Prot composition [5][6].
- All pattern options of `ps_scan` (`-g`, `-v`, `-i`, `-x`), identical to `ps_scan.pl` 1.91 in 80 640 of 80 640 option/sequence/pattern combinations (96 283 hits; `tools/review/oracles/B14/pattern_options_ps_scan_oracle.pl`).

**Deliberate differences from `ps_scan.pl`:**

- Database entries scanned without `-x`: ps_scan lets a greedy element run over X and then discards the hit, which can lose a hit that `-x 0` finds. The default here is `-x 0`, also what ps_scan uses for `-p` patterns.

**Not implemented in these methods:**

- PROSITE generalized *profiles* (weight matrices) [2]; **users should rely on:** `FindPrositeProfileMatches` ([PROSITE_Pattern_Matching](./PROSITE_Pattern_Matching.md) §4.5).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Overlapping hits are listed, included hits are not | ps_scan default | — | sourced | README of ps_scan; `scanPattern` |
| 2 | Swiss-Prot composition taken from HMMER | Assumption | ≤ 15 % from the values ScanProsite printed | accepted | ScanProsite does not state its release |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null/empty sequence or pattern | empty enumeration | INV-01 |
| Invalid .NET regex | empty enumeration | guarded `try/catch` |
| Unsupported PROSITE `?`/`+` | `FormatException` | INV-06, reject-don't-drop [1] |
| Kleene star `<{C}*>` | `^[^C]*$` | ps_scan `prositeToRegexp` |
| Overlapping matches | listed, except hits inside the previous hit | ps_scan `scanPattern` |
| Catastrophic backtracking | same hits, found by the linear-time engine | §3.3 |
| Mixed/lower case input | same matches as upper case | INV-05 |

### 6.2 Limitations

These methods match patterns only. Position-specific scoring is provided by `FindPrositeProfileMatches` (PROSITE generalized profiles, [PROSITE_Pattern_Matching](./PROSITE_Pattern_Matching.md) §4.5) and `FindDomainsByHmm` (profile HMMs, [Profile_HMM_Domain_Detection](./Profile_HMM_Domain_Detection.md)). `FindDomains` checks a small fixed signature set, not the full Pfam/PROSITE catalogue.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// PS00016 cell-attachment RGD: literal pattern, one match at 0-based position 3.
var m = ProteinMotifFinder.FindMotifByPattern("AAARGDAAA", "RGD", "RGD", "PS00016").Single();
// m.Start == 3, m.End == 5, m.Sequence == "RGD"
// m.Score == 3 * log2(20) == 12.965784284662089 bits  (3 fixed residues)
// m.EValue == 7 * p(R) * p(G) * p(D) == 0.0014087721894529
```

**Numerical walk-through:** RGD has three fixed positions, each allowing k=1 of 20 residues → IC = 3 × log2(20/1) = 3 × 4.321928094887363 = 12.965784284662089 bits. For `[ST].[RK]`, k = 2, 20, 2 → IC = log2(10) + 0 + log2(10) = 6.643856189774724 bits.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_FindMotifByPattern_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_FindMotifByPattern_Tests.cs) — covers `INV-01`..`INV-07`
- Evidence: [PROTMOTIF-PATTERN-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-PATTERN-001-Evidence.md)
- Related algorithms: [PROSITE_Pattern_Matching](./PROSITE_Pattern_Matching.md), [Domain_Prediction](./Domain_Prediction.md), [Motif_Search](./Motif_Search.md)

## 8. References

1. ExPASy / PROSITE. PROSITE pattern syntax (ScanProsite documentation). https://prosite.expasy.org/scanprosite/scanprosite_doc.html (accessed 2026-06-14)
2. de Castro E, Sigrist CJA, Gattiker A, Bulliard V, Langendijk-Genevaux PS, Gasteiger E, Bairoch A, Hulo N. 2006. ScanProsite: detection of PROSITE signature matches and ProRule-associated functional and structural residues in proteins. Nucleic Acids Research 34(Web Server):W362–W365. https://doi.org/10.1093/nar/gkl124
3. Schneider TD, Stephens RM. 1990. Sequence logos: a new way to display consensus sequences. Nucleic Acids Research 18(20):6097–6100. https://doi.org/10.1093/nar/18.20.6097
4. PROSITE entries PS00001, PS00005, PS00016, PS00017, PS00029. https://prosite.expasy.org/PS00001 (accessed 2026-06-14)
5. Nevill-Manning CG, Wu TD, Brutlag DL. 1998. Highly specific protein sequence motifs for genome analysis. PNAS 95(11):5865–5871. https://pmc.ncbi.nlm.nih.gov/articles/PMC34488 (opened 2026-12-22)
6. ScanProsite result pages with the "expected random matches" line, which cites Nicodème P. 2001, Fast approximate motif statistics, J Comput Biol 8:235–248 (PMID 11535175; not opened): https://kodomo.fbb.msu.ru/~maslovake/term4/pr10/ScanProsite.html (opened 2026-12-22), https://web-genobioinfo.toulouse.inrae.fr/~mathe/L3/TP5/ScanProsite.htm (search excerpt).
7. `ps_scan.pl` 1.91: https://raw.githubusercontent.com/ebi-pf-team/interproscan/master/core/jms-implementation/support-mini-x86-32/bin/prosite/ps_scan.pl
