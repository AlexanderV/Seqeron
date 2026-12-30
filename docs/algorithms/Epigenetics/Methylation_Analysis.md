# Methylation Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-METHYL-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Methylation analysis classifies each cytosine in a DNA sequence into its methylation sequence context — CpG, CHG, or CHH — and aggregates per-cytosine methylation measurements into a per-context profile [2][3]. Context classification is an exact, deterministic lookup over the cytosine and its one or two downstream bases [1][2]. The profile reports weighted methylation levels per context, defined as the ratio of methylated reads to total reads (Schultz et al. 2012) [4]. The implementation exposes a single-site context classifier, a whole-sequence site enumerator (top strand, optionally both strands), and two profile aggregators (ungated, and gated by the binomial test of Schultz et al. 2012 Box 1) in one analyzer class.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

In mammals DNA methylation occurs almost exclusively at CpG dinucleotides; in plant and stem-cell genomes methylation also occurs at non-CpG cytosines in the CHG and CHH contexts [3]. The three contexts are distinguished by the bases immediately 3' of the cytosine [2]. CpG and CHG are *symmetric* (the context recurs on the complementary strand), whereas CHH is *asymmetric* [2].

### 2.2 Core Model

For a cytosine at 0-based position *i* in a 5'→3' sequence, with downstream bases *b₁ = s[i+1]* and *b₂ = s[i+2]*:

- **CpG** ⟺ *b₁* = G [2][3].
- **CHG** ⟺ *b₁* ∈ H and *b₂* = G [1][2].
- **CHH** ⟺ *b₁* ∈ H and *b₂* ∈ H [2].

where **H = {A, C, T}** is the IUPAC ambiguity code for "not G" (Cornish-Bowden 1985) [1]. This is Bismark's `methylation_call` rule (v0.24.2: next base `G` → CpG; `N` → unknown; else third base `G` → CHG; `N` → unknown; else CHH) restricted to {A,C,G,T,N} genomes; `N` (and any other non-ACGT letter) leaves the context unclassified [2][5].

**Reverse strand.** The cytosine of the complementary strand is the forward `G`; its context is read 5'→3' on the reverse strand: with *u₁ = s[i−1]*, *u₂ = s[i−2]* and complement *c(·)* — CpG ⟺ *c(u₁)* = G (u₁ = C); CHG ⟺ *c(u₁)* ∈ H and *c(u₂)* = G (u₂ = C); CHH ⟺ both ∈ H. This is the `GA` branch of Bismark's `methylation_call` [5] and equals classifying the cytosine in the reverse complement.

The per-context **weighted methylation level** (Schultz et al. 2012) is [4]:

$$
\mathrm{WML}_{\text{context}} = \frac{\sum_{c}\ \text{methylated reads}(c)}{\sum_{c}\ \text{total reads}(c)}
= \frac{\sum_c \mathrm{level}(c)\cdot \mathrm{coverage}(c)}{\sum_c \mathrm{coverage}(c)}
$$

summed over all cytosines *c* of that context. The per-cytosine methylation level is `methylated reads / total reads` ∈ [0, 1] [4].

**Binomial gate (Schultz 2012 Figure 1 / Box 1; Lister 2009).** Schultz et al. define the site-specific level over sites called methylated by a binomial test against the background (bisulfite non-conversion + sequencing error) rate: Σ M<sub>i</sub>·m<sub>i</sub> / Σ n<sub>i</sub> with M<sub>i</sub> = 1 when site *i* passed the test and 0 otherwise — "the number of methylated reads at a site that failed to pass the binomial test should be set to zero", while the site stays in the calculation [4]. For a site with *m* methylated of *n* reads and background rate *p₀*: p = P(X ≥ m), X ~ Binomial(n, p₀); p-values are corrected per context class by Benjamini–Hochberg (q = min<sub>j≥i</sub> min(1, N·p₍j₎/j)) and a site passes when q ≤ FDR (Lister 2009: 1 %) [3][4][6].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | A cytosine is CpG ⟺ the next base is G | CpG definition [2][3] |
| INV-02 | CHG/CHH require the H position(s) ∈ {A,C,T}; a G is never H | IUPAC H excludes G [1] |
| INV-03 | Reported site positions are 0-based and index a cytosine | enumeration contract [2] |
| INV-04 | Each per-site methylation level ∈ [0,1] | definition of a read fraction [4] |
| INV-05 | Per-context profile level = Σ(level·coverage)/Σ(coverage); equals the mean of fractions only under equal coverage | weighted methylation level [4] |
| INV-06 | Classification is case-insensitive and deterministic | bases upper-cased before comparison |
| INV-07 | Reverse-strand context at *i* = forward context of the reverse complement at *L−1−i* | complementary-strand definition [2][5] |
| INV-08 | Gated level ≤ ungated level; both equal when every site passes | failing sites only lose methylated reads [4] |

### 2.5 Comparison with Related Methods

| Aspect | Weighted methylation level (this profile) | Unweighted mean of fractions |
|--------|-------------------------------------------|------------------------------|
| Coverage weighting | Yes (Σmeth/Σtotal) [4] | No |
| Effect of low-coverage outliers | Down-weighted | Equal weight, can dominate |
| Equal-coverage case | Identical to the mean | Identical to weighted |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| sequence | string | required | DNA sequence | case-insensitive; bases compared as {A,C,G,T}; 0-based |
| index | int | required | Position to classify (`GetMethylationContext`) | any int; out-of-range → null |
| includeReverseStrand / reverseStrand | bool | false | Scan / classify the complementary strand (`FindMethylationSites`, `GetMethylationContext`) | reverse-strand index = position of the opposite G |
| sites | IEnumerable\<MethylationSite\> | required | Measured sites (`GenerateMethylationProfile`) | each carries Type, Level∈[0,1], Coverage≥0 (else `ArgumentOutOfRangeException`) |
| nonConversionRate | double | – | Background rate enabling the binomial gate | [0,1] |
| fdr | double | 0.01 | BH cutoff of the binomial gate | (0,1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| GetMethylationContext | MethylationType? | CpG/CHG/CHH, or null when not a classifiable cytosine |
| FindMethylationSites | IEnumerable\<MethylationSite\> | one site per classifiable C: Position (0-based; forward coordinate of the opposite G for `ReverseStrand`), Type, Context string (5'→3' on the cytosine's strand), Level=0, Coverage=0, ReverseStrand |
| MethylationProfile | record struct | Global/CpG/CHG/CHH weighted levels, TotalCpGSites, MethylatedCpGSites, MethylationByPosition |

### 3.3 Preconditions and Validation

Null/empty sequence → empty enumeration (sites) or null (context). Index < 0 or ≥ length → null. A base that is not a cytosine, an incomplete downstream window, or a context base outside {A,C,G,T} → null/unclassified (the cytosine is skipped). Case is normalized to uppercase. Coordinates are 0-based. Sequence-only sites carry methylation level 0 and coverage 0 because no bisulfite read evidence is present; an empty site list yields an all-zero profile.

## 4. Algorithm

### 4.1 High-Level Steps

1. For a target cytosine, read the next base; if G → CpG.
2. Otherwise require the next base to be H (A/C/T); if not, unclassified.
3. Read the third base; if G → CHG, else if H → CHH, else unclassified.
4. `FindMethylationSites` applies steps 1–3 to every position, yielding one site per classifiable C.
5. `GenerateMethylationProfile` partitions sites by context and computes the weighted methylation level Σ(level·coverage)/Σ(coverage) per context, plus CpG counts.
6. With `nonConversionRate`: per context, binomial upper-tail p per testable site (≥1 methylated read, coverage ≥1; `StatisticsHelper.BinomialUpperTail`), Benjamini–Hochberg adjustment (`StatisticsHelper.BenjaminiHochbergAdjust`), level = Σ methylated reads of passing sites / Σ coverage of all sites.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

IUPAC ambiguity code **H = A, C, or T** (Cornish-Bowden 1985) [1]; the classifier rejects G in any H position. `GenerateMethylationProfileByLevel(sites, levelCutoff)` (the ungated profile) counts CpG sites with level ≥ the caller's `levelCutoff` (required, no default: no source defines a fractional cut-off; does not affect continuous levels); the binomial-gated overload replaces it by the number of CpG sites that pass the test. When total coverage of a context is 0 (sequence-only sites), the profile falls back to the unweighted mean of per-site levels so the sites are not dropped.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| GetMethylationContext | O(1) | O(1) | constant-base lookup |
| FindMethylationSites | O(n) | O(1) per yielded site | single linear scan |
| GenerateMethylationProfile | O(m) | O(m) | m = number of sites; partition + sums |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs)

- `EpigeneticsAnalyzer.GetMethylationContext(string, int[, bool reverseStrand])`: classifies one cytosine into CpG/CHG/CHH or null.
- `EpigeneticsAnalyzer.FindMethylationSites(string[, bool includeReverseStrand])`: enumerates all classifiable cytosine sites with context.
- `EpigeneticsAnalyzer.GenerateMethylationProfile(IEnumerable<MethylationSite>)`: per-context weighted methylation profile (Registry name: `CalculateMethylationProfile`).
- `EpigeneticsAnalyzer.GenerateMethylationProfile(IEnumerable<MethylationSite>, double nonConversionRate, double fdr = 0.01)`: the same profile with the Schultz 2012 Box 1 binomial gate.

### 5.2 Current Behavior

`FindMethylationSites` delegates classification to `GetMethylationContext`, guaranteeing the two entry points agree. Site `Context` strings are the up-to-3-base window upper-cased (reverse-strand sites: reverse-complemented, i.e. read on their own strand); terminal CpG yields a 2-base context. The complement uses the canonical `SequenceExtensions.ComplementAcgt`, case folding the canonical ASCII `ToUpperAscii`. Profile levels are weighted by coverage (Schultz 2012); the zero-coverage fallback path supports sequence-only sites. This unit does not involve substring search/occurrence enumeration, so the repository suffix tree is **not used** — classification is a constant-window lookup per position, for which a single O(n) scan is optimal.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- CpG/CHG/CHH classification with H = A/C/T (G excluded) [1][2][3], on both strands (Bismark `methylation_call` CT/GA branches, verified on 400 random sequences against the unmodified Perl subroutine) [5].
- Weighted methylation level Σ(meth)/Σ(total) per context [4]; with the binomial gate (BH per context, Σ M·m / Σ n) [3][4][6].
- 0-based cytosine-anchored site positions [2].

**Intentionally simplified (default overload only; the exact method is the binomial overload):**

(Kept with proof, review B15 R2-A16 / R3-B4: a bare site list carries no background non-conversion rate, so the Schultz 2012 binomial gate cannot be applied without the caller; the exact method is the `nonConversionRate` overload.)

- MethylatedCpGSites count of the ungated `GenerateMethylationProfileByLevel(sites, levelCutoff)`: the cut-off is the caller's required parameter (the former built-in 0.5 was unsourced and was removed, audit R5-A4 / F175); **consequence:** descriptive count, not a tested call. Use `GenerateMethylationProfile(sites, nonConversionRate)` for the binomial test of Schultz 2012 Box 1.
- The default weighted level counts every read of every site as methylated evidence in proportion to its level (all indicators M = 1); it is Schultz's formula without the gate.
- Sequence-only sites: methylation level/coverage default to 0; **consequence:** profiles built solely from `FindMethylationSites` (no reads) report level 0 until bisulfite data is supplied.

**Not implemented:**

- Nothing of this unit is missing. Read alignment is outside its scope (it is not a gap of the unit): it is not part of this unit (`FindMethylationSites` works on a reference sequence); it is provided by EPIGEN-BISULF-001 (`AlignBisulfiteReads` / `AlignBisulfiteReadPairs`, Bismark v0.24.2 with Bowtie 2, followed by `CalculateMethylationFromBisulfite` for read-derived levels, and the Bismark post-alignment stages `DeduplicateBismark`, `FilterNonConversion`, `ConvertBismarkToBedGraph`, `GenerateCytosineReport`; see [Bisulfite_Sequencing_Analysis](Bisulfite_Sequencing_Analysis.md)). `FindMethylationSites` itself reports each strand's cytosine separately; pairing the two strands of a symmetric CpG (and optionally CAG/CTG) into one unit and estimating the non-conversion rate from an unmethylated control are implemented in EPIGEN-BISULF-001 (`EpigeneticsAnalyzer.MergeStrands`, `EpigeneticsAnalyzer.EstimateNonConversionRate`; Bismark `coverage2cytosine --merge_CpG` and methylpy oracles, see [Bisulfite_Sequencing_Analysis](Bisulfite_Sequencing_Analysis.md)).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Profile method named `GenerateMethylationProfile` (Registry: `CalculateMethylationProfile`) | Deviation | naming only; same behavior | accepted | kept for API stability (used by MCP tools/prior tests) |
| 2 | Cut-off of the MethylatedCpGSites count (`GenerateMethylationProfileByLevel`) is a required caller parameter, no built-in default (F175) | Resolved | count field only | removed the unsourced 0.5 | the binomial overload implements Schultz (2012) Box 1 / Lister (2009) |
| 3 | methylpy 1.4.7 `benjamini_hochberg_correction_call_methylated_sites` divides by rank+1 (first test gets denominator 2; N=1, p=0.012 → "FDR 0.006") | External-tool defect | not reproduced | rejected | the implementation follows Benjamini & Hochberg (1995) / `scipy.stats.false_discovery_control` |
| 4 | Exact-boundary decisions q = FDR use 1e-12 relative slack | Numerical | none beyond ulp | accepted | scipy returns exactly 0.05 for P(X ≥ 1 \| n=1, p=0.05) where the saddle-point sum is a few ulp above |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Non-cytosine index | null | only cytosines have methylation context [2] |
| Terminal `CG` | CpG | CpG needs only two bases [2] |
| Terminal `C` + one H | null (CHG/CHH need a third base) | window incomplete [2] |
| G in H position (`CGG`) | CpG (next is G) | H excludes G [1] |
| Non-ACGT in context (`CNG`) | null | undetermined context [1] |
| Empty/null sequence | empty / null | validation contract |
| Empty site list | all-zero profile | validation contract |

### 6.2 Limitations

A cytosine whose context window is incomplete (end of sequence) or contains a non-ACGT base is unclassified (Bismark: unknown context `U`); other IUPAC letters are not expanded (Bismark maps them to N when preparing genomes). It reports each strand's cytosine separately (strand pairing: `MergeStrands`, EPIGEN-BISULF-001) and does not perform read alignment (EPIGEN-BISULF-001). `GlobalMethylation` aggregates every supplied site whatever its type (CpG, CHG, CHH, N6A, N4C). The binomial gate needs a background rate — caller-supplied or estimated from an unmethylated control with `EstimateNonConversionRate` (EPIGEN-BISULF-001, methylpy `calculate_non_conversion_rate`) — and reconstructs m = round(level·coverage). Methylation levels are only as meaningful as the coverage supplied; sequence-only input yields zero-level placeholder sites.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Classify a single cytosine and enumerate all sites.
var ctx = EpigeneticsAnalyzer.GetMethylationContext("CGACAGCAA", 3); // CHG (C,A,G)
var sites = EpigeneticsAnalyzer.FindMethylationSites("CGACAGCAA").ToList();
// CpG@0, CHG@3, CHH@6

var profile = EpigeneticsAnalyzer.GenerateMethylationProfile(new[]
{
    new EpigeneticsAnalyzer.MethylationSite(0, EpigeneticsAnalyzer.MethylationType.CpG, "CG", 0.8, 10),
    new EpigeneticsAnalyzer.MethylationSite(5, EpigeneticsAnalyzer.MethylationType.CpG, "CG", 0.2, 10),
});
// profile.CpGMethylation == (8 + 2) / (10 + 10) == 0.5  (weighted, Schultz 2012)
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_Methylation_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_Methylation_Tests.cs) — covers `INV-01`–`INV-06`
- Evidence: [EPIGEN-METHYL-001-Evidence.md](../../../docs/Evidence/EPIGEN-METHYL-001-Evidence.md)
- Oracles: `TestData/Epigenetics/bismark_context_oracle.tsv` (Bismark v0.24.2 `methylation_call`, Perl, 400 sequences, both strands); `TestData/Epigenetics/methylation_profile_binomial_oracle.tsv` (scipy `binom.sf` + `false_discovery_control`, 250 profiles).
- Related algorithms: [CpG_Site_Detection](./CpG_Site_Detection.md)

## 8. References

1. Cornish-Bowden A. 1985. Nomenclature for incompletely specified bases in nucleic acid sequences (IUPAC-IUB). Nucleic Acids Research 13(9):3021–3030. https://doi.org/10.1093/nar/13.9.3021
2. Krueger F, Andrews SR. 2011. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. Bioinformatics 27(11):1571–1572. https://doi.org/10.1093/bioinformatics/btr167
3. Lister R, Pelizzola M, Dowen RH, et al. 2009. Human DNA methylomes at base resolution show widespread epigenomic differences. Nature 462(7271):315–322. https://doi.org/10.1038/nature08514
4. Schultz MD, Schmitz RJ, Ecker JR. 2012. 'Leveling' the playing field for analyses of single-base resolution DNA methylomes. Trends in Genetics 28(12):583–585. https://doi.org/10.1016/j.tig.2012.10.012
5. Krueger F, Andrews SR. Bismark v0.24.2, `bismark` script, subroutine `methylation_call` (https://github.com/FelixKrueger/Bismark; opened via raw.githubusercontent.com).
6. Benjamini Y, Hochberg Y. 1995. Controlling the false discovery rate. J R Stat Soc B 57(1):289–300; Schultz 2012 full text (PMC3523709, Box 1 and Figure 1).

## MCP exposure

MCP: `get_methylation_context`; `methylation_profile` accepts control reads (`controlReference`, `controlReads`, `controlContexts`).
