# Evidence Artifact: PROTMOTIF-PATTERN-001

**Test Unit ID:** PROTMOTIF-PATTERN-001
**Algorithm:** Protein Pattern Matching Methods (FindMotifByPattern, FindMotifByProsite, ConvertPrositeToRegex, FindDomains)
**Date Collected:** 2026-06-14

---

## Online Sources

### PROSITE Pattern Syntax (ScanProsite documentation / PROSITE User Manual §IV.E)

**URL:** https://prosite.expasy.org/scanprosite/scanprosite_doc.html
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 2 (official database specification)

**Key Extracted Points:**

1. **Amino acid codes:** "The standard IUPAC one letter code for the amino acids is used in PROSITE."
2. **Wildcard:** "The symbol 'x' is used for a position where any amino acid is accepted."
3. **Ambiguous positions (character class):** "[ALT] stands for Ala or Leu or Thr." → maps to regex `[ALT]`.
4. **Excluded positions (negated class):** "{AM} stands for all any amino acid except Ala and Met." → maps to regex `[^AM]`.
5. **Separation:** "Each element in a pattern is separated from its neighbor by a '-'." → separator is dropped in the regex.
6. **Exact repetition:** "x(3) corresponds to x-x-x" and "A(3) corresponds to A-A-A." → maps to `.{3}` / `A{3}`.
7. **Range repetition:** "x(2,4) corresponds to x-x or x-x-x or x-x-x-x." → maps to `.{2,4}`.
8. **Range restriction:** "Ranges can only be used with 'x', for instance 'A(2,4)' is not a valid pattern element." (fixed counts on a residue letter such as `A(3)` are still valid).
9. **Terminal anchors:** "When a pattern is restricted to either the N- or C-terminal of a sequence, that pattern respectively starts with a '<' symbol or ends with a '>' symbol." → `<` maps to `^`, `>` maps to `$`.
10. **Extended ScanProsite query metacharacter:** negative search uses `<{C}*>` (the `*` Kleene star is ScanProsite extended syntax, not used in PA lines; the reference scanner ps_scan.pl `prositeToRegexp` accepts it after any element — supported since the 2026-09 PROTMOTIF-PROSITE-001 review).

### PROSITE Entry PS00001 (worked example)

**URL:** https://prosite.expasy.org/PS00001
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 5 (curated database entry, with primary references)

**Key Extracted Points:**

1. **Accession/Name/Description:** PS00001, "ASN_GLYCOSYLATION", "N-glycosylation site."
2. **Pattern (PA line):** `N-{P}-[ST]-{P}.` → regex `N[^P][ST][^P]`.

### PROSITE Entry PS00005 (worked example)

**URL:** https://prosite.expasy.org/PS00005
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 5

1. **Accession/Name/Description:** PS00005, "PKC_PHOSPHO_SITE", "Protein kinase C phosphorylation site."
2. **Pattern:** `[ST]-x-[RK]` → regex `[ST].[RK]`.

### PROSITE Entry PS00016 (worked example)

**URL:** https://prosite.expasy.org/PS00016
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 5

1. **Accession/Name/Description:** PS00016, "RGD", "Cell attachment sequence."
2. **Pattern:** `R-G-D.` → regex `RGD` (period terminates the pattern).

### PROSITE Entry PS00017 (worked example)

**URL:** https://prosite.expasy.org/PS00017
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 5

1. **Accession/Name/Description:** PS00017, "ATP_GTP_A", "ATP/GTP-binding site motif A (P-loop)."
2. **Pattern:** `[AG]-x(4)-G-K-[ST]` → regex `[AG].{4}GK[ST]`.

### PROSITE Entry PS00029 (worked example)

**URL:** https://prosite.expasy.org/PS00029
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 5

1. **Accession/Name/Description:** PS00029, "LEUCINE_ZIPPER", "Leucine zipper pattern."
2. **Pattern:** `L-x(6)-L-x(6)-L-x(6)-L` → regex `L.{6}L.{6}L.{6}L`.

### De Castro et al. (2006) — ScanProsite

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC1538847/
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Citation:** de Castro E, Sigrist CJA, Gattiker A, Bulliard V, Langendijk-Genevaux PS, Gasteiger E, Bairoch A, Hulo N. "ScanProsite: detection of PROSITE signature matches and ProRule-associated functional and structural residues in proteins." Nucleic Acids Research. 2006 Jul 14;34(Web Server issue):W362–W365. DOI: 10.1093/nar/gkl124. PMID: 16845026.
2. **Signature kinds:** PROSITE signatures are "patterns (regular expressions), used for short motif detection, or generalized profiles (weight matrices)." (confirms patterns are realized as regular expressions).

### Schneider & Stephens (1990) — Sequence logos / information content

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC332411/ (citation + abstract) and WebSearch result block summarizing the Rsequence formula
**Accessed:** 2026-06-14 (fetched via WebFetch + WebSearch)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Citation:** Schneider TD, Stephens RM. "Sequence logos: a new way to display consensus sequences." Nucleic Acids Res. 1990 Oct 25;18(20):6097–6100. DOI: 10.1093/nar/18.20.6097. PMID: 2172928.
2. **Per-position information content (Rsequence):** Rseq = Smax − Sobs = log2 N − Σ pn log2 pn, where N is the number of distinct symbols and pn is the observed frequency of symbol n. Information is "measured in bits."
3. **Maxima:** "The maximum sequence conservation per site is log2 4 = 2 bits for DNA/RNA and log2 20 ≈ 4.32 bits for proteins." For a position that allows k of the 20 protein residues with uniform probability, IC = log2(20) − log2(k) = log2(20/k) bits.

### Nevill-Manning, Wu & Brutlag (1998) — EMOTIF

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC34488
**Accessed:** 2026-12-22 (full text opened)
**Authority rank:** 1

1. "We define specificity as the probability that a random sequence would match the motif. To calculate this, we assume that the distribution of amino acids in each position of a random sequence is independent and identically distributed. We use the observed distribution of amino acids in the SWISS-PROT database as an estimate for this distribution. The specificity of a motif then is simply the product of the probabilities in each position. A wild-card character matches with probability 1.0 […] A group of amino acids matches with the sum of the probabilities of the individual amino acids."

### ScanProsite — expected random matches

**URL:** https://kodomo.fbb.msu.ru/~maslovake/term4/pr10/ScanProsite.html (saved ScanProsite result, opened 2026-12-22); https://web-genobioinfo.toulouse.inrae.fr/~mathe/L3/TP5/ScanProsite.htm (search excerpt only, the host reset the connection)

1. "Approximate number of expected random matches [Ref: PMID 11535175] in ~ 100'000 sequences (50'000'000 residues): 13" for `S-[DSRHP]-C-A-W`.
2. Same line: 1.9 for `C-x(4)-C-x(9,15)-[FL]-x(2)-[FL]-P-x(8,9)-W`; 5.1 for `C-S-x-H-F-x(10,27)-[VI]-P`.
3. The i.i.d. model with HMMER's Swiss-Prot averages gives 11.5, 1.64, 5.18 (summing over all gap lengths); a uniform background gives 78, 44, 28. The Swiss-Prot composition is therefore the one ScanProsite uses, from another release. The cited paper (PMID 11535175) was not opened.

### ps_scan.pl 1.91 and README

**URL:** raw.githubusercontent.com/ebi-pf-team/interproscan (…/support-mini-x86-32/bin/prosite/ps_scan.pl); raw.githubusercontent.com/anuragkh/succinctx/master/scanprosite/ps_scan/README
**Accessed:** 2026-12-22

1. Greedy example: 'The sequence "ABCDC" and the pattern "A-x(1,3)-C" will produce the match "ABCDC" with a greedy engine, and the match "ABC" with a non-greedy one.'
2. `-x`: "maximum number of accepted matches of X's in sequence (default=0)" in 1.91 (an older README says 1). Patterns given with `-p` are always converted without X.
3. `scanPattern` run on 120 random sequences × 16 patterns × 32 option sets: 61 440 combinations, 58 127 hits, all identical to `FindMotifByProsite`.

---

## Documented Corner Cases and Failure Modes

### From PROSITE Pattern Syntax (scanprosite_doc.html)

1. **Period terminator:** A PROSITE PA line ends with a period `.`; characters after the period are not part of the pattern.
2. **Ranges only on `x`:** `x(2,4)` is valid; a range on a residue letter such as `A(2,4)` is *not* a valid PROSITE pattern element (fixed counts like `A(3)` remain valid).
3. **Unsupported ScanProsite query metacharacters:** the `*` Kleene star (`<{C}*>`) belongs to the ScanProsite *query* extension, not the standard PA-line grammar; a converter must not treat it as a residue; ps_scan.pl translates it to regex `*` (e.g. `<{C}*>` → `^[^C]*$`), which is what the converter now does.

### From Schneider & Stephens (1990)

1. **Single-residue position contributes maximum IC:** a fixed letter (k=1) contributes log2(20/1) = log2(20) ≈ 4.32 bits; a wildcard `x` (k=20) contributes log2(20/20) = 0 bits.

---

## Test Datasets

### Dataset: PS00016 RGD (literal pattern conversion + match)

**Source:** PROSITE PS00016, https://prosite.expasy.org/PS00016

| Parameter | Value |
|-----------|-------|
| PROSITE pattern | `R-G-D` |
| Expected regex | `RGD` |
| Test sequence | `AAARGDAAA` |
| Expected match start (0-based) | 3 |
| Expected matched substring | `RGD` |
| IC score (3 fixed residues) | 3 × log2(20) ≈ 12.965784284662087 bits |

### Dataset: PS00001 N-glycosylation (exclusion + class conversion + match)

**Source:** PROSITE PS00001, https://prosite.expasy.org/PS00001

| Parameter | Value |
|-----------|-------|
| PROSITE pattern | `N-{P}-[ST]-{P}` |
| Expected regex | `N[^P][ST][^P]` |
| Test sequence | `AANASAAANGTAAAA` |
| Expected match starts (0-based) | 2, 8 |
| Expected matched substrings | `NASA`, `NGTA` |

### Dataset: PS00017 P-loop (fixed-range x(4) conversion)

**Source:** PROSITE PS00017, https://prosite.expasy.org/PS00017

| Parameter | Value |
|-----------|-------|
| PROSITE pattern | `[AG]-x(4)-G-K-[ST]` |
| Expected regex | `[AG].{4}GK[ST]` |

### Dataset: Information content scoring (Schneider & Stephens 1990)

**Source:** Schneider & Stephens (1990), DOI 10.1093/nar/18.20.6097

| Pattern position | Allowed residues k | IC = log2(20/k) bits |
|------------------|--------------------|----------------------|
| Fixed letter (e.g. `R`) | 1 | log2(20) ≈ 4.321928094887363 |
| Class `[ST]` | 2 | log2(10) ≈ 3.321928094887362 |
| Wildcard `.` (`x`) | 20 | 0 |

---

## Assumptions

1. **ASSUMPTION: Swiss-Prot composition.** The E-value and `ExpectedRandomMatches` use HMMER's `p7_AminoFrequencies`; ScanProsite does not state which release its numbers use.

(The two earlier assumptions are resolved: overlapping hits are the documented ps_scan default, and the uniform E-value background was replaced by the Swiss-Prot composition.)

---

## Recommendations for Test Coverage

1. **MUST Test:** `ConvertPrositeToRegex` produces the exact regex for each retrieved worked example (PS00001, PS00005, PS00016, PS00017, PS00029) and for each syntax atom (x, x(n), x(n,m), [..], {..}, A(n), <, >, trailing `.`). — Evidence: scanprosite_doc.html; PS00001/05/16/17/29.
2. **MUST Test:** `FindMotifByPattern` returns exact 0-based start/end/substring for a literal and a class pattern, and `Score` equals the information content Σ log2(20/k_i). — Evidence: Schneider & Stephens (1990); PROSITE entries.
3. **MUST Test:** `FindMotifByProsite` end-to-end (PROSITE → regex → matches) on PS00001 and PS00016 yields the dataset positions. — Evidence: PS00001, PS00016.
4. **MUST Test:** `FindDomains` detects the P-loop / Walker A (PS00017) signature at the correct position in a synthetic sequence. — Evidence: PS00017.
5. **SHOULD Test:** overlapping enumeration via lookahead; unsupported `*` rejected with FormatException. — Rationale: documented repository contract / "reject don't silently drop".
6. **COULD Test:** null/empty inputs return empty (no exception) for every method. — Rationale: defensive contract.

---

## References

1. Hulo N, Bairoch A, Bulliard V, Cerutti L, Cuche BA, de Castro E, Lachaize C, Langendijk-Genevaux PS, Sigrist CJA. (2008). The 20 years of PROSITE. Nucleic Acids Res. 36(Database):D245–D249. https://doi.org/10.1093/nar/gkm977
2. de Castro E, Sigrist CJA, Gattiker A, Bulliard V, Langendijk-Genevaux PS, Gasteiger E, Bairoch A, Hulo N. (2006). ScanProsite: detection of PROSITE signature matches and ProRule-associated functional and structural residues in proteins. Nucleic Acids Res. 34(Web Server):W362–W365. https://doi.org/10.1093/nar/gkl124
3. Schneider TD, Stephens RM. (1990). Sequence logos: a new way to display consensus sequences. Nucleic Acids Res. 18(20):6097–6100. https://doi.org/10.1093/nar/18.20.6097
4. ExPASy / PROSITE. PROSITE pattern syntax (ScanProsite documentation). https://prosite.expasy.org/scanprosite/scanprosite_doc.html (accessed 2026-06-14)
5. PROSITE entries PS00001, PS00005, PS00016, PS00017, PS00029. https://prosite.expasy.org/PS00001 etc. (accessed 2026-06-14)

---

## Change History

- **2026-12-22**: ps_scan options, Swiss-Prot E-value, ScanProsite expected matches (review 2026-09, B14).
- **2026-06-14**: Initial documentation for PROTMOTIF-PATTERN-001.
