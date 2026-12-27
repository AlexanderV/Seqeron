# META-BIN-001: Genome Binning - Evidence Document

## Sources

### Primary Sources

1. **Wikipedia - Binning (metagenomics)**
   - URL: https://en.wikipedia.org/wiki/Binning_(metagenomics)
   - Key concepts:
     - Metagenomic binning groups assembled contigs to their separate genomes of origin
     - Results are called Metagenome Assembled Genomes (MAGs)
     - Methods use compositional features (GC-content, tetranucleotide frequencies)
     - Methods also use coverage across samples
     - Can employ supervised or unsupervised classification
   - Referenced algorithms: TETRA, MEGAN, Phylopythia, SOrt-ITEMS (named on the page); MetaBAT2, MaxBin2, DAS Tool are NOT named on the page and CONCOCT appears only as a cited paper (re-checked 2026-10-14, SRC citation audit)

2. **TETRA (Teeling et al., 2004)**
   - URL: https://doi.org/10.1186/1471-2105-5-163
   - Tetranucleotide usage patterns for genomic fragment classification
   - 256 possible tetramers (4^4)
   - Z-scores indicate over/under-representation vs expected frequencies

3. **CheckM (Parks et al., 2015)**
   - URL: http://genome.cshlp.org/content/25/7/1043
   - Tool for assessing genome quality from metagenomes
   - Estimates completeness using single-copy marker genes
   - Estimates contamination using duplicated marker genes
   - Reference: Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW

4. **Maguire et al. (2020) - MAG binning limitations**
   - URL: https://doi.org/10.1099/mgen.0.000436
   - Key findings:
     - 82-94% chromosomes recovered correctly
     - Only 38-44% of GIs recovered
     - Only 1-29% of plasmid sequences recovered
     - Variable copy number and composition problematic for binning

### Documented Binning Features

1. **Compositional Features**
   - GC content: genome-specific signature
   - Tetranucleotide frequencies: species-specific patterns
   - Codon usage patterns

2. **Coverage Features**
   - Read depth across samples
   - Differential coverage binning

3. **Quality Metrics (from CheckM)**
   - Completeness: proportion of expected marker genes present
   - Contamination: proportion of duplicated marker genes
   - Strain heterogeneity: indicator of multiple strains

### Edge Cases from Literature

1. **Empty input**: Should return empty results
2. **Single contig**: May form its own bin or be filtered by size
3. **Minimum bin size**: Filter bins below threshold
4. **Similar GC content across organisms**: Can cause incorrect binning
5. **Variable coverage regions**: Cause assembly and binning issues
6. **High contamination bins**: Multiple genomes in one bin

### Test Dataset Design (Based on Literature)

1. **Pure genomes** (high GC vs low GC): Should separate into different bins
2. **Similar GC content**: May cluster together
3. **Variable coverage**: Test coverage feature contribution
4. **Minimum size filtering**: Bins below threshold excluded

## Implementation Analysis

(Rewritten 2026-12-23, review B17; the earlier "Deviations: none" claim was wrong.)

### `MetagenomicsAnalyzer.BinContigs` — MetaBAT 2 with one depth per contig

- Review B17 WP14 (2026-12-23) removed the former k-means binner and the length / GC-spread quality proxies: no
  cited source prescribes them. `BinContigs` delegates to `BinContigsMetaBat2` (`metabat2 --cvExt`).
- `--unbinned` lists and depth-file reading: `metabat2.cpp` 2.15 (`output_bins`, the assembly / abundance
  readers) and `jgi_summarize_bam_contig_depths.cpp` `printDepthTable`; 150 random communities identical
  (partitions, unbinned, tooShort, lowDepth), `tools/review/oracles/B17/metabat2_oracle.py`.

### `MetagenomicsAnalyzer.BinContigsMetaBat2` — MetaBAT 2 (port of 2.15)

- Source opened 2026-12-23: `metabat_2.15.orig.tar.gz` (`src/metabat2.cpp`, `metabat2.h`, `ranker.h`,
  `license.txt`) and `metabat_2.18.orig.tar.xz` from archive.ubuntu.com/ubuntu/pool/universe/m/metabat/;
  binary `apt-get install metabat` (2.15-4). Kang et al. (2019) PeerJ 7:e7359.
- 136 canonical tetranucleotides, L2-normalised; Euclidean distance mapped by two length-dependent logistic
  models; TNF cutoff estimated so that `maxP` % of contigs have an edge; abundance score = overlap of the normal
  depth distributions; depth correlation for >= 3 samples; label propagation with Fisher's method; recruitment
  (Spearman) and rescue of long singletons.
- Differential check (`tools/review/oracles/B17/metabat2_oracle.py`): 700 random communities (seeds 0-299 and
  1000-1399), identical partitions in all.
- Deliberate difference: 2.15 (and 2.18) accumulate the total short-contig length only under `-v`, so without
  `-v` every short-contig recruitment is discarded; the port follows the `-v` behaviour.

## Test Coverage Summary

`MetagenomicsAnalyzer_GenomeBinning_Tests` (default binner, proxies) and
`MetagenomicsAnalyzer_MetaBat2Binning_Tests` (reference partitions from `binning_oracle.py`, z-score values,
strand independence, validation).

## Invariants

1. Result bin IDs must be unique
2. Completeness must be in range [0, 100]
3. Contamination must be in range [0, 100]
4. GC content must be in range [0, 1]
5. Total length must equal sum of contig lengths in bin
6. Empty input returns empty output
7. Bins below minBinSize are excluded

---

# Addendum (2026-06-24): TETRA z-score-normalised tetranucleotide signature

This addendum records the evidence retrieved **this session** for the new opt-in
TETRA z-score signature (`CalculateTetranucleotideZScores` / `TetranucleotideZScoreCorrelation`).
It conforms to the Evidence template structure (Online Sources → Corner Cases → Datasets →
Assumptions → Recommendations → References).

## Online Sources

### TETRA web-service paper (Teeling et al. 2004, BMC Bioinformatics)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC529438/
**Retrieved via:** WebSearch "TETRA Teeling BMC Bioinformatics 2004 PMC full text" → WebFetch of the PMC HTML.
**Accessed:** 2026-06-24   **Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points (verbatim / close paraphrase from the fetched text):**

1. **Strand symmetry:** "DNA sequences are extended by their reverse-complements to compensate
   for different patterns of tetranucleotide over- and underrepresentation between the leading
   and the lagging strand."
2. **256-space + maximal-order Markov:** "the frequencies of all 256 possible tetranucleotides
   are counted and the corresponding expected frequencies are calculated by means of a
   maximal-order Markov model from the sequences' di- and trinucleotide composition."
3. **z-score conversion:** "the divergence between the observed and expected tetranucleotide
   frequencies is then transferred into z-scores using an approximation published by Schbath."
4. **Comparison:** "all DNA sequences are compared in pairs by computing the Pearson's
   correlation coefficient of their z-scores." (Technical formulae are deferred by this paper to
   Teeling et al. 2004 Environ Microbiol and the TETRA manual — see next sources.)

### Maximal-order Markov expected-count formula (open-access reproductions)

**URL (expected count, primary OA):** https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0008113
**Retrieved via:** WebSearch → WebFetch (PLOS ONE 4(12):e8113, Bohlin & Skjerve 2009, Genome Homogeneity).
**Accessed:** 2026-06-24   **Authority rank:** 1

5. **Expected count (2nd-order / maximal-order Markov):** the Methods give
   `E(n1n2n3n4) = f(n1n2n3) × f(n2n3n4) / f(n2n3)`, stating "A second order Markov chain (SOM)
   uses di- and trinucleotide frequencies to approximate larger oligonucleotides." In count form
   this is **E(n1n2n3n4) = N(n1n2n3)·N(n2n3n4) / N(n2n3)**.

**URL (full z-score + variance, reproduction):** https://github.com/YunpengLiu/Tetra-nucleotide-analysis
**Retrieved via:** WebSearch (multiple independent queries returned the identical formula) → WebFetch of the README.
**Accessed:** 2026-06-24   **Authority rank:** 3 (reference implementation reproducing Teeling 2004)

6. **z-score:** `Z(n1n2n3n4) = (N(n1n2n3n4) − E(n1n2n3n4)) / √(var(N(n1n2n3n4)))`.
7. **Variance (Schbath approximation):**
   `var(n1n2n3n4) = E(n1n2n3n4) · [N(n2n3) − N(n1n2n3)] · [N(n2n3) − N(n2n3n4)] / N(n2n3)²`.
   The identical expressions (5–7) were returned independently by WebSearch over the Teeling/TETRA
   literature and by the EzBioCloud TNA documentation.

### Schbath variance origin (primary)

**URL:** https://pubmed.ncbi.nlm.nih.gov/9228617/
**Retrieved via:** WebSearch → WebFetch (abstract).
**Accessed:** 2026-06-24   **Authority rank:** 1

8. Schbath S (1997), "An efficient statistic to detect over- and under-represented words in DNA
   sequences": establishes the Markov-chain word-count z-statistic that TETRA's variance
   approximation cites. The PubMed page exposes only the abstract; the explicit variance form is
   the one reproduced in points 6–7 above.

### CheckM marker-gene database availability (sub-part 2 — NOT implemented)

**URL:** https://genome.cshlp.org/content/25/7/1043 ; software https://github.com/Ecogenomics/CheckM
**Retrieved via:** WebSearch "CheckM lineage-specific single-copy marker genes Pfam TIGRFAM HMM database download Parks 2015".
**Accessed:** 2026-06-24   **Authority rank:** 1

9. CheckM completeness/contamination uses **lineage-specific sets of single-copy marker genes**:
   "Single-copy Pfam and TIGRFAMs genes were identified within reference genomes, with a gene
   defined as a lineage-specific marker gene if it occurs only once in >97% of the genomes within
   a lineage… inferred for all internal nodes within the reference genome tree." Detection uses
   HMMER v3.1b1 with model-specific Pfam (`-cut_gc`) / TIGRFAM (`-cut_nc`) cutoffs.
10. **Decision:** these marker sets are a **large trained database** (the `checkm_data` package:
    Pfam/TIGRFAM HMM libraries + a precomputed reference genome tree, ~GB-scale), NOT cleanly
    retrievable as plaintext this session. Per the STOP RULE, the marker-gene completeness/
    contamination is **left as an honest residual** (not fabricated); only sub-part 1 (the
    z-score signature) is implemented.

## Documented Corner Cases and Failure Modes

### From Teeling 2004 / formula structure

1. **Absent middle dinucleotide N(n2n3)=0:** the expected count is undefined (division by zero);
   the implementation yields z=0 (no over-/under-representation evidence).
2. **Non-positive variance:** when `N(n2n3)−N(n1n2n3)` or `N(n2n3)−N(n2n3n4)` is ≤0 the variance
   approximation is ≤0; z is defined as 0.
3. **Reverse-complement extension** makes the signature strand-symmetric. Input without a run of 4 ACGT
   bases has no tetranucleotide.

## Test Datasets

### Dataset: hand-derived z-score (this session)

**Source:** TETRA formula (points 5–7), worked by hand and cross-checked with a reference script.

| Parameter | Value |
|-----------|-------|
| Sequence | `ACGTACGTTCGA` |
| Strands counted | `ACGTACGTTCGA`, `TCGAACGTACGT` (not joined) |
| N(ACGT) | 4 |
| N(ACG)=N(n1n2n3) | 4 |
| N(CGT)=N(n2n3n4) | 4 |
| N(CG)=N(n2n3) | 6 |
| E(ACGT) | 4·4/6 = 8/3 |
| var(ACGT) | (8/3)·(6−4)·(6−4)/6² = 8/27 |
| **z(ACGT)** | (4−8/3)/√(8/27) = **√6** |

## Assumptions

1. **RESOLVED (review B17, 2026-12-23): strand counting.** TETRA states the sequence is "extended by its
   reverse-complement". The reference implementation pyani (`pyani/tetra.py`, v0.2.12 and master,
   raw.githubusercontent.com/widdowquinn/pyani) counts di/tri/tetranucleotides on each strand separately, so
   no word spans the junction. The former concatenation added up to three spurious tetranucleotides; the
   library now counts per strand (`seq + N + revcomp(seq)`).

## Recommendations for Test Coverage

1. **MUST Test:** hand-derived exact z(ACGT)=√6 for `ACGTACGTTCGA` — Evidence: points 5–7 + dataset.
2. **MUST Test:** self-correlation = 1.0; similar-vs-dissimilar ordering — Evidence: point 4.
3. **MUST Test:** N(n2n3)=0 → z=0; null/empty/single-base → all-zero 256-vector — Evidence: corner cases 1–3.
4. **SHOULD Test:** correlation symmetry; degenerate signature → r=0 not NaN — Rationale: numerical robustness.

## References (this addendum)

1. Teeling H, Waldmann J, Lombardot T, Bauer M, Glöckner FO (2004). TETRA: a web-service and a
   stand-alone program for the analysis and comparison of tetranucleotide usage patterns in DNA
   sequences. BMC Bioinformatics 5:163. https://doi.org/10.1186/1471-2105-5-163
   (full text https://pmc.ncbi.nlm.nih.gov/articles/PMC529438/)
2. Teeling H, Meyerdierks A, Bauer M, Amann R, Glöckner FO (2004). Application of tetranucleotide
   frequencies for the assignment of genomic fragments. Environ Microbiol 6(9):938–947.
   https://doi.org/10.1111/j.1462-2920.2004.00624.x
3. Schbath S (1997). An efficient statistic to detect over- and under-represented words in DNA
   sequences. J Comput Biol 4(2):189–192. https://pubmed.ncbi.nlm.nih.gov/9228617/
4. Bohlin J, Skjerve E (2009). Examination of genome homogeneity in prokaryotes using genomic
   signatures (reproduces the 2nd-order Markov expected-count form). PLOS ONE 4(12):e8113. https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0008113
5. Parks DH, Imelfort M, Skennerton CT, Hugenholtz P, Tyson GW (2015). CheckM: assessing the
   quality of microbial genomes recovered from isolates, single cells, and metagenomes.
   Genome Res 25(7):1043–1055. https://genome.cshlp.org/content/25/7/1043

---

**Document Version:** 3.0
**Created:** 2026-02-04
**Updated:** 2026-06-24 (added TETRA z-score signature evidence; CheckM marker QC left as honest residual)
**Test Unit:** META-BIN-001

---

## Addendum (campaign B17, WP24): CONCOCT and MaxBin 2 reference implementations

- CONCOCT 1.1.0 (BinPro/CONCOCT tag 1.1.0: `input.py`, `transform.py`, `vbgmm.pyx`, `c_vbgmm_fit.c`; bioconda build
  run with scikit-learn 1.1.3 and GSL 2.7). Alneberg et al. (2014) Nat Methods 11:1144.
- MaxBin 2.2.7 (bioconda `maxbin2-2.2.7`: `run_MaxBin.pl`, `_getmarker.pl`, `src/*.cpp`, prebuilt `src/MaxBin`,
  `marker.hmm`). Wu, Simmons, Singer (2016) Bioinformatics 32:605. BSD-3-Clause-LBNL.
- FragGeneScan 1.32 (MaxBin's gene caller): its README licenses it under the GNU General Public License, so it is not
  ported into this MIT library; the marker hits are an input.

Differential results: `tools/review/oracles/B17/concoct_oracle.py`, `maxbin_oracle.py`; numbers in
`docs/Validation/review-2026-09/B17.md` (F78, F79).


## Addendum (campaign B10, audit round 16, F4000-F4005): shared libstdc++ ports

No behaviour change. MetaBAT's `std::sort`, `std::priority_queue` and `std::unordered_map` orders now come from the
shared `LibstdcxxSort` (Alignment) and `LibstdcxxUnorderedKeys` (Infrastructure), which also replace the copies of the
ABySS merge / KAligner, Musket, BayesHammer, SGA, SPAdes corrector and Arriba ports. Longer bucket table: the MetaBAT
copy stopped at 1 447 153 buckets (index out of range beyond), the SPAdes copy clamped at 12 117 689.

Oracle `tools/review/oracles/B10/libstdcxx_ports_oracle.py` (g++ 13.3.0), pinned in `Libstdcxx_SharedPorts_Tests`:
`std::sort` of 18 (n, distinct keys) cases, n = 2..100 000; McIlroy adversary n = 17 / 1000 / 20 000 with
63 / 29 023 / 879 628 comparator calls (heap-sort fallback, identical call counts); 3 mixed push/pop heap runs of
20 000 steps; `std::hash<std::string>` and string-key map order for n = 1..5000; integer-key map order. A one-off
differential run of every removed implementation (from the previous commit) against the shared code on random inputs:
1 578 994 comparisons, all equal.
