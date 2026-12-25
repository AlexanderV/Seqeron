# Evidence Artifact: ONCO-SOMATIC-001

**Test Unit ID:** ONCO-SOMATIC-001
**Algorithm:** Somatic Mutation Calling (tumor vs matched normal classification)
**Date Collected:** 2026-06-14

---

## Online Sources

### Strelka (Saunders et al. 2012) — original somatic small-variant caller

**URL:** https://academic.oup.com/bioinformatics/article/28/14/1811/218573 (citation confirmed via https://pubmed.ncbi.nlm.nih.gov/22581179/)
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, Bioinformatics)

**Retrieved how:** WebSearch "Strelka2 somatic variant calling tumor normal allele frequency definition paper" → WebFetch of the Oxford Academic article page; full citation cross-checked by WebFetch of the PubMed record (PMID 22581179).

**Key Extracted Points:**

1. **Formal somatic state:** The paper defines the somatic state as **S = {(f_t, f_n): f_t ≠ f_n}** — the tumor allele frequency f_t and normal allele frequency f_n must differ. (Quoted from fetched article text.)
2. **Normal genotype restriction:** Calls are restricted to a **homozygous-reference normal genotype**: quality scores reflect the joint **P(S, G_n = 'ref/ref' | D)**. The raw somatic probability alone is not used because it detects many variants in LOH / copy-number regions.
3. **Generative model:** The normal sample is modeled as a mixture of diploid germline variation with noise; the tumor sample is modeled as a mixture of the normal sample plus somatic variation.
4. **Quality / thresholds:** Quality scores and filtration thresholds are empirically chosen, not absolute probability calibrations; no single universal minimum quality threshold is mandated.

### Strelka2 (Kim et al. 2018) — successor caller

**URL:** https://www.nature.com/articles/s41592-018-0051-x
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, Nature Methods)

**Retrieved how:** WebSearch as above → WebFetch of the Nature article (followed two IDP redirect hops to the final `?error=cookies_not_supported` URL).

**Key Extracted Points:**

1. **Continuous allele-frequency model:** Strelka2 represents continuous allele frequencies for both tumor and normal samples, leveraging the expected genotype structure of the normal.
2. **Somatic classification:** A variant is classified as somatic by comparing VAF in tumor vs normal at each site and requiring the somatic criteria (somatic LOD and somatic VAF) to pass.
3. **Citation:** Kim S, Scheffler K, Halpern AL, et al. (2018). Nature Methods 15:591–594. DOI 10.1038/s41592-018-0051-x.

### GATK Mutect2 (Benjamin et al. 2019) — reference implementation documentation

**URL:** https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex
**Accessed:** 2026-06-14
**Authority rank:** 3 (reference implementation documentation, Broad Institute GATK)

**Retrieved how:** WebSearch "Mutect2 somatic variant calling tumor normal VAF threshold GATK documentation" and "FilterMutectCalls germline filter ..."; the HTML help page returned HTTP 403, so the canonical LaTeX model source was fetched via raw.githubusercontent.com.

**Key Extracted Points:**

1. **Germline filter model:** Mutect2 compares unnormalized probabilities of (germline het in normal), (germline hom-alt), and (somatic, tumor only). The germline error probability is the normalized sum of the germline possibilities.
2. **Role of matched normal:** **"If we have no matched normal, ℓ_n = 1."** A somatic variant shows strong evidence in the tumor (ℓ_t) while the normal shows essentially no evidence beyond baseline (ℓ_n ≈ 1). Given a matched normal, Mutect2 skips emitting variants clearly present in the germline (i.e. present in the matched normal).
3. **Tumor-normal prior:** From the GATK Mutect2 article (via search snippet), `--af-of-alleles-not-in-resource` defaults to 1e-6 for tumor-normal mode, 5e-8 for tumor-only, 4e-3 for mitochondrial.
4. **Diploid het reference fraction:** FilterMutectCalls distinguishes variants whose allele fractions differ significantly from the diploid heterozygous fraction of **1/2** (used for germline vs somatic in impure samples).

### Yan et al. (2021) — VAF limit of detection

**URL:** https://www.nature.com/articles/s41598-021-91142-1
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, Scientific Reports)

**Retrieved how:** WebSearch "somatic variant tumor VAF 5% normal VAF below 1% threshold ..." → WebFetch of the Nature article (followed IDP redirect to the final URL).

**Key Extracted Points:**

1. **Tumor LoD (verbatim):** "WES has a mutation limit of detection (LoD) at variant allele frequencies (VAF) of 5%. Putative mutations called at ≤ 5% VAF are frequently due to sequencing errors, therefore reporting these subclonal mutations incurs risk of significant false positives."
2. **Normal baseline band:** Search-level evidence (npj Precision Oncology, DRAGEN) places normal/baseline variant thresholds in the sub-percent band (≈0.01%–0.5%); a 1% ceiling for "absent in normal" is a conservative noise band consistent with the ref/ref restriction.

---

## Documented Corner Cases and Failure Modes

### From Benjamin et al. 2019 (Mutect2)

1. **Tumor-only mode:** With no matched normal, ℓ_n = 1 — classification relies on the tumor only; the germline filter cannot use a matched normal.
2. **Low tumor purity / impure samples:** Allele fractions drift away from the diploid 1/2; FilterMutectCalls separates somatic from germline by deviation from the 1/2 fraction.

### From Saunders et al. 2012 (Strelka)

1. **LOH / copy-number regions:** Raw somatic probability over-calls in LOH regions; restricting to ref/ref normal genotype mitigates this.

### From Yan et al. 2021

1. **Sub-5% VAF subclonal calls:** Frequently sequencing errors; high false-positive risk → treated as not detected at the standard LoD.

---

## Test Datasets

### Dataset: Synthetic tumor/normal variant panel (derived from the somatic-state definition)

**Source:** Derived directly from Saunders et al. (2012) S = {(f_t, f_n): f_t ≠ f_n} with ref/ref normal, and Yan et al. (2021) 5% tumor LoD. VAF = altReads / totalReads.

| Variant | Tumor alt/total | Tumor VAF f_t | Normal alt/total | Normal VAF f_n | Expected status | Somatic score = max(0, f_t − f_n) |
|---------|-----------------|---------------|------------------|----------------|-----------------|-----------------------------------|
| A (clear somatic) | 25/100 | 0.25 | 0/100 | 0.00 | Somatic | 0.25 |
| B (germline het)  | 48/100 | 0.48 | 50/100 | 0.50 | Germline | 0.00 |
| C (sub-LoD)       | 2/100  | 0.02 | 0/100 | 0.00 | NotDetected | 0.00 |
| D (CHIP-like in normal) | 30/100 | 0.30 | 3/100 | 0.03 | Germline | 0.00 |
| E (tumor-only, no normal coverage) | 20/100 | 0.20 | 0/0 | 0.00 | Somatic | 0.20 |
| F (at tumor threshold) | 5/100 | 0.05 | 0/100 | 0.00 | Somatic | 0.05 |
| G (at normal threshold) | 30/100 | 0.30 | 1/100 | 0.01 | Somatic | 0.29 |

---

## Assumptions

1. **ASSUMPTION: Normal "absent" ceiling = 1% VAF** — Strelka restricts to a ref/ref normal genotype but does not publish a single VAF cutoff (its decision is Bayesian). A concrete rule-based cutoff is required; 1% sits in the sub-percent normal baseline band reported by Yan et al. (2021) and is exposed as a configurable parameter (`normalVafThreshold`), so the correctness-critical decision is parameterized rather than hard-wired to an invented value.
2. **ASSUMPTION: Somatic score = max(0, f_t − f_n)** — No authoritative source publishes this exact closed-form scalar (Mutect2/Strelka use Bayesian LOD scores not retrievable in full). The monotone separation score is a transparent, bounded [0,1] surrogate for "present in tumor, absent in normal"; it is documented as a simplification, not presented as a caller LOD.

---

## Recommendations for Test Coverage

1. **MUST Test:** Clear somatic variant (high tumor VAF, zero normal VAF) classified Somatic with score = f_t − f_n. — Evidence: Saunders et al. (2012) S = {f_t ≠ f_n}, ref/ref normal.
2. **MUST Test:** Germline variant (high tumor VAF, comparable normal VAF) classified Germline. — Evidence: Mutect2 germline filter (Benjamin et al. 2019).
3. **MUST Test:** Sub-5% tumor VAF classified NotDetected. — Evidence: Yan et al. (2021) 5% LoD.
4. **MUST Test:** Tumor-only mode (no normal coverage) classified Somatic. — Evidence: Mutect2 ℓ_n = 1 when no matched normal.
5. **MUST Test:** Boundary at tumor threshold (f_t = 0.05) is present; boundary at normal threshold (f_n = 0.01) is absent. — Evidence: thresholds above.
6. **MUST Test:** FilterGermlineVariants returns only somatic calls. — Evidence: Mutect2 skips germline.
7. **SHOULD Test:** Low-VAF normal contamination (CHIP-like, f_n just above 1%) → Germline. — Rationale: documented contamination case.
8. **COULD Test:** Custom thresholds change classification. — Rationale: parameter validation.

---

## References

1. Saunders CT, Wong WSW, Swamy S, Becq J, Murray LJ, Cheetham RK (2012). Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. Bioinformatics 28(14):1811–1817. https://doi.org/10.1093/bioinformatics/bts271 (PMID 22581179)
2. Kim S, Scheffler K, Halpern AL, et al. (2018). Strelka2: fast and accurate calling of germline and somatic variants. Nature Methods 15:591–594. https://doi.org/10.1038/s41592-018-0051-x
3. Benjamin D, et al. / Broad Institute (2019). GATK Mutect2 model documentation (mutect.tex). https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex
4. Yan YH, Chen SX, Cheng LY, et al. (2021). Confirming putative variants at ≤ 5% allele frequency using allele enrichment and Sanger sequencing. Scientific Reports 11:11640. https://doi.org/10.1038/s41598-021-91142-1

---

## 2026-09 review — Mutect2 somatic likelihoods model (sources opened 2026-09-28)

- `https://raw.githubusercontent.com/broadinstitute/gatk/master/docs/mutect/mutect.tex` — §Somatic Likelihoods Model: evidence
  ln P(R|A) ≈ g(α) − g(β) + Σ_ra z̄_ra(ln ℓ_ra − ln z̄_ra); z̄_ra ∝ f̃_a ℓ_ra, ln f̃_a = ψ(β_a) − ψ(Σβ); TLOD = log evidence ratio of
  allele set with vs without the alt. §Germline filter: "If we have no matched normal, ℓ_n = 1".
- `.../tools/walkers/mutect/SomaticLikelihoodsEngine.java` — CONVERGENCE_THRESHOLD 0.001, NEGLIGIBLE_RESPONSIBILITY 1e-10, xLogx cut-off 1e-8, flat initial posterior.
- `.../tools/walkers/mutect/SomaticGenotypingEngine.java` — somaticLogOdds (flat pseudocounts when minAF = 0), diploidAltLogOdds
  (hom-ref − Σ(logsumexp(ref,alt)+ln½)), emission TLOD > emit-lod, genotype only if !hasNormal ∨ NLOD > normal-lod, Q45 mismapping normalisation.
- `.../tools/walkers/mutect/M2ArgumentCollection.java` — DEFAULT_EMISSION_LOG_10_ODDS 3.0, DEFAULT_NORMAL_LOG_10_ODDS 2.2, minAF 0.
- `.../utils/pairhmm/LoglessPairHMM.java` / `PairHMM.java` — mismatch prior qualToErrorProb/TRISTATE_CORRECTION (3.0).
- `.../utils/genotyper/AlleleLikelihoods.java` — normalizeLikelihoods floors each allele at best + cap;
  `.../haplotypecaller/LikelihoodEngineArgumentCollection.java` — phredScaledGlobalReadMismappingRate = 45.

Reference dataset (per-read Python port of the above, scipy digamma/gammaln; exact integral as sanity check):

| ref/alt, Q | TLOD (port) | TLOD (exact ∫, flat prior) | NLOD |
|---|---|---|---|
| 75/25, 30 | 61.54246801643632 | 61.5429 | −56.83 |
| 98/2, 30 | 1.2661263748027127 | 1.2692 | 23.14 |
| 97/3, 30 | 3.2295883512710644 | 3.2318 | 19.658450780899575 |
| 97/3, 20 | 0.3263769386302512 | — | 22.54 |
| 52/48, 30 | 135.9216837925928 | 135.9220 | −136.79 |
| 80/20, 50 (cap active; uncapped 86.81) | 67.26788516897696 | — | −59.89837377162566 |
| 100/0, 30 | −2.0042635241874462 | — | 30.088511009736504 |
| 7/0, 8/0 (normal), 30 | — | — | 2.106195770681557 / 2.407080880778922 |

### Per-read qualities and allele fraction (sources opened 2026-12-23)

- `.../tools/walkers/haplotypecaller/PairHMMLikelihoodCalculationEngine.java` — `capMinimumReadQualities`: base quality
  capped by mapping quality, then set to `QualityUtils.MIN_USABLE_Q_SCORE` when below the threshold; threshold < 6 rejected.
- `.../utils/pairhmm/PairHMM.java` `BASE_QUALITY_SCORE_THRESHOLD = 18`; `.../utils/QualityUtils.java` `MIN_USABLE_Q_SCORE = 6`.
- `.../tools/walkers/mutect/SomaticGenotypingEngine.java` — `addGenotypes`: flat pseudocounts, `alleleFractionsPosterior`,
  `FORMAT/AF` = `normalizeSumToOne(posterior)` per sample (flat prior itself for no reads).

Finding: the 2026-09-28 count form skipped the quality preprocessing, so for Q < 18 it did not reproduce Mutect2
(97 ref/3 alt at Q10: GATK uses Q6, TLOD −1.90915, AF 0.01287). Fixed.

Reference dataset (per-read Python port of the above, scipy 1.18.1); `n×Qq` = n reads of base quality q:

| Pileup (ref; alt) | TLOD | NLOD | AF |
|---|---|---|---|
| 30×Q37 30×Q30 15×Q22; 12×Q35 6×Q20 3×Q41 | 53.218319030797026 | −47.18980218685256 | 0.22384949554496725 |
| 97×Q37; Q12 Q17 Q5 | −1.9412799265439824 | 27.107616809762035 | 0.011665599742952164 |
| 97×Q37; 3×Q18 | −0.21787240063019372 | 23.282673001696253 | 0.03498201703403422 |
| 40×(Q37,MAPQ60); 4×(Q37,MAPQ60) 4×(Q37,MAPQ10) | 11.059644196157194 | −6.250077045012512 | 0.1475565024096578 |
| 50×Q30; 10×Q30; other 5×Q30 | 22.09527599702395 | −16.713760823614532 | 0.1768368720702863 |
| 20×Q33 10×Q25; Q15 | −1.4339761335898193 | 8.328361376509132 | 0.03551442478429542 |
| none; Q30 Q40 Q2 | 8.311050246294672 | −8.048360777574839 | 0.7963524523758355 |
| 75×Q30; 25×Q30 | 61.54246801643642 | −56.8286575639046 | 0.25474322063862076 |

### Read x allele likelihood matrix: multiallelic sites and indels (sources opened 2026-12-23)

- `.../tools/walkers/mutect/SomaticGenotypingEngine.java` (master) — `callMutations` (normalizeLikelihoods before
  grouping and marginalization; emission `TLOD > emit-lod`; genotype if `!hasNormal ∨ NLOD > normal-lod`; NALOD =
  `somaticLogOdds` of the normal), `somaticLogOdds` (evidence with all alleles minus evidence excluding one alt),
  `makePriorPseudocounts` (ref 1, alt `1 − ln2/ln(minAF)`, 1 for minAF 0), `diploidAltLogOdds`, `addGenotypes`
  (likelihoods subsetted to ref + emitted alts).
- `.../utils/genotyper/AlleleLikelihoods.java` — `normalizeLikelihoodsPerEvidence` (all alleles ≥ best + cap; no-op for
  a single allele). `.../utils/Dirichlet.java` — `effectiveLogMultinomialWeights`.
- `.../tools/walkers/mutect/SomaticLikelihoodsEngine.java` — `logEvidence`, `alleleFractionsPosterior`.

Reference implementations: (1) the compiled GATK 4.6.1.0 classes, driven from a Java harness (`somaticLogOdds`,
`diploidAltLogOdds`, `addGenotypes` by reflection, `AlleleLikelihoods.normalizeLikelihoods`); (2) an independent
numpy/scipy port of the Java source. 1500 random sites / 3745 alt alleles: C# vs GATK ≤ 1.8e-9 relative, C# vs port
≤ 1.6e-10, port vs GATK ≤ 1.8e-9, no status differences (673 Somatic, 379 Germline, 2693 NotDetected). The biallelic
count and per-read forms, now sharing the matrix core, reproduce their previous values on 6000 random inputs
(≤ 2.1e-14 relative, statuses equal). Locked values are in the fixture (M22–M24) and are the GATK outputs.

## Change History

- **2026-12-23**: Read x allele likelihood-matrix form (multiallelic sites, indels).
- **2026-06-14**: Initial documentation.
- **2026-09-28**: Added Mutect2 somatic likelihoods model evidence (campaign 2026-09 review).
- **2026-12-23**: Per-read base/mapping qualities, base-quality threshold and allele-fraction estimate.

## Addendum 2026-12: Strelka somatic SNV model (Saunders et al. 2012)

**Opened:**
- https://academic.oup.com/bioinformatics/article/28/14/1811/218573 (via WebFetch; curl gets 403). §2.3 prose: joint
  posterior P(f_t,f_n|D), somatic state f_t ≠ f_n, P(S,G_n|D) = P(S|D)·P(G_n|D_n), mixture of diploid variation and
  noise, strand-symmetric and single-strand noise, uniform tumor prior, P(S) = 1e-6, μ = 5e-7 (SNV), θ = 1e-3,
  σ = 0.5, 11 points per axis, Q = min over tiers. The equations are images and the supplement was not reachable.
- https://github.com/Illumina/strelka (git clone). Commit f5d2dc0a (2012-10-08):
  `starka/src/lib/strelka/position_somatic_snv_strand_grid.{cpp,hh}`, `strelka_shared.hh`,
  `blt_common/position_snp_call_pprob_digt.cpp`, `blt_util/{digt,prob_util,math_util}.hh`. Master: the later
  strand grid, `qscore_calculator.cpp` (adds normal contamination tolerance and a different noise term), and
  `configureStrelkaSomaticWorkflow.py.ini` (`ssnvQuality_LowerBound = 15`).

**Choices fixed by the original code:** per-base error e/3; noise-axis weighting; strand states carry P(ref/ref)/3
on half-axes; tumor prior uniform over the 57 states other than f_n; NT from the polymorphic-site genotype prior.

**Numerical cross-check:** the 2012 likelihood, prior and posterior functions compiled with minimal stubs (g++),
an independent Python transcription, and `CallStrelkaSomaticSnv` gave identical QSS / QSS_NT / NT on 3000 random
pileups (seeds 1–5 × 600). Test values come from the Python transcription.

**Not identical by design:** the original computes in single precision and drops negligible states before
normalising; this implementation sums all states in log space. No difference in rounded qualities was observed.

## Addendum 2026-12: Strelka somatic indel model

**Opened:**
- https://github.com/Illumina/strelka (git clone), commit f5d2dc0a (2012-10-08), read only:
  `starka/src/lib/strelka/{somatic_indel_grid.cpp,.hh, strelka_pos_processor.cpp, strelka_shared.hh}`,
  `starling_common/{starling_indel_call_pprob_digt.cpp, starling_indel_error_prob.cpp, starling_indel_report_info.cpp,
  starling_read_align_score_indels.cpp, starling_read_align_score.cpp, starling_shared.{hh,cpp}, indel.hh,
  indel_util.cpp}`, `blt_common/ref_context.cpp`, `blt_util/{seq_util.cpp,prob_util.hh,qscore.hh}`. Tag v2.4.7:
  `bindel_diploid_theta = 0.0001`.
- https://raw.githubusercontent.com/genome-vendor/strelka/master (Strelka workflow 1.0.11 mirror):
  `src/perl/libexec/callSomaticVariants.pl` (`-genome-size`, `-indel-nonsite-match-prob 0.5`,
  `--tier2-indel-nonsite-match-prob 0.25`, `--somatic-indel-rate`, `--shared-indel-error-rate`),
  `etc/strelka_config_bwa_default.ini` (`sindelPrior 1e-6`, `sindelNoise 1e-6`, `sindelQuality_LowerBound 30`,
  `indelMaxRefRepeat 8`, `indelMaxIntHpolLength 14`), `src/perl/libexec/filterSomaticVariants.pl`.
- https://raw.githubusercontent.com/jamescasbon/PyVCF/master/vcf/test/strelka.vcf (`germlineIndelTheta=0.0001`,
  `germlineSnvTheta=0.001`, `priorSomaticIndelRate=1e-06`).
- https://academic.oup.com/bioinformatics/article/28/14/1811/218573 returned 403 on 2026-12-23; a web-search extract
  of the paper gives mu_indel = 1e-7, equal to the original code default, which is the value used.

**Numerical cross-check:** the 2012 functions compiled with stubs (g++), an independent Python transcription and
`CallStrelkaSomaticIndel` agreed exactly on 10,000 random sites (10 seeds x 1000) and on 10,000 more including
breakpoint alleles, after neutralising three slips in the original: the `-` padding entering the repeat unit of
complex alleles, per-sample (unpooled) alternate-allele support in the multiple-allele filter, and a `static`
per-read allele prior. Left in place they changed 508 repeat-field results and 18 calls of the first 10,000.

**Caller's responsibility:** candidate-indel discovery, read realignment (the per-read path likelihoods), tier and
mapping filtration, and the depth / filtered-basecall-window post-call filters.

## Addendum 2026-12: VarScan 2 somatic comparison (final audit)

Sources opened: `VarScan.v2.4.6.source.jar` from raw.githubusercontent.com/dkoboldt/varscan (net/sf/varscan/Somatic.java `comparePositions`, VarScan.java `callPosition` / `getSignificance` / `isHeterozygous` / `isHomozygous`, FishersExact.java); the paper (Koboldt 2012, Genome Res 22:568) was not opened, the algorithm is taken from the source. Defaults: `Somatic` constructor (min-coverage-normal 8, min-coverage-tumor 6, min-reads2 2, min-var-freq 0.20, p-value 0.99, somatic-p-value 0.05, min-freq-for-hom 0.75, purities 1).
Oracle: the jar compiled with javac 17 plus a driver (package net.sf.varscan) that builds pileup lines from allele counts and calls `Somatic.comparePositions`; 2,500 random sites, 300 locked in `OncologyAnalyzer_CallSomaticVarScan_Tests`. Fisher tables also checked with scipy `fisher_exact`.
Deviations: counts are taken after the caller's quality filter (VarScan filters bases while parsing the pileup); purity must be a fraction in (0, 1] (VarScan divides values above 1 by 100, with a typo that divides the tumor value by the normal purity); `IndelFilter` cannot occur (0 of 2,500; the normal is restricted to the tumor allele) and is not offered; the p-values use the library's hypergeometric tail instead of VarScan's log-factorial table (relative difference below 1e-9).
