# Profile-HMM Domain Detection (Plan7)

| Field | Value |
|-------|-------|
| Algorithm Group | ProteinMotif |
| Test Unit ID | PROTMOTIF-HMM-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

A faithful Plan7 profile hidden Markov model (the HMMER3 architecture) scorer that detects
protein domains lacking any deterministic PROSITE pattern — SH3 (Pfam PF00018), PDZ (PF00595)
and WD40 (PF00400) — by scoring a query against bundled, CC0-licensed Pfam profile HMMs. It is
an **opt-in** path: the existing exact PROSITE-pattern `FindDomains` and its defaults are
unchanged. The bundled-profile methods (`FindDomainsByHmm`, `FindDomainHitsByHmm`, `ScoreDomainHmm`,
`ScoreDomainHmmEValue`, `FindDomainEnvelopes`) report what `hmmsearch` 3.4 reports: one hit per domain
envelope, null2-corrected bit scores, i-Evalues and the Pfam gathering thresholds. The engine also
exposes the glocal core-model Viterbi / Forward log-odds (`ViterbiScore`, `ForwardScore`) for an
already excised domain. The P-value / E-value layer reads the profile's `STATS LOCAL` calibration lines
and applies the HMMER significance statistics — a Gumbel survival function for MSV/Viterbi bit scores
and an exponential-tail survival function for Forward bit scores, with `E = P·Z` — exactly as the
Easel/HMMER survival functions compute them (see §2.3).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Many protein domains are defined by a curated multiple alignment summarised as a **profile HMM**,
not a short consensus pattern [1][4]. A profile HMM has, per alignment column (node), a Match (M)
state with position-specific residue-emission probabilities, an Insert (I) state for residues
between consensus columns, and a Delete (D) state for skipped columns; a mute Begin (B) and End
(E) flank the chain [2][3]. Pfam builds such HMMs with HMMER `hmmbuild` [4].

### 2.2 Core Model

**HMMER3/f file storage** [2, "HMMER profile HMM files"]: all probability parameters are stored
as **negative natural-log probabilities** to five decimals (e.g. probability 0.25 → −ln 0.25 =
1.38629); a zero probability is stored as `*`. For `ALPH amino` the alphabet size K = 20 in order
`ACDEFGHIKLMNPQRSTVWY`. The optional `COMPO` line holds the model's mean match-state composition; HMMER uses
it only for the *filter null* model of the bias filter [2, "COMPO"]. It is **not** the null1
background, which is the fixed `p7_AminoFrequencies`. Without the line the composition is computed from
the model (`p7_hmm_SetComposition`). Each node has three lines: match emissions
(prefixed by node number), insert emissions, and 7 state transitions in the order
`Mk→Mk+1, Mk→Ik, Mk→Dk+1, Ik→Mk+1, Ik→Ik, Dk→Mk+1, Dk→Dk+1` [2, "State transition line"]. The
first two body lines after the optional `COMPO` are the BEGIN node: insert-0 emissions, then the
transitions `B→M1, B→I0, B→D1, I0→M1, I0→I0, 0.0, *` [2, "main model section"].

**Bit score** [2, "Null model"]: a HMMER bit score is the log of the ratio of the sequence's
probability under the profile (homology hypothesis) over its probability under the null model
(non-homology). The null model is a one-state i.i.d. background; emission probabilities are turned
into odds ratios against it. Match log-odds for residue `x` at state `k` is `log(p_k(x) / f_x)`
where `f_x` is the background frequency [3, "Scoring system for Profile HMM"].

**Viterbi log-odds recurrence** (Durbin et al. 1998, §5.4; Stanford CS273 lecture 7 [3]), with
emissions as log-odds against background `q`. Durbin's general profile HMM also has I→D and D→I
transitions; Plan7 has neither (7 transitions per node), so those two terms are absent:

```
V^M_j(i) = log(e_Mj(x_i)/q_xi) + max{ V^M_{j-1}(i-1) + log a_{M(j-1)M(j)},
                                       V^I_{j-1}(i-1) + log a_{I(j-1)M(j)},
                                       V^D_{j-1}(i-1) + log a_{D(j-1)M(j)} }
V^I_j(i) = log(e_Ij(x_i)/q_xi) + max{ V^M_j(i-1) + log a_{M(j)I(j)},
                                       V^I_j(i-1) + log a_{I(j)I(j)} }
V^D_j(i) =                       max{ V^M_{j-1}(i)  + log a_{M(j-1)D(j)},
                                       V^D_{j-1}(i)  + log a_{D(j-1)D(j)} }
```

The Forward recurrence is identical with `max` replaced by log-sum-exp [3, Durbin §3.6/§5.4].
Boundary: BEGIN has score 0 before the first residue only, so every residue is emitted by the core
model (`generic_viterbi.c` on a `p7_UNIGLOCAL` profile of target length 0).

### 2.3 E-value / P-value statistics

**STATS calibration lines** [2, HMM file format]: `STATS <s1> <s2> <f1> <f2>` — "`<f1>` and `<f2>`
are two real-valued parameters controlling location and slope of each distribution, respectively;
µ and λ for Gumbel distributions for MSV and Viterbi scores, and τ and λ for exponential tails for
Forward scores. λ values must be positive. All three lines or none of them must be present; when
all three are present, the model is considered to be calibrated for E-value statistics." All
parameters are in **bits** (HMMER reports scores in bits; λ ≈ log 2) [2][5].

**Distributions** [5, Eddy 2008]: Viterbi (and MSV) bit scores are **Gumbel** (Type-I extreme
value) distributed; the high-scoring tail of **Forward** scores is **exponentially** distributed,
both with parametric λ = log 2. The survival functions (P-value = P(S ≥ x)) are taken verbatim from
the Easel library used by HMMER:

```
Gumbel       P(S ≥ x) = 1 − exp(−exp(−λ(x − μ)))          [esl_gumbel_surv; with the |ey|<5e-9
                                                            tail branch returning exp(−λ(x−μ))]
Exponential  P(S ≥ x) = exp(−λ(x − τ))   (= 1 for x < τ)  [esl_exp_surv]
```

**E-value** [2, tutorial]: `E = P · Z`, where Z is the number of target sequences searched — a hit
"would be expected to happen Z times as often" (worked example: `1.2e-16 × 539165 = 6.47e-11`).

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-HMM-01 | Forward score ≥ Viterbi score (same units) | Forward sums (log-sum-exp) over all paths including the single optimal one [3]. |
| INV-HMM-02 | A true-domain sequence scores strictly above a non-domain sequence of similar length | Log-odds is positive when the profile explains the sequence better than the background [2]. |
| INV-HMM-03 | Scoring is deterministic | The DP has no randomness; identical inputs give identical scores. |
| INV-HMM-04 | A `*` (zero-probability) parameter maps to −∞ in log space and propagates (the path is forbidden) | −ln 0 = +∞ stored; negated to −∞ log-prob [2]. |
| INV-HMM-05 | E-value is monotone decreasing in bit score and exactly linear in Z (`E = P·Z`) | Gumbel/exponential survival is strictly decreasing in x; the E-value multiplies P by Z [2][5]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `proteinSequence` | `string` | required | Amino-acid sequence | Case-insensitive; U = C, O = K, B/J/Z/X = expected log-odds over their members (Easel); other symbols neutral |
| `minBitScore` | `double` | Pfam GA1 / GA2 when omitted | Minimum sequence **and** domain bit score (`hmmsearch -T x --domT x`); omitted = `--cut_ga` | bits |
| `accession` | `string` | required (`ScoreDomainHmm`) | Bundled Pfam accession | `PF00018`, `PF00595`, or `PF00400` |
| `databaseSize` (Z) | `double` | 1.0 | Number of target sequences searched (E-value scaling) | ≥ 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ProteinDomain.Score` | `double` | `hmmsearch` domain bit score |
| `ProteinDomain.Start/End` | `int` | domain envelope, 0-based inclusive (`hmmsearch` env from/to minus 1) |
| `ProteinDomainHit.EValue` | `double` | i-Evalue of the domain (`P·Z`, Forward exponential tail) |
| `ScoreDomainHmm` return | `double` | `hmmsearch --max` full-sequence bit score for the one profile |
| `ScoreDomainHmmEValue` return | `(double BitScore, double EValue)` | full-sequence bit score + E-value |
| `Plan7ProfileHmm.Statistics` | `ScoreStatistics?` | parsed `STATS LOCAL` µ/λ/τ (null if uncalibrated) |

### 3.3 Preconditions and Validation

Null/empty sequence → empty result (`FindDomainsByHmm`) or `ArgumentNullException`
(`ScoreDomainHmm`/`Plan7ProfileHmm.Parse`). Unknown accession → `ArgumentException`. A profile
that `hmmsearch` 3.4 rejects as "bad file format" → `FormatException`: not HMMER3/a-f, not `ALPH amino` (unless nucleotide profiles are asked for, section 5.5),
no NAME / LENG, a GA/TC/NC line without two numbers, an incomplete or non-LOCAL `STATS` block,
more or fewer nodes than LENG. Also rejected, although `hmmsearch` runs such files: λ ≤ 0 (the guide requires
positive values) and negative or NaN −ln p fields (P > 1). A missing `COMPO` line or final `//` is accepted, as in `hmmsearch`.
Negative or NaN Z → `ArgumentOutOfRangeException`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Parse the HMMER3/f profile: header (NAME/ACC/LENG/ALPH/GA/TC/NC/STATS), `COMPO`, BEGIN node,
   then per-node match/insert emissions and 7 transitions. Convert stored −ln probabilities to ln.
2. `FindDomainsByHmm` / `FindDomainHitsByHmm` run `HmmSearch` (filter cascade, local multihit Forward,
   envelope decomposition, null2, thresholds; §5.3) for each bundled profile and report the envelopes.
3. `ViterbiScore` / `ForwardScore` run the glocal DP of §2.2 over nodes 1..M and residues 1..n with
   log-odds against `p7_AminoFrequencies`; the score at E (from M_M / D_M) is in nats.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Viterbi / Forward | O(n·M) | O(M) | n = sequence length, M = profile length; two-row DP |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [Plan7ProfileHmm.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7ProfileHmm.cs),
[ProteinMotifFinder.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs)

- `Plan7ProfileHmm.Parse(...)`: parses the first HMMER3 ASCII profile of a text; `ParseAll(reader)`: every profile of a multi-profile file.
- `Plan7ProfileHmm.ViterbiScore(seq)` / `ForwardScore(seq)`: glocal log-odds score in nats of an excised domain (the flanks of a longer protein are charged as insertions, so it does not find domains).
- `Plan7ProfileHmm.LocalForwardScore(seq)`: HMMER local-multihit Forward score (nats).
- `Plan7ProfileHmm.LocalForwardBitScore(seq)`: local-multihit Forward bit score = HMMER `pre_score`.
- `Plan7ProfileHmm.Null2BiasBits(seq)`: the null2 biased-composition correction in bits (HMMER `bias`).
- `Plan7ProfileHmm.HmmSearchBitScore(seq)`: null2-corrected per-sequence bit score = `pre_score − bias`.
  Whole-sequence-null2 approximation (within 0.1 bit of real hmmsearch 3.4 on 101 of 163 sequences). The score `hmmsearch` reports - and the one the BUSCO / profile-completeness callers use - is `SearchSequence(seq).BitScore` = `max(seq_score, sum_score)` with the null2 of the domain envelopes (`HmmSearchSequenceBitScore` and `SearchSequence`: 163 of 163 within 0.05 bit since R13, F1090-F1092; 153 of 163 before: the 10 residual rows of F983 were the null2 of multi-domain regions, see the ensemble null2 below).
- `Plan7ProfileHmm.ViterbiPValue/MsvPValue/ForwardPValue(bits)`, `ViterbiEValue/ForwardEValue(bits, Z)`,
  and static `GumbelSurvival/ExponentialSurvival/EValue`: STATS-based significance (opt-in).
- `Plan7ProfileHmm.AlignSequence(seq)`: the whole-sequence alignment of HMMER `hmmalign` (match / insert / delete path,
  posterior-probability codes and the model's match columns); no domain definition and no score threshold.
- `ProteinMotifFinder.FindDomainsByHmm(seq)`: SH3/PDZ/WD40 domains = `hmmsearch --cut_ga`; `(seq, minBitScore)` = `-T x --domT x`.
- `ProteinMotifFinder.FindDomainHitsByHmm(seq, Z)` / `(seq, Z, minBitScore)`: the same domains with i-Evalues.
- `ProteinMotifFinder.ScoreDomainHmm(seq, accession)`: full-sequence bit score for one bundled profile.
- `ProteinMotifFinder.ScoreDomainHmmEValue(seq, accession, Z)`: full-sequence bit score + E-value.
- `ProteinMotifFinder.GetBundledDomainProfile(accession)`: the parsed bundled profile.
- `Plan7ProfileHmm.FindDomains(seq[, clusterOverlapping])`: **opt-in** HMMER `p7_domaindef`
  multi-domain envelope decomposition — returns one `DomainEnvelope` (env coords + null2-corrected
  bit score + i-Evalue) per domain. `clusterOverlapping` (default `true`) resolves a region flagged
  multi-domain by the `rt3` test via stochastic-traceback clustering (`region_trace_ensemble`); set
  `false` to keep the prior behaviour (such a region emitted as a single envelope). A region whose
  ensemble holds no cluster of posterior >= 0.25 yields no envelope, as in hmmsearch (F2000; `nc = 0`
  in `p7_domaindef_ByPosteriorHeuristics`, the sequence is then not reported).
- `ProteinMotifFinder.FindDomainEnvelopes(seq[, minBitScore])` / `FindDomainEnvelopes(seq, accession)`:
  decompose a protein into per-domain envelope hits against the bundled / one named profile.

Bundled CC0 profiles: [Resources/](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Resources/) (PF00018/PF00595/PF00400).

### 5.2 Current Behavior

Profiles are loaded lazily once and cached. Insert emissions are scored with their stored
log-odds (HMMER sets these ≈ background, so the contribution is ≈ 0). Forward uses log-sum-exp for
numerical stability. The suffix tree was **not** used: this is a scoring-based DP alignment, not an
exact-substring search, so the repository suffix tree does not apply.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- HMMER3 ASCII parsing (revisions a-f): −ln-probability storage, `*` → −∞, K=20 `ACDEFGHIKLMNPQRSTVWY`,
  BEGIN node, 7-transition node layout, multi-profile files; the ten malformed variants of
  `Parse_FormatViolation_ThrowsFormatException` also stop `hmmsearch` 3.4 [2].
- **Bundled-profile facade = `hmmsearch` 3.4:** 69 proteins × 3 profiles, 135 domains with `--cut_ga`, 141 with
  `-T 10 --domT 10`, 270 with `--max`: same domains, envelopes, scores and E-values
  (`hmmer_bundled_domains_oracle.py`, `ProteinMotifFinder_BundledHmmsearchReal_Tests`).
- Glocal scores = `p7_GViterbi` / `p7_GForward` on the uniglocal core profile for the same 207 pairs, within
  HMMER's float rounding (`hmmer_glocal_oracle.c`; `p7_ProfileConfig` replaces two parameters, which the
  oracle puts back to the values of the file: insert emissions and B→M1).
- Plan7 glocal Viterbi and Forward log-odds recurrences with match/insert/delete states [3].
- Bit score = log-odds (nats) / ln 2 against the null background [2][3].
- `STATS LOCAL MSV/VITERBI/FORWARD` parsing into µ/λ/τ; Gumbel survival for MSV/Viterbi and
  exponential-tail survival for Forward, verbatim from Easel's `esl_gumbel_surv` / `esl_exp_surv`
  (including the `|ey|<5e-9` Gumbel tail branch), and `E = P·Z` [2][5][6][7].
- **HMMER acceleration filters (opt-in `Plan7SearchOptions`, R4-WP11b, A21-37, F590):** `MsvScore` (`generic_msv.c` `p7_GMSV`, ungapped
  local multihit, `nu = 2`), `LocalViterbiScore` (`p7_GViterbi`, local multihit), `BiasFilterScore` (`p7_bg_FilterScore`: two-state filter
  HMM, `L1 = M/8`, `pi = (0.999, 0.001)`, rescaled Forward of `esl_hmm_Forward` plus the null1 length term) and the cascade of `p7_Pipeline`
  in `RunHmmerFilters` / `SearchSequence(sequence, options)`: MSV P <= F1 (0.02), bias-filtered MSV P <= F1, Viterbi P <= F2 (1e-3; skipped
  when the MSV P is already <= F2), Forward against the filter null P <= F3 (1e-5); thresholds from the STATS lines, `Plan7SearchOptions.Max` = `--max`.
  The plain `SearchSequence(sequence)` is unchanged (no filters). Since R22c (F2190-F2191) the cascade thresholds the integer SSE filters, not the generic float
  routines: `MsvFilterScore` is `p7_MSVFilter` / `p7_SSVFilter` (8-bit, 1/3-bit units, base 190, N/C/J loops = -3 nats; equal to the real binary within 0.005 bit on ten
  tandem-repeat targets, where the generic MSV is up to 6 bits higher) and `ViterbiFilterScore` is `p7_ViterbiFilter` (16-bit, 1/500-bit units, lazy-F rule); `MsvScore` and
  `LocalViterbiScore` keep their generic meaning. Oracle `plan7_filters_oracle.py` (150/150); against the real
  `hmmsearch` 3.4 the cascade lists exactly the same targets in every configuration measured (R16-WP18: 96 runs, see the `HmmSearch` bullet below).
- **`hmmsearch` thresholds over a target set (R16-WP18, F1530-F1534):** `Plan7ProfileHmm.HmmSearch(targets, HmmSearchOptions)` = `p7_Pipeline` per target (filter cascade, `SearchSequence`)
  + `p7_tophits_Threshold`: `-E`/`-T` (sequence reporting), `--domE`/`--domT`, `--incE`/`--incT`, `--incdomE`/`--incdomT`, `-Z`/`--domZ`, `--cut_ga`/`--cut_tc`/`--cut_nc`
  (`GatheringCutoff`/`TrustedCutoff`/`NoiseCutoff` parsed from the two numbers of the GA/TC/NC lines; absent line = HMMER's "bit thresholds unavailable" error), `--F1/--F2/--F3`, `--nobias`.
  Z = number of targets, domZ = number of reported sequences (`p7_ZSETBY_NTARGETS`), E-value = `P x Z`, c-Evalue = `P x domZ`, i-Evalue = `P x Z`; with a model cutoff the domain
  thresholds apply to the bit score and a domain is included even when its sequence is not (`p7_Pipeline`), otherwise a domain is included only inside an included sequence.
  Oracle `hmmer_default_oracle.py` (real hmmsearch 3.4, no `--max`, bias filter on, default filter cascade): 8 families x 80 targets (homologs, fragments, flanked, 2- and 3-domain,
  biased composition) x 12 option sets = 96 runs: **4517 reported sequences and 7108 reported domains, 0 differences** in the reported set, sequence score / bias / E-value, domain
  score / bias / c-Evalue / i-Evalue / envelope / alignment / HMM coordinates, '!'/'?' flag and domZ (`Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests`).
- **HMMER `hmmsearch` scoring layer**: the **local-multihit** Forward
  score (occupancy-weighted local entry `t(B→M_k)=occ[k]/Σ occ[i]·(M−i+1)`, local exit `esc=0` for
  all k, multihit E→{C,J} split `−ln 2`, length config `pmove=(2+nj)/(L+2+nj)`), scored against
  HMMER's standard amino background (`p7_AminoFrequencies`, not COMPO), and the **null2
  biased-composition correction** by posterior expectation (Forward/Backward/decoding +
  `p7_GNull2_ByExpectation`), giving `score = (fwd − (nullsc + seqbias))/ln 2` with
  `seqbias = logsumexp(0, ln(1/256) + Σ ln null2[x_i])` [8][9][10][11][12][13][14]. **Verified to
  hmmsearch (pyhmmer 0.12.1):** local-multihit `pre_score` reproduces hmmsearch to ~1e-5 bits for
  PF00018/PF00595/PF00400 (68.709740 / 84.862930 / 213.411926); the null2 `bias` reproduces
  hmmsearch's reported single-domain bias to 3e-5 bits (SH3 envelope 0.025574).
- **Opt-in HMMER multi-domain envelope decomposition** (`p7_domaindef`; defaults unchanged):
  multihit Forward+Backward + posterior decoding to `mocc`/`btot`/`etot` (`p7_GDomainDecoding`:
  `btot[i]=btot[i-1]+P(B@i-1)`, `etot[i]=etot[i-1]+P(E@i)`, `mocc[i]=1−(N/J/C residue posteriors)`);
  region identification by the `rt1=0.25` trigger / `rt2=0.10` flank bound; the `is_multidomain_region`
  `rt3=0.20` test; per-envelope rescore in **unihit** mode at the full length n with per-domain bit
  score `(envsc + (n−Ld)·ln(n/(n+3)) − (nullsc + dombias))/ln 2`,
  `dombias = logsumexp(0, ln(1/256) + Σ ln null2[x])`, and i-Evalue `= Z·exp(−λ(score−τ))`
  [31][32][13][22]. **Verified to hmmsearch (pyhmmer 0.12.1):** the GBB1_HUMAN 7-blade WD40
  β-propeller (PF00400, L=340) decomposes into the **same 7 envelopes** (env 45-83, 87-125, 133-170,
  174-212, 216-254, 259-298, 303-340) with per-domain scores matching to ≈1e-3 bits and i-Evalues to
  ≥3 sig figs; a single SH3 domain gives one envelope (3-50, 68.54 bits).
- **Opt-in stochastic-traceback clustering of closely-overlapping multi-domain regions**
  (`region_trace_ensemble` → `p7_spensemble_Cluster`; default `clusterOverlapping=true`): for a region
  the `rt3` test flags multi-domain, sample `nsamples=200` stochastic tracebacks of the region's
  multihit Forward matrix (`impl_sse/stotrace.c` `p7_StochasticTrace`: backward walk normalising the predecessor
  probabilities with `esl_vec_FNorm` and sampling via `esl_rnd_FChoose` over a verbatim port of Easel's fixed-seed LCG
  RNG, `--seed 42`), index each into `B..E` segment pairs (`p7_trace_Index`), single-linkage-cluster the
  ensemble (`link_spsamples`: ≥0.8 overlap of the smaller segment in seq+hmm, start/end within 4
  diagonals), keep clusters with posterior ≥0.25, take consensus endpoints (widest with frequency ≥
  `ceil(ninc·0.02)`), drop dominated clusters (≥0.8 mutual overlap), and rescore each consensus envelope
  by the per-domain path [31][34][35][36][37][38][39]; **the null2 of such a region is the one `region_trace_ensemble` leaves in `ddef->n2sc`** (R13, F1090-F1092): per sampled trace and per sampled `B..E` domain `p7_Null2_ByTrace` (`impl_sse/null2.c`: usage of the emitting M / I states of the trace segment over the domain length, an insert counted on the match slot of its node as the SSE code does, odds `Σ_k usage_k/Ld · rfv`), residues outside the sampled domains +1 (the loop bound is `<= sqfrom`, so the first residue of a sampled domain counts as outside), `n2sc[pos] = ln(mean over the 200 samples)` over the whole region `i..j`; each envelope's `domcorrection` is the sum of that region-wide `n2sc` (`null2_is_done = TRUE`) and the sequence bias sums `n2sc` over all residues including those of the region outside every envelope. A single-domain region keeps the per-envelope `p7_Null2_ByExpectation`. The SSE sampler draws the E state in the **striped order** of the matrix (`impl_sse/stotrace.c` `select_e`: for each stripe q the match cells `k = r·Q+q+1`, r = 0..3, then the delete cells; Q = max(2, (M−1)/4+1)), not in node order as `generic_stotrace.c`; with that order the sampled traces, and so the n2sc, equal hmmsearch's (all 10 F983 rows: sequence score and every domain's score and bias within 0.05 bit). **Verified to hmmsearch
  (pyhmmer 0.12.1):** a closely-overlapping tandem-SH3 construct (two SH3 cores with the first truncated)
  splits into the **same overlapping envelopes** — trim=4 → 1-46 / 45-92; trim=12 → 1-37 / 37-84;
  trim=16 → 1-33 / 33-80 — envelope coordinates **exact**, per-domain scores within ~0.06 bits; the
  ensemble is deterministic (fixed-seed LCG, reproducible across runs).

- **Single-precision domain definition** (`Plan7ProfileHmm.SseProfile.cs`): the search path (`FindDomains`, `FindDomainHits`,
  `SearchSequence`, `HmmSearch`) computes `p7_ForwardParser` / `p7_BackwardParser` / `p7_DomainDecoding`, `p7_Forward`, `p7_Backward`,
  `p7_Decoding`, `p7_StochasticTrace`, `p7_Null2_ByTrace`, `p7_Null2_ByExpectation`, `p7_OptimalAccuracy` and `p7_OATrace` in the
  operation order of `impl_sse` (striped `float` vectors, row scale factors, `esl_sse_expf`). This is necessary, not a speed-up only: a random
  roll within one rounding error of a path boundary changes every later sampled trace. **Measured (F2193):** against `hmmer-3.4` instrumented to print
  its matrices and traces (`tools/review/oracles/B14/hmmer_region_trace_oracle.py`), two corpora of 3,200 repeat-rich targets each (one with
  B, J, Z, X, O, U) give the same Forward matrix bytes and sampled segments in all 2,554 multi-domain regions, and the same envelope,
  envelope score, bias sum and alignment in all 23,198 envelopes. The stand-alone scores (`LocalForwardScore`, `HmmSearchBitScore`, the glocal scores)
  stay in double precision.
- **Single-precision filter cascade** (`RunHmmerFilters`, `MsvFilterScore`, `BiasFilterScore`, `ViterbiFilterScore`): all scores are the `float`
  values of `p7_pipeline.c`; the Forward stage is `p7_ForwardParser` in the operation order above. The threshold decision therefore equals
  `hmmsearch` 3.4 also for a P-value next to `--F1` or `--F3`. **Measured:** 537 (profile, target) pairs give the same filter score floats
  as the HMMER 3.4 functions, and in 1,422 checks with the `hmmsearch` binary the target passes with `--F1` or `--F3` set to its P-value and fails
  at the next smaller `double` (`tools/review/oracles/B14/hmmer_filter_thresholds_oracle.py`).

- **`hmmalign` (`AlignSequence`)** follows `tracealign.c` `p7_tracealign_computeTraces`: the profile is configured unihit local
  (`p7_UNILOCAL`, `nj = 0`) with the length model at the sequence length, `p7_Forward`, `p7_Backward` and `p7_Decoding` run over the
  whole sequence, then `p7_OptimalAccuracy` and `p7_OATrace` (the same single-precision code as the domain alignments). When
  `p7_Decoding` returns `eslERANGE` (the posterior scale product overflows, typically with two or more strong domains) HMMER
  switches to the generic log-space routines; `Plan7ProfileHmm.GenericAlignment.cs` reproduces `p7_GForward`, `p7_GBackward`,
  `p7_GDecoding`, `p7_GOptimalAccuracy` and `p7_GOATrace` for that case. A sequence that no path emits returns `null` (`hmmalign`
  aborts on it). The result is one pass through the model: with several copies of a domain it is not a list of domains
  (use `FindDomainHits` / `SearchSequence` for that). **Measured:** equal rows (match columns, inserted residues, PP codes)
  against the `hmmalign` 3.4 binary on every pair of `tools/review/oracles/B14/hmmalign_oracle.py`, generic fallback included.

**Intentionally simplified:**

- None in the search path. `HmmSearchBitScore` is a whole-sequence-null2 approximation (§5.1); the facade
  does not use it when a domain is defined.

**Not implemented:**

- The full Pfam library beyond the three bundled (caller-supplied `.hmm`) profiles is out of scope.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | `ViterbiScore` / `ForwardScore` are glocal; HMMER3 programs score locally only | Design | valid for excised domains; GA thresholds and `STATS LOCAL` do not apply to them | accepted | §5.1 |
| 2 | Multi-domain envelope decomposition is opt-in (`FindDomains`); clustering of overlapping-domain regions is on by default (`clusterOverlapping=true`) | Design | same envelopes, alignments and scores as x86-64 `hmmsearch` 3.4 | accepted | §5.3 "Implemented"/"Not implemented"; §6.2 |
| 3 | Bias filter of a profile without a `COMPO` line | Deviation from `hmmsearch` 3.4 | bias filter score, only for such files (`hmmbuild` always writes the line) | accepted | here the composition `p7_hmm_SetComposition` would store; `hmmsearch` does not call it on reading and uses the unset placeholder −1 as the probability of every residue |
| 4 | Glocal scores use the file's insert emissions and B→M1 | Deviation from unmodified HMMER core profile (`p7_ProfileConfig` replaces both) | small score difference against `p7_GViterbi` / `p7_GForward` | accepted | §6; `hmmer_glocal_oracle.c` puts the file values back before comparing |

### 5.5 Single-sequence models and nucleotide profiles (B10 F4521, F4522, F4524)

- `Plan7ProfileHmm.BuildFromSequence(name, sequence, nucleotide, gapOpen, gapExtend)` is HMMER's `p7_SingleBuilder` (`phmmer`, `hmmbuild --singlemx`):
  BLOSUM62 / DNA1 conditional probabilities, `p7_Seqmodel` transitions, COMPO, and `p7_Calibrate` (lambda from the mean match relative entropy; MSV and
  Viterbi mu and Forward tau from random sequences drawn with the Easel LCG, seed 42). Defaults are `hmmbuild`'s gap probabilities (0.02 / 0.4,
  DNA 0.031 / 0.75). The entropy is summed as in the Easel that SPAdes 3.15.5 bundles; lambda can differ from HMMER 3.4 by one or two float ulps.
- `ParseAll(reader, allowNucleotide: true)` also reads `ALPH DNA` / `RNA` profiles (K = 4, uniform background, a single GA / TC / NC value); `Parse` and
  the one-argument `ParseAll` stay amino-acid only. `Alphabet` names the alphabet of a profile.
- `HmmSearch` re-seeds the generator for every multi-domain region (`hmmsearch`). The SPAdes matcher uses one never re-seeded generator per model
  (`do_reseeding = FALSE`), see [De_Bruijn_Graph_Assembly.md](../Assembly/De_Bruijn_Graph_Assembly.md) section 5.3.4e.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null / empty sequence | empty result / `ArgumentNullException` | contract §3.3 |
| Non-domain sequence | not reported; `ScoreDomainHmm` near or below 0 bits | below GA [2] |
| Unknown accession | `ArgumentException` | only 3 profiles bundled |
| `*` parameter on the optimal path | path forbidden (−∞) | −ln 0 [2] |
| Lower-case / mixed-case input | matched case-insensitively | implementation contract |

### 6.2 Limitations

Only three Pfam domains are bundled (SH3, PDZ, WD40); the full Pfam library is not embedded (it is
caller-supplied via the `.hmm` parser). The HMMER `hmmsearch` **bit-score pipeline is now reproduced
(opt-in) and verified against pyhmmer 0.12.1**: the local-multihit Forward `pre_score` matches
hmmsearch to ~1e-5 bits, and the null2 biased-composition `bias` matches hmmsearch's reported
single-domain value to 3e-5 bits. HMMER's automatic **multi-domain envelope decomposition**
(`p7_domaindef`) is now reproduced (opt-in `FindDomains`/`FindDomainEnvelopes`) and **verified against
pyhmmer 0.12.1**: the GBB1 7-blade WD40 β-propeller decomposes into the same 7 envelopes with
per-domain scores to ≈1e-3 bits and i-Evalues to ≥3 sig figs; a single SH3 gives one matching
envelope. The **stochastic-traceback clustering** of *closely-overlapping* domains
(`region_trace_ensemble` → `p7_spensemble_Cluster`, the path a region the `rt3` test flags as
multi-domain takes) is now also reproduced (opt-in, default on) and **verified against pyhmmer
0.12.1**: a closely-overlapping tandem-SH3 construct splits into the same overlapping envelopes
(coordinates exact, deterministic). The domain definition runs in HMMER's single-precision arithmetic, so the
sampled traces are those of `hmmsearch` (§5.3); no difference is known.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
foreach (var d in ProteinMotifFinder.FindDomainsByHmm(proteinSequence))
    Console.WriteLine($"{d.Name} {d.Accession}: {d.Score:F1} bits");

double sh3Bits = ProteinMotifFinder.ScoreDomainHmm(sh3Sequence, "PF00018");
var (bits, eValue) = ProteinMotifFinder.ScoreDomainHmmEValue(sh3Sequence, "PF00018", databaseSize: 1000);
```

**Numerical walk-through (DP arithmetic pin):** a tiny 2-match-state HMM over {A,C} with
background `qA=0.6, qC=0.4`, match emissions `M1: A=0.7,C=0.3` / `M2: A=0.2,C=0.8`, and
transitions `B→M1=0.9, M1→M2=0.8`, scoring "AC" by the path B→M1(A)→M2(C)→E:
`ln(0.7/0.6) + ln 0.9 + ln(0.8/0.4) + ln 0.8 = 0.5187937934151676` nats. The engine reproduces
this exactly (tested to 1e-9).

**E-value pin (STATS statistics):** with the bundled `PF00018_SH3_1.hmm` Viterbi STATS
`µ=−8.2932, λ=0.71923` and Forward STATS `τ=−4.5735, λ=0.71923`, at a bit score `S = 40`:
Gumbel `P = 1 − exp(−exp(−λ(S−µ))) = 8.227179545686635e-16` (Easel tail branch) → `E(Z=1000) =
8.227179545686635e-13`; exponential `P = exp(−λ(S−τ)) = 1.1943390031599535e-14` → `E(Z=1000) =
1.1943390031599535e-11`. The engine reproduces both to 1e-9 relative.

**hmmsearch local-multihit + null2 parity pin (pyhmmer 0.12.1 ground truth):** for SRC_HUMAN SH3 vs
`PF00018`, `LocalForwardBitScore = 68.7097` bits (hmmsearch `pre_score` 68.709740); the null2 bias
over the domain envelope (positions 3–50) `= 0.02554` bits (hmmsearch `bias` 0.025574); PDZ vs
`PF00595` pre = 84.8629 (hmmsearch 84.862930); WD40 vs `PF00400` pre = 213.4120 (hmmsearch
213.411926). All within single-precision rounding. A 1-node hand HMM emitting A (B→M1=1) gives
`LocalForwardScore("A") = 1.272400756045032` nats exactly.

**Multi-domain decomposition pin (pyhmmer 0.12.1 ground truth):** the GBB1_HUMAN 7-blade WD40
β-propeller (P62873, L=340) vs `PF00400` decomposes into **7** envelopes — `env_from..env_to`
(1-based) `45-83 / 87-125 / 133-170 / 174-212 / 216-254 / 259-298 / 303-340` with per-domain bit
scores `31.139467 / 19.004278 / 25.053679 / 35.552242 / 40.454269 / 23.443121 / 27.824228` and
i-Evalues `1.21e-11 / 8.41e-08 / 1.02e-09 / 4.85e-13 / 1.36e-14 / 3.31e-09 / 1.36e-10`.
`Plan7ProfileHmm.FindDomains` reproduces the envelope bounds **exactly** and the scores/i-Evalues to
the printed digits. A single SH3 (P12931, L=55) vs `PF00018`
gives **1** envelope `3-50`, score `68.540695`, i-Evalue `1.45e-23`.

```csharp
foreach (var d in ProteinMotifFinder.FindDomainEnvelopes(gbb1Sequence))
    Console.WriteLine($"{d.Name} env {d.EnvelopeStart}-{d.EnvelopeEnd}: {d.BitScore:F1} bits, E={d.IndependentEValue:E2}");
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ProteinMotifFinder_FindDomainsByHmm_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_FindDomainsByHmm_Tests.cs) — covers `INV-HMM-01`..`INV-HMM-04`, the H18 local-mode + null2 hmmsearch-parity cases, the H19 multi-domain decomposition (GBB1 7-domain / SH3 1-domain pyhmmer parity), and the H20 stochastic-traceback clustering of closely-overlapping domains (tandem-SH3 pyhmmer parity)
- Evidence: [PROTMOTIF-DOMAIN-001-Evidence.md](../../../docs/Evidence/PROTMOTIF-DOMAIN-001-Evidence.md)
- Related algorithms: [Domain_Prediction](./Domain_Prediction.md) (exact PROSITE patterns)

- Whole-sequence alignment (`hmmalign`): [Plan7ProfileHmm_AlignSequence_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/Plan7ProfileHmm_AlignSequence_Tests.cs)

## 8. References

1. Mistry J, et al. 2021. Pfam: The protein families database in 2021. *Nucleic Acids Res* 49:D412–D419. https://doi.org/10.1093/nar/gkaa913
2. Eddy SR & the HMMER team. 2023. HMMER User's Guide, v3.4. http://hmmer.org (PDF: http://eddylab.org/software/hmmer/Userguide.pdf) — "HMMER profile HMM files"; "The HMMER profile/sequence comparison pipeline".
3. Durbin R, Eddy SR, Krogh A, Mitchison G. 1998. *Biological Sequence Analysis*, Ch. 5.4 (profile-HMM Viterbi/Forward recurrences); reproduced in Stanford CS273 Lecture 7. https://web.stanford.edu/class/cs273/scribing/scribe7.pdf
4. Eddy SR. 2011. Accelerated Profile HMM Searches. *PLoS Comput Biol* 7:e1002195. https://doi.org/10.1371/journal.pcbi.1002195
5. Eddy SR. 2008. A Probabilistic Model of Local Sequence Alignment That Simplifies Statistical Significance Estimation. *PLoS Comput Biol* 4:e1000069. https://doi.org/10.1371/journal.pcbi.1000069 (PMC2396288) — Viterbi/MSV Gumbel (λ = log 2), Forward exponential tail.
6. Eddy SR & contributors. Easel `esl_gumbel.c` — `esl_gumbel_surv(x, µ, λ) = 1 − exp(−exp(−λ(x−µ)))` (survivor function). https://github.com/EddyRivasLab/easel/blob/master/esl_gumbel.c
7. Eddy SR & contributors. Easel `esl_exponential.c` — `esl_exp_surv(x, µ, λ) = exp(−λ(x−µ))`, `=1` for `x<µ`. https://github.com/EddyRivasLab/easel/blob/master/esl_exponential.c
8. HMMER `modelconfig.c` — `p7_ProfileConfig` local entry/exit (`occ[k]/Z`, `esc=0`), `p7_ReconfigLength` (`pmove=(2+nj)/(L+2+nj)`). https://github.com/EddyRivasLab/hmmer/blob/master/src/modelconfig.c
9. HMMER `p7_hmm.c` — `p7_hmm_CalculateOccupancy`. https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_hmm.c
10. HMMER `generic_fwdback.c` — `p7_GForward` / `p7_GBackward` (local `esc=0`). https://github.com/EddyRivasLab/hmmer/blob/master/src/generic_fwdback.c
11. HMMER `generic_decoding.c` — `p7_GDecoding` (posterior probabilities). https://github.com/EddyRivasLab/hmmer/blob/master/src/generic_decoding.c
12. HMMER `generic_null2.c` — `p7_GNull2_ByExpectation` (posterior-expectation null2). https://github.com/EddyRivasLab/hmmer/blob/master/src/generic_null2.c
13. HMMER `p7_domaindef.c` / `p7_pipeline.c` — per-domain `domcorrection`, `seqbias = logsum(0, ln ω + Σn2sc)`, `pre_score`, `bias`. https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_pipeline.c
14. HMMER `p7_bg.c` (`omega=1/256`, `p7_bg_NullOne`, `p1=L/(L+1)`) and `hmmer.c` (`p7_AminoFrequencies`); ground-truth scores via pyhmmer 0.12.1. https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_bg.c
22. HMMER `modelconfig.c` — `p7_ReconfigUnihit` / `p7_ReconfigMultihit` / `p7_ReconfigLength` (envelope rescore length config). https://github.com/EddyRivasLab/hmmer/blob/master/src/modelconfig.c
31. HMMER `p7_domaindef.c` — `p7_domaindef_ByPosteriorHeuristics` (region identification `rt1=0.25`/`rt2=0.10`, `is_multidomain_region` `rt3=0.20`, `region_trace_ensemble`, `rescore_isolated_domain`). https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_domaindef.c
32. HMMER `generic_decoding.c` — `p7_GDomainDecoding` (`btot`/`etot`/`mocc`). https://github.com/EddyRivasLab/hmmer/blob/master/src/generic_decoding.c
33. pyhmmer 0.12.1 — HMMER3 Cython binding; multi-domain + overlapping-domain `hmmsearch` ground truth. https://pyhmmer.readthedocs.io/
34. HMMER `generic_stotrace.c` — `p7_GStochasticTrace` (stochastic traceback of the Forward matrix). https://github.com/EddyRivasLab/hmmer/blob/master/src/generic_stotrace.c
35. HMMER `p7_spensemble.c` — `p7_spensemble_Add` / `p7_spensemble_Cluster` / `link_spsamples` (consensus envelope clustering). https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_spensemble.c
36. HMMER `p7_trace.c` — `p7_trace_Index` (split a trace into `B..E` domains). https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_trace.c
37. HMMER `p7_pipeline.c` — pipeline RNG (`esl_randomness_CreateFast(42)`, `do_reseeding`). https://github.com/EddyRivasLab/hmmer/blob/master/src/p7_pipeline.c
38. Easel `esl_cluster.c` — `esl_cluster_SingleLinkage` (generalized single-linkage clustering). https://github.com/EddyRivasLab/easel/blob/master/esl_cluster.c
39. Easel `esl_random.c` (LCG/knuth, `esl_rnd_FChoose`) + `easel.c` (`esl_mix3`). https://github.com/EddyRivasLab/easel/blob/master/esl_random.c
