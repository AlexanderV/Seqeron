# Evidence Artifact: PROTMOTIF-HMM-001

**Test Unit ID:** PROTMOTIF-HMM-001
**Algorithm:** Plan7 profile-HMM domain search (HMMER 3.4 `hmmsearch`)
**Date Collected:** 2026-12-23

> Earlier evidence for this code (Durbin et al. recurrences, Easel survival functions, null2, domain definition, stochastic
> traceback) is in the 2026-06-25 addenda of [PROTMOTIF-DOMAIN-001-Evidence.md](PROTMOTIF-DOMAIN-001-Evidence.md).
> This file holds the evidence of the review findings F33-F35 ([B14](../Validation/review-2026-09/B14.md)).

---

## Online Sources

### HMMER 3.4 source

**URL:** http://eddylab.org/software/hmmer/hmmer-3.4.tar.gz
**Authority rank:** 3 (reference implementation)

1. `p7_hmmfile.c` (`read_asc30hmm`): the parser stops with "bad file format" on a GA line with one number, a missing or GLOBAL
   STATS line, a LENG that differs from the number of nodes, a missing NAME and an unknown revision.
2. `modelconfig.c`, `generic_viterbi.c`, `generic_fwdback.c`: match emissions are scored against the background `bg->f`. BEGIN is
   entered once in the uniglocal profile.
3. `p7_hmm.c` (`p7_hmm_SetComposition`): the composition used here for a file without a COMPO line (`hmmsearch` 3.4 does not call it on reading: algorithm document §5.4 #3).
4. `p7_pipeline.c`: filters, null2, sequence and domain thresholds, E-values.

### HMMER 3.4 source, `hmmalign`

**URL:** https://raw.githubusercontent.com/EddyRivasLab/hmmer/hmmer-3.4/src/ (`hmmalign.c`, `tracealign.c`, `modelconfig.c`,
`p7_alidisplay.c`, `generic_fwdback.c`, `generic_decoding.c`, `generic_optacc.c`, `impl_sse/{p7_oprofile,decoding,optacc}.c`)
**Authority rank:** 3 (reference implementation); accessed 2026-12-25

1. `p7_tracealign_computeTraces`: `p7_ProfileConfig(..., p7_UNILOCAL)`, `p7_oprofile_ReconfigLength(om, sq->n)`, Forward, Backward,
   `p7_Decoding`, `p7_OptimalAccuracy`, `p7_OATrace`; on `eslERANGE` of the decoding the generic routines `p7_GForward`,
   `p7_GBackward`, `p7_GDecoding`, `p7_GOptimalAccuracy`, `p7_GOATrace`.
2. `p7_alidisplay_EncodePostProb`: `p + 0.05 >= 1.0 ? '*' : (char)((p + 0.05) * 10.0) + '0'`.

### HMMER User's Guide 3.4 (`formats.tex`)

**Authority rank:** 2 (specification)

1. COMPO belongs to the filter null model, not to the score.
2. `GA <f> <f>`: a sequence and a domain threshold.
3. STATS: all three lines or none.

### Easel `esl_alphabet.c` (`create_amino`)

**Authority rank:** 3. U is scored as C, O as K.

### InterPro API (Pfam)

**Authority rank:** 5. PF00018.35 and PF00595.30 as served have the parameters of the bundled files (only the DATE and SM lines
differ). PF00400 is served as version .40; the bundled .39 is an older genuine release. Pfam is CC0.

---

## Findings

| Finding | Defect | Repro | HMMER 3.4 |
|---------|--------|-------|-----------|
| F33 | The bundled-profile methods scored the whole protein with the glocal model, a 10-bit cut-off and `STATS LOCAL` E-values | Human SRC (P12931): no SH3 domain | Envelope 90-137, 62.0 bits, i-Evalue 1.6e-18 (Z = 1000) |
| F34 | The glocal score used COMPO as the null model and let BEGIN be entered after any residue | SRC against PF00018: -29.07 nats | -340.94 nats |
| F35 | The parser accepted invalid files | 10 malformed variants | All 10 stop `hmmsearch` |

The parser is stricter than `hmmsearch` in two cases: lambda <= 0, and a negative or NaN -ln p.

---

## Reference cross-check

| Data | Reference | Result |
|------|-----------|--------|
| 69 proteins × 3 profiles, `--cut_ga -Z 1000` | `hmmsearch` 3.4 | 135 domains, same envelopes |
| the same, `-T 10 --domT 10` | `hmmsearch` 3.4 | 141 domains, same envelopes |
| the same, `--max` | `hmmsearch` 3.4 | 270 domains, same envelopes |
| all three runs | printed values | scores within 0.06 bit, E-values within 6 % |
| the same 207 pairs, glocal Viterbi and Forward | `p7_GViterbi`, `p7_GForward` | equal within HMMER's float32 rounding |

The 69 sequences are 61 human UniProt entries, the test domains, copies with ambiguity codes, and homopolymers.

**Oracles:** `tools/review/oracles/B14/hmmer_bundled_domains_oracle.py`, `tools/review/oracles/B14/hmmer_glocal_oracle.c`.
**Frozen output:** `plan7_bundled_hmmsearch_oracle.jsonl.gz`, `plan7_glocal_oracle.jsonl.gz` in `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Profile/`.

**Domain definition on repeat-rich targets (F2193, closed in B14 WP9):** 8 of 12,245 comparisons got another domain definition than
`hmmsearch` 3.4. There were two causes:

| cause | targets | proof |
|---|---|---|
| the stochastic traceback read a double-precision Forward matrix; `hmmsearch` reads a single-precision one | envelopes of `f1_t49`, `f0_t275`, `f0_t331`, `f5_t99`, `f5_t331`; null2 (from the same traces) of `f4_t307`, `f6_t19` | in `hmmer-3.4` itself, replacing only the region's Forward matrix by the same recursion in double precision moves the first envelope of `f1_t49` from 1-155 to 1-154 (the old output here): traces 0 to 136 are equal, trace 137 is the first that differs. Of 3,200 targets, 28 get other traces this way, exactly those five other envelopes, and `f4_t307` and `f6_t19` another null2 (0.03 and 0.58 nats) |
| clusters were compared for domination before they were sorted by start point; `p7_spensemble_Cluster` sorts first, so on equal posteriors the earlier one is dropped | `f1_t355` | sorting first, with the double matrix kept, gives the `hmmsearch` envelope 21-58 |

The domain definition now runs in the operation order of `impl_sse`. Against the instrumented build, 2,554 regions have the same matrix
bytes and sampled traces, and 23,198 envelopes the same scores (as `float` bits) and alignments.

**Oracle:** `tools/review/oracles/B14/hmmer_region_trace_oracle.py`; sources: hmmer-3.4 `src/impl_sse/{fwdback,decoding,stotrace,null2,optacc,p7_oprofile}.c`,
`src/{p7_domaindef,p7_spensemble,p7_pipeline,modelconfig,logsum}.c`, `easel/{esl_sse,esl_vectorops,esl_random,esl_alphabet}.c`.
**Test:** `Plan7ProfileHmm_SseTraceback_Tests`.

**Filter cascade (B14 R2-6):** the Forward stage and the bias filter were computed in double precision, `hmmsearch` computes them in `float`, so a
P-value next to a threshold could be decided the other way. Now 537 pairs (300 artificial, 207 bundled profile × protein, 30 with ambiguity codes)
give the floats of HMMER 3.4. 1,422 checks with `hmmsearch`, `--F1` or `--F3` equal to a P-value, and to the next smaller `double`, confirm the decisions.
The strict comparison also showed that `p7_SSVFilter`, which runs before `p7_MSVFilter`, counts the empty diagonal: a target of X only gets 1/3 bit
more than the MSV recurrence alone gives.
**Oracle:** `tools/review/oracles/B14/hmmer_filter_thresholds_oracle.py`, `hmmer_filter_scores_oracle.c`; frozen output `plan7_filters_sse_oracle.jsonl.gz`.
**Test:** `Plan7ProfileHmm_FilterSinglePrecision_Tests`.

---

## Tests

`ProteinMotifFinder_BundledHmmsearchReal_Tests` locks the cross-check. The requirement list is in
[PROTMOTIF-HMM-001.md](../../tests/TestSpecs/PROTMOTIF-HMM-001.md) §6.

---

## `hmmalign` cross-check

`tools/review/oracles/B14/hmmalign_oracle.py` (HMMER 3.4 binaries, Debian 3.4+dfsg-2) compares `AlignSequence` with the
`hmmalign --outformat Pfam` row of each sequence (match columns, residues of the aligned region, PP codes): no difference for
the bundled Pfam profiles and random `hmmbuild` profiles (runs `60 1`: 108 profiles, 3,024 pairs; `120 2`: 168 / 4,702;
`120 3`: 168 / 4,698; `120 4`: 168 / 4,701). Run `60 1` takes the generic fallback 249 times. `hmmalign` aborts
("forward score underflow") on a sequence of `*` only; `AlignSequence` returns `null`.
`Plan7ProfileHmm_AlignSequence_Tests` locks rows printed by the binary.

---

## References

1. HMMER 3.4. http://hmmer.org/
2. Eddy SR. HMMER User's Guide, version 3.4 (2023). http://eddylab.org/software/hmmer/Userguide.pdf
3. Eddy SR (2011). Accelerated Profile HMM Searches. PLoS Comput Biol 7:e1002195. https://doi.org/10.1371/journal.pcbi.1002195
4. Mistry J et al. (2021). Pfam: The protein families database in 2021. Nucleic Acids Res 49:D412-D419. https://doi.org/10.1093/nar/gkaa913

---

## Change History

- **2026-12-23**: Created (review batch B14, F33-F35).
- **2026-12-25**: Added `hmmalign` (`AlignSequence`, R7-1).
