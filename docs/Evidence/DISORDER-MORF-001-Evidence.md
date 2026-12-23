# Evidence Artifact: DISORDER-MORF-001

**Test Unit ID:** DISORDER-MORF-001
**Algorithm:** MoRF (Molecular Recognition Feature) Prediction
**Date Collected:** 2026-06-14

---

## Online Sources

### Mohan et al. (2006) — "Analysis of molecular recognition features (MoRFs)"

**URL:** https://pubmed.ncbi.nlm.nih.gov/16935303/
**Accessed:** 2026-06-14 (retrieved via WebFetch on the PubMed record; discovered via WebSearch query
"Mohan 2006 Analysis of molecular recognition features MoRFs intrinsically disordered J Mol Biol 362 1043")
**Authority rank:** 1 (peer-reviewed primary paper, J Mol Biol)

**Key Extracted Points:**

1. **Length range:** MoRFs are "relatively short (10-70 residues), loosely structured protein regions"
   (extracted verbatim from the retrieved PubMed record).
2. **Embedding context:** MoRFs are "short ... protein regions within longer, largely disordered sequences"
   that "undergo disorder-to-order transitions" when binding partners.
3. **Structural classification:** three types by bound conformation — α-MoRFs (form α-helices),
   β-MoRFs (form β-strands), and ι-MoRFs (irregular secondary structure).

### Wikipedia — "Molecular recognition feature" (citing primaries)

**URL:** https://en.wikipedia.org/wiki/Molecular_recognition_feature
**Accessed:** 2026-06-14 (retrieved via WebFetch; discovered via WebSearch query · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
"MoRF molecular recognition feature definition short segment order within disordered region alpha-MoRF length")
**Authority rank:** 4 (Wikipedia citing primaries — the cited primary is Mohan 2006)

**Key Extracted Points:**

1. **Definition:** MoRFs are "small (10-70 residues) intrinsically disordered regions in proteins" that
   "undergo a disorder-to-order transition upon binding to their partners".
2. **Pre-binding state:** they are "disordered prior to binding to their partners, whereas they form a
   common 3D structure after interacting".
3. **Primary citation (cited by the article):** Mohan A, Oldfield CJ, Radivojac P, Vacic V, Cortese MS,
   Dunker AK, Uversky VN (October 2006). "Analysis of molecular recognition features (MoRFs)".
   J Mol Biol 362(5):1043–59. doi:10.1016/j.jmb.2006.07.087. PMID 16935303.

### Cheng/Oldfield et al. — "Mining α-helix-forming molecular recognition features (α-MoRFs) with cross species sequence alignments"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2570644/
**Accessed:** 2026-06-14 (retrieved via WebFetch; discovered via the same MoRF-definition WebSearch)
**Authority rank:** 1 (peer-reviewed primary paper, Biochemistry)

**Key Extracted Points:**

1. **Operational definition (the "dip"):** the heuristic "identifies short regions of order within longer
   regions of disorder – or 'dips' – in disorder prediction profiles" (extracted verbatim).
2. **Core length:** an α-MoRF is "a short (around 20 residues) structural element"; candidate regions were
   retrieved as "regions of 30 residues or less".
3. **Disorder/order threshold:** the disorder prediction profile uses "the threshold of 0.5"; values
   "above the threshold of 0.5" indicate disorder and a "dip" below it indicates relative (predicted) order.
4. **Attribution of exact dip parameters:** the paper states its heuristic is "similar to the one used
   previously" and refers to Oldfield et al. (2005) for the original algorithmic details.

### Oldfield et al. (2005) — "Coupled folding and binding with α-helix-forming molecular recognition elements"

**URL:** https://pubmed.ncbi.nlm.nih.gov/16156658/
**Accessed:** 2026-06-14 (retrieved via WebFetch on the PubMed record; discovered via WebSearch query
"Oldfield 2005 Coupled folding binding alpha-helix molecular recognition elements Biochemistry PONDR dip")
**Authority rank:** 1 (peer-reviewed primary paper, Biochemistry)

**Key Extracted Points:**

1. **Element definition:** the MoRE "consists of a short region that undergoes coupled binding and folding
   within a longer region of disorder" (extracted verbatim from the retrieved abstract).
2. **Limitation of the public record:** the exact numeric dip-detection parameters (precise flank lengths,
   the exact ordered-run length window) live in the paywalled Methods section and could NOT be retrieved in
   this session — see Assumptions. The qualitative criterion (short ordered run flanked by disorder, 0.5
   threshold, 10–70 residue total length) is fully retrievable and is what this unit implements.

### Mohan et al. (2006) full text — Methods "Disorder prediction" (opened 2026-12-22)

**URL:** https://www.ccs.neu.edu/home/radivojac/papers/mohan_jmolbiol_2006.pdf (author copy, pdftotext)

1. "PONDR® VL-XT integrates three feed forward neural networks" (VL1 + XT), smoothed with "a sliding
   window of nine amino acids" — the profile the dip definition was developed on.
2. "MoRFs are often predicted to occur in ordered regions flanked by long predictions of disorder ... and
   form the basis for the α-MoRF predictor"; "this heuristic is clearly not generally applicable".
3. Consequence: the VL-XT networks / α-MoRF-Pred are proprietary (PONDR, Molecular Kinetics) and not
   obtainable → the TOP-IDP dip is a declared substitute; the published, obtainable method is ANCHOR2.

### IUPred2A / ANCHOR2 (Mészáros, Erdős & Dosztányi 2018, NAR 46:W329-W337) — opened 2026-12-22

- Paper (academic.oup.com, WebFetch): S_k = (E_gain,k(w1) − E_gain,0) × (I_k(w2) − I_0); four trained
  parameters; "Datasets were evaluated using 0.5 cutoff to discriminate between disordered binding regions
  and non-binding residues".
- Reference code: raw.githubusercontent.com/doszilab/iupred2a/master/iupred2a/iupred2a_lib.py (+ `data/`
  tables, `iupred2a/LICENSE` = ELTE academic licence: no redistribution, no commercial use). `anchor2()`:
  w1 = 41, w2 = 30, energy smoothing ±5 twice, a = 0.0013, b = E_gain,0 = 0.26, c = I_0 = 0.43, logistic
  1/(1+e^(−22.97968(S−0.0116))). Identical in IUPred3 `iupred3_lib.py`. The repo's stand-alone
  `iupred2a/iupred2a.py` and `legacy/iupred2a.py` carry an older set (w1 = 25, a = 0.18, b = −0.19,
  c = 0.26, logistic −10.64233 / 0.18).
- Changelog (iupred2a.elte.hu/changelog_new): 2018-12-17 "ANCHOR2 now produces identical output to
  original publication"; 2018-07-13 "Lowercase amino acid sequence input is now processed correctly".
- **Live server oracle** (https://iupred2a.elte.hu/iupred2a/anchor/P04637, TP53, 393 aa): `iupred2a_lib`
  parameters reproduce the server to its 4-decimal rounding (max |Δ| 5.0e-5 IUPred2, 5.0e-5 ANCHOR2); the
  older stand-alone set differs by up to 0.279 → the lib set is the canonical one.
- C# port vs `iupred2a_lib.py` on TP53 with the real tables: max |Δ| 0 (IUPred2 long), 5.6e-16 (ANCHOR2);
  server values e.g. pos1 IUPred 0.9807 / ANCHOR2 0.8488 (C# 0.980739 / 0.8488478188110885);
  ANCHOR2 > 0.5 regions (1-based) 1–94, 295–315, 318–392.

---

## Documented Corner Cases and Failure Modes

### From Cheng/Oldfield (PMC2570644) and Mohan (2006)

1. **Fully ordered protein:** a sequence predicted ordered throughout has no surrounding disorder, so it
   contains no "dip within disorder" → no MoRFs.
2. **Fully disordered protein:** a uniformly disordered sequence has no ordered dip → no MoRFs.
3. **Length filter:** regions outside the 10–70 residue band are not MoRFs (Mohan 2006 length range).
4. **Edge embedding:** a dip at the very start or end of the sequence is not flanked by disorder on both
   sides, so it does not satisfy the "within a longer region of disorder" requirement.

---

## Test Datasets

### Dataset: Synthetic dip-in-disorder construct (derived from the retrieved definition)

**Source:** Cheng/Oldfield (PMC2570644) "dips" criterion + Campen et al. (2008) TOP-IDP scale used by the
repository's `PredictDisorder` to produce per-residue disorder scores.

The repository disorder score is the normalized TOP-IDP propensity (higher = more disordered, range [0,1]).
A residue is **ordered** when score < 0.5 and **disordered** when score ≥ 0.5 (PMC2570644 0.5 threshold).
Per-residue TOP-IDP normalized values (`(prop − (−0.884)) / 1.871`, Campen Table 2) needed for the cases:

| Residue | TOP-IDP raw | Normalized = (raw + 0.884)/1.871 | Class at 0.5 |
|---------|-------------|----------------------------------|--------------|
| P | 0.987 | 1.000 | disordered |
| E | 0.736 | 0.866 | disordered |
| L | −0.326 | 0.298 | ordered |
| I | −0.486 | 0.213 | ordered |
| W | −0.884 | 0.000 | ordered |

A short homopolymer window of an ordered residue (e.g. L, score 0.298) embedded inside long P/E disordered
flanks yields a single ordered dip flanked by disorder = one MoRF. (Window averaging in `PredictDisorder`
smooths near boundaries; tests use flanks long enough that interior residues reach the pure per-residue
score.)

---

## Assumptions

1. **ASSUMPTION: Exact dip flank/length detection parameters** — Oldfield et al. (2005) defines the precise
   numeric dip parameters (flank length, ordered-run window) but the Methods section is paywalled and could
   not be retrieved. This unit therefore implements the fully-retrievable qualitative criterion: an ordered
   run (per-residue disorder score < 0.5) of total length within the Mohan 10–70 residue band, flanked on
   BOTH sides by at least one disordered residue inside a predicted disordered region. This is a
   correctness-affecting modeling choice for the flank-length detail only; the threshold (0.5), the length
   band (10–70), and the "order within disorder" shape are all source-traceable and are NOT assumptions.

---

## Recommendations for Test Coverage

1. **MUST Test:** An ordered dip (run of score < 0.5) flanked by disorder, of length within 10–70, is
   reported as exactly one MoRF at the dip's coordinates — Evidence: PMC2570644 "dips"; Mohan 2006 length.
2. **MUST Test:** A fully ordered sequence returns no MoRFs — Evidence: no surrounding disorder (PMC2570644).
3. **MUST Test:** A fully disordered sequence returns no MoRFs — Evidence: no ordered dip (PMC2570644).
4. **MUST Test:** An ordered dip shorter than the 10-residue minimum is not a MoRF — Evidence: Mohan 2006.
5. **MUST Test:** An ordered dip longer than the 70-residue maximum is not a MoRF — Evidence: Mohan 2006.
6. **MUST Test:** A dip at the sequence terminus (not flanked by disorder on both sides) is not a MoRF —
   Evidence: "within a longer region of disorder" (Oldfield 2005 / Mohan 2006).
7. **MUST Test:** MoRF score lies in [0,1] and increases with dip depth (distance below 0.5) — Evidence:
   0.5 threshold (PMC2570644); bounded normalization is a derivation, documented in the algorithm doc.
8. **SHOULD Test:** Two separate dips give two non-overlapping MoRFs — Rationale: independence of regions.
9. **SHOULD Test:** Case-insensitive input — Rationale: sibling methods upper-case input.
10. **COULD Test:** Null/empty input returns empty — Rationale: standard guard.

---

## References

1. Mohan A, Oldfield CJ, Radivojac P, Vacic V, Cortese MS, Dunker AK, Uversky VN. 2006. Analysis of
   molecular recognition features (MoRFs). J Mol Biol 362(5):1043–1059.
   https://doi.org/10.1016/j.jmb.2006.07.087 (PMID 16935303, https://pubmed.ncbi.nlm.nih.gov/16935303/)
2. Cheng Y, Oldfield CJ, Meng J, Romero P, Uversky VN, Dunker AK. (Mining α-helix-forming molecular
   recognition features with cross species sequence alignments.) Biochemistry.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC2570644/
3. Oldfield CJ, Cheng Y, Cortese MS, Romero P, Uversky VN, Dunker AK. 2005. Coupled folding and binding
   with α-helix-forming molecular recognition elements. Biochemistry 44(37):12454–12470.
   https://pubmed.ncbi.nlm.nih.gov/16156658/
4. Wikipedia contributors. Molecular recognition feature. https://en.wikipedia.org/wiki/Molecular_recognition_feature (accessed 2026-06-14)
5. Campen A, Williams RM, Brown CJ, Meng J, Uversky VN, Dunker AK. 2008. TOP-IDP-Scale: A New Amino Acid
   Scale Measuring Propensity for Intrinsic Disorder. Protein Pept Lett 15(9):956–963.
   https://pmc.ncbi.nlm.nih.gov/articles/PMC2676888/ (used by `PredictDisorder` for per-residue scores)

---

## Change History

- **2026-06-14**: Initial documentation. Sources retrieved live via WebSearch/WebFetch in this session.
- **2026-12-22** (review campaign B15): added Mohan 2006 full-text Methods (PONDR VL-XT) and the
  IUPred2A/ANCHOR2 sources, reference code and live-server cross-check.

---

## IUPred2A short/glob, IUPred3 and MoRFchibi 2.0 (audits A20, A21, B15, 2026-12-23)

### IUPred2A short / glob / new_smoothing and IUPred3 (A21)

**Sources opened:** doszilab/iupred2a `iupred2a_lib.py` (modes `long`, `short`, `glob`; `new_smoothing`; `get_redox_regions` not in 2A), the IUPred3 library `iupred3_lib.py` (`iupred`, `smoothing` `medium` = `scipy.signal.savgol_filter(x, 19, 5)`, `strong` = `smooth(·, 11)`, `iupred_redox`, `get_redox_regions`), and the live IUPred3 server (`https://iupred3.elte.hu/iupred3/{long,short,glob}/P04637.json`).

- Constants verbatim: long/glob `uc = 100`, short `uc = 25`, `lc = 1`; smoothing windows long 10 / glob 15 / short 10 with energy pad −1.26 and divisor 21; histogram lookup ≤ min + 2·step → 1, ≥ max − 2·step → 0; glob domains: smoothed energy > 0.3, gap < 45 merged, length ≥ 35 (control flow with the `kk` cursor kept).
- Locked values: unmodified Python libraries on synthetic tables (`TestData/Disorder/iupred_synth_oracle.tsv`, 19 library tests).
- **Real-table parity:** the real IUPred2A tables (caller copy) with the unmodified `iupred2a_lib.py` / `iupred3_lib.py` (scipy 1.18): 45 profiles (TP53, α-synuclein, a composite; i2 short/glob/new-smoothing; i3 long/short/glob × medium/strong/none; redox; domains; redox regions) max |Δ| = 2.97e-13, domains TP53 (97,268) / α-synuclein (0,87) / composite (0,330) identical.
- **Live server:** C# `Medium` vs the server JSON (the server's default smoothing is medium; the query parameter is ignored): long 2.1e-13, short 1.85e-13, glob 2.0e-13 (TP53 variant of the server). `Strong`/`None` differ from the server by 0.07–0.14 as expected (the server is medium-only).

### MoRFchibi 2.0 (A20)

**Sources opened:** NawarMalhis/MC2 (git clone): `lib.py` (`score_ensemble`, `get_features_p`, `gen_features_counts`, `assemble_features_one`, `smooth`), `models.py` (`C3F2`), `Bayes.py` (`bayes_evidence`), `param.py` (`pad = 250`, `w_out = 10`, tracks `w1, w2, PDB, IDR, Linker, P_bind, N_bind`), `Stuff/{P,LNPPI,priors}.tsv`, `Models/MM0-3.cnn`, README. The repository carries no licence: weights and tables are caller-supplied (`MoRFchibiParameters.LoadFromDirectory`).

- Feasibility (A20.0): weights downloadable (4 × 7.2 MB PyTorch zip checkpoints), CPU torch runs the reference.
- Model: Conv1d(7→13, k7)+ReLU, AvgPool(7, 1), Conv1d(13→19, k7)+ReLU, AvgPool, Conv1d(19→25, k7)+ReLU, flatten 12000, Linear(150)+ReLU, Linear(10); sigmoid; `bayes_evidence(p, prior) = p(1 − prior)/(p + prior − 2p·prior)`; mean of four; 5-point smoothing with replicated edges over the padded vector. A minimal pickle reader reads the `.cnn` state dictionaries (opcodes of the seen files; `_rebuild_tensor_v2`, persistent storage ids).
- Feature quirk reproduced because the weights were trained on it: the running-count update of `get_features_p` drops `seq[i − 35]` one step early, so the left arm of the `w2` ring is 24 wide (right arm 25).
- **Real-file parity** (unmodified MC2 `lib.py`, torch 2.16 CPU): p53 (393), α-synuclein (140), 5-, 10-, 20-, 92-residue sequences (non-standard residues inside): max |Δ| = 4.77e-7 (single precision), first residues 0.46141949 / 0.46141940 (p53), 0.70809400 / 0.70809412 (α-synuclein).
- Locked tests (`DisorderPredictor_MoRFchibi_Tests`, 9): synthetic weights of identical shape written by formula into a genuine `torch.save` container (the 812-byte `data.pkl`), oracle = the unmodified `lib.py` on the same weights and tables (5 sequences incl. length 1, non-multiples of 10, non-standard residues, an unknown residue for the default count 50.0); the real 29 MB weights are not committed.
- **2026-12-23** (review campaign B15, A20/A21): added IUPred2A short/glob/new_smoothing, IUPred3 and MoRFchibi 2.0 sections.
