# Review provenance & re-review queue — campaign review-2026-09

> **Generated** by `tools/validation/review_provenance.py` — do not hand-edit.
>
> Every unit below was reviewed by an autonomous agent session (Stage A + Stage B per
> `docs/Validation/VALIDATION_PROTOCOL.md`), not by a human reviewer. This table exists so the
> whole campaign can be **re-run selectively** once the review tooling is reworked: take the
> units whose `Re-review` box is unchecked (or all of them, per batch) and replay the protocol.
> The reviewing agent and its session are recorded *per commit* on the campaign branch:
> `git log --format='%h %s %(trailers:key=Co-Authored-By,valueonly) %(trailers:key=Claude-Session,valueonly)'`.

Campaign start: `da0e92146`. Commits scanned: 6150. Units: 329.

| Unit | Batch | Stage A | Stage B | State | Review commits | Re-review |
|---|---|---|---|---|---|---|
| SEQ-GC-001 | B01 | 🟡 PASS-WITH-NOTES | ✅ PASS | ✅ CLEAN | `7b561696d` `fb7e448b4` `a793e8e02` `c66ba8cf7` `d75fbd7b3` `8ca6bbd4b` | ☐ |
| SEQ-COMP-001 | B01 | ✅ PASS | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `abf556998` `923eacbb3` `bfd38d669` `999daba37` `12ef170ec` `42daf4da2` | ☐ |
| SEQ-REVCOMP-001 | B01 | 🟡 PASS-WITH-NOTES | ✅ PASS | ✅ CLEAN | `029231323` `6416da13c` `32d7002ff` `90950cfec` `78ed93a5a` | ☐ |
| SEQ-VALID-001 | B01 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `ddbf6a4eb` `3ce8dd469` `74ee488fc` `cb88b4a38` `5bdfe9b2c` | ☐ |
| SEQ-COMPLEX-001 | B01 | 🟡 PASS-WITH-NOTES | ✅ PASS | ✅ CLEAN | `e8c076e48` `6c4e882df` `970d47412` `de266fd7a` `a58245ca4` `750851fa0` | ☐ |
| SEQ-ENTROPY-001 | B01 | 🟡 PASS-WITH-NOTES | ❌ FAIL → fixed | ✅ CLEAN | `bb64705bc` `cc4787160` `d95d93222` `34682a90d` `0c1936977` `484040f15` | ☐ |
| SEQ-GCSKEW-001 | B01 | 🟡 PASS-WITH-NOTES | ❌ FAIL → fixed | ✅ CLEAN | `af663bb69` `2b2088c86` `09ecf14c2` `22b97168d` `21a9f7836` `ea558dbb1` | ☐ |
| SEQ-ATSKEW-001 | B01 | ✅ PASS | ✅ PASS | ✅ CLEAN | `af663bb69` `7959bf735` `ae4a6ae53` `cd7e07da1` `297411946` `6001e91b6` | ☐ |
| SEQ-GC-ANALYSIS-001 | B01 | 🟡 PASS-WITH-NOTES | ❌ FAIL → fixed | ✅ CLEAN | `c02bcac54` `ef4011485` `599fc9498` `09ecf14c2` `656f93c95` `9bd024b7a` | ☐ |
| SEQ-REPLICATION-001 | B01 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `eef7a2717` `c02bcac54` `a96616873` `05b94361e` `51ed4d238` `00a3f115d` | ☐ |
| SEQ-RNACOMP-001 | B01 | ✅ PASS | ✅ PASS | ✅ CLEAN | `0d6901259` `60297de1f` `65f5306dd` `4eb3b11db` `61a2a0455` `b0222b77f` | ☐ |
| TRANS-CODON-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `53ef1d76b` `e00919fd4` `9a010a20a` `2df7240fe` `f275d1e79` `c2bd408e5` | ☐ |
| TRANS-PROT-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `665541cf1` `e5e9dc3e2` `d005db619` `5052a4c2a` `950ce4942` `2f0d8887e` | ☐ |
| TRANS-SIXFRAME-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `4d70fe18e` `fd770611f` `32158911a` `82e3e0399` `3114a8abf` `78985b893` | ☐ |
| CODON-CAI-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `be84d5132` `816a85f76` `1e77b4dcb` `0e0f3a912` `b60a913ca` `6cda3a85e` | ☐ |
| CODON-ENC-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `7147ec21b` `bb4530424` `c24dc9ea8` `9dfa56d90` `8d1b85e32` `89a7cd0f0` | ☐ |
| CODON-OPT-001 | B02 | PASS-WITH-NOTES (docs corrected) | FAIL→fixed | FIXED | `b2148fa36` `69e4749da` `38898ea79` `54a107c92` `e02301bd7` `8ce0af79a` | ☐ |
| CODON-RARE-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `91c4a4a0e` `f345e0d1d` `26e3c3479` `e3c96b23a` `458398bca` `b9f2574fe` | ☐ |
| CODON-RSCU-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `1f3508045` `7e32f0b3b` `1256bb39b` `8aead3200` `2d2de0108` `0b2c1567a` | ☐ |
| CODON-STATS-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `335ad7437` `141521133` `b0db43a86` `dda05cc3a` `4c9657d67` `0d8a6346a` | ☐ |
| CODON-USAGE-001 | B02 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `dd5ee2294` `205b259dc` `908b2139c` `80f9cbd4b` `9a010a20a` `1b3c94d9f` | ☐ |
| SEQ-STATS-001 | B03 | — | — | not reviewed | `dd9067805` `37c18482d` `656f93c95` `76401c978` `3cf435c27` `b2e70a473` | ☐ |
| SEQ-COMPOSITION-001 | B03 | — | — | not reviewed | `dd9067805` `4a7f3b50d` `5fd7bcdbc` `6251941fa` `d7e9652f6` `10ba9f65e` | ☐ |
| SEQ-MW-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED | `bd1083ccc` `ceb6a35d3` `8a4f33ace` `c44229d54` `1554a172b` `d583051a8` | ☐ |
| SEQ-PI-001 | B03 | FAIL→FIXED | FAIL→FIXED | FIXED | `978a19629` `b6f7bda47` `ab471a5a2` `92f55a0fb` `c094b65e4` `e557a6ed5` | ☐ |
| SEQ-HYDRO-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED | `c3d221a45` `dc44ae334` `8220b7c0b` `e058738ff` `aca3fc90d` `add10dd72` | ☐ |
| SEQ-THERMO-001 | B03 | — | — | not reviewed | `9ad14e21e` `654629fcf` `52c02ee8f` `3bff0a774` `362ec3b0d` `2fc2eb428` | ☐ |
| SEQ-TM-001 | B03 | — | — | not reviewed | `978a19629` `70b6a7357` `654629fcf` `0176ee87c` `464d70cdf` `3b7bfb071` | ☐ |
| SEQ-DINUC-001 | B03 | PASS-with-notes | PASS (+F13) | FIXED (dedup) | `c3d221a45` `d663ba4b1` `60364fa35` `eca66a194` `c97b2cfd1` `44a3597f2` | ☐ |
| SEQ-SECSTRUCT-001 | B03 | FAIL→FIXED | PASS (profile) + new method | FIXED | `b6f7bda47` `6e1c09eda` `4e587193b` `6e8fde128` `8bc91ab19` `90d329597` | ☐ |
| SEQ-CODON-FREQ-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED | `5b4c2f36d` `f92e88697` `c2d2b19e7` `fc3c774d9` `2e1c2dfb6` `d1c99a2bb` | ☐ |
| SEQ-ENTROPY-PROFILE-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED (dedup) | `0acd18e87` `f6fc5f03f` `71c726d13` `583add7ec` `d1c99a2bb` `4e02bef67` | ☐ |
| SEQ-GC-PROFILE-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED (dedup) | `0acd18e87` `3e90ada29` `656f93c95` `95ff012e9` `976da7c08` `d1c99a2bb` | ☐ |
| SEQ-SUMMARY-001 | B03 | PASS-with-notes | FAIL→FIXED | FIXED | `70b6a7357` `92f0dac1e` `41aaf8a48` `0a98011ce` `c2bd4ccb3` `b2e70a473` | ☐ |
| SEQ-COMPLEX-COMPRESS-001 | B04 | — | — | not reviewed | `a699874c7` `dfe172057` `ee9e59e19` `a83563ccf` `bd6650254` | ☐ |
| SEQ-COMPLEX-DUST-001 | B04 | FAIL → corrected | FAIL → fixed | FIXED | `c1e8e97d9` `6f78c824b` `569961111` `49a4b6f93` `ffb32f204` `ea2d492c3` | ☐ |
| SEQ-COMPLEX-KMER-001 | B04 | PASS-WITH-NOTES (citation corrected) | PASS | CLEAN (dedup + docs) | `d3a45f7a0` `d05364ddd` `5713c7d47` `bb9b23b28` `177b19d39` `6c7ce06c7` | ☐ |
| SEQ-COMPLEX-WINDOW-001 | B04 | — | — | not reviewed | `5713c7d47` `1e70d7c6e` `2fa9affeb` `a4ae1ed1c` `dce8db048` `3ea9680ec` | ☐ |
| REP-STR-001 | B04 | PASS-WITH-NOTES (reporting convention sourced: MISA, pytrf/Krait, maximal repetitions) | FAIL → fixed | FIXED | `d3a45f7a0` `f1abd8660` `4176b592a` `94748c8ca` `098f916e2` `95f37e1eb` | ☐ |
| REP-TANDEM-001 | B04 | — | — | not reviewed | `d3a45f7a0` `bb4742e4b` `a05770adb` `ebc32e9f7` `337ec4d14` `c04754b99` | ☐ |
| REP-INV-001 | B04 | PASS-WITH-NOTES (reporting rule sourced: EMBOSS palindrome; einverted scoring not promised) | FAIL → fixed | FIXED | `105bc08ba` `850e996bc` `54bdf6423` `af627f82b` `0323ed648` `26fdc0a81` | ☐ |
| REP-DIRECT-001 | B04 | FAIL → corrected (reporting convention sourced: MUMmer `repeat-match` maximal pairs, Gusfield 1997 §7.12, REPuter) | FAIL → fixed | FIXED | `d05364ddd` `f1abd8660` `aa32cf499` `8ce6a4d86` `5a2851cf2` `627ab5c57` | ☐ |
| REP-PALIN-001 | B04 | PASS-WITH-NOTES (REVP "every reverse palindrome, length 4–12, any order" re-sourced; ACGT-only alphabet added; TestSpec TATA/ATAT label swap fixed) | FAIL → fixed | FIXED | `c3cc345dc` `098f916e2` `95f37e1eb` `9ac51018f` `d779cc544` `fe21f0b82` | ☐ |
| REP-APPROX-001 | B04 | FAIL → corrected (TRF 4.10.0 compiled as oracle: % stats between ADJACENT copies, copy number = aligned consensus columns, local wraparound DP, N never matches, overlapping periods reported; sum-of-heads table re-derived exactly) | FAIL → fixed | FIXED | `6a2140638` `210c1389c` `92e85db36` `5b6f73986` `ffe2267a3` `77b758499` | ☐ |
| PAT-EXACT-001 | B05 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `802099bd5` `f2081767d` `ba1e86ea4` `7a04c0556` | ☐ |
| PAT-APPROX-001 | B05 | PASS | PASS-WITH-NOTES | CLEAN | `f37dded8e` `c03c63fbb` `c4b5bec6e` `fe70fc097` `dd02c1d2d` `a12d49952` | ☐ |
| PAT-APPROX-002 | B05 | PASS | PASS-WITH-NOTES | FIXED | `72efb3066` `0d3b55789` `f7043bf5c` `9869164f3` `b5fdab6d2` | ☐ |
| PAT-APPROX-003 | B05 | PASS | FAIL→FIXED | FIXED | `fcfde7ead` `fd10c2dd2` `6edbaeb61` `eb9e70003` `5022ea515` `9bd07431d` | ☐ |
| PAT-IUPAC-001 | B05 | PASS | PASS-WITH-NOTES | CLEAN | `43c39ba69` `083048c16` `7b478ce69` `ad5e16a93` `782067a7e` | ☐ |
| PAT-PWM-001 | B05 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `4021a5ce4` `0f6a6a319` `932826d17` | ☐ |
| MOTIF-CONS-001 | B05 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `ca5910b18` `ca2ab6940` `0b27ab545` `47434b4f5` `aeaf827f7` `79f929e22` | ☐ |
| MOTIF-DISCOVER-001 | B05 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `2a9d8e666` `d36905351` `243612cd1` `97b7423f0` `1b491c79c` `cb0371a64` | ☐ |
| MOTIF-SHARED-001 | B05 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `82ad132b3` `08ebf05f0` `8f72069a9` `00eceee3d` `ca2864124` `47807f3fa` | ☐ |
| MOTIF-REGULATORY-001 | B05 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `1950c3f20` `9f3180f84` `af91d29f8` `04fd59700` `30546f8c3` `88a93444a` | ☐ |
| MOTIF-GENERATE-001 | B05 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `a0b526961` `914ab57b7` `bee59bb70` `7ef7a8620` `f0266a0cf` `26b1ca081` | ☐ |
| KMER-COUNT-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F13 (audit round 1, WP4); F26 (audit round 2, WP8) | `f9be81380` `e0d4e473b` `eb8dfbbc6` `7943e7798` `7f1c7e05b` `e7bd97d93` | ☐ |
| KMER-FREQ-001 | B06 | PASS-with-notes | PASS | ☑ reviewed; F12 (audit round 1, WP3); F26 (audit round 2, WP8) | `244520ea3` `07a82b5e6` `1ff5870c0` `d1cddaed7` `9cea6e4b7` | ☐ |
| KMER-FIND-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F1 (efficiency) fixed; F26 (audit round 2, WP8) | `f06151b71` `53043b03d` `cedd53727` `0240a168a` | ☐ |
| KMER-ASYNC-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F2, F3 fixed; F14 (audit round 1, WP4) | `3488d2ea8` `6c25d429a` `1f7be47c3` `2a7bf7bab` `ba27b8600` `9fa0148bc` | ☐ |
| KMER-BOTH-001 | B06 | PASS-with-notes | PASS | ☑ reviewed, no defect; F25 (audit round 2, WP8) | `6228d165f` `e59aee769` `1cd7808e0` `1a9c4c4d7` `01dee5475` `428714bc6` | ☐ |
| KMER-DIST-001 | B06 | PASS-with-notes | PASS | ☑ reviewed; F11 (WP2), F15 (WP4), F19–F22 (WP6), F23–F24 (WP7), F27 (WP8), F28–F31 (WP9), F32–F36 (WP10), F37–F38 (WP11) | `1d9d04daf` `5cf05a992` `f7b4d57df` `7d8e4688f` `da9c8f535` `c74372f1b` | ☐ |
| KMER-GENERATE-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F4 (robustness) fixed | `5ef210c6d` `f43e0daf5` `e16956512` `36e33abb2` `8475c0b3d` `9f645fb21` | ☐ |
| KMER-POSITIONS-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F5 (efficiency) fixed | `a502f56a6` `bb4c7f609` `f6975a717` `2db123aef` `6f53a94fe` `77b4954f5` | ☐ |
| KMER-STATS-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F6, F7, F8 fixed | `e6498131f` `8107afde5` `0c469ae44` `e632dc3fc` `47f486dbf` `a2fe99bcf` | ☐ |
| KMER-UNIQUE-001 | B06 | PASS-with-notes | PASS-with-notes | ☑ reviewed; F9 fixed | `9cbf226fd` `88b3a1e12` `e481b34eb` `a0d6afe23` `a6cbaa874` `b7460111d` | ☐ |
| PRIMER-TM-001 | B07 | ⚠ (salt formula mis-described, Owczarzy mis-cited) → fixed | ⚠ → fixed | FIXED | `f6f34ad9b` `a9f618373` `b44e3684e` `c7a5a1030` `01b5cc55b` `6c16153e1` | ☐ |
| PRIMER-DESIGN-001 | B07 | ⚠ (Primer3 Tm window applied to Marmur–Doty Tm; greedy pair selection declared although real algorithm implementable; `target_end` documented inclusive) → fixed | ❌ → fixed | FIXED | `bd7800614` `64e6dfd45` `17d255337` `691cd1c4a` `16a7702c9` `27c1d2339` | ☐ |
| PRIMER-STRUCT-001 | B07 | ⚠ (dimer model described as "terminal complementarity" but implemented as parallel complementarity; 3′-stability "<5 nt → 0" and N handling not Primer3; heuristic hairpin/dimer screens declared as the structure screen although Primer3's thermodynamic one is implementable) → fixed | ❌ → fixed | FIXED | `fb14b372e` `9dd68eb00` `85afd4cc4` `0ce1d25a4` `d6b5652c9` `885fcd2e2` | ☐ |
| PRIMER-NNTM-001 | B07 | ⚠ (NN4 = SantaLucia & Hicks 2004 described as "identical to SantaLucia 1998"/"SantaLucia (1998) unified"; mismatch path described as mirroring Biopython `Tm_NN` although it had no terminal-mismatch table; TestSpec "CLEAN" + wrong fixture path; basic Tm documented as ignoring U) → fixed | ❌ → fixed | FIXED | `8b83da9c4` `2f6b8c303` `270918321` `86ca1a9d8` `36c267859` `fc3dad1c3` | ☐ |
| PRIMER-HAIRPIN-001 | B07 | ⚠ (ntthal docs: "Not implemented: divalent salt", `saltCorrection = 0.368·ln([Na⁺])`, validated only vs primer3-py 2.3.0 at dv = 0; legacy folder doc pointed to UNAFold for loop terms that the ntthal path implements; MCP `evaluate_primer` described a "hairpin potential" although it reports Primer3 ntthal Tm values) → fixed | ❌ → fixed | FIXED | `de6c3d45a` `dbd90d50e` `153902535` `896a5ba85` `fc3dad1c3` `5f4b34a53` | ☐ |
| PRIMER-DIMER-001 | B07 | ⚠ (TestSpec claimed ΔG ≤ 0 or no structure; docs said divalent not modelled / ANY only / "≥ 2 contiguous bp" / C_T 0.5 µM; validated only vs primer3-py 2.3.0 at dv = 0) → fixed | ❌ → fixed | FIXED | `de6c3d45a` `4fbf8d386` `a0520a99d` `7ec6d0fac` `fc3dad1c3` `06ca8ce70` | ☐ |
| PROBE-DESIGN-001 | B07 | ⚠ (probe Tm documented as "Wallace / salt-adjusted" helper with no stated conditions although presets cite NN-based tools; qPCR preset Tm 68–72 / GC 40–60 vs ABI 68–70 / 30–80; self-structure only sequence heuristics although Primer3 ntthal screen implementable; ε260 "nearest-neighbor (simplified)" was a mononucleotide sum; validated "CLEAN" with Tm 49.35 on a non-NN scale) → fixed | ❌ → fixed | FIXED | `03eba1218` `c8922e0f2` `fb14b372e` `04cc08cb1` `a9de35452` `aa795cf81` | ☐ |
| PROBE-VALID-001 | B07 | ⚠ (Kane et al. 2000 cited only for the > 75 % identity threshold — its > 15-nt contiguous-identity criterion missing, identity threshold applied as ≥; `ValidateProbe` self-structure still the heuristic fold-back fraction / fixed-loop stem although DesignProbes uses Primer3's ntthal screen; 1/N "specificity" presented as if sourced; `IsValid` lenient rule "≤ 1 hit ∧ fraction ≤ 0.4 ⇒ valid despite issues" unsourced; `maxMismatches = 3` justified by CRISPR guide data; "duplex-Tm off-target modelling not implemented" although implementable; status "Simplified", TestSpec "Not Started") → fixed | ❌ → fixed | FIXED | `64e6dfd45` `8b9ae9d10` `fe2b392f3` `01c268fd5` `2c6b7b9d3` `0003535e3` | ☐ |
| PROBE-LNATM-001 | B07 | ⚠ (McTigue increments documented as applied to the SantaLucia & Hicks 2004 set and the 0.087 °C gap to MELTING `mct04` excused as a "base-set choice"; Owczarzy et al. 2011 single/consecutive/mismatch LNA model declared unobtainable/absent although its parameters and reference implementation are in MELTING 5; terminal/self-complementary handling and TestSpec "CLEAN" vs a non-reproduced worked example) → fixed | ❌ → fixed | FIXED | `7734c6f1f` `576eee030` `e8e6e8a23` `9e0948c17` `94cee34e7` `9af5c4819` | ☐ |
| PROBE-EVALUE-001 | B07 | ⚠ (TestSpec/report cited blast_stat's 2/−3 non-affine megablast row λ 0.55 / K 0.21 as the "published ungapped" value; K declared to have "no citable closed form" although BLAST+ computes it (`BlastKarlinLHtoK`); no gapped/edge-effect model although the doc frames hits as BLAST-grade) → fixed | ❌ → fixed | FIXED | `03eba1218` `c8922e0f2` `2f6b8c303` `7734c6f1f` `646a96ee7` `f9795ab41` | ☐ |
| CRISPR-PAM-001 | B08 | PASS-with-notes | FAIL→FIXED | FIXED | `c76444b5e` `c9ed6cf30` `12763ee59` `3e86ed6e4` `2d009ca89` | ☐ |
| CRISPR-GUIDE-001 | B08 | 🟡 PASS-WITH-NOTES | ❌ FAIL→FIXED | ✅ CLEAN | `a83800c57` `3820ee258` `e8e6c72e5` `2fc133c2f` `c763b50cd` `04d8cd12a` | ☐ |
| CRISPR-OFF-001 | B08 | 🟡 PASS-WITH-NOTES | ❌ FAIL→FIXED | ✅ CLEAN | `ad07c1b1c` `2127aa391` `4732a8668` `51c62d372` `13507add3` `4e1a042bd` | ☐ |
| RESTR-FIND-001 | B08 | 🟡 PASS-WITH-NOTES | ❌ FAIL→FIXED | ✅ CLEAN | `f82e021a4` `55579583d` `73b321bff` `9b7410e20` `eb99d357e` `a2351c66b` | ☐ |
| RESTR-DIGEST-001 | B08 | 🟡 PASS-WITH-NOTES | ❌ FAIL→FIXED | ✅ CLEAN | `7583b81a3` `89be9f92b` `cbf0e6e72` `be20fe3bc` `52af7de74` `b7fa5b823` | ☐ |
| RESTR-FILTER-001 | B08 | 🟡 PASS-WITH-NOTES | ❌ FAIL→FIXED | ✅ CLEAN | `4981813ea` `ce85667a6` `4c6115f11` `070cf034b` `9c4becfc7` `c04c67493` | ☐ |
| ALIGN-GLOBAL-001 | B09 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `5e6c6f1ea` `b7e2c1eeb` `4fc6a948f` `c33c179b7` `843cae689` `24778e16e` | ☐ |
| ALIGN-LOCAL-001 | B09 | PASS-WITH-NOTES | PASS-WITH-NOTES | FIXED | `4299f18a0` `5035604e5` `c31191be9` `0fdb0f171` `24778e16e` `c3bcd2244` | ☐ |
| ALIGN-SEMI-001 | B09 | PASS-WITH-NOTES | PASS | FIXED | `1cd574217` `9d11fab0e` `9e4eb79fe` `c31191be9` `b6f111a5a` `f3c882591` | ☐ |
| ALIGN-MULTI-001 | B09 | — | — | not reviewed | `a8a874422` `c806b1573` `d6ef878a6` `8c0e96c2b` `5b7a9f373` `265e95089` | ☐ |
| ALIGN-STATS-001 | B09 | — | — | not reviewed | `e74820648` `9c179d10f` `061fdb074` `4c00def66` `9624c6b57` `368091a33` | ☐ |
| GENOMIC-COMMON-001 | B09 | — | — | not reviewed | `58f37bc5d` `102a03467` `b6f5a536d` `90c93b786` `7764d32dc` | ☐ |
| GENOMIC-MOTIFS-001 | B09 | — | — | not reviewed | `b8df572db` `5ab8baecb` `3b37837f9` `b56e6713a` `4eddc69f9` | ☐ |
| GENOMIC-ORF-001 | B09 | — | — | not reviewed | `c52b50ebd` `e12f16459` `0d24ef3ee` `9b9c14de4` `7f3580602` | ☐ |
| GENOMIC-REPEAT-001 | B09 | — | — | not reviewed | `f2b9ce29b` `e5c29c208` `fae9c20f5` `f56ccf496` `4d1de188e` | ☐ |
| GENOMIC-SIMILARITY-001 | B09 | — | — | not reviewed | `4ee1ab193` `4b8a4ba81` `daed1febc` `2ba9e73d4` `953047843` | ☐ |
| GENOMIC-TANDEM-001 | B09 | — | — | not reviewed | `b88d1caa7` `f6649e61d` `0af1ea5eb` `b2eb254ff` `337ec4d14` `e1e5b0391` | ☐ |
| ASSEMBLY-OLC-001 | B10 | PASS-with-notes | FAIL-fixed | ✅ fixed | `1d719ff92` `e187814f8` `3fda6bc37` `3a6578256` `beb21e73c` `61362af26` | ☐ |
| ASSEMBLY-DBG-001 | B10 | FAIL-fixed | FAIL-fixed | ✅ fixed | `de52598cf` `6abf4edca` `35a37c038` `012ecc781` `2ceb07cd2` `8a78d3ed3` | ☐ |
| ASSEMBLY-STATS-001 | B10 | PASS-with-notes | FAIL-fixed | ✅ fixed | `9f9196711` `9e3afa723` `6b24d624c` `03b2f6fce` `31397a7a7` `6856c4c26` | ☐ |
| ASSEMBLY-MERGE-001 | B10 | FAIL-fixed | FAIL-fixed | ✅ fixed | `ed67fff89` `288511090` `ad9a76ef0` `e087f7723` `18375c5d7` `cd6b5de99` | ☐ |
| ASSEMBLY-SCAFFOLD-001 | B10 | FAIL-fixed | FAIL-fixed | ✅ fixed | `356eaf3a1` `d584af4da` `ca833349c` `31a3150dd` `26d772ed9` `c40cca735` | ☐ |
| ASSEMBLY-COVER-001 | B10 | FAIL-fixed | FAIL-fixed | ✅ fixed | `191bf3d10` `131c8e266` `ccacb64cc` `f030638d2` `29df5c7c0` `5acfa56c9` | ☐ |
| ASSEMBLY-CONSENSUS-001 | B10 | PASS-with-notes | FAIL-fixed | ✅ fixed | `d3fe82628` `02551f587` `4167da78f` `308472c6a` `ad6c13d36` `5a487b27c` | ☐ |
| ASSEMBLY-TRIM-001 | B10 | PASS-with-notes | FAIL-fixed | ✅ fixed | `f61d75a94` `c2d37439e` `b7e487d18` `3e4278553` `c2bc6d65d` `673846024` | ☐ |
| ASSEMBLY-CORRECT-001 | B10 | FAIL-fixed | FAIL-fixed | ✅ fixed | `defd2ca5d` `5a20c8c6a` `23dd89a57` `7d9180521` `1b71cea5c` `4a8dd8f58` | ☐ |
| ANNOT-ORF-001 | B11 | 🟡 PASS-WITH-NOTES | ❌→fixed | ✅ CLEAN | `f546c4445` `866f02ad9` `8690148fd` `7323bb6a0` `8c5004091` `920013c59` | ☐ |
| ANNOT-GENE-001 | B11 | 🟡 PASS-WITH-NOTES | ❌→fixed | ✅ CLEAN (RBS score heuristic declared) | `3688014ca` `d85caa125` `b7712f246` `ffe651dc6` `98b91df81` `11fe9dfd8` | ☐ |
| ANNOT-PROM-001 | B11 | ❌ FAIL (unpaired boxes; unsourced variant library + score) | ❌→fixed | ✅ CLEAN | `de81f6456` `925b486d9` `f11e8bc7f` `c8ecc1792` `84cc418d1` `5bdfaf694` | ☐ |
| ANNOT-GFF-001 | B11 | 🟡 PASS-WITH-NOTES | ❌→fixed | ✅ CLEAN | `58ac4e17d` `23decb5c5` `8c5004091` `47b1d42fb` `6a824dbe3` `087d51099` | ☐ |
| ANNOT-CODING-001 | B11 | 🟡 PASS-WITH-NOTES (CPAT hexamer score correct; Fickett + CPAT probability missing) | ❌→fixed | ✅ CLEAN | `f13e473ec` `987ea6c1c` `1a7037743` `124e73f16` `1a5cb29b7` `dbcc7ae18` | ☐ |
| ANNOT-REPEAT-001 | B11 | 🟡 PASS-WITH-NOTES (definitions sourced; maximality, ACGT-only, both strands not implemented; private duplicates of RepeatFinder) | ❌→fixed | ✅ CLEAN | `3b96a9b34` `07ec38023` `ac0a26ca9` `6a70d38db` `d49b809c2` `80abf5d90` | ☐ |
| ANNOT-CODONUSAGE-001 | B11 | 🟡 PASS-WITH-NOTES (formula, pooling, sense codons, zero family, genetic code correct; RNA ignored; inline splitter + RSCU loop duplicated canonicals; primary citation wrong) | ❌→fixed | ✅ CLEAN | `4dfd66da0` `6e3b65c5a` `854cb9360` `fc4947695` `3ecff734f` `5cceae6eb` | ☐ |
| SPLICE-DONOR-001 | B11 | ❌ FAIL (binary IUPAC match fraction presented as the S&S 1987 model; U12 AT-only 6-nt; partial windows; no MaxEnt mode) | ❌→fixed | ✅ CLEAN | `016a6006b` `ef8542055` `0f6437333` `520c35ea7` `f563ecdb6` `3c45450ad` | ☐ |
| SPLICE-ACCEPTOR-001 | B11 | ❌ FAIL (acceptor "PWM" + PPT count + ad-hoc normalisation unsourced; U12 YCCAC weights + PPT unsourced; branch-point YNYURAC PWM unsourced) | ❌→fixed | ✅ CLEAN (U12 acceptor = IAOD-trained branch-site log-odds, EM-derived matrix, declared; F63) | `36ef96023` `e9c6152f0` `ce6f817f6` `6983f68ed` `0f0f90667` `8f3dc88e6` | ☐ |
| SPLICE-PREDICT-001 | B11 | ❌ FAIL (U12 typed from one site; non-canonical branch search; variable-term score; exon dropping broke tiling; unsourced event buckets; first-AUG/300-nt coding heuristic) | ❌→fixed | ✅ CLEAN (greedy selection declared; U12 typing = data-driven log-likelihood rule, F63) | `79aa196dd` `4e2bec80d` `09f39da0d` `dd630792b` `8b85d3b54` `2f0c1dfcf` | ☐ |
| SPLICE-MAXENT3-001 | B11 | 🟡 PASS-WITH-NOTES (`ScoreAcceptorMaxEnt` = real score3/me2x3acc1-9; but `CalculateMaxEntScore(Acceptor)` / MCP `maxent_score` was a PWM log-weight sum) | ❌→fixed | ✅ CLEAN | `87eff3768` `ca11717c1` `3c4eb3327` `60c5d556d` `eccd13a80` `b53c7f322` | ☐ |
| SPLICE-MAXENT5-001 | B11 | 🟡 PASS-WITH-NOTES (`ScoreDonorMaxEnt` = real score5/me2x5; but `CalculateMaxEntScore(Donor)` / MCP `maxent_score` was a "MaxEntScan-like" 9-column PWM) | ❌→fixed | ✅ CLEAN | `944dedeae` `ca11717c1` `5460585f8` `60c5d556d` `eccd13a80` `056eb6b72` | ☐ |
| RNA-STRUCT-001 | B12 | PASS-WITH-NOTES | FAIL (fixed) | FIXED | `0409ca999` `ee3cfca8f` `63608536a` `6edab7c3b` `122a83ca4` `0858d5658` | ☐ |
| RNA-STEMLOOP-001 | B12 | PASS-WITH-NOTES (docs corrected) | FAIL (fixed) | FIXED | `05cd35945` `bb82b7ec8` `681a5636e` `79dca825b` `d7896a989` `38d4eee39` | ☐ |
| RNA-ENERGY-001 | B12 | PASS-WITH-NOTES (docs corrected) | FAIL (fixed) | FIXED | `8e059fefa` `8346ce2d9` `7c2f8be20` `dd249b67a` `ff76c6146` `a0a58ac33` | ☐ |
| RNA-PAIR-001 | B12 | PASS-WITH-NOTES | FAIL (fixed) | FIXED | `ed211cd99` `440b2e505` `c74e2076b` `e0541d580` `dd249b67a` `6958d1fa8` | ☐ |
| RNA-HAIRPIN-001 | B12 | PASS-WITH-NOTES (docs corrected) | FAIL (fixed) | FIXED | `5baa40447` `b36d04257` `70449dc10` `484f8bbdd` `cca36174f` `4a376f7da` | ☐ |
| RNA-MFE-001 | B12 | PASS-WITH-NOTES (docs corrected: multiloop model, INV-03, Simplified banner) | FAIL (fixed) | FIXED | `211f2c70d` `59665e710` `a4d4de638` `6dc981d96` `ecdabbb1b` `009423dc7` | ☐ |
| RNA-PSEUDOKNOT-001 | B12 | PASS-WITH-NOTES (docs corrected) | PASS-WITH-NOTES (feature added) | FIXED | `520e0f939` `05292f4bc` `d6e143ff8` `a8a118482` `079a3a4ce` `5ddcbfcde` | ☐ |
| RNA-DOTBRACKET-001 | B12 | PASS-WITH-NOTES | FAIL (fixed) | FIXED | `0ed8d4b4c` `79389a889` `dd249b67a` `328a22e17` `0e4e67ec2` `ea60f7680` | ☐ |
| RNA-INVERT-001 | B12 | PASS-WITH-NOTES (docs corrected) | FAIL (fixed) | FIXED | `75889bc56` `18048c171` `14d2261d9` `deac959a3` `14632b192` `e935c4a43` | ☐ |
| RNA-PARTITION-001 | B12 | PASS-WITH-NOTES (docs corrected: k = 1.98717) | FAIL (fixed) | FIXED | `052b1e398` `6068aa17e` `54021a92c` `8c608ed07` `5534f3a80` `01977f1da` | ☐ |
| RNA-ACCESS-001 | B12 | PASS-WITH-NOTES (docs corrected; Evidence file created) | PASS (no numeric defect; API gap fixed) | FIXED | `1dbc347ed` `dc24720c1` `d1bccd728` `1b834694b` `3513f6416` `67a2f797e` | ☐ |
| RNA-PKPREDICT-001 | B12 | FAIL (docs claimed exact/heuristic-free; corrected) | FAIL (fixed) | FIXED | `83fbcc5ab` `55efae0e3` `562cd4145` `b5906590f` `7b1e125db` `b74842ea4` | ☐ |
| RNA-PKRECURSIVE-001 | B12 | FAIL (docs corrected) | FAIL (fixed) | FIXED | `55efae0e3` `ae0dfc54b` `b5906590f` `7b1e125db` `a1da5b3e4` `f175e110d` | ☐ |
| MIRNA-SEED-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `579f163a8` `aa11631f0` `f2962f304` `a08643cad` `458e4184c` `178a9e553` | ☐ |
| MIRNA-TARGET-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `e2e32fa3b` `937d2ae66` `de59ece45` `3f71f830d` `b284d5f01` `5f2fbd40e` | ☐ |
| MIRNA-PRECURSOR-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `1843d6155` `989c8a14c` `afe6e4133` `91c32e7f7` `95c411220` `a78cd40c3` | ☐ |
| MIRNA-PAIR-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `ed211cd99` `e0541d580` `6958d1fa8` `d83e05d5e` `918a8836c` `e3b2bb50d` | ☐ |
| MIRNA-CONTEXT-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `3d812b688` `04a677240` `3af8b2ccf` `82b739939` `a6ec69d6d` | ☐ |
| MIRNA-PCT-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `05fdf20fa` `46ec8493e` `84054157f` `3005be1ef` | ☐ |
| MIRNA-CLASSIFY-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `1907ccb7f` `e65c8463f` `69486871b` `e6710b67c` `b0a4b4dba` | ☐ |
| MIRNA-CLEAVAGE-001 | B13 | PASS-WITH-NOTES | FAIL→FIXED | FIXED | `e2e32fa3b` `f7b7abd42` `28bac6cbc` `ad393f073` `bc303efb8` `ad5b5783d` | ☐ |
| PROTMOTIF-FIND-001 | B14 | — | — | not reviewed | `566c54697` `dda0efbab` `f913bb146` `b003303aa` `26dc86948` `e413fa002` | ☐ |
| PROTMOTIF-PROSITE-001 | B14 | — | — | not reviewed | `de4ddcdb1` `1513221ea` `c3d4d6799` `16147ba97` `7dd3ab673` `07075b68b` | ☐ |
| PROTMOTIF-DOMAIN-001 | B14 | — | — | not reviewed | `bae1a8a14` `fb7daac68` `f913bb146` `13edac191` `ed7129cb1` `1f45b308b` | ☐ |
| PROTMOTIF-PATTERN-001 | B14 | — | — | not reviewed | `5d1247533` `0908c5f04` `f492b128f` `ea711e205` `deedc18ec` `38d9d436e` | ☐ |
| PROTMOTIF-SP-001 | B14 | — | — | not reviewed | `4f245812c` `12eadbfe6` `9612b4b96` `da7c84e67` `0873ef205` `d92a17c8e` | ☐ |
| PROTMOTIF-TM-001 | B14 | — | — | not reviewed | `e4de396ef` `25fe7f865` `6fca6d827` `4b871bba2` `6e627ebdd` `f38cbe03f` | ☐ |
| PROTMOTIF-CC-001 | B14 | — | — | not reviewed | `eb55fa79d` `12b13e4ec` `7507a49f0` `7672da9d1` `20ce56ec8` `67fb726c5` | ☐ |
| PROTMOTIF-LC-001 | B14 | — | — | not reviewed | `bb9f890f3` `1527877d2` `afd17cb39` `b2847ffc6` `a9ebc2c2b` `426a87c13` | ☐ |
| PROTMOTIF-COMMON-001 | B14 | — | — | not reviewed | `d7b350cc6` `0adc80447` `2f29e9a6d` `d6fcff11f` `5c4c37b49` | ☐ |
| PROTMOTIF-HMM-001 | B14 | — | — | not reviewed | `f91f6c4a0` `10a6fb875` `9aa570b73` `d05364034` `8a1dee021` `774ada4e4` | ☐ |
| DISORDER-PRED-001 | B15 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `06ce61d02` `540cb0dff` `1934ccea3` `24f8ca77c` `10b2cb67d` `4070a4a37` | ☐ |
| DISORDER-REGION-001 | B15 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `663a912f0` `4416f109a` `e90a75989` `d8efa332f` `5ff63a763` `fd6c59adf` | ☐ |
| DISORDER-MORF-001 | B15 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `721567614` `920bd895c` `05fff695e` `228e7f02e` `3d3ccd1bb` `8c1d28e1d` | ☐ |
| DISORDER-PROPENSITY-001 | B15 | ✅ PASS | 🟡 PASS-WITH-NOTES | ✅ CLEAN | `026765fac` `8bd6a5e1b` `98b44f1a8` `4e38210d0` `0af090e56` `a7ec48d90` | ☐ |
| DISORDER-LC-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `ee968b9af` `dc13c70fe` `9ce49bade` `40ccb1509` `d231f398f` `0879688b2` | ☐ |
| EPIGEN-CPG-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `bcb48202e` `547b4cdb6` `cf1d93cfb` `acb1a8d6c` `55a69e3d6` `3d2396c39` | ☐ |
| EPIGEN-METHYL-001 | B15 | 🟡 PASS-WITH-NOTES | 🟡 PASS-WITH-NOTES (+3 fixes) | ✅ CLEAN | `8ff51af7a` `60f2b4f40` `ea0103ced` `935371c2b` `44d4467a2` `8a8c78b90` | ☐ |
| EPIGEN-DMR-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `bac3b2510` `f59358fda` `acb1a8d6c` `45830eca4` `9857cc901` `dfbe229a4` | ☐ |
| EPIGEN-BISULF-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `659578107` `ed84544ab` `bab3f3508` `1ac2e97f6` `186c475d4` `91f575859` | ☐ |
| EPIGEN-CHROM-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `940c0a226` `c066419cf` `b60207b7c` `6d47f6cd8` `a07226220` `f5b548617` | ☐ |
| EPIGEN-AGE-001 | B15 | 🟡 PASS-WITH-NOTES | ❌ FAIL → 🟡 fixed | ✅ CLEAN | `ec26cdc3f` `f9af0b132` `3fdfb0154` `9a5654dfc` `5185a62f9` `08b38201e` | ☐ |
| PHYLO-DIST-001 | B16 | PASS-with-notes (L=0 case wrongly specified as 0) | FIXED | FIXED | `b45d0b765` `24402115d` `a4ad732b1` `c29e6375f` `ec9e37cb1` `18be272eb` | ☐ |
| PHYLO-TREE-001 | B16 | PASS-with-notes (NJ rooting / trifurcation docs stale; no rule for non-finite input) | FIXED | FIXED | `e33e9f836` `9e7930d3c` `3c0991f40` `97efc0aca` `0d504e527` `b973c1e05` | ☐ |
| PHYLO-NEWICK-001 | B16 | FAIL (comments / quoting wrongly scoped out; lossy F4 lengths) | FIXED | FIXED | `abb568dce` `89b72f49d` `3160e94f6` `956d8f52e` `c29e6375f` `0d7a08343` | ☐ |
| PHYLO-COMP-001 | B16 | PASS-with-notes (stale docs; no rule for different/repeated leaf names) | FIXED | FIXED | `0825d40f5` `3a53115ec` `c29e6375f` `f2cf51998` `4049d10c6` `40ad74d9e` | ☐ |
| PHYLO-BOOT-001 | B16 | FAIL (rooted-clade scoring of NJ trees described as correct) | FIXED | FIXED | `7d86d2c84` `3f492b584` `b3bd13a8a` `359c51a1e` `240088af0` `5f52dc6ca` | ☐ |
| PHYLO-STATS-001 | B16 | PASS-with-notes (spec said binary; tree is N-ary) | FIXED | FIXED | `edbacdad9` `6e5907cbb` `37f041936` `ba13c0d76` `240088af0` `8e521acae` | ☐ |
| POP-FREQ-001 | B16 | PASS-with-notes (unsourced edge semantics; multi-allelic missing) | FIXED | FIXED | `244df38c1` `6a9852103` `004dfe920` `1369a5a72` `0d14b6398` `b240ab1c3` | ☐ |
| POP-DIV-001 | B16 | PASS-with-notes (no missing-data model; fabricated 0 for undefined) | FIXED | FIXED | `52f5a5f2c` `fec2c72b4` `5c48afdb2` `2581b228f` `b01baa64b` `b240ab1c3` | ☐ |
| POP-HW-001 | B16 | PASS-with-notes (exact test missing) | FIXED | FIXED | `bb95aee7e` `fadbea302` `004dfe920` `27fb8a40d` `bbea81559` `105907a89` | ☐ |
| POP-FST-001 | B16 | PASS-with-notes (W&C cited, only Wright plug-in) | FIXED | FIXED | `cfabbb6d2` `0ddacceea` `4ad1cff8f` `004dfe920` `a511c6960` `85b336ffc` | ☐ |
| POP-LD-001 | B16 | FAIL (D = Cov/2; blocks by r² threshold) | FIXED | FIXED | `5c7808264` `0885cd52a` `cb9896dfd` `004dfe920` `d6d6c1ca2` `8cd3e4f51` | ☐ |
| POP-SELECT-001 | B16 | PASS-with-notes (Voight rules omitted; rehh default misquoted) | FIXED | FIXED | `f559e5578` `6c22f2b1e` `4de927224` `490335cc0` `efddba28d` `d98470836` | ☐ |
| POP-ANCESTRY-001 | B16 | PASS-with-notes | FIXED | FIXED | `b3d09ab29` `909848bd2` `6140f9493` `824358cf7` `e7540ccfd` `e96c7eb44` | ☐ |
| POP-ROH-001 | B16 | FAIL (not the PLINK algorithm it cited) | FIXED | FIXED | `a51aa7e6a` `0d5c33fdc` `fb0a2de41` `5b3482a6b` `b5b67c3b1` `d232647e9` | ☐ |
| META-CLASS-001 | B17 | PASS | PASS (after F1) | FIXED | `19c25e642` `ab6548a3b` `944fca93c` `d81acaa49` `ec4e9d486` `3875a520e` | ☐ |
| META-PROF-001 | B17 | PASS-WITH-NOTES (Evidence doc invariants corrected) | PASS | CLEAN | `13632d173` `c81ef58a4` `1b7ac38e9` `ffff99a09` `890a2e401` `a7292905f` | ☐ |
| META-ALPHA-001 | B17 | PASS (Chao 1984→1987 attribution for bias-corrected form corrected) | FAIL → FIXED | FIXED | `d589b2913` `1eb99ff7a` `3c5d51e62` `6f348d20d` `57088c570` `fb5630b8b` | ☐ |
| META-BETA-001 | B17 | FAIL → FIXED (empty-sample claim about SciPy was false; UniFrac declared as constant 0) | FAIL → FIXED | FIXED | `88ce3b948` `0627f8b8d` `e294f0613` `ffff99a09` `15f8d6ac7` `ebf7ba9b4` | ☐ |
| META-BIN-001 | B17 | FAIL → FIXED (proxies attributed to CheckM; "no deviations" claim false; wrong reference authors) | FAIL → FIXED | FIXED | `f40b95880` `a4a2f861b` `c21e0be50` `af6e14fa5` `4c2b7075f` `16e3b0cf8` | ☐ |
| META-FUNC-001 | B17 | FAIL → FIXED (search space defined as the matched signature length; no homology search) | FAIL → FIXED | FIXED (composition-based statistics: see WP10-12; was: needs a blastp driver in Alignment) | `ca5d33eaf` `14005a613` `a1cb70975` `cd0c95c22` `977f223fa` `bdf72d764` | ☐ |
| META-RESIST-001 | B17 | FAIL → FIXED (gapless one-strand model; "best gene per contig"; motif-length identity) | FAIL → FIXED | FIXED (composition-based statistics: see WP10-12; X-drop / E-value: see WP13) | `029e3aade` `b8447d68c` `1e379ae2a` `ed5288e93` `10ea5a0b4` `a1f9d7e20` | ☐ |
| META-PATHWAY-001 | B17 | FAIL → FIXED (degenerate tail claimed 1; universe convention unsourced) | FAIL → FIXED | FIXED | `d1ecc0bc9` `02f28f4a5` `6da657024` `252351774` `d5c80a765` `ced6d0d6c` | ☐ |
| META-TAXA-001 | B17 | FAIL → FIXED (asymptotic p presented as the SciPy default; no multiplicity correction) | FAIL → FIXED | FIXED | `ad9e7126a` `da06ef559` `a9a62d4db` `0fd081b64` `780827c7e` `47f46096c` | ☐ |
| META-CHECKM-001 | B17 | PASS-WITH-NOTES (detection was described as Viterbi vs GA1 in the TestSpec) | FAIL → FIXED | FIXED (one DOABLE left: `hmmalign` for strain heterogeneity, needs a B14 method) | `bec564a63` `036a0eec9` `a17d429a7` `581dd5f37` `843b49782` `c0b4d93d7` | ☐ |
| META-TETRA-001 | B17 | PASS-WITH-NOTES (Evidence assumed counting on the concatenated strand) | FAIL → FIXED | FIXED | `6310c0f50` `036a0eec9` `a5cb23087` `b5d556900` `843b49782` `dab2a3895` | ☐ |
| PANGEN-CORE-001 | B18 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `dbafec315` `7ed06ad09` `fc3c7b2a0` `bd1d54aa9` `1f2c32ef9` `8572d2ca6` | ☐ |
| PANGEN-CLUSTER-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `d2bf3718c` `5b945a56a` `9957b4753` `83ce903c7` `52755f852` `c6e57e032` | ☐ |
| PANGEN-HEAP-001 | B18 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `b38747a19` `955bde059` `47834cca2` `d913f1b43` `f56b5d366` `94a54445b` | ☐ |
| PANGEN-MARKER-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `4b587b1df` `44edb4ad5` `f90c0fdd9` `725de3a7b` `f200a8973` `4e5a34d36` | ☐ |
| COMPGEN-SYNTENY-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `5aa0b2532` `8ab783ae7` `35bcacb8f` `4571aae0d` `605ea74f8` `ad31b25d3` | ☐ |
| COMPGEN-ORTHO-001 | B18 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `96271a1e6` `00c5ea423` `fbf303b3f` `6586fe7fb` `75019a946` `421755f18` | ☐ |
| COMPGEN-REARR-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `4a4285977` `e4a1444b6` `c6c3b0169` `854ad5b51` `8b0502e37` `bf45675b1` | ☐ |
| COMPGEN-RBH-001 | B18 | PASS-WITH-NOTES | FAIL→fixed | FIXED | `28decc845` `4c3caf900` `d4fdff436` `4687b47b4` `c5d03e35e` `9fb0d3cb9` | ☐ |
| COMPGEN-COMPARE-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `13f36f960` `37c54d6df` `e932a6407` `c738249c0` `e275e7c0b` `4e1e5844e` | ☐ |
| COMPGEN-REVERSAL-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `5f36d55e4` `3d86b2b7c` `326807a15` `5c8330b6a` `9252769ce` `eecdefdab` | ☐ |
| COMPGEN-CLUSTER-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `ad52bbe2d` `654fe3363` `8af87d1e0` `78946031d` `ff40357c2` `72f14e724` | ☐ |
| COMPGEN-ANI-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `df0f6baea` `665dc3361` `2ef49f21a` `755932a24` `444bfeb96` `69c51fa02` | ☐ |
| COMPGEN-DOTPLOT-001 | B18 | FAIL→fixed | FAIL→fixed | FIXED | `f6d1db8c1` `0752d91e9` `29ce869c7` `17cf7399f` `fb94fe831` `f8c927269` | ☐ |
| CHROM-TELO-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `e6279d018` `01b6d4e55` `06dbe159e` `c6d7b957f` `f92c91832` `98e30dc82` | ☐ |
| CHROM-CENT-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED (localisation heuristic kept as declared LIMITATION) | `d5ec859ea` `26fb94a83` `64c8b3182` `921fb01ca` `1d44f3d37` `887a99459` | ☐ |
| CHROM-KARYO-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED (1 BLOCKED: 'ſ' fold inside B09 `SequenceAligner`) | `0bc04e578` `7a7cdd292` `ba8861eae` `9fdfb78a6` `5551599ed` `ab4348a2a` | ☐ |
| CHROM-ANEU-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `ff796b628` `d0034a86c` `a973e9b9f` `ae6fd9925` `93141a98a` `151a0a6f0` | ☐ |
| CHROM-SYNT-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED (compared with published SyRI output, A14) | `e4c5861e3` `9dfe8fee4` `3b01c634a` `5aadc2ae4` `c9e90f63a` `f240d9a11` | ☐ |
| CHROM-ALPHASAT-001 | B19 | FAIL → PASS | FAIL → PASS | FIXED, 1 BLOCKED (SF18) | `5f1e78ad0` `15b20caae` `6216a5da6` `c65a3e07b` `2ea364da9` `c0c2a5980` | ☐ |
| CHROM-HOR-001 | B19 | PASS-WITH-NOTES | FAIL → PASS | FIXED | `5f1e78ad0` `fcb5a4bc5` `6216a5da6` `c65a3e07b` `c21bf52e2` `c0c2a5980` | ☐ |
| TRANS-EXPR-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `ad26f4ffd` `7122c87a1` `6154ad7c3` `22d283f87` `5034d234e` `7fbbe8941` | ☐ |
| TRANS-DIFF-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `2d5cc4d6b` `deb32560d` `7be050d60` `8d11a54d3` `dc09448f9` `09b84c205` | ☐ |
| TRANS-SPLICE-001 | B19 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `80ed7c0f3` `dfa368702` `86bdd217a` `ab4a54ba7` `51d099c47` `869f1fa12` | ☐ |
| PARSE-FASTA-001 | B20 | PASS-with-fixes | PASS-with-fixes | 🔧 fixed | `c57912072` `d977e955a` `d904fe3a9` `c138148d7` `ef3d5ef63` `bd6ba9460` | ☐ |
| PARSE-FASTQ-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 7 fixes) | `99d8b890f` `6dbe2cbf9` `2539cf1fb` `7977bdde8` `503a56cee` `e2b05c62c` | ☐ |
| PARSE-BED-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 9 fixes) | `d3f220b2d` `6fe820d70` `a0217cdc5` `6d35cbcc7` `ddc988944` `d4e55653f` | ☐ |
| PARSE-VCF-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 10 fixes) | `ebbb642c8` `dd94a7819` `2e17df242` `984dd1dca` `b13925d22` `e6014e67b` | ☐ |
| PARSE-GFF-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 8 fixes) | `966d1b499` `7dbb2946c` `03a6804b0` `9657a034e` `82869effe` `8fd3b3acd` | ☐ |
| PARSE-GENBANK-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 9 fixes) | `f151e51e9` `0dc9d22d7` `f14d5cca7` `30d4f7b16` `44b302586` `c1adf0159` | ☐ |
| PARSE-EMBL-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 9 fixes) | `342e98d1f` `5dfac5a49` `0fccc3d6e` `b8956db49` `d40318fb1` `b92e8ec0a` | ☐ |
| QUALITY-PHRED-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 3 fixes) | `d151d8f4f` `8f4f606b3` `2467b33f6` `703f8764c` `6183dfe9f` `b35767458` | ☐ |
| QUALITY-STATS-001 | B20 | 🟡 PASS-with-fixes | ❌→🔧 fixed | ✅ CLEAN (🔧 7 fixes) | `7735a6e6f` `32e9f11df` `8b3ce7b52` `31b6354a1` `6183dfe9f` `08aa81f6b` | ☐ |
| VARIANT-CALL-001 | B21 | PASS-WITH-NOTES (doc wrongly said indels not left-aligned) | FAIL→FIXED | FIXED | `d31c1d7d5` `744b87f09` `9a5654dfc` `f99c1c4c5` `166c88bab` `493cd104a` | ☐ |
| VARIANT-SNP-001 | B21 | PASS-WITH-NOTES (doc claimed case-insensitive; unequal-length truncation treated as assumption) | FAIL→FIXED | FIXED | `a8a684882` `9710ae416` `c724a496a` `df27d0b7e` `0a18f3a47` `5a26335f9` | ☐ |
| VARIANT-INDEL-001 | B21 | FAIL→FIXED (k-base indel described as k events; VCF output claimed padded) | FAIL→FIXED | FIXED | `47385dfca` `b0f0fbc85` `0524c1021` `5812965ca` `89ef8837a` `c3d93d3e0` | ☐ |
| VARIANT-ANNOT-001 | B21 | FAIL→FIXED (documented as "simplified", forward strand only, several methods unsourced) | FAIL→FIXED | FIXED (open items for the audit loop below) | `0ecea7e69` `5b4dd805d` `05af1d8f9` `648dd591f` `d87101599` `7a1d65d46` | ☐ |
| SV-DETECT-001 | B21 | FAIL→FIXED (linear sweep called "BreakDancer-style"; unsourced merge/annotate/genotype rules) | FAIL→FIXED | FIXED (open items below) | `182ecdb0c` `32cc779c6` `00dbef6b1` `17edb3fa4` `4bd3b4f7f` `fe3d6794d` | ☐ |
| SV-BREAKPOINT-001 | B21 | PASS-WITH-NOTES (description corrected) | FAIL→FIXED | FIXED (open item A6) | `9a69e4a56` `59811dacf` `803252bf2` `e638d48f0` `eb6b8b054` `2dfac5ca1` | ☐ |
| SV-CNV-001 | B21 | FAIL→FIXED (zero-depth "no-call"; "CBS-like" heuristic) | FAIL→FIXED | FIXED (open items A7) | `b6a84e723` `e525e3116` `7d105f6d3` `0c6c87b6d` `1fd1989ba` | ☐ |
| ONCO-SOMATIC-001 | B22 | PASS-with-fixes | PASS | ☑ fixed | `f03f05994` `9d0181a7e` `442ce886b` `6c3de9280` `cb637f86b` `1d2674a92` | ☐ |
| ONCO-VAF-001 | B22 | PASS-with-notes | FAIL → PASS | ☑ fixed | `89a203424` `cce387f34` `ff77930f6` `73d0e4fa8` `f8b3e9ea5` `1f5c7cc22` | ☐ |
| ONCO-DRIVER-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed | `a2bd6bf04` `5f2e01c34` `98b9abc5f` `9073c3709` `40214c4df` `77046d1ec` | ☐ |
| ONCO-ARTIFACT-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed (ClassifyArtifact screen → audit A1) | `c54efebcd` `c28e3bd4e` `ee6df31c1` `590b7e54f` `c246ca4f1` `6e900011a` | ☐ |
| ONCO-ANNOT-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed | `05e9e9fa1` `d4ef2c36c` `df845ad3a` `d142e1d68` `f0dca3153` `fd345734b` | ☐ |
| ONCO-TMB-001 | B22 | FAIL → PASS | PASS-with-notes | ☑ fixed (SGZ → audit A2) | `b1df2d284` `686612901` `2b3fafaf9` `ce470cf4d` `5a9e7a7f1` `67401217e` | ☐ |
| ONCO-MSI-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed (tumor-only mode added in audit WP5, F13) | `fc77cca40` `1f05cb6a6` `643a974d3` `6d65923c9` `5fe76edfb` `7c73b1763` | ☐ |
| ONCO-HRD-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed | `76967da42` `a197fb86c` `11c183553` `7bb6dfb2a` `601cfbdf9` `14e3075d2` | ☐ |
| ONCO-LOH-001 | B22 | FAIL → PASS | FAIL → PASS | ☑ fixed (classification/arm-level/%gLOH → audit A4) | `2e9b2562e` `faeb1e192` `c3a8a2fe9` `2554f7a19` `62be25cbb` `e1afe7b85` | ☐ |
| ONCO-SIG-001 | B23 | ⚠️ (channel-order doc gap) | ✅ (192/192 vs SPMG port) | FIXED (docs + dedup; no numeric change) | `42cf5cf05` `8cb9903eb` `f4a6a1ae5` `13097dad2` `edd39abe1` `7d60167f1` | ☐ |
| ONCO-SIG-002 | B23 | — | — | not reviewed | `70d29d0e6` `63d7fac4f` `2c404cc9e` `db68bcbde` `2a0e3ac75` `2bcfb0ff0` | ☐ |
| ONCO-SIG-003 | B23 | ⚠️→✅ | ❌→fixed | FIXED | `3f3b34e76` `3c5a975fe` `db68bcbde` `4b5c11602` `ec7c9d410` `853707a53` | ☐ |
| ONCO-SIG-004 | B23 | ✅ (notes) | ✅ (notes) | FIXED | `6f03ac3a0` `cd2346b7c` `9ad5cd7b6` `9e9a1f28c` `234aa6643` `d155c44c1` | ☐ |
| ONCO-FUSION-001 | B23 | ❌ (support rule, ordering misdescribed) | ❌→fixed | FIXED | `f0aea9981` `ee9689061` `bb6d6865b` `30fc0c0c2` `2328f874c` `8fbc3530c` | ☐ |
| ONCO-FUSION-002 | B23 | ✅ | ❌→fixed | FIXED | `d0cadf822` `34ef95d73` `e8152b410` `00c32636f` `4ad8d343b` `dbad3dbf3` | ☐ |
| ONCO-FUSION-003 | B23 | ❌ (CDS-only frame claim) | ❌→fixed | FIXED | `44c3fb9d2` `089ad749c` `e4ccd41b6` `7d6138cee` `a27cc8008` `70aa7034a` | ☐ |
| ONCO-CNA-001 | B24 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `2c15f3ca2` `94fd19159` `c4b1520f4` `f07c45237` `2e8e58b5a` `cafa15c87` | ☐ |
| ONCO-CNA-002 | B24 | PASS-WITH-NOTES | PASS-WITH-NOTES (after F4) | FIXED | `f23c2b06e` `7fc0ddbd1` `e214d70cd` `99f337cf6` `9b3202c8f` `bc86794e8` | ☐ |
| ONCO-CNA-003 | B24 | PASS | FAIL → fixed | FIXED | `c35c48565` `d40f826d6` `aa4abff26` `ecd1966ad` `416744764` `fcbacc5bc` | ☐ |
| ONCO-PURITY-001 | B24 | PASS | FAIL (in B22 file) | FIXED | `c3d946bc0` `b53fc11d3` `999567226` `f4f18402f` `5ffc60b01` `04529dad4` | ☐ |
| ONCO-PLOIDY-001 | B24 | FAIL → corrected | FAIL → fixed | FIXED | `b2475e921` `4d1b94d88` `08df79e18` `b175277f8` `fdf583e25` `e60b35d11` | ☐ |
| ONCO-ASCAT-001 | B24 | FAIL → corrected | FAIL → fixed | FIXED | `98718bf66` `c3d946bc0` `21f22afa8` `99b1cb1fa` `b354c08c7` `6585e8f0e` | ☐ |
| ONCO-CLONAL-001 | B24 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `5a94942d2` `21e387575` `18a49f353` `3e4b26d01` `b4701bd95` `d885802fa` | ☐ |
| ONCO-CCF-001 | B24 | FAIL → corrected | FAIL → fixed | FIXED | `6b172c944` `685376cc1` `7e40c60d5` `90f75a142` `acb4d0824` `c45f4bb4e` | ☐ |
| ONCO-PHYLO-001 | B24 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `21e354b41` `1c04dfab6` `c69915aa0` `372575f7f` `3bb86f375` `57c2be1cc` | ☐ |
| ONCO-HETERO-001 | B24 | PASS-WITH-NOTES | FAIL → fixed | FIXED | `60367fe37` `3e5c55ff7` `e7ed7ce32` `1699eebb8` `03cc616ef` `96f79ec3e` | ☐ |
| ONCO-CTDNA-001 | B25 | 🟡 (3.3 pg/GE field convention vs 3.205 pg primary; kept, documented) | ❌→✅ | FIXED | `ee0a314b2` `3df909e11` `50bf58d5e` `112506bb9` `f889d5915` `f640eb404` | ☐ |
| ONCO-MRD-001 | B25 | PASS-WITH-NOTES | FAIL→✅ | FIXED | `f8b192f62` `19322e24b` `84ac7d368` `52762dced` `ea6d7a985` `f7ecc4471` | ☐ |
| ONCO-CHIP-001 | B25 | ❌→✅ | ❌→✅ | FIXED | `72d64eeaa` `31569389d` `730939482` `f7ecc4471` `eb5e0f7f8` `4efad2227` | ☐ |
| ONCO-HLA-001 | B25 | ❌→🟡 | ❌→✅ | FIXED | `46ebc0ef5` `f64ede0f9` `ea6bdcb6f` `bd117f90f` `68c43e356` `2f154464d` | ☐ |
| ONCO-ACTION-001 | B25 | 🟡 (V2 PDF / SOP not re-opened; confirmed in OncoKB source) | ❌→✅ | FIXED | `a4cc83089` `148a7b1ea` `9f3174744` `293c43aa3` `6a33e3c70` `c6ab5f427` | ☐ |
| ONCO-SV-001 | B25 | ❌→✅ | ❌→✅ | FIXED | `0d9c6356d` `28f6bfd66` `7ed4a5945` `9ef3c4150` `c9f463365` `ad32aa97d` | ☐ |
| ONCO-EXPR-001 | B25 | ❌→🟡 (Tomlins paper not opened) | ❌→✅ | FIXED | `5222c2ae9` `6df1d5848` `3b7f13f6f` `f734cc3fc` `92e39cb06` `83d1846bf` | ☐ |
| ONCO-NEO-001 | B26 | PASS-WITH-NOTES (default length 8–14 vs docs 8–11 aligned; stop-gain unspecified) | FAIL → FIXED | FIXED | `6bbad85da` `93fc76621` `ea992b890` `7dac915c4` `f04f07e64` `f97d7fa2c` | ☐ |
| ONCO-MHC-001 | B26 | FAIL → FIXED (SMM scale in Evidence/TestSpec/doc was the NN transform; class II range is IEDB's "typical" range) | PASS-WITH-NOTES (IC50 / %Rank classifiers, length gates) | FIXED | `fc82c47f9` `13a9268a9` `f7ecc4471` `a75821ec2` `66c244913` `126a161e0` | ☐ |
| ONCO-IMMUNE-001 | B26 | PASS-WITH-NOTES (formulas and constants right; common-gene list not embedded, `DefaultSignatureMatrix` is a toy) | FAIL → FIXED | FIXED | `28280ae30` `af81049fe` `a6dab8724` `ee8a3779e` `a036fec29` `8efc04263` | ☐ |
| MHC-NN-001 | B26 | PASS-WITH-NOTES (formulas, constants, topology, ensemble match mhcflurry 2.0.6 / 2.1.5 / 2.5.45; two wrong claims in the description: geometric mean, length window) | FAIL → FIXED | FIXED | `43f5a3e25` `775a29a16` `75e4418c7` `6efb667d8` `e6065f4b4` `6a69bfea6` | ☐ |
| MHC-MATRIX-001 | B26 | FAIL → FIXED | FAIL → FIXED | FIXED | `fc82c47f9` `75e4418c7` `6efb667d8` `83d389f51` `9817f836a` `13873ffc6` | ☐ |
| IMMUNE-NUSVR-001 | B26 | PASS-WITH-NOTES (description claimed sklearn agreement; the C# pipeline was not CIBERSORT's) | FAIL → FIXED | FIXED | `28280ae30` `a6dab8724` `75e4418c7` `6efb667d8` `8bbcc01cc` `228ab58c4` | ☐ |
| IO-BAM-001 | B27 | - | - | TODO | `33fea269c` | ☐ |
| IO-FAIDX-001 | B27 | 🟡 PASS-WITH-NOTES | ❌→✅ fixed | ✅ CLEAN | `5ec78b9c6` `00ecdd4bc` `1acd67187` `25ae49770` | ☐ |
| QC-ADAPTER-001 | B27 | - | - | TODO | — | ☐ |
| READ-DEDUP-001 | B27 | - | - | TODO | — | ☐ |
| READ-BQSR-001 | B27 | - | - | TODO | — | ☐ |
| IDX-FM-001 | B27 | - | - | TODO | — | ☐ |
| MAP-SEEDEXTEND-001 | B27 | - | - | TODO | — | ☐ |
| MAP-RNA-001 | B27 | - | - | TODO | — | ☐ |
| MAP-QUANT-001 | B27 | - | - | TODO | — | ☐ |
| VARIANT-SOMATIC-BAM-001 | B28 | — | — | not reviewed | — | ☐ |
| VARIANT-HAPLO-001 | B28 | — | — | not reviewed | — | ☐ |
| VARIANT-GLK-001 | B28 | — | — | not reviewed | — | ☐ |
| VARIANT-GERMLINE-001 | B28 | — | — | not reviewed | — | ☐ |
| VARIANT-NORM-001 | B28 | — | — | not reviewed | — | ☐ |
| PHASE-READ-001 | B28 | — | — | not reviewed | — | ☐ |
| ONCO-ARTIFACT-BAM-001 | B28 | — | — | not reviewed | — | ☐ |
| FUSION-READS-001 | B28 | — | — | not reviewed | — | ☐ |
| QC-IDENTITY-001 | B28 | — | — | not reviewed | — | ☐ |
| HLA-DB-001 | B29 | — | — | pending | `41f7be6af` `edb63f5b4` `06d3bc771` `2c14db9bf` | ☐ |
| HLA-TYPE-I-001 | B29 | — | — | WAITING (MAP-SEEDEXTEND-001, IO-BAM-001 of B27) | — | ☐ |
| HLA-TYPE-II-001 | B29 | — | — | WAITING (MAP-SEEDEXTEND-001, IO-BAM-001 of B27) | — | ☐ |
| ONCO-LOHHLA-001 | B29 | — | — | WAITING (MAP-SEEDEXTEND-001, IO-BAM-001 of B27) | — | ☐ |
| MHC-WEIGHTS-001 | B29 | — | — | pending | `f793b9497` `218e50046` `cd50028a1` | ☐ |
| DATA-RESOURCES-001 | B29 | — | — | in progress (U1) | `c1f7a4741` `531a05230` `4caf788b1` `e93f1c899` | ☐ |
| NEO-PROTEIN-001 | B30 | - | - | PENDING (U1) | `f099b7891` `d28e26153` `c600ee474` `c81f4a518` | ☐ |
| NEO-FRAMESHIFT-001 | B30 | - | - | PENDING | — | ☐ |
| NEO-INFRAME-001 | B30 | - | - | PENDING | — | ☐ |
| NEO-PHASED-001 | B30 | - | - | WAITING ON PHASE-READ-001 (B28, not started) | — | ☐ |
| NEO-FUSION-001 | B30 | - | - | PENDING | — | ☐ |
| NEO-SPLICE-001 | B30 | - | - | WAITING ON MAP-RNA-001 (B27, not started); SPLICE-PREDICT-001 to be checked | — | ☐ |
| NEO-NONCANON-001 | B30 | - | - | WAITING ON MAP-RNA-001 (B27, not started) | — | ☐ |
| ONCO-MHCII-001 | B31 | - | - | U1-U3 done (0424d327); NOT waiting on MHC-WEIGHTS-001 (MHCflurry has no class II; B29 marks it BLOCKED): code can start now, IEDB PSSM comblib/Sturniolo | `0424d3273` `875c8ff1a` | ☐ |
| NEO-PROCESS-001 | B31 | - | - | U1-U3 done (b55f454d); U4-U7 in progress (parallel worktree) | `b55f454df` `e2467a10d` | ☐ |
| NEO-STABILITY-001 | B31 | - | - | U1-U3 done (e04e236f); U4-U7 in progress | `e04e236fd` | ☐ |
| ONCO-IMMUNOGEN-001 | B31 | - | - | U1-U3 done (396ce761); U4-U7 in progress | `396ce7613` | ☐ |
| ONCO-NEOFITNESS-001 | B31 | - | - | U1-U3 done (02c69f38); U4-U7 starts after ONCO-IMMUNOGEN-001 primitives land | `02c69f38f` | ☐ |
| NEO-TCR-001 | B31 | - | - | U1-U7 done (81b6aa82; 38 tests, fast tier green); MCP WAITING ON MCP-ONCO-001; U8 pending | `9ef864a6a` `84a324653` | ☐ |
| NEO-SELF-001 | B31 | - | - | WAITING ON the protein multi-string collection index (suffix-tree campaign) and DATA-RESOURCES-001 use | — | ☐ |
| NEO-EXPR-001 | B31 | - | - | U1-U3 done (6ead9c29); U4-U7 in progress (caller-supplied TPM path) | `6ead9c292` | ☐ |
| NEO-RANK-001 | B31 | - | - | pending (last; needs NEO-* of B30) | — | ☐ |
| NEO-EXTERNAL-001 | B31 | - | - | U1-U3 done (bdde1e06); funnel takes open-model ranks via delegate so no compile dependency on B29: code can start now | `bdde1e06f` `943360402` | ☐ |
| MRNA-EPITOPE-ORDER-001 | B32 | - | - | WAITING ON NEO-RANK-001 (B31) | — | ☐ |
| MRNA-LINKER-001 | B32 | PASS-WITH-NOTES | FAIL->FIXED (F1, F2) | DONE (U1-U8) | `54089f10e` `83f6a9a9b` `0f395f02c` `9241eb0c7` `ce5bcf054` | ☐ |
| MRNA-SIGNAL-001 | B32 | PASS-WITH-NOTES | FAIL->FIXED (F1) | DONE (U1-U8) | `54089f10e` `83f6a9a9b` `0f395f02c` `27e89a3ad` `ec4518e72` | ☐ |
| MRNA-CODON-STRUCT-001 | B32 | PASS | PASS-WITH-NOTES (F12, F13) | DONE (U1-U8); clean-room LinearDesign (licence/patent flag in QUEUE owner requests) | `094353a16` `1c249ed5e` `285ad1eaa` `495673056` `e4dd6e87c` `98ee22f95` | ☐ |
| MRNA-UTR-001 | B32 | PASS | PASS (F9 MCP layer fixed) | DONE (U1-U8); class lives in Seqeron.Genomics.Annotation (project-cycle reason) | `c5d738a1d` `462f3f8ab` `ff775cab6` `7fc93d549` `cf86aca5d` `5ca98d2d0` | ☐ |
| MRNA-TAIL-CAP-001 | B32 | PASS | PASS-WITH-NOTES | DONE (U1-U8) | `1ab8b68f1` `9f91efced` `e652f7629` `c09c6ec35` | ☐ |
| MRNA-MODNUC-001 | B32 | PASS-WITH-NOTES | FAIL->FIXED (F3-F5) | DONE (U1-U8); m1Psi/m5C/5moU BLOCKED (see Limitations) | `4c45bc334` `1ee7e0c3b` `5428f103a` `dbf96f249` `289b70ea7` `f431ffad0` | ☐ |
| MRNA-IVT-001 | B32 | PASS-WITH-NOTES | FAIL->FIXED (F6-F8) | DONE (U1-U8) | `28788b148` `cad4ce530` `5a4b7abc3` `f85540573` `d42d076d3` `02f2403f0` | ☐ |
| MRNA-IMMUNOSTIM-001 | B32 | PASS | PASS (F10 test gap closed) | DONE (U1-U8) | `c5d738a1d` `ff775cab6` `7fc93d549` `615fd70d7` `68875220e` | ☐ |
| MRNA-STABILITY-001 | B32 | PASS | PASS-WITH-NOTES (F14, F15); tolerance revision accepted | DONE (U1-U8); 5'UTR ribosome-load BLOCKED | `94776778a` `14494701a` `c9f54da88` `c1611752c` `26cc01c77` `8e31d8199` | ☐ |
| MRNA-ASSEMBLE-001 | B32 | PASS | PASS (F16-F18 fixed) | DONE (U1-U8) except the EPITOPE-ORDER hook (identity orderer; `IEpitopeOrderer` extension point); class lives in Seqeron.Genomics.Annotation | `b49294afa` `cb7c89690` `8b0506436` `c9f54da88` `5254b26af` `eedd4e9f9` | ☐ |
| TCR-ASSEMBLE-001 | B33 | — | — | not reviewed | — | ☐ |
| REPORT-VACCINE-001 | B33 | — | — | not reviewed | — | ☐ |
| BENCH-NEO-001 | B33 | — | — | not reviewed | — | ☐ |
| BENCH-MAP-001 | B33 | — | — | not reviewed | — | ☐ |
| BENCH-SOMATIC-001 | B33 | — | — | not reviewed | — | ☐ |
| BENCH-HLA-001 | B33 | — | — | not reviewed | — | ☐ |
| INFRA-STREAM-001 | B33 | — | — | not reviewed | — | ☐ |
| `src/SuffixTree/**` | B05 | — | — | not reviewed | — | ☐ |
| `Alignment/SequenceAligner.cs` | B09 | — | — | not reviewed | — | ☐ |
| `Seqeron.Genomics.IO/**` | B20 | — | — | not reviewed | — | ☐ |
| `Annotation/VariantCaller.cs, | B21 | — | — | not reviewed | — | ☐ |
| VariantAnnotator.cs` | B21 | — | — | not reviewed | — | ☐ |
| `Oncology/OncologyAnalyzer.ClinicalMisc.cs` | B25 | — | — | not reviewed | — | ☐ |
| `Oncology/OncologyAnalyzer.Neoantigen.cs, | B26 | — | — | not reviewed | — | ☐ |
| MhcflurryAffinityPredictor.cs` | B26 | — | — | not reviewed | — | ☐ |
| MCP-ONCO-001 | B34 | pending (U8) | pending (U8) | U5 + U6 DONE — 187 tools and 187 doc pairs, server 0 errors / 0 warnings, **1596 of 1602 tests green**; 8 binding defects open (G1-G6, A1-A3), fix pass paused mid-G1 | `25e44bb7b` `247451147` | ☐ |
| MCP-GAP-001 | B34 | - | - | U1-U3 DONE (Evidence + TestSpec, 38 items audited: 32 exposed, 5 needing tools, 1 not exposable); U4 tests written for all 13 proposed tools but **never compiled or run** — paused before the first build; U5/U6 not started | `d2ef71ca1` | ☐ |
| MCP-WORKSPACE-001 | B34 | 🟡 PASS-WITH-NOTES (U8) | ❌ FAIL (U8) -> ✅ PASS after the fix phase | ✅ DONE — all 12 defects (D1-D12) and all 5 Stage-A notes (A1-A5) closed with tests; 234 tests, 0 failed, 0 skipped, 0 warnings | `2f3fe2da1` `26869fa92` `b7b79e503` `0fbac3102` `e5929fa8e` `b2e84693d` | ☐ |
| MCP-VACCINE-FLOW-001 | B34 | - | - | PENDING (waits for B27-B33 tools) | — | ☐ |

## Batches with units not yet recorded as reviewed

- B03: 4 unit(s) without a verdict row in `B03.md`
- B04: 3 unit(s) without a verdict row in `B04.md`
- B05: 1 unit(s) without a verdict row in `B05.md`
- B09: 9 unit(s) without a verdict row in `B09.md`
- B14: 10 unit(s) without a verdict row in `B14.md`
- B20: 1 unit(s) without a verdict row in `B20.md`
- B21: 2 unit(s) without a verdict row in `B21.md`
- B23: 1 unit(s) without a verdict row in `B23.md`
- B25: 1 unit(s) without a verdict row in `B25.md`
- B26: 2 unit(s) without a verdict row in `B26.md`
- B28: 9 unit(s) without a verdict row in `B28.md`
- B33: 7 unit(s) without a verdict row in `B33.md`
