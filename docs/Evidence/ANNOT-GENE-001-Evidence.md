# Evidence Artifact: ANNOT-GENE-001

**Test Unit ID:** ANNOT-GENE-001
**Algorithm:** Gene prediction / ribosome binding sites (`GenomeAnnotator.PredictGenes`, `FindRibosomeBindingSites*`, `TrainRbsModel`, `ClassifyRbsStart`)
**Date Collected:** 2026-11-25 (review-2026-09 B11, F4–F6 and audit item A2 / F44)

---

## Online sources (what was actually opened)

### Hyatt D et al. (2010) Prodigal — BMC Bioinformatics 11:119
Algorithm description (nodes = candidate start/stop codons; log-odds scores for coding, RBS and start type; single-genome
self-training; dynamic programming over the node graph). Primary reference of the implemented method.

### Prodigal source V2.6.3 (specification of formulas and constants only)
`raw.githubusercontent.com/hyattpd/Prodigal/GoogleImport/{node.c,node.h,sequence.c,dprog.c,dprog.h,gene.c,training.c,training.h,main.c}`
fetched with a neutral User-Agent. Prodigal is GPL-3: the C# engine (`ProdigalStartModel.cs`) is a clean-room
re-implementation of the published algorithm using the source only as the specification of facts — bin definitions
(`shine_dalgarno_exact/_mm`), scoring formulas (`score_nodes`, `raw_coding_score`, `rbs_score`, `train_starts_sd`,
`calc_dicodon_gene`, `intergenic_mod`, `dprog`/`score_connection`, `tweak_final_starts`) and numeric constants
(st_wt 4.35, ±4/±5 clamps, 10 training iterations, sthresh 35, windows 6–20 nt / 15 nt spacer, MIN_GENE 90 …). No code text
and no trained file is bundled; the trained model is always estimated from the caller's own genome.

### Oracle genomes (raw.githubusercontent.com/valburkin/GenLabs.Genome, GenBank records, no usage restriction per NCBI policy)
* `escherichia_coli.txt` — E. coli K-12 MG1655, GenBank U00096.2, 4,639,675 bp
* `salmonella_enterica.txt` — S. enterica Typhi CT18, GenBank AL513382.1, 4,809,037 bp 

(E. coli file sha256 `b1d61ce0fac63311a301966a65d052c8061b6747afc537f879192027f14308f1`; S. enterica `8545234d1b00441965b1f546d6d8d1e14c480b51375081a25bdf9733da1f088a`.) NCBI/Ensembl were not needed.

### Oracle binary
`apt-get install prodigal` → Prodigal V2.6.3 (Ubuntu 1:2.6.3-6). Runs: `prodigal -i g.fa -t g.trn` (single-genome training,
binary training file), `prodigal -i g.fa -t g.trn -f gff -o g.gff -s g.starts` (genes + per-node start-score file).
The `.trn` file is the raw `struct _training` (doubles); `gc` @0, `st_wt` @16, `bias[3]` @24, `type_wt[3]` @48,
`uses_sd` @72, `rbs_wt[28]` @80 were read with Python `struct`.

---

## Stage A — definition

Previous behaviour (B11 F4–F6, kept as the default): RBS score = motif length / 6; start = most upstream ATG/GTG/TTG per
stop. The blocker recorded in earlier rounds ("needs genome-trained weights") is not proof of impossibility: Prodigal trains
the weights self-supervised on the input genome (single-genome mode, ≥ 20 kb), so the whole method can be implemented.

## Implemented (opt-in; defaults unchanged)

| API | Behaviour |
|---|---|
| `GenomeAnnotator.TrainRbsModel(genome)` | Prodigal single-genome training: nodes → GC-frame bias DP → dicodon model → 10 iterations of `train_starts_sd` → `RbsModel` (28 RBS-bin + 3 start-type log-odds, upstream composition, coding model, SD-usage decision). |
| `TrainRbsModel(genome, genes)` | Same estimator with a caller-supplied gene set as the "real" starts (no coding re-choice). |
| `ClassifyRbsStart(seq, start, strand, model?)` | Prodigal `rbs_score` bins (best exact + one-mismatch motif in the −20…−6 window → bin). |
| `FindRibosomeBindingSites*(…, RbsScoreMode.LogOdds, model?)` | Hit score = weight of the hit's motif/spacer bin; default `MotifLength` (= len/6) unchanged. |
| `PredictGenes(…, StartSelection.ProdigalScore, model?)` | Per stop, argmax of Prodigal start score (coding + RBS + type + upstream). |
| `PredictGenes(…, StartSelection.ProdigalDynamicProgramming, model?)` | Complete Prodigal gene model (DP + `eliminate_bad_genes` + `tweak_final_starts`). |

Non-SD genomes (R2-7, F54): when `determine_sd_usage` gives `uses_sd` = 0, Prodigal's motif-discovery trainer `train_starts_nonsd`
(`find_best_upstream_motif`, `update_motif_counts`, `build_coverage_map`, the non-SD branch of `score_nodes`: `rscore = st_wt*mot.score`, replaced by the SD
score when smaller and `no_mot` > -0.5) is implemented from the V2.6.3 source as specification (clean-room, no trained data bundled).
`RbsModel.MotifWeight(motif, spacerClass)` / `NoMotifWeight` expose `mot_wt` / `no_mot`.
Translation tables and multi-record input (R2-8, F55): see "Stage B (R2-8)" below.
Not ported: metagenomic mode (`-p meta`, pre-trained tables are GPL data); masking (`-m`); `-c` closed ends.

## Stage B — numerical cross-check against the Prodigal V2.6.3 binary

**1. Training output (`-t`), full genomes.** All 28 `rbs_wt` and 3 `type_wt`: max |diff| ≤ 5e-5 (the 4-decimal print of the comparison
script) on both genomes; `uses_sd` = 1 on both. E. coli: type_wt = (0.9069, −1.5143, −2.9429); rbs_wt[27] (AGGAGG, spacer 5–10) = 3.269,
rbs_wt[0] (no motif) = −1.9086; S. enterica: type_wt = (0.8284, −1.3498, −2.6635), rbs_wt[27] = 2.9485, rbs_wt[0] = −1.8318.
On the 150 kb E. coli slice used by the unit tests all weights agree to < 1e-9 (locked in the test).

**2. Node scores (`-s` start file), E. coli, all 192,610 start nodes.** coding score (CodPot), start score (StrtSc), RBS score (RBSScr),
upstream score (UpsScr) and type score (TypeScr): 0 nodes differ by more than the file's 2-decimal rounding (max |diff| = 0.005 for
every column); 0 nodes missing.

**3. Gene predictions (`-f gff`), DP mode.** E. coli: 4314/4314 genes identical (begin, end, strand); S. enterica: 4676/4676 identical;
150 kb slice: 129/129 identical.

**4. Start-site agreement of the ORF-based modes** (genes sharing the Prodigal stop; ORFs ≥ 30 aa; model = genome-trained):

| Genome | stop-shared genes | `LongestOrf` identical start | `ProdigalScore` identical start |
|---|---:|---:|---:|
| E. coli K-12 | 4,310 | 2,771 (64.3 %) | 4,246 (98.5 %) |
| S. enterica CT18 | 4,673 | 2,992 (64.0 %) | 4,580 (98.0 %) |
| E. coli 1–150 kb | 128 | 81 (63.3 %) | 126 (98.4 %) |

`ProdigalScore` omits the DP's neighbour (intergenic/overlap) terms and the final adjustment, which explains the residual 1.5–2 %.

**5. Start-type frequency sanity check** (Prodigal-gene-model starts, DP mode). E. coli: ATG 90.7 % (3911), GTG 7.6 % (327), TTG 1.7 % (75), 1 partial gene;
S. enterica: ATG 89.9 %, GTG 7.7 %, TTG 2.4 %. These equal the Prodigal binary's own calls (same gene set). Annotated E. coli K-12 CDS use
≈ 83 % ATG / 14 % GTG / 3 % TTG (Blattner et al. 1997, Science 277:1453 — recalled, not opened); Prodigal systematically over-calls ATG
(its start-type prior learned from the training set is ATG-heavy), so the departure is a property of Prodigal, not of the port.

**6. Performance.** Training 3.2–3.5 s and DP 3.7–3.8 s for a 4.6–4.8 Mb genome (Prodigal binary: 2.6 s total).

## Stage B (R2-7) — non-Shine-Dalgarno genome, Prodigal V2.6.3 binary as oracle

Oracle genome: *Bacteroides fragilis* FDAARGOS_1225 chromosome NZ_CP069563.1 (5,150,703 bp; plasmid NZ_CP069564.1 excluded), from
`raw.githubusercontent.com/nf-core/test-datasets/modules/data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz` (found on the first attempt; also
opened: `.../candidatus_portiera_aleyrodidarum/genome/genome.fasta` — uses_sd = 1; Corynebacterium diphtheriae NCTC11397 and MIIJ01000039 from the PyPI sdist of
pyrodigal 3.7.1 test data — both uses_sd = 1; api.github.com for pyrodigal was refused). Binary: Prodigal V2.6.3 (apt). `-t` file layout (`struct _training`): `type_wt` @48,
`uses_sd` @72, `rbs_wt[28]` @80, `ups_comp` @304, `mot_wt[4][4][4096]` @1328, `no_mot` @525616.

| Input | `uses_sd` (Prodigal / C#) | `type_wt`, 28 `rbs_wt`, `no_mot` | 21,760 `mot_wt` (3-6-mers x 4 spacer classes) | `-f gff` genes | `-s` node scores |
|---|---|---|---|---|---|
| chromosome 1..150 kb | 0 / 0 | max diff 0 | 0 differ | 129/129 identical | - |
| 1..300 kb | 0 / 0 | 0 | 0 | 266/266 | 12,008 nodes: all 4 score columns equal at 2 dp |
| 1..1 Mb | 0 / 0 | 0 | 0 | 957/957 | 38,558 nodes equal |
| full chromosome 5.15 Mb | 0 / 0 | 0 (no_mot -2.0131) | 0 | 4284/4284 | - |

Bit-identical doubles (max diff exactly 0), which required summing `mreal`/`mbg` in Prodigal's order (zero-motif count last): with the other order two motifs
tied one ulp apart and the best-motif choice flipped. Start agreement of the ORF modes on the 150 kb slice (126 stop-shared genes): `ProdigalScore` 123 (97.6 %),
`LongestOrf` 99 (78.6 %); 1 Mb: 782/810 = 96.5 % vs 619/810 = 76.4 %. SD decision (`-t` uses_sd, 150 kb slices; full genomes in brackets): E. coli 1 (1), S. enterica Typhi CT18 1 (1),
B. fragilis 0 (0); decision bins of the slices: S. enterica rbs_wt[0] = -1.9485, [22] = 3.1424; B. fragilis rbs_wt[0] >= 0 branch. Performance (B. fragilis 5.15 Mb): training 4.1 s, DP 2.3 s.
Oracle data in `TestData/Prodigal`: `bfragilis_CP069563.1_1-150000.txt`, `bfragilis_slice_model.tsv` (rbs, type, no_mot, 26 non-(-4) motif weights), `bfragilis_slice_genes.tsv`,
`salmonella_AL513382.1_1-150000.txt` (from valburkin/GenLabs.Genome `salmonella_enterica.txt`).

## Stage B (R2-8) — translation tables (`-g`) and multi-record input, Prodigal V2.6.3 binary as oracle

Specification read (raw.githubusercontent.com/hyattpd/Prodigal v2.6.3, `sequence.c` `is_stop`/`is_start`/`read_seq_training`/`next_seq_multi`, `node.c` `raw_coding_score`
and `add_nodes`, `main.c`; the code is the spec only, no text copied, no data bundled). What the table changes: (1) `is_stop` (TAG not a stop in 6, 15, 16, 22; TGA not in 2-5, 9, 10, 13,
14, 21, 25; TAA not in 6, 14; AGA/AGG stops in 2; TCA in 22; TTA in 23); (2) `is_start` = Prodigal's own ATG/GTG/TTG subset (ATG only for 6, 10, 14, 15, 16, 22; no GTG in 1, 3, 12, 22; no TTG in 1-3, 9, 21-24)
- this is *not* the NCBI initiation set (NCBI table 1 also lists CTG etc.); (3) `raw_coding_score`'s no-stop probability `(1-gc)^2*gc/4` becomes `/8` for every table != 11 (also tables whose stops equal 11's, e.g. 1 and 25).
Stops are taken from `GeneticCode` (all 22 valid tables equal Prodigal's `is_stop`) with one exception found by the oracle: table 24 (NCBI: TGA = Trp) - Prodigal's `is_stop` does not exempt it, so
`prodigal -g 24` still stops at TGA; followed as the oracle. R3-3 (F58): the ORF-scan paths (`LongestOrf`, `ProdigalScore`, RBS finder) now accept table 24: `CodonRules.ScanCode` (table-11 code, whose stops TAA/TAG/TGA equal `CodonRules.Stop`) drives the scan and `TranslateOrf` re-reads the residues with table 24 (AGA = Ser, AGG = Lys). Oracle `prodigal -g 24` on E. coli 150 kb: 126 of the 127 genes (all but the record-edge partial gene 3..98) are found by the scan with the same stop, 123/126 with the same start under `ProdigalScore` (same ratio as B. fragilis 123/126); DP 127/127. `RbsModel.BinWeights`/`MotifWeight` on a gene-set model vs the `-t` file: E. coli SD max |rbs_wt| diff 0.636, type_wt 0.349; B. fragilis no_mot -2.2046 vs -2.1907, type_wt 0.181, 9 of the 10 motifs with weight >= 2 within 0.26 (TAAAAA/3 floors at -4).
Multi-record: training reads `r1 + TTAATTAATTAA + r2 + ... + rn + TTAATTAATTAA` (spacer before each further header and once after the last when there are >= 2 records; gc_cont/len over this string), then prediction
re-reads the file and predicts every record separately with the trained model (no spacer, record-local coordinates). Bug found while building the oracle: a FASTA record not ending in a newline glues the next `>` header onto the sequence line (header letters become bases), not a code defect.

| Input | `prodigal -g` | complete `-t` file (gc, bias[3], type_wt, uses_sd, 28 rbs_wt, ups_comp[32x4], mot_wt, no_mot, 4096 gene_dc): max diff | `-f gff` genes |
|---|---|---|---|
| E. coli 1..150 kb | 11 (regression), 4, 1, 25 | 0 (bit-identical doubles) | 129/129 (11), 126/126 (4), 126/126 (1), 126/126 (25) |
| E. coli 1..150 kb and S. enterica Typhi 1..150 kb | 2, 3, 5, 6, 9, 10, 12, 13, 14, 15, 16, 21, 22, 23, 24 | 0 | all identical (e.g. 150/150 table 2 AGA/AGG, 102/102 table 6, 231/231 table 22, 283/283 table 23) |
| B. fragilis 1..150 kb (non-SD, motif trainer) | 11, 4, 1, 25 | 0 incl. all 65,536 `mot_wt` + `no_mot` | 129/129, 133/133, 126/126, 133/133 |
| E. coli full genome 4,639,675 bp | 4 | 0 | 4143/4143 identical |
| 2 records: E. coli 150 kb + S. enterica 80 kb; B. fragilis 150 kb + E. coli 50 kb; 3 records E. coli + S. enterica 80 kb + B. fragilis (tables 11 and 4) | 11, 4 | 0 (gc over the spacer-joined string: 0.0 diff) | 196/196, 177/177, 327/327 (table 11); 193/193, 183/183, 325/325 (table 4); record index and record-local coordinates identical |

Table 24: E. coli 127/127 and S. enterica 128/128 after the TGA-stop rule (before it: 89 vs 127 genes). Fixtures (`TestData/Prodigal/tables_*.tsv`): per case the `-t` weights and the `-f gff` genes (E. coli
tables 2/4/6/24/25, B. fragilis table 4, two multi-record cases with a 30 kb second record). The `-s` node scores were not re-compared (they feed the DP, whose gene sets and all trained weights are identical).

## RBS bin formulas (cross-checked by an independent Python port of `shine_dalgarno_exact/_mm` for the unit-test cases)

Window of 6 bases compared to AGGAGG: A at positions 0,3 scores 2; G at 1,2,4,5 scores 3; motif score = −2 + Σ. Exact motifs of length 3–6 with no
mismatch; spacer class from `rdis = start − (motif end)`: `<5` → 2 (motif < 5) / 1 (≥ 5); `11–12` → 1 / 2; `≥ 13` → 3; else 0; `rdis > 15` or score < 6 rejected.
Bins (score, class): (6,2)→1 (6,3)→2 (8/9,3)→3 (6,1)→6 (11/12/14,3)→10 (8/9,2)→11 (8/9,1)→12 (6,0)→13 (8,0)→15 (9,0)→16 (11,2)→20 (11,1)→21 (11,0)→22
(12,2)→20 (12,1)→23 (12,0)→24 (14,2)→25 (14,1)→26 (14,0)→27. One-mismatch 5/6-mers: bins 2–5, 7–9, 14, 17–19. Weight = ln(freq in genes / freq among all candidate starts), clamped ±4.

## Files

Implementation `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/ProdigalStartModel.cs` (+ API in `GenomeAnnotator.cs`); tests
`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/GenomeAnnotator_ProdigalStart_Tests.cs`; oracle data `TestData/Prodigal/*` (150 kb slice of U00096.2,
Prodigal training weights and gene set); MCP `find_ribosome_binding_sites.scoreMode`, `predict_genes.startSelection`.


## Metagenomic mode with clean-room models (B11 F67, 2026-12-21)

Owner decision: replace the BLOCKED Prodigal `-p meta` (pre-trained GPLv3 tables in `metagenomic.c`) by models trained by this library on public RefSeq genomes and compare with
`/usr/bin/prodigal -p meta` (2.6.3) as an oracle only. Opened (spec only, `raw.githubusercontent.com/hyattpd/Prodigal` v2.6.3, neutral User-Agent): `main.c` (metagenomic loop: node lists per
translation table, GC window `low = 0.88495 gc - 0.0102337` (<= 0.65) / `high = 0.86596 gc + 0.1131991` (>= 0.35), `reset_node_scores`, the model with `nodes[ipath].score > max_score` (initial -100)
wins), `node.c` (`score_nodes` with `is_meta`: coding penalty `META_PEN = 7.5 * max(0, (3000 - slen) / 2700)` for internal genes with cscore < 5 or short, the `cscore < 0` branches
`10.31 - 0.004 slen`, `sqrt(slen) * 5`), `node.h` (`META_PEN`), `metagenomic.h` (`NUM_META` 50), `sequence.c` (gc = G or C / length). Not opened / not used: `metagenomic.c` (the tables).
One Prodigal 2.6.3 quirk is reproduced as written because the binary is the oracle: the length tests are `abs(ndx - stop_val < 120)` (precedence: the truth value of `ndx - stop_val < 120`, always true on the forward strand).

Implementation: `StartSelection.Metagenomic`, `GenomeAnnotator.PredictGenesMetagenomic`, `BuiltInMetagenomicModels`, `RbsModel.ToModelText` / `ParseModels` (every training field round-trips exactly), `ProdigalEngine.RunMeta`,
`MetaCodingScore` / `MetaStartScore` / `MetaGcWindow`; models `Data/prodigal_meta_models.txt.gz` (49 genomes, 3.87 MB text, 1.70 MB gzip embedded), provenance, accessions and sha256 in `Data/prodigal_meta_models.LICENSE.md`.
Training: the existing `TrainRbsModel(records, table)` (Prodigal training, bit-identical to `prodigal -t`), 1-11 s per genome, 49 RefSeq complete genomes (43 bacteria, 6 archaea, GC 25-72 %, three Mollicutes with translation table 4),
chosen before any measurement; ordered by table then GC.

Held-out benchmark (`docs/Evidence/ANNOT-GENE-001/meta_*.py`, `meta_driver/`): 16 complete RefSeq genomes of 16 genera that are not in the training set (GC 24-68 %, 3 archaea), RefSeq CDS (pseudo/partial excluded) as truth;
4,656 contigs sampled with seed 20261221 (1, 3, 10, 50 kb; 200 kb per class per genome; truth = CDS fully inside; predictions touching a contig end ignored) and the 33 whole replicons.

| set | metric | `prodigal -p meta` | built-in models | difference |
|---|---|---|---|---|
| contigs: 8,518 CDS | stop-match F1 (P / R) | 0.9426 (0.9349 / 0.9505) | 0.9459 (0.9417 / 0.9502) | +0.0033 |
| | start+stop F1 (P / R) | 0.8398 (0.8329 / 0.8468) | 0.8519 (0.8481 / 0.8557) | +0.0121 |
| replicons: 57,315 CDS | stop-match F1 (P / R) | 0.9528 (0.9398 / 0.9661) | 0.9542 (0.9472 / 0.9613) | +0.0014 |
| | start+stop F1 (P / R) | 0.8495 (0.8380 / 0.8614) | 0.8572 (0.8509 / 0.8636) | +0.0077 |
| contigs / replicons without B. anthracis (same genus as training B. subtilis) | stop F1 | 0.9446 / 0.9550 | 0.9464 / 0.9557 | +0.0018 / +0.0007 |
| | start+stop F1 | 0.8450 / 0.8550 | 0.8512 / 0.8551 | +0.0062 / +0.0001 |

By contig class (stop / exact F1), Prodigal vs built-in: 1 kb 0.8481 / 0.7432 vs 0.8527 / 0.7669; 3 kb 0.9383 / 0.8319 vs 0.9441 / 0.8441; 10 kb 0.9565 / 0.8554 vs 0.9576 / 0.8640; 50 kb 0.9589 / 0.8576 vs 0.9621 / 0.8695.
Per genome (contigs, stop F1 Prodigal / built-in): A. baumannii 0.9720 / 0.9757, B. anthracis 0.9162 / 0.9395 (exact 0.7705 / 0.8605), Bdellovibrio 0.9843 / 0.9817, B. pertussis 0.9235 / 0.9228, B. pseudomallei 0.9164 / 0.9141,
Chloroflexus 0.9171 / 0.9226, Francisella 0.9683 / 0.9684, Haloferax 0.9431 / 0.9517, K. pneumoniae 0.9042 / 0.9006, L. plantarum 0.9647 / 0.9732, Legionella 0.9686 / 0.9695, M. smithii 0.9604 / 0.9620,
M. mycoides 0.9713 / 0.9711, Nitrosopumilus 0.9689 / 0.9703, Nostoc 0.8972 / 0.9037, S. pneumoniae 0.8994 / 0.8999 (full table in `meta_compare_contigs.json`).
Success criterion (owner): stop-match F1 within 0.03 and start-match F1 within 0.05 of Prodigal meta: **met** (not worse on any aggregate). Honest limits: Prodigal's training genomes are not published (a held-out genome can be closer to
one of Prodigal's bins); truth is the RefSeq annotation (PGAP), not experiment; contigs are cut from complete genomes; the models are the Prodigal training output of whole genomes (no chimeric / multi-genome training).
Unit oracles: the metagenomic branches of `score_nodes` and the GC window against an independent Python transcription of `node.c` / `main.c` (23 cases), end-to-end equality with the single-genome DP of F44 for slen >= 3000
(4314/4314 = Prodigal V2.6.3 on the E. coli slice), exact model round trip, model selection invariants.
