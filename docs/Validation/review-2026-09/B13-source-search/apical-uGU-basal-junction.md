# RES-apical: can B13's BLOCKED items (apical UGU/GUG window; basal-junction auto-detection) be sourced?
Research only; UA `Seqeron-review/1.0`; downloads in scratchpad/research_apical/ (not executed; python -I). No repo edits.

## Verdicts
1. Apical UGU/GUG positional definition: NOT OBTAINABLE as a sourced, reproducible rule.
2. Basal-junction / stem-boundary detection from sequence+fold: NOT OBTAINABLE as a deterministic published rule.
   (Real new oracle exists for cut positions: MirGeneDB, see below, but it does not define the junction.)

## Sources tried
| Source | Reachable | Gives |
|---|---|---|
| PMC3707628 Auyeung 2013 full text | yes | only "UGU or GUG in this region of the loop" (Fig S7F), no numbers |
| PMC3707628 /bin/NIHMS459086-supplement-01/02.xlsx, -03.pdf, /pdf/nihms-459086.pdf | 200 but HTML wall page (not the file) | nothing |
| Europe PMC supplementaryFiles REST / europepmc.org bin | "not open access" / 403 | nothing |
| PMC4613790 Fang&Bartel 2015 full text | yes | UGU only as "apical UGU motif"; designed-library "position 35 = first U of apical UGU" (stem positions numbered from the G of the basal UG = 1); NO natural-pri-miRNA frequency/position table in text (Fig 3C is mGHG only); "junctions of ss and ds RNA" never formalised |
| Fang&Bartel supplements (NIHMS718904-supplement-2..5; Table S3/S4 = 186 human pri-miRNA structural survey) | PMC bin = HTML wall; cell.com PDF (Semantic Scholar openAccessPdf link) not fetched (403 per earlier B13 run) | nothing |
| GEO GSE67937 (ftp.ncbi.nlm.nih.gov, reachable) mir30/mir16/mir125_all_scores.xlsx (77,568 variants of mir-30) | yes | Real data, but stems/bulges are varied; loop positions 39-50 (incl. UGUG, 0-based 36-39 region) are constant -> no UGU effect can be read. Not an oracle for item 1 |
| Roden 2017 PMC5340965 | yes | UGU/UGUG scored present/absent in "HairpIndex" (source code + counting rules only in Supplement); supplement DC1 page 404/login wall; bioRxiv 083352 429 | nothing positional |
| Nguyen 2015 / Kwon 2016 / Kim 2021 / Li&Patel 2016 | search snippets only (PMC fetch of guessed IDs wrong) | "DGCR8 recognises apical UGU, DROSHA basal UG"; ruler 11 bp basal / ~22 nt apical; no window |
| 2024 bioRxiv 10.1101/2024.05.09.593372 (CSHL repo PDF) | yes (binary PDF, unreadable by tool) | pri-let-7 structure paper; "UGUG at 3' end"; not a rule |
| Commun Biol 2020 s42003-020-1071-5 | login redirect | nothing |
| DeepMirCut (Bell & Hendrix 2022, PMC8819831; git clone of JimBell/deepMirCut and deepMirCut_data worked) | yes | LSTM (serialized Keras ensembles, NOT loaded); labels = miRBase v22.1 Drosha/Dicer cut sites from RNAfold of 300-nt-extended precursors (mir_dataset.txt). No junction concept, no motif rule |
| DroshaPSP (Hu 2013 PMC3854652), shRNAI+, Aarhus MSc 2026 | search snippets | ML predictors, no deterministic junction rule, no code found |
| GitHub search/repositories | 0 hits (search API limited) | - |
| miRBase hsa.gff3 | yes | hairpin + mature coords (no junction) |
| MirGeneDB 3.0 (mirgenedb.org/fasta/{sp|ALL}?pri|pre|mat|star|loop=1, /gff/ALL?all=1&sort=pos) | YES, machine-readable | 19,702 pri (pre +30 nt each side, exactly, all entries), 19,765 pre (= curated Drosha product: 5' cut = index 30, 3' cut = 30+len), mature/star/loop FASTA, GFF with hg38 coords. Oracle for Drosha cut positions, NOT for the basal junction (not annotated) |

## Experiments on MirGeneDB (ViennaRNA 2.8 RNAfold of each pri; scripts an1.py/an2.py in research_apical/)
- Item 2 test: junction = pair closing the exterior-loop helix that encloses the hairpin; walk the unbranched chain, 5' cut = 5' base of pair 12 (11-bp ruler, B13 convention). Hsa (514) + 1500 random other species: cut offset vs MirGeneDB 5' cut: 0: 2.3%; within +-1: 10.0%; |d|>=6: 59% (chain<12: 5.9%). A naive "outermost exterior helix" junction is therefore not a usable rule; real flanked folds put the exterior loop far from the Drosha junction (consistent with B13 F41 note: 2/11/8/12/2 pairs off).
- Item 1 data-derived descriptive window (19,292 hairpins whose apical stem is an unbranched chain): UGU/GUG start counts relative to the 5' base of the apical pair (loop first nt = +1): ~2.4k at -3..-1 (peak), 1.8k at 0, 0.7-0.9k at +2..+20, 1.3-1.5k at -12..-8. Relative to the MirGeneDB 5' cut (nt along 5p strand): peak +21..+23 (~3.0k vs ~0.8-1.0k baseline). So the motif is enriched straddling the apical junction (stem-side 3 nt before to loop), agreeing qualitatively with Nguyen/Fang&Bartel "at the ss/ds junction" - but that is my own histogram, not a published definition; composition-confounded (G/U-rich stems), no null model.

## Why NOT OBTAINABLE
(1) No source gives exact coordinates: Auyeung gives "in this region of the loop" (Fig S7F only), Fang&Bartel only designed-library numbering, Roden only presence/absence with code locked in a supplement we cannot retrieve; every supplement route (PMC bin, Europe PMC, cell.com, genome.cshlp) is walled; no public code (GitHub empty) and no experimental oracle varying the UGU (GEO libraries keep the loop constant).
(2) No published deterministic algorithm; published tools are ML cut-site predictors (DeepMirCut, DroshaPSP) - serialized models must not be loaded, and they do not output a junction. Naive fold rule scores 10% within +-1 nt against the oracle.

## What IS usable (new, optional, DOABLE)
- Oracle for cut positions: MirGeneDB 3.0 pri/pre FASTA (30-nt flanks), tests could compare `PredictDroshaDicerCleavage` 5'/3' cuts given a junction inferred from the oracle itself -> only validates ruler arithmetic, not detection. Effort ~0.5 day for a 500-hairpin (Hsa) test fixture; licence CC BY 4.0 (MirGeneDB) to be checked before bundling.
- If the owner accepts a data-derived (non-published) descriptor: expose `ApicalJunction` neighbourhood UGU/GUG counts [-4,0] as a documented heuristic; must be labelled unsourced (violates "sourced fixes only") -> not recommended.
- Remaining route to genuinely close item 1: obtain Auyeung 2013 Fig S7F / Fang&Bartel Table S4 / Roden Supplemental Code through a human-held institutional download (the owner), then implement; expected effort 1 day.
