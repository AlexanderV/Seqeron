# Provenance, licence and NOTICE - `prodigal_meta_models.txt.gz` (built-in metagenomic models)

**File:** `prodigal_meta_models.txt.gz` - gzip text of 49 Prodigal models (one `@model` block per training genome) returned by
`GenomeAnnotator.BuiltInMetagenomicModels` and used by `GenomeAnnotator.PredictGenesMetagenomic` / `StartSelection.Metagenomic`
(B11 F67). Uncompressed 3,874,395 bytes (sha256 `510d13c33ac95fac585f76d27164b5a910b0c3ff803ee0a17e05fb4a4ccf5cea`), gzip 1,698,686 bytes.

## Clean-room statement

Each model is **trained by this library** (`GenomeAnnotator.TrainRbsModel(records, translationTable)`: Prodigal's own self-supervised
training - GC-frame-bias dynamic programming, dicodon coding model, ten `train_starts_sd` iterations, SD-usage decision, motif trainer
`train_starts_nonsd` for non-SD genomes; F44/F54/F55, bit-identical to `prodigal -t` on the oracle genomes) on one NCBI RefSeq complete genome.
Prodigal's pre-trained metagenomic tables (`metagenomic.c`, GPLv3 data) were not read, copied or used; Prodigal 2.6.3 `main.c`,
`node.c` and `metagenomic.h` were read as the specification of the procedure only (GC window, model selection, short-fragment scoring) and
the `prodigal` binary was run only as the test oracle (`-p meta` on the held-out contigs).

## NOTICE - training data (NCBI RefSeq, public data)

Fetched on 2026-12-21 with the neutral User-Agent `Seqeron-review/1.0` from `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/...` (the
`ftp_path` of `assembly_summary.txt` of `refseq/bacteria` and `refseq/archaea`, assembly level "Complete Genome", reference or representative
genome). NCBI Website and Data Usage Policies (`https://www.ncbi.nlm.nih.gov/home/about/policies/`): "NCBI itself places no restrictions on the
use or distribution of the data contained therein"; some original submitters may claim rights, which NCBI cannot assess. The models hold weights
derived from the sequences (log-odds of motifs and dicodons, GC), no sequence. 49 genomes (43 bacteria, 6 archaea; GC 25-72 %; 3 with translation
table 4, the Mollicutes *Mycoplasmoides genitalium*, *M. pneumoniae*, *Ureaplasma parvum*); all replicons of an assembly are trained together exactly as
a multi-record Prodigal input.

| accession | organism | records | nt | GC % | bytes (gz) | sha256 (`*_genomic.fna.gz`) |
|---|---|---|---|---|---|---|
| GCF_040556925.1 | Mycoplasmoides genitalium | 1 | 580076 | 31.7 | 165804 | `fd1295cdf847669c8c64aafa00a5c684f40da4588c79b3d7f0378e20178de5d6` |
| GCF_900660465.1 | Mycoplasmoides pneumoniae | 2 | 823017 | 39.9 | 241394 | `f5653a6fc264007046a49e980efe56e5bc13ee1dd3d6896238aff64c0337d45b` |
| GCF_000019345.1 | Ureaplasma parvum serovar 3 str. ATCC 27815 | 1 | 751679 | 25.5 | 210287 | `c6fde74f846b4790dee60f32b980aefb843079136c66cd6d4fe3bc60d1ee223d` |
| GCF_000007365.1 | Buchnera aphidicola str. Sg (Schizaphis graminum) | 1 | 641454 | 25.3 | 181317 | `140dfac109f969e02fd634c7b7d77f89b2a39bd0172c07ea713b63c422dccc30` |
| GCF_002151505.1 | Borreliella burgdorferi | 13 | 1341182 | 28.4 | 361962 | `1f6520ec07c085294fc92a283bf00abd373488b9a526843b5d2cb4eaf50d7455` |
| GCF_018885085.1 | Clostridioides difficile | 2 | 4095894 | 28.5 | 1153476 | `ffd2934237f0e4a40a191e952aa67bd810bc99dfa20e8bc25baca1a686d5a3ec` |
| GCF_000013425.1 | Staphylococcus aureus subsp. aureus NCTC 8325 | 1 | 2821361 | 32.9 | 820675 | `f30fbb37ecacc1c6baca951ada10065a39a29e019c81f664a5d1fca3d8818adb` |
| GCF_000009045.1 | Bacillus subtilis subsp. subtilis str. 168 | 1 | 4215606 | 43.5 | 1248396 | `1a9e4f66533db783e9ecb6727355993a16a00ef36fa512dcac2de39eff1ae8c5` |
| GCF_000196035.1 | Listeria monocytogenes EGD-e | 1 | 2944528 | 38.0 | 869413 | `753acf024fb30c338394467a0387e9449000ea2b2983123a9442e47e6c42c28c` |
| GCF_003176835.1 | Lactococcus lactis subsp. lactis | 2 | 2639081 | 35.0 | 769749 | `96fb748e16ed443fa8686dfc865f08408a6575c4228e70ca8ad1b6c4f56e6136` |
| GCF_000007785.1 | Enterococcus faecalis V583 | 4 | 3359974 | 37.4 | 988302 | `dfe7679cde7d62e00b35b14319164f17c2aff218baef9f1739ef2d672e0fbb9e` |
| GCF_020736045.1 | Haemophilus influenzae | 1 | 1890662 | 38.2 | 556610 | `6a2a5065bf66d11f14a4854b85233396b060929223d1db8f0aeb84ee341ed963` |
| GCF_008369605.1 | Vibrio cholerae | 3 | 4138412 | 47.4 | 1227192 | `2fb8ebb43a2785f7680021ac163eb15281ba66cd1fda3a9115a72b31852b8f61` |
| GCF_000005845.2 | Escherichia coli str. K-12 substr. MG1655 | 1 | 4641652 | 50.8 | 1379902 | `a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255` |
| GCF_000009065.1 | Yersinia pestis CO92 | 4 | 4829855 | 47.6 | 1437995 | `6340d2bc8f43f26c48d63d8d207185f01172c4b69a02fb19d72a9dbc2d02cb67` |
| GCF_000006765.1 | Pseudomonas aeruginosa PAO1 | 1 | 6264404 | 66.6 | 1787220 | `9433cb94b3f21fa40e94d0d9454996fcca39da1d49074b9b22b6a459e63ca510` |
| GCF_013388375.1 | Xanthomonas campestris pv. raphani | 1 | 4942039 | 65.3 | 1418183 | `488ec9c54ce026000867e2f0ba74826c3f92eacba47132cadd2b240749d2107f` |
| GCF_022869645.1 | Neisseria meningitidis | 1 | 2181327 | 51.9 | 629301 | `9adeb999a1b6c685c986ff2b0498227e268a7ae84d730487377dc529231a9649` |
| GCF_003050665.1 | Helicobacter pylori | 1 | 1680898 | 38.8 | 484697 | `c56677ea121333a59efcb8108935c38336a80437c2ba230acb5db0ffb4b5b855` |
| GCF_000009085.1 | Campylobacter jejuni subsp. jejuni NCTC 11168 = ATCC 700819 | 1 | 1641481 | 30.5 | 465720 | `1a0c7e733310de29a6c715cf5e6825727f9ba3c9718b504cd5f5af03591599d9` |
| GCF_014131755.1 | Bacteroides thetaiotaomicron | 2 | 6304193 | 42.9 | 1877683 | `8d3fe1f9dbe7673e82c9095b19a6f5dc775ea6a58bea0d4ec7556a20bd32bfff` |
| GCF_000016645.1 | Flavobacterium johnsoniae UW101 | 1 | 6096872 | 34.1 | 1769388 | `bc8d6e32b84133ed3ab8421b27d9d4eba322974c12012464e8f6d246729a99c2` |
| GCF_000008725.1 | Chlamydia trachomatis D/UW-3/CX | 1 | 1042519 | 41.3 | 310132 | `da84d64ea7c903b48cc593637bb90c55a1f2103e3cd94805d0efe382a624e2bd` |
| GCF_000008605.1 | Treponema pallidum subsp. pallidum str. Nichols | 1 | 1138011 | 52.8 | 340559 | `b5ef8253d33435509fe267a83e73851e73e7db66a9c35b8281400328ac6736af` |
| GCF_000009725.1 | Synechocystis sp. PCC 6803 | 5 | 3947019 | 47.4 | 1169667 | `cfaccf8f61d32314e91d1c6258ecc266f3d458d6dae21c15d2c9b736a0502577` |
| GCF_000015665.1 | Prochlorococcus marinus str. MIT 9515 | 1 | 1704176 | 30.8 | 493015 | `b89df4b304c82ce5047783dd9b341c6acfb11b8e54f95519106a3a474a9bec7a` |
| GCF_016584445.1 | Rhodopseudomonas palustris | 2 | 5457289 | 65.0 | 1568870 | `9bdd22765dcc7e4ff0d565368257dd2f1554386c789ccfc5179e73f948455629` |
| GCF_000022005.1 | Caulobacter vibrioides NA1000 | 1 | 4042929 | 67.2 | 1155186 | `11d097d0cd1ca09dd126c92d563c4fb5e5e4692d979e76362325118b44ac5d9b` |
| GCF_000006965.1 | Sinorhizobium meliloti 1021 | 3 | 6691694 | 62.2 | 1956453 | `0b2923f6dd0f52f0641981b224c3d820613b80f40bd3084c30129fd5e56b0a71` |
| GCF_000277165.1 | Rickettsia prowazekii str. Chernikova | 1 | 1109804 | 29.0 | 320623 | `0e5544affd4a7f82a8c389e8da21460dfdd82458c2118aa51977e720dbfebf4f` |
| GCF_000012685.1 | Myxococcus xanthus DK 1622 | 1 | 9139763 | 68.9 | 2595863 | `073ba0271fcb5142a367af4c9af97812086677c6cb7954cf01d0850b90fd9934` |
| GCF_000007985.2 | Geobacter sulfurreducens PCA | 1 | 3814128 | 60.9 | 1122317 | `009fda6c82358ecaf9249908aadb514fe4062cc49beca141de0531bbd6612c76` |
| GCF_000203835.1 | Streptomyces coelicolor A3(2) | 3 | 9054847 | 72.0 | 2532350 | `a4fe6af87988f85040c3cda3695828b7bc6b306eada9f0177971c2a61540b97c` |
| GCF_000195955.2 | Mycobacterium tuberculosis H37Rv | 1 | 4411532 | 65.6 | 1277508 | `35911742cea55cd556d54948f56e3efa757e40d44e18ebc8742cacc59b2a976e` |
| GCF_000011325.1 | Corynebacterium glutamicum ATCC 13032 | 1 | 3309401 | 53.8 | 986310 | `8aff3c6bb0d772337e40f1790722e5c71eb92dd3be2d24faf1b959c6b3bca9ec` |
| GCF_020546685.1 | Deinococcus radiodurans R1 = ATCC 13939 = DSM 20539 | 4 | 3279598 | 66.7 | 944111 | `1a5844e871bb013e8ced4842b4e9f28495df56d3f1c9ffcfa7101d45dc808bd7` |
| GCF_000008125.1 | Thermus thermophilus HB27 | 2 | 2127482 | 69.4 | 585510 | `a08328a66d8fb99ff64e0c2f473de5afc72db5a285cae146e3319b3442d0e9a6` |
| GCF_000230655.2 | Thermotoga maritima MSB8 | 1 | 1869644 | 46.2 | 552395 | `6f7e2d6b284fa5d0f2149691930016af2897e0695b6ade60527633b8b06e81be` |
| GCF_000008625.1 | Aquifex aeolicus VF5 | 2 | 1590791 | 43.3 | 469199 | `1927ff84c8a68b1eb7bfdbb654cf6cfcb0b05f4b55d016a7c6dba8f000e672a8` |
| GCF_000196555.1 | Bifidobacterium longum subsp. longum JCM 1217 | 1 | 2385164 | 60.3 | 700582 | `9ffbd39701f43afe5224a382c2a343e3ac870feec9d94cf4e88d246c44df6284` |
| GCF_019552005.1 | Fusobacterium nucleatum | 1 | 2052554 | 27.2 | 572896 | `e6d046bc17b05cd1ac0a7faaaa4c5651e70b50532009f2362646fe7c6bda7b31` |
| GCF_009731575.1 | Akkermansia muciniphila | 2 | 2878459 | 55.6 | 847456 | `f74379bb5bf35ef6bd76b5577025edc0aa4a753681aca8462107488ecff57570` |
| GCF_000006985.1 | Chlorobaculum tepidum TLS | 1 | 2154946 | 56.5 | 636577 | `93ac0ad67dee8762a50bdf2a7a1875f39d5ca8bb8d8b451783aad5430c8f8cc5` |
| GCF_000091665.1 | Methanocaldococcus jannaschii DSM 2661 | 3 | 1739927 | 31.3 | 496606 | `8ed685de5a2691a532053ea9c2597946f62e37a26c3b4b33a079577f0c96f56c` |
| GCF_000007345.1 | Methanosarcina acetivorans C2A | 1 | 5751492 | 42.7 | 1693462 | `589641fd66e12d5dff4785716b8e660ff8f75b976e6cf40ba3a43a0fbf326e37` |
| GCF_004799605.1 | Halobacterium salinarum | 3 | 2429680 | 66.3 | 695303 | `527dc27b1750089088c4fdc0db3f560f4ac775c759a3950d405a01e16261df9a` |
| GCF_000012285.1 | Sulfolobus acidocaldarius DSM 639 | 1 | 2225959 | 36.7 | 658011 | `c75b8836314e27a0c120a4a2de441d10dbd3a794ba4f2606961deae8512dc13d` |
| GCF_008245085.1 | Pyrococcus furiosus DSM 3638 | 1 | 1889914 | 40.8 | 559219 | `7e91e44fc134c2772f282d38ad2e54d4ed3dd5997d0db9511b5f823091662785` |
| GCF_000009965.1 | Thermococcus kodakarensis KOD1 | 1 | 2088737 | 52.0 | 622446 | `0786ff66a66b23545e6e183a5662c492cedc3c7adf075ff8dfa54665bf743eb6` |

Selection: well-known complete genomes spread over the bacterial and archaeal phyla and over GC 25-72 %, chosen before any measurement; none of the
held-out genomes below is in this list (the closest relatives: *Bacillus anthracis* has the same genus as the training *B. subtilis*; *Mycoplasma mycoides* was in the same genus as the training *Mycoplasmoides*; see the exclusion rows below).

## Order and use

Models are ordered by translation table (11 first, then 4) and increasing GC. For one sequence Prodigal's procedure runs: GC window
`low = 0.88495 gc - 0.0102337` (<= 0.65), `high = 0.86596 gc + 0.1131991` (>= 0.35); every model whose training GC is inside it scores all start/stop
nodes (`score_nodes`, metagenomic rules for slen < 3000) and runs the gene-model dynamic programming; the model with the best path score wins (ties: the first).

## Held-out comparison with Prodigal 2.6.3 `-p meta` (oracle only; `docs/Evidence/ANNOT-GENE-001/meta_*.py`, `meta_compare_*.json`)

16 held-out RefSeq complete genomes (none used for training; 16 genera, 3 of them archaea: *Methanobrevibacter smithii*, *Haloferax volcanii*, *Nitrosopumilus maritimus*; GC 24-68 %): *Mycoplasma mycoides* subsp. *capri*, *Acinetobacter baumannii*, *Klebsiella pneumoniae*, *Burkholderia pseudomallei*,
*Streptococcus pneumoniae*, *Legionella pneumophila*, *Francisella tularensis*, *Bordetella pertussis*, *Bdellovibrio bacteriovorus*, *Chloroflexus aurantiacus*,
*Nostoc punctiforme*, *Lactiplantibacillus plantarum*, *Bacillus anthracis*. Truth: the RefSeq CDS annotation (pseudo and partial excluded). Evaluated:
4,656 sampled contigs (1, 3, 10, 50 kb; ~200 kb per class and genome; truth = CDS completely inside the contig; predictions touching a contig end are ignored) and
the 33 complete replicons. Stop-match = same strand and stop; exact = also the same start; F1 = harmonic mean of precision and recall (micro average).

| set | metric | Prodigal meta | built-in models | difference |
|---|---|---|---|---|
| 4,656 contigs (12.8 Mb, 8,518 CDS) | stop F1 | 0.9426 | 0.9459 | +0.0033 |
| | exact (start+stop) F1 | 0.8398 | 0.8519 | +0.0121 |
| | stop precision / recall | 0.9349 / 0.9505 | 0.9417 / 0.9502 | |
| 33 replicons (75 Mb, 57,315 CDS) | stop F1 | 0.9528 | 0.9542 | +0.0014 |
| | exact F1 | 0.8495 | 0.8572 | +0.0077 |
| | stop precision / recall | 0.9398 / 0.9661 | 0.9472 / 0.9613 | |
| contigs without *B. anthracis* (same genus as a training genome) | stop / exact F1 | 0.9446 / 0.8450 | 0.9464 / 0.8512 | +0.0018 / +0.0062 |
| replicons without *B. anthracis* | stop / exact F1 | 0.9550 / 0.8550 | 0.9557 / 0.8551 | +0.0007 / +0.0001 |

By contig length (stop / exact F1): 1 kb 0.8481 / 0.7432 (Prodigal) vs 0.8527 / 0.7669; 3 kb 0.9383 / 0.8319 vs 0.9441 / 0.8441; 10 kb 0.9565 / 0.8554 vs 0.9576 / 0.8640;
50 kb 0.9589 / 0.8576 vs 0.9621 / 0.8695. Success criterion (owner): stop-match F1 within 0.03 and start-match F1 within 0.05 of `prodigal -p meta`: **met**
(the built-in models are not worse on any aggregate). Caveats: (1) Prodigal's own training genomes are not published, so a held-out genome may be closer to
Prodigal's bins than to ours or vice versa (the *B. anthracis* row shows the size of a close-relative effect: exact F1 0.77 vs 0.86 on contigs); (2) the truth is
an annotation (RefSeq PGAP), not experiment; (3) the contigs are cut from complete genomes, not real assemblies (no chimeras, no low coverage errors).

## Reproduce

```
python3 -I docs/Evidence/ANNOT-GENE-001/meta_prepare.py genomes.tsv genomes/ out/          # held-out contigs, replicons and RefSeq CDS truth
dotnet run -c Release --project docs/Evidence/ANNOT-GENE-001/meta_driver -- train genomes.tsv genomes/ models.txt 3
dotnet run -c Release --project docs/Evidence/ANNOT-GENE-001/meta_driver -- gzip models.txt prodigal_meta_models.txt.gz
dotnet run -c Release --project docs/Evidence/ANNOT-GENE-001/meta_driver -- predict out/heldout_contigs.fa models.txt ours.tsv
prodigal -p meta -i out/heldout_contigs.fa -f gbk -o prodigal.gbk -q                              # oracle (Prodigal 2.6.3)
python3 -I docs/Evidence/ANNOT-GENE-001/meta_compare.py out/heldout_truth.tsv out/contig_manifest.tsv prodigal=prodigal.gbk ours=ours.tsv out.json
```
`genomes.tsv` (role, query, accession, category, organism, ftp) is `docs/Evidence/ANNOT-GENE-001/meta_genomes.tsv`.

## File format

`#` comments; per model `@model<TAB>accession<TAB>description`, then tab-separated rows `table`, `gc`, `uses_sd`, `no_mot`, `bias` (3), `type_wt` (3), `rbs_wt` (28),
`ups_comp` (32 x 4, row-major), `gene_dc` (4096 dicodon log-likelihoods), `rbs_in_genes` (28), `rbs_background` (28), `type_in_genes` (3), `mot_wt` (default, count,
then sparse `index:value`); doubles in shortest round-trip form. Read by `RbsModel.ParseModels`, written by `RbsModel.ToModelText`.
