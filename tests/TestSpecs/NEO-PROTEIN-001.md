# Test Specification: NEO-PROTEIN-001

**Test Unit ID:** NEO-PROTEIN-001
**Area:** Oncology
**Algorithm:** Mutant protein builder: wild-type transcript CDS/protein from genome FASTA + GTF/GFF3 transcript model, SNV/MNV applied on the transcript, mutant protein, HGVS p. name, effect status, mutant/wild-type peptide windows (research-grade, alpha, not for clinical or diagnostic use)
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

Evidence: `docs/Evidence/NEO-PROTEIN-001-Evidence.md` (sources S1-S10, datasets D1-D3, ASSUMPTION register A1-A9, oracle section).
Oracle: `tools/review/oracles/B30/neo_protein_oracle.py` (varcode 15.14.1 + pyensembl 2.47.0, Ensembl 116); corpora `tests/Seqeron/Seqeron.Genomics.Tests/TestData/NeoProteinOracle/` (loaded through `Helpers/OracleData`).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | HGVS Nomenclature, protein recommendations (substitution, extension, frameshift, delins, summary) | 2 | https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/ (and `/extension/`, `/delins/`, `/frameshift/`, `/summary/`) | 2026-12-23 |
| S2 | pVACtools source (`fasta_generator.py`, `input_file_converter.py`, `pipeline.py`) | 3 | https://github.com/griffithlab/pVACtools (raw files, v7.1.7); Hundal 2020 doi:10.1158/2326-6066.CIR-19-0401 (paper not opened) | 2026-12-23 |
| S3 | Ensembl VEP logic: `TranscriptVariationAllele.pm`, `VariationEffect.pm` | 3 | https://github.com/Ensembl/ensembl-variation (raw, main) | 2026-12-23 |
| S4 | varcode 15.14.1 / pyensembl 2.47.0 (openvax), reference implementation = oracle | 3 | https://pypi.org/project/varcode/ ; https://pypi.org/project/pyensembl/ | 2026-12-23 |
| S5 | GFF3 specification v1.26 | 1 | https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md | 2026-12-23 |
| S6 | GENCODE/Ensembl GTF format and tags; Ensembl 116 GTF as data | 2 | https://www.gencodegenes.org/pages/data_format.html ; https://ftp.ensembl.org/pub/release-116/ | 2026-12-23 |
| S7 | MANE Select (NCBI/EMBL-EBI) | 2 | https://www.ncbi.nlm.nih.gov/refseq/MANE/ ; Morales 2022 doi:10.1038/s41586-022-04558-8 (paper not opened) | 2026-12-23 |
| S8 | NCBI genetic codes (table 1, table 2) | 1/2 | https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes | 2026-12-23 |
| S9 | Ensembl 116 / GRCh38.p14 GTF, cDNA, peptide, chromosome FASTA | 1 (data) | https://ftp.ensembl.org/pub/release-116/ | 2026-12-23 |
| S10 | Hb Constant Spring cross-check (Huisman, Globin Gene Server) | 4 | https://globin.bx.psu.edu/html/huisman/thals/VI-a.html | 2026-12-23 |

### 1.2 Key Evidence Points

1. Nonsense is a **substitution** `p.Trp24Ter` / `p.Trp24*`; an immediate stop is never `fs` — S1.
2. Silent change is `p.Cys188=` (residue, position, `=`); for a retained stop codon VEP emits `p.Ter767=` (`ref . start . "="`, `TranscriptVariationAllele.pm` L1912) — S1, S3.
3. A variant of the initiation codon has an unpredictable protein consequence: `p.Met1?` (VEP: `alt = "?"`, L2161-2164); `p.0?` would claim "no protein" — S1, S3.
4. Stop-loss: `p.Ter<n><AA>extTer<k>` with `k = first_stop_index_of_alternate_translation - 1 - ref_len` (VEP `_stop_loss_extra_AA`), `extTer?` when the alternate translation through the 3'UTR has no `*`; `k` equals the number of residues added (`len(mutant) - len(wildtype)`) — S1, S3 (cross-checked by oracle on 9 real + 4 synthetic stop-loss rows).
5. Two or more consecutive changed amino acids are one **delins** `p.Arg76_Cys77delinsSerTrp`, not `p.[..;..]`; a synonymous neighbour residue does not enter the name — S1.
6. Ensembl/GENCODE GTF: the stop codon is a separate `stop_codon` feature OUTSIDE the `CDS` features; GFF3: inside the CDS; CDS `phase` = bases to skip at the 5' end of the CDS feature; minus strand: exons joined in descending genomic order and reverse-complemented — S5, S6.
7. Mutant window rule (pVACtools): flank = k-1, WT window = `min(2*flank + len, L)` residues, clamped windows are shifted, not shortened; mutant window = WT window with the changed residue(s) replaced; a stop gain ends the mutant window — S2.
8. The default codon table is NCBI table 1; mitochondrial contigs (`MT`, `chrM`) use table 2 (AGA/AGG stop, TGA = Trp, ATA = Met, ATA/ATT/ATC/GTG alternative initiators) — S8, S4.
9. pVACseq drops start-loss, stop-retained, synonymous, nonsense (and stop-loss) because it has no peptides to emit; Seqeron builds the protein for all of them and reports the status; peptide windows are produced only for missense/delins with equal-length protein — S2.

### 1.3 Documented Corner Cases

- Codon split across an exon-exon junction (KRAS codon 97, BRAF codon 203, TP53 codon 25, HBA2 codon 32) — S5 (phase), oracle rows D2-22..26, X-34, X-35, X-TP53-split-*, X-BRAF-split-*.
- Variant in the first or last base of a CDS exon — S5.
- Stop codon outside the CDS in GTF — S6.
- 3'UTR without an in-frame stop after a stop-loss: translation consumes the UTR (varcode truncates it to a multiple of 3) and the HGVS name ends `extTer?` — S1, S3, S4.
- Vertebrate-mitochondrial table 2 — S8.
- Partial terminal codon, `cds_start_NF`/`cds_end_NF`, selenocysteine, non-ATG start, programmed frameshift — S3, S6, S5 (declared limits, A5).

### 1.4 Known Failure Modes / Pitfalls

1. Forgetting that GTF CDS excludes the stop codon gives a protein 1 codon short and a wrong stop-loss — S6.
2. VCF alleles of a minus-strand gene must be complemented before comparing with the transcript-sense CDS — S5, D2 notes.
3. Counting `fs`/`delins` for an adjacent synonymous neighbour (p.Gly12_Gly13delins... instead of p.Gly13Ser) — S1.
4. Varcode and the specification differ in three naming details (stop-loss extension count not printed, `p.767=` for a retained stop, `p.GG12DS` for a delins, `AlternateStartCodon` on table 2): the SPEC form is the expected value (Evidence A7-A9).

---

## 2. Canonical Methods Under Test

Final API shape the tests target (namespace `Seqeron.Genomics.Oncology`, static class `MutantProteinBuilder`; additive, research-grade, alpha, not for clinical or diagnostic use). Fetch delegate = `Func<string contig, int start, int end, string>` returning the forward-strand bases of the 1-based inclusive interval (IndexedFasta.Fetch-compatible); it must throw if the interval is not available.

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `IReadOnlyList<TranscriptModel> LoadTranscripts(IEnumerable<GffParser.GffRecord> records)` | MutantProteinBuilder | Canonical | GTF or GFF3 records -> models (exons, CDS parts with phase, start/stop codon, NF flags, tags); transcripts without CDS are skipped |
| `TranscriptModel? SelectTranscript(IEnumerable<TranscriptModel> candidates, string policy = "mane_select")` | MutantProteinBuilder | Canonical | `mane_select` / `canonical` / `tsl`; null if none |
| `WildTypeTranscript BuildWildType(TranscriptModel model, Func<string,int,int,string> fetch, GeneticCode? code = null)` | MutantProteinBuilder | Canonical | CDS (no stop), CDS with stop, protein (no `*`), 3'UTR (transcript sense), `Complete`, `Warning` |
| `IReadOnlyDictionary<string,string> BuildProteome(IEnumerable<TranscriptModel> models, Func<string,int,int,string> fetch, GeneticCode? code = null)` | MutantProteinBuilder | Canonical | transcript id -> protein (gap item 41) |
| `MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, WildTypeTranscript wildType, GeneticCode? code = null)` | MutantProteinBuilder | Canonical | SNV/MNV on the transcript; reference allele checked against the fetched genome base via the wild-type CDS |
| `MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, Func<string,int,int,string> fetch, GeneticCode? code = null)` | MutantProteinBuilder | Delegate | builds the wild type, then the canonical overload (1-2 delegation tests) |
| `IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> GenerateMutantPeptides(MutantProteinResult result, int minLength = 8, int maxLength = 14)` | MutantProteinBuilder | Canonical | windows spanning the changed residue(s); empty unless `Status == Ok` |
| `string FormatHgvsProtein(string wt, string mutant, int position, bool oneLetter = false, bool predicted = false)` | MutantProteinBuilder | Canonical | pure formatter (substitution, delins, `=`, `Ter`, extension) |

Types: `TranscriptModel` (record: `VariantAnnotator.Transcript Transcript`, `IReadOnlyList<(int Start,int End,int Phase)> CdsParts`, `(int Start,int End)? StartCodon`, `(int Start,int End)? StopCodon`, `bool CdsStartNotFound`, `bool CdsEndNotFound`, `IReadOnlySet<string> Tags`, `string? Biotype`, `string? TranscriptSupportLevel`); `WildTypeTranscript` (record struct: `TranscriptId, Cds, CdsWithStop, Protein, ThreePrimeUtr, Complete, Warning`); `MutantProteinStatus { Ok, Synonymous, StartLost, StopRetained, StopLost, Nonsense, NotCoding, ReferenceMismatch, Unsupported }`; `MutantProteinResult` (record struct: `Status, MutantProtein, WildTypeProtein, ProteinPosition, HgvsProtein, HgvsProteinOneLetter, ExtensionLength, Message`). `HgvsProtein` is the unparenthesised three-letter form (A4); `Ter` is used for a stop (never `Xaa`); `MutantProtein` never contains `*`; `ExtensionLength` is `k` of `extTer<k>` (null for `extTer?` and for non-stop-loss statuses). Codon table 1 by default, 2 when the contig is `MT`/`chrM`/`M`; `GeneticCode` overrides.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | The protein assembled from genome + GTF equals the Ensembl peptide for every MANE transcript (translation of CDS+stop, stop removed) | Yes | S9; oracle model rows `genome_translation_equals_ensembl_peptide` |
| INV-2 | Spliced exons assembled from genome + GTF equal the Ensembl cDNA record (so the C# route and varcode's route see the same CDS) | Yes | S9; oracle `genome_equals_cdna` |
| INV-3 | `Status == Synonymous` or `StopRetained` => `MutantProtein == WildTypeProtein`; `StartLost` => `MutantProtein == null` | Yes | S1, S3 |
| INV-4 | `Nonsense` at residue p => `MutantProtein == WT[..p-1]` (length p-1), name `p.<WT[p]>pTer` | Yes | S1, S2 |
| INV-5 | `Ok` (SNV) => `MutantProtein` has the length of WT and differs from it at exactly one residue; MNV => changed residues are consecutive (delins) or one | Yes | S1 |
| INV-6 | `StopLost` => `len(MutantProtein) = len(WT) + k`, `k = ExtensionLength` (or the 3'UTR-truncated read-through when null) | Yes | S3 pt 9, S1 |
| INV-7 | Strand symmetry: the same transcript on `+` and on the reverse-complemented contig with strand `-` (alleles complemented) yields identical protein/HGVS/status | Yes | S5 (strand), S4 oracle SYN1/SYN2 for the model; hand mirror for M14 |
| INV-8 | Every mutant window of length k equals the mutant protein substring and differs from the WT window only at changed residues; clamped windows keep length k | Yes | S2 |
| INV-9 | `ProteinPosition`, ref/alt residues and consequence agree with `VariantAnnotator.PredictFunctionalImpact` on the same model for missense/nonsense/synonymous SNVs | Yes | S3 (VEP semantics already implemented there) |
| INV-10 | Codon table 2 on `MT`: TGA = Trp, ATA = Met, AGA/AGG stop | Yes | S8 |
| INV-11 | Peptide/protein strings contain only residue letters (no `*`, `?`, `X` inside a produced mutant protein) | Yes | S2 pt 8 |

---

## 4. Test Cases

Corpus files (`TestData/NeoProteinOracle/`, rows counted in the oracle run of 2026-12-23):
`neo_protein_model.jsonl.gz` (1 provenance row + 7 transcript rows: BRAF, KRAS, TP53, HBA2 real; SYN1 plus strand / 3'UTR without in-frame stop, SYN2 minus strand / short in-frame stop, SYN3 contig `MT` / table 2), `neo_protein_genome.jsonl.gz` (40 genome slices, exon +/- 12 nt, 1-based inclusive; the fetch delegate in the tests serves these and throws outside them), `neo_protein_variants.jsonl.gz` (207 rows: 45 `curated` incl. the 26 Evidence D2 rows `D2-01..D2-26`, 162 `syn_mito`), `neo_protein_sweep.jsonl.gz` (1075 rows: 72 `sweep_start_stop`, 396 `sweep_junction`, 229 `sweep_random`, 378 `sweep_synthetic`). Fields: `status` (= `MutantProteinStatus` name), `hgvs_p` (three-letter), `hgvs_p1` (one-letter), `protein_position`, `mutant_protein` (or `mutant_length` + `mutant_sha256` in the sweep), `extension_length`, `stop_loss_tail`, `pvac_windows`, `spanning_windows`, `varcode_vs_spec`.

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Wild-type assembly, 4 MANE transcripts | BRAF (`-`, 18 CDS exons, non-zero phases), KRAS (`-`, 4), TP53 (`-`, 10), HBA2 (`+`, 3) built from genome slices + model GTF lines | CDS+stop length 2301 / 567 / 1182 / 429; protein 766 / 188 / 393 / 142 equal to model-row `protein`; spliced exons equal `cdna` | Evidence D1, S9, S6 pt 2; INV-1, INV-2 |
| M2 | Stop codon outside CDS (GTF) and inside CDS (GFF3) | same transcript from GTF lines (stop_codon feature) and from GFF3 text with the stop inside the CDS (test converts the corpus GTF lines) | identical protein, no `*`, `CdsWithStop` ends with a stop codon | S5 pt 4, S6 pt 2 |
| M3 | BRAF V600E | row `D2-01` | `Ok`, `p.Val600Glu`, `p.V600E`, position 600, mutant length 766, mutant[599] = `E` | Evidence D2 #1; S1 pt 1; oracle varcode |
| M4 | KRAS G12D / G12C and split-codon / exon-boundary rows | `D2-02, D2-03, D2-22..D2-26` | status, names and mutant proteins equal the corpus (`p.Gly12Asp`, `p.Gly12Cys`, `p.Arg97Lys`, `p.Arg97Ser`, `p.Arg97=`, `p.Glu37Asp`, `p.Asp38Asn`) | Evidence D2 #2,3,22-26; S5 pt 3 |
| M5 | TP53 hotspots | `D2-04..D2-06` | `p.Arg175His`, `p.Arg248Gln`, `p.Arg273His`, length 393 | Evidence D2 #4-6 |
| M6 | Nonsense | `D2-07` (and `D2-20` MNV) | `Nonsense`, `p.Arg213Ter` / `p.R213*`, mutant = WT[..212] (len 212), no `*`; `D2-20` -> `p.Gly12Ter`, len 11; `GenerateMutantPeptides` empty | Evidence D2 #7, #20; S1 pt 2; S2 pt 6 |
| M7 | Synonymous | `D2-08` | `Synonymous`, `p.Gly12=`, mutant == WT, no windows | Evidence D2 #8; S1 pt 3; S3 pt 6 |
| M8 | Stop retained | `D2-09`, `X-30`, `X-31` (MNV) | `StopRetained`, `p.Ter767=` / `p.Ter143=` / `p.Ter394=`, mutant == WT | Evidence D2 #9; S3 pt 4; VEP L1912 (A7) |
| M9 | Start loss | `D2-10..D2-12`, `X-27` (plus), `X-28`, `X-29` (MNV) | `StartLost`, `p.Met1?`, `MutantProtein == null`, no windows | Evidence D2 #10-12; S1 pt 4; S2 pt 2; S4 pt 2; A2 |
| M10 | Stop-loss read-through into the 3'UTR | `D2-13..D2-16`, `X-32`, `X-33` | `StopLost`; HBA2 `p.Ter143GlnextTer31` (len 173, tail `QAGASVAVPPARWASQRALLPSLHRPFLVFE`), KRAS `p.Ter189GlnextTer8` (`QIQFVLFS`), BRAF `p.Ter767ArgextTer3` (`RNK`), TP53 `p.Ter394ArgextTer9` (`RHSPLLVPH`); `ExtensionLength` 31/8/3/9; `X-32` `p.Ter143ArgextTer31`, `X-33` `p.Ter143LeuextTer31` | Evidence D2 #13-16, S1 pt 6, S3 pt 9, S10; A1, A7 |
| M11 | UTR without in-frame stop | `S-SYN1-stoploss`, `S-SYN3-stoploss` | `StopLost`, `ExtensionLength == null`, name ends `extTer?` (`p.Ter20GlnextTer?`, `p.Ter18ArgextTer?`), mutant = WT + corpus tail (UTR truncated to a multiple of 3) | S1 pt 6, S4 pt 1, S3 pt 9 (undef); oracle SYN1/SYN3; A8 |
| M12 | MNV | `D2-17..D2-21` | `p.Gly12_Gly13delinsAspSer`; `p.Gly12Asp`; `p.Gly13Ser` (codon 12 synonymous); `p.Gly12Ter`; `p.Val600Lys` | Evidence D2 #17-21; S1 pt 9; A9 |
| M13 | Reference allele mismatch | any `D2` row with the REF replaced by a different base (and with the REF taken from the wrong strand) | `ReferenceMismatch`, `MutantProtein == null`, message names expected/found base | S2 corner case 2 (pVACseq exit) |
| M14 | Strand handling | (a) corpus `S-SYN2-*` rows on the minus strand; (b) mirror construction: SYN1 slice reverse-complemented, model strand `-`, alleles complemented | (a) equals corpus; (b) identical status/protein/name to the plus-strand result | S5 pt 3; INV-7 |
| M15 | Consistency with `VariantAnnotator` | every curated SNV with status Ok/Synonymous/Nonsense: `PredictFunctionalImpact` on the model's `VariantAnnotator.Transcript` | same `ProteinPosition`, ref/alt amino acids and consequence class | S3; INV-9 |
| M16 | Peptide windows | rows with `pvac_windows` / `spanning_windows` (21 rows incl. `D2-01`) | `GenerateMutantPeptides(result, 8, 11)` = corpus `spanning_windows` for k = 8..11 (mutant, wild type, start, offset); V600E k=9: 9 windows, start 592..600, e.g. mutant `IGDFGLATE`, wild type `IGDFGLATV`; pVAC 17-mer window `IGDFGLATEKSRWSGSH` / `IGDFGLATVKSRWSGSH` offset 8 is contained in the windows | S2 pt 4-6; Evidence D3; INV-8 |
| M17 | Exceptions / contract | null arguments; variant on another contig; position outside the transcript or in an intron/UTR; indel (REF/ALT length differ) | `ArgumentNullException`; `NotCoding` (no exception) for outside/other contig; `Unsupported` for indels (NEO-FRAMESHIFT-001 / NEO-INFRAME-001 handle them) | S3 (non-coding consequences carry no peptide); S2 |
| M18 | Curated corpus, exact | every row of `neo_protein_variants` with `group == "curated"` (45 rows) | `Status`, `ProteinPosition`, `HgvsProtein`, `HgvsProteinOneLetter`, `ExtensionLength`, `MutantProtein` equal the corpus | Oracle varcode 15.14.1 + spec naming (Evidence oracle section) |
| M19 | Differential sweep | all 1075 rows of `neo_protein_sweep` (start/stop codon bases x 3 alts, both sides of every exon junction, seeded random SNVs, synthetic CDS sweep) | status, position, names, extension, mutant length and SHA-256 of the mutant protein (and `stop_loss_tail`) equal the corpus | Oracle varcode; INV-3..6 |
| M20 | Model assembly of the synthetic transcripts | SYN1 (plus, 2 exons, phase 0/1), SYN2 (minus), SYN3 (`MT`) from the genome slice | CDS/protein equal the corpus rows; SYN3 translated with table 2 | S5, S8; INV-1, INV-2, INV-10 |
| M21 | Mitochondrial table 2 | all 162 `syn_mito` rows (every SNV of the SYN3 CDS) | status/name/protein equal the corpus (TGA = Trp, ATA = Met, AGA/AGG stop; `ATG>GTG` = start-loss `p.Met1?` per A9) | S8, S4 pt 4; A9 |
| M22 | Spec-vs-tool differences pinned | all corpus rows with a non-empty `varcode_vs_spec` (every such row of the variants and sweep corpora) | the SPEC form (`extTer<k>`/`extTer?`, `p.Ter767=`, `delins`, `p.Met1?`) is returned, never varcode's own string | S1, S3, Evidence A7-A9 |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Non-zero first-CDS phase (`cds_start_NF`) | synthetic transcript, first CDS part phase 1 or 2 | first `phase` bases skipped; protein starts at the first complete codon; `Warning` set | S5 pt 3, S6 tags |
| S2 | `cds_end_NF` / no stop codon, length not a multiple of 3 | trailing partial codon dropped; variant in it is neither missense nor stop-lost | `Complete == false` | S3 pt 1, 8; S4 pt 5 |
| S3 | Non-ATG annotated start | first codon TTG/CTG translated as Met | S4 pt 3, S8 pt 1 | |
| S4 | Selenocysteine / `seleno` tag / internal stop in WT | `Unsupported` with message, never a silently wrong protein | S6 pt 3, S4 pt 6, S2 pt 3, 8 (A5) | |
| S5 | Transcript policy | `mane_select` picks `tag "MANE_Select"`, `canonical` the `Ensembl_canonical`, default order canonical, mane_select, tsl; none -> null | S2 pt 10, S6 pt 3, S7 | |
| S6 | GFF3 vs GTF input | same gene as GFF3 (`Parent=`, stop inside CDS) and GTF | identical wild-type proteins | S5 pt 4, S6 pt 2 |
| S7 | `BuildProteome` | 4 MANE transcripts -> 4 proteins; transcript without CDS skipped | equals model-row proteins | gap item 41, S9 |
| S8 | `FormatHgvsProtein` | one-letter vs three-letter, `Ter` vs `*`, `p.Cys188=`, delins, `extTer`, parenthesised form when `predicted = true`, no `Xaa` | S1 pt 2, 3, 5, 10 | |
| S9 | `GeneticCode` override | explicit code 1 on `MT` contig changes the result vs default table 2 | S8 | |
| S10 | Window clamping | variant at residue 1..7 and at the last 7 residues of a corpus protein | window length 2(k-1)+1 kept (shifted), mutation offset per S2 pt 5 | S2 pt 5; D3 table |
| S11 | Determinism | repeated calls give equal results; model/wild-type records are value-equal | invariant | |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Variant in 5'UTR / 3'UTR / intron of the real genes | `NotCoding` | S3 (non-coding consequences) | |
| C2 | Multi-allelic input | `ParseVcfVariant` throws on comma ALT; builder adds no handling | neighbour contract | |
| C3 | Start-loss with an in-frame downstream/upstream Met | still `p.Met1?`, `MutantProtein == null` (no new start inferred) | A2 | |
| C4 | Partial codon at transcript end (1-2 nt remainder) | `X` handling | S3 pt 1 | |
| C5 | Fetch delegate returning lower-case bases | upper-cased, same result | input robustness (A10) | |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No tests exist for this unit (new). Neighbours: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_*_Tests.cs`; the VEP-like consequence logic is covered by the VariantAnnotator tests (used here only as the INV-9 cross-check).

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M22, S1-S11, C1-C5 | ❌ Missing | new unit |

### 5.3 Consolidation Plan

- **Canonical files (one per method, `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/`):** `MutantProteinBuilder_LoadTranscripts_Tests.cs` (M2, S5, S6), `MutantProteinBuilder_BuildWildType_Tests.cs` (M1, M20, S1-S3, S7), `MutantProteinBuilder_ApplyVariant_Tests.cs` (M3-M15, M17, M18, M21, M22, S4, S9, C1-C5), `MutantProteinBuilder_Differential_Tests.cs` (M19), `MutantProteinBuilder_GenerateMutantPeptides_Tests.cs` (M16, S10), `MutantProteinBuilder_FormatHgvsProtein_Tests.cs` (S8). Shared corpus reader/helper: `Helpers/NeoProteinOracleData.cs` over `OracleData`.
- **Remove:** none.

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `MutantProteinBuilder_*_Tests.cs` (6 files) | Canonical | to be filled by U4 |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1-M22 | ❌ Missing | to be implemented in U4 | ☐ |
| 2 | S1-S11 | ❌ Missing | to be implemented in U4 | ☐ |
| 3 | C1-C5 | ❌ Missing | to be implemented in U4 | ☐ |

**Total items:** 38
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 38 (U4/U5)

### 5.6 Post-Implementation Coverage

To be filled after U5.

---

## 6. Assumption Register (see Evidence for the full text)

| ID | Assumption / decision | Status |
|----|-----------------------|--------|
| A1 | extension count `k = len(mutant) - len(WT)` | resolved: S3 + oracle (13 stop-loss rows) |
| A2 | start-loss reports `p.Met1?`, no new start inferred | documented limitation, tested (M9, C3) |
| A3 | no `p.(=)`; codon-level `p.Gly12=`; no whole-protein `p.=` | design choice |
| A4 | HGVS strings unparenthesised by default (`predicted = false`) | design choice; `predicted = true` adds parentheses (S8) |
| A5 | selenocysteine, programmed frameshift, trans-splicing, `non_ATG_start` beyond Met = `Unsupported` | declared limits |
| A6 | window length range inherited from `GenerateNeoantigenPeptides` | inherited |
| A7 | retained stop named `p.Ter767=` (VEP rule) although varcode says `p.767=` | SPEC/VEP decides |
| A8 | stop-loss without an in-frame stop in the 3'UTR: `extTer?`, protein = read-through of the UTR truncated to a multiple of 3 (varcode); VEP gives no count | name by spec; protein per varcode (oracle) |
| A9 | table-2 alternative start (`ATG>GTG` on `MT`): `StartLost`/`p.Met1?` (HGVS, VEP) although varcode says AlternateStartCodon | SPEC/VEP decides |
| A10 | contig names match ordinally between variant, GTF and fetch (no `chr` normalisation) | design choice |
