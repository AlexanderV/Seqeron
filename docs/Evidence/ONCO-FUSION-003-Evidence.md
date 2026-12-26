# Evidence Artifact: ONCO-FUSION-003

**Test Unit ID:** ONCO-FUSION-003
**Algorithm:** Fusion Breakpoint Analysis (junction reading-frame consequence + fusion protein prediction)
**Date Collected:** 2026-06-14

---

## Online Sources

### Arriba output-files specification (reading_frame, site, peptide_sequence, fusion_transcript)

**URL:** https://github.com/suhrig/arriba/wiki/05-Output-files
**Accessed:** 2026-06-14 (retrieved with WebFetch on the wiki page)
**Authority rank:** 3 (reference implementation — Arriba, Uhrig et al. 2021, Genome Research)

**Key Extracted Points:**

1. **reading_frame column:** "states whether the gene at the 3' end of the fusion is fused `in-frame` or `out-of-frame`". Possible values are `in-frame`, `out-of-frame`, `stop-codon`, and `.` (a dot when the peptide sequence cannot be predicted). It "builds on the prediction of the peptide sequence".
2. **site1 / site2 columns:** describe "the location of the breakpoints. Possible values are: `5'UTR`, `3'UTR`, `UTR`, `CDS`, `exon`, `intron`, and `intergenic`". "If the breakpoint coincides with an exon boundary, the additional keyword `splice-site` is appended."
3. **fusion_transcript column:** "contains the fusion transcript sequence … assembled from the supporting reads of the most highly expressed transcript." The pipe character `|` marks the breakpoint position in the transcript.
4. **peptide_sequence column:** "contains the fusion peptide sequence … translated from the fusion" transcript. The pipe character `|` marks the breakpoint in the peptide.
5. **type column:** the event type — `translocation`, `duplication`, `inversion`, `deletion` — inferred from supporting-read orientation and breakpoint coordinates; `read-through` is a specific event type.

### AGFusion reference implementation — model.py (frame determination + protein prediction)

**URL:** https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py
**Accessed:** 2026-06-14 (retrieved with WebFetch on the raw source file)
**Authority rank:** 3 (reference implementation — AGFusion, Murphy & Elemento 2016)

**Key Extracted Points:**

1. **5' CDS up to breakpoint:** `self.cds_5prime = self.transcript1.coding_sequence[0 : self.transcript_cds_junction_5prime]` — the 5' partner contributes its coding sequence from the start up to the breakpoint offset (a prefix of the 5' CDS).
2. **3' CDS from breakpoint:** `self.cds_3prime = self.transcript2.coding_sequence[self.transcript_cds_junction_3prime : :]` — the 3' partner contributes its coding sequence from the breakpoint offset to the end (a suffix of the 3' CDS).
3. **Chimeric CDS:** the two segments are concatenated, `seq = self.cds_5prime + self.cds_3prime`.
4. **Frame rule (verbatim):**
   ```python
   if (len(self.cds_5prime) / 3.0).is_integer() and (len(self.cds_3prime) / 3.0).is_integer():
       self.effect = "in-frame"
   elif round((len(self.cds_5prime) / 3.0 % 1) + (len(self.cds_3prime) / 3.0 % 1), 2) == 1.0:
       self.effect = "in-frame (with mutation)"
   else:
       self.effect = "out-of-frame"
   ```
   i.e. the fusion is **in-frame** when the combined chimeric CDS length is a multiple of 3 *and* the junction falls at codon boundaries such that the two segment lengths' fractional codon parts complement to a whole codon; otherwise **out-of-frame**. The decisive quantity is the residue `(len(cds_5prime) + len(cds_3prime)) mod 3` together with the per-segment phase at the junction.
5. **Translation + truncation at first stop (verbatim):**
   ```python
   protein_seq = self.cds.seq.translate()
   protein_seq = protein_seq[0 : protein_seq.find("*")]
   ```
   The chimeric CDS is translated and the protein is truncated at the first stop codon (`*`).
6. **Out-of-frame translation (verbatim):** for an out-of-frame fusion AGFusion first trims the CDS to a whole number of codons before translating: `seq = self.cds.seq[0 : 3 * int(len(self.cds.seq) / 3)]`, then `protein_seq = seq.translate()` truncated at the first `*`.

### Wikipedia "Reading frame" (codon-triplet / modulo-3 basis)

**URL:** https://en.wikipedia.org/wiki/Reading_frame
**Accessed:** 2026-06-14 (retrieved with WebFetch)
**Authority rank:** 4 (Wikipedia citing the primary Badger & Olsen 1999)

**Key Extracted Points:**

1. **Triplet definition:** a reading frame is "a specific choice out of the possible ways to read the sequence of nucleotides … as a sequence of triplets". Codons are three-nucleotide groupings read during protein synthesis. This is the modulo-3 basis for the junction-phase test.
2. **Primary reference:** Badger JH, Olsen GJ (April 1999). "CRITICA: Coding Region Identification Tool Invoking Comparative Analysis." *Mol Biol Evol* 16(4):512–24.

---

## Documented Corner Cases and Failure Modes

### From Arriba output spec

1. **Peptide not predictable:** `reading_frame = .` when the peptide sequence cannot be predicted (e.g. a breakpoint outside the coding region of a partner). (Corrected in the review 2026-09, executed code: this holds for the 5' breakpoint only, and a 5' breakpoint in the 3'UTR gives `stop-codon`; a 3' breakpoint outside the CDS gives a frame or `out-of-frame`.)
2. **Breakpoint not in CDS (updated 2026-12, F19 + WP5 executed Arriba):** a breakpoint may fall in `5'UTR`, `3'UTR`, `intron`, `exon` (non-coding part), or `intergenic`. A frame call is NOT restricted to CDS-to-CDS junctions: Arriba predicts the peptide through intron/exon/5'UTR 3' sites (retained non-coding bases are translated through and shift the frame); 5' breakpoint in the 5'UTR (or a non-CDS 5' site with no coding base) → `.`; 5' breakpoint in the 3'UTR, or with the stop codon among the transcribed 5' bases → `stop-codon`; 3' breakpoint in the 3'UTR, or with fewer than one complete in-frame codon downstream → `out-of-frame`.
3. **Premature stop at junction:** `reading_frame = stop-codon` when the last stop codon in front of the junction, or one formed at the junction with at least 2 bases from the 5' part, has no start codon behind it that could begin another reading frame (`is_in_frame`, executed Arriba). A stop codon behind the junction, also one with 1 base from the 5' part and 2 from the 3' part, ends the translation and gives no `stop-codon`. All this depends on the sequence and is only visible in the peptide. (Corrected 2026-12-26, A6-6: the item began with "when the junction or the downstream sequence yields a stop codon".)
4. **Fewer than one complete 5' codon** (< 3 upstream coding bases, e.g. peptide `i|GLSEP…`): `out-of-frame` regardless of phase (executed Arriba).

### From AGFusion model.py

1. **Out-of-frame frameshift:** when the junction does not preserve the frame, the 3' partner is translated in a shifted frame; AGFusion trims the CDS to whole codons and the resulting peptide is read out of the 3' gene's native frame (frameshifted), typically truncated early at the first downstream stop codon.
2. **First stop truncation:** translation always terminates at the first stop codon in the chimeric ORF (`protein_seq[0:find("*")]`), so an in-frame fusion with an early stop still yields a truncated peptide.

---

## Test Datasets

### Dataset: Junction reading-frame truth table (derived from AGFusion frame rule)

**Source:** AGFusion model.py `_fetch_protein()` frame rule (Murphy & Elemento 2016).

The in-frame decision is the residue of the 5' coding-base count relative to the 3' coding-start phase, modulo 3 (reading frames are triplets). With `b` = coding bases the 5' partner contributes up to the breakpoint and `p` = coding-start phase of the 3' partner at the breakpoint (0,1,2):

| b (5' coding bases) | p (3' start phase) | (b − p) mod 3 | Reading frame |
|---------------------|--------------------|---------------|---------------|
| 9   | 0 | 0 | in-frame    |
| 10  | 1 | 0 | in-frame    |
| 11  | 2 | 0 | in-frame    |
| 10  | 0 | 1 | out-of-frame|
| 9   | 1 | 2 | out-of-frame|
| 9   | 2 | 1 | out-of-frame|

### Dataset: Fusion protein prediction (derived from AGFusion concatenate + translate + truncate)

**Source:** AGFusion model.py (CDS concatenation, `translate()`, truncate at first `*`). Standard genetic code (NCBI transl_table=1): ATG→M, AAA→K, GAT→D, GGT→G, TAA/TAG/TGA→stop.

| 5' CDS prefix | 3' CDS suffix | chimeric CDS | translation | first-stop-truncated peptide | effect |
|---------------|---------------|--------------|-------------|------------------------------|--------|
| `ATGAAA` (len 6) | `GATGGT` (len 6) | `ATGAAAGATGGT` | `MKDG` | `MKDG` | in-frame (6%3=0, 6%3=0) |
| `ATGAAA` (len 6) | `GATTAAGGT` (len 9) | `ATGAAAGATTAAGGT` | `MKD*G` | `MKD` | in-frame, premature stop at junction-downstream |
| `ATGA` (len 4) | `AAGGT` (len 5) | `ATGAAAGGT` | `MKG` | `MKG` | **out-of-frame** under the Arriba 3'-gene-frame model: 5' contributes 4 bases (phase 1) but the 3' suffix starts at native phase 0, `(4−0) mod 3 = 1 ≠ 0`, so the 3' gene is read frameshifted. The 9-base chimeric CDS still translates cleanly (contiguous ORF), so AGFusion's three-way rule would label it "in-frame (with mutation)" — but the repo models Arriba's two-way in/out-of-frame call (whether the 3' gene is in its native frame), not AGFusion's ORF-continuity class. |
| `ATGA` (len 4) | `AAGGT` (len 5), suffix of `TAAGGT` taken from offset 1 | `ATGAAAGGT` | `MKG` | `MKG` | in-frame: 5' contributes 4 bases (phase 1) and the 3' suffix begins at native phase 1, `(4−1) mod 3 = 0`, so the 3' gene is read in its native frame (AGFusion: 4 and 5 fractional codon parts complement → in-frame). |
| `ATGAA` (len 5) | `GATGGT` (len 6) | `ATGAAGATGGT` (len 11) | trim to 9: `ATGAAGATG` → `MKM` | `MKM` (3' read in shifted frame) | out-of-frame (5%3=2, 6%3=0; 2+0≠0,≠3) |

---

## Assumptions

0. **MODEL: Arriba two-way reading-frame call.** `BreakpointFrameStatus` is `InFrame` / `OutOfFrame` / `StopCodon` / `NotPredicted`, Arriba's `reading_frame`: whether the 3' gene is read in its native frame. AGFusion's `in-frame` and `in-frame (with mutation)` both keep the native 3' frame, the second one with a codon that spans the junction, so both map to `InFrame` (flag `InFrameWithMutation`). Measured on the 11 521 coding isoform pairs of executed AGFusion 1.5.0 that retain at least 18 bases of the 3' CDS: 3' native frame kept in 3 675 of 3 675 `in-frame`, 1 102 of 1 102 `in-frame (with mutation)` and 0 of 6 744 `out-of-frame` pairs. *(Corrected 2026-12, B23 WP13: an earlier revision claimed that `in-frame (with mutation)` leaves the 3' gene frameshifted and maps to `OutOfFrame`. That is only possible for a 3' CDS that is not a whole number of codons, as in the third row of the table above.)*

1. **ASSUMPTION: Caller supplies CDS sequences and junction offsets, or gene models.** Since B23 WP13 `ResolveFusionTranscripts` derives them from GTF/GFF3 records and a reference sequence callback. The repository has no genome/GTF/transcript database, so `PredictFusionProtein` takes the partner CDS strings and the breakpoint CDS offsets directly (the 5' coding-base count and the 3' coding-start offset), rather than resolving them from an Ensembl/RefSeq annotation as AGFusion does. This is an API-shape decision: the concatenation, frame rule, translation, and first-stop truncation are exactly AGFusion's; only the source of the inputs differs. It does not change any computed output for given CDS/offsets.

---

## Recommendations for Test Coverage

1. **MUST Test:** in-frame call when `(b − p) mod 3 == 0` across all three residues of p (0,1,2) — Evidence: AGFusion frame rule; Arriba reading_frame.
2. **MUST Test:** out-of-frame call when `(b − p) mod 3 != 0` — Evidence: AGFusion frame rule.
3. **MUST Test:** breakpoint site classification drives the frame call per the Arriba site table (5'UTR/intergenic-without-transcript → not predicted, 3'UTR 5' → stop-codon, 3'UTR/no-codon 3' → out-of-frame, else codon phase) — Evidence: Arriba `annotate_protein_domains.cpp`, executed (`OncologyAnalyzer_ArribaFrameOracle_Tests`, 192 + 16 vectors); NOT "non-CDS → not predicted" as an earlier revision stated.
4. **MUST Test:** `PredictFusionProtein` concatenates 5' CDS prefix + 3' CDS suffix, translates with the standard genetic code, and truncates at the first stop codon (worked vectors `ATGAAA|GATGGT` → `MKDG`; `ATGAAA|GATTAAGGT` → `MKD`) — Evidence: AGFusion concatenate/translate/truncate.
5. **MUST Test:** out-of-frame fusion trims the CDS to whole codons before translation and reads the 3' partner in a shifted frame — Evidence: AGFusion out-of-frame branch.
6. **SHOULD Test:** flag for a stop codon before the last whole codon of the chimeric CDS (`HasPrematureStop`) — Rationale: AGFusion truncates the protein at the first stop codon. (Corrected by F143: this is not Arriba's reading frame `stop-codon`, which means a stop codon before the junction and is `Effect` = StopCodon here.)
7. **SHOULD Test:** null / empty inputs and invalid phase (outside {0,1,2}) raise the documented exceptions — Rationale: input-validation contract mirroring sibling fusion methods.
8. **COULD Test:** stable, deterministic ordering / record-shape of the returned breakpoint analysis — Rationale: API consistency.

---

## References

1. Uhrig S, Ellermann J, Walther T, et al. (2021). Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448–460. https://doi.org/10.1101/gr.257246.119 — output schema retrieved from the project wiki https://github.com/suhrig/arriba/wiki/05-Output-files (accessed 2026-06-14).
2. Murphy C, Elemento O (2016). AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903. https://doi.org/10.1101/080903 — source code retrieved from https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py (accessed 2026-06-14).
3. Badger JH, Olsen GJ (1999). CRITICA: Coding Region Identification Tool Invoking Comparative Analysis. *Mol Biol Evol* 16(4):512–524. https://doi.org/10.1093/oxfordjournals.molbev.a026133 — via Wikipedia "Reading frame", https://en.wikipedia.org/wiki/Reading_frame (accessed 2026-06-14).

---

## Change History

- **2026-06-14**: Initial documentation.

## Executed oracles (B23 WP5, 2026-12)
- **Arriba (A1-12):** real `annotation.cpp`, `output_fusions.cpp`, `annotate_protein_domains.cpp` compiled with g++ (stub `sam.h`/`bgzf.h`), 24 synthetic genes, 4 x ~3 500 random fusions: closed-form site rule reproduces 98.6 %; remainder sequence dependent; `ClassifyFusionPeptide` reproduces 100 % of the stored peptides. Vectors: `OncologyAnalyzer_ArribaFrameOracle_Tests`.
- **Biopython (A1-13):** `Bio.Seq.translate(table=1, to_stop=True)` on 150 random 5'/3' CDS pairs with random prefix lengths / suffix offsets / phases; an independent translation-tail in-frame test (3' codons in the chimeric peptide equal the reference 3' protein) agrees with `IsInFrame` on all 72+27 decisive vectors. F21: when no stop exists AGFusion's `protein_seq[0:find("*")]` drops the last residue (`MKD`), Biopython and this implementation keep `MKDG` (documented deviation). Vectors: `OncologyAnalyzer_FusionBiopythonCrossCheck_Tests`.

## Executed oracles (B23 WP13, 2026-12)

- **Arriba isoform resolution (A1-14):** `annotation.cpp`, `output_fusions.cpp`, `annotate_protein_domains.cpp`, `assembly.cpp` of v2.5.1 (commit 02bfd7d) linked to `harness13.cpp`. 7 random data sets (`gen13.py`): 17 000 fusions and 116 856 isoform pairs. All 112 325 pairs with transcribed 3' bases agree in site, frame and peptide. The other 4 531 pairs have no transcribed 3' base in the 3' isoform; the original has no transcript to translate there, so their frame is not compared. All 17 000 reported isoform pairs, frames and domain columns agree with a build whose `get_transcripts` maps are ordered by transcript number; the unmodified binary differs in 49, because it iterates an `unordered_map` keyed by pointers. A further set of 30 000 fusions with junctions on the first and last CDS bases, UTR edges and introns (146 464 comparable isoform pairs) agrees completely, too.
- **Arriba on real gene models:** Ensembl release 116 GFF3 (REST `overlap/id`) and GRCh38 sequence of EML4 and ALK, 29 x 6 isoforms, 268 breakpoint pairs: all reported pairs and all 44 138 isoform pairs with transcribed 3' bases (of 46 632) are identical, from the GFF3 file and from a GTF conversion. EML4 exon 2, 6, 13, 18, 20 to ALK exon 20 in-frame; exon 14, 15, 17 out-of-frame.
- **AGFusion (A1-14):** `agfusion.model.FusionTranscript` 1.5.0 (only the domain database lookup replaced) on 42 019 isoform pairs: location classes and coding potential identical in all 33 565 pairs inside both transcripts; CDS identical in 16 100 of 17 518 coding pairs, the other 1 418 have the junction on a segment edge (AGFusion drops that base); protein identical except the last residue of proteins without stop codon (F21). On the 30 000 landmark junctions the location classes and coding potential of all 127 916 pairs inside both transcripts are identical. The ported 12 x 12 table equals `CODING_COMBINATIONS` in all 144 entries; 44 of them cannot occur, because `model.py` tests the UTRs before the CDS edges and gives incomplete transcripts no coding potential. pyensembl 2.47.0 returns CDS ranges in ascending order, AGFusion expects transcript order; the driver restores it. Run with pyensembl 2.3.13 unmodified, the results are the same apart from the 3 stop-codon bases that version leaves out of the CDS (other junction offsets, and another location class only for junctions inside the stop codon or on the last coding base; data set 1, 11 232 pairs).
- **Arriba protein domains (A1-31):** `load_protein_domains` and `annotate_retained_protein_domains` on the 170 entries of 14 fusion genes in `database/protein_domains_hg38_GRCh38_v2.5.1.gff3` (gene bounds Ensembl 116), 3 000 breakpoint pairs, 2 968 with domains: identical. Attribution: Arriba MIT License; domains obtained from Pfam (CC0), Finn RD et al. (2016) Nucleic Acids Res 44:D279-D285.
- **GFF3 v1.26:** "The START and STOP codons are included in the CDS" (gff3.md), in contrast to GTF.

## Executed oracles (B23 WP19, 2026-12)

- **Unknown reference bases and shared transcript identifiers (F94, F95):** `harness13.cpp` on four genes with three `N` in the reference and a transcript identifier that two genes use: site, peptide and reading frame of seven fusions (values in `OncologyAnalyzer_ArribaOutput_Tests.ResolveFusionTranscripts_UnknownBasesAndSharedTranscriptIdentifiers_EqualArriba`). Details:
  [ONCO-FUSION-001-Evidence.md](ONCO-FUSION-001-Evidence.md), "Audit round 2, WP19".

## Executed oracles (B23 WP26, 2026-12)

- **Transcribed strands (F128, F129):** `harness13.cpp` with given strands on 120 600 synthetic fusions (600 stored in `fusion_transcripts_strands_arriba_oracle.tsv.gz`): sites, isoforms, frame and domains identical; lines of the whole program whose strands do not follow from the breakpoints: 16 818 without strand identical; 1 781 with the other strand, isoforms identical in 1 540, the others are the deviation for non-template bases (section 5.3 of the algorithm document). Details:
  [ONCO-FUSION-001-Evidence.md](ONCO-FUSION-001-Evidence.md), "Audit round 2, WP26".

## Executed oracles (B23 WP33, 2026-12)

- **cDNA of the fusion transcript (F174):** `agfusion.model.FusionTranscript` 1.5.0, `cdna`, `transcript_cdna_junction_5prime` and `transcript_cdna_junction_3prime` (`agf13.py`, same run as for A1-14) for the pairs of isoforms of the stored cases: section `C` of `fusion_transcripts_arriba_agfusion_oracle.tsv.gz`, 3 246 pairs, 272 of them with a breakpoint
  outside of a transcript. The two whole runs of the generator, from which these cases are chosen: 186 426 pairs, 20 781 outside, all equal to the library after 8 336 missing bases at the junction are added.
  AGFusion stops for pairs without any cDNA (`molecular_weight requires a non-empty sequence`); they are left out, as in section `A`.
- **Deviation:** `_fetch_transcript_cdna` counts the bases of an exon in front of a breakpoint on its first base (5' gene) or behind a breakpoint on its last base (3' gene) without the breakpoint itself, so this base is missing in the cDNA. The library keeps it, as for the CDS (F64).

## Executed oracles (B23 WP35, 2026-12)

- **Events of `RunArriba` (F186):** the lines of the 31 whole-program cases of `arriba_output_oracle.txt.gz` that have input and both output files, 1 370 lines of Arriba v2.5.1. Sites, senses and isoforms: 0 differences. Frames: 1 160 of 1 217 lines equal; 13 name another frame, and in each of them a read differs from the reference (Arriba translates the reads);
  31 have no frame in Arriba (start codon not covered by the reads, or a contig that is not of interest and so not loaded); 13 have a frame only in Arriba (`-I` takes the ends of the exons for the junction when there are no split reads, or it translates the wrong end of a gene).
- **AGFusion on these lines:** `agfusion.parsers.Arriba` 1.5.0 reads the table (`breakpoint1`, `breakpoint2`: 1-based, as they are), then `agfusion.model.FusionTranscript` with pyensembl 2.47.0 for every pair of isoforms (`arriba_rows_agfusion_oracle.py`, only the domain database left out; two runs give identical bytes). 28 cases without `-G` with 1 269 lines, 825 with two genes, 5 144 pairs inside and
  2 265 outside of the transcripts. 205 lines have pairs in AGFusion and none here: AGFusion does not look at the strands. 185 of them have a gene in antisense or unknown direction, in the other 20 the reads show the wrong end of a gene (F128).
- **0-based or 1-based:** Arriba keeps positions 0-based (`breakpoint + 1` in `output_fusions.cpp`), and `ArribaFusionEvent` has them as they are in Arriba. Given to `FusionGenomicBreakpoint` without the +1, 3 004 of 3 617 cDNAs are others, without an exception.
- **STAR-Fusion:** `LeftBreakpoint` and `RightBreakpoint` are 1-based. `fusion_to_coding_region_effect.pl` compares them with the coordinates of the GTF file; with the same positions `ResolveFusionTranscripts` gives the `FUSION_CDS` of the original for the 996 comparable pairs of `starfusion_coding_effect_oracle.txt.gz`: 745 as they are, 251 after two differences of the original are taken into account. It leaves out a breakpoint on the edge of a coding segment (36 pairs), and it has no stop codon when the annotation has no `stop_codon` records (216, one of them has both); the library takes the three bases behind the CDS then. Not comparable: 103 pairs with a breakpoint on the strand opposite to the gene (the original does not check it; the library has no pairs) and 15 with a stop codon that lies in the exons only in part.

## Executed oracles (B23 WP37, 2026-12-26)

- **Last base of the 3' isoform (F196):** `get_fusion_peptide_sequence` leaves out the last character of the fusion transcript (`position < transcription_3_end`), and `fill_gaps_in_fusion_transcript_sequence` puts a `$` behind it when the 3' part reaches the end of its isoform (`output_fusions.cpp:967`, `:1035`).
  `harness13.cpp` did not write this character, so its values lacked the last residue as the library did. It does now, by the condition of the original. Old and new driver on the same input: `gen13.py 21 9000` 3 236 of 46 348 pairs and 57 of 9 000 events differ, `LANDMARKS=1 gen13.py 21 30000` 6 989 of 154 855 pairs and 52 of
  30 000 events, `STRANDS=1 gen13.py 21 600` 1 of 600 events, EML4 and ALK of Ensembl 116 7 of 46 632 pairs. The peptide gets one more residue, `*` or the mark of the junction; the frame changes where the 3' part had no residue before.
- The library against the new driver on the two larger inputs: 0 of 190 492 pairs with transcribed 3' bases and 0 of 39 000 events differ (before the change 10 225 and 109). With given strands (`STRANDS=1 gen13.py 22 30000`): 0 of 30 000 events (before 8).
- Stored values: 228 of 3 201 peptides and 4 of their frames in `fusion_transcripts_arriba_agfusion_oracle.tsv.gz`, 1 of 522 frames of its events, and 1 of 600 frames in `fusion_transcripts_strands_arriba_oracle.tsv.gz`. `select13.py` looks for results in frame, so one case (r1321) is replaced by another (r1288); AGFusion was executed again, its values
  for the common pairs are the same. `eml4_alk_ensembl116_arriba_oracle.tsv.gz` (frames only) is identical. In all other fields nothing changed.
- 13 small cases by hand with the values of `harness13.cpp`: stop codon as the last bases of the isoform, both strands, with and without a base behind it, the 3' part only the stop codon or a part of it, non-template bases, isoform without stop codon. Two cases without a 3' isoform, where the last base of the reads is still not translated.
- First coding exon of one or two bases at the end of a contig: `harness13.cpp` gives no frame on the forward strand (`substr` stops at the end) and ends with `std::out_of_range` on the reverse strand.
- Whole runs of Arriba with regular annotations (`harness18.cpp ... rows`, cases 2005000-2005059, 2006000-2006299, 2007000-2007399; 728 with output, 32 615 lines): in the 221 lines with a frame and a `peptide_sequence` of the whole isoforms (`-I`, no gap, reads as the reference, same frame) 0 peptides differ, before the change 18 did
  (15 lacked the last residue, 1 the closing `*`, 2 the last residue and the mark of the junction). Sites, strands and isoforms are equal. Frames: 14 lines differ without a read that differs from the reference, and 11 have a frame only in Arriba, all with a cause (table in `Fusion_Breakpoint_Analysis.md`, below the outcomes).
