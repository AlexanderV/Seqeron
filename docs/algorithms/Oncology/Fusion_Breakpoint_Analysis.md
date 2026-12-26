# Fusion Breakpoint Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-FUSION-003 |
| Related Projects | Seqeron.Genomics.Oncology, Seqeron.Genomics.Core, Seqeron.Genomics.IO |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Fusion Breakpoint Analysis classifies a gene-fusion junction and predicts the chimeric protein product. Given the breakpoint site categories on each partner and the coding-frame quantities at the junction, `AnalyzeBreakpoint` reports whether the junction joins two coding regions and whether it preserves the reading frame; `PredictFusionProtein` assembles the chimeric coding sequence (5' partner CDS up to the breakpoint, joined to the 3' partner CDS from the breakpoint), translates it with the standard genetic code, and truncates the peptide at the first stop codon. The behavior is specification-driven (Arriba output schema) and reference-implementation-driven (AGFusion); it is deterministic. `ResolveFusionTranscripts` derives these inputs from a genomic breakpoint pair and gene models (GTF/GFF3 records of `GffParser`): per isoform pair the sites, coding-base counts, phases, stop-codon retention and - with a reference sequence - the CDS strings, the fusion peptide and the predicted protein, plus the isoform pair Arriba would report. `AnnotateRetainedProteinDomains` lists the protein domains each partner retains. The library bundles no genome, transcript or domain annotation; the caller supplies these files, so the unit is a Framework algorithm.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A gene fusion joins parts of two genes at a breakpoint. The clinical consequence depends on (a) where each breakpoint falls in its partner — coding sequence (CDS), UTR, intron, exon, or intergenic — and (b) whether the junction keeps the 3' partner's codons in phase with the 5' partner's reading frame. Arriba reports the breakpoint location per partner in its `site1`/`site2` columns and the junction frame in its `reading_frame` column [1]. AGFusion predicts the cDNA/CDS/protein product for each isoform combination and labels the functional effect (in-frame / out-of-frame) [2].

### 2.2 Core Model

**Site categories.** Each breakpoint is one of `5'UTR`, `3'UTR`, `UTR`, `CDS`, `exon`, `intron`, `intergenic` [1].

**Reading-frame call (Arriba `reading_frame`).** Arriba states that "a dot (`.`) indicates that the peptide sequence cannot be predicted, for example, because the transcript sequence could not be determined or because the breakpoint of the 5' gene does not overlap a coding region", and `stop-codon` means "there is a stop codon prior to the fusion junction" [1]. In `get_fusion_peptide_sequence` / `is_in_frame` (`annotate_protein_domains.cpp`) this gives: 5' breakpoint in the 5'UTR or intergenic → `.`; 5' breakpoint in the 3'UTR → `stop-codon`; 3' breakpoint in the 3'UTR or intergenic → no residue translated in the 3' CDS frame → `out-of-frame`; any other combination (CDS, exon, intron, UTR) is classified by frame. A frame call is therefore NOT restricted to CDS-to-CDS junctions. The same table drives `DetectFusions` (ONCO-FUSION-001), so both report one value.

**Executed Arriba oracle (B23 WP5, A1-12).** The Arriba C++ (`annotation.cpp` GTF loader, `output_fusions.cpp`, `annotate_protein_domains.cpp`, compiled with g++ against a stub `sam.h`) was run on 11 994 synthetic fusions of 24 genes (both strands, 4-7 exons, UTRs, introns; CDS/5'UTR/3'UTR/intron/intergenic on either partner; non-coding bases without `T` so that no stop codon appears outside the CDS). Findings beyond the earlier read-only table: (a) fewer than 3 upstream coding bases (no complete upper-case 5' codon) are `out-of-frame` even when the phase matches; (b) a non-CDS 5' breakpoint with no coding base upstream is `.`; (c) when the transcribed 5' bases contain the whole stop codon (5' intron/exon after the CDS end, or an intergenic breakpoint downstream of the 5' gene) the call is `stop-codon`, an intergenic 5' breakpoint upstream of the gene has no transcript (`.`); (d) the 3' side needs a complete in-frame codon (stop codon is not upper case): fewer than 3 retained 3' coding bases → `out-of-frame`; (e) a 3' intergenic breakpoint upstream of the 3' gene (gene fully retained) is not always out-of-frame - it follows the phase rule; (f) Arriba translates through retained intronic/intergenic bases, which shift the frame, so `ThreePrimeStartPhase` is defined as the phase of the first retained 3' base extended over those bases minus the retained non-coding 5' bases. With these rules 11 832 of the 11 994 fusions (98.6 %; `gen5.py`, seeds 3 to 5, both strands) are reproduced; the rest is sequence dependent (junction-spanning stop codon, 5' breakpoint inside the stop codon, stop codon split by a retained intron, < 1 retained 3' codon at the transcript end, stop codons inside retained non-coding bases) and is only available from the peptide (`ClassifyFusionPeptide`, 100 % of the vectors).

**Reading-frame rule.** Reading frames are read as triplets of nucleotides [3]. The 3' partner stays in phase iff the coding bases the 5' partner contributes up to the breakpoint, minus the 3' partner's coding-start phase, is a multiple of three:

```
in-frame  ⟺  (fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0
```

This is the codon-phase form of AGFusion's check that the chimeric CDS keeps the junction at a codon boundary [2].

**Chimeric CDS and protein (AGFusion).** With the 5' CDS prefix to the breakpoint and the 3' CDS suffix from the breakpoint [2]:

```
cds_5prime = transcript1.coding_sequence[0 : junction5]
cds_3prime = transcript2.coding_sequence[junction3 : ]
chimeric    = cds_5prime + cds_3prime
protein     = translate(chimeric); protein = protein[0 : protein.find("*")]
```

The effect itself is derived by AGFusion from the lengths of the two pieces: in-frame iff both are whole codons, "in-frame (with mutation)" iff their fractional codons sum to 1 (a codon spans the junction), else out-of-frame. For a 3' CDS of whole codons this equals `(len5 + len3) mod 3 == 0`, i.e. the phase rule with phase = `offset mod 3`. Worked check (AGFusion `model.py` logic run with Biopython `translate`): 5' CDS `ATGAAAGGGCCC`, 3' CDS `AAAGATTGGTAA`, (j5=6, j3=3) → `ATGAAAGATTGGTAA` in-frame, `MKDW*` → `MKDW`; (7,4) in-frame (with mutation) `MKDW`; (7,3) out-of-frame, 15 bases `MKGLV`.

For an out-of-frame junction AGFusion trims the chimeric CDS to a whole number of codons before translating (`chimeric[0 : 3*(len//3)]`), so the 3' partner is read in its shifted frame [2]. Translation uses the standard genetic code, NCBI Table 1 [3] (UAA/UAG/UGA = stop).

**Isoform resolution (Arriba, AGFusion).** The two reference programs answer different questions, so each defines a part of `ResolveFusionTranscripts`:

| Quantity | Reference |
|----------|-----------|
| Annotation loading, gene bounds, dropped records | Arriba `annotation.cpp` (`read_annotation_gtf`) |
| Breakpoint base retained on both sides, `site1`/`site2` | Arriba `get_fusion_site` |
| Reported isoform pair, `reading_frame`, `peptide_sequence` | Arriba `get_transcripts`, isoform loop of `write_fusions_to_file`, `get_fusion_peptide_sequence`, `is_in_frame` |
| All isoform pairs, junction location classes, coding potential of a location pair, spliced CDS and cDNA pieces | AGFusion `model.py` (`FusionTranscript`), `utils.py` (`CODING_COMBINATIONS`) |

Arriba scores each isoform by the transcribed exon bases and boundaries it explains, keeps the best-scored isoforms on both sides and tries the pairs, largest coding length first, until one is in-frame; if none is, it reports the pair of the largest isoforms. Arriba reads the RNA, so bases of an intron up to the breakpoint are translated; AGFusion starts from DNA breakpoints and splices introns and UTRs out. Use `FrameStatus`/`FusionPeptide` for an RNA-seq breakpoint and `Protein` for a DNA breakpoint inside an intron.

**Transcribed strands.** Only a gene that is transcribed in sense orientation has isoforms in a fusion transcript (Arriba: `spliced`/`predicted_strand == gene->strand`). The strand normally follows from the side of the breakpoint: the 5' part of a transcript ends at its breakpoint and the 3' part starts there. Arriba's `predict_transcript_start` departs from this twice: strands that it cannot predict (`predicted_strands_ambiguous`: no isoforms, no frame), and a read-through event of which no split read passed the filters, where gene 1 becomes the 5' gene although it is on the reverse strand and the reads show its end. The overload for `ArribaFusionEvent` uses the predicted strands.

**Coding bounds in GTF and GFF3.** Arriba relies on the GTF convention that a CDS excludes the stop codon. The GFF3 specification says the opposite ("The START and STOP codons are included in the CDS", v1.26) [4]. The loader removes the stop codon from GFF3 CDS records, so both formats give the same coding length, phase and stop-codon position.

**Retained protein domains (Arriba `retained_protein_domains`).** For all domain segments of a gene with one name:

```
percent = floor(100 * retained bases / total bases)        5' partner | 3' partner,   "." when neither retains a domain
```

The breakpoint base is retained. The column does not depend on the reading frame: Arriba also lists the domains of an out-of-frame 3' partner. It is empty for a gene without CDS and for a partner that is not transcribed in the direction of the gene. `GetRetainedProteinDomains` and `AnnotateRetainedProteinDomains` take this direction either from the role of the partner (the 5' part ends at its breakpoint, the 3' part starts there) or as `FusionTranscribedStrand`, which is what Arriba does with its predicted strand. The two differ for events whose strand Arriba cannot predict (no domains) and for read-through events without split reads whose first gene is on the reverse strand (Arriba guesses that it is the 5' gene and lists its domains). For events of `RunArriba` pass `ArribaFusionEvent.TranscribedStrand1/2`. Arriba visits a segment once per interval of its contig index, so segments overlapped by other domains weigh more; this is kept, because the percentages would otherwise differ from the original.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 5' site 5'UTR → NotPredicted (intergenic too unless `FivePrimeStopCodonRetained`); 5' site 3'UTR or stop codon retained → StopCodon; non-CDS 5' site without coding base → NotPredicted; < 3 upstream coding bases → OutOfFrame; 3' site 3'UTR, intergenic without `ThreePrimeCodingBases ≥ 3`, or `ThreePrimeCodingBases < 3` → OutOfFrame; otherwise the codon-phase rule | Arriba `reading_frame` semantics [1], executed Arriba oracle (`OncologyAnalyzer_ArribaFrameOracle_Tests`) |
| INV-02 | InFrame ⇒ `(fivePrimeCodingBases − threePrimeStartPhase) mod 3 == 0`, at least 3 coding bases of the 5' partner and no known 3' coding part below 3 bases; ⟸ holds when no site rule applies (ordered rules: Fusion_Gene_Detection.md 2.2) | Triplet reading frame [3]; AGFusion frame rule [2] |
| INV-03 | The predicted peptide contains no internal stop; translation ends at the first stop codon | AGFusion `protein[0:find("*")]` [2] |
| INV-06 | `Effect = StopCodon` iff the first stop codon has ≥ 2 of its bases in the 5' prefix | Arriba `is_in_frame` stop before the junction marker [1] |
| INV-04 | ChimericCds = 5' CDS prefix (length `junction5`) ++ 3' CDS suffix (from `junction3`) | AGFusion concatenation [2] |
| INV-07 | A GTF and a GFF3 file with the same gene models give identical results | Stop codon removed from GFF3 CDS [4]; locked on EML4 and ALK of Ensembl 116 |
| INV-08 | `Protein` = `PredictFusionProtein(CdsBreakpoint, (FivePrimeCds, ThreePrimeCds))` | One implementation of the translation |
| INV-05 | An out-of-frame chimeric CDS is trimmed to whole codons before translation | AGFusion out-of-frame branch [2] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| fusion | FusionBreakpoint | required | Partners, per-partner site categories, and codon-frame quantities (+ optional `FivePrimeStopCodonRetained`, `ThreePrimeCodingBases` = -1 unknown) | FivePrimeCodingBases ≥ 0; ThreePrimeStartPhase ∈ {0,1,2} for a frame call |
| transcripts | (string FivePrimeCds, string ThreePrimeCds) | required | Full partner CDS sequences (DNA, A/C/G/T) | non-null; offsets in range of their CDS |

The breakpoint offsets are taken from `fusion`: the 5' prefix length is `FivePrimeCodingBases`, the 3' suffix start is `ThreePrimeStartPhase`. In `PredictFusionProtein` that value is a 0-based offset into the 3' CDS (any value in `[0, len]`); the frame uses its codon phase `offset mod 3`.

`BuildFusionGeneAnnotation`:

| Name | Type | Default | Description |
|------|------|---------|-------------|
| records | IEnumerable\<GffParser.GffRecord\> | required | GTF or GFF3 records (`exon`, `CDS`, `start_codon`, `stop_codon`, GFF3 parents) |
| cdsIncludesStopCodon | bool? | null | null = GFF3 yes, GTF no |
| referenceSequence | Func\<contig, start, end, bases\> | null | Checks the first and last codon of GFF3 isoforms that have no codon records. 1-based and inclusive; null or a `KeyNotFoundException` for an unknown contig, e.g. `(contig, start, end) => fasta.Fetch(contig, start, end)` with an `IndexedFasta`. The same for `FusionTranscriptOptions.ReferenceSequence` |

`ResolveFusionTranscripts`: annotation, the two genes (`FusionGeneAnnotation.FindGene`), the two `FusionGenomicBreakpoint` (contig, 1-based position of the last retained base, Arriba direction) and `FusionTranscriptOptions` (reference sequence callback, transcribed segments per partner, non-template bases). An overload takes a `FusionTranscribedStrand` after each breakpoint; without it the strands follow from the breakpoint directions. For the results of `RunArriba` there are overloads that take the event or the row and the run, and for the calls of the STAR-Fusion path one that takes the call and the annotation (3.4, 3.5). `LoadProteinDomains`: GFF3 lines or records with the attributes `Name`, `gene_id`, `gene_name`.

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| BreakpointAnalysis.BreakpointInCoding | bool | True iff both breakpoints are CDS |
| BreakpointAnalysis.FrameStatus | BreakpointFrameStatus | InFrame / OutOfFrame / StopCodon / NotPredicted |
| FusionProteinPrediction.ChimericCds | string | 5' CDS prefix ++ 3' CDS suffix (uppercased DNA) |
| FusionProteinPrediction.Peptide | string | Translated peptide, truncated at first stop codon |
| FusionProteinPrediction.Effect | BreakpointFrameStatus | InFrame / OutOfFrame / StopCodon |
| FusionProteinPrediction.InFrameWithMutation | bool | AGFusion `in-frame (with mutation)`: in-frame and a codon spans the junction |
| FusionProteinPrediction.HasPrematureStop | bool | True iff the first stop codon is not the last whole codon of the chimeric CDS (the regular stop codon at the end is not premature). Not Arriba's `stop-codon`, which is `Effect` = StopCodon: a stop codon before the junction |

| FusionTranscriptResolution.Selected / FrameStatus | FusionTranscriptPair / BreakpointFrameStatus | Pair and `reading_frame` that Arriba reports |
| FusionTranscriptResolution.ThreePrimeTranscript | FusionTranscript? | Arriba `transcript_id2`, also when no 5' isoform is transcribed and `Selected` is null |
| FusionTranscriptResolution.Pairs | list | Every 5' x 3' isoform pair; empty for antisense fusions and for strands that contradict the side of a breakpoint |
| FusionTranscriptPair.Breakpoint / CdsBreakpoint | FusionBreakpoint | Input of `AnalyzeBreakpoint` / `PredictFusionProtein` |
| FusionTranscriptPair.FusionPeptide | string? | Arriba `peptide_sequence` notation (`\|` junction, lower case = not in the native frame) |
| FusionTranscriptPair.FivePrimeLocation, ThreePrimeLocation, HasCodingPotential, Protein | - | AGFusion location classes, coding potential and protein |
| FusionTranscriptPair.FusionCdna, RetainedFivePrimeCdna, RetainedThreePrimeCdna | string? | The spliced fusion transcript with UTRs (AGFusion `*_cdna.fa`) and its two parts, also without coding potential; `null` without reference sequence or when a breakpoint lies outside its transcript |
| AnnotateRetainedProteinDomains | string | Arriba `retained_protein_domains`, e.g. `HELP_motif(100%)\|Protein_kinase_domain(100%)` |

### 3.3 Preconditions and Validation

Inputs are case-normalized to uppercase DNA. CDS strings must be non-null (`ArgumentNullException`). Offsets must be within their CDS for the protein prediction (`ArgumentOutOfRangeException`); `AnalyzeBreakpoint` throws on invalid frame quantities (negative count, phase ∉ {0,1,2}) only when both breakpoints are CDS (delegating to `IsInFrame`); for a non-CDS junction invalid/absent quantities give NotPredicted. Translation is 0-based, frame 0, codons read 5'→3' in triplets; a trailing partial codon is not translated.

### 3.4 Events of `RunArriba`

`ResolveFusionTranscripts(ArribaFusionEvent | ArribaOutputRow, ArribaRun)`, `GetRetainedProteinDomains(domains, ArribaFusionEvent | ArribaOutputRow)` and `AnnotateRetainedProteinDomains(domains, ArribaFusionEvent)` need no conversion. Everything that a caller of the other overloads has to state comes from the event:

| Input | In the event | For the gene models |
|-------|--------------|---------------------|
| Order of the genes | `Gene1` has the lower coordinate; `TranscriptStartsInGene1` tells whether it is the 5' gene | 5' gene first |
| Position | `Breakpoint1/2`, **0-based** | `FusionGenomicBreakpoint.Position`, **1-based**, like the columns `breakpoint1/2` of the output table |
| Strand | `TranscribedStrand1/2` | `FusionTranscribedStrand` |
| Isoforms | the reads of the event | the pair that Arriba names (`transcript_id1/2`), also for discarded events |
| Non-template bases, bases of an unannotated 3' part | the assembled transcript | `FusionTranscriptOptions` |
| Reference sequence | `ArribaRun.Assembly` | the contigs of interest only; for a gene on another contig there is no cDNA, CDS and peptide, and the frame comes from the annotation alone (Arriba prints `.`) |

A position that is off by one raises no exception and gives another transcript: with the 0-based positions of the event in the overload for gene models, the cDNA differs for 3 004 of the 3 617 pairs that were compared with AGFusion.

What an event cannot give:

| Event | `Site…` | `Pairs` | `Selected` | `FrameStatus` |
|-------|---------|---------|------------|---------------|
| 3' breakpoint between genes, or 3' gene transcribed in antisense direction | `Intergenic` / site in the gene | empty | 5' isoform, `ThreePrime` = `null`; the name of an intergenic partner is `?` | from the 3' bases that the reads show up to the first gap |
| 5' breakpoint between genes, or 5' gene transcribed in antisense direction | `Intergenic` / site in the gene | empty | `null`; `ThreePrimeTranscript` has the 3' isoform | `NotPredicted` |
| Strand not predictable (then the 5' gene is unknown too) | of the gene with the lower coordinate, of the other one | empty | `null` | `NotPredicted` |
| No split reads: the breakpoints are the ends of the nearest mates | as usual | given for these positions (as AGFusion does with the table of Arriba) | isoforms | `NotPredicted`, `IsJunctionExact` = `false`. Arriba prints `.` too; with `-I` it takes the ends of the exons for the junction (`GetArribaOutputRows` does so) |
| No reads that are not duplicates, or reads that fit no isoform of the 5' gene | as usual | given | `null` | `NotPredicted` |

The frame and the peptide belong to the whole isoforms with the bases of the reference. `ArribaOutputRow.ReadingFrame` and `PeptideSequence` are read from the bases that the reads cover, with the variants of the sample. In 1 217 lines of whole runs of Arriba the two name different frames in 13, all of them with reads that differ from the reference. In 31 more Arriba gives none (start codon not covered, or no sequence of the contig), and in 13 only Arriba gives one (`-I` without split reads, or the wrong 5' gene of a read-through event).

A larger comparison (728 other cases, 32 615 lines) has 14 lines with different frames although the reads show the bases of the reference, and 11 lines with a junction where only Arriba gives a frame:

| Lines | Cause |
|-------|-------|
| 9 | The reads do not reach a stop codon that the isoform has before the junction: `out-of-frame` or `in-frame` in Arriba, `stop-codon` here |
| 4 | The reads follow another structure than the isoform: a splice it does not have, or bases behind the end of an exon |
| 1 | `-I`, and the filled gap has bases `N`: `get_fusion_peptide_sequence` skips them (it knows `?`, not `N`), so their number shifts the frame of Arriba. Here an `N` counts as a base |
| 11 | The 3' isoform ends 1 to 3 bases behind the junction and the reads go on: no residue of the 3' part here, `NotPredicted` |

`GetArribaOutputRows` works on the reads as Arriba does.

`GetRetainedProteinDomains` throws an `ArgumentException` when the domains were loaded for other gene models than those of the event, because the genes are compared by reference. Load them with `ArribaRun.GeneModels` or with the annotation that was given to `RunArriba`.

### 3.5 Calls of the STAR-Fusion path

`ResolveFusionTranscripts(FusionCall, FusionGeneAnnotation, options)` reads the breakpoints from the call. The columns `LeftBreakpoint` and `RightBreakpoint` of STAR-Fusion (`contig:position:strand`) are 1-based and in the order 5', 3'; the direction follows from the strand: `+` = `Downstream` for the left and `Upstream` for the right gene, `-` the other way round. Without strand (a call with spanning fragments only) the strand of the gene counts. The genes are found on the contig of their breakpoint by the identifier behind the caret in `LeftGene`/`RightGene`, otherwise by symbol; of several loci the one around the breakpoint counts. The result is `null` when a breakpoint has no position or a gene has no model on that contig. Without junction reads the positions are only the ends of a pair of mates: `IsJunctionExact` is `false` and `FrameStatus` is `NotPredicted`.

`PredictStarFusionCodingEffects` answers the same question by the rules of STAR-Fusion, which differ: it joins the coding segments also when the other strand of a gene is transcribed (here: no pairs), it needs a breakpoint in a coding segment, it drops the base of a breakpoint on the first base of a left or the last base of a right segment, and it takes the longest open reading frame.

## 4. Algorithm

### 4.1 High-Level Steps

1. `AnalyzeBreakpoint`: apply the Arriba site table (INV-01), else the codon-phase rule.
2. `PredictFusionProtein`: take the 5' CDS prefix `[0:junction5]` and the 3' CDS suffix `[junction3:]`; concatenate.
3. Determine the frame effect (in-frame / out-of-frame) by the codon-phase rule (phase = 3' offset mod 3).
4. Translate the chimeric CDS codon-by-codon with the standard genetic code, stopping at the first stop codon; report the peptide and a premature-stop flag.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Site categories follow Arriba `site1`/`site2` values [1].
- The genetic code is the shared `Seqeron.Genomics.Core.GeneticCode.Standard` (NCBI Table 1); the codon table is not duplicated here.
- `CodonLength = 3` (triplet reading frame) [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| AnalyzeBreakpoint | O(1) | O(1) | constant-time site/frame checks |
| PredictFusionProtein | O(n) | O(n) | n = chimeric CDS length; one pass over codons |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Fusions.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Fusions.cs)

- `OncologyAnalyzer.AnalyzeBreakpoint(FusionBreakpoint)`: site categories + junction reading-frame consequence.
- `OncologyAnalyzer.PredictFusionProtein(FusionBreakpoint, (string, string))`: chimeric CDS, translation, first-stop truncation.
- Reuses `OncologyAnalyzer.IsInFrame(int, int)` (ONCO-FUSION-001) and `Seqeron.Genomics.Core.GeneticCode.Standard.Translate`.

**Isoform resolution:** [OncologyAnalyzer.FusionTranscripts.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.FusionTranscripts.cs)

- `OncologyAnalyzer.BuildFusionGeneAnnotation(records, cdsIncludesStopCodon, referenceSequence)`: gene models from `Seqeron.Genomics.IO.GffParser` records (no second line parser).
- `OncologyAnalyzer.ResolveFusionTranscripts(annotation, gene5, breakpoint5, gene3, breakpoint3, options)`: isoform pairs and the reported pair; calls `AnalyzeBreakpoint`, `ClassifyFusionPeptide` and `PredictFusionProtein`.
- `OncologyAnalyzer.ResolveFusionTranscripts(annotation, gene5, breakpoint5, strand5, gene3, breakpoint3, strand3, options)`: the same with given transcribed strands; the first overload calls it.
- `OncologyAnalyzer.ResolveFusionTranscripts(event | row, run)` ([OncologyAnalyzer.ArribaEventTranscripts.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaEventTranscripts.cs)): the same for an event of `RunArriba`; order, strands, 1-based positions and isoforms come from the code that also writes the output table.
- `OncologyAnalyzer.ResolveFusionTranscripts(call, annotation, options)` ([OncologyAnalyzer.StarFusionCodingEffect.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.StarFusionCodingEffect.cs)): the same for a call of `DetectFusions` with the text of the breakpoints of STAR-Fusion.
- Shared with the output table of Arriba (`GetArribaOutputRows`): `get_fusion_site`, `get_transcripts`, the loop over the isoforms, the wild-type protein (`translate_reference_protein`), `dna_to_protein` and the classes of the peptide. Not shared: the transcript that is translated (here whole isoforms, there the assembled reads).

**Protein domains:** [OncologyAnalyzer.ArribaProteinDomains.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ArribaProteinDomains.cs)

- `OncologyAnalyzer.LoadProteinDomains`, `GetRetainedProteinDomains`, `AnnotateRetainedProteinDomains`.

### 5.2 Current Behavior

`AnalyzeBreakpoint` and `PredictFusionProtein` still accept caller-supplied counts and CDS strings and are unchanged; `ResolveFusionTranscripts` computes these inputs from gene models. The concatenation, frame rule, translation, and first-stop truncation match AGFusion. Without a reference sequence the frame is called from the annotation alone: on 12 297 EML4-ALK isoform pairs with both breakpoints in the CDS it differs from executed Arriba in 237 (1.9 %), all of them pairs whose call depends on the sequence (stop codon before the junction, no in-frame residue behind it, 3' isoform without ATG). No substring search is performed (the chimeric CDS is built by slice/concat), so the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Site categories from the Arriba `site1`/`site2` vocabulary [1].
- Arriba `reading_frame` site table (`.` / `stop-codon` / `out-of-frame` / frame rule), shared with `DetectFusions` [1].
- Codon-phase in-frame rule `(b − p) mod 3 == 0` [2][3].
- Chimeric CDS = 5' prefix ++ 3' suffix; translate; truncate at first stop; out-of-frame trims to whole codons [2].
- Isoform resolution: Arriba annotation loading, sites, reported isoform pair, reading frame and peptide; AGFusion isoform pairs, location classes, coding potential and cDNA [1][2].
- Arriba `load_protein_domains` / `annotate_retained_protein_domains` [1].

**Intentionally deviating:**

- AGFusion's `protein_seq[0:protein_seq.find("*")]` evaluates `find` = −1 when no stop exists and so drops the last residue (`ATGAAAGATGGT` → AGFusion "MKD", Biopython `translate()` = "MKDG"). This is a slicing defect of the reference, not a modelled behaviour: the full peptide is returned.
- AGFusion loses the junction base when a 5' junction lies on the first base of a CDS segment or a 3' junction on the last base of one (executed: exactly these 816 + 624 of 17 518 coding pairs have a 1-base shorter CDS). For the cDNA the same holds with the bounds of the exons. Here the breakpoint base is always retained, as in Arriba.
- AGFusion 1.5.0 with a current pyensembl (2.47.0 executed) assembles wrong CDS pieces for reverse-strand genes, because pyensembl now returns the CDS ranges in ascending order (executed: 1 539 of 2 736 coding pairs with a reverse-strand partner change). The comparison restores the transcript order that pyensembl 2.3.13 returned; with 2.3.13 itself the effect class of every pair with equal locations is the same.
- Arriba's choice between equally scored isoforms depends on memory addresses (`unordered_map` keyed by pointers in `get_transcripts`). Annotation order is used here; the reported isoform then differs from the unmodified binary in 0 to 0.9 % of the synthetic fusions, and is identical to a build with an ordered map.
- When the 3' part ends inside the junction-spanning codon the peptide has no `|`; Arriba's `is_in_frame` then compares with `npos` and reads past the end of the string. The frame is reported as NotPredicted.
- AGFusion's "in-frame (with mutation)" is the `InFrameWithMutation` flag (Effect stays `InFrame`).

- If a given strand contradicts the side of the breakpoint, the breakpoint is not the end of the 5' part, and the reads do not show where that part ends. The isoforms are those that fit the reads, as in Arriba, but `FrameStatus` is NotPredicted and there are no `Pairs`. The output file of Arriba differs in two situations, both only if filters have discarded split reads of the event (executed, 1 781 such lines): it takes the far end of the reads for the junction and prints `out-of-frame` or `stop-codon` (162 lines), or it takes non-template bases for the whole 5' part and names no isoform of the 5' gene (241 lines). `GetArribaOutputRows` returns the values of the file.

**Not implemented:**

- The assembly of `fusion_transcript` from the supporting reads (glyphs `...`, `___`, `[ ]` for uncovered, intronic and mismatching bases) and the figures of AGFusion. The transcript used here is the annotated isoform with reference bases; mutations and splice variants seen only in the reads are not applied. The caller can pass the transcribed segments and the non-template bases. The frame decides between isoforms that fit equally well, so with the positions of the assembled transcript the isoforms are those of the output file in 56 276 of 57 101 lines (98.6 %); `GetArribaOutputRows` assembles the reads and gives the same as the original.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| 5' breakpoint in 5'UTR/intergenic | FrameStatus = NotPredicted | Arriba `reading_frame = .` [1] |
| 5' breakpoint in 3'UTR | StopCodon | Arriba `stop-codon` [1] |
| 3' breakpoint in 3'UTR/intergenic (no retained gene) | OutOfFrame | no 3' residue in frame [1] |
| 5' intron/exon/intergenic with `FivePrimeStopCodonRetained` | StopCodon | executed Arriba |
| < 3 upstream coding bases / < 3 retained 3' coding bases | OutOfFrame | executed Arriba (no complete upper-case codon) |
| non-CDS 5' site, 0 coding bases upstream | NotPredicted | executed Arriba |
| Stop codon with ≥ 2 bases in the 5' prefix | Effect = StopCodon | Arriba `is_in_frame` [1] |
| Stop codon in the chimeric CDS | Peptide truncated; HasPrematureStop = true unless it is the last whole codon | AGFusion `protein[0:find("*")]` [2] |
| Out-of-frame junction | CDS trimmed to whole codons; 3' read shifted | AGFusion out-of-frame branch [2] |
| Empty 3' CDS suffix | Peptide from 5' prefix only | Concatenation with empty suffix [2] |
| 3' offset ≥ 3 in `PredictFusionProtein` | frame from `offset mod 3` | AGFusion piece-length rule |
| Codon with a character that is no nucleotide code before the first stop (`-AA`, `XXX`) | ArgumentException | Biopython `TranslationError` (AGFusion calls `Seq.translate`) |
| Gap codon `---`, codon with `X` and one possible amino acid (`GCX`) | residue `-`, that amino acid | Biopython 1.89, executed |
| Partner fused in antisense orientation | no isoform pairs, NotPredicted, no domains for this partner | Arriba `get_transcripts`, `annotate_retained_protein_domains` |
| 3' reads match no isoform | `Selected.ThreePrime = null` | Arriba `transcript_id2 = .` |
| 5' reads match no isoform (e.g. antisense) | `Selected = null`; `ThreePrimeTranscript` is the largest best 3' isoform | Arriba prints `transcript_id2` also when `transcript_id1 = .` |
| Strand `Unknown` | no isoforms, NotPredicted | Arriba `predicted_strands_ambiguous` |
| Strand contradicts the side of the breakpoint | isoforms of the genes in sense orientation, no `Pairs`, NotPredicted | Arriba, executed; deviations in 5.3 |
| Gene or transcript > 3 Mb, six malformed GENCODE transcripts | dropped while loading | Arriba `read_annotation_gtf` |
| Dropped transcript with exons in several genes | the gene of its last exon record shrinks to its other isoforms or is dropped; the others keep their bounds. A gene without isoforms: every breakpoint in it is in an intron | Arriba `remove_transcript`, `remove_gene`, executed |
| GTF attributes `ref_gene_name`, `ref_gene_id` (StringTie) | the first attribute counts whose name ends with `gene_name`, `gene_id`, `transcript_id`; GFF3 tags are compared as a whole | Arriba `get_gtf_attribute`; the same in the scripts of the CTAT genome library |
| Breakpoint site that is no value of `BreakpointSite` | ArgumentOutOfRangeException | |
| Reference base `N` in a transcribed part | counts as a base; the codon is `?` unless the residue does not depend on it | Arriba `get_fusion_transcript_sequence`, `dna_to_protein` |
| Two genes share a transcript identifier | only the exons of the gene itself count for its site and its isoforms | Arriba `get_fusion_site`, `get_transcripts` |
| Domain record without `Name`/`gene_id`/`gene_name`, unknown gene or contig, line with fewer than nine columns | skipped and counted in `SkippedRecords` | Arriba `load_protein_domains` |
| Domain record that starts below 1 or behind its end | skipped and counted in `SkippedRecords` | GFF3 allows no such interval; Arriba keeps it (executed) and computes percentages with a length that is wrong or, unsigned, very large |
| Domain attribute under a longer name (`ref_gene_name=`), twice, or empty | the first occurrence of `gene_name=`, `gene_id=`, `Name=` counts; an empty value is a value | Arriba `get_gff3_attribute` |
| ThreePrimeStartPhase ∉ {0,1,2} in `AnalyzeBreakpoint` (CDS::CDS) | ArgumentOutOfRangeException via IsInFrame | Phase is a codon offset (0,1,2) |

### 6.2 Limitations

`AnalyzeBreakpoint` and `PredictFusionProtein` depend solely on the supplied counts, phases and CDS strings; if those are wrong the call is wrong (the documented pitfall is using gene-level rather than CDS-level lengths). `ResolveFusionTranscripts` avoids this by deriving them from gene models, but it is as good as the annotation: Ensembl GFF3 does not mark an incomplete CDS (ENST00000453137 of ALK starts with `TCC` at phase 0), so pass `referenceSequence` to `BuildFusionGeneAnnotation` for such files. Only the standard genetic code is used. Read-level transcript assembly is not part of this unit.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var bp = new OncologyAnalyzer.FusionBreakpoint(
    "EML4", "ALK",
    OncologyAnalyzer.BreakpointSite.Cds, OncologyAnalyzer.BreakpointSite.Cds,
    FivePrimeCodingBases: 6, ThreePrimeStartPhase: 0);

var analysis = OncologyAnalyzer.AnalyzeBreakpoint(bp);          // FrameStatus = InFrame
var protein  = OncologyAnalyzer.PredictFusionProtein(bp, ("ATGAAA", "GATGGT"));
// protein.ChimericCds = "ATGAAAGATGGT"; protein.Peptide = "MKDG"; Effect = InFrame
```

**Numerical walk-through:** chimeric `ATGAAAGATGGT` → codons ATG(M) AAA(K) GAT(D) GGT(G) → `MKDG`. With 3' CDS `GATTAAGGT`: chimeric `ATGAAAGATTAAGGT` → ATG(M) AAA(K) GAT(D) TAA(stop) → peptide `MKD`, HasPrematureStop = true.

**From genomic breakpoints (EML4-ALK E13;A20, GRCh38):**

```csharp
var genes = OncologyAnalyzer.BuildFusionGeneAnnotation(GffParser.ParseFile("Homo_sapiens.GRCh38.116.gtf"));
var eml4 = genes.FindGene("EML4")!;
var alk = genes.FindGene("ALK")!;
var bp5 = new OncologyAnalyzer.FusionGenomicBreakpoint("2", 42295516, OncologyAnalyzer.BreakpointDirection.Downstream);
var bp3 = new OncologyAnalyzer.FusionGenomicBreakpoint("2", 29223528, OncologyAnalyzer.BreakpointDirection.Downstream);
var fusion = OncologyAnalyzer.ResolveFusionTranscripts(genes, eml4, bp5, alk, bp3);
// fusion.FrameStatus = InFrame; the pair ENST00000318522 x ENST00000389048 in fusion.Pairs has
// 1489 EML4 CDS bases and starts at ALK CDS offset 3172 (phase 1)

var domains = OncologyAnalyzer.LoadProteinDomains(File.ReadLines("protein_domains_hg38_GRCh38_v2.5.1.gff3"), genes);
string retained = OncologyAnalyzer.AnnotateRetainedProteinDomains(domains, eml4, bp5, alk, bp3);
// HELP_motif(100%),WD_domain__G-beta_repeat(25%)|Protein_kinase_domain(100%)
```

For the results of `RunArriba`:

```csharp
OncologyAnalyzer.ArribaRun run = OncologyAnalyzer.RunArriba(assembly, genes, alignments);
var pfam = OncologyAnalyzer.LoadProteinDomains(File.ReadLines("protein_domains_hg38_GRCh38_v2.5.1.gff3"), run.GeneModels);
foreach (OncologyAnalyzer.ArribaOutputRow row in OncologyAnalyzer.GetArribaOutputRows(run))
{
    OncologyAnalyzer.FusionTranscriptResolution resolved = OncologyAnalyzer.ResolveFusionTranscripts(row, run);
    string? cdna = resolved.Selected?.FusionCdna;                                   // null: see 3.4
    var (domains5, domains3) = OncologyAnalyzer.GetRetainedProteinDomains(pfam, row);
}
```

The junctions E2, E6, E13, E18 and E20 to ALK exon 20 are in-frame, E14, E15 and E17 are not (executed Arriba, same result).

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs) — covers INV-01..INV-05
- Tests: [OncologyAnalyzer_FusionTranscripts_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FusionTranscripts_Tests.cs) — isoform resolution against executed Arriba and AGFusion, INV-07, INV-08
- Tests: [OncologyAnalyzer_ArribaProteinDomains_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ArribaProteinDomains_Tests.cs) — domains against executed Arriba on real Pfam entries
- Tests: [OncologyAnalyzer_ArribaEventTranscripts_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ArribaEventTranscripts_Tests.cs) — events of whole runs of Arriba against the lines of Arriba and the cDNA of AGFusion
- Evidence: [ONCO-FUSION-003-Evidence.md](../../../docs/Evidence/ONCO-FUSION-003-Evidence.md)
- Related algorithms: [Fusion_Gene_Detection](Fusion_Gene_Detection.md), [Known_Fusion_Database_Lookup](Known_Fusion_Database_Lookup.md)

## 8. References

1. Uhrig S, Ellermann J, Walther T, et al. 2021. Accurate and efficient detection of gene fusions from RNA sequencing data. *Genome Research* 31(3):448–460. https://doi.org/10.1101/gr.257246.119 (output schema: https://github.com/suhrig/arriba/wiki/05-Output-files).
2. Murphy C, Elemento O. 2016. AGFusion: annotate and visualize gene fusions. *bioRxiv* 080903. https://doi.org/10.1101/080903 (source: https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py).
3. Badger JH, Olsen GJ. 1999. CRITICA: Coding Region Identification Tool Invoking Comparative Analysis. *Mol Biol Evol* 16(4):512–524. https://doi.org/10.1093/oxfordjournals.molbev.a026133 (via https://en.wikipedia.org/wiki/Reading_frame).
4. Stein L. Generic Feature Format Version 3 (GFF3), version 1.26. https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md

## Review 2026-12 (B23 WP5)
- A1-12: Arriba executed (see 'Executed Arriba oracle' above); `FusionBreakpoint`/`FusionCandidate` gained optional `FivePrimeStopCodonRetained`, `ThreePrimeCodingBases`; `ClassifyJunctionFrame` rules extended.
- A1-13: `IsInFrame` / `PredictFusionProtein` cross-checked against Biopython (`Seq.translate(table=1, to_stop=True)`; independent translation-tail in-frame test) on 150 random CDS pairs / offsets / phases: identical (F21 no-stop deviation locked: Biopython keeps `MKDG`, AGFusion gives `MKD`).

## Review 2026-12 (B23 WP13)
- A1-14: isoform resolution from `GffParser` records (`BuildFusionGeneAnnotation`, `ResolveFusionTranscripts`); executed Arriba v2.5.1 and AGFusion 1.5.0 as oracles.
- A1-31: `LoadProteinDomains`, `GetRetainedProteinDomains`, `AnnotateRetainedProteinDomains` (WP25: also with the transcribed strand, F100); executed Arriba v2.5.1 on real Pfam entries. The Pfam file itself (21.6 MB) is not bundled.
- WP33 (A4-14): `FusionCdna` and its parts (F174); equal to the cDNA of AGFusion for 186 426 isoform pairs, 3 246 of them stored, except for the junction base (5.3).
- WP36: `ResolveFusionTranscripts` for a call of the STAR-Fusion path (3.5). F190: an annotated stop codon of which a part is missing counted for the position in the CDS, but not for the CDS itself, and a breakpoint behind it raised an `ArgumentOutOfRangeException`. pyensembl 2.47.0 has no coding sequence for such a transcript (`Expected 3 positions for stop_codon`, executed), so it now has no `Protein`; frame and peptide by the rules of Arriba are unaffected. F192: `BuildFusionGeneAnnotation` kept every base of a `stop_codon` record, so that a wrong end in the file could take gigabytes of memory; a record of more than three bases is no codon and no longer counts.
- WP26: `ResolveFusionTranscripts` with the transcribed strands (F128) and `ThreePrimeTranscript` (F129); executed Arriba v2.5.1 as oracle.
