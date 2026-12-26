# Variant Annotation (VEP consequences, conservation, ACMG/AMP classification)

| Field | Value |
|-------|-------|
| Algorithm Group | Variants |
| Test Unit ID | VARIANT-ANNOT-001 |
| Related Projects | Seqeron.Genomics.Annotation, Core, Phylogenetics, Infrastructure |
| Implementation Status | Implemented (deviations listed in section 4) |
| Last Reviewed | 2026-12-23 |

## 1. Consequence prediction

`VariantAnnotator.AnnotateVariant`, `Annotate`, `AnnotateVariants`, `PredictFunctionalImpact` and
`VariantCaller.PredictEffect` share one engine (`VariantAnnotator.Consequences.cs`), a port of the Ensembl VEP
release/115 predicates (`VariationEffect.pm`, `BaseTranscriptVariationAllele::_intron_effects`, allele trimming of
`VEP::Parser`, terms, ranks and impacts of `Constants.pm`).

- Both strands, spliced codons, UTRs, introns shorter than 13 nt (frameshift introns), incomplete terminal codons.
- Splice terms: acceptor, donor, donor 5th base, donor region, polypyrimidine tract, splice region.
- All terms of a variant-transcript pair are returned (`Consequences`), most severe first.
- `referenceSequence[0]` is genomic position `sequenceStart`; bases outside it read as N. Without a reference,
  coding substitutions are `coding_sequence_variant` and indels are classified by length.
- Genetic code is a parameter (default NCBI table 1).
- A REF allele that disagrees with the supplied reference throws (VEP `--check_ref`, `bcftools norm -c e`).
  `PredictFunctionalImpact` and `Annotate` take `checkReference: false` for the unchecked mode (VEP without
  `--check_ref`): the stated REF is not validated and codons are read from the reference. One
  `referenceSequence` serves one chromosome; `AnnotateByChromosome` / `AnnotateVariantsByChromosome` take a
  `ReferenceWindow` per chromosome.
- Incomplete CDS: `Transcript.CdsPhase` (GFF3 phase of the first CDS segment) pads the CDS with N as
  `translateable_seq` does; `CdsStartNotFound` / `CdsEndNotFound` (`cds_start_NF` / `cds_end_NF`) switch off the
  start / stop codon predicates. CDS bounds outside the exons throw.
- Upstream / downstream distance 5000 bp; otherwise `intergenic_variant`.

`PredictEffect` treats the input as a CDS starting at its initiation codon (a change of that codon is
`StartLost`). A length change that is not a multiple of three is never reported as in-frame (SO:0001589).

## 2. Conservation

`CalculateConservation(columns, NeutralModel, ...)` needs a neutral tree with branch lengths and a reversible
substitution model (`NeutralModel.Hky85` or six exchangeabilities), normalised to one substitution per site.

| Score | Definition | Checked against |
|-------|------------|-----------------|
| PhyloP | likelihood-ratio test of a free tree scale, signed -log10 p (Pollard et al. 2010) | phyloP `--method LRT --mode CONACC` |
| Gerp | L x (1 - scale), scale in [0, 3], at least 3 species (Cooper et al. 2005; cap and species minimum: Davydov et al. 2010) | phyloP `--method GERP` |
| PhastCons | posterior of the conserved state of the two-state phylo-HMM (Siepel et al. 2005), columns with fewer than 2 non-N characters cannot be conserved | phastCons |

`PredictConservedElements` returns the Viterbi conserved segments. `FindConservedElements` is a plain threshold
segmentation of already computed scores: a value filter (`threshold`, chosen by the caller) followed by
`bedtools merge -d (maxGap - 1)` and a minimum length (`minLength`, default 1; `maxGap`, default 1).

## 3. Classification and other methods

- `PredictPathogenicity`: ACMG/AMP 2015 criteria decidable from the inputs, in the Tavtigian et al. 2020 point
  system (Pathogenic >= 10, Likely pathogenic 6-9, VUS 0-5, Likely benign -1 to -6, Benign <= -7; BA1 stand-alone).
  PVS1 requires `lossOfFunctionIsKnownMechanism` and takes its strength from `AssessPvs1`, the ClinGen SVI
  decision tree (Abou Tayoun et al. 2018): predicted messenger (nearest qualifying MaxEntScan cryptic site as in
  AutoPVS1, else exon skipping, intron retention for a terminal exon), NMD outside the last exon and the 3'-most
  50 nt of the penultimate one, critical regions, LoF frequency, >10 % of the protein, initiation codon; PM2 is supporting and only for absent alleles; BS1 requires
  `maxCredibleAlleleFrequency`; PP3/BP4 need two or more agreeing lines (SIFT, PolyPhen-2, GERP++ > 2);
  PS3 / BS3 come from a typed `FunctionalEvidence` (damaging / no damaging effect; Strong by default, other
  strengths as in Brnich et al. 2019); PP5 / BP6 are opt-in (`useReputableSourceCriteria`) and match exact ClinVar
  germline terms: ClinGen SVI recommends not using them (Biesecker & Harrison 2018) while InterVar still does.
  `ConfidenceScore` is the posterior probability of pathogenicity (prior 0.10).
- `NormalizeVariant`: trim, and left-align when a reference is given (Tan et al. 2015; as `bcftools norm`). A window
  starting above position 1 throws when the alignment reaches its first base.
- `ClassifyVariant`, `ParseVcfVariant`, `FormatAsVcfInfo` (VCF 4.3 percent-encoding).
- `PredictTfBindingChange`: best PWM log-odds score (bits) over the windows of both strands covering the SNV,
  reference vs alternate, scored by `MotifFinder.CalculatePwmScores` (motifbreakR `method="log"`; checked against
  Biopython).
- `AnnotateRegulatoryElements`: interval overlap; VEP `regulatory_region_*` / `TFBS_*` / `TF_binding_site_variant` terms.
- `Transcript.Biotype` / `MatureMirnaRegions`: `NMD_transcript_variant`, `mature_miRNA_variant` (tier 2: replaces the other transcript terms), and the protein_coding restrictions of the non_coding / coding_transcript terms.

## 4. Deviations and limitations

| Item | Detail |
|------|--------|
| SIFT | Computed only from an alignment of homologs that the caller supplies ([SIFT.md](SIFT.md), `BuildSiftProfile`, `WithSiftScore`, MCP `predict_sift`); no homolog search. |
| PolyPhen-2, CADD | Not computed (null): trained models over licensed / multi-GB data. Supply them on the annotation. |
| Regulatory features | `AnnotateRegulatoryElements` reports the ensembl-variation terms; which regions are motif features is taken from the region type (`motif_feature`, `MotifFeature`, `TFBS`). Because alleles are fully minimised, an unanchored duplication representation (`X` > `XX`) is read as an insertion for overlap (VEP keeps the `X` span). |
| splice_region | Reported whenever any intron of the transcript satisfies SO:0001630; VEP's flag is overwritten by the last intron visited, so VEP omits it in some multi-intron cases. |
| Overlap with no predicate | `sequence_variant` (VEP prints `intergenic_variant`). |
| VEP GFF mode | Its minus-strand UTR sequence is wrong, so minus-strand start/stop retained/lost calls can differ from a GFF run. |
| PhyloP, acceleration | The global maximum-likelihood scale (up to 1000) is used; phyloP can stop at a local optimum. |
| GERP | Neutral length is the subtree spanning the species with data (phyloP keeps a dangling root branch). |
| PredictEffect | Single-exon CDS only. |

## 5. References

1. McLaren et al. 2016, Genome Biology 17:122; Ensembl ensembl-variation / ensembl-vep release/115.
2. Richards et al. 2015, Genet Med 17:405. Tavtigian et al. 2020, Hum Mutat 41:1734.
3. Li & Wang 2017, InterVar (GERP++ cutoff 2). ClinGen SVI PM2 recommendation (PM2_Supporting).
4. Pollard et al. 2010, Genome Res 20:110. Cooper et al. 2005, Genome Res 15:901. Siepel et al. 2005, Genome Res 15:1034.
5. Tan, Abecasis & Kang 2015, Bioinformatics 31:2202. VCF 4.3 specification section 1.2.
6. Davydov et al. 2010, PLoS Comput Biol 6:e1001025 (GERP++).

## Related

- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/VariantAnnotator*_Tests.cs`
- [Evidence](../../../docs/Evidence/VARIANT-ANNOT-001-Evidence.md)

## HGVS descriptions

`CodonChange` holds the c. (coding) or n. (non-coding transcript) description and `AminoAcidChange` the p.
description with one-letter amino acids (HGVS nomenclature, hgvs-nomenclature.org).

- c. numbering: CDS from the initiator A; `c.-N` 5' UTR, `c.*N` 3' UTR, `c.N+M` / `c.N-M` intronic.
- Deletions, duplications and insertions are moved to the most 3' position in transcript orientation; this
  needs the reference sequence, and no description is returned when it is missing or ends inside the repeat.
- No description for upstream / downstream variants or whole-transcript ablation.
- p. follows the c. description (after the 3' shift): an insertion written in the intron but shifted into an exon
  gets p. A change may start in the CDS and run into the 3' UTR.
- No p. when the replaced bases span an intron (splicing unknown) or when the change lies wholly in a UTR or intron.
- A stop codon inside inserted bases: `ins...*` / `delins...*`, not `fs`, whatever the frame downstream.
- Residues added in front of the stop codon (also a duplication of the last residue): `ext`.
- A change starting before the stop codon that removes it, in frame or not: `fs`. With no readable residue of the
  new frame (no 3' UTR): the short form `p.G10fs`.
- `p.M1?` only when the start codon bases change.
- Oracle and the departures from Ensembl VEP `--hgvs` and biocommons `hgvs`:
  `docs/Validation/review-2026-09/B21.md` F66, F76.
