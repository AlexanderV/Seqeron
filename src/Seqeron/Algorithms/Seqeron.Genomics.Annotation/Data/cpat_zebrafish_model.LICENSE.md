# Provenance, licence and NOTICE - `cpat_zebrafish_model.txt` (built-in zebrafish CPAT model)

**File:** `cpat_zebrafish_model.txt` - the 4,096-row in-frame hexamer tables (coding / non-coding), the four logistic
coefficients (`Label ~ mRNA + ORF + Fickett + Hexamer`) and the coding-probability cutoff of the model returned by
`GenomeAnnotator.CpatModel.BuiltIn("zebrafish")` (B11 F76).

## Clean-room statement

The model is **trained by this library** (`CpatModel.Train`, Wang et al. 2013 procedure, F42/F57) on openly licensed data,
with the pipeline of the human / mouse / fly models (`cpat_human_model.LICENSE.md`, `cpat_mouse_model.LICENSE.md`,
`cpat_fly_model.LICENSE.md`; F66, F68). No CPAT prebuilt table (`zebrafish_Hexamer.tsv`, `Zebrafish_logitModel.RData`, GPL v2+)
and no CPAT code is read by, copied into or bundled with the library. CPAT 3.0.5 and its prebuilt zebrafish model were run only
as a test oracle (held-out comparison, unit-test expected values) and are not a dependency. The file holds derived counts
(hexamer frequencies) and regression coefficients only, no transcript sequence.

## NOTICE - source data (both annotations of the same assembly GRCz11 = GCA_000002035.4 = GCF_000002035.6)

1. **Ensembl release 116, *Danio rerio* GRCz11** (`https://ftp.ensembl.org/pub/release-116/`), fetched 2026-12-23 with the neutral User-Agent `Seqeron-review/1.0`:

   | file | bytes | sha256 |
   |---|---|---|
   | `fasta/danio_rerio/cdna/Danio_rerio.GRCz11.cdna.all.fa.gz` | 32,883,050 | `1312f29821adb94477ef731c9491bc27d826396c13e23fe1801bc4a30a5921fe` |
   | `fasta/danio_rerio/cds/Danio_rerio.GRCz11.cds.all.fa.gz` | 20,682,861 | `b5ff5b220650e0ad426df3082ed0c2587c3f283c41d8f92490297b8ef08c5fad` |
   | `fasta/danio_rerio/ncrna/Danio_rerio.GRCz11.ncrna.fa.gz` | 1,619,865 | `c3274090183327df23aaa0aadbeead89baacfe29dd1c7cef32f35e8b85d709e2` |
   | `gtf/danio_rerio/Danio_rerio.GRCz11.116.gtf.gz` (gene / exon coordinates) | 18,261,797 | `9f77278a5f6d495d3838b3746fd3ba56b9d75e49972d5334eb4fdf5f8b54aaf3` |

   (the `sum` checksums equal the release `CHECKSUMS` files.) Licence: "Ensembl imposes no restrictions on access to, or use of, the data
   provided" (`https://www.ensembl.org/info/about/legal/disclaimer.html`). Attribution: Ensembl (EMBL-EBI, Wellcome Sanger Institute), the zebrafish
   annotation of the Ensembl / Havana genebuild (ZFIN symbols).

2. **NCBI RefSeq annotation release GCF_000002035.6-RS_2024_08** (annotation date 2024-08-15; `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/035/GCF_000002035.6_GRCz11/`), fetched 2026-12-23 with the same User-Agent:

   | file | bytes | sha256 (md5 equals NCBI `md5checksums.txt`) |
   |---|---|---|
   | `GCF_000002035.6_GRCz11_rna.fna.gz` (NM_ / XM_ / NR_ / XR_ sequences) | 49,786,164 | `0fadf5bb3093ef2ff30ec4befac1a6e8a8aec55544778b8d3d64e414a3557ab4` (md5 `891f273e2639087fc2a939f4f4536264`) |
   | `GCF_000002035.6_GRCz11_cds_from_genomic.fna.gz` (CDS sequences, `[protein_id=...]`) | 25,786,968 | `3833ce650dce870003d8fc9b3b5a160b857ec255e14ea5f6701d93a10d82f7b2` (md5 `b9acf21945d69ff98bcfbdbe2234fd91`) |
   | `GCF_000002035.6_GRCz11_genomic.gff.gz` (genes, transcripts, exons, CDS, gene biotype) | 27,336,257 | `8f5f048346e0d9a493617472df2fbf55ed4315d9efab0394424a1f36682e8920` (md5 `e0c3ae4b205b2b7677f18d1606115db7`) |
   | `GCF_000002035.6_GRCz11_assembly_report.txt` (chromosome / scaffold name map) | 202,726 | `3cb6981c39180ff3301c5752f5628d65c65661f964623eeccae8b4c6656e6bc6` |

   Licence: NCBI policy page `https://www.ncbi.nlm.nih.gov/home/about/policies/`: "NCBI itself places no restrictions on the use or distribution of the data contained therein"
   (submitters of the original data may claim rights that NCBI cannot assess; the RefSeq genome annotation here is produced by NCBI, and the file holds statistics only).
   Attribution: NCBI RefSeq (O'Leary et al., Nucleic Acids Res 2016; NCBI Eukaryotic Genome Annotation Pipeline, release RS_2024_08).

The FASTA / GTF / GFF files are NOT part of this repository. Both providers are open; nothing was taken from a source with restrictive terms.

### Sources evaluated and not used

| source | reason |
|---|---|
| NONCODE zebrafish lncRNAs (4,682 `lncRNA` records, via RNAcentral release 28: `noncode.tsv`, `noncode.fasta.gz`, `danio_rerio.GRCz11.bed.gz`) | RNAcentral states "All RNAcentral data are freely available under the Creative Commons Zero license (CC0)" (`https://rnacentral.org/about-us`), but NONCODE's own terms could not be read (`noncode.org` unreachable from the build network), so its licence was not verified: **excluded from the shipped model**. Measured as an information-only variant U2 (held-out AUC difference to CPAT -0.00076, same verdict) in B11 F76. |
| ZFLNC, Ulitsky 2011 / Pauli 2012 / Hezroni 2015 catalogues | `zflnc.org` and `noncode.org` unreachable; the GEO SuperSeries of Ulitsky 2011 (GSE32900) has no supplementary sequence / annotation files; the catalogues are on older assemblies (coordinates only) and their records are largely contained in Ensembl / RefSeq / NONCODE. Not used. |

## Method (scripts in `docs/Evidence/ANNOT-CODING-001/`, `cpat_prepare.py --format multi`)

Fixed before any held-out comparison (see B11 F76):

1. **Coding** = protein-coding transcripts with a complete CDS (length % 3 = 0, ATG start, terminal stop, no internal stop, CDS found inside the transcript
   sequence): Ensembl `protein_coding` (39,630 complete of 57,775) and RefSeq NM_ / XM_ (43,735 complete of 53,498; 8,917 dropped because the genome-derived CDS is not a substring of the curated mRNA, 760 incomplete).
2. **Non-coding** = Ensembl lncRNA biotypes (`lncRNA`, `lincRNA`, `antisense`, `sense_intronic`, `sense_overlapping`, `processed_transcript`, `3prime_overlapping_ncrna`,
   `bidirectional_promoter_lncrna`, `ncRNA`) and RefSeq `lnc_RNA` (NR_ / XR_ of genes with `gene_biotype=lncRNA`), length >= 200 nt (GENCODE definition), only A/C/G/T/N.
   Transcripts sharing exon sequence with a protein-coding transcript of either annotation on the same strand were removed (1,759: 1,181 Ensembl, 578 RefSeq). No filter on ORF length (CPAT trains on unfiltered lncRNA).
3. **One transcript per locus**: genes of the same class and strand whose extents overlap (over both annotations) are one locus; the longest CDS / transcript is kept (ties: smallest id): 27,177 coding and 6,961 non-coding loci.
4. **Sequence identity**: a transcript sharing >= 50% of the sampled canonical 16-mers (hash mod 8, strand-agnostic) of the shorter one with an already kept (longer) transcript of the same class is dropped (3,912 coding, 3,377 non-coding);
   remaining linked pairs join their clusters.
5. **Split**: held-out = clusters (connected components of all gene extents of all biotypes of both annotations and the RNAcentral placements, either strand, plus the sequence links of step 4) with
   `sha256("seqeron-cpat-zebrafish-locus-v1:" + cluster id)` first 4 bytes % 5 == 0 (20%); held-out loci are never used for the hexamer tables, the regression or the cutoff.
6. **Class balance**: the larger (coding) side is subsampled to the non-coding training size by `sha256` order. Training: 2,824 coding (1,978 Ensembl + 846 RefSeq) and 2,824 non-coding (1,268 + 1,556) transcripts;
   held-out: 4,644 coding and 760 non-coding transcripts.

`cpat_driver train` (`CpatModel.Train`): 2,824 coding / 2,801 non-coding transcripts have an ORF > 30 nt; 9 IRLS iterations, converged, deviance 2315.754298602 (R `make_logitModel -t TAG,TAA,TGA`: 2315.75429862, coefficients equal to 1e-10).
Cutoff = TG-ROC of the training set (sensitivity 0.94582 = specificity 0.94573): **0.42500059153781927** (derived by us; CPAT's own zebrafish cutoff 0.381 belongs to CPAT's model).

Coefficients: intercept -4.051212614385297, mRNA length -0.00023011151695561546, ORF length 0.005047342384163796, Fickett 0.24110733661919906, hexamer 7.3075921185102075, cutoff 0.42500059153781927.

## Held-out accuracy versus CPAT 3.0.5 (oracle only; `cpat_compare.py`)

Best-ORF coding probability on the 5,404 held-out transcripts (4,644 coding, 760 non-coding; 41 without an ORF > 75 nt are scored 0 in both tools):
AUC 0.98224 (ours) vs 0.98309 (CPAT zebrafish), difference -0.00085 (paired bootstrap 95% CI -0.00357..+0.00190), criterion (within 0.01): **met**.
Spearman 0.9245, Pearson 0.8496; calls agree on 94.7% at each tool's own cutoff and 95.4% when both use 0.381; Se / Sp ours 0.946 / 0.949, CPAT 0.985 / 0.863.
All eight data variants (RefSeq only, Ensembl only, union, with NONCODE, without the sequence step, without the coding-exon filter) are in `docs/Evidence/ANNOT-CODING-001-Evidence.md` (F76).
Honest limits: CPAT's training transcripts are not published (its AUC may be optimistic if they overlap the held-out genes); labels are annotation labels (RefSeq `XR_` / `XM_` are computational Gnomon predictions, 55% of the
non-coding training transcripts are `XR_`); zebrafish paralogs below 50% shared 16-mers are not clustered (16-mer diagnostic of the held-out vs training sets: 26 coding and 46 non-coding held-out transcripts share >= 50% of their sampled 16-mers with the union of the training set, none >= 90%).

## Reproduce

```
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_prepare.py --organism zebrafish --format multi \
    --assembly-report GCF_000002035.6_GRCz11_assembly_report.txt \
    --ensembl cdna.all.fa.gz cds.all.fa.gz ncrna.fa.gz Danio_rerio.GRCz11.116.gtf.gz --refseq rna.fna.gz cds_from_genomic.fna.gz genomic.gff.gz \
    --ens-all ... --refseq-all ... --noncode-all noncode.fasta.gz noncode.tsv danio_rerio.GRCz11.bed.gz sets/U1
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- train sets/U1 cpat_zebrafish_model.txt train_report.json zebrafish
(the complete command lines of all variants: docs/Evidence/ANNOT-CODING-001/zebrafish_F76/cpat_zebrafish_variants.sh)
```

## File format

`#` comment lines; `@coefficients` (name TAB value: intercept, mrna_length, orf_length, fickett, hexamer, cutoff; shortest round-trip decimal);
`@hexamers` followed by the CPAT `make_hexamer_tab` rows (`hexamer`, coding, non-coding frequency; A<C<G<T order).
