# Provenance, licence and NOTICE - `cpat_fly_model.txt` (built-in fly CPAT model)

**File:** `cpat_fly_model.txt` - the 4,096-row in-frame hexamer tables (coding / non-coding), the four logistic
coefficients (`Label ~ mRNA + ORF + Fickett + Hexamer`) and the coding-probability cutoff of the model returned by
`GenomeAnnotator.CpatModel.BuiltIn("fly")` (B11 F68).

## Clean-room statement

The model is **trained by this library** (`CpatModel.Train`, Wang et al. 2013 procedure, F42/F57) on openly licensed data,
with the same pipeline as the human model (`cpat_human_model.LICENSE.md`, F66). No CPAT prebuilt table (`fly_Hexamer.tsv`,
`Fly_logitModel.RData`, GPL v2+) and no CPAT code is read by, copied into or bundled with the library. CPAT 3.0.5 and its
prebuilt fly model were run only as a test oracle (held-out comparison, unit-test expected values) and are not a dependency.

## NOTICE - source data

Ensembl release 116, *Drosophila melanogaster* BDGP6.54 (gene annotation by FlyBase, distributed by Ensembl), from
`https://ftp.ensembl.org/pub/release-116/fasta/drosophila_melanogaster/` (`cdna/`, `cds/`, `ncrna/`; the `sum` values equal the directory `CHECKSUMS`):

| file | records | bytes | sha256 |
|---|---|---|---|
| `cdna/Drosophila_melanogaster.BDGP6.54.cdna.all.fa.gz` | 31,168 | 17,726,347 | `9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4` |
| `cds/Drosophila_melanogaster.BDGP6.54.cds.all.fa.gz` | 30,802 | 10,760,513 | `112c99442c2ad59c6f012ea803cd6c51dbb96eba491e8d33d810873381fb6112` |
| `ncrna/Drosophila_melanogaster.BDGP6.54.ncrna.fa.gz` | 4,536 | 1,098,621 | `fba86306f30a1b544fb1976a39d7a0b6cdba0357a47677370db511d26e9c6d8d` |

Licence: the Ensembl disclaimer states "Ensembl imposes no restrictions on access to, or use of, the data provided"
(`https://www.ensembl.org/info/about/legal/disclaimer.html`); the underlying FlyBase annotation is distributed under CC BY 4.0
("All annotations and data produced by FlyBase ... are distributed under a Creative Commons Attribution 4.0 International License",
`https://wiki.flybase.org/wiki/FlyBase:About`). Attribution (CC BY 4.0): FlyBase (flybase.org, `https://wiki.flybase.org/wiki/FlyBase:About`) and Ensembl / EMBL-EBI (ensembl.org).

The FASTA files are NOT part of this repository; the model file holds derived counts (hexamer frequencies) and regression
coefficients only, no transcript sequence. Fetched on 2026-12-21 with the neutral User-Agent `Seqeron-review/1.0`.

## Method (scripts in `docs/Evidence/ANNOT-CODING-001/`)

1. `cpat_prepare.py --organism fly --format ensembl`: coding = `transcript_biotype:protein_coding` records of `cdna.all` whose `cds.all` sequence occurs inside the cDNA and is
   complete (length % 3 = 0, ATG start, terminal stop, no internal stop; 30,084 of 31,168), one transcript per gene (longest CDS); non-coding = `ncrna` records with biotype `ncRNA`
   (FlyBase long non-coding / uncharacterised ncRNA) and length >= 200 nt (miRNA, pre_miRNA, tRNA, snoRNA, snRNA and rRNA records are excluded; 1,522 records filtered), one per gene (longest).
   Only 2,022 non-coding training genes exist, so the CODING training set is subsampled to the same size (11,131 coding training genes before subsampling, `sha256` order).
Genes are split by `sha256("seqeron-cpat-fly-v1:" + gene id without version)`: first 4 bytes % 5 == 0 -> held-out (20%), so no isoform family is in
both sets. Training: 2,022 coding transcripts (mRNA + CDS) and 2,022 non-coding transcripts (equal class sizes as CPAT,
coding side subsampled, see step 1). Held-out: 2,753 coding and 489 non-coding genes (never seen by the table or the regression).

`cpat_driver train` (`CpatModel.Train`): 2,022 coding / 2,007 non-coding transcripts have an ORF > 30 nt; 9 IRLS iterations, converged,
deviance 1051.531. Cutoff = TG-ROC of the training set (sensitivity = specificity = 0.9604): **0.362609061954345** (derived by us;
CPAT's own fly cutoff 0.39 belongs to CPAT's model).

Coefficients: intercept -2.6568480635583924, mRNA length -0.0018623116555985999, ORF length 0.009346172270952665, Fickett -0.24962109505085567,
hexamer 6.7447980389208215, cutoff 0.362609061954345.

## Held-out accuracy versus CPAT 3.0.5 (oracle only; `cpat_compare.py`, `cpat_compare_fly.json`)

Best-ORF coding probability on the 3,242 held-out transcripts (2,753 coding, 489 non-coding; 25 without an ORF > 75 nt are scored 0 in both tools):
AUC 0.98950 (ours) vs 0.98640 (CPAT fly), difference +0.00310 (paired bootstrap 95% CI +0.00192..+0.00427);
Spearman 0.9952, Pearson 0.9837 between the two probabilities (3,217 transcripts with an ORF in both); calls agree on
98.3% at each tool's own cutoff (ours 0.3626, CPAT 0.39) and 98.2% when both use 0.39.
Sensitivity / specificity: ours 0.968 / 0.947, CPAT 0.958 / 0.955. CPAT's training transcripts are not published,
so held-out status cannot be guaranteed for CPAT (an advantage for CPAT if its training set overlaps these genes). Labels are annotation labels.

## Reproduce

```
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_prepare.py --organism fly --format ensembl Drosophila_melanogaster.BDGP6.54.cdna.all.fa.gz Drosophila_melanogaster.BDGP6.54.cds.all.fa.gz Drosophila_melanogaster.BDGP6.54.ncrna.fa.gz sets/
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- train sets/ cpat_fly_model.txt train_report.json fly
cat sets/test_coding_mrna.fa sets/test_noncoding.fa > sets/test_all.fa
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- score cpat_fly_model.txt sets/test_all.fa ours_test.tsv
cpat -g sets/test_all.fa -d Fly_logitModel.RData -x fly_Hexamer.tsv -o fly     # oracle (CPAT prebuilt model, not bundled)
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_compare.py sets/test_coding_mrna.fa sets/test_noncoding.fa fly.ORF_prob.best.tsv ours_test.tsv 0.362609061954345 cpat_compare_fly.json 0.39
```

## File format

`#` comment lines; `@coefficients` (name TAB value: intercept, mrna_length, orf_length, fickett, hexamer, cutoff; shortest round-trip decimal);
`@hexamers` followed by the CPAT `make_hexamer_tab` rows (`hexamer`, coding, non-coding frequency; A<C<G<T order).
