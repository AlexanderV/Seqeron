# Provenance, licence and NOTICE - `cpat_mouse_model.txt` (built-in mouse CPAT model)

**File:** `cpat_mouse_model.txt` - the 4,096-row in-frame hexamer tables (coding / non-coding), the four logistic
coefficients (`Label ~ mRNA + ORF + Fickett + Hexamer`) and the coding-probability cutoff of the model returned by
`GenomeAnnotator.CpatModel.BuiltIn("mouse")` (B11 F68).

## Clean-room statement

The model is **trained by this library** (`CpatModel.Train`, Wang et al. 2013 procedure, F42/F57) on openly licensed data,
with the same pipeline as the human model (`cpat_human_model.LICENSE.md`, F66). No CPAT prebuilt table (`Mouse_Hexamer.tsv`,
`Mouse_logitModel.RData`, GPL v2+) and no CPAT code is read by, copied into or bundled with the library. CPAT 3.0.5 and its
prebuilt mouse model were run only as a test oracle (held-out comparison, unit-test expected values) and are not a dependency.

## NOTICE - source data

GENCODE mouse release M39 (Ensembl/GENCODE, GRCm39), from `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/`:

| file | records | bytes | sha256 |
|---|---|---|---|
| `gencode.vM39.pc_transcripts.fa.gz` (protein-coding transcript sequences, header `CDS:a-b`) | 270,228 | 97,017,520 | `50bf0c04107a9427ca9eed1786dd6b4597c426516beeff48263bb8654be92735` |
| `gencode.vM39.lncRNA_transcripts.fa.gz` (long non-coding RNA transcripts) | 155,892 | 28,229,510 | `d5bc95707dc789a12356c562acf3a989bf4545f4279ec9292f516114aa71d641` |

(the md5 of both files equals the release `MD5SUMS`.) Licence: the GENCODE data page states "All the GENCODE project data is open access"
(`https://www.gencodegenes.org/pages/data_access.html`), and the Ensembl disclaimer states "Ensembl imposes no restrictions on access to, or use of, the data provided"
(`https://www.ensembl.org/info/about/legal/disclaimer.html`). Attribution: GENCODE (Ensembl/GENCODE project, EMBL-EBI), publication list
`https://www.gencodegenes.org/pages/publications.html` (release paper: Nucleic Acids Research 2025, doi:10.1093/nar/gkae1078).

The FASTA files are NOT part of this repository; the model file holds derived counts (hexamer frequencies) and regression
coefficients only, no transcript sequence. Fetched on 2026-12-21 with the neutral User-Agent `Seqeron-review/1.0`.

## Method (scripts in `docs/Evidence/ANNOT-CODING-001/`)

1. `cpat_prepare.py --organism mouse`: coding = protein-coding transcripts with a complete annotated CDS (length % 3 = 0, ATG start, terminal stop, no internal stop;
   253,494 of 270,228 transcripts), one transcript per gene (longest CDS); non-coding = lncRNA, one per gene (longest).
Genes are split by `sha256("seqeron-cpat-mouse-v1:" + gene id without version)`: first 4 bytes % 5 == 0 -> held-out (20%), so no isoform family is in
both sets. Training: 17,245 coding transcripts (mRNA + CDS) and 17,245 non-coding transcripts (equal class sizes as CPAT,
subsample of 28,948 lncRNA training genes by `sha256` order). Held-out: 4,326 coding and 7,160 non-coding genes (never seen by the table or the regression).

`cpat_driver train` (`CpatModel.Train`): 17,245 coding / 17,082 non-coding transcripts have an ORF > 30 nt; 9 IRLS iterations, converged,
deviance 10364.694. Cutoff = TG-ROC of the training set (sensitivity = specificity = 0.9536): **0.4100221550458531** (derived by us;
CPAT's own mouse cutoff 0.44 belongs to CPAT's model).

Coefficients: intercept -5.54128531508991, mRNA length 5.4875384546591665e-06, ORF length 0.007169026041283098, Fickett 1.3659693967872775,
hexamer 7.337043033358199, cutoff 0.4100221550458531.

## Held-out accuracy versus CPAT 3.0.5 (oracle only; `cpat_compare.py`, `cpat_compare_mouse.json`)

Best-ORF coding probability on the 11,486 held-out transcripts (4,326 coding, 7,160 non-coding; 423 without an ORF > 75 nt are scored 0 in both tools):
AUC 0.98488 (ours) vs 0.98499 (CPAT mouse), difference -0.00011 (paired bootstrap 95% CI -0.00054..+0.00035);
Spearman 0.9917, Pearson 0.9958 between the two probabilities (11,063 transcripts with an ORF in both); calls agree on
98.8% at each tool's own cutoff (ours 0.4100, CPAT 0.44) and 98.7% when both use 0.44.
Sensitivity / specificity: ours 0.959 / 0.942, CPAT 0.962 / 0.943. CPAT's training transcripts are not published,
so held-out status cannot be guaranteed for CPAT (an advantage for CPAT if its training set overlaps these genes). Labels are annotation labels.

## Reproduce

```
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_prepare.py --organism mouse gencode.vM39.pc_transcripts.fa.gz gencode.vM39.lncRNA_transcripts.fa.gz sets/
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- train sets/ cpat_mouse_model.txt train_report.json mouse
cat sets/test_coding_mrna.fa sets/test_noncoding.fa > sets/test_all.fa
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- score cpat_mouse_model.txt sets/test_all.fa ours_test.tsv
cpat -g sets/test_all.fa -d Mouse_logitModel.RData -x Mouse_Hexamer.tsv -o mouse     # oracle (CPAT prebuilt model, not bundled)
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_compare.py sets/test_coding_mrna.fa sets/test_noncoding.fa mouse.ORF_prob.best.tsv ours_test.tsv 0.4100221550458531 cpat_compare_mouse.json 0.44
```

## File format

`#` comment lines; `@coefficients` (name TAB value: intercept, mrna_length, orf_length, fickett, hexamer, cutoff; shortest round-trip decimal);
`@hexamers` followed by the CPAT `make_hexamer_tab` rows (`hexamer`, coding, non-coding frequency; A<C<G<T order).
