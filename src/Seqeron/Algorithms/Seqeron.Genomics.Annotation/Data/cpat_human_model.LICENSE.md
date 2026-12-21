# Provenance, licence and NOTICE - `cpat_human_model.txt` (built-in human CPAT model)

**File:** `cpat_human_model.txt` - the 4,096-row in-frame hexamer tables (coding / non-coding), the four logistic
coefficients (`Label ~ mRNA + ORF + Fickett + Hexamer`) and the coding-probability cutoff of the model returned by
`GenomeAnnotator.CpatModel.BuiltIn("human")` (B11 F66).

## Clean-room statement

The model is **trained by this library** (`CpatModel.Train`, Wang et al. 2013 procedure, F42/F57) on openly licensed data.
No CPAT prebuilt table (`Human_Hexamer.tsv`, `Human_logitModel.RData`, GPL v2+) and no CPAT code is read by, copied into or
bundled with the library. CPAT 3.0.5 was run only as a test oracle (held-out comparison and unit-test expected values) and
is not a dependency.

## NOTICE - source data

GENCODE human release 50 (Ensembl/GENCODE, GRCh38), fetched on 2026-12-21 with the neutral User-Agent `Seqeron-review/1.0`
from `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/`:

| file | records | bytes | sha256 |
|---|---|---|---|
| `gencode.v50.pc_transcripts.fa.gz` (protein-coding transcript sequences, header `CDS:a-b`) | 382,428 | 129,953,566 | `ed3bcd295a39e97f22a5f2b200d6c46c54ca95c3739b614c06ebde7575e316a1` |
| `gencode.v50.lncRNA_transcripts.fa.gz` (long non-coding RNA transcripts) | 197,195 | 37,879,655 | `0f49f602b9536a15beb9a159cd5b947468872e10944fb689e378ea458ef0e027` |

Licence: the GENCODE data page states "All the GENCODE project data is open access" (`https://www.gencodegenes.org/pages/data_access.html`),
and the Ensembl disclaimer states "Ensembl imposes no restrictions on access to, or use of, the data provided"
(`https://www.ensembl.org/info/about/legal/disclaimer.html`). The FASTA files are NOT part of this repository; the model
file holds derived counts (hexamer frequencies) and regression coefficients only, no transcript sequence.
Attribution: GENCODE (Ensembl/GENCODE project, EMBL-EBI), publication list `https://www.gencodegenes.org/pages/publications.html`
(release paper: Nucleic Acids Research 2025, doi:10.1093/nar/gkae1078).

## Method (scripts in `docs/Evidence/ANNOT-CODING-001/`)

1. `cpat_prepare.py`: coding = protein-coding transcripts with a complete annotated CDS (length % 3 = 0, ATG start, terminal stop, no internal
   stop; 348,035 of 382,428 transcripts), one transcript per gene (longest CDS); non-coding = lncRNA, one per gene (longest). Genes are split by
   `sha256("seqeron-cpat-human-v1:" + gene id without version)`: first 4 bytes % 5 == 0 -> held-out (20%), so no isoform family is in both
   sets. Training: 18,079 coding genes (mRNA + CDS) and 18,079 lncRNA transcripts (subsample of 30,123 by `sha256` order, equal class sizes
   as CPAT). Held-out: 4,534 coding and 7,437 lncRNA genes (never seen by the table or the regression).
2. `cpat_driver train`: `CpatModel.Train(codingTranscripts, noncodingTranscripts, codingCds)` (hexamer tables, longest ORF per transcript,
   Fickett TESTCODE (CPAT table set), R `glm.fit` IRLS, TG-ROC cutoff on the training probabilities). 18,078 coding / 17,870 non-coding
   transcripts have an ORF > 30 nt; 9 IRLS iterations, converged, deviance 11640.297; the hexamer tables are byte-identical to
   `make_hexamer_tab` and the coefficients agree with R `make_logitModel` on the same data to 1e-12 (relative).
3. Cutoff = TG-ROC of the training set (sensitivity = specificity = 0.9486): **0.38966** (derived by us from our data; CPAT's own Human cutoff,
   0.364, belongs to CPAT's model).

Coefficients: intercept -5.9732411696002465, mRNA length -9.889567490563859e-05, ORF length 0.006905388641431353, Fickett 2.272432625259244,
hexamer 5.284719547189085, cutoff 0.38966333529753966.

## Held-out accuracy versus CPAT 3.0.5 (oracle only; `cpat_compare.py`, `cpat_compare.json`)

Best-ORF coding probability on the 11,971 held-out transcripts (4,534 coding, 7,437 lncRNA; 439 without an ORF > 75 nt are scored 0 in both tools):
AUC 0.98490 (ours) vs 0.98509 (CPAT Human), difference -0.00019 (paired bootstrap 95% CI -0.00049..+0.00011); Spearman 0.9957, Pearson 0.9823
between the two probabilities (11,532 transcripts with an ORF in both); calls agree on 95.6% at each tool's own cutoff (ours 0.3897, CPAT 0.364)
and 95.9% when both use 0.364. Sensitivity / specificity: ours 0.952 / 0.946, CPAT 0.979 / 0.892. CPAT's training transcripts are not published,
so held-out status cannot be guaranteed for CPAT (an advantage for CPAT if its training set overlaps the GENCODE v50 genes).

## Reproduce

```
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_prepare.py gencode.v50.pc_transcripts.fa.gz gencode.v50.lncRNA_transcripts.fa.gz sets/
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- train sets/ cpat_human_model.txt train_report.json
cat sets/test_coding_mrna.fa sets/test_noncoding.fa > sets/test_all.fa
dotnet run -c Release --project docs/Evidence/ANNOT-CODING-001/cpat_driver -- score cpat_human_model.txt sets/test_all.fa ours_test.tsv
cpat -g sets/test_all.fa -d Human_logitModel.RData -x Human_Hexamer.tsv -o human     # oracle (CPAT prebuilt model, not bundled)
python3 -I docs/Evidence/ANNOT-CODING-001/cpat_compare.py sets/test_coding_mrna.fa sets/test_noncoding.fa human.ORF_prob.best.tsv ours_test.tsv 0.38966333529753966 cpat_compare.json
```

## File format

`#` comment lines; `@coefficients` (name TAB value: intercept, mrna_length, orf_length, fickett, hexamer, cutoff; shortest round-trip decimal);
`@hexamers` followed by the CPAT `make_hexamer_tab` rows (`hexamer`, coding, non-coding frequency; A<C<G<T order).
