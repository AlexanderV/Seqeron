# Provenance, licence and NOTICE - `u12_typing_model.txt` (U12-vs-U2 intron typing model)

**File:** `u12_typing_model.txt` - position frequency matrices and decision thresholds of the
U12-vs-U2 log-likelihood-ratio typing used by `SpliceSitePredictor.U12DonorLogOdds`,
`U12BranchLogOdds` and `U12TypingThresholds` (B11 F63).

## NOTICE (CC-BY 4.0 attribution)

The matrices are counted from the **Intron Annotation and Orthology Database (IAOD)**:

> Moyer DC, Larue GE, Hershberger CE, Roy SW, Padgett RA. *Comprehensive database and evolutionary
> dynamics of U12-type introns.* Nucleic Acids Research 2020; 48(13):7066-7078.
> doi:10.1093/nar/gkaa464. IAOD is distributed under CC-BY (https://introndb.lerner.ccf.org).

Input files (GRCh38, human), fetched with a neutral User-Agent:

| file | records | bytes | sha256 |
|---|---|---|---|
| `https://introndb.lerner.ccf.org/static/fasta/GRCh38_U12.fasta` | 681 U12 introns (462 GT-AG, 169 AT-AC, 50 other termini) | 3,266,296 | `de35a2560e9a48ca191ea324fdd2cebc7a438764afa7f5ef98fd2c69960ff6e3` |
| `https://introndb.lerner.ccf.org/static/fasta/GRCh38_U2.fasta` | 221,420 U2 introns (whole file) | 1,403,844,955 | `64d9c755028037ea678aed8f63b91404cb76dcd8259628922946debbe2d40c6d` |
| U2 subset used for training/CV (`u12_sample_u2.py`: streaming reservoir sample, Algorithm R, Python `random.Random(20201215)`, 30,000 records) | 30,000 | 188,156,769 | `7f4c58f328a315f6bba13b207ae252bdfcbf0eeaf9f54a9568f33e69990d9bba` |

The FASTA files are NOT part of this repository. The matrices are derived counts (no intron sequence is
stored). No intronIC (GPL-3) or geneid (GPL) data or code was used; the model is clean-room, from the counts
of the IAOD FASTA only.

## Method (all constants in `docs/Evidence/SPLICE-PREDICT-001/u12_model.py`)

* 5' splice site: add-0.5 smoothed position frequencies of the first 12 intron nucleotides, U12 (681) and U2 (30,000);
  score = sum log2(f_U12 / f_U2) bits. One matrix for GT-AG and AT-AC (separate subtype matrices were not better in CV).
* Branch site (unlabelled in IAOD): 9-nt matrix learned by expectation-maximisation (one site per intron, uniform prior over
  the 14 placements whose branch A lies 8-21 nt upstream of the last intron nucleotide, Levine & Durbin 2001), seeded
  with the published consensus UUCCUUAAC (probability 0.6 per consensus base) and run for 100 iterations;
  background = U2 composition of the window; score = max over placements of sum log2(f_U12 / f_bg).
  The learned consensus is TTCCTTAAC; the best placement peaks at 11-13 nt (as in Turunen et al. 2013).
* Typing rule: U12 iff donor bits > 7.0 AND branch bits > 0.75 (strict). Thresholds: the pair on a 0.25-bit grid
  with the maximum sensitivity subject to <= 3 false positives among the 30,000 held-out U2 introns (specificity
  >= 99.99%; prevalence of U12 is 0.3%, so this keeps the expected precision above 95%), taken from 5-fold
  cross-validation (seed 20201215; U12 and U2 folds disjoint from training).
* 3' end (last 10 nt) term: tested, AUC 0.84 and it lowered the combined AUC (0.99995 -> 0.99994): not used.
* The final matrices are trained on all 681 U12 introns and the 30,000 U2 introns.

Held-out (5-fold CV) results: `docs/Evidence/SPLICE-PREDICT-001/u12_cv_report.json`
(donor AUC 0.99980, branch AUC 0.97358, sum 0.99995; rule sensitivity 94.0% (640/681), 2 U2 false positives of 30,000).

## Reproduce

```
python3 -I docs/Evidence/SPLICE-PREDICT-001/u12_sample_u2.py <GRCh38_U2.fasta URL> U2_sample.fasta 30000 20201215
python3 -I docs/Evidence/SPLICE-PREDICT-001/u12_train.py GRCh38_U12.fasta U2_sample.fasta u12_typing_model.txt u12_cv_report.json
python3 -I docs/Evidence/SPLICE-PREDICT-001/u12_oracle.py check GRCh38_U12.fasta U2_sample.fasta u12_typing_model.txt u12_cv_report.json
```

## File format

`#` comment lines; sections `@donor_u12 12`, `@donor_u2 12`, `@branch_u12 9`, `@branch_bg 1` (rows of tab-separated
A C G T frequencies, shortest round-trip decimal) and `@thresholds 2` (`donor_bits`, `branch_bits`).
