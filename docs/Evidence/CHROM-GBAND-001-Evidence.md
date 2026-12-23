# CHROM-GBAND-001 Evidence: G-Band Prediction

- **Canonical method:** `ChromosomeAnalyzer.PredictGBands(...)`
- **Reviewed:** 2026-12-23 (campaign B19, item A12)

## Source opened

Niimura Y, Gojobori T (2002), PNAS 99:797-802, full text PMC117385:

- Staining: "computationally staining the regions in which the GC content for a local window (2.5-Mb) is lower than that for a regional
  window (9.3-Mb)"; "sliding in 10-kb steps".
- Ends and gaps: "The number of nucleotides used for the calculation of the GC content becomes smaller than 2.5 Mb when the window contains
  chromosomal ends or strings of Ns".
- Unit of analysis: 43 chromosomal arms, euchromatic part.
- Intensity: "36.5, 38.0, 40.3, and 41.8% for solid black, light black, dark gray, and light gray, respectively".
- Limit: "our method does not work well for regions so close to the chromosomal end that a regional window cannot be taken".

The intensity call (nearest published mean) is an application of these means by this library; the paper does not predict intensities. Its
agreement is measured below.

## Data

UCSC GRCh38 (`hg38.2bit`) and `cytoBand.txt.gz`, 2026-12-23.

## Results of `tools/review/oracles/B19/gband_oracle.py` (200 shuffles)

- Total similarity score S 144.64, shuffled −51.77; 39 of 43 arms P < 0.05. Highest score 3q (9.46). Not significant: 18p, 19q, Yp, Yq.
- Dark/light concordance 0.7177 (shuffled 0.5014), sensitivity 0.7071, specificity 0.7301, kappa 0.4348, 283,474 steps of 10 kb.
- Best and worst arms: 8p 0.876, 18q 0.842; Yq 0.573, 19q 0.581.
- Intensity (Mb of sequence dark in both; rows UCSC gpos100, 75, 50, 25; columns predicted): 302.1 72.9 1.6 0.2 / 102.5 135.1 51.3 19.6 /
  30.4 71.2 75.8 96.5 / 3.1 11.1 32.6 76.3. Same level 0.544 (by chance 0.275), same or next 0.939.
- `PredictGBands` gives the same 1370 bands (borders, stain, GC content to 9 decimals).

## Defects of the former version

GC thresholds 0.37 / 0.45, `GeneDensity` = 2 × GC and fixed 5-Mb bands without a source; arms switched at the sequence midpoint; p-arm bands numbered
from the telomere; `bandSize = 0` did not terminate.
