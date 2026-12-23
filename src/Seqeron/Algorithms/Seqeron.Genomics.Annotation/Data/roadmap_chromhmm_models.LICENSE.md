# Provenance and licence - Roadmap Epigenomics ChromHMM models (EPIGEN-CHROM-001, B15)

Two verbatim ChromHMM model files (`LearnModel` output: header line, `probinit`, `transitionprobs`, `emissionprobs`
records) of the Roadmap Epigenomics Consortium joint chromatin-state models learned on 127 reference epigenomes
(Roadmap Epigenomics Consortium 2015, *Nature* 518:317-330; Ernst & Kellis 2012, *Nat Methods* 9:215-216).

| embedded file | source URL (fetched with a neutral User-Agent) | bytes | sha256 |
|---|---|---|---|
| `roadmap_chromhmm_15_coreMarks_model.txt` | `https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/coreMarks/jointModel/final/model_15_coreMarks.txt` | 16K | `bd6c09bd314e36e63a137695a62aefd5859fae72cbb1baf39b66f4e255ff7b58` |
| `roadmap_chromhmm_18_core_K27ac_model.txt` | `https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/core_K27ac/jointModel/final/model_18_core_K27ac.txt` | 23K | `36c47a46e256af8e3e8af3fcd9f4e413dddc4e60c07c4aabb8e561e18e35cf43` |

State mnemonics (not part of the model files) are the Roadmap `labelmap_15_coreMarks.tab` / `labelmap_18_core_K27ac.tab`
files of the same directories (E1..E15 / E1..E18 -> TssA, TssAFlnk, ...).

Licence: the Roadmap Epigenomics data are public, openly distributed research data (NIH Roadmap Epigenomics data release;
no use restriction other than citation). Cite: Roadmap Epigenomics Consortium et al. 2015, Nature 518:317-330, and
Ernst J, Kellis M 2012, Nat Methods 9:215-216.

The reference implementation used as the numerical oracle is the original `ChromHMM.jar` v1.28 (Ernst & Kellis,
`https://github.com/jernst98/ChromHMM`, fetched from raw.githubusercontent.com); see `docs/Validation/review-2026-09/B15.md` F26-F28.
