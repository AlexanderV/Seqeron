# Evidence Artifact: PROTMOTIF-CC-001

**Test Unit ID:** PROTMOTIF-CC-001
**Algorithm:** Coiled-Coil Prediction (COILS)
**Date Collected:** 2026-06-14; rewritten 2026-12-23 when the a/d occupancy heuristic was replaced by COILS

---

## Online Sources

### ncoils 2002 (Rob Russell and Andrei Lupas)

**URL:** http://deb.debian.org/debian/pool/main/c/coils/coils_2002.orig.tar.gz (upstream tarball); binary package `ncoils` 2002-9
**Accessed:** 2026-12-23 (all files read; binary run)
**Authority rank:** 3 (reference implementation co-authored by the author of the method)

1. `new.mat` ("New matrix") and `old.mat` ("Old matrix (as for SCIENCE paper)"): 20 × 7 relative frequencies and, for windows 14, 21 and 28, weighted (`w`) and unweighted (`uw`), the mean and SD of the coiled-coil and globular scores and the ratio 20 / 25 / 30.
2. `ncoils.c`, `pred_coils`: geometric mean over the window, exponent 2.5 for positions a and d with `-w`; a window's first residue is always position a (`pos = j%7`); a residue keeps the highest score; `P = Gcc/(sc*Gg+Gcc)`; a coil residue has `P >= min_P`, default 0.5.
3. `read_matrix.c`: zero entries are replaced by the smallest non-zero entry. Letters other than the 20 amino acids are skipped.
4. `coils-wrap.pl`: `new.mat` = MTIDK, `old.mat` = MTK.
5. `README` example: `ncoils -f < 1srya.fa` masks residues 30-57 and 66-100, "63 in coil".
6. Licence: GPL-2. The C# code is original; the numeric tables are those of the data files.

### ncoils 2.2.1 (InterPro team, EMBL-EBI)

**URL:** https://github.com/ebi-pf-team/ncoils
**Accessed:** 2026-12-23 (source read)
**Authority rank:** 3

The same scoring code and the same MTIDK matrix, compiled in.

### EMBOSS 6.6.0 pepcoil

**URL:** https://raw.githubusercontent.com/kimrutherford/EMBOSS/master/emboss/pepcoil.c, `Epepcoil.dat`, https://emboss.sourceforge.net/emboss/apps/pepcoil.html
**Accessed:** 2026-12-23 (source, data file and manual read; binary run)
**Authority rank:** 3

1. `Epepcoil.dat` ("from Lupas A, van Dyke M & Stock J; Science 252:1162-4 (1991)") equals `old.mat`.
2. Scores all seven registers of every window; distributions 1.63 / 0.24 and 0.77 / 0.20, ratio 30, for every window length.
3. Manual example GCN4_YEAST: score 1.910, residues 233-281, `Max_coil_pos: 249`.

### Lupas A, Van Dyke M, Stock J (1991), Science 252:1162-1164

**Accessed:** full text not reachable; quoted in web-search results (2026-06-14 and 2026-06-16)
**Authority rank:** 1

"Because a window can be assigned seven different heptad repeat frames and a residue can occupy 28 positions in the gliding window, there are 196 preliminary scores for each residue, with the highest score being selected for each residue."

Lupas (1996), Methods Enzymol 266:513-525, was not reachable either; it is cited by the CoilScan+ manual (search result only).

---

## Cross-check (2026-12-23)

`tools/review/oracles/B14/coiled_coil_ncoils_oracle.py` is an independent Python port that reads the installed data files.

| Comparison | Data | Result |
|---|---|---|
| Port = `ncoils` binary | 43 sequences, 17757 residues, 12 settings | Probabilities equal to the 3 printed decimals; scores and letters too, except windows of only Trp and Pro, where the binary's `float` underflows |
| Port, all registers, MTK 28 = `pepcoil` binary | 88 coiled and non-coiled stretches (the last stretch of a protein is left out: pepcoil reads past the end) | 88 / 88 equal maximum scores (3 decimals) |
| C# = port | 24 sequences × 24 settings, 143376 residues | Largest difference 1.3e-15 (score), 1.7e-15 (P); letters differ only for ties in poly-Pro / poly-Trp with all registers |

### Register rule and the published distributions

Mean residue score of 60 E. coli proteins with known structure, no coiled-coil or transmembrane annotation (UniProt):

| Setting | Published globular mean | Window starts at a | All registers |
|---|---|---|---|
| MTIDK 14 | 0.95 | 0.920 | 1.039 |
| MTIDK 21 | 0.86 | 0.856 | 0.935 |
| MTIDK 28 | 0.80 | 0.812 | 0.870 |
| MTIDK 14 weighted | 1.04 | 1.002 | 1.141 |
| MTIDK 21 weighted | 0.92 | 0.927 | 1.017 |
| MTIDK 28 weighted | 0.86 | 0.875 | 0.940 |
| MTK 14 | 0.94 | 0.906 | 1.031 |
| MTK 21 | 0.83 | 0.836 | 0.921 |
| MTK 28 | 0.77 | 0.791 | 0.851 |
| MTK 14 weighted | 1.00 | 0.987 | 1.135 |
| MTK 21 weighted | 0.86 | 0.904 | 1.001 |
| MTK 28 weighted | 0.79 | 0.849 | 0.918 |

The distributions fit the ncoils rule better in all 12 settings, so it is the default.

---

## Assumptions

None. The default window (28) is the one of the paper and of pepcoil; ncoils itself defaults to 21.

---

## References

1. Lupas A, Van Dyke M, Stock J. 1991. Predicting coiled coils from protein sequences. Science 252(5009):1162–1164. https://doi.org/10.1126/science.252.5009.1162
2. Lupas A. 1996. Prediction and analysis of coiled-coil structures. Methods Enzymol 266:513–525.
3. Russell RB, Lupas AN. ncoils, 2002 release.
4. Rice P, Longden I, Bleasby A. 2000. EMBOSS: the European Molecular Biology Open Software Suite. Trends Genet 16(6):276–277.

---

## Change History

- **2026-06-14**: Initial documentation (a/d occupancy heuristic; the COILS matrix was recorded as not retrievable).
- **2026-12-23**: Matrices and distributions obtained from ncoils and EMBOSS; heuristic replaced by COILS.
