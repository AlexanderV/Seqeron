# fLPS tables (tables.h)

`tables.h` is a byte-identical copy of `src/tables.h` of the fLPS package (Harrison PM (2017) "fLPS: Fast discovery of compositional biases
for the protein universe", BMC Bioinformatics 18:476, doi:10.1186/s12859-017-1906-3; https://github.com/pmharrison/flps, `fLPS.tar.gz`,
retrieved 2026-12-30 from `codeload.github.com/pmharrison/flps/tar.gz/refs/heads/master`). SHA-256
`24c60acdaea0c635fa9d3b84e5a80ad5e12710fdee99d7fd88b79693757ae040`.

It holds three arrays that the algorithm reads as data: `logfactorial[0..20000]` (log10 n!, six significant digits, which fLPS uses for every
binomial P-value), `default_threshold_table[1001][21]` (minimum residue count per window size and residue for the "domains" background) and
`equal_threshold_table[1001][21]` (the same for the equal 0.05 background). The threshold tables are NOT reproducible from
`calculate_threshold_table` and the printed composition (474 and 168 cells differ by one), so the file is embedded as it is.

Licence: 3-clause BSD, Copyright 2017 Paul Martin Harrison (`LICENSE.txt` in this folder, shipped in the package under
`third-party/Flps/`). The notice must be retained in redistributions; the name of the copyright holder must not be used to endorse derived
products.
