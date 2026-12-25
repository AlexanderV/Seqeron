# Third-party file: `rna_turner1999.par` (ViennaRNA Package)

**This directory is NOT covered by Seqeron's MIT licence.** It is part of the ViennaRNA Package and stays under the
ViennaRNA licence in [`COPYING`](COPYING) (copied unchanged).

- **File:** `rna_turner1999.par`, unchanged, `misc/rna_turner1999.par` of ViennaRNA 2.7.0
  (<https://github.com/ViennaRNA/ViennaRNA>, commit `219394580aec203a9d6f0d5450021e22642d5a83`), 251143 bytes,
  SHA-256 `c01de01f5eed471cadbbf615183b8ffb71dcaa85bae69e87fa3549febd267033`.
- **Authors:** the ViennaRNA Package authors listed in [`AUTHORS`](AUTHORS) (Ivo Hofacker, Peter Stadler, Walter Fontana,
  Stefan Wuchty, Stephan Bernhart, Ulli Mueckstein, Ronny Lorenz and co-authors), Institute for Theoretical Chemistry of
  the University of Vienna (<https://www.tbi.univie.ac.at/RNA/>).
- **Energy parameters:** Mathews DH, Sabina J, Zuker M, Turner DH (1999) J Mol Biol 288:911-940, doi:10.1006/jmbi.1999.2700.
- **Please cite:** Lorenz R, Bernhart SH, Höner zu Siederdissen C, Tafer H, Flamm C, Stadler PF, Hofacker IL (2011)
  "ViennaRNA Package 2.0", Algorithms Mol Biol 6:26, doi:10.1186/1748-7188-6-26; Hofacker IL, Fontana W, Stadler PF,
  Bonhoeffer LS, Tacker M, Schuster P (1994) "Fast folding and comparison of RNA secondary structures",
  Monatsh Chem 125:167-188.
- **Licence conditions to note:** use and modification are permitted for research, educational and commercial purposes if
  the package and derived works are not redistributed for any fee other than media costs and proper credit is given; for
  inclusion in a commercial product contact the authors.
- **Removal:** delete this directory, the `ViennaRNA` items of the `.csproj`, `RnaEnergyParameters.Turner1999`, the
  `turner1999` value of the MCP `model` argument and their tests; `ParseViennaRnaParameterFile` keeps working with a
  caller-supplied file.
