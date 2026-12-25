# Bundled Pfam profile HMMs (PROTMOTIF-HMM-001)

These three files are HMMER3/f ASCII profile-HMM files for protein domains that have **no
deterministic PROSITE pattern** (they are trained profile HMMs). They are consumed by the
`Plan7ProfileHmm` engine (`ProteinMotifFinder.FindDomainsByHmm`).

| File | Pfam acc | Name | LENG (match states) |
|------|----------|------|---------------------|
| `PF00018_SH3_1.hmm` | PF00018.35 | SH3_1 (SH3 domain) | 48 |
| `PF00595_PDZ.hmm`   | PF00595.30 | PDZ (PDZ domain)   | 81 |
| `PF00400_WD40.hmm`  | PF00400.39 | WD40 (WD domain, G-beta repeat) | 39 |

## Provenance

- Retrieved 2026-06-25 via the EMBL-EBI InterPro web API, e.g.
  `https://www.ebi.ac.uk/interpro/wwwapi/entry/pfam/PF00018/?annotation=hmm`
  (gzip of the HMMER3/f ASCII profile; decompressed verbatim, no edits).
- Checked 2026-12-23 against the same API: PF00018.35 and PF00595.30 are still current (the served files differ only in
  the DATE and SM lines); PF00400 is now served as version .40, the bundled .39 is the previous release.
- Built by the Pfam Consortium with HMMER `hmmbuild` (HMMER 3.3, Nov 2019 format).

## Licence — CC0 (public domain)

Pfam is freely available under the Creative Commons Zero ("CC0") licence
(InterPro/Pfam documentation: https://interpro-documentation.readthedocs.io/en/latest/pfam.html).
CC0 places the data in the public domain, so it is freely redistributable; these files are
therefore embedded as-is.

# Turner 1999 energy parameters (RNA-STRUCT-001)

`ViennaRNA/rna_turner1999.par` is the unchanged file of the ViennaRNA Package, loaded by `RnaEnergyParameters.Turner1999`.
**It is under the ViennaRNA licence, not MIT**: authors, citation, origin, checksum and conditions are in
[`ViennaRNA/NOTICE.md`](ViennaRNA/NOTICE.md), [`ViennaRNA/COPYING`](ViennaRNA/COPYING) and
[`ViennaRNA/AUTHORS`](ViennaRNA/AUTHORS).
