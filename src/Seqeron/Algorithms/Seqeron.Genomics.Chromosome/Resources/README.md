# Bundled alpha-satellite reference consensus monomers

| File | Content | Loader |
|------|---------|--------|
| `AlphaSatelliteFamilyReference.fasta` | 13 family-resolved monomers derived from T2T-CHM13v2.0 (default reference) | `LoadSuprachromosomalFamilyReference()` |
| `AlphaSatelliteReference.fasta` | 3 Dfam monomers, A/B type only | `LoadBundledAlphaSatelliteReference()` |

# AlphaSatelliteReference.fasta (Dfam)

Three CC0 (public-domain) human alpha-satellite consensus monomers from the Dfam database. They resolve
alpha-satellite-or-not and A-type vs B-type, not the suprachromosomal family.

| Record | Dfam acc | LENG | Box type | Title (Dfam) |
|--------|----------|------|----------|--------------|
| `ALR`  | DF000000029 | 171 | A | Human alpha satellite DNA |
| `ALRa` | DF000000014 | 172 | A | Human alpha satellite DNA variant a |
| `ALRb` | DF000000015 | 169 | B | Human alpha satellite DNA variant b |

The **A/B box** typing of these three consensus monomers is sequence-derived and verifiable:
`ALRb` carries the 17-bp CENP-B box `YTTCGTTGGAARCGGGA` (Masumoto et al. 1989, *J Cell Biol*
109:1963) at consensus position 126 → **B-type**; `ALR` and `ALRa` lack it → **A-type**. Per
McNulty & Sullivan (2018, *Chromosome Res*; PMC6121732): "A-type monomers include J1, D2, W4,
W5, M1, and R2 monomers, while B-type consist of J2, D1, W1–W3, and R1 monomers. B-type
monomers contain CENP-B boxes; A-type contain pJα binding sites."

## Provenance

- Retrieved 2026-06-25 via the Dfam REST API, e.g.
  `https://www.dfam.org/api/families/DF000000029` (JSON `consensus_sequence` field), copied
  verbatim into FASTA, no base edits. The other two records are `DF000000014` (ALRa) and
  `DF000000015` (ALRb).
- Dfam classification of all three: `root; Tandem_Repeat; Satellite; Centromeric`.

## Licence — CC0 (public domain)

Dfam is released under the Creative Commons Zero ("CC0") public-domain dedication
(Storer et al. 2021, *Mobile DNA* 12:2, "The Dfam community resource …"; dfam.org). CC0 places
the data in the public domain, so it is freely redistributable; these consensus strings are
embedded as-is.

Limit: the three consensus monomers type SF1 monomers correctly, but the B-type monomers of SF2 and SF3 arrays
(D1, W1-W3) are closer to ALR/ALRa and come out as A.

# AlphaSatelliteFamilyReference.fasta (T2T-CHM13v2.0)

| Monomers | Family | Box type |
|----------|--------|----------|
| J1, J2 | SF1 | A, B |
| D2, D1 | SF2 | A, B |
| W1, W2, W3, W4, W5 | SF3 | B, B, B, A, A |
| M1 | SF4 | A |
| R2, R1 | SF5 | A, B |
| SF6 | SF6 | A |

## Derivation

`tools/review/oracles/B19/derive_sf_consensus.py` (reproduces the file byte for byte):

1. Take 20-kb slices of CHM13v2.0 (UCSC `hs1`) inside live HOR arrays whose family is given by the T2T centromere/satellite
   annotation (array names such as `hor_7_2(S1C7H1L)`: SF1); the regions are listed in the script.
2. Cut them into monomers (string decomposition, Dvorkina et al. 2020, doi:10.1093/bioinformatics/btaa454) and put them on
   one strand.
3. Cluster the monomers of each family into its number of classes (SF1, SF2, SF5: 2; SF3: 5; SF4, SF6: 1) and take
   the majority consensus of each cluster.
4. Name the classes by the published definitions (McNulty & Sullivan 2018, PMC6121732): the class with the CENP-B box is
   B-type; W1-W5 follow the order B B B A A along the array.

## Validation

- Names agree with an independent profile set (HumAS-HMMER `AS-SFs-hmmer3.0.290621.hmm`, used only as an oracle, not
  bundled because it has no licence): `sf_hmm_oracle.py`.
- CHM13v2.0 HOR arrays of a single family SF1-SF6, including arrays not used in the derivation, get their annotated family.
- 7611 blocks of other centromeric sequence (HSat1-3, beta/gamma satellite, transition regions) and random DNA are at
  most 62.3 % identical to the closest monomer; the acceptance threshold is 65 %.

## Licence

The T2T-CHM13 assembly data are CC0 1.0 (README of github.com/marbl/CHM13).

## Limits

- The archaic families SF01/SF02 (between SF5 and SF1/SF2) have no class of their own.
- SF7 and older monomeric layers are not separated from SF6: there is no redistributable labelled source of their
  consensus monomers.
