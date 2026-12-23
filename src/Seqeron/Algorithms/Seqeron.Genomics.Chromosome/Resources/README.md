# Bundled satellite reference consensus sequences

| File | Content | Loader |
|------|---------|--------|
| `AlphaSatelliteFamilyReference.fasta` | 37 family-resolved monomers: 23 derived from T2T-CHM13v2.0 (CC0), 14 published by Altemose et al. 2022 (CC BY 4.0) (default reference) | `LoadSuprachromosomalFamilyReference()` |
| `AlphaSatelliteReference.fasta` | 3 Dfam monomers, A/B type only | `LoadBundledAlphaSatelliteReference()` |
| `SatelliteReference.fasta` | 35 Dfam consensus sequences of the other human satellites, and three satellites from their unit | used by `FindHeterochromatinRegions` |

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

# AlphaSatelliteFamilyReference.fasta

| Monomers | Family | Box type | Origin (`acc`) |
|----------|--------|----------|----------------|
| J1, J2 | SF1 | A, B | T2T-CHM13v2.0 |
| D2, D1 | SF2 | A, B | T2T-CHM13v2.0 |
| W1, W2, W3, W4, W5 | SF3 | B, B, B, A, A | T2T-CHM13v2.0 |
| M1 / Ga | SF4 | A | T2T-CHM13v2.0 / Altemose 2022 |
| R2, R1 | SF5 | A, B | T2T-CHM13v2.0 |
| SF01-1 .. SF01-4 | SF01 | by CENP-B box | T2T-CHM13v2.0 |
| SF02-1 .. SF02-7 | SF02 | by CENP-B box | T2T-CHM13v2.0 |
| Ha, Ka, Oa + Na, Ca, Ba, Ja, Aa, Ia, La, Fa, Ea, Qa | SF6, SF7, SF8, SF9, SF10, SF11, SF12, SF13, SF14, SF15, SF16, SF17 | A | Altemose 2022 |

## Derivation

`tools/review/oracles/B19/derive_sf_consensus.py` reproduces the file byte for byte.

Monomers from T2T-CHM13v2.0:

1. Take slices of at most 20 kb of CHM13v2.0 (UCSC `hs1`) inside arrays whose family is given by the T2T centromere/satellite
   annotation (censat v2.1; array names such as `hor_7_2(S1C7H1L)`: SF1, `hor_6_1(S01C6H1L)`: SF01); the regions are listed
   in the script.
2. Cut them into monomers (string decomposition, Dvorkina et al. 2020, doi:10.1093/bioinformatics/btaa454) and put them on
   one strand.
3. Cluster the monomers of each family into its number of classes (SF1, SF2, SF5: 2; SF3: 5; SF4: 1; SF01: 4, J3-J6; SF02: 7,
   D3-D9) and take the majority consensus of each cluster. SF01 and SF02 arrays also hold monomers of the parental SF5
   classes, so there the SF1, SF2, SF4 and SF5 classes are fixed centres of the clustering.
4. Name the classes by the published definitions (McNulty & Sullivan 2018, PMC6121732): the class with the CENP-B box is
   B-type; W1-W5 follow the order B B B A A along the array. The SF01 and SF02 clusters are only numbered: which of J3-J6 or
   D3-D9 each one is, is not claimed.

Older layers (Ga, Ha-Qa): the class consensus monomers of the alignment behind fig. S22 of Altemose N. et al. (2022),
"Complete genomic and epigenetic maps of human centromeres", *Science* 376:eabl4178 (PMC9233505); file `S22_tree.mas` of
Uralsky L. et al., "Phylogenetic trees and supp. alignments for Altemose et al. 2021, T2T Consortium", figshare,
doi:10.6084/m9.figshare.19299857. **Changes made:** gaps removed; the alignment starts in the middle of the monomer, so the two
halves were exchanged to start at the same base as the other monomers. SF8 is an Oa·Na dimer: there the second half of one class
is followed by the first half of the other. La has five undetermined bases (N), as published. Class to family: Logsdon et al. 2024
(PMC11062924), Methods.

## Validation

- Arrays (censat v2.1): all 151 tested HOR and divergent-HOR slices (up to 20 kb) named SF1-SF6, SF01 or SF02 get a family of
  their name; 119 of these regions were not used in the derivation.
- Older layers are only called `mon` in the annotation. Compared with the HumAS-HMMER profiles (`AS-SFs-hmmer3.0.290621.hmm`, used
  only as an oracle, not bundled because it has no licence): 14588 of 15866 monomers (91.9 %) and 275 of 280 slices of `mon`
  regions get the same family. The other five slices are mixtures of two neighbouring families.
- Layer order on chromosomes 8, 17 and X against Shepelev et al. 2009 (*PLoS Genet* 5:e1000641, fig. 2, table S1; hg18):
  blue = SF5, yellow = SF4, yellow-striped (V1) = SF6, olive-green (H1·H2 dimer) = SF8, red (H3) = SF9, SF10 and SF11,
  grey (H4) = SF12 and SF13, in the published order on both arms. (Table S1 gives the 8q region as 49958055-50575536; the
  layers are at 46958055-47575536.)
- SF14, SF15 and SF17 were not found in the CHM13v2.0 regions tested (at least one slice of every `mon` region of 3 kb or more), SF16 in one array (chr7:65600065): their monomers rest on
  the published consensus.
- 7580 blocks of other centromeric sequence (HSat1-3, beta/gamma satellite, transition regions) and random DNA are at
  most 62.8 % identical to the closest monomer; the acceptance threshold is 65 %.

## Licence

- T2T-CHM13 assembly and annotation: CC0 1.0 (README of github.com/marbl/CHM13).
- Ga, Ha, Ka, Oa, Na, Ca, Ba, Ja, Aa, Ia, La, Fa, Ea, Qa: CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/), licence as
  registered in the DataCite record of doi:10.6084/m9.figshare.19299857; attribution and changes as given above.

## Limits

- SF18 (classes Pa and Ta) has no monomer: the alignment above does not contain them, the only published form is the unlicensed
  profile file, and no region of the CC0 annotation is labelled SF18.
- Neighbouring layers differ by few bases (SF7 and the Na class of SF8, SF9-SF11, SF12 and SF13): single monomers are less certain
  than arrays.

# SatelliteReference.fasta

Consensus sequences of human satellites, one line each, with the class that `FindHeterochromatinRegions` reports. Copied verbatim from the
`consensus_sequence` field of the Dfam REST API (`https://dfam.org/api/families/<acc>`) on 2026-12-23; Dfam is CC0 (see above;
also stated in the release notes of Dfam 4.0).

Not from Dfam:

- `CATTCn`: 34 copies of CATTC, the unit of satellite 3 (Altemose et al. 2014, doi:10.1371/journal.pcbi.1003628).
- `CCAAGCCAGn`: 19 copies of CCAAGCCAG, the unit of four arrays on chromosome 2 in the T2T-CHM13v2.0 annotation (censat v2.1, CC0).
- `DYZ19`: the 125-bp unit of the array chrY:20961331-21226263 of T2T-CHM13v2.0 (CC0), consensus by Tandem Repeats Finder 4.09.1.

The records DF000289987 to DF000290022 (`SATR1v`, `SST1v`, `TIFr`, `erinome`, `Walusat`, `kalyke`, `teucer*`, `COMP-subunit*`) are families that
Hoyt et al. 2022 (doi:10.1126/science.abk3112) found in CHM13. They fit CHM13 better than another genome.

Left out: HSAT5v1 and HSAT5v2 (10.6 kb together) and the composite units MER5A1r (16.3 kb) and DNM1r (4.7 kb), because the running time grows with the
reference length and each occurs in about 0.1 Mb of the genome or less; ajax (49 bp), because it has one array of 22 kb and matches of 65-70 %
identity on all chromosomes.

Classes: SAR = satellite 1A and HSATI = satellite 1B as in Altemose et al. 2022. HSAT6 is given to satellite 1B, because on CHM13v2.0 it covers the
AT-rich part of the annotated satellite 1B units. Validation: `docs/algorithms/Chromosome_Analysis/Heterochromatin_Regions.md`.
