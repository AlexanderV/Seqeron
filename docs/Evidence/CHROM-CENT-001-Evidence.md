# CHROM-CENT-001 Evidence: Centromere Analysis

## Test Unit
- **ID:** CHROM-CENT-001
- **Area:** Chromosome
- **Canonical Method:** `ChromosomeAnalyzer.AnalyzeCentromere(...)`

## Sources Consulted

### Primary Sources

1. **Wikipedia - Centromere**
   - URL: https://en.wikipedia.org/wiki/Centromere
   - Retrieved: 2026-01-31 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
   - Key information:
     - Centromere links sister chromatids during cell division
     - Creates short arm (p) and long arm (q)
     - Position classifications: Metacentric, Submetacentric, Subtelocentric, Acrocentric, Telocentric
     - Regional centromeres contain large arrays of repetitive DNA (alpha-satellite)
     - Human centromeric repeat unit is called α-satellite (alphoid); the ~171 bp monomer length is NOT stated on this page — it rests on PMC6121732 (Willard 1985; Waye & Willard 1987), see below
     - "Telocentric chromosomes... are not present in humans but can form through cellular chromosomal errors"

2. **Wikipedia - Karyotype**
   - URL: https://en.wikipedia.org/wiki/Karyotype
   - Retrieved: 2026-01-31 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
   - Key information:
     - Human chromosome groups based on centromere position
     - Group A (1-3): Large, metacentric or submetacentric
     - Group D (13-15): Medium-sized, acrocentric
     - Group G (21-22, Y): Very small, acrocentric

3. **Wikipedia - Chromosome**
   - URL: https://en.wikipedia.org/wiki/Chromosome
   - Retrieved: 2026-01-31
   - Key information:
     - Centromere region has constitutive heterochromatin with repetitive sequences
     - p arm (short) named from French "petit"
     - q arm (long) follows p in Latin alphabet

### Levan (1964) Classification — Arm Ratio Thresholds

Source: Levan A, Fredga K, Sandberg AA (1964). "Nomenclature for centromeric position on chromosomes". Hereditas. 52(2):201-220.

As cited on Wikipedia (Centromere article), the classification uses the arm ratio q/p (long arm / short arm):

| Centromere Position    | Arms length ratio (q/p) | Sign | Classification   |
|------------------------|-------------------------|------|------------------|
| Medial sensu stricto   | 1.0 – 1.6              | M    | Metacentric      |
| Medial region          | 1.7                     | m    | Metacentric      |
| Submedial              | 3.0                     | sm   | Submetacentric   |
| Subterminal            | 3.1 – 6.9              | st   | Subtelocentric   |
| Terminal region        | 7.0                     | t    | Acrocentric      |
| Terminal sensu stricto | ∞                       | T    | Telocentric      |

Implementation boundaries (derived from Levan table):
- ratio ≤ 1.7 → Metacentric (M + m)
- ratio (1.7, 3.0] → Submetacentric (sm)
- ratio (3.0, 7.0) → Subtelocentric (st)
- ratio ≥ 7.0 → Acrocentric (t)
- p = 0 → Telocentric (T)

**Boundary values:** 1.7 → Metacentric, 3.0 → Submetacentric, 7.0 → Acrocentric (per Levan table entries).

### Human Chromosome Centromere Positions (from Wikipedia)

| Chromosome | Centromere Position (Mb) | Type |
|------------|-------------------------|------|
| 1          | 125.0                   | Metacentric |
| 2          | 93.3                    | Submetacentric |
| 3          | 91.0                    | Metacentric |
| 13         | 17.9                    | Acrocentric |
| 21         | 13.2                    | Acrocentric |
| Y          | 12.5                    | Acrocentric |

Note: Practical human karyotype classifications are based on cytogenetic (microscopic) observation, not genomic coordinate ratios. The Levan thresholds applied to sequence-derived positions may yield slightly different classifications for borderline chromosomes.

### Alpha-Satellite DNA (from Wikipedia)

- Primary centromeric repeat in humans
- ~171 bp monomer repeat
- Forms higher-order repeat arrays
- Associated with heterochromatin

## Testing Methodology

Based on the literature:

1. **Arm-ratio-based classification test**: Verify classification thresholds match Levan (1964) nomenclature using arm ratio (q/p)
2. **Alpha-satellite detection**: Verify recognition of repetitive patterns characteristic of centromeric regions
3. **Boundary conditions**: Empty, short, and edge-case sequences
4. **Invariants**:
   - Start ≤ End when centromere found
   - Length = End - Start
   - Type is one of: Metacentric, Submetacentric, Subtelocentric, Acrocentric, Telocentric, Unknown

## Implementation Notes

Until 2026-12 `AnalyzeCentromere` scored windows by 15-mer repeat density and GC uniformity, a heuristic without a source.
The current method and its evidence are in "Review 2026-12: CHROM-CENT-001 localisation" at the end of this file.

## Alpha-Satellite-Specific Detection (added 2026-06-24)

(State of 2026-06; superseded for `AnalyzeCentromere` by the 2026-12 review below.)
`AnalyzeCentromere` is a **generic tandem-repeat-density** heuristic — its `AlphaSatelliteContent`
is a repeat score, not an alpha-satellite-specific measurement. The methods
`DetectAlphaSatellite` and `FindCenpBBoxes` add **alpha-satellite-specific** detection based on
the two defining molecular signatures of human alphoid DNA, sourced below. Defaults of
`AnalyzeCentromere` and the meaning of `AlphaSatelliteContent` are unchanged (additive).

### Sources actually retrieved this session (2026-06-24)

1. **McNulty SM, Sullivan BA (2018). "Alpha satellite DNA biology: finding function in the recesses of
   the genome." Chromosome Res 26:115-138.** — retrieved via PMC.
   - URL fetched: https://pmc.ncbi.nlm.nih.gov/articles/PMC6121732/
   - Verbatim: *"Alpha satellite DNA is composed of fundamental 171bp monomeric repeat units."*
   - Verbatim: the CENP-B box is *"a 17-bp sequence motif (5'-T/CTCGTTGGAAA/GCGGGA-3')"*; *"the CENP-B
     box is present in only a subset of alpha satellite monomers"* (e.g. D7Z1 has an alternating /
     every-other-monomer pattern; pentameric arrays irregular).
   - Verbatim: *"The individual monomers within a HOR unit have 50–70% identity …"*; monomers *"differ
     in sequence by 10–40%."*

2. **Masumoto H, Masukata H, Muro Y, Nozaki N, Okazaki T (1989). "A human centromere antigen
   (CENP-B) interacts with a short specific sequence in alphoid DNA, a human centromeric satellite."
   J Cell Biol 109(4):1963-1973.** — the primary CENP-B box source; canonical 17-bp consensus
   confirmed via the secondary retrieval below.
   - DOI/stable: https://doi.org/10.1083/jcb.109.4.1963 ; PubMed record retrieved at
     https://pubmed.ncbi.nlm.nih.gov/1730770/ (Masumoto 1992 follow-up; confirms "the 17-bp sequence,
     designated previously as CENP-B box").

3. **Centromere-formation / CENP-B-box review (PMC4843215, "CENP-B box … occurs in a New World
   monkey").** — retrieved via PMC; used to confirm the exact canonical 17-bp consensus string.
   - URL fetched: https://pmc.ncbi.nlm.nih.gov/articles/PMC4843215/
   - Verbatim canonical consensus (from Masumoto et al. 1989): **`YTTCGTTGGAARCGGGA`** (Y = C/T, R = A/G);
     broader/looser definition `NTTCGNNNNANNCGGGN` retains the TTCG and CGGG core recognition elements.

4. **Willard HF (1985); Waye JS, Willard HF (1987)** — original definition of the 171-bp alpha-satellite
   monomer and higher-order repeat (HOR) organization; referenced and quoted via PMC6121732 (source 1)
   and a literature search (Nature JHG; Genome Research 26:1301). Monomers are 50–70% identical and
   arranged into HOR units that are tandemly amplified.

### Derived detection parameters (all source-backed)

| Parameter | Value | Source |
|-----------|-------|--------|
| Alpha-satellite monomer length / tandem period | 171 bp | PMC6121732 (Willard 1985; Waye & Willard 1987) |
| Period search tolerance (±) | 5 bp | Indel/divergence allowance around the 171-bp period (monomers diverge 10–40%) |
| Min periodicity (base-level self-similarity) to call a tandem array | 0.50 | Lower bound of the 50–70% intra-array monomer identity (PMC6121732) |
| Min AT content (AT-richness signature) | > 0.50 | Alpha satellite described as "AT-rich 171-bp alphoid monomer" (PMC6121732); 0.5 = balance point |
| CENP-B box length | 17 bp | Masumoto et al. 1989 |
| CENP-B box consensus | `YTTCGTTGGAARCGGGA` (Y=C/T, R=A/G) | Masumoto et al. 1989 (PMC4843215, PMC6121732) |

(State of 2026-06; since 2026-12 monomers are recognised by homology to bundled consensus sequences, and `AlphaSatelliteConsensus` is
the 171-bp sequence X07685.1.)
**No consensus monomer sequence is embedded in the implementation.** Detection uses tandem-period
self-similarity + AT-richness + CENP-B box (IUPAC) matching, so no alphoid monomer string is invented.
The 62-bp `AlphaSatelliteConsensus` constant predates this work and remains unused by the new methods.

### Residual (out of scope, before the 2026-06-24 HOR fix; since resolved)
Higher-order repeat (HOR) structure — the organization of monomers into HOR units and the
suprachromosomal family classification — was not modelled. `DetectAlphaSatellite` detects the
monomer-level tandem + AT + CENP-B signal, not the HOR hierarchy.

## Higher-Order Repeat (HOR) Structure Detection (added 2026-06-24)

`DetectHigherOrderRepeat` adds **opt-in, additive** detection of the HOR organisation of an
alpha-satellite array. `AnalyzeCentromere`, `DetectAlphaSatellite`, `FindCenpBBoxes`, and the Levan
classification are unchanged.

### Sources actually retrieved this session (2026-06-24)

1. **McNulty SM, Sullivan BA (2018). "Alpha satellite DNA biology: finding function in the recesses
   of the genome." Chromosome Res 26:115-138.** — retrieved via PMC.
   - URL fetched: https://pmc.ncbi.nlm.nih.gov/articles/PMC6121732/
   - Verbatim: *"A defined number of individual monomers (black arrows) that are 50–70% identical in
     sequence are arranged tandemly to form a HOR unit."*
   - Verbatim: *"The individual monomers within a HOR unit have 50–70% identity and can be
     distinguished such that HOR unit length is determined by where the next monomer shows nearly
     total sequence identity to the first monomer in the HOR."*  (← the HOR-period definition)
   - Verbatim: *"… the HORs are repeated hundreds to thousands of times to create homogenous arrays in
     which HOR within a given array are 97–100% identical."*
   - Verbatim: *"HORs within a chromosome-specific array differ in sequence by only a few percent,
     however, HORs between non-homologous chromosomes are only 50–70% identical."*
   - Verbatim: *"Alpha satellite monomers differ in sequence by 10–40% …"*

2. **Rosandić M, Paar V, et al. (2024). "Novel Concept of Alpha Satellite Cascading Higher-Order
   Repeats (HORs) … in … T2T-CHM13 … Chromosome 15." (Int J Mol Sci / MDPI).** — retrieved via PMC.
   - URL fetched: https://pmc.ncbi.nlm.nih.gov/articles/PMC11050224/
   - Verbatim: *"sequences of n monomers, collectively known as nmer HORs."*
   - Verbatim: *"HOR copies are further organized in tandem, with minimal divergence between HOR
     copies, typically less than 5%."*
   - Verbatim: *"The degree of divergence between any two monomers within each HOR copy is significant,
     ranging from approximately 20% to 40%. … Monomers exhibiting less than 5% divergence are
     classified as the same monomer type."*

3. **Alkan C, et al. (2007). "Genome-wide characterization of centromeric satellites …" / ColorHOR
   (Paar et al. 2005, Bioinformatics 21(7):846).** — retrieved via Oxford Academic.
   - URL fetched: https://academic.oup.com/bioinformatics/article/21/7/846/268781
   - Verbatim: *"HORs exhibit mutual sequence divergence of <5%"*; *"Independent, ∼171 bp monomers of
     alpha satellite DNA generally exhibit substantial intermonomeric sequence divergence (20–40%)."*
   - Worked example (chr1 1866-bp 11-mer HOR): segmented into 11 monomers of lengths
     168,171,171,171,171,171,170,167,169,167,170 bp with **1.8%** divergence between HOR copies.

### Derived HOR-detection parameters (all source-backed)

| Parameter | Value | Source |
|-----------|-------|--------|
| Monomer length used to split the array | 171 bp | PMC6121732 (Willard 1985); Alkan 2007 worked example (167–171 bp monomers) |
| Inter-HOR (copy-to-copy) min identity to accept a HOR period | ≥ 95% (i.e. < 5% divergence) | PMC11050224 ("< 5%"); Alkan 2007 ("<5%"); PMC6121732 ("97–100% identical") |
| Intra-HOR monomer identity (distinct monomers within a unit) | 50–70% (10–40% divergence) | PMC6121732; PMC11050224 (20–40% divergence) |
| HOR period definition | smallest k with the next k-shifted monomer near-identical to the first | PMC6121732 ("HOR unit length is determined by where the next monomer shows nearly total sequence identity to the first monomer") |
| HOR-period consistency fraction across the array | 0.90 | Arrays are "homogenous" / "repeated hundreds to thousands of times" (PMC6121732) — periodicity must hold across (essentially) the whole array, not at one pair |

### Method (reuses the library aligner — no external trained data)
Split the array into consecutive 171-bp monomers; compute monomer-vs-monomer percent identity with
`SequenceAligner.GlobalAlign` + `SequenceAligner.CalculateStatistics` (Needleman-Wunsch + EMBOSS-style
identity); the HOR period is the **smallest** block size k (≥1) for which monomers k apart are ≥95%
identical across ≥90% of the array. Period 1 = homogeneous single-monomer (1-mer) array, **not** a
multi-monomer HOR. Report period (monomers/unit), unit length (k×171 bp), copy number
(⌊monomers/k⌋), and mean inter-HOR vs intra-HOR identity. No consensus monomer or family library is
embedded.

### Residual after this fix (honest, data-blocked)
(State of 2026-06; since resolved, see the reviews of 2026-12 below.)
**Suprachromosomal-family / specific α-satellite family (J1/J2/W/…) assignment** is still out of scope:
naming the family a HOR belongs to requires curated reference HOR libraries (chromosome-specific
consensus HORs), which are external trained/curated data the library does not embed. The HOR
*structure* (period, copy number, inter-/intra-HOR identity) is now detected; the *family label* is not.

## Suprachromosomal-Family (SF) Assignment (added 2026-06-25 — bundled CC0 reference)

`AssignSuprachromosomalFamily` adds **opt-in, additive** suprachromosomal-family assignment for a
detected alpha-satellite monomer/HOR, backed by a **bundled CC0 reference**. `AnalyzeCentromere`,
`DetectAlphaSatellite`, `FindCenpBBoxes`, `DetectHigherOrderRepeat`, and the Levan classification
are byte-unchanged.

### Sources actually retrieved this session (2026-06-25)

1. **McNulty SM, Sullivan BA (2018). "Alpha satellite DNA biology …" Chromosome Res; PMC6121732.** —
   page fetched 2026-06-25 (search query "alpha satellite suprachromosomal family SF1 SF2 monomer
   classes J1 J2"; page read).
   - SF taxonomy / periodicity: **SF1** dimeric (J1·J2), **SF2** dimeric (D1·D2), **SF3** pentameric
     (W1–W5), **SF4** monomeric (M1), **SF5** irregular (R1·R2).
   - Verbatim A/B-type assignment: *"A-type monomers include J1, D2, W4, W5, M1, and R2 monomers,
     while B-type consist of J2, D1, W1–W3, and R1 monomers. B-type monomers contain CENP-B boxes;
     A-type contain pJα binding sites."*
   - Chromosome distribution: SF1 → HSA1,3,5,6,7,10,12,16,19; SF2 → HSA2,4,8,9,13,14,15,18,20,21,22;
     SF3 → HSA1,11,17,X; SF4 → HSA13,14,15,21,22,Y; SF5 → HSA5,7,15,19.
   - *"W1–W5 were initially described as A–E monomers."*

2. **Shepelev VA, Uralsky LI, Alexandrov AA, Yurov YB, Rogaev EI, Alexandrov IA (2009). PLOS
   Genetics 5(9):e1000641.** — page fetched 2026-06-25.
   - Foundational SF classification; SF4 = single M1 class with no higher-order periodicity; SF5 =
     R1·R2 alternating irregularly. *"R1 represents the first appearance of novel class B monomers,
     which bind CENP-B protein."*  Licence: **CC BY 4.0**.

3. **Dfam alpha-satellite consensus monomers (bundled, CC0).** — REST API JSON fetched 2026-06-25:
   `https://www.dfam.org/api/families/DF000000029` (ALR), `…/DF000000014` (ALRa), `…/DF000000015`
   (ALRb). Consensus strings copied verbatim into `Resources/AlphaSatelliteReference.fasta`.
   - **ALR** (DF000000029, 171 bp), **ALRa** (DF000000014, 172 bp): no CENP-B box → **A-type**.
   - **ALRb** (DF000000015, 169 bp): contains the 17-bp CENP-B box `YTTCGTTGGAARCGGGA` (substring
     `CTTCGTTGGAAACGGGA`) at consensus position 126 → **B-type** (verified this session by matching
     the IUPAC CENP-B consensus against each Dfam string: ALRb hit at 126; ALR/ALRa no hit).
   - All three classified `root; Tandem_Repeat; Satellite; Centromeric`. Licence: **CC0** (Storer et
     al. 2021, *Mobile DNA* 12:2; dfam.org).

4. **T2T Consortium / marbl CHM13** — page fetched 2026-06-25; verbatim: *"All data is released to
   the public domain (CC0) and we encourage its reuse."* (corroborates the SF facts; CC0).

### Bundled reference (CC0) and derived parameters

| Item | Value | Source |
|------|-------|--------|
| Bundled reference monomers | Dfam ALR (A), ALRa (A), ALRb (B) | Dfam DF000000029/14/15 (CC0) |
| Min identity to call alpha-satellite | ≥ 60% to closest reference | **ASSUMPTION** — conservative gate vs the ~16% (consensus) / 50–70% (inter-monomer) divergence (Waye & Willard 1987; PMC6121732) |
| A/B-box typing | best-match reference box type; ALRb=B (CENP-B box), ALR/ALRa=A | PMC6121732 A/B rule + Masumoto 1989 box; Dfam sequences |
| SF3 ⇔ HOR period a positive multiple of 5 | period % 5 == 0 (≥5) | **ASSUMPTION** — pentameric-ancestry proxy (Waye & Willard 1986; Shepelev 2009) |
| SF4 ⇔ monomeric (period 1), A-type only | M1 is A-type, monomeric | PMC6121732 |
| {SF1,SF2} ⇔ dimeric (period 2), A+B per unit | both are A→B dimers | PMC6121732 |
| SF5 ⇔ irregular A/B mix, no regular period | R1·R2 irregular | PMC6121732; Shepelev 2009 |

### Method (reuses the library aligner + the validated HOR detector — no external trained model)
Split the array into 171-bp monomers; best-match each monomer to the bundled reference with
`SequenceAligner.GlobalAlign` + `CalculateStatistics().Identity` to (a) confirm alpha-satellite
identity (≥ 60%) and (b) type it A vs B; take the HOR period from `DetectHigherOrderRepeat`; assign
the SF from the period + the A/B composition of one HOR unit per the rules above.

### Residual after this fix (sharpened — honest, data-blocked)
(State of 2026-06; since 2026-12 the bundled reference resolves SF1–SF17, SF01 and SF02, only SF18 is open.)
The bundled CC0 reference resolves **SF3** (pentameric), **SF4** (monomeric A-type) and **SF5**
(irregular A/B), and narrows dimeric arrays to **{SF1, SF2}**. It does **NOT** separate **SF1 from
SF2** (both dimeric with the identical A→B box pattern), nor does it tag SF3 arrays whose detected
HOR period is not a multiple of 5 (e.g. the diverged-pentamer dodecameric DXZ1, period 12). Doing
either needs the **SF-resolved consensus monomer library** (J1/J2/D1/D2/W1–W5/M1/R1/R2). Those
SF-resolved consensus sequences are published only in supplementary matrices that are not
machine-retrievable as FASTA and in third-party HMM repositories (enigene/HumAS-HMMER,
logsdon-lab) that ship **no LICENSE file** — therefore not redistributable here (cf. the
TIGRFAM/LM22 non-redistribution rule). Callers who hold an SF-resolved consensus set can pass it to
`AssignSuprachromosomalFamily(sequence, reference)`.

## Review 2026-09 (campaign B19)

- **Levan et al. (1964)** — WebSearch snippets (Wiley record 10.1111/j.1601-5223.1964.tb01953.x; ResearchGate
  table "Levan et al. (1964) nomenclature"; T&F Caryologia 2015 "Which chromosomes are subtelocentric or
  acrocentric?"): M–T distance divided into four equal lengths m/sm/st/t; arm ratio m 1–1.7, sm 1.7–3,
  st 3–7, a/t > 7. The geometric cut-points are ci 37.5/25/12.5 (r = 1.667/3/7); the published table rounds
  to 1.7 — the implementation uses the published 1.7/3.0/7.0. Confirmed unchanged.
- **Heuristic scan defects fixed** (confirmed against an independent Python/numpy reference of the documented
  §4 procedure): windows fully inside the sequence including the one ending at L; population SD over all full
  1-kb sub-windows; extension by full half-windows up to 0 / L; step clamped ≥ 1 (windowSize < 4 hung);
  windowSize ≤ 0 throws. Repeat counting now calls the canonical `KmerAnalyzer.CountKmers`.
- **SF rule tightened to the documented Evidence table:** period 2 → {SF1,SF2} only when the unit is one A-type
  + one B-type monomer (J1=A·J2=B, D1=B·D2=A; McNulty & Sullivan 2018); a monomeric B-only array → Unknown
  (SF4 is A-type M1; SF5 is an irregular R1(B)/R2(A) mix).

## Review 2026-12: CHROM-ALPHASAT-001 and CHROM-HOR-001 (campaign B19)

Supersedes the detection rule, the HOR period search and the SF rules above.

### Sources

| Source | Used for |
|--------|----------|
| Dvorkina, Bzikadze & Pevzner 2020, doi:10.1093/bioinformatics/btaa454 | string decomposition problem |
| StringDecomposer repository (GPL-2.0), published test read and result | comparison only; no code used |
| McNulty & Sullivan 2018, PMC6121732 | HOR definition, monomer classes, families, A/B types |
| T2T-CHM13v2.0 via the UCSC API (genome `hs1`, track `censat`); CC0 per the README of github.com/marbl/CHM13 | real arrays, derivation of the family monomers |
| HumAS-HMMER `AS-SFs-hmmer3.0.290621.hmm` (no licence) | oracle for the names of the derived monomers; not bundled |
| ENA X07685.1 (Vissel & Choo 1987) | `AlphaSatelliteConsensus` |

### Numbers

| Check | Result |
|-------|--------|
| Decomposition vs StringDecomposer on its test read (DXZ1, 12 monomers) | 557 of 557 blocks with the same monomer and strand; same total score 83967; 514 with the same coordinates, others shifted by at most 3 bp between equal-scoring alignments |
| Identity of non-alpha DNA (7580 blocks) to the closest monomer | maximum 62.8 % |
| 211 CHM13 slices (12-20 kb): other satellites and transition regions called alpha satellite | none |
| HOR arrays S1-S6 with one annotated family | all assigned to it |
| HOR periods | D7Z1 6, D11Z1 5, D17Z1 16, D22Z1 8, DXZ1 12, DYZ3 34 |

Scripts: `tools/review/oracles/B19/` (`monomer_decomposition.py`, `derive_sf_consensus.py`, `sf_hmm_oracle.py`,
`alpha_satellite_oracle.py`).

## Review 2026-12: CHROM-CENT-001 localisation (campaign B19)

Replaces the window heuristic of `AnalyzeCentromere`.

### Sources

| Source | Opened | Used for |
|--------|--------|----------|
| Melters et al. 2013, Genome Biology 14:R10, doi:10.1186/gb-2013-14-1-r10 (CC BY 2.0) | full text (link.springer.com) | most abundant tandem repeat = candidate; shortest repeat of a span kept; comparison against a duplicated monomer |
| quarTeT 1.3.1, `quartet/centrominer.py` and README (MIT, github.com/aaranyue/quarTeT) | source | clustering limits, gap, minimum region length, period range; run for comparison |
| Lin et al. 2023, doi:10.1093/hr/uhad127 | search summary only (PMC is blocked) | citation of quarTeT |
| TRF 4.09.1 (bioconda) | run only | reference output of the tandem-repeat step |
| T2T-CHM13v2.0 (UCSC `hs1`), sequence and `censat` track; CC0 | UCSC API | validation |

Quotes from Melters et al.: "In species with previously reported centromere repeats, the most abundant tandem repeat
identified in our analysis matched the published sequence in almost every case" (38 of 43 species); "TRF sometimes predicted
multiple tandem repeats occupying the same span within a read (with different repeat monomer lengths). In these situations we
only retained the shortest repeat for further analysis. Very short repeats, with monomer lengths <50 bp, were also excluded".

### Results on CHM13v2.0

`cent_candidates_oracle.py` applies the documented rules in Python to the output of the original TRF (2 7 7 80 10 50 200 -l 3).
First candidate, 0-based half-open:

| Sequence | First candidate | Live array in censat | Share of the candidate annotated as live HOR / other alpha satellite |
|----------|-----------------|----------------------|----------------------------------------------------------------------|
| chr21 (whole) | 10,962,870-11,341,402 | hor_21_3 starts 10,962,853; mon_21_11 ends 11,341,385 | 89.7 % / 10.2 % |
| chrX (whole) | 57,640,534-61,120,471 | hor_X_1 57,819,763-60,927,195 | 89.3 % / 10.7 % |
| chrY 0-28 Mb | 10,522,144-10,888,325 | hor_Y_1 10,565,750-10,883,085; mon_Y_2 starts 10,522,174, mon_Y_3 ends 10,888,338 | 86.7 % / 13.3 % |
| chr22:12,290,000-12,335,000 (test data) | 12,298,067-12,327,135 | mon_22_10 to mon_22_11: 12,298,066-12,327,143 | alpha satellite only |

- `FindCentromereCandidates` gives the same candidates, boundaries and order: all seven on chr21 and all four on chrY 0-28 Mb
  (one family total differs by 1 bp), and the chr22 slice. chrX was compared on 57-62 Mb.
- The second candidate on chrY is the 125-bp satellite at 20,961,331-21,226,263 (`censat_Y_59`, 20,961,203-21,226,263).
- With `MinPeriod` 50, as in Melters et al., the first candidates are the same.
- CentroMiner on the same sequences ranks these regions first: chr21 9,458,552-10,962,780, which ends where the live array
  begins; chrX 68,916-8,426,385; chrY 75,691-3,445,276. It joins arrays of all families and ranks by coverage. This is why
  regions here are built per family and ranked by abundance.
- Not covered: chrY 28-62.5 Mb (Yq12 heterochromatin) and the other chromosomes were not run.

## Review 2026-12-23: HOR annotation, nested HORs and variants (campaign B19, item A32)

### Sources

| Source | Opened | Used for |
|--------|--------|----------|
| Gao et al. 2023, doi:10.1186/s13059-023-02900-5, with Additional file 1 (pseudocode) and Table S4; CC BY 4.0 | full text | hierarchical tandem repeat mining, HOR score, thresholds 94-99.5 %; HORs of the live arrays |
| HiCAT program (GPL-2.0) | not read, not run | - |
| Glunčić et al. 2024, doi:10.3390/ijms25084395 (PMC11050224), with Supplementary Figs. S2-S4 | full text | canonical and variant copies, cascading HORs; types per monomer taken from the figures |
| Blondel et al. 2008, doi:10.1088/1742-5468/2008/10/P10008 | not re-read | Louvain method; checked with networkx |
| Kunyavskaya et al. 2022 (HORmon) | not accessible (HTTP 429 / 403) | - |
| T2T-CHM13v2.0 (UCSC `hs1`), CC0 | UCSC API | arrays; slice `cascade_15` = chr15:16851194-16869071 |

### Numbers

| Check | Result |
|-------|--------|
| 36 test slices, independent script `hor_mining_oracle.py` | same threshold, types, unit and repeats for the 15 slices with a HOR; none in the others |
| Types of single monomers on chr15 against Figs. S2, S3, S4 | 97.9 % of 1589, 98.6 % of 5600, 94.6 % of 3280 agree |
| chr15 15-mer: copies / canonical | 431 / 289 (published 429 / 279) |
| chr15 20-mer: copies / canonical | 168 / 157 (published 164 copies) |
| chr15 25-mer, 26-mer: canonical | 46, 14 (published 51, 14 copies) |
| chr15 minor array | 20-mer (published 18-mer): 188 of 204 monomer pairs 20 apart are more than 94 % similar, no peak at 18 |

The two lists below and the chr15 numbers are superseded by "Review 2026-12-23: monomer phase" at the end of this file.

First HOR of the 23 live arrays, units found (HiCAT Table S4):

chr1 2-mer 8895 (8916); chr2 4-mer 2210 (2261); chr3 17-mer 259 (254); chr4 19-mer 624 (618); chr6 18-mer 652 (647);
chr7 6-mer 3039 (2973); chr8 15-mer 269 (253); chr10 6-mer 935 (944); chr11 5-mer 3920 (3915); chr12 8-mer 1430 (1434);
chr13 7-mer 1013 (1015); chr14 8-mer 1893 (1891); chr15 11-mer 317 (305); chr16 10-mer 974 (989); chr18 12-mer 1591 (1554);
chr19 2-mer 10940 (11039); chr20 16-mer 721 (726); chr21 11-mer 161 (157); chr22 8-mer 2094 (2091); chrX 12-mer 1480 (1474).

Different: chr5 (4-mer 2454; published 12-mer 607 and 4-mer 1377), chr9 (11-mer 385; published 717, and 4-mer 1881; published 1055),
chr17 (15-mer 1277 with 16 monomers per canonical copy; published 14-mer 1282 with nested duplicates). On chr5 the coverage rule selects
the 94 % threshold; a 12-mer appears from 96 %. Lower-ranked HORs differ more often.

## Review 2026-12-23: monomer phase of the HOR annotation (campaign B19, item BB7)

### Sources

| Source | Opened | Used for |
|--------|--------|----------|
| Gao et al. 2023, doi:10.1186/s13059-023-02900-5 (CC BY 4.0) | full text | the threshold with "the largest coverage" is used |
| Result files and test template of github.com/xjtu-omics/HiCAT (`HiCAT_manuscript_results/human/*/sort_statistics.xls`, `pattern_static.xls`, `AlphaSat.fa`) | yes | coverage per threshold, start of the template |
| HiCAT program (GPL-2.0) | run as a black box on chr21, code not read | same output as the published files |

### Threshold rule

The published run uses 96 % on chr5 (coverage 0.921; 0.912 at 94 %), 94.5 % on chr9 (0.911) and 94 % on chr17 (0.987): each has the largest
coverage. The rule in the library is the same.

### Phase

First HOR at 94 %, library code with the published template as the only reference monomer, rotated by 0-160 bases:

| Rotation | chr5 (12-mer ×607) | chr9 (11-mer ×717) | chr17 (14-mer ×1282) |
|----------|--------------------|--------------------|-----------------------|
| 0 | 12-mer ×646 | 11-mer ×784 | 14-mer ×1286 |
| 20-80 | 10-, 8-, 6- or 4-mer | 4-mer | 15- or 16-mer |
| 100 | 4-mer ×2462 | 4-mer ×1930 | 15-mer ×1277 |
| 120 | 4-mer ×1565 | 11-mer ×807 | 16-mer ×1132 |
| 140 | 4-mer ×2382 | 11-mer ×797 | 15-mer ×1275 |
| 160 | 12-mer ×654 | 11-mer ×793 | 15-mer ×1266 |

Only the published start gives the published first HOR in all three arrays.

### First HOR of the 23 live arrays with the default reference cut there

Units found (Table S4): chr1 2-mer 8924 (8916); chr2 4-mer 2381 (2261); chr3 17-mer 258 (254); chr4 19-mer 628 (618); chr5 12-mer 647 (607);
chr6 18-mer 651 (647); chr7 6-mer 3044 (2973); chr8 15-mer 270 (253); chr9 11-mer 785 (717); chr10 6-mer 972 (944); chr11 5-mer 3919 (3915);
chr12 8-mer 1503 (1434); chr13 7-mer 1015 (1015); chr14 8-mer 1895 (1891); chr16 10-mer 1000 (989); chr17 14-mer 1286 (1282);
chr18 12-mer 1571 (1554, other order of types); chr19 2-mer 11095 (11039); chr20 16-mer 727 (726); chr21 11-mer 161 (157);
chr22 8-mer 2093 (2091); chrX 12-mer 1475 (1474). Different: chr15 15-mer 273 at 95.5 % (11-mer 305; at 94 % 11-mer 343).

Of the 68 other HORs in Table S4, 47 have the same order of types and a number within 10 % (or 2); before the change 21.

### Published annotation of chr15 (Glunčić et al. 2024)

| Check | Result |
|-------|--------|
| Types of single monomers, Figs. S2, S3, S4 | 97.0 % of 1589, 99.5 % of 5600, 94.6 % of 3280 agree |
| 15-mer: copies / canonical | 446 / 283 (published 429 / 279) |
| 20-mer: copies / canonical | 168 / 160 (published 164 copies) |
| 25-mer, 26-mer: canonical | 44, 12 (published 51, 14 copies) |

`hor_mining_oracle.py` (networkx, edlib) with the same cut gives the expected values of the 15 test slices.

## Review 2026-12-23: monomer copies outside the tandem arrays (campaign B19, item BB8)

`cent_candidates_oracle.py --fasta` adds the copies with edlib to the arrays of the original TRF; `FindCentromereCandidates` gives the same first
candidates and the same values, except for a few hundred bases in regions of 1-10 % coverage. A match lying half or more in an array is
not counted (heavy-tier finding, 2026-12-24: such a match ran 25 bases past an array into random flank).

| First candidate | Boundaries | Bases in arrays | With other copies |
|-----------------|------------|-----------------|-------------------|
| chr21 | 10,962,870-11,341,402 | 378,532 | 378,532 |
| chrX | 57,640,534-61,120,908 | 3,383,741 | 3,384,070 |
| chrY 0-28 Mb | 10,522,144-10,888,325 | 354,144 | 354,484 |

Share of the annotated alpha satellite (hor, dhor, mon) inside TRF arrays, and with the BLASTN hits of CentroMiner's alpha-satellite monomers
added: chr21 92.28 / 92.34 %, chrX 96.94 / 97.13 %, chrY 0-28 Mb 87.20 / 88.31 %.

Copies in the whole chromosome are not used: on chr21 three families of short arrays (monomers of 181, 120 and 166 bp; the first two are
89-90 % identical to Alu) have 1.22, 1.15 and 1.11 Mb of copies, more than the alpha satellite (1.00 Mb).
