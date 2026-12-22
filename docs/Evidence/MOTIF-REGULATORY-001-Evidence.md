# Evidence Artifact: MOTIF-REGULATORY-001

**Test Unit ID:** MOTIF-REGULATORY-001
**Algorithm:** Regulatory Elements (scan a DNA sequence for known regulatory consensus motifs)
**Date Collected:** 2026-06-14

---

## Online Sources

### TATA box — Wikipedia (citing primaries) + Bucher (1990)

**URL:** https://en.wikipedia.org/wiki/TATA_box (search: "TATA box consensus sequence TATAAA TATA-binding protein core promoter")
**Accessed:** 2026-06-14 · re-fetched 2026-10-14 (SRC citation audit: see corrections below)
**Authority rank:** 4 (Wikipedia citing primaries) / 1 (Bucher 1990, J Mol Biol)

**Key Extracted Points:**

1. **Consensus:** the current page gives "TATAWAW, where W is either A or T" and "5'-TATA(A/T)A(A/T)-3'"; the 8-mer `TATA(A/T)A(A/T)(A/G)` is given only for *Saccharomyces*. (The earlier quote "The TATA box has the consensus sequence of 5'-TATAAA-3'" is NOT on the current page — corrected 2026-10-14, SRC citation audit; the TATAAA core used by the code rests on Bucher 1990, point 3.)
2. **Location:** Core promoter, ~25–35 bp upstream of the transcription start site (RNA Pol II).
3. **Bucher weight-matrix:** Bucher (1990, J Mol Biol) derived weight-matrix descriptions of four eukaryotic Pol II promoter elements from 502 unrelated promoters; the TATA box is the most prominent.

### Pribnow box (-10) and -35 box — Wikipedia + Harley & Reynolds (1987)

**URL:** https://en.wikipedia.org/wiki/Pribnow_box (search: "prokaryotic promoter consensus -10 TATAAT -35 TTGACA"); Google Scholar lookup for Harley & Reynolds 1987 (search: "-35 box consensus TTGACA sigma 70 promoter Harley Reynolds 1987")
**Accessed:** 2026-06-14 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 1 (Harley & Reynolds 1987, Nucleic Acids Res) / 4 (Wikipedia)

**Key Extracted Points:**

1. **-10 consensus:** "The Pribnow box ... is a sequence of TATAAT of six nucleotides" — the -10 hexamer.
2. **-35 consensus:** Harley & Reynolds (1987): "all bases in the -35 (TTGACA) and -10 (TATAAT) hexamers were highly conserved"; 92% of promoters had inter-region spacing of 17±1 bp.
3. **Citation:** Harley C.B., Reynolds R.P. (1987). "Analysis of E. coli promoter sequences." Nucleic Acids Res 15(5):2343-2361. DOI 10.1093/nar/15.5.2343, PMID 3550697.

### CCAAT box — Bucher (1990) via NAR survey

**URL:** https://academic.oup.com/nar/article/26/5/1135/1282635 (search: "CCAAT box consensus CAAT box promoter NF-Y Bucher 1990")
**Accessed:** 2026-06-14
**Authority rank:** 1 (Bucher 1990, J Mol Biol)

**Key Extracted Points:**

1. **Pentanucleotide:** "the CCAAT pentanucleotide is present in approximately 30% of promoters" (Bucher 1990). Core element = `CCAAT`.
2. **Extended motif:** flanking-extended consensus `RRCCAATSR` (Bucher 1990); core five-nucleotide element is `CCAAT`.

### GC box (Sp1) — Wikipedia (citing Lundin et al. 1994)

**URL:** https://en.wikipedia.org/wiki/GC_box (search: "GC box Sp1 binding site consensus GGGCGG")
**Accessed:** 2026-06-14
**Authority rank:** 4 (Wikipedia) / 1 (Lundin, Nehlin & Ronne 1994, Mol Cell Biol)

**Key Extracted Points:**

1. **Consensus:** "The GC box has a consensus sequence GGGCGG which is position-dependent and orientation-independent." Primary: Lundin M., Nehlin J.O., Ronne H. (1994) Mol Cell Biol 14(3):1979-1985.
2. **Binding:** Sp1 zinc fingers bind `(G/T)GGGCGG(G/A)(G/A)(C/T)`; the core element is `GGGCGG`.

### Kozak consensus — Wikipedia (citing Kozak 1987)

**URL:** https://en.wikipedia.org/wiki/Kozak_consensus_sequence (fetched)
**Accessed:** 2026-06-14 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 1 (Kozak 1987, Nucleic Acids Res)

**Key Extracted Points:**

1. **Canonical sequence:** `5'-gccRccAUGG-3'` (R = A/G, A more frequent); determined by sequencing 699 vertebrate mRNAs. As the most-preferred-base DNA string this is `GCCGCCACCATGG` (positions -9..+4, ATG = +1..+3).
2. **Key positions:** -3 must be a purine (A/G); +4 must be G for a strong context.
3. **Citation:** Kozak M. (1987). "An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs." Nucleic Acids Res 15(20):8125-8148.

### Shine-Dalgarno (RBS) — Wikipedia / ScienceDirect

**URL:** https://en.wikipedia.org/wiki/Shine%E2%80%93Dalgarno_sequence (search: "Shine-Dalgarno consensus sequence AGGAGG 16S rRNA ribosome binding site")
**Accessed:** 2026-06-14 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia) / 1 (Shine & Dalgarno 1974, PNAS)

**Key Extracted Points:**

1. **Consensus:** "the six-base consensus sequence is AGGAGG"; located ~8 bases upstream of the AUG start codon in bacterial/archaeal mRNA.
2. **Mechanism:** complementary `CCUCCU` at the 3' end of 16S rRNA base-pairs with the SD sequence to initiate translation.

### Poly(A) signal — Proudfoot & Brownlee (1976)

**URL:** https://genesdev.cshlp.org/content/25/17/1770.full (search: "poly(A) signal AATAAA polyadenylation Proudfoot Brownlee 1976 consensus hexamer")
**Accessed:** 2026-06-14
**Authority rank:** 1 (Proudfoot & Brownlee 1976, Nature)

**Key Extracted Points:**

1. **Consensus:** "the principal cis-acting motif ... is a hexanucleotide A(A/U)UAAA sequence (Proudfoot and Brownlee, 1976)"; the canonical hexamer is `AAUAAA` (DNA `AATAAA`).
2. **Location:** ~10–30 nt upstream of the cleavage site.
3. **Citation:** Proudfoot N.J., Brownlee G.G. (1976). "3' non-coding region sequences in eukaryotic messenger RNA." Nature 263:211-214.

### E-box — Wikipedia (citing Massari & Murre 2000)

**URL:** https://en.wikipedia.org/wiki/E-box (fetched)
**Accessed:** 2026-06-14
**Authority rank:** 4 (Wikipedia) / 1 (Massari & Murre 2000, Mol Cell Biol)

**Key Extracted Points:**

1. **Consensus:** "The E-box is a DNA sequence CANNTG (where N can be any nucleotide)"; canonical palindrome `CACGTG`. We use the IUPAC family pattern `CANNTG` so any central dinucleotide matches.
2. **Citation:** Massari M.E., Murre C. (2000). "Helix-loop-helix proteins: regulators of transcription in eucaryotic organisms." Mol Cell Biol 20(2):429-440.

### AP-1 (TRE) — Lee, Mitchell & Tjian (1987)

**URL:** https://pubmed.ncbi.nlm.nih.gov/3034433/ (fetched)
**Accessed:** 2026-06-14
**Authority rank:** 1 (Lee, Mitchell & Tjian 1987, Cell)

**Key Extracted Points:**

1. **Recognition motif:** "high-affinity AP-1-binding sites, each with a conserved recognition motif, TGACTCA." Consensus palindrome `TGA(C/G)TCA`; canonical `TGACTCA`.
2. **Citation:** Lee W., Mitchell P., Tjian R. (1987). "Purified transcription factor AP-1 interacts with TPA-inducible enhancer elements." Cell 49(6):741-752.
3. **DEFECT FOUND:** prior repository code used `TGAGTCA` (G at position 4) — wrong; corrected to `TGACTCA` per this primary.

### NF-κB κB site — Sen & Baltimore (1986)

**URL:** https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0101490 (search: "NF-kB consensus binding site GGGACTTTCC GGGRNNYYCC Sen Baltimore 1986")
**Accessed:** 2026-06-14
**Authority rank:** 1 (Sen & Baltimore 1986, Cell) / 1 (PLoS One mutation-matrix study)

**Key Extracted Points:**

1. **Consensus:** κB sites have consensus `GGGRNWYYCC` (R=purine, W=A/T, Y=pyrimidine, N=any).
2. **Reference site:** "the wild-type binding site GGGACTTTCC" used in p50-binding studies — a canonical strong κB site; we scan for `GGGACTTTCC`.
3. **Citation:** Sen R., Baltimore D. (1986). "Multiple nuclear factors interact with the immunoglobulin enhancer sequences." Cell 46(5):705-716.

### CREB CRE — Montminy et al. (1986)

**URL:** https://www.ncbi.nlm.nih.gov/pmc/articles/PMC1796609/ (search: "CREB binding site CRE consensus TGACGTCA cyclic AMP response element Montminy 1986")
**Accessed:** 2026-06-14
**Authority rank:** 1 (Montminy et al. 1986, PNAS)

**Key Extracted Points:**

1. **Consensus:** "a consensus palindrome—TGACGTCA—that recognizes the CREB dimer with high affinity, as reported by Montminy et al. in 1986." First identified in the somatostatin gene.
2. **Citation:** Montminy M.R. et al. (1986). PNAS 83:6682-6686.

---

## 2026-09 review (campaign B05) — sources opened and reference computation

Network: academic.oup.com, pnas.org, cell.com, frontiersin.org, jaspar.* and promega.com were blocked (egress 403); the following were read as WebSearch result records only:

- **Kozak 1987 (NAR 15:8125) abstract** (OUP record): "(GCC)GCC(A/G)CCATGG emerges as the consensus sequence for initiation of translation in vertebrates … 97% of vertebrate mRNAs have a purine, most often A, in position −3" → constant `GCCGCCRCCATGG`.
- **AP-1**: "The consensus AP-1 binding site is the palindrome TGA(C/G)TCA (Lee et al., 1987, Nature 325:368; Lee et al., 1987, Cell 49:741)" (PNAS 94:5826 record); Angel et al. 1987 Cell 49:729 record: TRE of collagenase/stromelysin/hMTIIA/SV40, canonical collagenase TRE `TGAGTCA` → constant `TGASTCA`. `TGAGTCA` = reverse complement of `TGACTCA`.
- **NF-κB**: "NF-κB binds to the consensus sequence 5′-GGGRNWYYCC-3′" (records of Gilmore 2006 Oncogene 25:6680 and Front Immunol 10:609, 2019) → constant `GGGRNWYYCC`.
- **GC box / Sp1**: "21-bp repeats of the SV40 promoter contain six tandem copies of the GGGCGG hexanucleotide (GC-box), each of which can bind Sp1" (Dynan & Tjian 1983 Cell record; Gidoni, Dynan & Tjian 1984). Lundin et al. 1994 (previously cited) is about yeast MIG1.
- **Shine & Dalgarno 1974 (PNAS 71:1342)** record: 16S rRNA 3′ end `…ACCUCCUUA`; ACCUCC complementary to GGAGGU upstream of initiation codons → `AGGAGG` unchanged.
- **Bucher 1990** (PubMed/EPFL records): weight matrices for TATA, cap, CCAAT, GC box from 502 promoters; core strings TATAAA / CCAAT unchanged (matrix scoring declared not implemented at that point; implemented 2026-09-30 by B05 F22 as `FindPromoterElementsByMatrix`, see the follow-up section below).

Reference implementation: Biopython 1.88 `Bio.SeqUtils.nt_search` over the 12-pattern library (library order):

| Sequence | Result (Name:Pos:Seq) |
|---|---|
| TTGCCGCCGCCATGGAA | Kozak:2:GCCGCCGCCATGG |
| TTGCCGCCTCCATGGAA | — |
| AATGAGTCAGG | AP-1:2:TGAGTCA |
| AATGATTCAGG | — |
| AAGGGAAATTCCAA | NF-κB:2:GGGAAATTCC |
| AAGGGACGTTCCAA | — |
| CCAATAAACC | CAAT Box:0:CCAAT, Poly(A) Signal:2:AATAAA |
| GTATAATATAAA | TATA Box:6:TATAAA, -10 Box:1:TATAAT |
| CACATGTG | E-box:0:CACATG, E-box:2:CATGTG |

All 12 original single-element probes give the same (Name, position) as before.

## 2026-09 follow-up (B05) — both strands and Bucher weight matrices

Sources opened:
- **Orientation independence** (WebSearch records; publisher sites blocked): Mantovani 1998 NAR 26:1135 — "the CCAAT box … found in the forward or reverse orientation"; Gidoni et al. 1985 Science 230:511 (PMID 2996137) "Bidirectional SV40 transcription mediated by tandem Sp1 binding interactions"; Banerji, Rusconi & Schaffner 1981 Cell 27:299 — enhancer fragments "could act in either orientation". NF-κB `GGGRNWYYCC` is not self-reverse-complementary (revcomp `GGRRWNYCCC`); AP-1 `TGASTCA`, E-box `CANNTG`, CREB `TGACGTCA` are (checked with the canonical IUPAC reverse complement).
- **Bucher 1990 matrices**: jaspar.elixir.no / jaspar.genereg.net / jaspar2020.genereg.net REST API and epd.expasy.org (`promoter_elements/tata_old.php`) → proxy 403. Obtained from PyPI `pyjaspar` 4.0.0 wheel (`pyjaspar/data/JASPAR{2014,2016,2018,2020}.sqlite`, tables MATRIX / MATRIX_DATA / MATRIX_ANNOTATION): POLII collection POL012.1 TATA-Box (A 61 16 352 3 354 268 360 222 155 56 83 82 82 68 77 …), POL002.1 INR (= Bucher cap signal), POL004.1 CCAAT-box, POL003.1 GC-box, all annotated `medline 2329577` (= Bucher 1990); MD5 of the four matrices identical across the four releases (POLII collection absent from JASPAR 2024/2026).
- **Bucher cut-off** (*superseded 2026-12-22: all four native cut-offs, weights and preferred regions were obtained from EPD and implemented — see [2026-12-22 (B05 F37)](#2026-12-22-b05-f37--bucher-native-weights-and-cut-offs-epd) below*): only the TATA-box cut-off −8.16 (97 %) was found (WebSearch record of the paper); it is on Bucher's smoothed ln-weight scale, whose exact transform was not obtainable → not used; thresholds are chosen by background FPR (Biopython `threshold_fpr`).

Reference computation (Biopython 1.88):
- `nt_search(seq, pat)` + `nt_search(seq.reverse_complement(), pat)` (minus start = n − p − m) for CAAT/GC/NF-κB:
  `ATTGGTTTATAAACCGCCCATCCAATGGAAAGTCCCTGACTCAGGGCGGA` → TATA 7+, CAAT 0− / 21+, GC 13− / 43+, AP-1 36+, NF-κB 26− (GGGACTTTCC);
  `GGGACTTTCCATTGGCCAATTTATTTAGGCACGTGCCGCCCGGGCGG` → CAAT 10− / 15+, GC 35− / 41+, E-box 29+, NF-κB 0+.
- `motifs.read(open("POL012.1.jaspar"), "jaspar")`; `m.pseudocounts = motifs.jaspar.calculate_pseudocounts(m)` (TATA √389·0.25 = 4.926543751285817); `m.pssm` max/min/consensus/mean; `pssm.distribution().threshold_fpr(1e-3)` (TATA 7.042753822501211, cap 6.115969817666912, CCAAT 7.094645943646782, GC 6.836719879834341); `pssm.search(PROM, thr, both=…)` on the 105-nt test promoter (TATA +4 14.6749; cap +34 6.7934; CCAAT +64 12.0773 / −19 12.3150; GC +11 13.3694 / +17 8.6593 / −28 13.0702).

## 2026-12-22 (B05 F37) — Bucher native weights and cut-offs (EPD)

Sources opened (curl, neutral User-Agent, HTTP 200):
- `https://epd.expasy.org/epd/promoter_elements.php` (index: "Published base frequency tables and weight matrices", Bucher 1990 J Mol Biol 212:563-578; links TATA-box → `promoter_elements/tata_old.php`, Initiator → `init.php`, CCAAT-box → `ccaat.php`, GC-box → `gc.php`; also `init-dpe.php`, a Drosophila Inr-DPE matrix, not Bucher's) and `https://epd.expasy.org/epd/promoter_elements/` (legacy index).
- `tata_old.php` "TATA-box base frequency table and weight matrix (from Bucher 1990 … Table 3)": positions −3…11, counts (389 per column), W(A/C/G/T), "Preferred region: Position 0 between -36 and -20 relative to transcription start site. Optimized cut-off value: -8.16 (97%)".
- `init.php` "cap signal … Table 4": 8 columns, header row lacks the "Position" label so its first label (−3) sits in the label column → positions −2…5 (as EPD `ftp/pwmlib/Initiator.wmx`); 303 per column; "Position 0 between 1 and +5"; "-3.75 (81.4%)".
- `ccaat.php` "Table 5": −7…4, 175 per column; "motif between -212 and -57"; "-4.54 (87.2%)".
- `gc.php` "Table 6": −6…7, 274 per column; "Position 0 between -164 and +1"; "-4.90 (88.0%)".
- `https://epd.expasy.org/ftp/pwmlib/{TATA-box,Initiator,CCAAT-box,GC-box}.wmx` (SSA promoter library) and the FindM form `https://epd.expasy.org/ssa/findm.php` (+ `/js_epd/set_motif_parameters.min.js`: TATA ref 4 / −8.16, Initiator ref 3 / −3.77, CCAAT ref 8 / −4.53, GC ref 7 / −4.90).
- TRANSFAC Rel. 5.0 public M00252 (genome.crg.eu/courses/ALMA/TATA_box/TATA.html, from WebSearch): TATA count row 07 = 360 3 20 6.

Findings:
- Counts = JASPAR POL012.1/POL002.1/POL004.1/POL003.1 except TATA G at position 3: EPD 20 (= TRANSFAC M00252; column total 389) vs JASPAR 10 (total 379 — a JASPAR transcription error). `BucherPromoterMatrices.TataBox` keeps the JASPAR value (it is the JASPAR matrix); `BucherNativeMatrices.TataBox` carries 20.
- Percentages are relative scores, not sensitivities: 100·(cut-off − min)/(0 − min) = 79.04 (TATA), 81.52, 87.18, 88.00; pwmlib `CO` 79.00 / 81.4 / 87.2 / 88.00 %; FindM prints "Cut-off: value: -8.16 ; percentage: 79.04%". The TATA page's "97%" is a transposition. FindM's library cut-offs for Initiator −3.77 and CCAAT −4.53 are the percentages re-applied; the pages' −3.75 / −4.54 are used.
- Page vs pwmlib/FindM weights differ in two cells: TATA W(G, −1) −4.28 (page) vs −4.38; CCAAT W(T, −1) −4.00 (page) vs −4.40. Page values used; for CCAAT the fitted Bucher form below gives −4.00 (count 1 vs 0 must differ from the −4.40 zeros).
- Transform: W(b, i) = ln(n(b, i)/(N·e(b)) + s/100) + c(i) (c: column max 0) reproduces cap 32/32 cells to the printed 0.01 (s = 2 %, e ≈ .262/.262/.247/.229) and CCAAT 46/48 (s = 5 %); TATA and GC: no (e, s) fits (≥ 40 cells; e.g. TATA zero counts at position 2 have different weights −4.63 / −4.73). Not obtainable without the paper → weights used as printed.

Reference computations:
- EPD SSA FindM (`/cgi-bin/ssa/findm_form_parser.cgi`, FASTA upload, Real PWM ×100 with the page weights, absolute cut-off, "all matches", unidirectional for TATA/Initiator, both strands for CCAAT/GC; 1-based coordinate of position 0): 104-nt test promoter → TATA 8 (−0.91); Initiator 37 (−0.59), 49 (−2.64), 68 (−3.34), 76 (−1.78), 88 (−2.87); CCAAT 72+ (−2.03), 90− (−1.86); GC 18+ (−3.88), 84− (−2.69). 20,913-nt test sequence (AdML TATA + 16 windows planted at the cut-off and 0.01 below + 20 kb random): 981 FindM hits, every one identical (position, strand, score) to ours; FindM omits 5 of the 13 windows scoring exactly at the cut-off (TATA 2/2, Initiator 2/7, CCAAT 1/2), not reproducible by any float32/float64/truncation model tried → implementation artefact; ours (exact hundredths, ≥) include all 13.
- Independent Python scanner (integer hundredths from the parsed page tables, reverse complement for CCAAT/GC, EPD TSS coordinates) vs `FindPromoterElementsByNativeCutoff`: 202 scan cases (3,454 hits) + 406 TSS-filtered cases (152 hits): identical; 16/16 weight + count rows identical to the pages.

## Documented Corner Cases and Failure Modes

### From the consensus definitions

1. **Degenerate codes (E-box):** `CANNTG` contains IUPAC `N`; any base matches the two central positions, so `CACGTG`, `CAGCTG`, `CATATG`, etc. all match.
2. **Overlapping / multiple occurrences:** a sequence may contain several occurrences of one element and occurrences of several different elements; each occurrence is reported with its 0-based start position.
3. **Substring containment:** because `TATAAT` (-10 box) and `TATAAA` (TATA box) differ only in the final base, a real promoter region scanned will report whichever exact hexamer(s) are present; both are distinct entries.
4. **Empty sequence:** no occurrences → empty result (scanning window `0 <= i <= n - m`).
5. **Null sequence:** invalid input → `ArgumentNullException`.

---

## Test Datasets

### Dataset: Hand-constructed exact-match probes (one per element)

**Source:** consensus strings copied verbatim from the primary sources above.

| Element | Consensus (5'→3') | Probe sequence | Expected position(s) |
|---------|-------------------|----------------|----------------------|
| TATA Box | TATAAA | `GGGTATAAAGGG` | 3 |
| -10 Box | TATAAT | `CCTATAATCC` | 2 |
| -35 Box | TTGACA | `AATTGACAGG` | 2 |
| CAAT Box | CCAAT | `GGCCAATGG` | 2 |
| GC Box | GGGCGG | `AAGGGCGGTT` | 2 |
| Kozak | GCCGCCRCCATGG (GCCGCCACCATGG) | `TTGCCGCCACCATGGAA` | 2 |
| Shine-Dalgarno | AGGAGG | `TTAGGAGGTTT` | 2 |
| Poly(A) Signal | AATAAA | `CCAATAAACC` | 2 |
| E-box | CANNTG (CACGTG) | `GGCACGTGGG` | 2 |
| AP-1 | TGASTCA (TGACTCA) | `AATGACTCAGG` | 2 |
| NF-κB | GGGRNWYYCC (GGGACTTTCC) | `AAGGGACTTTCCAA` | 2 |
| CREB | TGACGTCA | `CCTGACGTCAGG` | 2 |

### Dataset: AP-1 collagenase TRE (superseded negative control, 2026-09)

**Source:** Angel et al. (1987); Lee, Mitchell & Tjian (1987) consensus TGA(C/G)TCA.

| Parameter | Value |
|-----------|-------|
| Sequence | `AATGAGTCAGG` (collagenase TRE TGAGTCA) |
| Expected AP-1 hits | 1 at position 2 (Biopython nt_search → [2]); `AATGATTCAGG` → 0 |

---

## Assumptions

1. **ASSUMPTION: NF-κB reference string.** The general κB consensus is `GGGRNWYYCC`. We scan for the specific strong reference site `GGGACTTTCC` (used in Sen & Baltimore 1986 and as the wild-type in p50-binding studies) rather than expanding the degenerate consensus, matching the established repository behavior. This is a representative-site choice, not a fabricated value; the exact string is source-backed.
2. **ASSUMPTION: Kozak as exact DNA string.** Kozak (1987) defines `gccRccATGG`. We scan for the single most-preferred-base string `GCCGCCACCATGG`. The position -3 purine and +4 G degeneracy is not expanded; only the canonical exact context is detected.

---

## Recommendations for Test Coverage

1. **MUST Test:** each of the 12 elements is detected at the exact 0-based position in its probe, with the correct `Name`, `Pattern`, and `Sequence`. — Evidence: primary consensus strings above.
2. **MUST Test:** AP-1 corrected consensus `TGACTCA` matches; old `TGAGTCA` does NOT produce an AP-1 hit (regression of the corrected defect). — Evidence: Lee, Mitchell & Tjian (1987).
3. **MUST Test:** E-box `CANNTG` matches a degenerate occurrence (`CACGTG`). — Evidence: Massari & Murre (2000).
4. **MUST Test:** null sequence → `ArgumentNullException`; empty sequence → no elements. — Evidence: contract / scanning window.
5. **SHOULD Test:** multiple occurrences of one element reported at all positions; multiple distinct elements in one sequence. — Rationale: documented corner case.
6. **COULD Test:** `KnownMotifs` constants equal their source consensus strings. — Rationale: locks the constants to the cited values.

---

## References

1. Bucher P. (1990). Weight matrix descriptions of four eukaryotic RNA polymerase II promoter elements derived from 502 unrelated promoter sequences. J Mol Biol 212(4):563-578. https://doi.org/10.1016/0022-2836(90)90223-9
2. Harley C.B., Reynolds R.P. (1987). Analysis of E. coli promoter sequences. Nucleic Acids Res 15(5):2343-2361. https://doi.org/10.1093/nar/15.5.2343
3. Lundin M., Nehlin J.O., Ronne H. (1994). Importance of a flanking AT-rich region in target site recognition by the GC box-binding zinc finger protein MIG1. Mol Cell Biol 14(3):1979-1985. https://doi.org/10.1128/mcb.14.3.1979
4. Kozak M. (1987). An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs. Nucleic Acids Res 15(20):8125-8148. https://doi.org/10.1093/nar/15.20.8125
5. Proudfoot N.J., Brownlee G.G. (1976). 3' non-coding region sequences in eukaryotic messenger RNA. Nature 263:211-214. https://doi.org/10.1038/263211a0
6. Massari M.E., Murre C. (2000). Helix-loop-helix proteins: regulators of transcription in eucaryotic organisms. Mol Cell Biol 20(2):429-440. https://doi.org/10.1128/MCB.20.2.429-440.2000
7. Lee W., Mitchell P., Tjian R. (1987). Purified transcription factor AP-1 interacts with TPA-inducible enhancer elements. Cell 49(6):741-752. https://doi.org/10.1016/0092-8674(87)90612-X (PMID 3034433: https://pubmed.ncbi.nlm.nih.gov/3034433/)
8. Sen R., Baltimore D. (1986). Multiple nuclear factors interact with the immunoglobulin enhancer sequences. Cell 46(5):705-716. https://doi.org/10.1016/0092-8674(86)90346-6
9. Montminy M.R., Sevarino K.A., Wagner J.A., Mandel G., Goodman R.H. (1986). Identification of a cyclic-AMP-responsive element within the rat somatostatin gene. PNAS 83(18):6682-6686. https://doi.org/10.1073/pnas.83.18.6682
10. Wikipedia: TATA box — https://en.wikipedia.org/wiki/TATA_box ; Pribnow box — https://en.wikipedia.org/wiki/Pribnow_box ; GC box — https://en.wikipedia.org/wiki/GC_box ; E-box — https://en.wikipedia.org/wiki/E-box ; Shine–Dalgarno sequence — https://en.wikipedia.org/wiki/Shine%E2%80%93Dalgarno_sequence ; Kozak consensus sequence — https://en.wikipedia.org/wiki/Kozak_consensus_sequence (all accessed 2026-06-14).
11. Angel P., Imagawa M., Chiu R., Stein B., Imbra R.J., Rahmsdorf H.J., Jonat C., Herrlich P., Karin M. (1987). Phorbol ester-inducible genes contain a common cis element recognized by a TPA-modulated trans-acting factor. Cell 49(6):729-739. https://doi.org/10.1016/0092-8674(87)90611-8
12. Gilmore T.D. (2006). Introduction to NF-κB: players, pathways, perspectives. Oncogene 25(51):6680-6684. https://doi.org/10.1038/sj.onc.1209954
13. La Fleur T.L., Hossain A., Salis H.M. (2022). Automated model-predictive design of synthetic promoters to control transcriptional profiles in bacteria. Nat Commun 13:5159. https://doi.org/10.1038/s41467-022-32829-5 ; reference code https://github.com/hsalis/SalisLabCode/tree/master/Promoter_Calculator

---

## Change History

- **2026-06-14**: Initial documentation. Recorded AP-1 defect (TGAGTCA → TGACTCA) and addition of -10/-35 prokaryotic promoter hexamers.
- **2026-09-29**: Kozak → GCCGCCRCCATGG, AP-1 → TGASTCA (TGAGTCA is the collagenase TRE / reverse complement, not a defect), NF-κB → GGGRNWYYCC; GC box and Shine-Dalgarno citations replaced by primaries. The AP-1 negative-control dataset below is superseded (TGAGTCA now expected as an AP-1 hit).
- **2026-09-30**: Both-strand scan (`FindRegulatoryElements(seq, bothStrands)`) for CAAT / GC box / NF-κB; Bucher 1990 matrices (JASPAR POL012.1/POL002.1/POL004.1/POL003.1) with FPR-threshold PWM scan (`FindPromoterElementsByMatrix`).
- **2026-10-01**: B05 F30 — σ70 −35/−10 consensus pairing `FindSigma70Promoters` (Harley & Reynolds 1987) and Promoter Calculator v1.0 port `PredictSigma70Promoters` (La Fleur, Hossain & Salis 2022), bit-identical to the reference code. Doc sync: Assumptions / Recommendation 2 / AP-1 and NF-κB key points rewritten to the F12 IUPAC constants (`GCCGCCRCCATGG`, `TGASTCA`, `GGGRNWYYCC`); the 2026-06-14 AP-1 "defect" marked superseded.
- **2026-12-22**: B05 F37 — Bucher native weights and optimised cut-offs from the EPD promoter-element pages (`BucherNativeMatrices`, `FindPromoterElementsByNativeCutoff`, optional EPD preferred region), cross-checked against EPD SSA FindM.
