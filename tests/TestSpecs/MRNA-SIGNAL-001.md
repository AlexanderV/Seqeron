# Test Specification: MRNA-SIGNAL-001

**Test Unit ID:** MRNA-SIGNAL-001
**Area:** MolTools (mRNA construct design)
**Algorithm:** Insertion of a published signal peptide (tPA, Ig kappa, HLA class I "SEC") and the MHC class I trafficking domain (MITD) around an epitope string (gap items 59, 60). Research-grade, alpha, not for clinical or diagnostic use.
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| 1 | Kreiter et al. 2008 J Immunol 180:309 (abstract only opened) | 1 | https://doi.org/10.4049/jimmunol.180.1.309 | 2026-12-23 |
| 2 | Nature 2026, Individualized mRNA vaccines ... TNBC (Methods print SEC and MITD) | 1 | https://doi.org/10.1038/s41586-025-10004-2 | 2026-12-23 |
| 3 | UniProtKB P00750 (tPA 1..22), P01661 (Ig kappa 1..20), P10321, P01889 | 1 | https://rest.uniprot.org/uniprotkb/P00750.txt | 2026-12-23 |
| 4 | IPD-IMGT/HLA hla_prot.fasta (SEC = HLA-C 1..24 + GS; MITD = HLA-B*15:01 308..362) | 1 | https://github.com/ANHIG/IMGTHLA | 2026-12-23 |
| 5 | pSecTag2/Hygro manual (Ig kappa leader nt) | 2 | https://assets.thermofisher.com/TFS-Assets/LSG/manuals/psectag2hygro_man.pdf | 2026-12-23 |
| 6 | Vormehr 2015 J Immunol Res (construct architecture) | 2 | https://doi.org/10.1155/2015/595363 | 2026-12-23 |

Full detail: `docs/Evidence/MRNA-SIGNAL-001-Evidence.md`. Oracle: `tools/review/oracles/B32/mrna_signal_oracle.py` -> `TestData/MrnaSignal/mrna_signal_oracle.jsonl.gz` (loaded through `Helpers/OracleData`).

### 1.2 Key Evidence Points

1. Construct = leader peptide - antigen - MITD (MITD at the C terminus) — Kreiter 2008, Vormehr 2015.
2. tPA signal peptide = UniProt P00750 residues 1..22 `MDAMKRGLCCVLLLCGAVFVSP` — UniProt.
3. Ig kappa leader = UniProt P01661 residues 1..20 `METDTLLLWVLLLWVPGSTG`; pSecTag2 vector leader = same + D (21 aa) — UniProt, vendor manual.
4. SEC = `MRVMAPRTLILLLSGALALTETWAGS` (26 aa), MITD = `IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA` (55 aa) — Nature 2026 Methods; IMGT/HLA confirms origin (HLA-C 1..24; HLA-B 308..362).
5. Elements are fused to the concatemer without extra residues; Gly/Ser linkers are part of the concatemer — Nature 2026.

### 1.3 Documented Corner Cases

- tPA signal (22 aa) is followed by pro-peptides in the native protein; only 1..22 is the signal — UniProt P00750.
- The published SEC ends with the two residues GS after the 24-residue HLA-C signal — IMGT/HLA comparison.
- The published MITD string contains no stop codon; a stop is the vector's — Nature 2026.

### 1.4 Known Failure Modes / Pitfalls

1. Taking the 21-aa pSecTag2 leader for the UniProt signal (20 aa) shifts the signal length by one — manual vs UniProt.
2. The weight-matrix predictor places the cleavage site 0-2 residues from the annotated one (tPA: predicted 21/23, annotated 23) — Evidence cross-check; the unit takes signal length from the curated record.

---

## 2. Canonical Methods Under Test

Proposed API, file `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaSignal.cs`, namespace `Seqeron.Genomics.MolTools`, `public static class MrnaSignal`:

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `SignalElement` (record: `Name`, `AminoAcids`, `Source`) and static `SignalElement Tpa / IgKappa / Sec`, `SignalElement Mitd` | MrnaSignal | Canonical | the four published elements (Evidence table) |
| `IReadOnlyList<SignalElement> SignalPeptides` | MrnaSignal | Canonical | `[Tpa, IgKappa, Sec]` |
| `SignalConstruct Insert(string epitopeString, SignalElement signalPeptide, bool addMitd = true)` | MrnaSignal | Canonical | protein = signal + payload [+ MITD], junction-neutral; `SignalConstruct(Protein, SignalPeptideLength, PayloadStart, PayloadEnd, MitdStart?, MitdEnd?)`, 1-based inclusive spans |

Validation: `ArgumentNullException` (null payload/signal), `ArgumentException` (empty, residue outside the 20 standard amino-acid letters incl. `*`, `X`), lower case accepted and upper-cased. XML doc carries "research-grade, alpha, not for clinical or diagnostic use".

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | `Protein = signal + payload + MITD` (MITD last, signal first) | Yes | Kreiter 2008 abstract, Nature 2026 |
| INV-2 | `Protein.Length = signalLength + payloadLength + (addMitd ? 55 : 0)` | Yes | construct rows |
| INV-3 | spans are 1-based, inclusive, contiguous and disjoint: signal 1..L, payload L+1..L+n, MITD L+n+1..end | Yes | definition (oracle `payload_start`, `mitd_start`) |
| INV-4 | `Protein[PayloadStart-1..PayloadEnd] == payload` | Yes | definition |
| INV-5 | no residue is added at a junction | **ASSUMPTION** A1 | Nature 2026 describes plain fusion |
| INV-6 | element strings contain only the 20 standard amino acids, no `*` | Yes | Evidence table |

---

## 4. Test Cases

### 4.1 MUST Tests (Required — every row needs Evidence)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | tPA element | `Tpa.AminoAcids` | `MDAMKRGLCCVLLLCGAVFVSP`, length 22 | UniProt P00750 SIGNAL 1..22 (oracle row tPA) |
| M2 | Ig kappa element | `IgKappa.AminoAcids` | `METDTLLLWVLLLWVPGSTG`, length 20 | UniProt P01661 SIGNAL 1..20 (oracle row IgKappa) |
| M3 | SEC element | `Sec.AminoAcids` | `MRVMAPRTLILLLSGALALTETWAGS`, length 26 | Nature 2026 Methods; IMGT/HLA (oracle row SEC) |
| M4 | MITD element | `Mitd.AminoAcids` | the 55-aa string | Nature 2026 Methods; IMGT/HLA B*15:01 308..362 (oracle row MITD) |
| M5 | SEC + MITD construct | payload `NLVPMVATVGILGFVFTL` | oracle construct row (length 99, payload 27..44, MITD 45..99) | oracle |
| M6 | tPA + MITD construct | same payload | oracle row (length 95, payload 23..40, MITD 41..95) | oracle |
| M7 | IgKappa + MITD construct | same payload | oracle row (length 93, payload 21..38, MITD 39..93) | oracle |
| M8 | `addMitd=false` for SEC, tPA, IgKappa | same payload | oracle rows `mitd=false` (lengths 44, 40, 38), `MitdStart/MitdEnd` null | oracle |
| M9 | order | INV-1 on every construct | starts with signal, ends with MITD | Kreiter 2008, Vormehr 2015 |
| M10 | null payload / null signal | `Insert(null, ...)` | `ArgumentNullException` | contract |
| M11 | empty payload | `""` | `ArgumentException` (no antigen to present) | Kreiter 2008: the construct is leader-antigen-MITD |
| M12 | non-amino-acid residue | `"NLV*PM"`, `"NLVXPM"`, `"NLV PM"`, `"NLVBPM"` | `ArgumentException` | INV-6 (20 standard letters) |
| M13 | lower-case payload | `"nlvpmvatv"` | same protein as upper case | contract |
| M14 | `SignalPeptides` list | contents | `[tPA, IgKappa, SEC]` in this order, names `tPA`, `IgKappa`, `SEC` | Evidence element table |

### 4.2 SHOULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | pSecTag2 leader | translate `ATGGAGACAGACACACTCCTGCTATGGGTACTGCTGCTCTGGGTTCCAGGTTCCACTGGTGAC` with `Translator` | `IgKappa.AminoAcids + "D"` | oracle row IgKappaPSecTag2 (pSecTag2 manual) |
| S2 | predictor consistency | `ProteinMotifFinder.PredictSignalPeptide(construct.Protein, VonHeijne1986)` for the six constructs with a signal | `IsLikelySignalPeptide` true | Evidence cross-check (consistency, not oracle); cleavage position NOT asserted exactly |
| S3 | predictor negative | same call on the payload alone `NLVPMVATVGILGFVFTL` (18 aa, no signal) | `IsLikelySignalPeptide` false | Evidence: B2M mature -5.00 |
| S4 | single-residue payload | `"A"` | accepted, spans exact | boundary |
| S5 | XML doc disclaimer | architecture test / reflection of doc not needed; code review item | states research-grade, alpha | repo rule |

### 4.3 COULD Tests

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | MITD placement in HLA-B | oracle fields `b1501_start` = 308, `b1501_end` = 362 = HLA-B length; UniProt P01889 TRANSMEM 310..333 | TM segment = MITD residues 3..26 (308 + 2 .. 308 + 25); MITD length = 362 - 308 + 1 = 55 | oracle row MITD |
| C2 | independence of payload | random payloads of lengths 1..200 (fixed seed) | INV-1..INV-4 hold | invariants |
| C3 | idempotent immutability | element strings unchanged after calls | equal | determinism |

---

## 5. Assumption register

| ID | Assumption | Impact |
|----|-----------|--------|
| A1 | junction-neutral fusion (no added residue) | INV-5; a vector-specific linker would shift offsets |
| A2 | the trailing `GS` of SEC is retained | length of SEC |
| A3 | `SignalPeptideLength` is the element length, not the in-vivo cleavage site | predictor differs by 0-2 residues |
| A4 | nucleotide-level elements are out of scope (no published nt reachable) | no codon API in this unit |


---

## 6. Audit of Existing Tests

No tests exist (new unit). `ProteinMotifFinder` signal-peptide tests are owned by PROTMOTIF-SP-001.

Canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/MolTools/MrnaSignal_Insert_Tests.cs` (class `MrnaSignal_Insert_Tests`); oracle data loaded via `OracleData.ReadRows("mrna_signal_oracle.jsonl")`.

| ID | Status | Notes |
|----|--------|-------|
| M1-M14, S1-S5, C1-C3 | ❌ Missing | new unit |
