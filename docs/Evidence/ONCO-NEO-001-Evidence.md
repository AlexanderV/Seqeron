# Evidence Artifact: ONCO-NEO-001

**Test Unit ID:** ONCO-NEO-001
**Algorithm:** Neoantigen Candidate Peptide Window Generation (somatic missense mutation)
**Date Collected:** 2026-06-14

---

## Online Sources

### pVACtools (Hundal et al. 2020), Cancer Immunology Research 8(3):409–420

**URL:** https://aacrjournals.org/cancerimmunolres/article/8/3/409/469797 (search result summary, AACR);
discovery via WebSearch "pVACtools neoantigen peptide window generation 8-11 mer mutant wildtype agretope Hundal 2020"
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper) / 3 (the tool is also a reference implementation)

**How retrieved:** WebSearch query above returned the AACR article and the biorxiv preprint; the AACR
full-text and biorxiv PDF returned HTTP 403, so the extracted facts below are taken from the indexed
full-text summary returned by WebSearch (verbatim phrases quoted) and corroborated by the readthedocs and
ProGeo-neo sources that WERE fetched in full.

**Key Extracted Points:**

1. **Class I / Class II peptide lengths:** "The tools predict the strongest MHC-binding peptides (8–11-mer
   for Class I MHC and 13–25-mer for Class II) using one or more prediction algorithms." (verbatim)
2. **Supported variant mechanisms:** pVACtools "supports identification of altered peptides from different
   mechanisms, including point mutations, inframe and frameshift insertions and deletions, and gene fusions."
3. **Agretopicity (mutant vs wild-type):** predictions are ranked by, among others, "differential binding
   compared to the wild type peptide (agretopicity index score)"; the tools "can filter predictions where the
   predicted binding affinities are lower than each corresponding wild-type peptide affinity, indicating that
   the mutant version of the peptide is a stronger binder."

### pVACtools readthedocs — Optional Downstream Analysis Tools / Features

**URL:** https://pvactools.readthedocs.io/en/latest/pvacseq/optional_downstream_analysis_tools.html and
.../pvacseq/features.html
**Accessed:** 2026-06-14
**Authority rank:** 3 (official reference-implementation documentation)

**How retrieved:** WebFetch of the readthedocs RST source
(https://raw.githubusercontent.com/griffithlab/pVACtools/master/docs/pvacseq/optional_downstream_analysis_tools.rst)
and the features.html page.

**Key Extracted Points:**

1. **Flanking construction:** "The `flanking_sequence_length` positional parameter controls how many amino
   acids will be included on either side of the mutation." (verbatim) and "The alteration in the VCF (e.g. a
   somatic missense SNV) will be centered in the protein sequence returned (if possible)." (verbatim)
2. **Class I lengths used in benchmarking:** "we have run predictions for all class I algorithms supported by
   pVACtools on 100,000 reference peptides each in lengths 8-11" (verbatim, features.html).

### ProGeo-neo (Li et al. 2020), BMC Medical Genomics 13:52

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7118832/ ; DOI https://doi.org/10.1186/s12920-020-0683-4
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper)

**How retrieved:** WebSearch "neoantigen prediction missense mutation peptide windows spanning mutated residue
MHC class I 8-11mers" → PMC link; WebFetch of the PMC article and the BMC DOI page.

**Key Extracted Points:**

1. **21-mer ±10-flank construction (verbatim):** "Sequences corresponding to each of the coding missense
   mutations that would cause amino-acid substitutions were translated into a 21-mer amino acid fasta
   sequence, with 10 amino acids flanking the substituted amino acid on each side."
2. **Window extraction:** from these 21-mers the binding predictor extracts and evaluates the shorter 8–11-mer
   epitopes; a 21-mer with the substitution centred (10 flanks each side) contains exactly every 8–11-mer
   window that overlaps the mutated residue.

### NetMHCpan-4.1 service / NetMHCpan-4.0 (Jurtz et al. 2017)

**URL:** https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ ;
Jurtz et al. (2017) J. Immunol. 199(9):3360–3368, https://doi.org/10.4049/jimmunol.1700893
**Accessed:** 2026-06-14
**Authority rank:** 3 (reference implementation) / 1 (paper)

**How retrieved:** WebSearch "netMHCpan 4.1 peptide length 8 9 10 11 mers" → DTU service page; WebFetch of the
service page.

**Key Extracted Points:**

1. **Length options (verbatim list from the service):** "8mer peptides 9mer peptides 10mer peptides 11mer
   peptides 12mer peptides 13mer peptides 14mer peptides"; "Predictions can be made for peptides of any
   length." Class I canonical neoantigen search uses 8–11 (per pVACtools).
2. **Dominant length:** "most presented MHC class I ligands are of length 9 amino acids" (NetMHCpan-4.1
   description), with length preference varying by allele — motivating enumeration of 8–11 rather than 9 only.

### Wells et al. 2020 (TESLA consortium), Cell 183(3):818–834

**URL:** discovery via WebSearch; DOI https://doi.org/10.1016/j.cell.2020.09.015
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper)

**How retrieved:** WebSearch "...TESLA Wells 2020" returned the citation and the differential-agretopic-index
description.

**Key Extracted Points:**

1. **Differential agretopicity:** "The differential agretopic index (DAI) — the ratio of peptide binding
   affinity of germline peptide to matched mutated peptide — has been shown to be a strong signal of point
   mutation immunogenicity." Confirms the mutant peptide must be paired with its matched wild-type (germline)
   counterpart at the same coordinates — the agretope — which this unit produces.

### pVACtools reference source (griffithlab/pVACtools, master) — opened 2026-09-28

**URLs (fetched with curl from raw.githubusercontent.com):** `pvactools/lib/fasta_generator.py`,
`pvactools/lib/output_parser.py`, `pvactools/lib/run_utils.py`, `pvactools/lib/pipeline.py`,
`pvactools/lib/run_argument_parser.py`.
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **Per-length flank:** `pipeline.py` sets `flanking_sequence_length = epitope_length - 1` for each class I
   length; `get_wildtype_subsequence` takes `2*flank + 1` residues centred on the substitution, clamped to the
   protein ends.
2. **Tiling + filter:** `run_utils.determine_neoepitopes` tiles every k-mer; `output_parser.execute` keeps a
   row only `if result['mt_epitope_seq'] != result['wt_epitope_seq']` → exactly the windows spanning the
   substitution, paired with the WT k-mer at the same position.
3. **Stop-gain:** a mutant amino acid containing `*` sets `stop_codon_added` and the mutant subsequence becomes
   `wildtype[:mutation_start] + mutant_aa.split('*')[0]`; the variant is then skipped ("This variant does not
   result in any novel epitopes") → 0 epitopes.
4. **Default lengths:** `--class-i-epitope-length` default `[8,9,10,11]` ("Typical epitope lengths vary
   between 8-15").
5. **Variant-level self filter:** a variant is dropped when every mutant k-mer of the local window occurs in the
   local WT window (low-complexity repeats only) — reproduced since audit A1-7 (see the next section).

**Numerical cross-check:** the above logic re-executed in Python on 3 000 random (protein, missense, length
range) cases matched `GenerateNeoantigenPeptides` window-for-window (0 differences). Locked values:
Y5C lengths 8–11 → 20; E18K k=9 → starts 10–13 (`RSTVWLNDK`…`VWLNDKFGH` / `RSTVWLNDE`…`VWLNDEFGH`);
Y5*, V13*, H21* → 0.

### pVACtools `fasta_generator.py` — the remaining rules (audit A1-7, 2026-12-23)

**What was opened.** `pvactools/lib/fasta_generator.py` (26 164 bytes), `run_utils.py` (12 107 bytes), `pipeline.py`
(41 905 bytes) and `output_parser.py`, from `https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/…`
(neutral User-Agent `Seqeron-review/1.0`). The first three are byte-identical (`cmp`) to the PyPI wheel
`pvactools-7.1.7-py3-none-any.whl` (https://files.pythonhosted.org, uploaded 2026-12-03, sha256
`25c2c33cb48a0d769e402674e5dc967ddcac5774288aa8994e98dae072fd9593`), so **pvactools 7.1.7** is the citable version
(the GitHub API is not reachable from this sandbox, so no commit sha could be read). Lines below are those files.

| Rule | Source lines | Behaviour |
|------|--------------|-----------|
| One FASTA per epitope length | `pipeline.py` l.277-288 | `flanking_sequence_length = epitope_length - 1`; the generator runs once per k |
| Window | `fasta_generator.py` l.70-96 | `peptide_sequence_length = min(2*flank + wildtype_amino_acid_length, len(protein))`; near the N-terminus the prefix, near the C-terminus the suffix, else centred (`distance_from_start/_end < flank`) |
| Missense mutant | l.184-209, 254-270 | `position = protein_position - 1`, `wildtype_amino_acid_length = 1`; mutant = `wt[:pos] + mutant + wt[pos+1:]`; a `*` (or `X`) in the mutant amino acid sets `stop_codon_added` and the mutant becomes `wt[:pos] + mutant.split('*')[0]` |
| Supported residues | `run_utils.py` l.172-173; `fasta_generator.py` l.272-286 | `supported_amino_acids()` = `A R N D C E Q G H I L K M F P S T W Y V` (20, upper case); if `seq[0]` is unsupported it is cut, if `seq[-1]` is unsupported it is cut (once each, separately for the wild-type and the mutant sub-sequence); if any residue is still unsupported: "Warning. Wildtype/Mutant sequence contains unsupported amino acid U. Skipping entry" |
| No novel epitope | l.288-292 | `neoepitopes = determine_neoepitopes(mutant_subsequence, k).values()`; `if all([n in wildtype_subsequence for n in neoepitopes]): continue` ("This variant does not result in any novel epitopes") |
| Too short | l.297-298 | `len(wildtype_subsequence) < k or len(mutant_subsequence) < k` → skipped |
| Reported rows | `output_parser.py` l.564-583, 1031 | the WT epitope at the same index of the (trimmed) WT sub-sequence is the match; a row is kept only if `mt_epitope_seq != wt_epitope_seq` |

**Implemented (`GenerateNeoantigenPeptides`, per length k).**

1. The (2k−1)-residue windows exactly as `get_wildtype_subsequence` builds them (3 000/3 000 random cases equal, first
   review; 6 000 further cases below).
2. One non-standard residue is trimmed at each end of the wild-type and of the mutant window; a residue left inside either
   window drops the length (the wild-type/mutant "unsupported amino acid" skip). The alphabet is the canonical
   `ProteinSequence.StandardAminoAcids` (Core), the same 20 letters as `supported_amino_acids()`;
   `MhcflurryAffinityPredictor.IsSupportedPeptide` was considered and **not** used: it gates the length to 5–15 (a
   (2k−1)-residue window is up to 27 residues at k = 14, and k is unbounded) and it accepts lower case (mhcflurry
   upper-cases peptides), whereas pVACseq's list is case-sensitive.
3. If every k-mer of the trimmed mutant window occurs in the trimmed wild-type window the length yields nothing (l.288-292);
   it is all-or-nothing per length, so for `AGGGGGGGGAGGG` A10G only k = 8 disappears (k = 9…13 keep 4+4+3+2+1 = 14 rows) and
   for the period-2 reversion `AGACACACACACACACAC` G2C every length 8…15 disappears while k = 16 keeps two rows.
4. The reported windows are the spanning ones inside both trimmed windows, paired with the wild-type k-mer at the same
   protein coordinates.
5. `mutantResidue` must be one of the 20 standard residues or `*` (`ArgumentException`, parameter `mutantResidue`).

**Documented divergences (all for non-standard input only).**

- *Mutant `X`.* pVACseq (l.195-197) treats an `X` in the mutant amino acid like `*` (truncation, no epitopes). Here `X` (like
  `U`, `B`, `Z`, `J`, `O`, lower case, digits, space, `\0`) is **rejected** with `ArgumentException`: an unknown residue is not
  a substitution one can build peptides for, and silently returning "nothing" would hide the caller's mistake. A caller who
  means a truncation passes `'*'`. (The oracle prints pVACseq's answer for `X`: 0 epitopes.)
- *Wild-type residue at the substitution is itself non-standard and at the window end* (protein position 1 or L only):
  pVACseq trims only the wild-type window, so the two windows' indexes disagree; `output_parser.py` l.568-571 then raises into
  `pdb.set_trace()` (the oracle reproduces the `KeyError`: `XKTAYIAKQRSTVWLNDEFGH`, X1C, k = 8 → MT epitope 8 has no WT epitope) or
  pairs shifted k-mers. Here a pair is taken at identical protein coordinates and is emitted only if both peptides are made of
  the 20 standard residues, so these variants yield no peptide (an agretope containing `X` cannot be scored).
- *Stop-gain at residue 1.* pVACseq raises `IndexError` (the empty mutant sub-sequence is indexed at l.280; the oracle reports
  `crash:IndexError`); here the documented stop-gain result, an empty list, is returned.
- *Case.* `pipeline.py` l.545-550 (`PvacbindPipeline.create_per_length_fasta_and_process_stops`) upper-cases the FASTA of pVACbind (a different tool), but `fasta_generator.py` (pVACseq) does
  not: lower-case residues in the wild-type protein are unsupported there and so here (`mKTAY…`: the leading `m` is trimmed,
  a lower-case residue inside the window drops the length). Callers must pass upper-case proteins.

**Oracle and numbers.** `tools/review/oracles/B26/pvacseq_windows.py` (standard library only, deterministic) is a line-by-line
copy of the lines above. `python3 -I pvacseq_windows.py` prints, for the named cases, pVACseq's status and rows (`ok`,
`no_novel_epitope`, `unsupported_wt`, `unsupported_mt`, `too_short`, `crash:*`); `--testcases` writes the `[TestCase]` lines of
the unit test; `--dump N SEED` writes a randomised corpus (random 20-letter proteins, low-complexity repeats `AG`, `AC`, `ACG`,
`AAAC`, proteins with sprinkled `X U *`, repeats with `X` at the ends, stop-gains, length ranges from 1).

| Quantity (oracle) | Value |
|-------------------|-------|
| Y5C, k = 8–11 | 20 rows (unchanged); E18K k = 9 → starts 10–13 (unchanged) |
| `AGGGGGGGGAGGG`, A10G, k = 8…13 | k = 8 `no_novel_epitope`; rows 4 (k=9), 4 (10), 3 (11), 2 (12), 1 (13) |
| `AGACACACACACACACAC`, G2C, k = 8…16 | k = 8…15 `no_novel_epitope`; k = 16: `ACACACACACACACAC` (start 1, offset 1), `CACACACACACACACA` (start 2, offset 0) |
| `MKTAYXAKQRSTVWLNDEFGH`, Y5C, k = 8…10 | `unsupported_wt` for every k (X at index 5 is inside the 15/17/19-residue windows) |
| `MKTAYIAKQRSTVWLNDEFGHXKA`, Y5C, k = 8…14 | k = 8…11 rows (20), k = 12…14 dropped (their window reaches the X) |
| `UKTAYIAKQRSTVWLNDEFGH`, Y5C, k = 8 | U trimmed: starts 2…5 only (the window starting at 1 holds the U) |
| `MKTAYIAKQRSTVWLNDEFGH*`, G20C, k = 8 | trailing `*` trimmed: starts 13 and 14 only |
| 5 999 random cases (6 000 drawn, one skipped as a non-substitution), 27 038 (case, k) pairs | `ok` 15 503, `no_novel_epitope` 737, `unsupported_wt` 7 852, `too_short` 2, pVACseq `crash:IndexError` 68, k > L 2 876; 7 of the `ok` pairs hold a mis-aligned WT row (the wild-type-X-at-the-mutation corner) |

**C# versus oracle (2026-12-23).** The method (the region of `OncologyAnalyzer.Neoantigen.cs`, compiled verbatim in a stand-alone
console project against the built `Seqeron.Genomics.Core.dll`) was run on `pvacseq_windows.py --dump 6000 20261223` (5 999 cases,
3 776 with a non-empty result) and on `--dump 20000 S` for S = 1, 2, 3 (19 991 / 19 990 / 19 988 cases, 12 455 / 12 198 / 12 338
non-empty): **0 differences** in 65 968 cases (start, mutant k-mer, wild-type k-mer, offset, order). The method as it was before
this audit (`git show HEAD:...`) differs from the oracle in 1 921 of the 5 999 cases (non-standard residues were emitted, repeats
were not dropped), so the corpus exercises the new rules. The same comparison is available in the test project as the opt-in
`GenerateNeoantigenPeptides_RandomCasesFile_MatchesTheOracle` (env `SEQERON_PVACSEQ_CASES=<file written by --dump>`), which was
run against the built test assembly on the 5 999-case and the 19 991-case file: passed, 0 differences. The 18 named cases of
`--testcases` are locked as ordinary unit tests.

---

## Documented Corner Cases and Failure Modes

### From ProGeo-neo (Li et al. 2020) / pVACtools (Hundal et al. 2020)

1. **Mutation near a protein terminus:** when the substitution is within fewer than k−1 residues of either end,
   fewer than k windows of length k exist (the 21-mer is built "if possible"; pVACtools centres "if possible").
   The set is the windows that still fit within the protein while spanning the mutation.
2. **Non-coding / no amino-acid change:** variants that do not produce an amino-acid substitution yield no
   candidate peptide (pVACtools generates peptides only from protein-altering variants).

### From NetMHCpan (Jurtz et al. 2017)

1. **Peptide shorter than 8 / longer than 11:** outside the class I canonical search band; not enumerated here.

---

## Test Datasets

### Dataset: Worked window enumeration (derived from the windowing definition)

**Source:** Windowing definition — ProGeo-neo (Li et al. 2020) + pVACtools class I lengths 8–11 (Hundal 2020).
Wild-type protein and mutation chosen for this unit; expected windows derived by hand from the definition
"every length-k window of the mutant protein that spans the mutated residue", NOT from code output.

Wild-type protein `MKTAYIAKQRSTVWLNDEFGH` (length 21), missense `Y5C` (position 5, Y→C).
Mutant protein `MKTACIAKQRSTVWLNDEFGH`.

| Parameter | Value |
|-----------|-------|
| Protein length L | 21 |
| Mutation position p (1-based) | 5 |
| Wild-type residue | Y |
| Mutant residue | C |

For length k, valid 0-based start s ∈ [max(0, p−1−k+1), min(p−1, L−k)]; count = last − first + 1.

| k | first start (1-based) | last start (1-based) | window count | mutant windows |
|---|----------------------|----------------------|--------------|----------------|
| 8 | 1 (s0=0) | 5 (s0=4) | 5 | MKTACIAK, KTACIAKQ, TACIAKQR, ACIAKQRS, CIAKQRST |
| 9 | 1 | 5 | 5 | MKTACIAKQ … CIAKQRSTV |
| 10 | 1 | 5 | 5 | MKTACIAKQR … CIAKQRSTVW |
| 11 | 1 | 5 | 5 | MKTACIAKQRS … CIAKQRSTVWL |

Total candidate peptides over k = 8..11: 5 + 5 + 5 + 5 = **20**.
Each wild-type peptide equals its mutant peptide with `C`→`Y` at the mutation offset.

### Dataset: Terminal mutation (truncated windows)

Wild-type protein `MKTAYIAKQRSTVWLNDEFGH` (length 21), missense `M1V` (position 1, M→V).
For k=9, valid start s ∈ [max(0, −8)=0, min(0, 12)=0] → 1 window only: mutant `VKTAYIAKQ`, WT `MKTAYIAKQ`,
mutation offset 0. (Only one window spans a terminal residue per length.)

---

## Assumptions

1. **ASSUMPTION: Single-residue substitution only.** This unit implements candidate-peptide windowing for a
   somatic missense SNV (one amino-acid substitution). Frameshift / indel / fusion neopeptides are out of
   scope (pVACtools supports them through a different translation step). Documented, not a correctness gap for
   the missense case.
2. **ASSUMPTION: Binding affinity out of scope.** IC50 / binding-rank scoring requires a trained MHC model
   (NetMHCpan weights) and is caller-supplied (ONCO-MHC-001). Not fabricated here. Source-backed decision.

---

## Recommendations for Test Coverage

1. **MUST Test:** interior missense — all k∈[8,11] windows spanning the mutation are produced (5 per length,
   20 total), correct mutant/WT pairing and mutation offsets. — Evidence: ProGeo-neo (Li 2020), pVACtools (Hundal 2020).
2. **MUST Test:** mutant peptide differs from WT only at the mutation offset, and the WT residue is the
   original. — Evidence: agretope pairing (Wells 2020; Hundal 2020).
3. **MUST Test:** terminal mutation produces only the windows that fit (truncated count). — Evidence: ProGeo-neo "if possible".
4. **MUST Test:** single length k=9 yields exactly k windows for a sufficiently interior mutation. — Evidence: windowing definition.
5. **SHOULD Test:** null protein → ArgumentNullException; empty protein, mutant==wildtype, invalid length range,
   out-of-range position → exceptions. — Rationale: documented failure modes / input validation.
6. **COULD Test:** protein shorter than some requested k skips that length but still returns shorter windows. — Rationale: bounds handling.

---

## References

1. Hundal J, Kiwala S, McMichael J, et al. (2020). pVACtools: A Computational Toolkit to Identify and Visualize Cancer Neoantigens. Cancer Immunol Res. 8(3):409–420. https://doi.org/10.1158/2326-6066.CIR-19-0401
2. Li Y, Wang G, Tan X, et al. (2020). ProGeo-neo: a customized proteogenomic workflow for neoantigen prediction and selection. BMC Med Genomics. 13:52. https://doi.org/10.1186/s12920-020-0683-4
3. Jurtz V, Paul S, Andreatta M, et al. (2017). NetMHCpan-4.0: Improved Peptide-MHC Class I Interaction Predictions Integrating Eluted Ligand and Peptide Binding Affinity Data. J Immunol. 199(9):3360–3368. https://doi.org/10.4049/jimmunol.1700893
4. NetMHCpan-4.1 web service. DTU Health Tech. https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ (accessed 2026-06-14)
5. Wells DK, van Buuren MM, Dang KK, et al. (2020). Key Parameters of Tumor Epitope Immunogenicity Revealed Through a Consortium Approach Improve Neoantigen Prediction (TESLA). Cell. 183(3):818–834. https://doi.org/10.1016/j.cell.2020.09.015

---

## Change History

- **2026-06-14**: Initial documentation.
- **2026-09-28**: Added pVACtools source cross-check; stop-gain (`'*'`) → empty result; default max length is 14 (NetMHCpan-4.1 window), pVACseq default 8–11 via `maxLength: 11`.
- **2026-12-23 (audit A1-7)**: reproduced pVACseq's per-length "no novel epitope" drop and its supported-residue trimming; `mutantResidue` is validated (20 standard residues or `*`); `maxLength = int.MaxValue` no longer loops; oracle `tools/review/oracles/B26/pvacseq_windows.py`.
