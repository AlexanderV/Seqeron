# Evidence Artifact: NEO-PROTEIN-001

**Test Unit ID:** NEO-PROTEIN-001
**Algorithm:** Mutant protein builder — wild-type transcript CDS/protein from genome + transcript model, SNV/MNV applied on the transcript, mutant protein + HGVS p. change + mutant/wild-type peptide windows
**Date Collected:** 2026-12-23

> Research-grade, alpha, not for clinical or diagnostic use.

Roadmap gap items: 33 (HGVS.p), 34 (mutant protein from transcript for missense), 41 (genome -> transcriptome/proteome from GTF + FASTA). Depends on VARIANT-ANNOT-001, PARSE-GFF-001.
Privacy: no owner e-mail/name/account id was sent anywhere; the neutral client name `Seqeron-review/1.0` was used for every `curl` User-Agent.

---

## Online Sources

Every source below was actually opened in this session ("Retrieved by" says how). Sources that could not be opened are in the section "Unreachable sources" and are NOT cited as evidence.

### S1. HGVS Nomenclature, protein recommendations (live specification, "stable")

**URLs (opened):**
- https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/
- https://hgvs-nomenclature.org/stable/recommendations/protein/extension/
- https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/
- https://hgvs-nomenclature.org/stable/recommendations/protein/delins/
- https://hgvs-nomenclature.org/stable/recommendations/summary/
- https://hgvs-nomenclature.org/stable/background/simple/

**Retrieved by:** WebFetch (page -> markdown -> prompt-extraction by a small model; quotes below are the extraction results, `hgvs-nomenclature.org/stable/recommendations/protein/` (index) returned 404; `https://www.hgvs-nomenclature.org/...` was not reachable with curl).
**Accessed:** 2026-12-23
**Authority rank:** 2 (official specification; the primary paper S1b could not be opened)

**Key Extracted Points:**

1. **Substitution:** "a sequence change where, compared to a reference sequence, **one** amino acid is replaced by **one** other amino acid." Syntax `sequence_identifier ":p." aa_position alternate_base`. Example `NP_003997.1:p.Trp24Cys`; predicted (no RNA/protein analysed) consequences in parentheses `p.(Trp24Cys)`.
2. **Nonsense is a substitution:** "a variant changing an amino acid to a translation termination (stop) codon, is described as a **substitution**." Example `LRG_199p1:p.Trp24Ter` (alternative `p.Trp24*`); summary page also lists `p.W24*` (one-letter form).
3. **Silent:** "amino acids that have been tested and found **not changed** (silent) are described as `p.Cys123=`"; example `NP_003997.1:p.Cys188=`. "the description `p.=` means the **entire** protein coding region was analysed" (the string `p.(=)` is NOT defined on any page that was opened — see ASSUMPTION A3).
4. **Initiation codon:** `LRG_199p1:p.0` (no protein) and `LRG_199p1:p.(Met1?)` (unknown consequence); "the consequence, on the protein level, of a variant affecting the translation initiation codon can not be predicted"; `p.0?` "can be used when you predict that no protein is produced".
5. **Three-letter code:** "HGVS uses IUPAC symbols"; `X` was used for stop, therefore "we suggest to use `Xaa` three-letter amino acid code only (e.g., `p.Arg782Xaa`)". `Ter` is the three-letter symbol of the stop, `*` its alternative.
6. **Extension, C-terminal (stop-loss):** syntax `sequence_identifier ":p.Ter" aa_position aa "extTer" extension_length`; "extension_length: The number of amino acids added beyond the original Ter"; example `NP_003997.2:p.Ter110GlnextTer17` = "a variant in the stop codon (`Ter`/`*`) at position 110, changing it to a `Gln`-codon (a no-stop variant) ... adding a tail of new amino acids to the protein's C-terminus, ending at a new stop codon ... at position 17 of the added sequence"; alternative `p.*110Glnext*17`. If the shifted frame has no stop: `p.Ter327ArgextTer?` (`p.*327Argext*?`) — "extTer? indicates that no new termination codon is encountered."
7. **Extension, N-terminal (start-lost with an upstream in-frame start):** `p.Met1ext-5`; "new_initiation_site ... always a negative value"; "The variant is called start-lost variant, one of two types of a protein extension". `p.Met1_Leu2insArgSerThrVal` (Met1 changed to Val activating upstream start at -4) "is **not** described as an extension". Prioritisation "(1) extension, (2) frameshift or deletion-insertion".
8. **Frameshift (out of scope here, NEO-FRAMESHIFT-001):** `p.Arg97ProfsTer23` / `p.Arg97fs`; `p.Ile327Argfs*?`; "Immediate stop codons are nonsense variants, not frameshifts (e.g., p.Tyr4Ter ...)"; "Deletions that start 5' of and include the stop codon are described as frameshifts."
9. **Two adjacent amino-acid changes (MNV):** "changes involving two or more consecutive amino acids are described as a deletion/insertion variant (delins)": `p.Arg76_Cys77delinsSerTrp` is correct, `p.[Arg76Ser;Cys77Trp]` is not. Two changes "separated by one or more amino acids should be described individually and not as a delins" (`p.[Ser44Arg;Trp46Arg]`).
10. **Parentheses:** "The HGVS nomenclature demands predicted consequences have to be reported in parentheses." (all consequences computed by this unit are predictions; the unit therefore emits an optional `Predicted` flag/format, see API).

### S2. pVACtools source code (reference implementation of mutant-peptide construction)

**URLs (opened as raw source, master branch, package version `7.1.7` per setup.py):**
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/fasta_generator.py (450 lines)
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/input_file_converter.py (891 lines)
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/pipeline.py
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/top_score_filter.py
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/tools/pvacseq/run.py
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/tools/pvacseq/VEP_plugins/Wildtype.pm and `Frameshift.pm`

**Retrieved by:** `curl -A Seqeron-review/1.0` of raw.githubusercontent.com (HTTP 200), read in full.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation of the published tool; the paper Hundal et al. 2020 itself could not be opened, S2b)

**Key Extracted Points (verbatim from code):**

1. **Input is VEP's annotation, not a transcript model.** pVACseq needs VEP fields `WildtypeProtein`, `FrameshiftSequence`, `Amino_acids`, `Protein_position`, `Consequence` (`input_file_converter.py` lines 71-74 exit when the plugins are missing). The `Wildtype` plugin emits the Ensembl translation (`$tr->translate->seq`, no stop, 1-letter) as `WildtypeProtein`.
2. **Consequence filter (`resolve_consequence`):** `start_lost` -> None (dropped); `stop_retained_variant` -> None (dropped); `frameshift_variant` -> `FS`; `missense_variant` -> `missense`; `inframe_insertion`/`inframe_deletion` -> `inframe_ins`/`inframe_del`; `protein_altering_variant` -> in-frame del/ins if the REF/ALT length difference is a multiple of 3, else None; everything else (incl. `stop_lost`, `stop_gained`, `synonymous_variant`) -> None. **So pVACseq produces no peptides for start-loss, stop-loss, nonsense or synonymous variants.**
3. **Wild-type protein sanity:** `if '*' in wildtype_amino_acid_sequence: ... "contains internal stop codon. These can occur in Ensembl transcripts of the biotype polymorphic_pseudogene. Skipping."`
4. **Flanking-length rule (`pipeline.py` line 285):** `generate_fasta_params['flanking_sequence_length'] = epitope_length - 1`; i.e. for a peptide length k the mutant window is k-1 residues each side of the changed residue(s).
5. **Wild-type window (`get_wildtype_subsequence`):** `peptide_sequence_length = min(2*flank + wildtype_amino_acid_length, len(full_wt))`. Position (0-based) `< flank` from the start -> window = `wt[:peptide_sequence_length]`, mutation offset = position; position `< flank` from the end (`len-1-position < flank`) -> window = last `peptide_sequence_length` residues, offset = `peptide_sequence_length - distance_from_end - 1`; otherwise `wt[position-flank : position-flank+peptide_sequence_length]`, offset = flank. The clamped window therefore keeps its full length (it is shifted, not shortened) when the protein is long enough.
6. **Missense mutant window:** `mutant = wt_window[:offset] + mutant_aa + wt_window[offset+wildtype_aa_len:]`. If the mutant amino acid contains `*` (stop gained) `mutant = wt_window[:offset] + mutant_aa.split('*')[0]` and `stop_codon_added=True` (no residue beyond the stop). Reference sanity check: if `wt_window[offset:offset+len] != Amino_acids ref` pVACseq `sys.exit`s ("mismatch between the actual wildtype amino acid sequence ... Did you use the same reference build version for VEP ...").
7. **Positions:** VEP `Protein_position` is 1-based; pVACseq converts `position = int(protein_position) - 1`; `position_out_of_bounds` = `position > len(seq)-1`.
8. **Novelty filter:** if every k-mer of the mutant window already occurs in the wild-type window, or either window is shorter than k, the variant is skipped. Invalid characters `*`, `X`, `?` are trimmed from window ends (`trim_sequence`); selenocysteine `U` (not in `supported_amino_acids()`) -> "Skipping entry".
9. **Frameshift (reference for NEO-FRAMESHIFT-001, not this unit):** `Frameshift.pm` builds `before_var_seq + feature_seq + after_var_seq`, appends `three_prime_utr->seq` if present, translates with the transcript codon table (`$tr->slice->get_all_Attributes('codon_table')`, default 1) and cuts at the first `*` (`s/\*.*//`). `Downstream.pm` (Ensembl VEP plugin, opened at https://raw.githubusercontent.com/Ensembl/VEP_plugins/main/Downstream.pm, 153 lines) does the same and reports `ProteinLengthChange`; "changes in splicing are not predicted ... Any variants with a splice site consequence type are ignored."
10. **Default transcript policy:** `top_score_filter.py` line 57-61 help: `--transcript-prioritization-strategy` takes `'canonical'` ("variants on a Ensembl canonical transcript"), `'mane_select'` ("MANE select transcript"), `'tsl'` ("transcript support level ... matches the --maximum-transcript-support-level cutoff"), default `['canonical', 'mane_select', 'tsl']` (a transcript satisfying ANY of the selected criteria is kept).

### S3. Ensembl ensembl-variation: TranscriptVariationAllele.pm and VariationEffect.pm (VEP's coding-consequence logic)

**URLs (opened):**
- https://raw.githubusercontent.com/Ensembl/ensembl-variation/main/modules/Bio/EnsEMBL/Variation/TranscriptVariationAllele.pm (2933 lines)
- https://raw.githubusercontent.com/Ensembl/ensembl-variation/main/modules/Bio/EnsEMBL/Variation/Utils/VariationEffect.pm (1710 lines)
- https://jun2026.archive.ensembl.org/info/docs/tools/vep/vep_formats.html (output-field definitions; redirect from www.ensembl.org)

**Retrieved by:** `curl` raw.githubusercontent.com (200); WebFetch for the docs page.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation: the code that defines VEP/Ensembl semantics); docs page rank 2.

**Key Extracted Points:**

1. **Codon / peptide of an allele** (`codon`, `peptide` subs): `codon_cds_start = translation_start*3 - 2`, `codon_cds_end = translation_end*3`; codon = slice of the *alternate CDS* (`_get_alternate_cds`) of length `codon_len + (allele_len - vf_nt_len)`. Peptide: whole codons translated with the transcript's codon table (`$tv->_codon_table`, mitochondrial uses a different table); "allow for partial codons - split the sequence into whole and partial e.g. AAAGG split into AAA and GG": the partial tail is not translated and **`X` is appended** (`if($partial_codon && $pep ne '*') { $pep .= 'X' }`). Empty codon -> `-`.
2. **start_lost:** requires overlap with the start codon; for SNV/MNV: `translation_start == 1` and `alt_pep` neither ends nor begins with `ref_pep` (insertions that keep ATG are not start-lost); `return 0 unless $alt_pep && $alt_pep ne 'X'`.
3. **stop_lost:** `return 0 if partial_codon`; `ref_pep =~ /\*/ and alt_pep !~ /\*/` (alt peptide must not be `X`).
4. **stop_retained:** `return 0 if partial_codon; return 0 if stop_lost`; for same-length changes `ref_eq_alt_sequence` (alt codon still translates to the same peptide, e.g. TGA->TAA).
5. **stop_gained:** `alt_pep =~ /\*/ and ref_pep !~ /\*/` (and not stop_retained, not stop_lost).
6. **synonymous:** `alt_pep eq ref_pep` and not stop_retained, not start_retained, no `X`.
7. **missense:** ref_pep defined, `ref_pep ne alt_pep`, equal lengths, and NOT start_lost, stop_lost, stop_gained, partial_codon, stop_retained.
8. **partial_codon:** `last_codon_length = cds_length - (codon_cds_start-1); partial = (last_codon_length < 3 and > 0)`: the variant sits in a trailing incomplete codon of a CDS whose length is not a multiple of 3.
9. **HGVS p. extension count (`_stop_loss_extra_AA`, sub at line 2477):** non-frameshift stop-loss: `extra_aa = $+[0] - 1 - $ref_len` where `$+[0]` is the 1-based index of the first `*` in the translation of the alternate CDS (through the 3' UTR) and `$ref_len` the length of the reference peptide (without stop). HGVS string `p.Ter<pos><AltAA>extTer<extra_aa>` (lines 1915-1926, 1974-1977). If the alternate translation has no `*`, `undef` is returned (no count).
10. **VEP output fields (docs):** "Codon change: the alternative codons with the variant base in upper case"; `Amino_acids` "Reference and variant amino acids"; `Protein_position` "relative position of amino acid in protein"; `CDS_position` "relative position of base pair in coding sequence"; "Empty values are denoted by '-'".

### S4. varcode 15.14.1 + pyensembl 2.47.0 (openvax) — reference implementation AND runnable oracle

**URLs:** https://pypi.org/project/varcode/ , https://pypi.org/project/pyensembl/ (installed from PyPI, source read from the installed wheel `site-packages/varcode/effects/{coding_effects,translate,start_loss,transcript_helpers,selenocysteine,codon_tables}.py`). github.com/openvax/varcode returned 403 to curl; the PyPI wheel is the same source.
**Retrieved by:** `python3 -m venv v1 && v1/bin/pip install varcode pyensembl` (Python 3.13.18; resolved: varcode 15.14.1, pyensembl 2.47.0, gtfparse 3.4.7, pyfaidx 0.9.4, pandas 3.1.2, numpy 2.5.5, datacache 2.0.0, serializable 1.8.9) — **install works**.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation; used as oracle in U2, never as the sole basis of a rule)

**Key Extracted Points:**

1. **Stop-loss (`StopLoss` class + `translate_in_frame_mutation`):** if the mutated codons contain no stop and the reference stop codon was disrupted, the 3' UTR (spliced) is appended **truncated to a multiple of 3**, scanned for the first in-frame stop (`find_first_stop_codon`); mutant codons += UTR up to (not including) the first UTR stop; if the UTR has no in-frame stop the whole truncated UTR is used (read-through to the transcript end, `using_three_prime_utr=True`). `short_description` of a stop-loss = `p.*<pos><aaAlt>` e.g. `p.*143QAGASVAVPPARWASQRALLPSLHRPFLVFE (stop-loss)`.
2. **Start-loss (`start_loss.py`):** "Retain nucleotide context without inferring a new translation initiation site"; "Literal translation from the old frame is not a known mutant protein" -> `mutant_protein_sequence=None`; short_description `p.M1? (start-loss)`.
3. **Non-ATG annotated start:** `translate()` — "non-AUG initiation codons (e.g. CUG leucine start codons) are normalized to 'M' when translating from an annotated start codon"; raises `ValueError("Expected first codon ... to be start codon")` when the first codon is not in the table's start codons.
4. **Codon tables:** `codon_tables.py` — table chosen per contig; `is_mitochondrial_contig` over names {chrM, MT, ...}; mitochondrial -> NCBI table 2 (AGA/AGG stops, TGA=Trp, ATA=Met).
5. **Incomplete CDS:** `has_complete_coding_sequence` = pyensembl `complete` (start and stop codon annotated) or stop codon completed by polyadenylation (six human MT genes MT-ND1, -ND2, -CO3, -ND3, -ND4, -CYB end in T/TA; poly(A) supplies the A's of TAA; `poly_a_completion` appends `"A" * (-len % 3)`); non-complete protein-coding transcripts are not given coding effects.
6. **Selenocysteine:** `selenocysteine.py` — Ensembl marks Sec as `U` in the reference protein; special handling to keep annotated UGA codons surviving in the mutant cDNA.
7. **Offline operation (important for U2):** `pyensembl.Genome(reference_name, annotation_name, gtf_path_or_url, transcript_fasta_paths_or_urls, protein_fasta_paths_or_urls)` indexed a 98-line local GTF subset + cDNA/peptide FASTA subset (4 transcripts) entirely offline (`PYENSEMBL_CACHE_DIR` set to a scratch directory; `Genome.index()` took seconds). varcode `Variant(contig, start_1based, ref, alt, genome=g)`; `.effects().top_priority_effect()` gives `.short_description`, `.aa_ref`, `.aa_alt`, `.aa_mutation_start_offset` (0-based), `.mutant_protein_sequence`. The genome FASTA is NOT needed by varcode (it uses cDNA FASTA + GTF); the C# unit builds from genome FASTA + GTF, so CDS equality with the Ensembl cDNA/protein FASTA is an independent check (see Dataset D1).

### S5. GFF3 specification (Sequence Ontology)

**URL:** https://raw.githubusercontent.com/The-Sequence-Ontology/Specifications/master/gff3.md (870 lines; GFF3 v1.26)
**Retrieved by:** `curl` (200), read the sections Description of the Format, The Canonical Gene, Pathological Cases.
**Accessed:** 2026-12-23
**Authority rank:** 1 (the format standard)

**Key Extracted Points:**

1. **Coordinates:** "positive 1-based integer coordinates ... Start is always less than or equal to end."
2. **Strand:** `+`, `-`, `.`, `?`.
3. **Phase:** "For features of type 'CDS', the phase indicates where the next codon begins relative to the 5' end (where the 5' end of the CDS is relative to the strand of the CDS feature) of the current CDS feature. ... for CDS features on the plus strand [5' end] is the feature's start and ... on the minus strand is the feature's end. The phase is one of the integers 0, 1, or 2, indicating the number of bases forward from the start of the current CDS feature the next codon begins." "The phase is REQUIRED for all CDS features." Phase is not frame.
4. **Start/stop inside CDS (GFF3 convention):** NOTE 5 of The Canonical Gene: "The START and STOP codons are included in the CDS. That is, if the locations of the start and stop codons are known, the first three base pairs of the CDS should correspond to the start codon and the last three correspond the stop codon."
5. **UTRs implied:** NOTE 3: "UTRs, splice sites and translational start and stop sites. These are implied by the combination of exon and CDS". Example gene EDEN: alternative start sites of the same mRNA give different first-CDS phase (`CDS 5000 5500 + 1`).
6. **Hierarchy:** exon/CDS `Parent=` the mRNA; an exon may have several parents (`Parent=mRNA00001,mRNA00002`).
7. **Pathological cases** include a ribosomal frameshift / trans-spliced transcripts / programmed frameshift ("The CDS segment that represent the new reading frame will always has a phase of 0") — documented non-supported cases (A5).

### S6. GENCODE / Ensembl GTF format and tags

**URLs (opened):** https://www.gencodegenes.org/pages/data_format.html ; https://www.gencodegenes.org/pages/tags.html ; the real Ensembl release-116 GTF (Dataset D1) as ground truth for the CDS/stop_codon convention.
**Retrieved by:** WebFetch (docs); `curl` + `zcat` of `https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gtf.gz` (genome-build GRCh38.p14, genebuild-last-updated 2025-11).
**Accessed:** 2026-12-23
**Authority rank:** 2 (official format documentation) / data file = primary data

**Key Extracted Points:**

1. **Feature types:** `{gene, transcript, exon, CDS, UTR, start_codon, stop_codon, Selenocysteine}`; Ensembl GTF additionally `five_prime_utr`, `three_prime_utr`. Column 8 "genomic phase (for CDS features)" `{0,1,2,.}`.
2. **Stop codon is OUTSIDE the CDS in GENCODE/Ensembl GTF** (differs from the GFF3 convention, S5 point 4). Verified on real data (release 116, BRAF ENST00000646891, minus strand): `CDS 140734600-140734770 phase 0` + `stop_codon 140734597-140734599`; the 3'UTR line starts right after: `three_prime_utr 140730665-140734596`. HBA2 (plus): `CDS 173472-173597` + `stop_codon 173598-173600`. The start codon IS inside the first CDS exon (`start_codon 140924701-140924703` within `CDS 140924566-140924703`). Therefore the CDS length of a GTF transcript excludes the stop codon, and the builder must append `stop_codon` bases (or read the 3 bases after the CDS end in transcript sense) to obtain the full CDS.
3. **Tags:** `cds_start_NF`: "the coding region start could not be confirmed"; `cds_end_NF`: "the coding region end could not be confirmed"; `mRNA_start_NF` / `mRNA_end_NF` analogous; `seleno`: "contains a selenocysteine"; `non_ATG_start`: "the CDS has a non-ATG start and its validity is supported by publication or conservation"; `MANE_Select`: "the transcript belongs to the MANE Select data set"; `Ensembl_canonical`: "most representative transcript of the gene ... the MANE_Select transcript if there is one, or a transcript chosen by an Ensembl algorithm otherwise"; `basic`: "identifies a subset of representative transcripts"; `readthrough_transcript`. The real GTF writes the tags as repeated `tag "..."` attributes (e.g. `tag "CCDS"; tag "gencode_basic"; tag "gencode_primary"; tag "MANE_Select"; tag "Ensembl_canonical";`), `transcript_support_level "1 (assigned to previous version 8)"`.
4. **Ensembl GTF attribute set (observed):** `gene_id, gene_version, transcript_id, transcript_version, gene_name, transcript_biotype, exon_number, ccds_id, transcript_support_level`.

### S7. MANE (Matched Annotation from NCBI and EMBL-EBI) — transcript choice

**URLs (opened):** https://www.ncbi.nlm.nih.gov/refseq/MANE/ (definitions, WebFetch); https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz (curl + zcat, v1.5).
**Accessed:** 2026-12-23
**Authority rank:** 2 (official resource of the primary paper Morales et al. 2022, Nature 604:310, doi:10.1038/s41586-022-04558-8 — the paper itself was not opened, S11)

**Key Extracted Points:**

1. "The MANE Select set consists of one transcript at each locus across the genome ... that is representative of biology at that locus ... useful as a universal standard for clinical reporting"; "MANE Plus Clinical ... additional transcripts for genes where MANE Select alone is not sufficient".
2. Summary-file rows (MANE v1.5, GRCh38): BRAF `NM_004333.6 / NP_004324.2 / ENST00000646891.2 / ENSP00000493543.1 MANE Select`; (BRAF `NM_001374258.1 / ENST00000644969.2` is MANE Plus Clinical); KRAS `NM_004985.5 / NP_004976.2 / ENST00000311936.8 / ENSP00000308495.3 MANE Select` (`NM_033360.4 / ENST00000256078.10` MANE Plus Clinical); TP53 `NM_000546.6 / NP_000537.3 / ENST00000269305.9 / ENSP00000269305.4 MANE Select`; HBA2 `NM_000517.6 / NP_000508.1 / ENST00000251595.11 / ENSP00000251595.6 MANE Select`.
3. All four Ensembl-116 transcripts of Dataset D1 carry `tag "MANE_Select"; tag "Ensembl_canonical"` in the GTF.

### S8. NCBI genetic codes

**URL:** https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes (WebFetch, accessed 2026-12-23); Biopython `Bio/Data/CodonTable.py` (https://raw.githubusercontent.com/biopython/biopython/master/Bio/Data/CodonTable.py, curl) as second witness.
**Authority rank:** 1/2 (NCBI is the maintainer of the standard tables); Biopython rank 3.

**Key Extracted Points:**

1. **Table 1 (Standard):** stops TAA, TAG, TGA; "Initiation Codon: AUG"; "Alternative Initiation Codons: In rare cases, translation in eukaryotes can be initiated from codons other than AUG." Biopython table 1 `start_codons=["TTG","CTG","ATG"]`.
2. **Table 2 (Vertebrate Mitochondrial):** differences from the standard code: AGA and AGG = Ter (instead of Arg), AUA = Met (instead of Ile), UGA = Trp (instead of Ter); stops TAA, TAG, AGA, AGG; Biopython `start_codons=["ATT","ATC","ATA","ATG","GTG"]`; NCBI lists "Homo: AUA, AUU" as alternative initiators.
3. Selenocysteine (UGA recoding) is not part of the code tables; GENCODE marks it by the `Selenocysteine` feature / `seleno` tag and Ensembl by `U` in the protein FASTA (S6, S4 point 6).

### S9. Ensembl release-116 reference data (ground-truth dataset source)

**URLs (all fetched with curl, HTTP 200, ftp.ensembl.org is reachable):**
`https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.chr.gtf.gz`, `.../fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz`, `.../fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz`, `.../fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.chromosome.{7,12,16,17}.fa.gz`.
**Authority rank:** 1 for data (the reference annotation itself); used as "truth for the wild-type CDS/protein" (our independently assembled CDS translation equals the Ensembl peptide, Dataset D1).
SHA-256 (as downloaded 2026-12-23): GTF `f101fe4b1a350deaf26ab04bb565ba3e638e467fdc14c5c20b989b03edc87e05`; cdna.all `683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1`; pep.all `9b43da92651b35814597af6a8b18f500b768679a49fa4678224f384917ce7668`. Subsets used for the oracle (4 transcripts): `mini.gtf` `d4c6df70e1e95eda2d9aab39a6fa133f62cdffa19b5a5c207664cb46b172d375`, `mini.cdna.fa` `d882918aa98cfec43eebd372aa4761a1f0b5986a37c64270e08e3edd9aff9200`, `mini.pep.fa` `63d287dd9151cedd93c58f052469816f8a28471a274b104168f8eb8d7561db7c`.
Network note: `ftp.ensembl.org`, `ftp.ncbi.nlm.nih.gov` (MANE), `hgdownload.soe.ucsc.edu`, `raw.githubusercontent.com`, `pypi.org` answered 200 to curl; `github.com` HTML (403), `hgvs-nomenclature.org` via curl (no answer; WebFetch works), Wiley (403), AACR (403), Springer (redirect to IdP) did not.

### S10. Hb Constant Spring literature check (HBA2 stop-loss)

**URL:** https://globin.bx.psu.edu/html/huisman/thals/VI-a.html (Huisman, Globin Gene Server "Nondeletional alpha-thalassemia alleles"; WebFetch, accessed 2026-12-23). Search results (WebSearch, not opened further) point to ClinVar/OMIM/ARUP pages that describe the same allele; only the Huisman page was opened.
**Authority rank:** 4 (secondary curated database) — used only for a cross-check, the formula/rule is from S1/S3.
**Key points:** "alpha142, TAA->CAA"; "carboxy terminus was extended by 31 amino acid residues". Legacy Hb numbering counts the mature chain (initiator Met removed), so the literature codon "142" is **codon 143 = c.427-429** in HGVS numbering (Met1 = 1); the current HGVS name is therefore `p.Ter143GlnextTer31` (see D3), not `p.Ter142GlnextTer31` (the string in the task brief; no opened source uses "Ter142GlnextTer31" — see ASSUMPTION list: none needed, the number is *derived* from CDS length 429 nt incl. stop = 143 codons).

### Unreachable sources (NOT cited as evidence)

| Source | What was tried | Result |
|--------|----------------|--------|
| S1b. den Dunnen et al. 2016, Hum Mutat 37:564, doi:10.1002/humu.22981 | WebFetch of `onlinelibrary.wiley.com/doi/full/10.1002/humu.22981`; PMC/Europe PMC are blocked per task note | HTTP 403. Content replaced by the live specification S1. |
| S2b. Hundal et al. 2020, Cancer Immunol Res 8:409, doi:10.1158/2326-6066.CIR-19-0401 | WebFetch of the AACR article | HTTP 403. The tool's source code (S2) is the evidence. |
| S11. Morales et al. 2022, Nature 604:310, doi:10.1038/s41586-022-04558-8 | WebFetch of Springer link (redirect to IdP); WebSearch gave only abstract-level snippets (not opened) | Not opened. NCBI MANE page and MANE summary file (S7) used instead. |
| github.com/openvax/varcode HTML | curl | 403; replaced by the PyPI wheel (S4). |
| rosalind.info, en.wikipedia.org, ncbi.nlm.nih.gov/pmc, europepmc | blocked per task note | not attempted. |
| ClinVar / OMIM pages for BRAF V600E, HBA2 | WebSearch results listed them; not opened | not cited. |

---

## Documented Corner Cases and Failure Modes

### From HGVS (S1)
1. **Nonsense = substitution, not deletion/frameshift:** `p.Trp24Ter` / `p.Trp24*`; immediate stop is never `fs`.
2. **Silent:** `p.Cys188=` for a changed codon that keeps the amino acid (synonymous); `p.=` for the whole protein.
3. **Start codon loss:** unknown protein consequence -> `p.Met1?` (or `p.(Met1?)` if predicted); `p.0` / `p.0?` = no protein.
4. **Stop-loss:** `p.Ter<n><AA>extTer<k>`; if no new stop in the shifted frame `extTer?`.
5. **Adjacent changes:** consecutive amino acids changed in one allele -> `delins`, not two brackets; non-adjacent -> separate.
6. **Position numbering:** protein numbering starts at the initiator Met = 1.

### From pVACtools (S2)
1. **Dropped classes:** start_lost, stop_retained, stop_lost (no resolve branch), synonymous, nonsense -> no peptides. (Seqeron differs on purpose for stop-loss: the unit builds the mutant protein, S3/S4 define the extension; peptide windows over a stop-loss tail are legal downstream input.)
2. **Reference mismatch is fatal** in pVACseq (exit) -> Seqeron: throw / `ReferenceMismatch` result, never silently proceed.
3. **Internal stop in the wild-type protein** (polymorphic_pseudogene) -> skip.
4. **Selenocysteine `U` / `X` / `*` / `?`** in a window -> trimmed/skipped.
5. **Window clamping** at protein ends keeps window length (shifts the window).
6. **No novel epitope** (every mutant k-mer already in the wild-type window) -> variant dropped (already documented in `GenerateNeoantigenPeptides`).

### From VEP (S3)
1. **Partial terminal codon** (CDS length not a multiple of 3): partial codon is not translated, `X` appended; stop_lost / stop_retained are 0 for a partial codon; missense excluded.
2. **start_lost is false** if the variant keeps the start codon in the alternate peptide (insertion before/after ATG).
3. **Stop codon read-through** counts to the first `*` of the alternate CDS translated through the 3' UTR; `undef` if none.
4. **Splice-site variants** are not modelled for peptide change (Frameshift/Downstream plugins skip them).
5. **Mitochondrial** transcripts use a different codon table.

### From varcode (S4)
1. **UTR truncation:** 3' UTR is truncated to a multiple of 3 before scanning for the next stop; a UTR without in-frame stop is consumed to the end (`using_three_prime_utr`).
2. **Start-loss gives no mutant protein.**
3. **Incomplete transcripts** (no start or stop codon annotated) get no coding effect; six MT transcripts have stop completed by poly(A).
4. **Non-ATG annotated start** is shown as `M`.
5. **Selenocysteine** needs special handling (UGA retained as Sec) — not reproducible without the Sec annotation.

### From GFF3/GTF (S5, S6)
1. **GFF3 CDS includes the stop codon; GENCODE/Ensembl GTF does not.** The builder must detect/choose: take GTF `stop_codon` features if present; if absent, a CDS whose last codon is a stop already contains it (GFF3).
2. **Phase of the first CDS exon** may be non-zero (`cds_start_NF`, GFF3 EDEN.3 example): the first `phase` bases belong to the codon of the (unannotated) upstream part and are skipped at the 5' end of the CDS (GFF3 phase definition).
3. **Strand `-`:** the 5' end of a CDS exon is its `End`; exons are joined in transcript order (descending genomic) and reverse-complemented.
4. **`cds_end_NF`/missing stop codon:** CDS ends without stop; protein has no terminal `*`; length may not be a multiple of 3.
5. **Exon with several parents (GFF3) / repeated `tag` attributes (GTF)** must be resolved per transcript.

---

## Test Datasets

### Dataset D1: Ensembl 116 / GRCh38 MANE-Select transcripts (real annotation, independent truth for wild-type CDS and protein)

**Source:** S9 + S6 (GTF lines); reproducible with `zcat Homo_sapiens.GRCh38.116.chr.gtf.gz | grep 'transcript_id "ENST...."'`. GTF coordinates are 1-based inclusive, genomic. "CDS" excludes the stop codon (Ensembl GTF).
**Independent check performed in this session:** for each transcript the CDS (sorted CDS + stop_codon features, joined in transcript order, reverse-complemented on `-`) from the Ensembl `dna.chromosome` FASTA was translated (standard table) and the stop removed; result **equals the Ensembl `pep.all.fa` sequence** for all four (BRAF 766 aa, KRAS 188 aa, TP53 393 aa, HBA2 142 aa).

| Gene | Transcript (Ensembl 116 / MANE v1.5) | Chr:strand | Exons (n) | CDS (nt incl. stop) | Protein (aa) | 5'/3' notes |
|------|--------------------------------------|-----------|-----------|--------------------|--------------|-------------|
| BRAF | ENST00000646891.2 = NM_004333.6 (NP_004324.2) | 7:- (transcript 140730665-140924929) | 18 | 2301 | 766 | start_codon 140924701-140924703; stop_codon 140734597-140734599 |
| KRAS | ENST00000311936.8 = NM_004985.5 (NP_004976.2) | 12:- (25205246-25250929) | 5 (4 coding) | 567 | 188 | start_codon 25245382-25245384; stop_codon 25209795-25209797; 3'UTR 25205246-25209794 |
| TP53 | ENST00000269305.9 = NM_000546.6 (NP_000537.3) | 17:- (7668421-7687490) | 11 | 1182 | 393 | start_codon 7676592-7676594; stop_codon 7669609-7669611 |
| HBA2 | ENST00000251595.11 = NM_000517.6 (NP_000508.1) | 16:+ (172876-173710) | 3 | 429 | 142 | start_codon 172913-172915; stop_codon 173598-173600; 3'UTR 173601-173710 (110 nt); cDNA 576 nt |

CDS features (genomic, GTF, 1-based inclusive; phase column in brackets where it is not 0):

- **BRAF (18 CDS exons, `-`; listed genomic ascending, transcript order is the reverse):** 140734600-140734770, 140739812-140739946, 140749287-140749418, 140753275-140753393, 140754187-140754233, 140776912-140777088, 140777991-140778075, 140781576-140781693, 140783021-140783157, 140787548-140787584, 140794308-140794467, 140800362-140800481, 140801412-140801560, 140807960-140808062, 140808892-140808995, 140834609-140834872, 140850111-140850212, 140924566-140924703. Phases (GTF) in genomic descending order starting at the start-codon exon: 0,0,0,0,1,0,1,1,0,2,0,2,1,1,2,0,0,0 (each CDS exon `phase` is the number of bases to skip; non-zero phases occur, e.g. `140807960-140808062 phase 1`, `140783021-140783157 phase 2`).
- **KRAS:** 25245274-25245384 (111 nt, phase 0, contains start_codon), 25227234-25227412 (179 nt, phase 0), 25225614-25225773 (160 nt, phase 1), 25209798-25209911 (114 nt, phase 0; stop_codon 25209795-25209797 outside). Codon 97 (c.289-291, AGA) is split across the exons 25227234-25227412 and 25225614-25225773.
- **TP53:** 7676521-7676594 (start_codon 7676592-7676594), 7676382-7676403, 7675994-7676272, 7675053-7675236, 7674859-7674971, 7674181-7674290, 7673701-7673837, 7673535-7673608, 7670609-7670715, 7669612-7669690 (stop_codon 7669609-7669611).
- **HBA2:** 172913-173007 (95 nt incl. start), 173125-173329 (205 nt, phase 1), 173472-173597 (126 nt, phase 0), stop_codon 173598-173600.

Wild-type sequences (derived above, verified equal to Ensembl pep.all):
- KRAS CDS 1-60: `ATGACTGAATATAAACTTGTGGTAGTTGGAGCTGGTGGCGTAGGCAAGAGTGCCTTGACG`; protein 1-30 `MTEYKLVVVGAGGVGKSALTIQLIQNHFVD`; codon 12 = c.34-36 `GGT`, codon 13 = c.37-39 `GGC`.
- BRAF protein 590-610 `VKIGDFGLATVKSRWSGSHQF` (V600 is residue 11 of that slice); c.1787-1805 neighbourhood: codons 595-605 = `TTTGGTCTAGCTACAGTGAAATCTCGATGGAGT` (= F G L A T **V** K S R W S, codon 600 `GTG` = c.1798-1800).
- TP53 codon 175 `CGC` (c.523-525), 213 `CGA` (c.637-639), 248 `CGG` (c.742-744), 273 `CGT` (c.817-819); protein 210-216 `NTFRHSV`.
- HBA2 codons 135-142 `ACC GTG CTG ACC TCC AAA TAC CGT` = `TVLTSKYR`, then stop `TAA` (c.427-429, codon 143), then 3'UTR.

### Dataset D2: SNV/MNV ground-truth table (oracle = varcode 15.14.1 / pyensembl 2.47.0 on the Dataset D1 GTF + cDNA + pep subset, run in this session; genomic positions GRCh38 1-based, ref/alt on the PLUS strand = VCF convention; "HGVS (derived)" = the HGVS S1 syntax applied to the oracle result; extension count by S3 point 9)

| # | Gene / transcript | c. change | VCF (GRCh38) chr:pos REF>ALT | Codon (transcript sense) | Oracle effect (varcode `short_description`) | Expected HGVS p. (3-letter) | Mutant protein |
|---|-------------------|-----------|------------------------------|--------------------------|--------------------------------------------|----------------------------|----------------|
| 1 | BRAF ENST00000646891 | c.1799T>A | 7:140753336 A>T | GTG>GAG | `p.V600E` (Substitution) | p.Val600Glu | length 766; varcode slice from residue 595: `FGLATEKSRWSGSHQFEQLSGSILWMAPEVIRMQDKNPYSFQSDV`; residue 600 = E (WT residues 595-605 `FGLATVKSRWS`) |
| 2 | KRAS ENST00000311936 | c.35G>A | 12:25245350 C>T | GGT>GAT | `p.G12D` | p.Gly12Asp | length 188; 1-... `MTEYKLVVVGADGVGKSALTIQLIQNHFVD...`; slice 7-51 `VVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETC` |
| 3 | KRAS | c.34G>T | 12:25245351 C>A | GGT>TGT | `p.G12C` | p.Gly12Cys | length 188; slice `VVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETC` |
| 4 | TP53 ENST00000269305 | c.524G>A | 17:7675088 C>T | CGC>CAC | `p.R175H` | p.Arg175His | length 393 |
| 5 | TP53 | c.743G>A | 17:7674220 C>T | CGG>CAG | `p.R248Q` | p.Arg248Gln | length 393 |
| 6 | TP53 | c.818G>A | 17:7673802 C>T | CGT>CAT | `p.R273H` | p.Arg273His | length 393 |
| 7 | TP53 | c.637C>T | 17:7674894 G>A | CGA>TGA | `p.R213*` (PrematureStop) | p.Arg213Ter (= p.Arg213*) | length 212 (WT prefix 1-212, no residue 213) |
| 8 | KRAS | c.36T>C | 12:25245349 A>G | GGT>GGC | `p.G12=` (Silent) | p.Gly12= | length 188, identical to WT |
| 9 | BRAF | c.2300G>A | 7:140734598 C>T | TGA>TAA (stop retained) | `p.767=` (Silent) | p.Ter767= | length 766, identical to WT |
| 10 | BRAF | c.1A>G | 7:140924703 T>C | ATG>GTG | `p.M1? (start-loss)` | p.Met1? | none (no mutant protein inferred) |
| 11 | KRAS | c.1A>G | 12:25245384 T>C | ATG>GTG | `p.M1? (start-loss)` | p.Met1? | none |
| 12 | TP53 | c.1A>G | 17:7676594 T>C | ATG>GTG | `p.M1? (start-loss)` | p.Met1? | none |
| 13 | HBA2 ENST00000251595 | c.427T>C | 16:173598 T>C | TAA>CAA (stop-loss, Hb Constant Spring) | `p.*143QAGASVAVPPARWASQRALLPSLHRPFLVFE (stop-loss)` | p.Ter143GlnextTer31 (legacy Hb numbering `Ter142`) | length 173 = 142 + 31; tail from codon 143: `QAGASVAVPPARWASQRALLPSLHRPFLVFE` (31 residues, first = Gln), stop at residue 174 |
| 14 | KRAS | c.565T>C | 12:25209797 A>G | TAA>CAA | `p.*189QIQFVLFS (stop-loss)` | p.Ter189GlnextTer8 | length 196; tail `QIQFVLFS` |
| 15 | BRAF | c.2299T>C | 7:140734599 A>G | TGA>CGA | `p.*767RNK (stop-loss)` | p.Ter767ArgextTer3 | length 769; tail `RNK` |
| 16 | TP53 | c.1180T>C | 17:7669611 A>G | TGA>CGA | `p.*394RHSPLLVPH (stop-loss)` | p.Ter394ArgextTer9 | length 402; tail `RHSPLLVPH` |
| 17 | KRAS MNV | c.35_37delinsACA (GTG>ACA) | 12:25245348 CAC>TGT | GGT GGC > GAC AGC | `p.GG12DS` (ComplexSubstitution) | p.Gly12_Gly13delinsAspSer (S1 pt 9) | length 188 |
| 18 | KRAS MNV | c.35_36GT>AC | 12:25245349 AC>GT | GGT>GAC | `p.G12D` | p.Gly12Asp | length 188 |
| 19 | KRAS MNV (codon boundary) | c.36_37TG>CA | 12:25245348 CA>TG | GGT>GGC (syn) + GGC>AGC | `p.G13S` | p.Gly13Ser (codon 12 synonymous) | length 188 |
| 20 | KRAS MNV nonsense | c.34_36GGT>TGA | 12:25245349 ACC>TCA | GGT>TGA | `p.G12*` (PrematureStop) | p.Gly12Ter | length 11 |
| 21 | BRAF MNV | c.1798_1799GT>AA | 7:140753336 AC>TT | GTG>AAG | `p.V600K` | p.Val600Lys | length 766 |
| 22 | KRAS (split codon, exon junction) | c.290G>A | 12:25227234 C>T | AGA>AAA (codon 97 spans exons) | `p.R97K` | p.Arg97Lys | length 188 |
| 23 | KRAS (split codon, other exon) | c.291A>T | 12:25225773 T>A | AGA>AGT | `p.R97S` | p.Arg97Ser | length 188 |
| 24 | KRAS | c.289A>C | 12:25227235 T>G | AGA>CGA | `p.R97=` (Silent) | p.Arg97= | length 188 |
| 25 | KRAS (last base of CDS exon 1) | c.111G>T | 12:25245274 C>A | GAG>GAT | `p.E37D` | p.Glu37Asp | length 188 |
| 26 | KRAS (first base of CDS exon 2) | c.112G>A | 12:25227412 C>T | GAT>AAT | `p.D38N` | p.Asp38Asn | length 188 |

Notes on the table: VCF REF/ALT are the reverse complement of the transcript-sense alleles for the `-` strand genes (BRAF, KRAS, TP53); HBA2 is `+` strand. The BRAF/KRAS/TP53 hotspot genomic positions are the real GRCh38 hot-spot coordinates produced from the CDS->genome mapping of the Ensembl 116 GTF (checked against FASTA: the reference base at each position equals the expected one — the script asserted `cdsseq[c-1] == ref`). Mutant-protein lengths and slices are varcode's `mutant_protein_sequence`.
The oracle's "ext" number is not printed by varcode; it was derived as `len(mutant_protein) - len(WT_protein)` = 31, 8, 3, 9 and is identical to VEP's rule `first_stop_index - 1 - ref_len` (S3 pt 9): e.g. HBA2 alt translation first `*` at 1-based residue 174 -> `174 - 1 - 142 = 31`.

Oracle reproduction recipe (for U2): (1) venv with `pip install varcode pyensembl`; (2) `export PYENSEMBL_CACHE_DIR=<scratch>`; (3) subset the release-116 GTF to the transcript lines of the 4 transcripts plus their `gene` lines (98 lines), subset `cdna.all.fa` and `pep.all.fa` by transcript id; (4) `Genome(reference_name='GRCh38', annotation_name='mini116', gtf_path_or_url=..., transcript_fasta_paths_or_urls=[...], protein_fasta_paths_or_urls=[...]); g.index()`; (5) `Variant(chrom, pos, ref, alt, genome=g).effects().top_priority_effect()`. Note `Variant(..., ensembl=g)` of older varcode releases is `genome=g` in 15.14.1. Works fully offline once the FASTA/GTF subsets exist; the full Ensembl files are fetchable from ftp.ensembl.org.

### Dataset D3: pVACtools window rule worked cases (hand computation from S2 points 4-6, k = 9, flank = 8)

| Case | Input | Expected |
|------|-------|----------|
| mid-protein missense | WT protein length L >= 17+, 0-based position `p` with `p >= 8` and `L-1-p >= 8`, WT residue `a`, mutant `b` | WT window = `wt[p-8 : p+9]` (17 aa), mutation offset 8, mutant window = same with residue `p` replaced by `b` |
| near N-terminus | `p < 8` | WT window = `wt[:17]`, offset = `p` |
| near C-terminus | `L-1-p < 8` | WT window = `wt[L-17:]`, offset = `17 - (L-1-p) - 1` |
| stop gained | mutant AA contains `*` | mutant window = `wt_window[:offset]` (no residue at/after the stop) -> no novel epitope, variant dropped |
| BRAF V600E, k=9 | WT protein of D1, 1-based residue 600, flank 8 | WT window = residues 592-608 = `IGDFGLATVKSRWSGSH` (17 aa, V600 at offset 8); mutant window `IGDFGLATEKSRWSGSH` (computed from the Ensembl 116 protein) |

---

## Coordinate conventions

- **VCF / `VariantAnnotator.Variant.Position`:** 1-based, `Reference`/`Alternate` on the forward (plus) strand of the reference; indel REF/ALT are left-padded (VCF 4.x); the repo's `VariantAnnotator.PredictFunctionalImpact` documents "1-based position; forward-strand alleles".
- **GFF3 / GTF:** 1-based, closed intervals `[Start, End]`, `Start <= End` irrespective of strand (S5 pt 1); `GffRecord.Start/End` in `Seqeron.Genomics.IO` follow it; `Phase` is `int?` (0/1/2/null). Ensembl GTF: stop codon is a separate `stop_codon` feature outside the CDS; GFF3: inside the CDS (S5 pt 4 / S6 pt 2).
- **FASTA / `IndexedFasta.Fetch(name, start, end, reverseComplement)`:** documented in the repo as 1-based inclusive (htslib `fai_get_val`); no 0-based conversion is needed when the same 1-based GTF coordinates are passed.
- **Transcript sense:** minus-strand transcripts are assembled by taking exons in descending genomic order and reverse-complementing; "5' end of a CDS exon" = `End` on `-`, `Start` on `+`; the VCF alleles of a minus-strand gene must be reverse-complemented before comparing with transcript-sense CDS (the Dataset D2 table shows both).
- **CDS numbering (HGVS c.):** `c.1` = A of the start codon; `c.N` indexes the spliced CDS from the start codon through the stop codon (stop = last 3 nt). Protein numbering: initiator Met = 1 (HGVS, VEP `Protein_position`); VEP `Protein_position` is 1-based, pVACseq subtracts 1 for 0-based string slicing; varcode `aa_mutation_start_offset` is 0-based.
- **Peptide windows:** `OncologyAnalyzer.GenerateNeoantigenPeptides` uses `mutationPosition` 1-based and `StartPosition` 1-based, `MutationOffset` 0-based within the window.

---

## Proposed public API

Namespace `Seqeron.Genomics.Oncology`, file `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/Oncology/MutantProteinBuilder.cs` (the repo's Oncology project holds `OncologyAnalyzer.*.cs`; confirm the folder with the neighbours before U5). Static class, additive only; research-grade, alpha, not for clinical or diagnostic use.

**What exists and what is missing (read from `VariantAnnotator.cs`, `VariantAnnotator.Consequences.cs`, `GffParser.cs`):**
- `VariantAnnotator.Variant(Chromosome, Position, Reference, Alternate, Type, Quality, Id)` fits as the variant input (1-based, forward strand).
- `VariantAnnotator.Transcript(TranscriptId, GeneId, GeneName, Chromosome, Start, End, char Strand, Exons, CodingExons, int? CdsStart, int? CdsEnd)` carries genomic intervals only. It lacks: **CDS phase** per exon, **start_codon / stop_codon** coordinates, the explicit statement whether `CodingExons` includes the stop codon (the doc says "including the stop codon" — Ensembl GTF CDS does not, so the adapter must add the `stop_codon` feature), **cds_start_NF / cds_end_NF and `seleno`/`non_ATG_start`/`MANE_Select`/`Ensembl_canonical`/`transcript_support_level` tags**, biotype, and **any sequence** (cDNA, 5'/3' UTR). `TranscriptModel` (private inside `VariantAnnotator.Consequences.cs`) builds spliced sequence + peptide but is not public and does not extend through the 3' UTR. `PredictFunctionalImpact` gives consequence, `CodonChange`, `AminoAcidChange` (`E/V`), `CdsPosition`, `ProteinPosition`, `Codons` but NOT the mutant protein, and cannot name stop-loss extension length. Therefore the additive types below are needed; `PredictFunctionalImpact` is consumed as the cross-check of consequence/protein position (not re-implemented, DUP_MAP rule).
- `GffParser.Parse/BuildGeneModels` returns `GeneModel(Gene, Transcripts, Exons, CDS, UTRs)` as `GffRecord`s; `GffRecord.Phase` (int?), `Strand` (char), `AttributeValues` (repeated `tag`) exist, but `GeneModel` does not expose `start_codon`/`stop_codon` records (they would be in neither `CDS` nor `UTRs`); the builder needs them via `GffParser.FilterByType(records, "start_codon","stop_codon")`.
- `IndexedFasta.Fetch(name, start, end, reverseComplement)` (1-based) is the genome source; a plain in-memory `IReadOnlyDictionary<string,string>` overload is also needed for small tests (`FastaParser`).

Proposed types/members (names follow `OncologyAnalyzer` / `VariantAnnotator` neighbours):

```csharp
public static class MutantProteinBuilder
{
    // additive transcript-model type (CDS phase, start/stop codon, NF flags, tags); built from GFF3/GTF records
    public sealed record TranscriptModel(
        VariantAnnotator.Transcript Transcript,                     // exons / strand / coding exons
        IReadOnlyList<(int Start, int End, int Phase)> CdsParts,    // GTF/GFF3 CDS features with phase, genomic order
        (int Start, int End)? StartCodon,
        (int Start, int End)? StopCodon,                            // null if CDS already contains it (GFF3)
        bool CdsStartNotFound, bool CdsEndNotFound,                 // cds_start_NF / cds_end_NF
        IReadOnlySet<string> Tags,                                  // MANE_Select, Ensembl_canonical, seleno, ...
        string? Biotype, string? TranscriptSupportLevel);

    public static IReadOnlyList<TranscriptModel> LoadTranscripts(IEnumerable<GffParser.GffRecord> records);     // item 41
    public static TranscriptModel? SelectTranscript(IEnumerable<TranscriptModel> candidates, string policy = "mane_select"); // S2 pt 10 / S7

    public readonly record struct WildTypeTranscript(string TranscriptId, string Cds, string CdsWithStop, string Protein,
        string ThreePrimeUtr, bool Complete, string? Warning);
    public static WildTypeTranscript BuildWildType(TranscriptModel model, Func<string,int,int,string> fetch /* IndexedFasta.Fetch-like, 1-based */,
        GeneticCode? code = null);
    public static IReadOnlyDictionary<string,string> BuildProteome(IEnumerable<TranscriptModel> models, Func<string,int,int,string> fetch, GeneticCode? code = null); // gap item 41

    public enum MutantProteinStatus { Ok, Synonymous, StartLost, StopRetained, StopLost, Nonsense, NotCoding, ReferenceMismatch, Unsupported }
    public readonly record struct MutantProteinResult(
        MutantProteinStatus Status, string? MutantProtein, string WildTypeProtein,
        int? ProteinPosition,           // 1-based first changed residue
        string? HgvsProtein,            // three-letter HGVS, e.g. "p.Val600Glu", "p.Trp26Ter", "p.Gly12=", "p.Met1?", "p.Ter143GlnextTer31"
        string? HgvsProteinOneLetter,   // "p.V600E", "p.W26*"
        int? ExtensionLength,           // stop-loss k (HGVS extTer<k>); null if ext*?
        string? Message);
    public static MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, WildTypeTranscript wildType, GeneticCode? code = null);
    public static MutantProteinResult ApplyVariant(VariantAnnotator.Variant variant, TranscriptModel model, Func<string,int,int,string> fetch, GeneticCode? code = null);

    // peptide windows around the changed residue(s) (pVACtools rule: flank = k-1); delegates to OncologyAnalyzer.GenerateNeoantigenPeptides for the single-substitution case
    public static IReadOnlyList<OncologyAnalyzer.NeoantigenPeptide> GenerateMutantPeptides(MutantProteinResult result, int minLength = 8, int maxLength = 14);

    public static string FormatHgvsProtein(string wt, string mutant, int position, bool oneLetter = false, bool predicted = true);
}
```

Behaviour contract (each item has a source): SNV/MNV only (indels -> `Unsupported`, handled by NEO-FRAMESHIFT-001 / NEO-INFRAME-001); codon table 1 default, 2 when the contig is `chrM`/`MT` (S8, S4 pt 4); genetic code parameter reuses `GeneticCode`; `Translator`/`GeneticCode` are consumed for translation; reference allele is checked against the fetched genome base (`ReferenceMismatch`, S2 corner case 2); output protein never contains `*` (pVACtools trims; HGVS uses `Ter` only in the name).

---

## Assumptions

1. **ASSUMPTION A1: ext count off-by-one is anchored on three independent witnesses, but the HGVS page words it as "position 17 of the added sequence".** The HGVS text is ambiguous about whether the new `Ter` is `k` positions after the old `Ter` or `k` residues after it; the VEP code (S3 pt 9), the varcode oracle length difference (31/8/3/9) and the Hb Constant Spring literature value ("extended by 31 amino acid residues", S10) all agree on `k = len(mutant) - len(WT)` = number of amino acids added including the one that replaces the stop. Treated as resolved by S3; no further assumption, listed for the reviewer.
2. **ASSUMPTION A2: start-loss reports only `p.Met1?` and `MutantProtein = null`.** HGVS says the consequence "can not be predicted" (S1 pt 4), VEP/pVACseq drop start_lost (S2 pt 2), varcode infers no new start (S4 pt 2). Searching the next in-frame ATG (HGVS `p.Met1ext-N` upstream, or downstream re-initiation) is a model choice not specified by any source -> not implemented (COULD test documents the null).
3. **ASSUMPTION A3: `p.(=)`.** The spec text opened only shows `p.=` (entire protein analysed) and `p.Cys188=` (one codon). The brief asked for `p.=`; the unit emits `p.Gly12=` (codon-level) as in S1/varcode and does not emit `p.(=)`. A whole-transcript no-change string is not produced.
4. **ASSUMPTION A4: HGVS parentheses.** Predictions "have to be reported in parentheses" (S1 pt 10); the proposed `predicted` flag defaults to the repo-wide HGVS-like strings of `VariantAnnotator` (unparenthesised, `p.Val600Glu`) — check the neighbouring `AminoAcidChange` format before U5; the choice does not change the tested content.
5. **ASSUMPTION A5: unsupported by documented design (not an assumption about biology):** selenocysteine (`seleno` tag / `Selenocysteine` feature / `U`), programmed ribosomal frameshift, trans-splicing, non-AUG (`non_ATG_start`) starts beyond translating the annotated first codon as Met are reported as `Unsupported` with a message. Sources: S5 pathological cases, S6 tags, S4 pt 3 and 6, S2 pt 8.
6. **ASSUMPTION A6: peptide-window default length range** is inherited from `GenerateNeoantigenPeptides` (8-14, documented there) and not re-derived here; pVACseq's default 8-11 (documented in that method) is reachable through `maxLength`.

7. **ASSUMPTION A7 (resolved by spec/VEP; varcode differs): retained stop codon name.** HGVS gives `p.Cys188=` for a silent residue; VEP prints `ref.start."="` also for the stop (`p.Ter767=`); varcode prints `p.767=`. Expected: `p.Ter767=`, status `StopRetained`.
8. **ASSUMPTION A8 (resolved, partly by oracle): stop-loss extension count and UTR read-through.** Count by the VEP rule (A1); varcode does not print it. When the 3'UTR has no in-frame stop the HGVS name is `extTer?` (S1 pt 6, VEP undef) and the mutant protein is varcode's read-through of the 3'UTR truncated to a multiple of 3 (S4 pt 1): the length of this protein is oracle-defined, not spec-defined (HGVS/VEP give no length for `extTer?`).
9. **ASSUMPTION A9 (resolved by spec/VEP; varcode differs): table-2 alternative initiators and MNV naming.** `ATG>GTG` etc. on `MT`: varcode `AlternateStartCodon`, HGVS "can not be predicted" and VEP start_lost -> `StartLost`, `p.Met1?`. Two adjacent changed residues: varcode `ComplexSubstitution`, spec delins.
10. **ASSUMPTION A10: contig names compare ordinally** (variant contig = GTF seqid = fetch name, e.g. `7`, not `chr7`); mitochondrial detection by the names `MT`, `chrM`, `M`. Neither is specified by an opened source (S4 lists its own set `chrM, MT, ...`).

The remaining "assumption-like" statements of this document (stop outside CDS in GTF, partial-codon `X`, 3' UTR truncation to a multiple of 3) are taken from opened sources (S6, S3, S4) and are therefore not assumptions.

---

## Oracle corpora (U2, 2026-12-23)

Script: `tools/review/oracles/B30/neo_protein_oracle.py` (independent of the C# code). Run: `python3 -I neo_protein_oracle.py --ensembl-dir <dir> [--fetch] [--work <scratch>]`; the full Ensembl 116 files (about 480 MB: GTF `f101fe4b...`, cDNA `683eb193...`, peptide `9b43da92...`, chromosomes 7/12/16/17) are fetched/verified at run time (SHA-256 recorded in the provenance row), never committed. Versions of the recorded run: python 3.13.18, **varcode 15.14.1, pyensembl 2.47.0**, gtfparse 3.4.7, pyfaidx 0.9.4, pandas 3.1.2. Output is byte-reproducible (gzip mtime 0, sorted keys).

Committed (all under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/NeoProteinOracle/`, loaded through `Helpers/OracleData`; csproj `EmbeddedResource` line added; `TestData_CorpusLayout_Tests` green):

| File | Rows | Size | Content |
|------|-----:|-----:|---------|
| `neo_protein_model.jsonl.gz` | 1 + 7 | 11 KB | provenance (versions, SHA-256 of the sources and of the mini files); per transcript the GTF lines, Ensembl cDNA, Ensembl peptide, CDS junction c. positions. BRAF/KRAS/TP53/HBA2 MANE-Select (Ensembl 116) + 3 SYNTHETIC transcripts: SYN1 (`+`, 2 exons, 3'UTR with no in-frame stop), SYN2 (`-`, in-frame stop 3 codons into the UTR), SYN3 (contig `MT`, table 2) |
| `neo_protein_genome.jsonl.gz` | 40 | 6 KB | genome slices `{contig,start,end,seq}`, 1-based inclusive: every exon +/- 12 nt (merged) of the 4 real genes (exon bases come from the Ensembl `dna.chromosome` FASTA), whole contig for the synthetic ones (seeded `random.Random(30)`) |
| `neo_protein_variants.jsonl.gz` | 207 | 14 KB | 45 curated rows (D2 #1-#26 as `D2-01..D2-26`, extras `X-27..X-35`, split codons on TP53/BRAF, synthetic `S-*`) + 162 `syn_mito` rows (every SNV of the SYN3 CDS) |
| `neo_protein_sweep.jsonl.gz` | 1075 | 53 KB | 72 start/stop-codon rows, 396 exon-junction rows (c.j-1..c.j+2 x 3 alts), 229 seeded random CDS SNVs, 378 synthetic-CDS rows (compact: mutant length + SHA-256, stop-loss tail) |

How the genome-derived CDS equals varcode's cDNA: varcode reads the Ensembl cDNA FASTA and the GTF; the C# unit reads genome + GTF. The script rebuilds the spliced exons from the genome FASTA (exons in transcript order, reverse complement on `-`) and ASSERTS equality with the Ensembl cDNA record, and equality of `translate(CDS + stop_codon)` (stop removed) with the Ensembl peptide, for all four transcripts (and for the synthetic ones by construction); the 3'UTR is the cDNA remainder after the CDS+stop. The stored genome slices let a test rebuild the same strings (verified in this session: spliced exons from the slices equal the stored cDNA for all 7 transcripts).

Internal cross-checks in the script: (1) for every row that is not a start-loss the varcode mutant protein equals the independent plain translation of the alternate CDS (+3'UTR) cut at the first `*` (assertion; no row failed, 0 mismatches over 1282 rows); (2) the stop-loss extension count computed by the VEP rule (`first_stop_index - 1 - ref_len`) equals `len(mutant) - len(WT)` of varcode on every row that has an in-frame stop; (3) the first 26 curated rows reproduce Dataset D2 (names, mutant lengths 188/766/393/212/11/173/196/769/402, extensions 31/8/3/9).

Window columns are computed from the varcode mutant protein: `pvac_windows` = pVACtools `get_wildtype_subsequence` rule (S2 pt 4-6, flank = k-1, k = 8..11), `spanning_windows` = every k-mer overlapping the changed residue(s). varcode itself does not emit windows; the window rule is the source (S2), the residues come from the oracle. V600E k=9 gives WT `IGDFGLATVKSRWSGSH` / mutant `IGDFGLATEKSRWSGSH` (D3).

Resolution of the spec-vs-tool differences (SPEC decides, recorded per row in `varcode_vs_spec`; VEP code consulted: `TranscriptVariationAllele.pm` L1912 synonymous = `ref.start."="`, L1915-1926 stop-loss `extTer<aa_til_stop>` / `?`, L2161-2164 start-lost alt `?`):
- **A7** retained stop: varcode `p.767=` -> expected `p.Ter767=` (VEP rule, HGVS `=`).
- **A8** stop-loss: varcode prints the whole tail (`p.*143QAGAS...`) and no count -> expected `p.Ter143GlnextTer31`; if the 3'UTR (full, transcript sense) has no in-frame stop -> `extTer?` (VEP: undef -> `?`), mutant protein = varcode's read-through of the UTR truncated to a multiple of 3 (S4 pt 1).
- **A9** `ComplexSubstitution` `p.GG12DS` -> expected delins `p.Gly12_Gly13delinsAspSer` (HGVS pt 9); table-2 `ATG>GTG` on `MT`: varcode `AlternateStartCodon`, HGVS/VEP: `p.Met1?` / `start_lost` -> expected `StartLost`.
- No disagreement on: substitution names, nonsense (`Ter`), synonymous (`=`), start-loss on table 1, mutant protein of every non-start-loss row.

## Recommendations for Test Coverage

Test file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/MutantProteinBuilder_*_Tests.cs` (names per the proposed API; one file per method).

### MUST

1. **MUST Test (wild-type assembly, plus and minus strand, multi-exon):** BRAF ENST00000646891 (minus, 18 CDS exons, non-zero phases), KRAS (minus, 4 CDS exons), TP53 (minus, 10 CDS exons), HBA2 (plus, 3 exons): built CDS+stop length 2301 / 567 / 1182 / 429 and protein of length 766 / 188 / 393 / 142 equal to the Ensembl `pep.all` sequence (Dataset D1, S9). Evidence: S9, S6 pt 2.
2. **MUST Test (stop codon outside CDS in GTF):** CDS built from `CDS`+`stop_codon` features ends with a stop codon, protein ends without `*`; if `stop_codon` records are absent and CDS already ends in a stop (GFF3) the same protein results. Evidence: S5 pt 4, S6 pt 2.
3. **MUST Test (BRAF V600E):** c.1799T>A, 7:140753336 A>T -> `p.Val600Glu`, residue 600 V->E, mutant length 766, codon GTG->GAG, window around 600 matches Dataset D1/D2 row 1. Evidence: D2 #1 (varcode), S1 pt 1.
4. **MUST Test (KRAS G12D, G12C, split codon, exon boundary):** D2 #2, #3, #22-#26 (incl. codon 97 spanning exons, last/first base of adjacent CDS exons). Evidence: D2, S5 pt 3.
5. **MUST Test (TP53 hotspots R175H, R248Q, R273H):** D2 #4-#6. Evidence: D2.
6. **MUST Test (nonsense):** TP53 c.637C>T -> `p.Arg213Ter` (and `p.Arg213*` one-letter form `p.R213*`), mutant protein = WT[1..212], no `*` in the string, zero peptide windows (consistent with `GenerateNeoantigenPeptides` stop-gain contract). Evidence: S1 pt 2, S2 pt 6, D2 #7.
7. **MUST Test (synonymous):** KRAS c.36T>C -> `p.Gly12=`, mutant protein equals WT; no neoantigen windows. Evidence: S1 pt 3, S3 pt 6, D2 #8.
8. **MUST Test (stop retained):** BRAF c.2300G>A (TGA->TAA) -> status StopRetained/synonymous, protein = WT, name `p.Ter767=`. Evidence: S3 pt 4, D2 #9.
9. **MUST Test (start loss):** c.1A>G on BRAF/KRAS/TP53 -> `p.Met1?`, `MutantProtein == null`, no peptides. Evidence: S1 pt 4, S2 pt 2, S4 pt 2, D2 #10-#12.
10. **MUST Test (stop-loss read-through into the 3' UTR):** HBA2 c.427T>C -> `p.Ter143GlnextTer31`, mutant length 173, tail `QAGASVAVPPARWASQRALLPSLHRPFLVFE`; KRAS c.565T>C -> `...extTer8` tail `QIQFVLFS`; BRAF c.2299T>C -> `extTer3` tail `RNK`; TP53 c.1180T>C -> `extTer9` tail `RHSPLLVPH`. Evidence: S1 pt 6, S3 pt 9, S4 pt 1, D2 #13-#16, S10.
11. **MUST Test (UTR without in-frame stop):** synthetic transcript whose truncated-to-multiple-of-3 3' UTR contains no in-frame stop -> translation to the end of the UTR, `ExtensionLength == null`, name ends `extTer?`. Evidence: S1 pt 6 (`extTer?`), S4 pt 1 (truncation), S3 pt 9 (undef).
12. **MUST Test (MNV):** D2 #17-#21: two adjacent amino-acid changes -> `p.Gly12_Gly13delinsAspSer`; MNV inside a codon; MNV across the codon boundary with synonymous first codon -> `p.Gly13Ser`; MNV to stop `p.Gly12Ter` (length 11); BRAF `p.Val600Lys`. Evidence: S1 pt 9, D2.
13. **MUST Test (reference allele mismatch):** variant REF differing from the genome base -> `ReferenceMismatch`, no mutant protein. Evidence: S2 corner case 2.
14. **MUST Test (strand handling):** same transcript model on `+` vs mirror (reverse-complemented genome and `-`): identical protein/HGVS; VCF alleles of a `-` gene are complemented (D2 notes). Evidence: S5 pt 3, D2.
15. **MUST Test (consistency with the existing annotator):** for every D2 SNV the `ProteinPosition`, ref/alt amino acids and consequence agree with `VariantAnnotator.PredictFunctionalImpact` run on the same transcript (and with `OncologyAnalyzer.GenerateNeoantigenPeptides` windows for the missense rows). Evidence: S3 (VEP semantics already implemented there), S2 pt 5-6.
16. **MUST Test (peptide windows):** k = 9 windows around V600E: all 9 windows spanning residue 600 (start positions 592..600, i.e. 592-600 ... 600-608), each mutant window differs from the WT window only at residue 600; windows clamped near the protein ends keep their length. Evidence: S2 pt 4-6, D3.
17. **MUST Test (exceptions/contract):** null/empty arguments, variant on another contig, variant outside the transcript (-> `NotCoding`, not an exception), non-SNV/MNV -> `Unsupported`. Evidence: S3 (`coding_unknown`, intronic/UTR variants have no peptide), S2 (non-coding consequences skipped).

### SHOULD

1. **SHOULD Test (non-zero first-CDS phase, `cds_start_NF`):** a synthetic transcript whose first CDS exon has phase 1 or 2: the first `phase` bases are skipped, protein starts at the first complete codon (not forced to M). Evidence: S5 pt 3, S6 tags, GFF3 EDEN.3 example.
2. **SHOULD Test (`cds_end_NF` / missing stop, CDS length not a multiple of 3):** trailing partial codon dropped from the wild-type protein; a variant inside the partial codon yields `X`/no change and is not reported as stop-lost/missense. Evidence: S3 pt 1 and 8, varcode S4 pt 5.
3. **SHOULD Test (mitochondrial table 2):** on `chrM`/`MT` transcripts TGA = Trp, ATA = Met, AGA/AGG = stop; a TGA->TGG-style change is synonymous there (table 2) and the standard-table result differs. Evidence: S8, S4 pt 4.
4. **SHOULD Test (non-ATG annotated start):** a transcript whose first codon is TTG/CTG (table-1 alternative starts) is translated with initial `M`. Evidence: S4 pt 3, S8 pt 1.
5. **SHOULD Test (selenocysteine / `seleno` tag):** returns `Unsupported` with a message, never a silently wrong protein. Evidence: S6 pt 3, S4 pt 6, S2 pt 8.
6. **SHOULD Test (transcript policy):** among several transcripts of a gene, `mane_select` picks the transcript with `tag "MANE_Select"`, `canonical` the one with `Ensembl_canonical`; default order canonical, mane_select, tsl (any criterion keeps the transcript). Evidence: S2 pt 10, S6 pt 3, S7.
7. **SHOULD Test (GFF3 vs GTF input):** the same gene given as GFF3 (CDS includes stop, `Parent=` graph) and as Ensembl GTF (stop_codon outside) gives identical wild-type proteins. Evidence: S5 pt 4, S6 pt 2.
8. **SHOULD Test (internal stop in the WT protein, polymorphic_pseudogene):** reported as unsupported/skipped. Evidence: S2 pt 3.
9. **SHOULD Test (proteome assembly, gap item 41):** `BuildProteome` over the 4 transcripts returns 4 proteins equal to Dataset D1; transcripts without CDS are skipped. Evidence: S9.
10. **SHOULD Test (HGVS formatting):** one-letter vs three-letter, `Ter` vs `*`, `Xaa` never emitted for stop, `p.=`-family strings per S1 (`p.Cys188=` style). Evidence: S1 pt 2, 3, 5.

### COULD

1. **COULD Test (variant in 5'UTR / 3'UTR / intron):** `NotCoding`. Rationale: VEP classifies these as non-coding consequences (S3); the position mapping is the same as for coding tests.
2. **COULD Test (multi-allelic input):** `VariantAnnotator.ParseVcfVariant` throws on a comma ALT; the builder must not add handling. Rationale: neighbour contract.
3. **COULD Test (differential, whole transcripts):** random SNVs over the 4 transcripts compared with the varcode oracle (U2 corpus, `TestData/<Tool>/*.jsonl.gz`). Rationale: breadth; the oracle (S4) is rank 3 so only after the exact MUST rows pass.
4. **COULD Test (partial codon at transcript end and a 1-/2-nt remainder):** `X` handling (VEP). Rationale: S3 pt 1; rare in MANE transcripts.
5. **COULD Test (start-loss with an inserted in-frame upstream/downstream Met):** documents that no new start is inferred (A2).

---

## References

1. HGVS Nomenclature — protein recommendations (live "stable" specification). https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/ ; https://hgvs-nomenclature.org/stable/recommendations/protein/extension/ ; https://hgvs-nomenclature.org/stable/recommendations/protein/frameshift/ ; https://hgvs-nomenclature.org/stable/recommendations/protein/delins/ ; https://hgvs-nomenclature.org/stable/recommendations/summary/
2. den Dunnen JT, Dalgleish R, Maglott DR, et al. (2016). HGVS Recommendations for the Description of Sequence Variants: 2016 Update. Hum Mutat 37:564-569. doi:10.1002/humu.22981 (NOT opened, listed for completeness: Wiley 403).
3. Hundal J, Kiwala S, McMichael J, et al. (2020). pVACtools: A Computational Toolkit to Identify and Visualize Cancer Neoantigens. Cancer Immunol Res 8:409-420. doi:10.1158/2326-6066.CIR-19-0401 (paper NOT opened; code opened: https://github.com/griffithlab/pVACtools — raw files under `pvactools/lib/` and `pvactools/tools/pvacseq/VEP_plugins/`).
4. Ensembl VEP plugin Downstream: https://raw.githubusercontent.com/Ensembl/VEP_plugins/main/Downstream.pm
5. Ensembl ensembl-variation: https://raw.githubusercontent.com/Ensembl/ensembl-variation/main/modules/Bio/EnsEMBL/Variation/TranscriptVariationAllele.pm ; https://raw.githubusercontent.com/Ensembl/ensembl-variation/main/modules/Bio/EnsEMBL/Variation/Utils/VariationEffect.pm ; VEP output formats https://jun2026.archive.ensembl.org/info/docs/tools/vep/vep_formats.html
6. varcode 15.14.1 and pyensembl 2.47.0 (openvax), PyPI: https://pypi.org/project/varcode/ ; https://pypi.org/project/pyensembl/ . Source repository: https://github.com/openvax/varcode (HTML not reachable; PyPI wheel read).
7. The Sequence Ontology (2020). Generic Feature Format Version 3 (GFF3). https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
8. GENCODE data format and tags: https://www.gencodegenes.org/pages/data_format.html ; https://www.gencodegenes.org/pages/tags.html
9. Morales J, Pujar S, Loveland JE, et al. (2022). A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature 604:310-315. doi:10.1038/s41586-022-04558-8 (paper NOT opened). NCBI MANE: https://www.ncbi.nlm.nih.gov/refseq/MANE/ ; https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz
10. NCBI. The Genetic Codes. https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes ; Biopython CodonTable https://raw.githubusercontent.com/biopython/biopython/master/Bio/Data/CodonTable.py
11. Ensembl release 116 (GRCh38.p14): https://ftp.ensembl.org/pub/release-116/ (gtf, fasta/cdna, fasta/pep, fasta/dna)
12. Huisman TH. Globin Gene Server, Nondeletional alpha-thalassemia alleles (Hb Constant Spring). https://globin.bx.psu.edu/html/huisman/thals/VI-a.html
13. Seqeron code consumed (not edited): `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantAnnotator*.cs`, `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs`, `src/Seqeron/Algorithms/Seqeron.Genomics.IO/{GffParser*.cs,IndexedFasta.cs}`, `src/Seqeron/Algorithms/Seqeron.Genomics.Core/{Translator.cs,GeneticCode.cs}`.

---

## Change History

- **2026-12-23**: Initial documentation (U1, batch B30).
- **2026-12-23**: Oracle corpora and ASSUMPTION A7-A10 added (U2/U3, batch B30).
