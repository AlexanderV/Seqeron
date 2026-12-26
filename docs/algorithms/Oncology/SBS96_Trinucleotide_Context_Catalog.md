# SBS-96 Trinucleotide Context Catalog

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology / Mutational Signatures |
| Test Unit ID | ONCO-SIG-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-25 (B23 review: the path from called variants, §4.4) |

## 1. Overview

The SBS-96 trinucleotide-context catalog is the foundational data structure of single-base-substitution (SBS)
mutational-signature analysis. Each somatic single-base substitution is classified by its substitution type
together with the bases immediately 5' and 3' of the mutated base, yielding 96 categories (channels). Because
a substitution and its complement on the opposite strand are biologically equivalent, every mutation is folded
onto the pyrimidine strand — the substitution is referred to by the pyrimidine (C or T) of the mutated
Watson-Crick base pair [1][2][3]. The result is an exact, specification-driven classification: each variant
maps deterministically to exactly one of the 96 channels, and a multiset of variants is tallied into the
96-channel spectrum that downstream signature decomposition (NMF / fitting) consumes.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Somatic mutations in a cancer genome are the cumulative imprint of the mutational processes that operated in
the cell lineage. Many processes leave a characteristic bias in *which* base changes occur and in *what
sequence context*. Alexandrov et al. (2013) analysed 4,938,362 mutations from 7,042 cancers and showed that
representing each substitution by its trinucleotide context (the mutated base plus its immediate neighbours)
exposes these process-specific patterns [1]. The 96-channel representation is the standard substrate for the
COSMIC reference signatures [2].

### 2.2 Core Model

A single-base substitution at a reference position is described by the reference (mutated) base, the alternate
base, and the two flanking reference bases. The classification has three factors [1][2][3]:

- **Substitution type**, referred to by the pyrimidine of the mutated Watson-Crick base pair, so there are six:
  **C>A, C>G, C>T, T>A, T>C, T>G** [2].
- **5' base** ∈ {A, C, G, T}.
- **3' base** ∈ {A, C, G, T}.

This gives 6 × 4 × 4 = **96** mutation types [1][2]. The mutated base is centred in the trinucleotide; a channel
is written `5'[REF>ALT]3'` (e.g. `A[C>A]A`).

**Pyrimidine-strand folding.** When the reference (mutated) base is a purine (A or G), the mutation is not one
of the six pyrimidine substitutions and must be folded onto the pyrimidine strand by taking the reverse
complement of both the trinucleotide context and the substitution [3]. Using complement map A↔T, C↔G [4]:

```
fold(5', REF, ALT, 3')  when REF ∈ {A,G}:
    REF' = complement(REF)        # purine → pyrimidine
    ALT' = complement(ALT)
    5'' = complement(3')          # reverse + complement of the context
    3'' = complement(5')
    channel = 5''[REF'>ALT']3''
```

For example a G>T at context 5'-T G A-3' folds to `T[C>A]A` (reverse-complement of TGA is TCA; G>T becomes
C>A) [3].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every channel's reference base is a pyrimidine (C or T) | purine-reference inputs are reverse-complemented before counting [3] |
| INV-02 | The channel space is exactly 96 distinct labels | 6 substitutions × 4 5'-bases × 4 3'-bases [1][2] |
| INV-03 | Σ catalog counts = number of classifiable input variants | the catalog is a partition; each variant increments exactly one channel |
| INV-04 | Folding is reverse-complement: a purine-ref variant and its pyrimidine-strand form map to the same channel | strand-equivalence of complementary substitutions [3] |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | SBS-96 | SBS-6 |
|--------|--------|-------|
| Factors | substitution × 5' × 3' | substitution only |
| Channels | 96 | 6 |
| Context sensitivity | yes (trinucleotide) | none |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| fivePrime | char | required | reference base 5' of the mutation | A/C/G/T, case-insensitive |
| referenceBase | char | required | mutated (reference) base | A/C/G/T, case-insensitive |
| alternateBase | char | required | substituted base | A/C/G/T, case-insensitive, ≠ reference |
| threePrime | char | required | reference base 3' of the mutation | A/C/G/T, case-insensitive |
| variants | IEnumerable<(char,char,char,char)> | required | SBS variants (5', ref, alt, 3') | each a valid substitution |
| variants | IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> | required | called variants for the overload of §4.4 (contig, 1-based position, alleles) | non-null; alleles non-null |
| referenceSequence | Func<string, long, long, string?> | required | reference bases of (contig, start, end), 1-based inclusive; null or a `KeyNotFoundException` for an unknown contig, fewer bases at the end of a contig (§4.4) | non-null |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| ClassifySbsContext | string | channel label `5'[REF>ALT]3'` with a pyrimidine reference base |
| EnumerateSbs96Channels | IReadOnlyList<string> | the 96 canonical channel labels, deterministic order |
| Build96ContextCatalog | IReadOnlyDictionary<string,int> | all 96 channels → variant count (zeros included), for the overload that takes resolved trinucleotides |
| Build96ContextCatalog (§4.4) | Sbs96CatalogBuild | the same catalog plus `Substitutions` (`total_analyzed`), the count per `Sbs96SkipReason`, every skipped variant with its reason and every counted substitution with its channel (`Classified`) |
| Build1536ContextCatalog (§4.4) | Sbs1536CatalogBuild | as above with the 1536 channels that also distinguish the second base on either side (`AA[C>A]AA`) |
| EnumerateSbs1536Channels | IReadOnlyList<string> | the 1536 labels in the order of the `.SBS1536` files |
| CollapseToSbs96 | IReadOnlyDictionary<string,TValue> | an SBS-1536 or SBS-288 catalog or signature added up to the 96 channels |

### 3.3 Preconditions and Validation

Bases are upper-cased and must be A/C/G/T; any other character raises `ArgumentException`. For a single
substitution, reference == alternate raises `ArgumentException` (not a mutation). `Build96ContextCatalog(null)`
raises `ArgumentNullException`. There is no coordinate/indexing convention beyond the centred-mutation
trinucleotide; folding to the pyrimidine strand is automatic. Only single-base substitutions are in scope —
indels, doublet (DBS), and multi-base substitutions belong to other catalogues and are not handled here.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate and upper-case the four bases; reject ref == alt.
2. If the reference base is a purine (A/G): reverse-complement the context and the substitution onto the
   pyrimidine strand.
3. Emit the channel label `5'[REF>ALT]3'`.
4. For a catalog: initialise all 96 channels to 0, classify each variant, increment its channel.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

- Six pyrimidine substitutions: C>A, C>G, C>T, T>A, T>C, T>G [2].
- Complement map: A↔T, C↔G [4].
- Channel enumeration order: substitution-major, then 5' (A,C,G,T), then 3' (A,C,G,T) — a deterministic
  presentation convention (the COSMIC SBS96 plot order, as in SigProfilerPlotting `plotSBS`); per-variant
  classification is independent of it. **Note:** SigProfilerMatrixGenerator `.SBS96` matrices and the COSMIC v3.x
  reference-signature files (e.g. `COSMIC_v3.4_SBS_GRCh37.txt`) list rows in *ordinal (lexicographic) label order*
  (`A[C>A]A, A[C>A]C, …, A[C>G]A, …, T[T>G]T`, i.e. 5'-major), which equals `EnumerateSbs96Channels()` sorted with
  `StringComparer.Ordinal` (verified row-by-row against the v3.4 file, 2026-09-28). Align vectors by label.
- Complementation calls the canonical `SequenceExtensions.GetComplementBase` (Core); no local complement table.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| ClassifySbsContext | O(1) | O(1) | fixed-size base operations |
| EnumerateSbs96Channels | O(96) | O(96) | constant |
| Build96ContextCatalog | O(n) | O(1) extra (96-entry dict) | n = number of variants |

### 4.4 From variants and a reference genome (SigProfilerMatrixGenerator rules)

`Build96ContextCatalog(variants, referenceSequence)` reproduces what SigProfilerMatrixGenerator 1.6.0 does in
`convert_input_to_simple_files.convertVCF` and `MutationMatrixGenerator.catalogue_generator_single` [3]:

| Step | Rule of the original | Reported as |
|------|----------------------|-------------|
| Contig | unknown contig → "is not supported by the selected reference genome"; looked up first, whatever the position is | `UnsupportedContig` |
| Alleles | one upper-case A/C/G/T on both sides is a substitution; two bases on both sides are split into two substitutions at `position` and `position + 1`; anything else (indel, `-`, multi-allelic `A,T`, longer alleles) goes to the indel catalog and is **not** counted as skipped | `NotASingleBaseSubstitution` |
| Alleles | lower case or `N` → "The ref/mutation base is not recognized" | `UnrecognisedReferenceAllele`, `UnrecognisedAlternateAllele` |
| Alleles | reference equals alternate | `ReferenceEqualsAlternate` |
| Duplicates | a record identical to the previous accepted record → "duplicate single base substitution" (only immediate repetitions) | `DuplicateSubstitution` |
| Context | the five bases `position − 2 … position + 2` must be readable, so the first two and the last two bases of a contig are never counted; the same for positions outside of the contig, e.g. 0 (a telomere in VCF) | `PositionOutOfRange` |
| Context | the reference base must equal the genome base | `ReferenceMismatch` |
| Context | every base of the pentanucleotide must be A/C/G/T — the outer two included, although the 96-channel label does not contain them (the original fails to find its 6144-channel key and logs "There appears to be an error in this line") | `AmbiguousContext` |
| Doublets | substitutions at adjacent positions are counted in the DBS catalog **and** stay in the SBS catalog (both of them) | counted |

The reference can be an indexed FASTA file. `IndexedFasta.Fetch` has a fourth, optional parameter and therefore goes into a lambda:

```csharp
using FileStream file = File.OpenRead("genome.fa");
var fasta = new IndexedFasta(file, IndexedFasta.ReadFai(File.ReadAllText("genome.fa.fai")));
var build = OncologyAnalyzer.Build96ContextCatalog(variants, (contig, start, end) => fasta.Fetch(contig, start, end));
```

`Classified` has the channel of every counted substitution, as the `seqInfo` files of the original
(`output/vcf_files/SNV/<contig>_seqinfo.txt`). The original can stop with an `IndexError` while it writes these files, when two
variants of a sample are neighbours in the file and lie at the end of a contig; the catalog does not depend on it.

The sum of all reasons but `NotASingleBaseSubstitution` is the `skipped_count` of the original, and
`Substitutions` is its `total_analyzed`.

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Signatures.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Signatures.cs)

- `OncologyAnalyzer.ClassifySbsContext(char, char, char, char)`: folds one SBS to its 96-channel label.
- `OncologyAnalyzer.EnumerateSbs96Channels()`: returns the 96 canonical channel labels.
- `OncologyAnalyzer.Build96ContextCatalog(...)`: tallies SBS variants into the 96-channel spectrum.

Also in [OncologyAnalyzer.SignatureCatalogs.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SignatureCatalogs.cs):

- `OncologyAnalyzer.Build96ContextCatalog(variants, referenceSequence)`: the whole path from called variants
  (contig, 1-based position, reference allele, alternate allele — the tuple or `VariantAnnotator.Variant`) and a
  reference-genome callback `Func<string, long, long, string?>` to the catalog, by the rules of
  SigProfilerMatrixGenerator 1.6.0 (§4.4). It returns `Sbs96CatalogBuild`: the catalog, the number of counted
  substitutions, the count per `Sbs96SkipReason` and every skipped variant with its reason.
- `OncologyAnalyzer.Build1536ContextCatalog(variants, referenceSequence)`: the SBS-1536 catalog by the same rules, from
  the same code; for a purine reference base the two outer bases are complemented and swapped as well.
  `CollapseToSbs96` turns it into the catalog of `Build96ContextCatalog`.
- `OncologyAnalyzer.EnumerateSbs96ChannelsInFileOrder()` / `EnumerateSbs1536Channels()`: the labels in the ordinal order
  of the COSMIC, `.SBS96` and `.SBS1536` files.
- `OncologyAnalyzer.ToChannelVector(...)` / `ToLabelledCatalog(...)`: conversion between a label-keyed catalog and
  a positional vector, in either direction and in a caller-chosen channel order.
- `OncologyAnalyzer.ReadSignatureMatrix(lines)`: reader for the tab-separated COSMIC / `.SBS96` layout from lines
  the caller supplies.
- `OncologyAnalyzer.FitSignatures(catalog, signatures, order)` and the `IReadOnlyDictionary<string, int>`
  overloads of `NormalizeToTrinucleotideFrequencies` and `FitSignaturesGreedy`: label-keyed entry points for
  catalog → normalisation → fit.
- `FitSignatures`, `FitSignaturesGreedy`, `ExtractSignatures`, `SelectRank`, `BootstrapExposures`,
  `BootstrapExposureReplicates`, `RefitExposures`, `MatchToReferenceSignatures`, `DecomposeSignatures`, `AssignSignatures`
  and `DecomposeAndAssignSignatures` also take the catalogs of `Build96ContextCatalog`
  and the `LabelledSignatureColumn`s of `ReadSignatureMatrix` as they are (F176, WP33): the channels are aligned by
  label, in ordinal order, and different sets of labels are refused. From variants to the decomposition the caller
  converts nothing; the example is in
  [Mutational_Signature_Extraction_NMF.md](Mutational_Signature_Extraction_NMF.md) §7.1.

### 5.2 Current Behavior

All 96 channels are always present in the catalog (zero-count channels included) so the spectrum has a fixed
shape suitable as a 96-dimensional vector for downstream decomposition. The dictionary is keyed by `Ordinal`
string comparison. No substring search is performed (classification is a constant-time base computation), so
the repository suffix tree is not applicable to this unit.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Six pyrimidine substitution subtypes C>A, C>G, C>T, T>A, T>C, T>G [2].
- 96 = 6 × 4 × 4 trinucleotide channels with the mutated base centred [1][2].
- Reverse-complement folding of purine-reference mutations onto the pyrimidine strand [3].
- Watson-Crick complement map A↔T, C↔G [4].

**Intentionally simplified:**

- (none)

**Not implemented:**

- Signature reference profiles / decomposition (NMF, COSMIC fitting): out of scope; **users should rely on**
  caller-supplied signature matrices and ONCO-SIG-002..004 (fitting, NMF extraction, bootstrap).
- Genome trinucleotide-frequency normalisation of the spectrum is now provided by
  `OncologyAnalyzer.NormalizeToTrinucleotideFrequencies` (deconstructSigs `tri.counts.method`: default / exome /
  genome / exome2genome / genome2exome / custom factors; see Mutational_Signature_Extraction_NMF.md §2.2). The catalog
  itself stays unnormalised counts.
- DBS, ID, CN and SV catalogs. They are proposed as separate units: ONCO-SIGDBS-001, ONCO-SIGID-001, ONCO-SIGCN-001 and
  ONCO-SIGSV-001 (`ALGORITHMS_CHECKLIST_V2.md`). Until then **users should rely on** SigProfilerMatrixGenerator; its
  matrices can be used in every step after the catalog.
- SBS-288 and SBS-384 catalogs, which need the transcribed strand of every position. `CollapseToSbs96` accepts SBS-288.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Purine reference base (A/G) | reverse-complemented to pyrimidine channel | strand equivalence [3] |
| Empty variant collection | all 96 channels present, each count 0 | partition of the empty set |
| Lower-case bases | classified identically to upper-case | bases upper-cased on input |
| ref == alt | ArgumentException | not a substitution |
| Non-ACGT base | ArgumentException | no defined trinucleotide context |

### 6.2 Limitations

Single-base substitutions only. The four-character overload takes the flanking bases from the caller; the
variant overload (§4.4) resolves them through a reference callback, which the caller backs with a FASTA index
(`IndexedFasta`, example in §4.4) or any other source. Neither reads a file itself. Doublet (DBS) and indel (ID) catalogs
are not built.
The catalog is unnormalised counts, not genome-frequency-normalised proportions; pass it to
`NormalizeToTrinucleotideFrequencies` (deconstructSigs semantics) before direct comparison against COSMIC reference
profiles built for a different sequencing region. The human exome/genome tables are the deconstructSigs ones (hg19).

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
// A G>T at 5'-T G A-3' folds to the pyrimidine strand: T[C>A]A
string channel = OncologyAnalyzer.ClassifySbsContext('T', 'G', 'T', 'A'); // "T[C>A]A"

var catalog = OncologyAnalyzer.Build96ContextCatalog(new[]
{
    ('A', 'C', 'A', 'A'),  // A[C>A]A  (pyrimidine, unchanged)
    ('T', 'G', 'T', 'A'),  // folds to T[C>A]A
});
// catalog["A[C>A]A"] == 1, catalog["T[C>A]A"] == 1, all other 94 channels == 0
```

**Numerical / biological walk-through:**

Fold G>T at 5'-T G A-3': complement each base of TGA → ACT, reverse → TCA; centre G→C, alt T→A ⇒ `T[C>A]A`.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_ClassifySbsContext_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ClassifySbsContext_Tests.cs) — covers `INV-01`–`INV-04`
- Tests: [OncologyAnalyzer_Sbs96Catalog_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_Sbs96Catalog_Tests.cs) — the oracle of 1 130 cases of the real SigProfilerMatrixGenerator (§4.4), the label-keyed entry points and the file reader
- Tests: [OncologyAnalyzer_SignatureChainOracle_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_SignatureChainOracle_Tests.cs) — the catalog as the first step of the chain variants → catalog → normalisation → extraction → matching → refit → bootstrap → presence rule
- Oracle generators: [sigprofiler_sbs96_oracle.py](../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/sigprofiler_sbs96_oracle.py), [signature_chain_oracle.py](../../../tests/Seqeron/Seqeron.Genomics.Tests/TestData/Oncology/signature_chain_oracle.py)
- Evidence: [ONCO-SIG-001-Evidence.md](../../../docs/Evidence/ONCO-SIG-001-Evidence.md)

## 8. References

1. Alexandrov, L.B., Nik-Zainal, S., Wedge, D.C., et al. 2013. Signatures of mutational processes in human cancer. Nature 500(7463):415-421. https://www.nature.com/articles/nature12477 (DOI: 10.1038/nature12477)
2. COSMIC Mutational Signatures — SBS96. Wellcome Sanger Institute. https://cancer.sanger.ac.uk/signatures/sbs/sbs96/
3. Bergstrom, E.N., Huang, M.N., Mahto, U., et al. 2019. SigProfilerMatrixGenerator: a tool for visualizing and exploring patterns of small mutational events. BMC Genomics 20:685. https://pmc.ncbi.nlm.nih.gov/articles/PMC6717374/ (DOI: 10.1186/s12864-019-6041-2)
4. Complementarity (molecular biology). Wikipedia. https://en.wikipedia.org/wiki/Complementarity_(molecular_biology)
