# Repeat Library Annotation (Dfam / RepeatMasker consensus library)

| Field | Value |
|-------|-------|
| Algorithm Group | Annotation |
| Test Unit ID | ANNOT-REPEATLIB-001 |
| Related Projects | Seqeron.Genomics.Annotation, Seqeron.Mcp.Annotation |
| Implementation Status | Complete (user-supplied library; seeded Smith-Waterman-Gotoh; documented analogue of RepeatMasker) |
| Last Reviewed | 2026-12-21 (B11 F69) |

## 1. Overview

`RepeatLibrary` reads a repeat-consensus library the caller has downloaded (`Dfam-RepeatMasker.lib`, `Dfam-curated_only-1.embl`,
`Dfam-1.embl`, plain or gzip). `RepeatLibraryAnnotator.AnnotateRepeats` scans a DNA sequence against every consensus on both
strands and returns hits: family, class, start, end, strand, score, percent identity and the aligned consensus interval.
**Dfam is not embedded and nothing is downloaded by library code**: the data is CC0 1.0 (Dfam relnotes §11) but ~16 MB
(RepeatMasker library, gzip) to 4.5 GB (all EMBL records); the caller passes the path (owner decision, 2026-12-21).

## 2. Formats (parsed as distributed by Dfam)

- **RepeatMasker FASTA** (`Dfam-RepeatMasker.lib`): `>name#Class/Family @species [S:stages]` followed by wrapped sequence. Name = text before `#`
  (or the first token), class = text before the first `/` of the label, family = the rest, species = text between ` @` and ` [S:`. No `#` → class `Unknown`.
  Checked on the 2026-05 release: 26,292 records, 51,089,915 bp, longest 33,619 bp, 10,920 with `[S:` stages.
- **Dfam EMBL** (`userman.txt`): `ID` (accession), `NM` (name), `AC`, `KW` (`Class/Family.`), `OS` (taxon), `CC Type:/SubType:` (RepeatMasker annotation, used only when `KW` is empty),
  `SQ` followed by 60-column blocks with trailing counts, `//`. The leading `CC` licence block is skipped.
- Gzip is detected from the magic bytes. Other letters are kept (IUPAC), upper-cased; non-ACGT never seeds.

## 3. Method

1. **Seed index** — k-mer (default 11; RepeatMasker's recipes use word sizes 8/9/11/13) counting-sort index of the query; k-mers more frequent than `MaxSeedOccurrences` (10,000) are ignored.
2. **Seeding per consensus and strand** — the consensus and its reverse complement are scanned against the index; hits are grouped by diagonal (`q − c`, gap ≤ `Bandwidth` = 14, RepeatMasker's band) and split along the consensus where seeds are > `MaxSeedGap` (250) apart.
   A region needs ≥ `MinSeedHits` (2) seeds covering ≥ `MinScore / Match` consensus bases (an alignment scoring `MinScore` has at least that many matches); its ungapped lower-bound score is the best ungapped local segment on the most-seeded diagonal.
3. **Alignment** — regions are aligned strongest lower bound first with the canonical `SequenceAligner.LocalAlignAffine` (gap of length k scores `GapOpen + k·GapExtend`) on the consensus interval and query window extended by `WindowPadding` (100). Above `MaxAlignmentCells` (3 M) the region is aligned in `SliceLength` (1000) consensus slices and reported as consecutive hits.
   With `PruneDominated` (default) a region whose seed extent is covered ≥ `MaskLevel`% by retained hits scoring ≥ `DominanceMargin` (1.5) × its lower bound is skipped.
4. **Reporting** — hits with score ≥ `MinScore` (225); overlap resolution as cross_match `-masklevel` (80): highest score first, a hit is kept when ≥ (100 − MaskLevel)% of its bases lie outside kept higher-scoring hits (0 = best hit per region, 101 = all). Percent identity = identical columns / alignment columns.

Defaults follow RepeatMasker 4.x "general search": matrix 20p43g (+9…+10 match; transitions −4…−8, transversions −15…−17 → our match +9 / mismatch −12), `gap_init` −30 with extension −5/−6 (→ `GapOpen` −25, `GapExtend` −5), cutoff 225, bandwidth 14, masklevel 80–90.

## 4. What this is not

Not RepeatMasker (it was not run and equivalence is not claimed): no GC-dependent transition/transversion matrices (`ScoringMatrix` is match/mismatch), no CpG or complexity adjustment, no iterative excision of old/young elements, no simple-repeat/low-complexity masking (use `FindRepetitiveElements`), no joining of fragments of one element, no divergence/Kimura output. Seeding misses copies diverged beyond ~25–30% (measured in `docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md`), a plain Smith-Waterman scan would still score some of them; `PruneDominated` may name a sibling subfamily instead of the top-scoring consensus (class/family label unaffected in the benchmark).

## 5. Complexity

Seeding O(Σ|consensus|) look-ups; alignment O(window²) per candidate; memory O(window²) per alignment (cap `MaxAlignmentCells`). Measured: 51 Mbp library, 100 kb human sequence ≈ 25 s (default) / ≈ 150 s (no pruning); 128 kb planted benchmark ≈ 6 s.

## 6. API

```csharp
IReadOnlyList<RepeatConsensus> lib = RepeatLibrary.Load("Dfam-RepeatMasker.lib");   // or .embl / .gz
IReadOnlyList<RepeatLibraryHit> hits = RepeatLibraryAnnotator.AnnotateRepeats(sequence, lib);
// or: RepeatLibraryAnnotator.AnnotateRepeats(sequence, "Dfam-RepeatMasker.lib", new RepeatAnnotationOptions { MinScore = 300 });
```

MCP: [annotate_repeats_with_library](../../mcp/tools/annotation/annotate_repeats_with_library.md).

## References

- Dfam release files (README.txt, relnotes.txt §11 CC0 1.0, userman.txt): https://www.dfam.org/releases/current/; Storer et al. 2021, Mob DNA 12:2.
- RepeatMasker (Smit, Hubley & Green): https://github.com/rmhubley/RepeatMasker (`-cutoff`, search recipes, `Matrices/ncbi/nt/20p43g.matrix`).
- phrap / cross_match `-masklevel`: http://www.phrap.org/phredphrap/phrap.html.
- Smith & Waterman 1981; Gotoh 1982.
