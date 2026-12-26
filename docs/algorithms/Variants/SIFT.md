# SIFT / SIFT 4G score from a supplied homolog alignment

**Code:** `VariantAnnotator.BuildSiftProfile`, `PredictSift`, `WithSiftScore` (`VariantAnnotator.Sift.cs`); MCP `predict_sift`.

## Sources (what was actually read)

- Ng & Henikoff 2003, Nucleic Acids Res. 31:3812 (PMC168916): score below 0.05 is deleterious; SIFT works from an alignment of related proteins. The article does not describe the pseudocount step.
- SIFT 4G, github.com/rvaser/sift4g @ 8fd9f40 (**GPL-3.0**): `sift4g/src/sift_scores.cpp`, `sift_prediction.cpp`, `select_alignments.cpp`, `constants.hpp` read in full; the binary built from source and run on its `test_files`. Vaser et al. 2016 (Nat. Protoc. 11:1) is the citation of that code; its text was not opened.
- The SIFT help page (confidence wording) could not be fetched (HTTP 502); no claim is made from it. Search-result snippets of other pages were not used as sources.

## Algorithm (as in sift4g)

1. Alignment = query first, then up to 399 homologs (closest first) after the optional median selection; homologs at least `maxSequenceIdentity` % identical to the query are dropped (default 100).
2. Position-based weights (Henikoff & Henikoff 1994): w_s = sum over positions of 1 / (distinct residues x count of the residue), normalised to sum to the number of sequences. Only the 20 standard residues count; `X`, `-`, `*`, `B`, `Z`, ... are gaps.
3. Weighted counts per position; epsilon = exp( sum rank[top][a] x count[a] / total ) with SIFT's rank matrix (epsilon = 0 when one residue is present); pseudocounts = posterior mean of the 13-component Dirichlet mixture "merge-opt.13comp" (Sjolander 1996).
4. score(a) = (count[a] + epsilon x pseudo[a]) / (total + epsilon), divided by the maximum of the position.
5. Median sequence information: for a position, only sequences with a residue there are re-weighted (B / Z shared between D,N and E,Q), column information log2 20 + sum p log2 p on background-weighted frequencies, median over all columns. `ReferenceResidueWarning` = the query residue scores below 0.05 while the median is below 3.25.

## Differences from sift4g

- The median is the usual one. sift4g's `getMedian` sorts `[0, n-1)` and so leaves the last value unsorted; with the sift4g routine unmodified 414 of 1,200 random cases had a different median (up to 0.81), which also changes `--median-threshold` selection.
- No homolog search: the alignment is an input. Gap characters `-` and lowercase are accepted (sift4g's own pipeline writes `X`).
- The substitution file is a list argument; a reference residue that differs from the query is an error (sift4g skips the protein).
- Library-wide: the 399 limit and the identity filter are applied in sift4g's order (selection, truncation, identity).

## Not available

Homolog search (SWSharp database search, UniRef/E-value filtering, SIFT's PSI-BLAST based alignment building) and SIFT's precomputed per-species databases. BLOSUM is not used by SIFT 4G (its rank matrix is `default.rank`).

## Licence

The numeric tables (Dirichlet mixture, background frequencies, rank matrix) are the data of sift4g `constants.hpp` (GPL-3.0); the repository is MIT: flagged for the owner.

## Validation

`VariantAnnotator_Sift_Tests` (27) and MCP `PredictSiftTests`: the sift4g binary's prediction lines for its test files (K2S, P3M, V15K, H20E, V121L, the W98 warning) and 5 generated alignments checked against `sift_scores.cpp` / `select_alignments.cpp` compiled unmodified (patched header only for getMedian). Bulk check, 1,200 random alignments (922,320 scores): max difference 5.4e-13, medians 4.4e-7 (float arithmetic in sift4g), sequence counts equal.
